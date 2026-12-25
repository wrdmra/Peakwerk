"""Dialog für PubChem- und COD-Abfragen. Gesendet wird nur der eingegebene Suchtext, und erst auf Knopfdruck."""

from __future__ import annotations

from .i18n import tr

from pathlib import Path

from PySide6 import QtCore, QtWidgets

from . import lookup, ui
from .nmr.view import _fill, _table

PUBCHEM_HINT = "Der eingegebene Name wird an pubchem.ncbi.nlm.nih.gov gesendet, sonst nichts."
COD_HINT = "Der eingegebene Suchtext wird an www.crystallography.net (COD) gesendet, sonst nichts."


class LookupDialog(QtWidgets.QDialog):
    """``kind`` = "pubchem" oder "cod". ``fetch`` ersetzt den Netzabruf (Tests). Nach „Übernehmen“ steht das Ergebnis in ``chosen``."""

    def __init__(self, window, kind: str = "pubchem", fetch=lookup.fetch_text) -> None:
        super().__init__(window)
        self.win, self.kind, self.fetch, self.chosen, self.rows = window, kind, fetch, None, []
        self.setWindowTitle(tr("Substanz bei PubChem suchen" if kind == "pubchem" else "Struktur aus der COD laden"))
        self.resize(640, 420)
        self.query = QtWidgets.QLineEdit(placeholderText="Name oder CAS-Nummer" if kind == "pubchem" else "Name oder Formel")
        self.query.returnPressed.connect(self.search)
        self.status = ui.muted(PUBCHEM_HINT if kind == "pubchem" else COD_HINT)
        self.status.setWordWrap(True)
        self.table = _table(["Name", "Formel", "M / g/mol", "SMILES"] if kind == "pubchem" else ["COD-Nr.", "Formel", "Name"])
        self.take = ui.button("SMILES übernehmen" if kind == "pubchem" else "Struktur laden", self.apply, primary=True)
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(self.status)
        lay.addWidget(self.query)
        lay.addWidget(ui.button("Suchen", self.search))
        lay.addWidget(self.table, 1)
        lay.addWidget(self.take)

    def search(self) -> None:
        q = self.query.text().strip()
        if not q:
            return
        self.query.setEnabled(False)
        self.status.setText(tr("Suche …"))
        ui.background(self, lambda: lookup.lookup_name(q, self.fetch) if self.kind == "pubchem" else lookup.search_cod(q, self.fetch),
                      self._found)

    def _found(self, result) -> None:
        self.query.setEnabled(True)
        if isinstance(result, Exception):
            self.rows = []
            self.status.setText(tr("Abfrage nicht möglich: {0}").replace("{0}", tr(str(result))))
            _fill(self.table, [])
            return
        self.rows = result
        self.status.setText(f"{len(self.rows)} Treffer" if self.rows else "Nichts gefunden.")
        _fill(self.table, [[c.name or "–", c.formula, f"{c.mass:.2f}", c.smiles] if self.kind == "pubchem"
                           else [c.code, c.formula, c.title] for c in self.rows])
        if self.rows:
            self.table.selectRow(0)

    def apply(self) -> None:
        r = self.table.currentRow()
        if not 0 <= r < len(self.rows):
            return
        self.chosen = self.rows[r]
        if self.kind == "pubchem":
            for v in self.win.views:  # NMR- und IR-Ansicht haben ein SMILES-Feld
                if hasattr(v, "smiles"):
                    v.smiles.setText(self.chosen.smiles)
                    v.smiles.editingFinished.emit()
            self.status.setText(tr(f"SMILES {self.chosen.smiles} übernommen."))
        else:
            code = self.chosen.code
            self.take.setEnabled(False)
            self.status.setText(tr("Struktur wird geladen …"))
            ui.background(self, lambda: lookup.fetch_cod_cif(code, self.fetch), lambda cif: self._loaded(code, cif))

    def _loaded(self, code: str, cif) -> None:
        self.take.setEnabled(True)
        if isinstance(cif, Exception):
            self.status.setText(tr(f"Abruf nicht möglich: {cif}"))
            return
        local = QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.StandardLocation.AppLocalDataLocation)
        path = Path(local) / "cod" / f"{code}.cif"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(cif, encoding="utf-8")
        self.win.open_path(path)
        self.status.setText(tr(f"{path.name} geladen."))
