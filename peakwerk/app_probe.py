"""Hauptfenster: Probenangaben, Probenbericht und Charakterisierung."""

from __future__ import annotations

import uuid
from pathlib import Path
from PySide6 import QtCore, QtWidgets

from .i18n import tr, KeyComboBox
from . import characterisation, crosscheck, probe, session
from . import ui
from .ui import row as ui_row
from .nmr import core
from .app_basis import settings


class ProbeMixin:
    """Methoden von ``MainWindow``; der Zustand liegt dort."""

    def sample_name(self) -> str:
        nmr = self.views[0]
        return (self.sample.get("name") or nmr._sample_sets()[0] or (self.session_path.stem if self.session_path else "")
                or "Probe")

    def _source(self, view) -> Path | None:
        """Datei der Messung; bei NMR der Ordner der gewählten Probe."""
        if view is self.views[0]:
            sets = view._sample_sets()[1]
            return sets[0].spec.path.parent if sets else None
        return view.path

    def decided(self, view) -> str | None:
        """Im Dialog getroffene Zuordnung; gilt nur für die Datei bzw. den NMR-Ordner, für die sie getroffen wurde."""
        path, role = getattr(view, "sample_role", (None, None))
        return role if path == self._source(view) else None

    def role(self, view) -> str:
        """Zuordnung der Messung im Reiter: Entscheidung, sonst Vorschlag aus Pfad, Probe und Charge."""
        return self.decided(view) or session.suggest(self._source(view), self.sample.get("name", ""),
                                                     self.sample.get("batch", ""))

    def set_role(self, view, role: str) -> None:
        view.sample_role = (self._source(view), role)

    def nmr_sets(self) -> list:
        """NMR-Datensätze der gewählten Probe, leer wenn der Ordner nicht zur Probe gehört."""
        nmr = self.views[0]
        return nmr._sample_sets()[1] if self.belongs(nmr) else []

    def belongs(self, view) -> bool:
        return self.role(view) == "Probe"

    def excluded(self) -> list[str]:
        """Geöffnete Messungen, die nicht in Auswertungen der Probe eingehen."""
        return [f"{v.title}: {self._source(v).name if self._source(v) else 'Eingaben'} ({self.role(v)})"
                for i, v in enumerate(self.views) if i in session.KEYS and not self.belongs(v)]

    def sample_dialog(self) -> None:
        """Probe, Charge und Zuordnung der geöffneten Messungen festlegen."""
        d = QtWidgets.QDialog(self, windowTitle="Probe und Zuordnung")
        s = self.sample
        ident = s.get("id") or uuid.uuid4().hex[:12]  # erst beim Bestätigen gespeichert
        name = QtWidgets.QLineEdit(s.get("name", ""), placeholderText=self.sample_name())
        batch = QtWidgets.QLineEdit(s.get("batch", ""), placeholderText="z. B. DM-123-2")
        form = QtWidgets.QFormLayout(d)
        form.addRow("Probe", name)
        form.addRow("Charge", batch)
        id_label = QtWidgets.QLabel(ident, textInteractionFlags=QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        form.addRow("Kennung", id_label)
        unclear = QtWidgets.QLabel(wordWrap=True, styleSheet="color: #b9770e")
        form.addRow(unclear)
        change = QtWidgets.QLabel(wordWrap=True, objectName="sampleSwitch")
        form.addRow(change)
        before = {i: self.role(self.views[i]) for i in session.KEYS if self._source(self.views[i])}
        label = lambda i: f"{self.views[i].title} · {self._source(self.views[i]).name}"  # noqa: E731
        combos, touched = {}, set()
        for i in session.KEYS:
            v = self.views[i]
            if self._source(v):
                combos[i] = box = KeyComboBox()
                box.addItems(session.ROLES)
                box.setCurrentText(self.role(v))
                box.activated.connect(lambda _, i=i: (touched.add(i), refresh()))
                form.addRow(label(i) + ("" if self.decided(v) else " (Vorschlag)"), box)

        def refresh() -> None:
            for i, box in combos.items():  # Vorschläge folgen Probe und Charge, bis selbst entschieden
                if i not in touched and not self.decided(self.views[i]):
                    box.setCurrentText(session.suggest(self._source(self.views[i]), name.text(), batch.text()))
            names = [label(i) for i, box in combos.items() if box.currentText() == "unklar"]
            unclear.setText("Unklar, bitte zuordnen:\n" + "\n".join(names) if names else "")
            unclear.setVisible(bool(names))
            new = (name.text().strip(), batch.text().strip())
            switching = bool(s.get("name")) and new != (s.get("name", ""), s.get("batch", ""))
            moved = [f"{label(i)}: {before[i]} → {box.currentText()}" for i, box in combos.items()
                     if box.currentText() != before[i]]
            kept = [f"{label(i)}: {self.decided(self.views[i])}" for i in combos
                    if self.decided(self.views[i]) and i not in touched]
            text = (f"Wechsel von {' / '.join(x for x in (s.get('name', ''), s.get('batch', '')) if x)} "
                    f"zu {' / '.join(x for x in new if x) or 'ohne Probenname'}.\n"
                    + ("Ändert sich:\n" + "\n".join(moved) if moved else "Keine Messung wechselt die Zuordnung.")
                    + ("\nBleibt, selbst zugeordnet – bitte prüfen:\n" + "\n".join(kept) if kept else ""))
            change.setText(text if switching else "")
            change.setVisible(switching)
            # andere Probe oder Charge = anderes Material: eigene Kennung, damit Berichte nicht verwechselt werden
            id_label.setText("neu, wird beim Bestätigen vergeben (bisher " + ident + ")" if switching else ident)

        name.textChanged.connect(refresh)
        batch.textChanged.connect(refresh)
        refresh()
        form.addRow(QtWidgets.QLabel("Nur Messungen der Probe gehen in Gesamtprüfung, Strukturaufklärung, Probenbericht "
                                     "und Supporting Information ein. Bei NMR gilt die Zuordnung für den gewählten Probenordner."))
        b = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
        b.accepted.connect(d.accept)
        b.rejected.connect(d.reject)
        form.addRow(b)
        if d.exec() == QtWidgets.QDialog.DialogCode.Accepted:
            new = (name.text().strip(), batch.text().strip())
            fresh = bool(s.get("name")) and new != (s.get("name", ""), s.get("batch", ""))
            self.sample = {**s, "id": uuid.uuid4().hex[:12] if fresh else ident, "name": new[0], "batch": new[1]}
            for i, box in combos.items():
                self.set_role(self.views[i], box.currentText())
            self._sync_nav(self.tabs.currentIndex())
        d.deleteLater()

    def sample_report(self, path: Path | None = None) -> bool:
        """Ein PDF für die ganze Probe: Charakterisierungsabsatz, Gesamtprüfung, dann je Methode mit Daten das Bild
        und die Ergebnisse. Gibt False zurück, wenn nichts ausgewertet ist oder der Dialog abgebrochen wurde."""
        import html

        nmr, ir, ms, *rest = self.views
        sections = []
        lines = characterisation.nmr_lines(self.nmr_sets(), nmr.ds)
        hints = [tr(h) for d in self.nmr_sets() if hasattr(d, "mults") and d.spec.nucleus == "1H"
                 and (h := core.nh_hint(d.mults))]
        if nmr.ds is not None and lines:
            sections.append(("NMR", nmr.plot, "".join(f"<p>{html.escape(x)}</p>" for x in lines + hints)))
        if ir.path and self.belongs(ir):
            sections.append(("IR", ir.plot, f"<p>{html.escape(ir.exp_line())}</p>" if ir.res else ""))
        ms_text = [x for x in (ms.line(), ms.ea_line() if ms._ea_found() else "") if x]
        if (ms.path or ms_text) and self.belongs(ms):
            sections.append(("MS / Elementaranalyse", ms.plot if ms.path else None,
                             "".join(f"<p>{html.escape(x)}</p>" for x in ms_text)))
        for v in rest:
            if v.path and hasattr(v, "plot") and self.belongs(v):  # Molekül und DC-Laufmittel haben kein Spektrum
                sections.append((v.title, v.plot, (f"<p>{html.escape(v.exp_line())}</p>" if v.exp_line() else "")
                                 + (ui.html_table(v.table, 30) if v.table.rowCount() else "")))
        from . import fragmente, fragmente_view

        rows, rest = fragmente_view.collect(self)
        if rows:
            sections.append((tr("Fragmente aus NMR und IR"), None, fragmente.to_html(rows, rest)))
        mol, props = self.probe_molecule()
        if mol and sections:  # Molekül steht vor den Messungen
            sections.insert(0, (tr("Molekül") + ": " + probe.label(mol), self.views[16].image_of(840, 640),
                                probe.html(mol, props, self.views[16].prediction)))
        if not sections:
            QtWidgets.QMessageBox.information(self, tr("Probenbericht"), tr("Keine Messung der Probe zugeordnet (Menü → Probe → Probe und "
                                              "Zuordnung)." if self.excluded() else "Noch keine Messung geöffnet."))
            return False
        if path is None:
            f, _ = QtWidgets.QFileDialog.getSaveFileName(
                self, "Probenbericht als PDF", str(Path(settings().value("last_dir", "")) / f"{self.sample_name()}.pdf"),
                "PDF (*.pdf)")
            if not f:
                return False
            path = Path(f if f.lower().endswith(".pdf") else f + ".pdf")
        para = self.characterisation_text()
        check = self.crosscheck_text().splitlines()
        s = self.sample
        ident = " · ".join(html.escape(x) for x in (f"{tr('Charge')} {s['batch']}" if s.get("batch") else "",
                                                     f"{tr('Kennung')} {s['id']}" if s.get("id") else "") if x)
        intro = ((f"<p>{ident}</p>" if ident else "")  # nicht verwendete Messungen nennt die Gesamtprüfung
                 + (f"<h3>Charakterisierung</h3><p>{html.escape(para)}</p>" if para else "")
                 + "<h3>Gesamtprüfung</h3><p>" + "<br>".join(html.escape(x) for x in check if x) + "</p>")
        ui.write_report(path, f"Probenbericht – {self.sample_name()}", intro, sections)
        self.statusBar().showMessage(tr(f"Probenbericht gespeichert: {path}"), 5000)
        return True

    def crosscheck_text(self) -> str:
        """Befunde aus den offenen NMR-Datensätzen (1H mit Multipletts, 13C mit Peaks), IR, MS/EA und TGA/DSC."""
        nmr, ir, ms, _uv, _ch, th, *_ = self.views
        ones = [d for d in self.nmr_sets() if hasattr(d, "mults")]
        d1 = [d for d in ones if d.spec.nucleus == "1H" and d.mults]
        d13 = [d for d in ones if d.spec.nucleus == "13C" and d.peaks]
        d1 = [nmr.ds] if any(d is nmr.ds for d in d1) else d1
        d13 = [nmr.ds] if any(d is nmr.ds for d in d13) else d13
        use = self.belongs
        groups = ir.res["groups"] if ir.res and use(ir) else None
        smiles = nmr.smiles.text().strip() or ir.smiles.text().strip()
        skipped = "".join(f"\n{tr('Vergleichsdaten' if x.endswith('(Referenz)') else 'Nicht verwendet')}: {x}"
                          for x in self.excluded())
        return crosscheck.report(crosscheck.check(
            d1[0].mults if d1 else None, [p.ppm for p in core.drop_solvent(d13[0].spec, d13[0].peaks)] if d13 else None,
            groups, smiles, hrms=(ms.formula.text(), ms.adduct.currentText(), ms._found() if use(ms) else None),
            hrms_tol=ms.tol.value(),
            ea=(ms.formula.text(), ms._ea_found() if use(ms) else {}, ms.solvate.text()),
            tga=[(st.onset, st.loss) for st in th.result.steps] if th.path and use(th) and th.kind.currentText() == "TGA" else None,
            dsc_melt=next((e.onset for e in th.result if e.kind == "endo"), None)
            if th.path and use(th) and th.kind.currentText() == "DSC" else None, mp=self.sample.get("mp", ""))) + skipped

    def _formula(self) -> dict | None:
        """Summenformel aus dem MS-Reiter, sonst aus dem SMILES des NMR-Reiters."""
        from . import chem
        from .ms import core as msc

        nmr, _ir, ms, *_ = self.views
        for get in (ms._formula, lambda: msc.parse_formula(chem.formula(chem.parse_smiles(nmr.smiles.text())))
                    if nmr.smiles.text().strip() else None):
            try:
                f = get()
            except (ValueError, KeyError):
                f = None
            if f:
                return f
        return None

    def _molar_mass(self) -> float | None:
        from .ms import core as msc

        f = self._formula()
        return msc.average_mass(f) if f else None

    def publish_dialog(self) -> None:
        from .publication_view import PublicationDialog

        dialog = PublicationDialog(self)
        dialog.exec()
        dialog.deleteLater()

    def sample_head(self) -> str:
        s = self.sample
        return characterisation.sample_line(s.get("mass", 0.0), self._molar_mass(), s.get("theo", 0.0),
                                            s.get("appearance", ""), s.get("mp", ""), s.get("rf", ""), s.get("eluent", ""),
                                            characterisation.rotation_line(s.get("alpha", ""), s.get("conc", ""), s.get("path_dm", "1"),
                                                                           s.get("rot_solvent", ""), s.get("rot_temp", "20")))

    def characterisation_text(self) -> str:
        nmr, ir, ms, uv, ch, th, xrd, pl, cv, dec, epr, ram, cd, _cif, dls, *_ = self.views
        line = lambda v: v.exp_line() if self.belongs(v) else ""  # noqa: E731  nur Messungen der Probe
        own_ms = self.belongs(ms)
        return characterisation.paragraph([self.sample_head()] + characterisation.nmr_lines(self.nmr_sets(), nmr.ds),
                                          "; ".join(x for x in (line(ir) if ir.res else "", line(ram)) if x), ms.line() if own_ms else "",
                                          "; ".join(x for x in (line(uv), line(cd), line(pl), line(dec)) if x),
                                          ms.ea_line() if own_ms and ms._ea_found() else "", line(ch),
                                          line(th) if th.path else "", "; ".join(x for x in (line(xrd), line(dls)) if x),
                                          "; ".join(x for x in (line(cv), line(epr), self._evans_line()) if x))

    def _evans_line(self) -> str:
        s = self.sample
        try:
            dd, c, t = (float(str(s.get(k, d)).replace(",", ".") or d) for k, d in (("evans_dd", 0), ("evans_c", 0), ("evans_t", 298)))
        except ValueError:
            return ""
        return characterisation.evans_line(dd, c, t, self._molar_mass(), s.get("evans_solvent", ""))

    def characterisation(self) -> None:
        d = QtWidgets.QDialog(self, windowTitle="Charakterisierung für den Experimentalteil")
        d.resize(820, 480)
        t = QtWidgets.QPlainTextEdit(self.characterisation_text())
        s = self.sample
        mass = QtWidgets.QDoubleSpinBox(decimals=1, maximum=1e6, value=s.get("mass", 0.0), suffix=" mg")
        theo = QtWidgets.QDoubleSpinBox(decimals=3, maximum=1e5, value=s.get("theo", 0.0), suffix=" mmol")
        theo.setToolTip(tr("Theoretische Stoffmenge (Unterschusskomponente) für die Ausbeute in %"))
        texts = {k: QtWidgets.QLineEdit(s.get(k, ""), placeholderText=ph) for k, ph in (
            ("appearance", "z. B. colourless solid"), ("mp", "z. B. 75-77"), ("rf", "z. B. 0.30"),
            ("eluent", "z. B. PE/EtOAc 4:1"), ("alpha", "α gemessen, z. B. +0.123"), ("conc", "c in g/100 mL"),
            ("path_dm", "l in dm"), ("rot_solvent", "z. B. CHCl3"), ("rot_temp", "T in °C"),
            ("evans_dd", "Δδ in ppm"), ("evans_c", "c in mmol/L"), ("evans_solvent", "z. B. CD2Cl2"), ("evans_t", "T in K"))}
        texts["evans_t"].setText(s.get("evans_t", "298"))
        texts["path_dm"].setText(s.get("path_dm", "1"))
        texts["rot_temp"].setText(s.get("rot_temp", "20"))
        mw = self._molar_mass()
        form = QtWidgets.QFormLayout()
        form.addRow("Ausbeute", ui_row(mass, QtWidgets.QLabel("von"), theo,
                                       QtWidgets.QLabel(f"M = {mw:.2f} g/mol" if mw else "M: Formel im MS-Reiter oder SMILES")))
        form.addRow("Aussehen", texts["appearance"])
        form.addRow("Smp. (°C)", texts["mp"])
        form.addRow("Rf", ui_row(texts["rf"], QtWidgets.QLabel("Laufmittel"), texts["eluent"]))
        form.addRow("Drehwert", ui_row(texts["alpha"], QtWidgets.QLabel("°   c (g/100 mL)"), texts["conc"],
                                       QtWidgets.QLabel("l (dm)"), texts["path_dm"], QtWidgets.QLabel("in"), texts["rot_solvent"],
                                       QtWidgets.QLabel("bei (°C)"), texts["rot_temp"]))
        form.addRow("Evans", ui_row(texts["evans_dd"], QtWidgets.QLabel("ppm   c (mmol/L)"), texts["evans_c"],
                                    QtWidgets.QLabel("in"), texts["evans_solvent"], QtWidgets.QLabel("T (K)"), texts["evans_t"]))
        texts["evans_dd"].setToolTip(tr("Verschiebung des Lösungsmittel-Referenzsignals (Koaxialröhrchen) durch die "
                                     "paramagnetische Probe; diamagnetische Korrektur aus der Molmasse"))

        def update() -> None:
            self.sample = {**self.sample, "mass": mass.value(), "theo": theo.value(), **{k: w.text() for k, w in texts.items()}}
            t.setPlainText(self.characterisation_text())

        mass.valueChanged.connect(lambda _: update())
        theo.valueChanged.connect(lambda _: update())
        for w in texts.values():
            w.editingFinished.connect(update)
        lay = QtWidgets.QVBoxLayout(d)
        lay.addLayout(form)
        lay.addWidget(t)
        lay.addWidget(QtWidgets.QLabel("Probe, 1H, 13C, 19F, 31P, IR, UV/Vis, HRMS, Elementaranalyse, Fluoreszenz, HPLC/GC, TGA/DSC, PXRD, DLS und CV aus den offenen "
                                       "Auswertungen. Der Text ist bearbeitbar; eine Änderung oben erzeugt ihn neu."))
        b = QtWidgets.QDialogButtonBox()
        b.addButton("Kopieren", QtWidgets.QDialogButtonBox.ButtonRole.AcceptRole).clicked.connect(
            lambda: QtWidgets.QApplication.clipboard().setText(t.toPlainText()))
        b.addButton(QtWidgets.QDialogButtonBox.StandardButton.Close).clicked.connect(d.close)
        lay.addWidget(b)
        d.show()
        self._char_dialog = d

    def substances(self) -> None:
        from .substance_view import SubstanceDialog

        dialog = SubstanceDialog(self)
        dialog.exec()
        dialog.deleteLater()
