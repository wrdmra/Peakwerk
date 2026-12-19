"""Fenster „Probe zuordnen“: Tabellen für Kohlenstoffe und Protonen aus 1H, 13C, DEPT, HSQC, HMBC, COSY."""

from __future__ import annotations

from ..i18n import tr, translated_items

from PySide6 import QtGui, QtWidgets

from .assign2d import SampleAssignment

MULT_COLORS = {"CH3": "#d6eaf8", "CH2": "#fadbd8", "CH": "#d5f5e3", "C": "#eeeeee"}


class AssignDialog(QtWidgets.QDialog):
    def __init__(self, parent: QtWidgets.QWidget, sample: str, r: SampleAssignment) -> None:
        super().__init__(parent)
        self.r = r
        self.setWindowTitle(tr(f"Zuordnung – {sample}"))
        self.resize(1100, 700)
        v = QtWidgets.QVBoxLayout(self)
        head = QtWidgets.QLabel(f"<b>{sample}</b> · verwendet: {', '.join(r.used)}<br>{r.formula_hint()}"
                                + "".join(f"<br><i>{n}</i>" for n in r.notes))
        head.setWordWrap(True)
        v.addWidget(head)
        tabs = QtWidgets.QTabWidget()
        v.addWidget(tabs)

        P = r.protons  # noqa: N806

        def hs(ix: list[int]) -> str:
            return ", ".join(f"{P[i].ppm:.2f}" for i in ix) or "—"

        ct = self._table(["δC", "Typ", "Quelle", "H direkt (HSQC)", "HMBC von H", "mögliche Gruppe"])
        for row, c in enumerate(r.carbons):
            self._row(ct, row, [f"{c.ppm:.2f}", c.mult, c.source, hs(c.protons), hs(c.hmbc), "; ".join(c.groups[:3])])
            ct.item(row, 1).setBackground(QtGui.QColor(MULT_COLORS.get(c.mult, "#ffffff")))
        tabs.addTab(ct, f"Kohlenstoffe ({len(r.carbons)})")

        pt = self._table(["δH", "Multiplett", "H", "C (HSQC)", "COSY-Partner", "HMBC zu C"])
        for row, p in enumerate(P):
            m = p.mult
            kind = m.kind + (" " + ", ".join(f"{j:.1f}" for j in m.js) + " Hz" if m.js else "")
            c = r.carbons[p.carbon] if p.carbon is not None else None
            self._row(pt, row, [f"{p.ppm:.2f}", kind, f"{m.nh:.1f}" if m.nh is not None else "",
                                f"{c.ppm:.2f} ({c.mult})" if c else "— (an Heteroatom?)", hs(p.cosy),
                                ", ".join(f"{r.carbons[i].ppm:.1f}" for i in p.hmbc) or "—"])
        tabs.addTab(pt, f"Protonen ({len(P)})")

        hint = QtWidgets.QLabel("Typ aus DEPT (wenn vorhanden), sonst aus dem editierten HSQC (CH2 negativ) bzw. aus "
                                "HSQC und Integralen. Protonen ohne HSQC-Kreuzpeak sitzen meist an O/N (OH, NH, COOH). "
                                "HMBC: 2–3 Bindungen, COSY: meist 3 Bindungen. Vorschläge, kein Beweis.")
        hint.setWordWrap(True)
        hint.setStyleSheet("color:#666")
        v.addWidget(hint)
        row = QtWidgets.QHBoxLayout()
        copy = QtWidgets.QPushButton("Als Text kopieren")
        copy.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(self.text()))
        close = QtWidgets.QPushButton("Schließen")
        close.clicked.connect(self.close)
        row.addStretch()
        row.addWidget(copy)
        row.addWidget(close)
        v.addLayout(row)

    @staticmethod
    def _table(headers: list[str]) -> QtWidgets.QTableWidget:
        t = QtWidgets.QTableWidget(0, len(headers))
        t.setHorizontalHeaderLabels(translated_items(headers))
        t.horizontalHeader().setStretchLastSection(True)
        t.verticalHeader().hide()
        t.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        return t

    @staticmethod
    def _row(t: QtWidgets.QTableWidget, row: int, vals: list[str]) -> None:
        if t.rowCount() <= row:
            t.setRowCount(row + 1)
        for c, val in enumerate(vals):
            t.setItem(row, c, QtWidgets.QTableWidgetItem(val))
        t.resizeColumnsToContents()

    def text(self) -> str:
        r = self.r
        lines = [r.text(), ""]
        for p in r.protons:
            c = r.carbons[p.carbon] if p.carbon is not None else None
            lines.append(f"δH {p.ppm:5.2f} ({p.mult.kind}, {p.mult.nh or 0:.0f}H)  C: {f'{c.ppm:.2f}' if c else '—':7}"
                         f"  COSY: {', '.join(f'{r.protons[i].ppm:.2f}' for i in p.cosy) or '—'}")
        return "\n".join(lines)
