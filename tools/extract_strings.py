"""Sammelt die deutschen Oberflächentexte (Knöpfe, Menüs, Beschriftungen) nach docs/copilot/strings_de.txt.
Aufruf: .venv\\Scripts\\python tools/extract_strings.py"""
import glob
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PAT = re.compile(r'(?:ui\.button|addAction|addMenu|addRow|QLabel|QCheckBox|QPushButton|QGroupBox|setText|setWindowTitle|ui\.muted|ui\.Section)'
                 r'\(\s*(?:(?:tr|translate)\(\s*)?f?"([^"{}\\]{2,120})"')


def strings() -> list[str]:
    found = set()
    for f in glob.glob(str(ROOT / "peakwerk/**/*.py"), recursive=True):
        if "vendor" in f or f.endswith("hilfe.py"):
            continue
        for m in PAT.finditer(Path(f).read_text(encoding="utf-8")):
            if re.search(r"[A-Za-zÄÖÜäöüß]{3}", m.group(1)):
                found.add(m.group(1))
    return sorted(found)


if __name__ == "__main__":
    out = ROOT / "docs/copilot/strings_de.txt"
    out.write_text("\n".join(strings()) + "\n", encoding="utf-8")
    print(len(strings()), "Texte nach", out)
