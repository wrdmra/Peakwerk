"""Gerätelokale Berichtsvorlagen und gemeinsame Formatierung."""
from dataclasses import asdict, dataclass
from datetime import date
import json
from pathlib import Path
import os
import tempfile


@dataclass
class ReportHead:
    organisation: str = ""
    group: str = ""
    address: str = ""
    operator: str = ""
    project: str = ""
    logo_path: str | None = None
    footer_text: str = ""
    show_date: bool = False
    show_page_numbers: bool = False

    def to_dict(self):
        return asdict(self)

    @classmethod
    def from_dict(cls, data):
        if not isinstance(data, dict):
            return cls()
        values = {key: value for key, default in asdict(cls()).items()
                  if type(value := data.get(key)) is type(default)
                  or (key == "logo_path" and isinstance(value, str))}
        return cls(**values)


def storage_path():
    from PySide6.QtCore import QStandardPaths
    return Path(QStandardPaths.writableLocation(QStandardPaths.StandardLocation.AppLocalDataLocation)) / "reportheads.json"


def _load():
    try:
        data = json.loads(storage_path().read_text(encoding="utf-8"))
        heads = data["templates"]
        if not isinstance(heads, dict) or not heads:
            raise ValueError()
        heads = {name: ReportHead.from_dict(value) for name, value in heads.items()}
        name = data.get("active")
        return heads, name if isinstance(name, str) and name in heads else None
    except (OSError, ValueError, TypeError, KeyError):
        return {"Standard": ReportHead()}, "Standard"


def _write(heads, name):
    path = storage_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as f:
        temporary = Path(f.name)
        try:
            json.dump({"templates": {k: v.to_dict() for k, v in heads.items()}, "active": name},
                      f, ensure_ascii=False, indent=2)
            f.close()
            os.replace(temporary, path)
        finally:
            f.close()
            temporary.unlink(missing_ok=True)


def load_all():
    return _load()[0]


def active_name():
    return _load()[1]


def active():
    heads, name = _load()
    return heads.get(name, ReportHead())


def save(name, head):
    heads, current = _load()
    heads[name] = head
    _write(heads, current)


def delete(name):
    heads, current = _load()
    heads.pop(name, None)
    if not heads:
        heads["Standard"] = ReportHead()
    _write(heads, current if current in heads else None)


def set_active(name):
    heads, _ = _load()
    if name is None or name in heads:
        _write(heads, name)


def lines(head, today=None):
    from .i18n import LANG, tr
    result = [head.organisation, head.group, *head.address.splitlines(),
              f"{tr('Bearbeiter')}: {head.operator}" if head.operator.strip() else "",
              f"{tr('Projekt')}: {head.project}" if head.project.strip() else ""]
    if head.show_date:
        result.append((today or date.today()).strftime("%Y-%m-%d" if LANG == "en" else "%d.%m.%Y"))
    return [line.strip() for line in result if line.strip()]


def footer(head, page, pages, today=None):
    from .i18n import tr
    return " · ".join(part for part in (head.footer_text.strip(),
                       f"{tr('Seite')} {page}/{pages}" if head.show_page_numbers else "") if part)


@dataclass(frozen=True)
class Logo:
    data: bytes
    extension: str
    width: int
    height: int


def logo(head):
    from .i18n import tr
    if not head.logo_path:
        return None, ""
    try:
        path = Path(head.logo_path)
        if path.suffix.lower() not in (".png", ".jpg", ".jpeg"):
            raise ValueError()
        with path.open("rb") as f:
            data = f.read(2 * 1024 * 1024 + 1)
        if len(data) > 2 * 1024 * 1024:
            return None, tr("Logo ist größer als 2 MB.")
        from PySide6.QtCore import QByteArray, QBuffer, QIODevice
        from PySide6.QtGui import QImageReader
        buffer = QBuffer()
        buffer.setData(QByteArray(data))
        buffer.open(QIODevice.OpenModeFlag.ReadOnly)
        reader = QImageReader(buffer)
        fmt = bytes(reader.format()).lower()
        size = reader.size()
        if fmt not in (b"png", b"jpeg") or not size.isValid() or size.width() * size.height() > 40_000_000:
            raise ValueError()
        img = reader.read()
        if img.isNull():
            raise ValueError()
        return Logo(data, "png" if fmt == b"png" else "jpg", img.width(), img.height()), ""
    except (OSError, ValueError, TypeError):
        return None, tr("Logo nicht lesbar (PNG/JPG).")
