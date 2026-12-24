"""Neue Version von GitHub laden, prüfen und das Installationsprogramm starten (nur in der installierten Windows-Fassung)."""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import urllib.request
from pathlib import Path

RELEASES_API = "https://api.github.com/repos/wrdmra/Peakwerk/releases/latest"
DOWNLOADS = "https://github.com/wrdmra/Peakwerk/releases/download/"
SETUP = "peakwerk-setup.exe"


def installable() -> bool:
    """Mit dem Installationsprogramm eingerichtet? Zip-Ordner und Quelltext bekämen sonst eine zweite Installation."""
    return sys.platform == "win32" and getattr(sys, "frozen", False) and any(Path(sys.executable).parent.glob("unins*.exe"))


def latest(timeout: float = 3) -> dict:
    """Angaben zum neuesten Release; ohne Token und ohne Benutzerdaten."""
    req = urllib.request.Request(RELEASES_API, headers={"User-Agent": "Peakwerk", "Accept": "application/vnd.github+json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.load(r)


def download(folder: Path, progress) -> Path | None:
    """Installationsprogramm des neuesten Releases nach ``folder``. ``progress(Bytes, gesamt)`` bricht mit False ab
    (dann None). ValueError, wenn es fehlt oder die Prüfsumme von GitHub nicht passt."""
    asset = next((a for a in latest(15).get("assets", []) if a.get("name") == SETUP), None)
    if asset is None:
        raise ValueError("Zu dieser Version gibt es noch kein Installationsprogramm. Bitte später noch einmal versuchen.")
    url, digest = str(asset["browser_download_url"]), str(asset.get("digest") or "")
    if not url.startswith(DOWNLOADS) or not digest.startswith("sha256:"):
        raise ValueError("Das Installationsprogramm lässt sich nicht prüfen und wurde nicht geladen.")
    folder.mkdir(parents=True, exist_ok=True)
    target, part = folder / SETUP, folder / (SETUP + ".part")
    sha, done = hashlib.sha256(), 0
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "Peakwerk"}), timeout=30) as r:
            with part.open("wb") as f:
                while block := r.read(1 << 18):
                    f.write(block)
                    sha.update(block)
                    done += len(block)
                    if not progress(done, int(asset["size"])):
                        return None
        if sha.hexdigest() != digest.removeprefix("sha256:").lower():
            raise ValueError("Die geladene Datei ist beschädigt (Prüfsumme falsch). Bitte noch einmal versuchen.")
        part.replace(target)
        return target
    finally:
        part.unlink(missing_ok=True)


def install(setup: Path) -> None:
    """Startet die Installation mit Fortschrittsfenster; ``/NEUSTART=1`` öffnet Peakwerk danach (tools/installer.iss)."""
    # das neu gestartete Programm erbt die Umgebung und darf sich nicht für einen Unterprozess des alten halten
    subprocess.Popen([str(setup), "/SILENT", "/NORESTART", "/CLOSEAPPLICATIONS", "/NEUSTART=1"],
                     env={**os.environ, "PYINSTALLER_RESET_ENVIRONMENT": "1"}, close_fds=True)
