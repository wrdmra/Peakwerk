# aprogram – Spektrenauswertung für den Laboralltag

Desktop-Programm (Windows) für NMR- und IR-Spektren. Baut auf [wrdmra/nmr](https://github.com/wrdmra/nmr)
(Bruker-Verarbeitung) und [wrdmra/ir](https://github.com/wrdmra/ir) (IR-Analyse) auf.

## Herunterladen

Unter **Actions → Windows-Build → letzter Lauf → Artifacts** liegt `aprogram-windows.zip`
(bei Versionen `v…` auch unter **Releases**). Entpacken, `aprogram\aprogram.exe` starten – keine Installation nötig.

## NMR

- **Öffnen:** Probenordner (mit den Experimentnummern 1, 2, …) oder einzelnes Experiment wählen bzw. ins Fenster ziehen.
  Liegt `pdata/1` vor, wird das TopSpin-Spektrum gelesen; sonst (oder mit „Aus FID neu verarbeiten“) wird die FID
  verarbeitet: Exponentialfenster (LB), Zero-Filling, Fourier-Transformation, automatische Phase, Basislinie.
- **Ansehen:** Fenster aufziehen = Zoom, Doppelklick = ganzes Spektrum, Mausrad = Intensität, Strg+Mausrad = Zoom in x.
- **Verarbeitung:** Phase 0./1. Ordnung von Hand (Pivot: größter Peak) oder automatisch, Basislinie, Referenz
  (Klick auf Peak oder automatisch auf das Lösungsmittelsignal).
- **Peaks**, **Integrale** (Bereich ziehen, Wert eintragen = normieren), **Multipletts** (Bereich ziehen → s/d/t/q/dd/dt/…,
  J in Hz, H-Zahl) mit fertiger Zeile für den Experimentalteil.
- **Literatur:** Literaturdaten einfügen (`δ 7.21 (d, J = 8.1 Hz, 2H), …` oder 13C-Liste) → jedes Signal wird gesucht,
  bei 1H werden die Integrale verglichen, zusätzliche starke Signale gemeldet: *Verbindung bestätigt*,
  *Wahrscheinlich* oder *Passt nicht*.
- **Zuordnung:** Multipletts/Peaks typischen Strukturgruppen nach ihrer Verschiebung zuordnen (Lösungsmittel und Wasser erkannt).

2D-Spektren (COSY, HSQC, HMBC) werden noch nicht angezeigt.

## IR

CSV (auch deutsches Excel mit `;` und Dezimalkomma) oder JCAMP-DX öffnen, optional Summenformel, ATR-Korrektur und
Basislinie → Peaks mit Zuordnung und funktionelle Gruppen mit Wahrscheinlichkeit (Modell aus wrdmra/ir).

## Entwicklung

```bash
pip install -e .[dev]
pytest
python -m aprogram
```

Aufbau: `aprogram/nmr/core.py` und `literature.py` rechnen (ohne GUI, getestet), `aprogram/nmr/view.py` und
`aprogram/ir/view.py` sind die Oberflächen, `aprogram/app.py` das Hauptfenster.
**Neue Analysemethode:** Widget mit `title` und `open_path(path)` schreiben und in `MODULES` in `app.py` eintragen.
`aprogram/ir/vendor/` ist eine unveränderte Kopie aus wrdmra/ir (siehe README dort).
