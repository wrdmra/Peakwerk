"""peakwerk – Spektrenauswertung (NMR, IR) für den Laboralltag."""

__version__ = "2.18.0"

import os

# Vor dem ersten numpy-Import: Mit allen Kernen warten die Threads bei kleinen Matrizen vor allem aufeinander
# (Zellverfeinerung 24 s statt 4,5 s auf 12 Kernen).
os.environ.setdefault("OPENBLAS_NUM_THREADS", str(min(4, os.cpu_count() or 1)))
