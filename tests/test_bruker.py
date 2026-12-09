"""ppm-Achse aus bruker.py gegen nmrglue guess_udic + ppm_scale, mit den echten Daten aus tests/data."""

from pathlib import Path

import nmrglue as ng
import numpy as np
import pytest

from aprogram.nmr import bruker

DATA = Path(__file__).parent / "data"
SER = [p for p in sorted(p.parent for p in DATA.glob("*/acqus")) if (p / "ser").is_file()]
ONE_D = [p for p in sorted(p.parent for p in DATA.glob("*/acqus")) if (p / "fid").is_file()]


@pytest.mark.parametrize("exp", ONE_D + SER, ids=lambda p: p.name)
def test_ppm_wie_nmrglue(exp):
    dic, data = ng.bruker.read(str(exp))
    udic = ng.bruker.guess_udic(dic, data)
    dims = ((0, True), (1, False)) if data.ndim == 2 else ((0, False),)
    for dim, indirect in dims:
        assert np.allclose(bruker.ppm_scale(dic, data.shape[dim], indirect=indirect),
                           ng.fileiobase.uc_from_udic(udic, dim).ppm_scale(), rtol=0, atol=1e-12)
