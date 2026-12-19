import numpy as np
import pytest
from peakwerk import deconvolution as dc, peakfit

@pytest.mark.parametrize("centres", [[45], [43, 53], [35, 45, 55]])
def test_bandenanzahl(centres):
    x = np.linspace(0,100,701)
    rng = np.random.default_rng(14)
    y = .05+.0005*x + sum((1-.1*i)*peakfit._profile(x,c,7,.35,"voigt") for i,c in enumerate(centres))
    y += rng.normal(0,.002,len(x))
    result = dc.deconvolve(x,y,n_max=4)
    assert result.n == len(centres)
    assert [p["x0"] for p in result.best.params] == pytest.approx(centres,abs=.7)
    expected = [peakfit._area(1-.1*i,7,.35,"voigt") for i in range(len(centres))]
    assert [p["area"] for p in result.best.params] == pytest.approx(expected,rel=.05)
    assert all(np.isfinite(p["errors"]["area"]) for p in result.bands)

def test_region_noise_errors():
    rng = np.random.default_rng(51)
    x = np.linspace(0,100,401)
    y = .1+.001*x+rng.normal(0,.001,len(x))
    assert dc.deconvolve(x,y,n_max=3).n == 0
    z = y + peakfit._profile(x,50,5,.3,"voigt")
    r = dc.deconvolve(x[::-1],z[::-1],region=(30,70),n_max=2)
    assert r.n == 1 and np.all((r.x>=30)&(r.x<=70))
    with pytest.raises(ValueError):
        dc.deconvolve(x[:3],z[:3])

def test_echtes_ir_spektrum():
    from pathlib import Path
    from peakwerk.ir import irlib
    x,y,_=irlib.load(str(Path(__file__).parent/"data/ir/aceton.jdx"))
    r=dc.deconvolve(x,y,region=(1600,1800),n_max=5)
    assert 1<=r.n<=5
    assert np.max(abs(r.residual))<.02*np.ptp(r.y)


def test_mehrdeutige_banden():
    x=np.linspace(0,100,401)
    y=.02+.001*x+peakfit._profile(x,45,7,.35,"voigt")+.0155*peakfit._profile(x,53,7,.35,"voigt")
    y+=np.random.default_rng(42).normal(0,.01,len(x))
    result=dc.deconvolve(x,y,n_max=2)
    assert result.ranking[1].score-result.ranking[0].score<2
    assert "Bandenzahl nicht eindeutig." in result.warnings
