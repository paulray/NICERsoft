"""Tests for scripts/findffdoterrs.py."""

import importlib.util
import os

import astropy.io.fits as pyfits
import numpy as np
import pytest

SCRIPT = os.path.join(
    os.path.dirname(__file__), os.pardir, "scripts", "findffdoterrs.py"
)
spec = importlib.util.spec_from_file_location("findffdoterrs", SCRIPT)
fde = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fde)

F0_TRUE = 10.0
F1_TRUE = -1e-11
SPAN = 2e5


def profile(phases):
    """Two-harmonic pulse profile with maximum 1.8."""
    return 1 + 0.5 * np.cos(2 * np.pi * phases) + 0.3 * np.cos(4 * np.pi * phases)


def simulate(rng, nphot, span=SPAN, f0=F0_TRUE, f1=F1_TRUE):
    """Pulsed photon times evenly spread over [-span/2, span/2], by rejection."""
    out = []
    n = 0
    while n < nphot:
        t = rng.uniform(-span / 2, span / 2, 4 * nphot)
        ph = f0 * t + 0.5 * f1 * t**2
        t = t[rng.uniform(0, 1.8, t.size) < profile(ph % 1)]
        out.append(t)
        n += t.size
    return np.sort(np.concatenate(out)[:nphot])


def test_fourier_profile_derivatives():
    rng = np.random.default_rng(0)
    phases = rng.uniform(0, 1, 1000)
    # Compare the analytic profile derivatives with finite differences of the
    # same Fourier series
    f, df, d2f = fde.fourier_profile(phases, nharm=3)
    k = 2 * np.pi * np.arange(1, 4)
    a = 2 * np.cos(np.outer(k, phases)).mean(1)
    b = 2 * np.sin(np.outer(k, phases)).mean(1)

    def prof(p):
        return 1 + (a * np.cos(np.outer(p, k)) + b * np.sin(np.outer(p, k))).sum(1)

    eps = 1e-5
    np.testing.assert_allclose(f, prof(phases))
    np.testing.assert_allclose(
        df, (prof(phases + eps) - prof(phases - eps)) / (2 * eps), rtol=1e-6, atol=1e-6
    )
    np.testing.assert_allclose(
        d2f,
        (prof(phases + eps) - 2 * prof(phases) + prof(phases - eps)) / eps**2,
        rtol=1e-3,
        atol=1e-3,
    )


def test_fit_recovers_truth_from_offset_start():
    rng = np.random.default_rng(2)
    t = simulate(rng, 20000)
    f0, f1, cov, logl, niter = fde.fit_f0f1(t, F0_TRUE + 1e-7, F1_TRUE + 2e-12)
    err = np.sqrt(np.diag(cov))
    assert niter < 20
    assert abs(f0 - F0_TRUE) < 4 * err[0]
    assert abs(f1 - F1_TRUE) < 4 * err[1]
    # Moving the start should not change the answer
    f0b, f1b, _, _, _ = fde.fit_f0f1(t, F0_TRUE - 1e-7, F1_TRUE - 2e-12)
    assert abs(f0b - f0) < 1e-3 * err[0]
    assert abs(f1b - f1) < 1e-3 * err[1]


def test_uncertainties_match_monte_carlo():
    """The quoted errors should match the scatter of fits to simulated data.

    Without marginalising over the absolute phase, the F1 error is about 1.6
    times too small and the F1 pull scatter is ~1.6, which this test rejects.
    """
    rng = np.random.default_rng(1)
    ntrial = 150
    pulls = np.empty((ntrial, 2))
    for i in range(ntrial):
        t = simulate(rng, 10000)
        g0 = F0_TRUE + 2e-7 * rng.normal()
        g1 = F1_TRUE + 3e-12 * rng.normal()
        f0, f1, cov, _, _ = fde.fit_f0f1(t, g0, g1)
        pulls[i] = (np.array([f0 - F0_TRUE, f1 - F1_TRUE])) / np.sqrt(np.diag(cov))
    # With 150 trials, the standard deviation of the pulls is known to ~6%
    std = pulls.std(axis=0)
    assert np.all(std > 0.8), std
    assert np.all(std < 1.3), std
    assert np.all(np.abs(pulls.mean(axis=0)) < 4 / np.sqrt(ntrial)), pulls.mean(0)


def test_read_bestprof(tmp_path):
    bp = tmp_path / "test.bestprof"
    bp.write_text(
        "# Input file       =  test.events\n"
        "# Epoch_topo       =  N/A\n"
        "# Epoch_bary (MJD) =  58000.123456789012\n"
        "# P_topo (ms)      =  N/A\n"
        "# P_bary (ms)      =  100.000123    +/- 1.2e-06\n"
        "# P'_bary (s/s)    =  1.5e-13       +/- 2e-15\n"
        "# P''_bary (s/s^2) =  0             +/- 0\n"
    )
    epoch, p0, p1 = fde.read_bestprof(str(bp))
    assert epoch == 58000.123456789012
    assert p0 == pytest.approx(0.100000123)
    assert p1 == 1.5e-13


def test_main_end_to_end(tmp_path, capsys):
    rng = np.random.default_rng(3)
    t = simulate(rng, 5000, span=1e5)
    mjdrefi, mjdreff = 56658, 0.000777592592592593
    tmid = 2e8  # MET of the nominal middle of the data span
    # The script puts PEPOCH midway between the first and last photons
    pepoch = mjdrefi + (mjdreff + (tmid + 0.5 * (t.min() + t.max())) / 86400.0)

    cols = [pyfits.Column(name="TIME", format="D", array=t + tmid)]
    hdu = pyfits.BinTableHDU.from_columns(cols, name="EVENTS")
    hdu.header.update(TIMESYS="TDB", MJDREFI=mjdrefi, MJDREFF=mjdreff, TIMEZERO=0.0)
    evfile = tmp_path / "sim.evt"
    pyfits.HDUList([pyfits.PrimaryHDU(), hdu]).writeto(evfile)

    # bestprof epoch at the start of the data, period slightly off
    epoch0 = mjdrefi + (mjdreff + (tmid - 0.5e5) / 86400.0)
    f0_start = F0_TRUE - 0.5e5 * F1_TRUE + 2e-7
    bp = tmp_path / "sim.bestprof"
    bp.write_text(
        f"# Epoch_bary (MJD) =  {epoch0!r}\n"
        f"# P_bary (ms)      =  {1000 / f0_start!r}  +/- 0\n"
        f"# P'_bary (s/s)    =  {-F1_TRUE / f0_start**2!r}  +/- 0\n"
    )

    fde.main([str(evfile), str(bp)])
    out = (tmp_path / "sim_f0f1.out").read_text().split("\n")
    assert out[0].split()[0] == "PEPOCH"
    assert float(out[0].split()[1]) == pytest.approx(pepoch, abs=1e-9)
    _, f0, f0err = out[1].split()
    _, f1, f1err = out[2].split()
    assert abs(float(f0) - F0_TRUE) < 4 * float(f0err)
    assert abs(float(f1) - F1_TRUE) < 4 * float(f1err)
    assert (tmp_path / "sim_f0f1.png").exists()
    assert "Best fit F0, F1" in capsys.readouterr().out


def test_rejects_topocentric_events(tmp_path):
    hdu = pyfits.BinTableHDU.from_columns(
        [pyfits.Column(name="TIME", format="D", array=np.arange(10.0))]
    )
    hdu.header.update(TIMESYS="TT", MJDREFI=56658, MJDREFF=0.0)
    evfile = tmp_path / "topo.evt"
    pyfits.HDUList([pyfits.PrimaryHDU(), hdu]).writeto(evfile)
    with pytest.raises(SystemExit):
        fde.main([str(evfile), "unused.bestprof"])


@pytest.mark.parametrize(
    "name, base",
    [
        ("a/b/ni123.evt", "a/b/ni123"),
        ("ni123.evt.gz", "ni123"),
        ("ni123.fits", "ni123"),
        ("ni123.events", "ni123.events"),
    ],
)
def test_default_basename(name, base):
    assert fde.default_basename(name) == base
