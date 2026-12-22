#!/usr/bin/env python
"""Check radio / X-ray absolute phase alignment of one or more par files with PINT.

For each par file, compute the absolute pulse phase of a simulated X-ray photon
(infinite frequency; default 2025-01-01 00:00 UTC at the geocenter) and report:

  * TZR TOA: site, frequency, DM, DM delay, DMX bin coverage, START/FINISH coverage
  * how far the model is extrapolated from START/FINISH to the photon
  * the phase uncertainty at the photon implied by the par file
  * the size of any empirical terms (Wave, WaveX, IFunc, PiecewiseSpindown) over
    the data span, and how much each shifts the photon phase

With several par files, the phases are compared with the first one, both at the
photon and as a function of time.  A difference that is constant in time points to
the TZR TOA (DM, FD, template / fiducial point); one that grows points to the
spin, astrometric or binary parameters.

Uncertainty estimates (all in cycles):
  par errors : quoted 1-sigma errors propagated to phase(photon) - phase(TZR), added
               in quadrature.  Par files carry no covariances, so this is approximate.
  forecast   : idealized refit of offset+F0+F1(+...) to evenly spaced TOAs over
               START-FINISH with the par file's NTOA, TRES, ECORR and red noise,
               extrapolated to the photon.  Par files do not contain the red noise
               realization, so its full contribution is included as an error.
               If the TZR TOA is outside START-FINISH, the error of extrapolating to
               it is included too (as phase(photon) - phase(TZR)), since any phase
               error there shifts the zero point of every predicted phase.
  extrap     : max(par spin errors, forecast) (+) astrometry/binary/other par errors
  TZR DM     : DM-like errors at the TZR TOA.  A constant offset, not extrapolation.
None of these includes template/fiducial point differences between par files.

Example:
  check_phase_alignment.py nanograv.par 3pc.par --time 2025-01-01
"""

import argparse
import sys
import warnings

import astropy.units as u
import numpy as np
from astropy.time import Time
from loguru import logger

import pint.logging
from pint.models import get_model
from pint.models.chromatic_model import Chromatic
from pint.models.dispersion_model import Dispersion
from pint.models.frequency_dependent import FD
from pint.models.timing_model import DelayComponent
from pint.toa import get_TOAs_array

DAY = 86400.0
NICER_START = 57900.0  # roughly the start of NICER operations
CYCLE = u.dimensionless_unscaled
# components that only describe the fitted data (timing noise "whitening")
EMPIRICAL = ("Wave", "WaveX", "IFunc", "PiecewiseSpindown")
NGRID_EMPIRICAL = 500  # times over the data span at which empirical terms are evaluated


def wrap(x):
    """Wrap phase to [-0.5, 0.5)."""
    return (np.asarray(x, dtype=float) + 0.5) % 1.0 - 0.5


def circ_mean(x):
    return float(np.angle(np.mean(np.exp(2j * np.pi * np.asarray(x)))) / (2 * np.pi))


def make_photons(mjds, model, site):
    """Infinite-frequency events at UTC mjds (TDB if site is the barycenter)."""
    scale = "tdb" if site in ("@", "ssb", "bary", "barycenter") else "utc"
    mjds = np.atleast_1d(np.asarray(mjds, dtype=float))
    return get_TOAs_array(
        Time(
            np.floor(mjds),
            mjds % 1.0,
            format="pulsar_mjd" if scale == "utc" else "mjd",
            scale=scale,
        ),
        obs=site,
        freqs=np.inf * u.MHz,
        errors=1 * u.us,
        model=model,
        planets=bool(model.PLANET_SHAPIRO.value),
        include_bipm=None,
        bipm_version=None,
    )


def par_value(model, name):
    """Float value of a top-level parameter, or None if missing."""
    p = getattr(model, name, None)
    v = getattr(p, "value", None)
    try:
        return None if v is None else float(v)
    except (TypeError, ValueError):
        return None


def to_cycles(derivative, uncertainty):
    return (derivative * uncertainty).to_value(
        CYCLE, equivalencies=u.dimensionless_angles()
    )


def has_error(par):
    """True if the parameter has a usable (positive, scalar) uncertainty."""
    err = getattr(par, "uncertainty_value", None)
    return err is not None and np.ndim(err) == 0 and err > 0


class Report:
    """Print lines and remember the warnings for the summary."""

    def __init__(self):
        self.warnings = []
        self.fatal = []  # warnings that make the verdict DANGER whatever the errors

    def line(self, label, text):
        print(f"  {label:<21s} {text}")

    def warn(self, text, fatal=False):
        """Print a warning; fatal ones force a DANGER verdict."""
        self.warnings.append(text)
        if fatal:
            self.fatal.append(text)
        print(f"  *** WARNING: {text}")


def check_tzr(model, tz, start, finish, rep):
    """Print TZR diagnostics.  Returns (radio delay, its error) at the TZR TOA in cycles."""
    f0 = model.F0.quantity
    mjd = float(tz.table["mjd_float"][0])  # the value PINT uses to select DMX bins
    freq = tz.table["freq"].quantity[0]
    finite = np.isfinite(freq)
    rep.line(
        "TZRMJD",
        f"{model.TZRMJD.value:.10f}  site={model.TZRSITE.value}  "
        f"freq={freq.to_value(u.MHz):.3f} MHz",
    )

    if start is not None and mjd < start:
        rep.warn(f"TZRMJD is {start - mjd:.1f} d BEFORE START ({start:.1f})")
    if finish is not None and mjd > finish:
        rep.warn(f"TZRMJD is {mjd - finish:.1f} d AFTER FINISH ({finish:.1f})")

    # DM and delay, by component.  Components without delay functions (e.g. DMJUMP)
    # only affect wideband DM data, not the phase.
    total_dm, total_delay = 0.0, 0.0 * u.s
    for name, comp in model.components.items():
        if isinstance(comp, Dispersion) and comp.delay_funcs_component:
            dm = comp.dm_value(tz)[0].to_value(u.pc / u.cm**3)
            delay = sum(f(tz)[0] for f in comp.delay_funcs_component).to(u.s)
            total_dm += dm
            total_delay += delay
            rep.line(
                f"  {name}", f"DM = {dm:+.6f}  delay = {delay.to_value(u.ms):+.6f} ms"
            )
    rep.line("Total DM at TZR", f"{total_dm:.6f} pc/cm^3")
    rep.line(
        "DM delay at TZR",
        f"{total_delay.to_value(u.ms):.6f} ms = "
        f"{(total_delay * f0).to_value(CYCLE):.5f} cycles",
    )
    for name, comp in model.components.items():
        if isinstance(comp, (FD, Chromatic)):
            delay = sum(f(tz)[0] for f in comp.delay_funcs_component).to(u.s)
            total_delay += delay
            rep.line(
                f"{name} delay at TZR",
                f"{delay.to_value(u.us):+.3f} us = "
                f"{(delay * f0).to_value(CYCLE):+.5f} cycles",
            )
    if not finite:
        rep.line("", "TZR is at infinite frequency: DM does not affect the phase")

    if finite:
        # phase shift per unit DM at the TZR frequency
        bfreq = model.barycentric_radio_freq(tz)
        disp = next(
            (c for c in model.components.values() if isinstance(c, Dispersion)), None
        )
        # A solar wind component alone (e.g. from SOLARN0 or NE_SW) is not an
        # interstellar DM, so it does not count
        ism = [
            c
            for c in model.components.values()
            if isinstance(c, Dispersion)
            and c.delay_funcs_component
            and not type(c).__name__.startswith("SolarWind")
        ]
        ism_dm = sum(float(c.dm_value(tz)[0].to_value(u.pc / u.cm**3)) for c in ism)
        if not ism:
            rep.warn(
                "no DM in the model but the TZR TOA is at finite frequency",
                fatal=True,
            )
        elif ism_dm == 0.0:
            rep.warn(
                "DM is zero in the model but the TZR TOA is at finite frequency",
                fatal=True,
            )
        per_dm = 0.0
        if disp is not None:
            unit_dm = np.ones(1) * u.pc / u.cm**3
            per_dm = (disp.dispersion_time_delay(unit_dm, bfreq)[0] * f0).to_value(
                CYCLE
            )
            rep.line(
                "DM sensitivity",
                f"0.001 pc/cm^3 at the TZR = {per_dm * 1e-3:.5f} cycles",
            )
        check_dmx(model, mjd, per_dm, rep)

    if any(p.startswith("JUMP") and getattr(model, p).value for p in model.params):
        rep.line(
            "JUMPs",
            "present; PINT applies none selected by flag to the TZR TOA, so it "
            "must belong to the un-JUMPed reference system",
        )

    # errors of chromatic parameters, which act only through the TZR TOA
    var = 0.0
    if finite:
        delay = model.delay(tz)
        for name, comp in model.components.items():
            if (
                not isinstance(comp, (Dispersion, FD, Chromatic))
                or not comp.delay_funcs_component
            ):
                continue
            for p in comp.params:
                if p.startswith(("DMXR", "CMXR")) or not has_error(getattr(comp, p)):
                    continue
                try:
                    d = model.d_phase_d_param(tz, delay, p)[0]
                except (AttributeError, KeyError, NotImplementedError):
                    continue
                var += to_cycles(d, getattr(comp, p).uncertainty) ** 2
    return float((total_delay * f0).to_value(CYCLE)), float(np.sqrt(var))


def check_dmx(model, mjd, per_dm, rep):
    """Is the TZR TOA in a DMX bin, and if not, how much would that matter?"""
    comp = model.components.get("DispersionDMX")
    bins = []
    if comp is not None:
        for i in comp.get_indices():
            r1, r2 = (
                float(getattr(comp, f"{k}_{i:04d}").value) for k in ("DMXR1", "DMXR2")
            )
            par = getattr(comp, f"DMX_{i:04d}")
            err = f" +/- {par.uncertainty_value:.6f}" if has_error(par) else ""
            bins.append(
                (
                    r1,
                    r2,
                    float(par.value),
                    f"DMX_{i:04d} [{r1:.3f}, {r2:.3f}] = {par.value:+.6f}{err}",
                )
            )
    # a single placeholder bin with zero value is not a DMX model
    if not bins or all(b[2] == 0 for b in bins):
        rep.line("DMX", "no DMX in this model")
        return
    rep.line(
        "DMX",
        f"{len(bins)} bins covering {min(b[0] for b in bins):.1f} - {max(b[1] for b in bins):.1f}",
    )
    inside = [b for b in bins if b[0] <= mjd <= b[1]]
    for b in inside:
        rep.line("DMX bin at TZR", b[3])
    if len(inside) > 1:
        rep.warn("TZRMJD is in more than one DMX bin; PINT adds their values")
    if inside:
        return
    rep.warn("TZRMJD is NOT in any DMX bin: its DM is only the base DM")
    before = max((b for b in bins if b[1] < mjd), key=lambda b: b[1], default=None)
    after = min((b for b in bins if b[0] > mjd), key=lambda b: b[0], default=None)
    for which, b in (("before", before), ("after", after)):
        if b is not None:
            gap = mjd - b[1] if which == "before" else b[0] - mjd
            rep.line(
                f"  nearest {which}",
                f"{b[3]}, {gap:.2f} d away; "
                f"using it would change the phase by {abs(b[2] * per_dm):.4f} cycles",
            )


def par_errors(model, photon, tz):
    """1-sigma phase errors (cycles) at one TOA relative to another, by parameter.

    Chromatic parameters are left out: check_tzr handles them.
    """
    chromatic = {
        p
        for c in model.components.values()
        if isinstance(c, (Dispersion, FD, Chromatic))
        for p in c.params
    }
    d_photon, d_tz = model.delay(photon), model.delay(tz)
    errors, skipped = {}, []
    for p in model.params:
        par = getattr(model, p)
        # JUMPs and PHOFF describe the TOAs, not the photon
        if (
            p in chromatic
            or p.startswith(("JUMP", "PHOFF", "TZR"))
            or not has_error(par)
        ):
            continue
        try:
            diff = (
                model.d_phase_d_param(photon, d_photon, p)[0]
                - model.d_phase_d_param(tz, d_tz, p)[0]
            )
            errors[p] = abs(float(to_cycles(diff, par.uncertainty)))
        except (AttributeError, KeyError, NotImplementedError):
            skipped.append(p)
    return errors, skipped


def is_spin(p):
    return p[0] == "F" and p[1:].isdigit()


def forecast(model, start, finish, mjd, ref=None):
    """Phase error (cycles) at mjd of a GLS spin fit over [start, finish], or None.

    If ref is given, the error of phase(mjd) - phase(ref) instead.

    With beta the GLS estimate and r the red noise, the error is x.(beta_hat - beta) - r(mjd).
    """
    ntoa, tres = par_value(model, "NTOA"), par_value(model, "TRES")
    if start is None or finish is None or not ntoa or not tres or finish <= start:
        return None
    # one averaged TOA every two weeks, or fewer if there are fewer TOAs
    n = int(np.clip(min((finish - start) / 14.0, ntoa), 10, 1000))
    ecorr = [par_value(model, p) for p in model.params if p.startswith("ECORR")]
    ecorr = np.median([e for e in ecorr if e] or [0.0])
    white = np.hypot(tres * np.sqrt(n / ntoa), ecorr) * 1e-6  # s

    targets = [mjd] if ref is None else [mjd, ref]
    sign = np.array([1.0, -1.0])[: len(targets)]
    t = np.append(np.linspace(start, finish, n), targets)
    span = t.max() - t.min()
    kernel = np.zeros((len(t), len(t)))
    red = model.components.get("PLRedNoise")
    if red is not None:
        amp, gam = red.get_plc_vals()[:2]
        # periods up to 5x the full span; longer ones are absorbed by the spin fit
        f = np.arange(1, 301) / (5 * span * DAY)
        fyr = 1 / (365.25 * DAY)
        psd = amp**2 / (12 * np.pi**2) * fyr ** (gam - 3) * f**-gam
        arg = 2 * np.pi * np.outer((t - t.min()) * DAY, f)
        basis = np.hstack([np.sin(arg), np.cos(arg)]) * np.sqrt(np.tile(psd * f[0], 2))
        kernel = basis @ basis.T

    # fitted polynomial: offset plus every fitted spin term (at least F0 and F1)
    nspin = max([2] + [int(p[1:]) + 1 for p in model.free_params if is_spin(p)])
    x = np.vander((t - 0.5 * (start + finish)) / (0.5 * (finish - start)), nspin + 1)
    cinv = np.linalg.inv(kernel[:n, :n] + white**2 * np.eye(n))
    # weights w such that the prediction from TOAs y is w.y
    w = sign @ x[n:] @ np.linalg.solve(x[:n].T @ cinv @ x[:n], x[:n].T @ cinv)
    var = (
        w @ (kernel[:n, :n] + white**2 * np.eye(n)) @ w
        - 2 * w @ kernel[:n, n:] @ sign
        + sign @ kernel[n:, n:] @ sign
    )
    return float(np.sqrt(max(var, 0.0)) * model.F0.value)


def check_extrapolation(model, photon, tz, mjd, start, finish, args, rep):
    """Print extrapolation diagnostics; returns (extrapolation days, sigma, verdict)."""
    days = None
    if start is None or finish is None:
        rep.warn("START/FINISH missing: cannot tell how far the model is extrapolated")
    else:
        span = finish - start
        days = max(mjd - finish, start - mjd, 0.0)
        rep.line(
            "Data span",
            f"START {start:.1f} - FINISH {finish:.1f} ({span:.0f} d = {span / 365.25:.2f} yr)",
        )
        if days > 0:
            edge = "after FINISH" if mjd > finish else "before START"
            rep.line(
                "Extrapolation",
                f"photon is {days:.1f} d ({days / 365.25:.2f} yr) {edge} "
                f"= {100 * days / span:.0f}% of the data span",
            )
            if days > 0.5 * span:
                rep.warn("extrapolating by more than half of the data span")
        else:
            rep.line("Extrapolation", "none: photon is inside START - FINISH")

    # Extrapolation to the TZR TOA matters as much: it sets the phase zero point
    tzr_mjd = float(tz.table["mjd_float"][0])
    tzr_days = 0.0 if days is None else max(tzr_mjd - finish, start - tzr_mjd, 0.0)
    if tzr_days > 0:
        edge = start if tzr_mjd < start else finish
        rep.line(
            "TZR extrapolation",
            f"TZR is {tzr_days:.1f} d ({tzr_days / 365.25:.2f} yr) "
            f"{'before START' if tzr_mjd < start else 'after FINISH'} = {100 * tzr_days / span:.0f}% of the data span",
        )
        if tzr_days > 0.5 * span:
            rep.warn(
                "the model is extrapolated to the TZR TOA by more than half of the data span"
            )
        tzr_par = np.sqrt(
            sum(
                v**2
                for v in par_errors(model, tz, make_photons(edge, model, args.site))[
                    0
                ].values()
            )
        )
        tzr_fc = forecast(model, start, finish, tzr_mjd)
        rep.line(
            "  error at TZR",
            f"par errors from data edge {tzr_par:.5f}, forecast "
            + ("not available" if tzr_fc is None else f"{tzr_fc:.5f}")
            + " cycles (included in the total below)",
        )

    if days is None or days > 0 or tzr_days > 0:
        empirical = [c for c in EMPIRICAL if c in model.components]
        if empirical:
            rep.warn(
                f"{', '.join(empirical)} only describes the fitted data; do not trust it when extrapolated"
            )
        nmax = max(
            int(p[1:]) for p in model.params if is_spin(p) and getattr(model, p).value
        )
        if nmax > 2:
            rep.warn(
                f"spin terms up to F{nmax}: High derivatives often just whiten timing noise "
                "and extrapolate badly"
            )

    errors, skipped = par_errors(model, photon, tz)
    spin = np.sqrt(sum(v**2 for p, v in errors.items() if is_spin(p)))
    other = np.sqrt(sum(v**2 for p, v in errors.items() if not is_spin(p)))
    top = sorted(errors.items(), key=lambda kv: -kv[1])[:5]
    rep.line("Par errors", f"spin {spin:.5f}  other {other:.5f} cycles")
    if top:
        rep.line("  largest terms", "  ".join(f"{p}:{v:.5f}" for p, v in top))
    if skipped:
        rep.line("  not propagated", " ".join(skipped))
    fc = forecast(model, start, finish, mjd, ref=tzr_mjd if tzr_days > 0 else None)
    red = "with" if "PLRedNoise" in model.components else "WITHOUT"
    if fc is None:
        rep.line("Forecast", "not available (needs START, FINISH, NTOA and TRES)")
    else:
        rep.line("Forecast", f"{fc:.5f} cycles ({red} red noise)")
    if red == "WITHOUT":
        rep.line(
            "Red noise",
            "none in this par file; any real timing noise is not in these errors",
        )

    sigma = float(np.hypot(max(spin, fc or 0.0), other))
    us = sigma / model.F0.value * 1e6
    missing = [p for p in ("F0", "F1") if p not in errors]
    if missing:
        rep.warn(
            f"no uncertainty for {', '.join(missing)}: extrapolation error is a lower limit"
        )
    if sigma >= args.danger or rep.fatal:
        verdict = "DANGER"
    elif missing or days is None:
        verdict = "UNKNOWN"
    elif sigma >= args.caution or (
        red == "WITHOUT" and max(days, tzr_days) > 0.5 * (finish - start)
    ):
        verdict = "CAUTION"
    else:
        verdict = "OK"
    rep.line(
        "Total error",
        f"{sigma:.5f} cycles ({us:.2f} us) -> {verdict} "
        f"(caution {args.caution}, danger {args.danger})",
    )
    for text in rep.fatal:
        rep.line("", f"DANGER because: {text}")
    return days, sigma, verdict


def fmt_time(seconds, sign=False):
    """Time in us, ms or s, whichever reads best."""
    a = abs(seconds)
    scale, unit = (1.0, "s") if a >= 1 else (1e3, "ms") if a >= 1e-3 else (1e6, "us")
    return f"{seconds * scale:{'+' if sign else ''}.4g} {unit}"


def term_phase(model, comp, toas):
    """Phase (cycles) that one component adds to the model at toas."""
    delay = model.delay(toas)
    if isinstance(comp, DelayComponent):
        d = u.Quantity([f(toas, delay) for f in comp.delay_funcs_component]).sum(0)
        return -np.asarray((d * model.F0.quantity).to_value(CYCLE), dtype=float)
    ph = u.Quantity([f(toas, delay) for f in comp.phase_funcs_component]).sum(0)
    return np.asarray(ph.to_value(CYCLE), dtype=float)


def describe_empirical(name, comp):
    """Summary of an empirical component's parameters, and its own time range."""
    if name == "Wave":
        period = 2 * np.pi / float(comp.WAVE_OM.value)  # days
        amps = [
            (k, float(np.hypot(*getattr(comp, f"WAVE{k}").value)))
            for k in range(1, comp.num_wave_terms + 1)
        ]
        top = sorted(amps, key=lambda ka: -ka[1])[:3]
        text = (
            f"{len(amps)} harmonics of P = {period:.1f} d; largest "
            + ", ".join(f"WAVE{k} {fmt_time(a)} (P={period / k:.0f} d)" for k, a in top)
            + f"; sum of amplitudes {fmt_time(sum(a for _, a in amps))}"
        )
        return text, None
    if name == "WaveX":
        terms = []
        for i in comp.get_indices():
            f = float(getattr(comp, f"WXFREQ_{i:04d}").value)  # 1/d
            a = np.hypot(
                float(getattr(comp, f"WXSIN_{i:04d}").value),
                float(getattr(comp, f"WXCOS_{i:04d}").value),
            )
            terms.append((i, f, a))
        top = sorted(terms, key=lambda t: -t[2])[:3]
        text = (
            f"{len(terms)} sinusoids, periods {1 / max(t[1] for t in terms):.0f}-"
            f"{1 / min(t[1] for t in terms):.0f} d; largest "
            + ", ".join(f"WX_{i:04d} {fmt_time(a)} (P={1 / f:.0f} d)" for i, f, a in top)
            + f"; sum of amplitudes {fmt_time(sum(t[2] for t in terms))}"
        )
        return text, None
    if name == "IFunc":
        x, y = np.array(
            [getattr(comp, f"IFUNC{k}").value for k in range(1, comp.num_terms + 1)],
            dtype=float,
        ).T
        kind = {0: "piecewise constant", 2: "linear"}.get(int(comp.SIFUNC.value), "?")
        text = (
            f"{len(x)} knots, MJD {x.min():.1f}-{x.max():.1f}, {kind}; knot values rms "
            f"{fmt_time(np.sqrt(np.mean(y**2)))}, min {fmt_time(y.min(), True)}, "
            f"max {fmt_time(y.max(), True)}"
        )
        return text, (x.min(), x.max())
    if name == "PiecewiseSpindown":
        idx = sorted(set(comp.pwsol_indices))
        r1 = [float(getattr(comp, f"PWSTART_{i}").value) for i in idx]
        r2 = [float(getattr(comp, f"PWSTOP_{i}").value) for i in idx]
        text = f"{len(idx)} piece(s) covering MJD {min(r1):.1f}-{max(r2):.1f}; zero outside them"
        return text, (min(r1), max(r2))
    return "", None


def check_empirical(model, photon, tz, mjd, start, finish, args, rep):
    """Print the size of each empirical term over the data and at the photon."""
    f0 = model.F0.value
    tzr_mjd = float(tz.table["mjd_float"][0])
    rep.line("", "values are each term's phase contribution, as time (cycles/F0)")
    for name in EMPIRICAL:
        comp = model.components.get(name)
        if comp is None:
            continue
        try:
            text, own = describe_empirical(name, comp)
        except (AttributeError, TypeError, ValueError) as e:
            text, own = f"(could not read parameters: {e})", None
        rep.line(name, text)
        lo, hi = (start, finish) if None not in (start, finish) else (own or (None, None))
        try:
            if lo is not None and hi > lo:
                grid = term_phase(
                    model,
                    comp,
                    make_photons(np.linspace(lo, hi, NGRID_EMPIRICAL), model, args.site),
                )
                rep.line(
                    "  over data span" if None not in (start, finish) else "  over its range",
                    f"rms {fmt_time(np.sqrt(np.mean(grid**2)) / f0)}, "
                    f"min {fmt_time(grid.min() / f0, True)}, max {fmt_time(grid.max() / f0, True)} "
                    f"(peak-to-peak {np.ptp(grid):.5f} cycles)",
                )
            at_tz = term_phase(model, comp, tz)[0]
            at_ph = term_phase(model, comp, photon)[0]
        except Exception as e:  # report, but do not lose the rest of the analysis
            rep.line("", f"could not evaluate {name}: {type(e).__name__}: {e}")
            continue
        shift = at_ph - at_tz
        rep.line(
            "  at TZR, photon",
            f"{fmt_time(at_tz / f0, True)}, {fmt_time(at_ph / f0, True)}: "
            f"shifts the photon phase by {shift:+.5f} cycles",
        )
        if own is not None and not own[0] <= mjd <= own[1]:
            rep.line(
                "",
                f"photon is outside {name}'s range: "
                + ("it is held at its end value" if name == "IFunc" else "it is zero there"),
            )
        outside = None not in (start, finish) and not (
            start <= mjd <= finish and start <= tzr_mjd <= finish
        )
        if outside and abs(shift) >= args.caution:
            rep.warn(
                f"{name} shifts the photon phase by {shift:+.4f} cycles, but it is "
                "extrapolated beyond the data"
            )


def analyze(parfile, mjd, args):
    print(f"\n{'=' * 88}\n{parfile}\n{'=' * 88}")
    rep = Report()
    messages = []
    sink = logger.add(lambda m: messages.append(m.record["message"]), level="WARNING")
    try:
        model = get_model(parfile, allow_tcb=True, allow_T2=True)
        if "AbsPhase" not in model.components:
            rep.warn("no TZRMJD: absolute phase is undefined, skipping this file")
            return None
        photon = make_photons(mjd, model, args.site)
        tz = model.get_TZR_toa(photon)
        frac = float(model.phase(photon, abs_phase=True).frac[0].value) % 1.0

        rep.line(
            "Pulsar",
            f"{model.PSR.value}  F0={model.F0.value:.9f} Hz  EPHEM={model.EPHEM.value}  "
            f"CLOCK={model.CLOCK.value}  UNITS={model.UNITS.value}",
        )
        rep.line("PHOTON PHASE", f"{frac:.6f}   (MJD {mjd:.6f}, {args.site})")
        if "PhaseOffset" in model.components and model.PHOFF.value:
            rep.line(
                "PHOFF",
                f"{model.PHOFF.value:+.6f} cycles is included in the photon phase",
            )
        print("\n  -- TZR TOA --")
        start, finish = par_value(model, "START"), par_value(model, "FINISH")
        radio, dm_sigma = check_tzr(model, tz, start, finish, rep)
        rep.line(
            "TZR DM/FD error",
            f"{dm_sigma:.5f} cycles, constant offset (upper limit: ignores covariance)",
        )
        print("\n  -- Extrapolation --")
        days, sigma, verdict = check_extrapolation(
            model, photon, tz, mjd, start, finish, args, rep
        )
        if any(c in model.components for c in EMPIRICAL):
            print("\n  -- Empirical terms --")
            check_empirical(model, photon, tz, mjd, start, finish, args, rep)
    finally:
        logger.remove(sink)
    if messages:
        print("\n  -- PINT warnings --")
        for m in dict.fromkeys(messages):
            print(f"  {m}")
    return dict(
        par=parfile,
        model=model,
        phase=frac,
        start=start,
        finish=finish,
        days=days,
        sigma=sigma,
        radio=radio,
        dm_sigma=dm_sigma,
        verdict=verdict,
        nwarn=len(rep.warnings),
    )


def compare(results, mjd, args):
    """Compare every par file with the first one, at the photon and versus time."""
    ref = results[0]
    print(f"\n{'=' * 88}\nCOMPARISON (phase minus [0])\n{'=' * 88}")
    for i, r in enumerate(results):
        print(f"  [{i}] {r['par']}")
        if r["model"].PSR.value != ref["model"].PSR.value:
            print(
                f"      *** WARNING: PSR is {r['model'].PSR.value}, not {ref['model'].PSR.value}"
            )
        if abs(r["model"].F0.value - ref["model"].F0.value) > 1e-3:
            print(
                "      *** WARNING: F0 differs by more than 1 mHz; is this the same pulsar?"
            )

    lo = max(
        [r["start"] for r in results if r["start"] is not None], default=NICER_START
    )
    if lo >= mjd:
        lo = mjd - 1000.0
    grid = np.append(np.arange(lo, mjd, 15.0), mjd)
    for r in results:
        r["grid"] = np.asarray(
            r["model"]
            .phase(make_photons(grid, r["model"], args.site), abs_phase=True)
            .frac.value,
            dtype=float,
        )
        r["diff"] = wrap(r["grid"] - ref["grid"])

    print(
        "\n  Phase difference versus time (cycles; * = outside that file's START-FINISH)"
    )
    print(
        "         MJD  date      "
        + "".join(f"{f'[{i}]-[0]':>12s}" for i in range(1, len(results)))
    )
    for k in np.unique(np.linspace(0, len(grid) - 1, 12).astype(int)):
        cells = ""
        for r in results[1:]:
            out = (
                r["start"] is None
                or r["finish"] is None
                or not r["start"] <= grid[k] <= r["finish"]
            )
            cells += f"{r['diff'][k]:+11.5f}{'*' if out else ' '}"
        print(
            f"  {grid[k]:10.2f}  {Time(grid[k], format='mjd').strftime('%Y-%m-%d')}{cells}"
        )

    print()
    for i, r in enumerate(results[1:], 1):
        at_photon = r["diff"][-1]
        us = at_photon / ref["model"].F0.value * 1e6
        extrap = np.hypot(r["sigma"], ref["sigma"])
        total = np.sqrt(extrap**2 + r["dm_sigma"] ** 2 + ref["dm_sigma"] ** 2)
        good = abs(at_photon) < args.tolerance
        print(
            f"  [{i}]-[0] at photon: {at_photon:+.5f} cycles ({us:+.1f} us), expected error {total:.5f} -> "
            f"{'CONSISTENT' if good else 'INCONSISTENT'} (tolerance {args.tolerance})"
        )
        print(
            f"          difference in DM+FD+chromatic delay at the TZR TOAs: {r['radio'] - ref['radio']:+.5f} cycles "
            "(explains the offset if equal to it, for the same TZR TOA)"
        )
        if None in (r["start"], r["finish"], ref["start"], ref["finish"]):
            continue
        both = (grid >= max(r["start"], ref["start"])) & (
            grid <= min(r["finish"], ref["finish"])
        )
        if both.sum() < 3:
            print(
                "          data spans barely overlap: cannot separate a constant offset from drift"
            )
            continue
        offset = circ_mean(r["diff"][both])
        scatter = np.std(wrap(r["diff"][both] - offset))
        print(
            f"          constant offset over common data span {offset:+.5f} (rms variation {scatter:.5f}); "
            f"drift from there to photon {wrap(at_photon - offset):+.5f}"
        )


def parse_time(text):
    """MJD (UTC) from an MJD or an ISO date."""
    try:
        return float(text)
    except ValueError:
        return float(Time(text, scale="utc").mjd)


def get_parser():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "parfiles", nargs="+", help="par files; the first is the reference"
    )
    parser.add_argument(
        "--time",
        type=parse_time,
        default="2025-01-01",
        help="photon arrival time, ISO UTC or MJD (default: %(default)s)",
    )
    parser.add_argument(
        "--site",
        default="geocenter",
        help="PINT observatory for the photon (default: %(default)s; NICER is within 23 ms "
        "of it, which barely changes differences between par files)",
    )
    parser.add_argument(
        "--caution",
        type=float,
        default=0.01,
        help="extrapolation error, cycles (default: %(default)s)",
    )
    parser.add_argument(
        "--danger",
        type=float,
        default=0.05,
        help="extrapolation error, cycles (default: %(default)s)",
    )
    parser.add_argument(
        "--tolerance",
        type=float,
        default=0.02,
        help="largest phase difference called consistent, cycles (default: %(default)s)",
    )
    return parser


def main(argv=None):
    args = get_parser().parse_args(argv)

    pint.logging.setup(level="ERROR")
    warnings.filterwarnings("ignore")

    results, failed = [], []
    for parfile in args.parfiles:
        try:
            r = analyze(parfile, args.time, args)
        except Exception as e:  # one bad par file should not hide the others
            print(f"  *** ERROR: {type(e).__name__}: {e}")
            r = None
        if r is None:
            failed.append(parfile)
        else:
            results.append(r)

    if len(results) > 1:
        compare(results, args.time, args)

    print(
        f"\n{'=' * 88}\nSUMMARY  photon at MJD {args.time:.6f} ({args.site})\n{'=' * 88}"
    )
    print(
        "     phase     extrap(d)  extrap err  TZR DM err  verdict  warnings  par file"
    )
    for i, r in enumerate(results):
        days = "?" if r["days"] is None else f"{r['days']:.0f}"
        print(
            f"  [{i}] {r['phase']:.5f}  {days:>8s}  {r['sigma']:10.5f}  {r['dm_sigma']:10.5f}  "
            f"{r['verdict']:<7s}  {r['nwarn']:8d}  {r['par']}"
        )
    for parfile in failed:
        print(f"  FAILED: {parfile}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
