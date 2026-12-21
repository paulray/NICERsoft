#!/usr/bin/env python
"""Refine F0 and F1 from unbinned photon arrival times, with uncertainties.

Starting from a near-optimal solution (e.g. from PRESTO's ``prepfold``), the
spin frequency F0 and its derivative F1 are found by maximising the unbinned
log likelihood of the photon phases,

    log L = sum_i log f(phi_i),   phi_i = phi0 + F0 t_i + F1 t_i^2 / 2,

where the pulse profile f is the empirical Fourier-series density estimate

    f(phi) = 1 + sum_{k=1}^{m} [a_k cos(2 pi k phi) + b_k sin(2 pi k phi)],
    a_k = 2 <cos(2 pi k phi_i)>,  b_k = 2 <sin(2 pi k phi_i)>,

re-estimated from the photons at each trial solution. For weak signals
log L ~= Z^2_m / 2, so this is a Newton-Raphson maximisation of Z^2_m.

The uncertainties come from the inverse of the Fisher information (the negative
Hessian of log L). Because the profile is re-estimated at every trial, the
absolute pulse phase phi0 is a free parameter, so the Fisher matrix is computed
for (phi0, F0, F1) and phi0 is marginalised over. Leaving phi0 out
underestimates the F1 uncertainty by a factor of about 1.5 for evenly sampled
data, because phi0 and F1 are strongly correlated even when PEPOCH is at the
centre of the data span.

References
----------
Buccheri, R., et al. 1983, A&A, 128, 245 (the Z^2_m test)
de Jager, O. C., Raubenheimer, B. C., & Swanepoel, J. W. H. 1989, A&A, 221, 180
    (the H-test and the empirical Fourier-series profile estimate)
Ray, P. S., et al. 2011, ApJS, 194, 17 (unbinned maximum likelihood timing of
    photon data, with the profile as a phase probability density)
Kerr, M., et al. 2015, ApJ, 814, 128 (likelihood-based timing of Fermi LAT
    pulsars)
"""

import argparse
import os
import sys

import astropy.io.fits as pyfits
import numpy as np
from loguru import logger as log
from pint.eventstats import z2m
from scipy.linalg import LinAlgError, cho_factor, cho_solve

SECS_PER_DAY = 86400.0


def fourier_profile(phases, nharm=2):
    """Empirical Fourier-series pulse profile and its phase derivatives.

    Parameters
    ----------
    phases : numpy.ndarray
        Pulse phases, in cycles.
    nharm : int
        Number of harmonics to use.

    Returns
    -------
    f, df, d2f : numpy.ndarray
        The profile density
        ``f(phi) = 1 + sum_k [a_k cos(2 pi k phi) + b_k sin(2 pi k phi)]``,
        with ``a_k = 2 <cos(2 pi k phi)>`` and ``b_k = 2 <sin(2 pi k phi)>``,
        and its first and second derivatives with respect to phase (in
        cycles), evaluated at each phase.
    """
    f = np.ones_like(phases)
    df = np.zeros_like(phases)
    d2f = np.zeros_like(phases)
    for harm in range(1, nharm + 1):
        k = 2 * np.pi * harm
        ph = k * phases
        c = np.cos(ph)
        s = np.sin(ph)
        a = 2 * c.mean()
        b = 2 * s.mean()
        f += a * c + b * s
        df += (b * c - a * s) * k
        d2f -= (a * c + b * s) * k**2
    return f, df, d2f


def _scales(times):
    """Scale factors that make the (phi0, F0, F1) Fisher matrix well conditioned."""
    tscale = max(np.abs(times).max(), 1.0)
    return np.array([1.0, tscale, tscale**2])


def loglike_derivs(times, f0, f1, nharm=2):
    """Log likelihood with its gradient and Fisher information for (phi0, F0, F1).

    The profile is estimated from the photons at the trial (F0, F1) and then
    held fixed while differentiating.

    Parameters
    ----------
    times : numpy.ndarray
        Photon arrival times in seconds relative to PEPOCH (barycentric).
    f0, f1 : float
        Trial spin frequency (Hz) and frequency derivative (Hz/s).
    nharm : int
        Number of harmonics in the profile.

    Returns
    -------
    logl : float
        Log likelihood.
    grad : numpy.ndarray
        Gradient of ``logl`` with respect to (phi0, F0, F1).
    info : numpy.ndarray
        3x3 Fisher information matrix (negative Hessian of ``logl``) for
        (phi0, F0, F1).
    """
    phases = f0 * times + 0.5 * f1 * times**2
    f, df, d2f = fourier_profile(phases, nharm=nharm)
    if np.any(f <= 0):
        log.warning(
            "Fourier profile estimate is negative at some phases; "
            "try fewer harmonics. Clipping it."
        )
        f = np.maximum(f, 1e-6)
    logl = np.log(f).sum()
    g = df / f
    h = d2f / f - g**2
    # Rows: d(phase)/d(phi0, F0, F1)
    X = np.vstack([np.ones_like(times), times, 0.5 * times**2])
    grad = X @ g
    info = -(X * h) @ X.T
    return logl, grad, info


def _solve_scaled(info, rhs, times):
    """Solve ``info @ x = rhs`` via Cholesky, scaled for conditioning."""
    s = _scales(times)
    info_s = info / np.outer(s, s)
    try:
        cf = cho_factor(info_s)
    except LinAlgError:
        raise RuntimeError(
            "Likelihood is not at a local maximum (Hessian not negative "
            "definite): the starting F0/F1 are too far from the peak"
        )
    # info = S info_s S with S = diag(s), so info^-1 rhs = S^-1 info_s^-1 S^-1 rhs
    rhs = np.asarray(rhs, dtype=float)
    sc = s if rhs.ndim == 1 else s[:, None]
    return cho_solve(cf, rhs / sc) / sc


def fit_f0f1(times, f0, f1, nharm=2, maxiter=20, tol=1e-3):
    """Maximum likelihood F0 and F1, with phi0-marginalised covariance.

    Takes Newton-Raphson steps in (phi0, F0, F1); the phi0 step is absorbed
    when the profile is re-estimated at the next trial.

    Parameters
    ----------
    times : numpy.ndarray
        Photon arrival times in seconds relative to PEPOCH (barycentric).
    f0, f1 : float
        Starting spin frequency (Hz) and frequency derivative (Hz/s). These
        must be close enough to the peak that the likelihood is locally
        concave there (roughly within 1/T in F0).
    nharm : int
        Number of harmonics in the profile.
    maxiter : int
        Maximum number of Newton steps.
    tol : float
        Converged when both steps are smaller than ``tol`` times their
        uncertainties.

    Returns
    -------
    f0, f1 : float
        Best-fit values.
    cov : numpy.ndarray
        2x2 covariance matrix of (F0, F1), marginalised over phi0.
    logl : float
        Log likelihood at the best fit.
    niter : int
        Number of Newton steps taken.
    """
    eye = np.eye(3)
    for niter in range(1, maxiter + 1):
        _, grad, info = loglike_derivs(times, f0, f1, nharm=nharm)
        step = _solve_scaled(info, grad, times)
        cov = _solve_scaled(info, eye, times)
        f0 += step[1]
        f1 += step[2]
        if abs(step[1]) < tol * np.sqrt(cov[1, 1]) and abs(step[2]) < tol * np.sqrt(
            cov[2, 2]
        ):
            break
    else:
        log.warning("Newton iterations did not converge in {} steps", maxiter)
    logl, _, info = loglike_derivs(times, f0, f1, nharm=nharm)
    cov = _solve_scaled(info, eye, times)[1:, 1:]
    return f0, f1, cov, logl, niter


def z2_grid(times, f0, f0err, f1, f1err, nharm=2, nsig=10.0, npts=51):
    """Evaluate Z^2_m on a grid of (F0, F1) around a solution.

    Parameters
    ----------
    times : numpy.ndarray
        Photon arrival times in seconds relative to PEPOCH.
    f0, f0err, f1, f1err : float
        Grid centre and uncertainties; the grid spans +/- ``nsig`` sigma.
    nharm : int
        Number of harmonics in Z^2_m.
    nsig : float
        Half-width of the grid in units of the uncertainties.
    npts : int
        Number of grid points along each axis.

    Returns
    -------
    f0_grid, f1_grid : numpy.ndarray
        Grid values.
    z2 : numpy.ndarray
        Z^2_m values, shape ``(len(f0_grid), len(f1_grid))``.
    """
    f0_grid = np.linspace(f0 - nsig * f0err, f0 + nsig * f0err, npts)
    f1_grid = np.linspace(f1 - nsig * f1err, f1 + nsig * f1err, npts)
    z2 = np.empty((npts, npts))
    t2 = 0.5 * times**2
    for i, mf0 in enumerate(f0_grid):
        ph = times * mf0
        for j, mf1 in enumerate(f1_grid):
            z2[i, j] = z2m(ph + mf1 * t2, m=nharm)[-1]
    return f0_grid, f1_grid, z2


def plot_z2_grid(z2, nsig, filename):
    """Save an image of a Z^2 grid from :func:`z2_grid` in units of sigma."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots()
    extent = [-nsig, nsig, -nsig, nsig]
    im = ax.imshow(z2, interpolation="nearest", aspect="auto", origin="lower", extent=extent)
    zmax = z2.max()
    # Z^2 ~= 2 log L, so Delta Z^2 = 1 projects onto +/- 1 sigma on each axis
    cs = ax.contour(
        z2,
        levels=[zmax - 9, zmax - 4, zmax - 1],
        colors="w",
        extent=extent,
        origin="lower",
    )
    ax.clabel(cs, fmt={lev: f"{lev - zmax:+.0f}" for lev in cs.levels})
    ax.axhline(0, color="k", lw=0.5)
    ax.axvline(0, color="k", lw=0.5)
    ax.set_xlabel(r"$\Delta F_1 / \sigma(F_1)$")
    ax.set_ylabel(r"$\Delta F_0 / \sigma(F_0)$")
    fig.colorbar(im, label=r"$Z^2$")
    fig.savefig(filename)
    plt.close(fig)


def read_bestprof(filename):
    """Read the barycentric epoch, period and period derivative from a bestprof file.

    Parameters
    ----------
    filename : str
        PRESTO ``prepfold`` ``.bestprof`` file.

    Returns
    -------
    epoch : float
        ``Epoch_bary`` (MJD).
    p0 : float
        ``P_bary`` (s).
    p1 : float
        ``P'_bary`` (s/s).
    """
    vals = {}
    keys = {"# Epoch_bary": "epoch", "# P_bary": "p0", "# P'_bary": "p1"}
    with open(filename) as f:
        for line in f:
            for prefix, key in keys.items():
                if line.startswith(prefix):
                    try:
                        vals[key] = float(line.split("=")[1].split()[0])
                    except (IndexError, ValueError):
                        pass
    missing = [k for k in keys.values() if k not in vals]
    if missing:
        raise ValueError(
            "Could not read barycentric {} from {}".format(", ".join(missing), filename)
        )
    return vals["epoch"], vals["p0"] / 1000.0, vals["p1"]


def read_event_times(filename):
    """Read barycentred event times from a FITS event file.

    Parameters
    ----------
    filename : str
        FITS event file with barycentric (TDB) times.

    Returns
    -------
    met : numpy.ndarray
        Event times in seconds since the reference epoch, including TIMEZERO.
    mjdref : tuple of float
        Integer and fractional parts of the reference epoch (MJD).
    """
    with pyfits.open(filename) as hdulist:
        hdr = hdulist[1].header
        if hdr.get("TIMESYS") != "TDB":
            raise ValueError(f"{filename} is not barycentred (TIMESYS is not TDB)")
        met = np.asarray(hdulist[1].data["TIME"], dtype=np.float64)
        met = met + hdr.get("TIMEZERO", 0.0)
        if "MJDREFI" in hdr:
            mjdref = (float(hdr["MJDREFI"]), float(hdr["MJDREFF"]))
        else:
            mjdref = (float(hdr["MJDREF"]), 0.0)
    return met, mjdref


def default_basename(evfile):
    """Output basename: the event file name without .gz and .evt/.fits."""
    base = evfile[:-3] if evfile.endswith(".gz") else evfile
    root, ext = os.path.splitext(base)
    return root if ext.lower() in (".evt", ".fits", ".fit") else base


desc = """Given a near optimal F0, F1 for a dataset (from a PRESTO bestprof
file), compute maximum likelihood values with uncertainties from the unbinned
photon arrival times. PEPOCH is moved to the centre of the data span. Writes
<basename>_f0f1.out and a plot of Z^2 around the solution, <basename>_f0f1.png."""


def get_parser():
    parser = argparse.ArgumentParser(description=desc)
    parser.add_argument(
        "evfile", help="Name of event file to read (must be barycentered)"
    )
    parser.add_argument("bestprof", help="Name of bestprof file to get F0, F1 from")
    parser.add_argument(
        "--nharm",
        help="Number of harmonics in the pulse profile model",
        type=int,
        default=2,
    )
    parser.add_argument(
        "--basename",
        help="Basename for output files (default: event file name without extension)",
        default=None,
    )
    parser.add_argument(
        "--noplot", help="Don't compute and plot the Z^2 grid", action="store_true"
    )
    return parser


def main(argv=None):
    args = get_parser().parse_args(argv)

    try:
        met, (mjdrefi, mjdreff) = read_event_times(args.evfile)
    except ValueError as e:
        log.error(str(e))
        sys.exit(1)

    pepoch_orig, p0, p1 = read_bestprof(args.bestprof)
    F0 = 1.0 / p0
    F1 = -p1 / p0**2
    log.info("Starting from F0 {0}, F1 {1} at MJD {2}", F0, F1, pepoch_orig)

    # Move PEPOCH to the centre of the data span. Times are computed directly
    # from MET so they keep full precision.
    met_mid = 0.5 * (met.min() + met.max())
    times = met - met_mid
    pepoch = mjdrefi + (mjdreff + met_mid / SECS_PER_DAY)
    F0 = F0 + (pepoch - pepoch_orig) * SECS_PER_DAY * F1

    z2_start = z2m(F0 * times + 0.5 * F1 * times**2, m=args.nharm)[-1]
    outF0, outF1, cov, logl, niter = fit_f0f1(times, F0, F1, nharm=args.nharm)
    outF0err, outF1err = np.sqrt(np.diag(cov))
    corr = cov[0, 1] / (outF0err * outF1err)
    z2_end = z2m(outF0 * times + 0.5 * outF1 * times**2, m=args.nharm)[-1]
    log.info(
        "Converged in {} steps; Z^2_{} went from {:.2f} to {:.2f}",
        niter,
        args.nharm,
        z2_start,
        z2_end,
    )

    print("Best fit F0, F1:")
    print("PEPOCH {0}".format(pepoch))
    print("F0 = {0} +/- {1}".format(outF0, outF0err))
    print("F1 = {0} +/- {1}".format(outF1, outF1err))
    print("Correlation(F0, F1) = {0:.3f}".format(corr))

    basename = args.basename or default_basename(args.evfile)
    with open("{0}_f0f1.out".format(basename), "w") as outf:
        print("PEPOCH {0}".format(pepoch), file=outf)
        print("F0 {0} {1}".format(outF0, outF0err), file=outf)
        print("F1 {0} {1}".format(outF1, outF1err), file=outf)

    if not args.noplot:
        nsig = 10.0
        f0_grid, f1_grid, z2 = z2_grid(
            times, outF0, outF0err, outF1, outF1err, nharm=args.nharm, nsig=nsig
        )
        i, j = np.unravel_index(np.argmax(z2), z2.shape)
        log.info(
            "Z^2 grid peak is at dF0 = {:.2f} sigma, dF1 = {:.2f} sigma",
            (f0_grid[i] - outF0) / outF0err,
            (f1_grid[j] - outF1) / outF1err,
        )
        plot_z2_grid(z2, nsig, "{0}_f0f1.png".format(basename))


if __name__ == "__main__":
    main()
