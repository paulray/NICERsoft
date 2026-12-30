#!/usr/bin/env python
"""Run, or rerun, the whole RPP analysis of one pulsar: RPP-prep.py, then the pulsed spectral fits.

Run it in the pulsar's analysis directory. With no options it repeats the last
analysis as closely as it can:

- psrpipe.py runs only if there are no <obsid>_pipe directories yet.
- The events are rephased with the given par file unless RPP-<srcname>.par,
  the record RPP-prep.py keeps, shows they already were: the record matches
  the par file and no event file is newer than it.
- The energy band is the one from the last run (<srcname>_profinfo.yml), so
  nioptcuts.py does not run again.
- The data dir, --p0, --cps_cut_percentile and the radio template are the
  last run's, from RPP-prep-history.txt (which RPP-prep.py keeps).
- The multiband profile uses the pulsar's 3PC data file, if there is one in
  the 3PC profile directory, and the radio template, if there is one.
- Each spectral model is refit the way it was last fit: the command at the end
  of its newest log is repeated, keeping its starting values and frozen
  parameters. Fits from before the logs recorded their command start from
  their best-fit values. Models never fit before get RPP-driver-onoff.py's
  defaults.
"""

import argparse
import os
import re
import shlex
import subprocess
import sys
import time
from glob import glob

PSR_RE = re.compile(r"^[BJ]\d{4}[+-]\d{2,4}[A-Z]?$")
COMMAND_TAG = "RPP command: "
LOADFILE = "load_pulsedspec.py"
PREP_HISTORY = "RPP-prep-history.txt"  # written by RPP-prep.py, one line per completed run
LAT3PC_DIR = "/Projects/GLAST/3PC_CatalogData/3PC_ProfileData"

# The standard models, as in RPP-driver-onoff.py (keep the two in step)
MODELS = {
    "bb": "tbabs*bbody",
    "pow": "tbabs*powerlaw",
    "2bb": "tbabs*(bbody + bbody)",
    "bbpow": "tbabs*(bbody + powerlaw)",
    "2bbpow": "tbabs*(bbody + bbody + powerlaw)",
}
NPARS = {"bb": 3, "pow": 3, "2bb": 5, "bbpow": 5, "2bbpow": 7}


def default_startvals(model):
    """RPP-driver-onoff.py's default starting values for a standard model."""
    vals = [0.1]  # nH (1e22 cm^-2)
    nbb = 0
    for comp in MODELS[model].split("*")[1].strip("()").split("+"):
        comp = comp.strip()
        if comp == "bbody":
            nbb += 1
            vals += [0.2 if nbb == 1 else 0.5, 1.0e-6]
        elif comp == "powerlaw":
            vals += [2.0, 0.01]
    return vals


def get_parser():
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("parfile", help="Par file to phase the events with.")
    parser.add_argument(
        "--datadir",
        help="NICER data dir with the ObsIDs (default: the one the last run used, from RPP-prep-history.txt or rawmkffiles.txt).",
        default=None,
    )
    parser.add_argument(
        "--srcname",
        help="Source name for the output files (default: the name the existing outputs use, "
        "else the PSRJ or PSR name in the par file).",
        default=None,
    )
    parser.add_argument(
        "--psrpipe",
        help="Run psrpipe.py on all the ObsIDs, even if <obsid>_pipe dirs exist.",
        action="store_true",
    )
    parser.add_argument(
        "--rephase", help="Rephase the events even if they look up to date.", action="store_true"
    )
    parser.add_argument(
        "--no-rephase",
        help="Do not rephase the existing events, even if they may need it.",
        action="store_true",
    )
    parser.add_argument(
        "--par_range",
        help="Use only data within the time range covered by the par file (RPP-prep.py --par_range).",
        action="store_true",
    )
    parser.add_argument("--emin", help="Emin (keV) of the optimal energy band.", type=float, default=None)
    parser.add_argument("--emax", help="Emax (keV) of the optimal energy band.", type=float, default=None)
    parser.add_argument(
        "--optimize-band",
        help="Find the optimal energy band again with nioptcuts.py, instead of reusing the last one.",
        action="store_true",
    )
    parser.add_argument(
        "--p0",
        help="Bayesian Blocks p0 for RPP-prep.py (default: the last run's, from RPP-prep-history.txt, else RPP-prep.py's).",
        type=float,
        default=None,
    )
    parser.add_argument(
        "--cps_cut_percentile",
        help="Count-rate cut percentile for RPP-prep.py (default: the last run's, from RPP-prep-history.txt, else RPP-prep.py's).",
        type=float,
        default=None,
    )
    parser.add_argument(
        "--lat3pc-dir",
        help="Directory of the Fermi LAT 3PC profile data files (<psr>_3PC_data.fits), for the multiband profile.",
        default=LAT3PC_DIR,
    )
    parser.add_argument(
        "--radio",
        help="ASCII radio template for the multiband profile, for pulsars not in 3PC or whose par file does "
        "not use the 3PC TZR parameters (default: the last run's; 'none' to stop using it).",
        default=None,
    )
    parser.add_argument(
        "--fresh",
        help="Fit every standard model with RPP-driver-onoff.py's defaults, ignoring earlier fits.",
        action="store_true",
    )
    parser.add_argument("--skip-prep", help="Do not run RPP-prep.py; only refit the spectra.", action="store_true")
    parser.add_argument("--skip-spectra", help="Run RPP-prep.py only.", action="store_true")
    parser.add_argument(
        "--dry-run", help="Print what would be run, and why, without running it.", action="store_true"
    )
    return parser


# ---------------------------------------------------------------------------
# Finding out what the last run did


def par_psrname(parfile):
    names = {}
    with open(parfile, errors="replace") as f:
        for line in f:
            tok = line.split()
            if len(tok) >= 2 and tok[0] in ("PSRJ", "PSR", "PSRB"):
                names.setdefault(tok[0], tok[1])
    for key in ("PSRJ", "PSR", "PSRB"):
        if key in names:
            return names[key]
    return None


def find_srcname(args):
    if args.srcname:
        return args.srcname, "--srcname"
    found = set()
    for path in glob("*_profinfo.yml"):
        found.add(path[: -len("_profinfo.yml")])
    for path in glob("*-onoff-*.yml"):
        found.add(path.split("-onoff-")[0])
    for path in glob("RPP-*.par"):
        found.add(path[len("RPP-") : -len(".par")])
    found = sorted(n for n in found if PSR_RE.match(n))
    if len(found) == 1:
        return found[0], "the existing outputs"
    if len(found) > 1:
        sys.exit(f"Outputs for several names here ({', '.join(found)}); choose one with --srcname")
    name = par_psrname(args.parfile)
    if name is None:
        sys.exit(f"No PSRJ/PSR line in {args.parfile}; give --srcname")
    return name, f"the par file ({args.parfile})"


def last_prep_run():
    """The settings of the newest completed RPP-prep.py run, from RPP-prep-history.txt, or None."""
    if not os.path.exists(PREP_HISTORY):
        return None
    last = None
    with open(PREP_HISTORY, errors="replace") as f:
        for line in f:
            if "\t" in line:
                last = line.rstrip("\n").split("\t", 1)
    if last is None:
        return None
    when, cmd = last
    # The RPP-prep.py options that matter here; anything else is ignored
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument("parfile")
    p.add_argument("datadir")
    p.add_argument("--srcname")
    p.add_argument("--p0", type=float)
    p.add_argument("--cps_cut_percentile", type=float)
    p.add_argument("--emin")
    p.add_argument("--emax")
    p.add_argument("--lat3pc")
    p.add_argument("--radio")
    for flag in ("--no_psrpipe", "--rephase", "--par_range"):
        p.add_argument(flag, action="store_true")
    try:
        settings, _ = p.parse_known_args(shlex.split(cmd)[1:])
    except (SystemExit, ValueError):
        print(f"WARNING: could not read the last line of {PREP_HISTORY}; ignoring it.")
        return None
    settings.when = when
    return settings


def find_datadir(args, last):
    if args.datadir:
        return args.datadir, "--datadir"
    if last is not None:
        return last.datadir, f"the last run, {last.when} ({PREP_HISTORY})"
    if os.path.exists("rawmkffiles.txt"):
        # Lines look like <datadir>/<obsid>/auxil/<file>.mkf
        dirs = set()
        with open("rawmkffiles.txt") as f:
            for line in f:
                line = line.strip()
                if line:
                    dirs.add(os.path.dirname(os.path.dirname(os.path.dirname(line))))
        if len(dirs) == 1:
            return dirs.pop(), "rawmkffiles.txt from the last run"
    return None, None


def find_lat3pc(args, src):
    """The 3PC profile data file for this pulsar, looked up by source name or the par file's name."""
    names = [src]
    parname = par_psrname(args.parfile)
    if parname and parname not in names:
        names.append(parname)
    for name in names:
        path = os.path.join(args.lat3pc_dir, f"{name}_3PC_data.fits")
        if os.path.exists(path):
            return path
    for name in names:
        matches = sorted(glob(os.path.join(args.lat3pc_dir, f"{name}*3PC*.fits")))
        if len(matches) == 1:
            return matches[0]
    return None


def find_radio(args, last):
    if args.radio is not None:
        if args.radio.lower() == "none":
            return None, "--radio none"
        if not os.path.isfile(args.radio):
            sys.exit(f"Radio template {args.radio} not found")
        return os.path.abspath(args.radio), "--radio"
    if last is not None and last.radio:
        if os.path.isfile(last.radio):
            return last.radio, f"the last run ({PREP_HISTORY})"
        print(f"WARNING: the last run's radio template {last.radio} no longer exists; not using it.")
    return None, None


def find_band(args, src):
    if args.emin is not None or args.emax is not None:
        if args.emin is None or args.emax is None:
            sys.exit("Give both --emin and --emax")
        return args.emin, args.emax, "--emin/--emax"
    if args.optimize_band:
        return None, None, "--optimize-band: nioptcuts.py will find it"
    profinfo = f"{src}_profinfo.yml"
    if os.path.exists(profinfo):
        import yaml

        with open(profinfo) as f:
            info = yaml.safe_load(f)
        for entry in info.values():
            optres = entry.get("optres", {}) if isinstance(entry, dict) else {}
            if "Emin" in optres and "Emax" in optres:
                return round(optres["Emin"], 4), round(optres["Emax"], 4), f"the last run ({profinfo})"
    return None, None, "no earlier run: nioptcuts.py will find it"


def files_without_phases(evtfiles):
    """Event files with events but no PULSE_PHASE column.

    Files with no events are skipped: photonphase cannot add phases to them, and
    RPP-prep.py leaves them out of the merged events.
    """
    from astropy.io import fits

    missing = []
    for evt in evtfiles:
        try:
            with fits.open(evt, mode="denywrite") as hdul:
                if hdul["EVENTS"].header["NAXIS2"] == 0:
                    continue
                cols = [c.upper() for c in hdul["EVENTS"].columns.names]
        except Exception:
            cols = []
        if "PULSE_PHASE" not in cols:
            missing.append(evt)
    return missing


def rephase_reasons(args, src, evtfiles):
    """Reasons the existing events may not be phased with args.parfile (empty if they are)."""
    import filecmp

    record = f"RPP-{src}.par"
    if not os.path.exists(record):
        return [f"there is no {record}, so the par file the events were phased with is unknown"]
    if not filecmp.cmp(args.parfile, record, shallow=False):
        return [f"{args.parfile} differs from {record}, the par file the events were phased with"]
    reasons = []
    newer = [e for e in evtfiles if os.path.getmtime(e) > os.path.getmtime(record)]
    if newer:
        reasons.append(f"{len(newer)} event file(s) changed after {record} was written (e.g. {newer[0]})")
    nophase = files_without_phases(evtfiles)
    if nophase:
        reasons.append(f"{len(nophase)} event file(s) have no PULSE_PHASE column (e.g. {nophase[0]})")
    return reasons


def last_fits(src):
    """{model: (stamp, logfile)} for the newest log of each model."""
    pat = re.compile(re.escape(src) + r"-onoff-(?P<model>[A-Za-z0-9]+)-(?P<stamp>\d{8}-\d{6})\.log$")
    newest = {}
    for path in glob(f"{src}-onoff-*.log"):
        m = pat.match(path)
        if m and (m.group("model") not in newest or m.group("stamp") > newest[m.group("model")][0]):
            newest[m.group("model")] = (m.group("stamp"), path)
    return newest


def recorded_command(logfile):
    cmd = None
    with open(logfile, errors="replace") as f:
        for line in f:
            if line.startswith(COMMAND_TAG):
                cmd = line[len(COMMAND_TAG) :].strip()
    return cmd


def component_params(model):
    """Parameter numbers (1-based) of each component of a standard model: [[1], [2, 3], ...]."""
    groups = [[1]]  # nH
    for comp in MODELS[model].split("*")[1].strip("()").split("+"):
        if comp.strip() in ("bbody", "powerlaw"):
            start = groups[-1][-1] + 1
            groups.append([start, start + 1])
    return groups


def auto_frozen(logfile):
    """Parameter numbers RPP-spec-onoff.py froze itself after the first fit (pegged or unconstrained)."""
    frozen = set()
    with open(logfile, errors="replace") as f:
        for line in f:
            m = re.match(r"\s*\w+\((\d+)\) frozen with", line)
            if m:
                frozen.add(int(m.group(1)))
    return frozen


def xcm_values(xcmfile):
    """Parameter values from the model block of an Xset.save() .xcm file."""
    values = []
    in_model = False
    with open(xcmfile) as f:
        for line in f:
            tok = line.split()
            if not tok:
                continue
            if tok[0] == "model":
                in_model = True
                continue
            if in_model:
                try:
                    values.append(float(tok[0]))
                except ValueError:
                    break
    return values


def spec_onoff_command(src, model, startvals):
    return [
        "RPP-spec-onoff.py",
        MODELS[model],
        ",".join(f"{v:.10g}" for v in startvals),
        "--timestamp",
        "--loadfile",
        LOADFILE,
        "--srcname",
        src,
        "--outname",
        f"{src}-onoff-{model}",
    ]


def plan_spectra(args, src):
    """List of (description, command) for the spectral fits."""
    steps = []
    defaults = []
    previous = {} if args.fresh else last_fits(src)
    for model in list(MODELS) + sorted(set(previous) - set(MODELS)):
        if model not in previous:
            if model in MODELS:
                defaults.append(model)
            continue
        stamp, logfile = previous[model]
        cmd = recorded_command(logfile)
        if cmd:
            steps.append((f"{model}: repeat the fit in {logfile}", shlex.split(cmd)))
            continue
        if model not in MODELS:
            print(f"WARNING: {logfile} does not record its command, and {model} is not a standard model; not refitting it.")
            continue
        xcm = logfile[: -len(".log")] + ".xcm"
        values = xcm_values(xcm) if os.path.exists(xcm) else []
        if len(values) == NPARS[model]:
            # A component with a parameter the fit froze itself (e.g. a kT pegged at
            # 200 keV, a norm at 0) is degenerate, so the rest of its values are
            # meaningless too: start the whole component from the defaults
            frozen = auto_frozen(logfile)
            reset = sorted(i for g in component_params(model) if frozen & set(g) for i in g)
            defaults_ = default_startvals(model)
            for i in reset:
                values[i - 1] = defaults_[i - 1]
            note = (
                f"; parameter(s) {','.join(map(str, reset))} (components the fit froze parameters of) from the defaults"
                if reset
                else ""
            )
            steps.append(
                (
                    f"{model}: {logfile} predates command records; start from its best fit ({xcm}){note}",
                    spec_onoff_command(src, model, values),
                )
            )
        else:
            print(f"WARNING: no usable best fit for {model} in {xcm}; using RPP-driver-onoff.py's defaults.")
            defaults.append(model)
    if defaults:
        steps.append(
            (
                f"{', '.join(defaults)}: RPP-driver-onoff.py defaults"
                + ("" if args.fresh else " (no earlier fit)"),
                ["RPP-driver-onoff.py", src, "--loadfile", LOADFILE, "--models", ",".join(defaults)],
            )
        )
    return steps


# ---------------------------------------------------------------------------


def run(cmd):
    print("\n>>> " + shlex.join(cmd), flush=True)
    return subprocess.run(cmd).returncode


def main(argv=None):
    args = get_parser().parse_args(argv)
    if args.rephase and args.no_rephase:
        sys.exit("Give only one of --rephase and --no-rephase")
    if not os.path.isfile(args.parfile):
        sys.exit(f"Par file {args.parfile} not found")
    args.parfile = os.path.abspath(args.parfile)

    src, src_from = find_srcname(args)
    print(f"Analysis dir: {os.getcwd()}")
    print(f"Source name:  {src} (from {src_from})")
    print(f"Par file:     {args.parfile}")

    # --- RPP-prep.py ---------------------------------------------------------
    prep = None
    if not args.skip_prep:
        last = last_prep_run()
        datadir, ddir_from = find_datadir(args, last)
        if datadir is None:
            sys.exit("Don't know the NICER data dir (no rawmkffiles.txt from a last run); give --datadir")
        print(f"Data dir:     {datadir} (from {ddir_from})")

        pipedirs = sorted(d for d in glob("[0-9]*_pipe") if os.path.isdir(d))
        evtfiles = [os.path.join(d, "cleanfilt.evt") for d in pipedirs if os.path.exists(os.path.join(d, "cleanfilt.evt"))]
        prep = ["RPP-prep.py", "--srcname", src]

        if args.psrpipe or not pipedirs:
            why = "--psrpipe" if args.psrpipe else "no <obsid>_pipe dirs yet"
            print(f"Events:       run psrpipe.py, which phases them ({why})")
        else:
            obsids = {os.path.basename(d) for d in glob(os.path.join(datadir, "[0-9]*")) if os.path.isdir(d)}
            done = {d[: -len("_pipe")] for d in pipedirs}
            if obsids - done:
                print(
                    f"WARNING: {len(obsids - done)} ObsID(s) in {datadir} have no _pipe dir "
                    f"(e.g. {sorted(obsids - done)[0]}); use --psrpipe to process all of them."
                )
            reasons = rephase_reasons(args, src, evtfiles)
            if args.rephase:
                print("Events:       rephase (--rephase)")
                prep.append("--rephase")
            elif args.no_rephase:
                print("Events:       keep the existing phases (--no-rephase)")
                for r in reasons:
                    print(f"WARNING: {r}")
                prep.append("--no_psrpipe")
            elif reasons:
                print("Events:       rephase, because " + "; and ".join(reasons))
                prep.append("--rephase")
            else:
                print(f"Events:       keep the existing phases (RPP-{src}.par matches and no event file is newer)")
                prep.append("--no_psrpipe")

        emin, emax, band_from = find_band(args, src)
        if emin is not None:
            print(f"Energy band:  {emin}-{emax} keV (from {band_from})")
            prep += ["--emin", str(emin), "--emax", str(emax)]
        else:
            print(f"Energy band:  {band_from}")
        if args.par_range:
            prep.append("--par_range")
        # --p0 and --cps_cut_percentile: given here, else the last run's, else RPP-prep.py's defaults
        for opt, label in (("p0", "p0:"), ("cps_cut_percentile", "Rate cut:")):
            value = getattr(args, opt)
            source = f"--{opt}"
            if value is None and last is not None and getattr(last, opt) is not None:
                value, source = getattr(last, opt), f"the last run ({PREP_HISTORY})"
            if value is not None:
                print(f"{label:14s}{value:g} (from {source})")
                prep += [f"--{opt}", f"{value:g}"]
            elif last is None:
                print(f"{label:14s}RPP-prep.py's default (no {PREP_HISTORY}; give --{opt} if the last run used another value)")
            else:
                print(f"{label:14s}RPP-prep.py's default (as in the last run)")

        # Multiband profile: the 3PC data file, if 3PC has this pulsar, and/or a radio template
        lat3pc = find_lat3pc(args, src)
        radio, radio_from = find_radio(args, last)
        if lat3pc:
            prep += ["--lat3pc", lat3pc]
        if radio:
            prep += ["--radio", radio]
        if lat3pc or radio:
            parts = ([f"3PC {lat3pc}"] if lat3pc else []) + ([f"radio {radio} (from {radio_from})"] if radio else [])
            print(f"Multiband:    {'; '.join(parts)}")
        else:
            print(f"Multiband:    none (no 3PC data for {src} in {args.lat3pc_dir}, and no --radio)")
        prep += [args.parfile, datadir]

    # --- Spectral fits -------------------------------------------------------
    steps = [] if args.skip_spectra else plan_spectra(args, src)

    print("\n=== Plan ===")
    if prep:
        print("RPP-prep.py:")
        print("  " + shlex.join(prep))
    for desc, cmd in steps:
        print(f"{desc}:")
        print("  " + shlex.join(cmd))
    if not prep and not steps:
        print("Nothing to run.")
    if args.dry_run or (not prep and not steps):
        return

    start = time.time()
    if prep:
        run(prep)
        # RPP-prep.py does not stop on errors; it remakes the load script last
        if not os.path.exists(LOADFILE) or os.path.getmtime(LOADFILE) < start:
            sys.exit(f"\nRPP-prep.py did not remake {LOADFILE}; stopping before the spectral fits. See its output above.")

    failed = []
    for desc, cmd in steps:
        if run(cmd) != 0:
            failed.append(desc)

    if steps:
        fresh = last_fits(src)
        order = sorted(fresh, key=lambda m: (list(MODELS).index(m) if m in MODELS else len(MODELS), m))
        stale = [
            m
            for m in order
            if time.mktime(time.strptime(fresh[m][0], "%Y%m%d-%H%M%S")) < start - 1
        ]
        print("\n=== Spectral fits ===")
        for m in order:
            print(f"  {m:7s} {fresh[m][1]}" + ("   (NOT refit in this run)" if m in stale else ""))
        for desc in failed:
            print(f"FAILED: {desc}")
    print(f"\nDone in {(time.time() - start) / 60:.1f} min.")


if __name__ == "__main__":
    main()
