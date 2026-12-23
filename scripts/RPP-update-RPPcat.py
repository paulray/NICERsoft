#!/usr/bin/env python
"""Copy new RPP profile and OnOff spectral results from an analysis directory into RPPcat.

Reads the outputs of RPP-prep.py / RPP-profile.py and RPP-driver-onoff.py /
RPP-spec-onoff.py in ANALYSIS_DIR and updates a clone of the RPPcat repo:

  RPP-Profiles/<psr>_prof.png, <psr>_prof_multi.png, <psr>_profinfo.yml
      Overwritten when the analysis copy differs (these names carry no date stamp).
  RPP-OnOff-Spectra/<psr>/<psr>-onoff-<model>-<stamp>.{yml,log,xcm,png}
      The newest set for each model is copied in; older sets of that model in
      RPPcat become outdated.
  RPP-OnOff-Spectra/<psr>-onoff-<model>-<stamp>.{yml,log,xcm,png}
      An extra copy of the set for the chosen best model (one set per pulsar);
      the previous top-level set becomes outdated.
  RPP-parfiles/RPP-<psr>.par
      Checked against the par file used to phase the events and replaced if it
      differs. That is RPP-<psr>.par, the copy RPP-prep.py keeps in the analysis
      dir (or its parent), unless --parfile names another; without either, the
      only .par file there.

The script prints the plan and asks before copying anything. It then offers to
git add the new and changed files, git rm the outdated ones, and commit. It
never pushes.
"""

import argparse
import ast
import difflib
import filecmp
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from glob import glob

PSR_RE = re.compile(r"^[BJ]\d{4}[+-]\d{2,4}[A-Z]?$")
SPEC_RE = re.compile(
    r"^(?P<psr>.+?)-onoff-(?P<model>[A-Za-z0-9]+)-(?P<stamp>\d{8}-\d{6})\.(?P<ext>yml|log|xcm|png)$"
)
SPEC_EXTS = ("yml", "log", "xcm", "png")
PROF_SUFFIXES = ("_prof.png", "_prof_multi.png", "_profinfo.yml")
MODEL_ORDER = ["bb", "pow", "2bb", "bbpow", "2bbpow"]


def get_parser():
    parser = argparse.ArgumentParser(
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument(
        "analysisdir",
        help="Analysis directory holding the RPP outputs, e.g. /mnt/nicer/analysis/RPPcat/J1012+5307/under500",
    )
    parser.add_argument(
        "--rppcat",
        help="Path to the RPPcat git clone.",
        default=os.path.expanduser("~/src/RPPcat"),
    )
    parser.add_argument(
        "--psr",
        help="Pulsar name to use in RPPcat (default: the name in the analysis file names, "
        "mapped through RPPcat's B/J aliases if RPPcat knows the pulsar by its other name).",
        default=None,
    )
    parser.add_argument(
        "--best",
        help="Best spectral model (bb, pow, 2bb, bbpow, 2bbpow). Default: ask, offering the current one.",
        default=None,
    )
    parser.add_argument(
        "--parfile",
        help="Par file used for the analysis (default: RPP-<psr>.par, the record RPP-prep.py keeps, "
        "in the analysis dir or its parent; failing that, the only .par file there).",
        default=None,
    )
    parser.add_argument(
        "--dry-run",
        help="Show the plan and exit without asking or changing anything.",
        action="store_true",
    )
    return parser


# ---------------------------------------------------------------------------
# Small helpers


def ask(prompt, default=False):
    suffix = " [Y/n] " if default else " [y/N] "
    try:
        ans = input(prompt + suffix).strip().lower()
    except EOFError:
        print()
        return default
    if not ans:
        return default
    return ans in ("y", "yes")


def ask_text(prompt, default):
    try:
        ans = input(f"{prompt} [{default}]: ").strip()
    except EOFError:
        print()
        return default
    return ans or default


def same(a, b):
    return os.path.exists(b) and filecmp.cmp(a, b, shallow=False)


def load_aliases(rppcat):
    """Read the B->J `aliases` dict from RPP-maketables.py without importing it."""
    path = os.path.join(rppcat, "RPP-maketables.py")
    try:
        tree = ast.parse(open(path).read())
    except (OSError, SyntaxError):
        return {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "aliases" for t in node.targets
        ):
            try:
                return ast.literal_eval(node.value)
            except ValueError:
                return {}
    return {}


def name_variants(name, aliases):
    names = {name}
    if name in aliases:
        names.add(aliases[name])
    names.update(b for b, j in aliases.items() if j == name)
    return names


def par_psr_names(path):
    """Pulsar names given on the PSR/PSRJ/PSRB lines of a par file."""
    names = set()
    try:
        with open(path, errors="replace") as f:
            for line in f:
                tok = line.split()
                if len(tok) >= 2 and tok[0] in ("PSR", "PSRJ", "PSRB"):
                    n = tok[1]
                    names.add(n)
                    if n[0] not in "BJ":
                        names.update({"J" + n, "B" + n})
    except OSError:
        pass
    return names


def cstat_summary(logfile):
    """'C-Statistic 745.98 / 769 dof' from an RPP-spec-onoff.py log, or ''."""
    stat = dof = None
    try:
        with open(logfile, errors="replace") as f:
            for line in f:
                if stat is None:
                    m = re.search(r"Fit statistic\s*:\s*(.+?)\s+(\S+)\s+using", line)
                    if m:
                        stat = f"{m.group(1)} {m.group(2)}"
                if dof is None:
                    m = re.search(r"with (\d+) degrees of freedom", line)
                    if m:
                        dof = m.group(1)
    except OSError:
        return ""
    if stat is None:
        return ""
    return stat + (f" / {dof} dof" if dof else "")


def model_key(model):
    return (MODEL_ORDER.index(model) if model in MODEL_ORDER else len(MODEL_ORDER), model)


def scan_spec_sets(directory, psr=None):
    """{(psr, model, stamp): {ext: path}} for the OnOff files in one directory."""
    sets = defaultdict(dict)
    for path in glob(os.path.join(directory, "*-onoff-*")):
        m = SPEC_RE.match(os.path.basename(path))
        if m and (psr is None or m.group("psr") == psr):
            sets[(m.group("psr"), m.group("model"), m.group("stamp"))][m.group("ext")] = path
    return sets


def git(rppcat, *args, check=True):
    return subprocess.run(
        ["git", "-C", rppcat, *args], check=check, capture_output=True, text=True
    )


def is_tracked(rppcat, path):
    return git(rppcat, "ls-files", "--error-unmatch", path, check=False).returncode == 0


# ---------------------------------------------------------------------------


class Plan:
    def __init__(self, rppcat):
        self.rppcat = rppcat
        self.copies = []  # (src, dst, "new" | "changed")
        self.removals = []  # (path, reason)
        self.notes = []
        self.warnings = []
        self.unchanged = []

    def copy(self, src, dst):
        if same(src, dst):
            self.unchanged.append(dst)
            return
        self.copies.append((src, dst, "changed" if os.path.exists(dst) else "new"))

    def remove(self, path, reason):
        if all(p != path for p, _ in self.removals):
            self.removals.append((path, reason))

    def rel(self, path):
        return os.path.relpath(path, self.rppcat)

    def empty(self):
        return not self.copies and not self.removals

    def show(self):
        print("\n=== Plan ===")
        for w in self.warnings:
            print(f"WARNING: {w}")
        for n in self.notes:
            print(f"  {n}")
        if self.unchanged:
            print(f"  {len(self.unchanged)} file(s) already identical in RPPcat")
        srcdirs = []
        for src, _, _ in self.copies:
            if os.path.dirname(src) not in srcdirs:
                srcdirs.append(os.path.dirname(src))
        for sdir in srcdirs:
            print(f"\nCopy into RPPcat from {sdir}:")
            for src, dst, kind in self.copies:
                if os.path.dirname(src) == sdir:
                    renamed = "" if os.path.basename(src) == os.path.basename(dst) else f"  (from {os.path.basename(src)})"
                    print(f"  [{kind:7s}] {self.rel(dst)}{renamed}")
        if self.removals:
            print("\nOutdated (offered for git rm after copying):")
            for path, reason in self.removals:
                print(f"  {self.rel(path)}  ({reason})")
        if self.empty():
            print("\nNothing to do: RPPcat is up to date with this analysis.")


def find_source_prefix(adir):
    prefixes = set()
    for path in glob(os.path.join(adir, "*")):
        base = os.path.basename(path)
        m = SPEC_RE.match(base)
        if m:
            prefixes.add(m.group("psr"))
        for suf in PROF_SUFFIXES:
            if base.endswith(suf):
                prefixes.add(base[: -len(suf)])
    return sorted(p for p in prefixes if PSR_RE.match(p))


def choose_dest_name(src_prefix, args, rppcat, aliases):
    def known(name):
        return (
            os.path.isdir(os.path.join(rppcat, "RPP-OnOff-Spectra", name))
            or os.path.exists(os.path.join(rppcat, "RPP-Profiles", name + "_profinfo.yml"))
        )

    if args.psr:
        return args.psr
    if known(src_prefix):
        return src_prefix
    for alt in name_variants(src_prefix, aliases) - {src_prefix}:
        if known(alt):
            print(f"RPPcat knows {src_prefix} as {alt}; using {alt} for the file names.")
            return alt
    print(f"Note: {src_prefix} is new to RPPcat (no profiles or spectra yet).")
    return src_prefix


def plan_profiles(plan, adir, src, dest, rppcat):
    found = False
    for suf in PROF_SUFFIXES:
        s = os.path.join(adir, src + suf)
        if os.path.exists(s):
            found = True
            plan.copy(s, os.path.join(rppcat, "RPP-Profiles", dest + suf))
    if not found:
        plan.notes.append("no profile results in the analysis dir")


def plan_spectra(plan, adir, src, dest, rppcat):
    """Plan the per-pulsar subdir. Returns {model: {ext: path}} for the newest
    set of each model as it will stand after the update."""
    specdir = os.path.join(rppcat, "RPP-OnOff-Spectra")
    subdir = os.path.join(specdir, dest)
    asets = scan_spec_sets(adir, src)
    rsets = scan_spec_sets(subdir, dest)

    def by_model(sets):
        d = defaultdict(dict)
        for (_, model, stamp), files in sets.items():
            d[model][stamp] = files
        return d

    amodels, rmodels = by_model(asets), by_model(rsets)
    final = {}
    for model in sorted(set(amodels) | set(rmodels), key=model_key):
        rstamps = rmodels.get(model, {})
        if model not in amodels:
            newest = max(rstamps)
            final[model] = (newest, rstamps[newest])
            continue
        astamps = amodels[model]
        newest = max(astamps)
        files = astamps[newest]
        if len(astamps) > 1:
            plan.notes.append(
                f"{model}: using the newest analysis set ({newest}); ignoring {len(astamps) - 1} older"
            )
        if "yml" not in files:
            plan.warnings.append(f"{model} {newest}: no .yml in the analysis dir, skipping this set")
            if rstamps:
                final[model] = (max(rstamps), rstamps[max(rstamps)])
            continue
        missing = [e for e in SPEC_EXTS if e not in files]
        if missing:
            plan.warnings.append(f"{model} {newest}: missing .{', .'.join(missing)} in the analysis dir")
        if rstamps and max(rstamps) > newest:
            plan.warnings.append(
                f"{model}: RPPcat has a newer set ({max(rstamps)}) than the analysis dir ({newest}); leaving it"
            )
            final[model] = (max(rstamps), rstamps[max(rstamps)])
            continue
        for ext in SPEC_EXTS:
            if ext in files:
                s = files[ext]
                plan.copy(s, os.path.join(subdir, dest + os.path.basename(s)[len(src):]))
        for stamp, old in sorted(rstamps.items()):
            if stamp != newest:
                for ext in SPEC_EXTS:
                    if ext in old:
                        plan.remove(old[ext], f"superseded by {model} {newest}")
        # Later reads (fit statistic, top-level copy) use the analysis files,
        # since the RPPcat copies may not exist yet
        final[model] = (newest, files)
    return final


def choose_best(final, dest, rppcat, args):
    specdir = os.path.join(rppcat, "RPP-OnOff-Spectra")
    top = scan_spec_sets(specdir, dest)
    current = {(model, stamp) for (_, model, stamp) in top}
    current_models = sorted({m for m, _ in current}, key=model_key)

    if not final:
        return None, top
    print(f"\nSpectral models for {dest} (newest set of each, after this update):")
    for model in sorted(final, key=model_key):
        stamp, files = final[model]
        stat = cstat_summary(files["log"]) if "log" in files else ""
        mark = "  <- current best" if model in current_models else ""
        print(f"  {model:7s} {stamp}  {stat}{mark}")
    if len(current) > 1:
        print(f"  (RPPcat has {len(current)} top-level sets for {dest}; all but the best will be removed)")

    default = current_models[0] if current_models else None
    if args.best:
        best = args.best
    elif args.dry_run:
        best = default
        if best is None:
            print("No current best model; pass --best to see the top-level copy in the plan.")
    else:
        while True:
            prompt = "Best model"
            best = ask_text(prompt, default) if default else ask_text(prompt, "skip")
            if best in final or best == "skip":
                break
            print(f"  Choose one of: {', '.join(sorted(final, key=model_key))} (or skip)")
        if best == "skip":
            best = None
    if best is not None and best not in final:
        sys.exit(f"Model {best} has no results for {dest} (have: {', '.join(sorted(final))})")
    return best, top


def plan_best(plan, final, best, top, dest, src, rppcat):
    if best is None:
        plan.notes.append("top-level best-model copy: left as is")
        return
    specdir = os.path.join(rppcat, "RPP-OnOff-Spectra")
    stamp, files = final[best]
    for ext in SPEC_EXTS:
        if ext not in files:
            continue
        s = files[ext]
        name = os.path.basename(s)
        if name.startswith(src) and not name.startswith(dest + "-onoff-"):
            name = dest + name[len(src):]
        plan.copy(s, os.path.join(specdir, name))
    for (_, model, tstamp), old in sorted(top.items()):
        if (model, tstamp) != (best, stamp):
            for ext in SPEC_EXTS:
                if ext in old:
                    plan.remove(old[ext], f"top-level copy replaced by {best} {stamp}")


def find_analysis_par(adir, src, args):
    if args.parfile:
        if not os.path.isfile(args.parfile):
            sys.exit(f"--parfile {args.parfile} not found")
        return args.parfile
    dirs = (adir, os.path.dirname(os.path.abspath(adir)))
    # RPP-prep.py's exact copy of the par file it phased the events with
    for d in dirs:
        record = os.path.join(d, f"RPP-{src}.par")
        if os.path.isfile(record):
            return record
    # Analyses phased before RPP-prep.py kept that record
    for d in dirs:
        pars = sorted(glob(os.path.join(d, "*.par")))
        if len(pars) == 1:
            return pars[0]
        if len(pars) > 1:
            print(f"Several par files in {d}:")
            for p in pars:
                print(f"  {os.path.basename(p)}")
            return "ambiguous"
    return None


def plan_parfile(plan, adir, src, dest, rppcat, aliases, args):
    apar = find_analysis_par(adir, src, args)
    if apar is None:
        plan.warnings.append(f"no RPP-{src}.par or other par file in the analysis dir or its parent; "
                             "par file not checked (use --parfile)")
        return
    if apar == "ambiguous":
        plan.warnings.append("more than one par file found; par file not checked (use --parfile)")
        return

    names = name_variants(dest, aliases)
    inside = par_psr_names(apar)
    if inside and not inside & names:
        plan.warnings.append(f"{os.path.basename(apar)} names {', '.join(sorted(inside))}, not {dest}")

    pardir = os.path.join(rppcat, "RPP-parfiles")
    matches = []
    for p in sorted(glob(os.path.join(pardir, "*.par"))):
        base = os.path.basename(p)
        by_name = any(re.match(re.escape(n) + r"([._-]|$)", base) for n in names)
        if by_name or par_psr_names(p) & names:
            matches.append(p)

    print(f"\nPar file used for the analysis: {apar}")
    for p in matches:
        if same(apar, p):
            plan.notes.append(f"par file up to date: {plan.rel(p)}")
            return

    # RPPcat keeps the phasing record under the pulsar's RPPcat name
    dstname = os.path.basename(apar)
    if dstname == f"RPP-{src}.par":
        dstname = f"RPP-{dest}.par"
    dst = os.path.join(pardir, dstname)
    plan.copy(apar, dst)
    if not matches:
        plan.notes.append("no par file for this pulsar in RPP-parfiles yet")
        return

    for p in matches:
        print(f"RPPcat's {plan.rel(p)} differs from the analysis par file:")
        diff = list(
            difflib.unified_diff(
                open(p, errors="replace").read().splitlines(),
                open(apar, errors="replace").read().splitlines(),
                fromfile=plan.rel(p),
                tofile=os.path.basename(apar),
                lineterm="",
                n=0,
            )
        )
        for line in diff[:40]:
            print("    " + line)
        if len(diff) > 40:
            print(f"    ... ({len(diff) - 40} more diff lines)")

    others = [p for p in matches if p != dst]
    if len(matches) == 1 and others:
        # The only par file for this pulsar, under another name: replace it
        plan.remove(others[0], f"replaced by {dstname}")
    elif others and not args.dry_run:
        for p in others:
            if ask(f"Retire {plan.rel(p)} (it will be git rm'd)?"):
                plan.remove(p, f"replaced by {dstname}")
    elif others:
        plan.notes.append(
            f"would ask whether to retire: {', '.join(plan.rel(p) for p in others)}"
        )


def do_git(plan, dest):
    rppcat = plan.rppcat
    added = [dst for _, dst, _ in plan.copies]
    removed = [p for p, _ in plan.removals]

    print("\nNow in RPPcat:")
    print(git(rppcat, "status", "--short", "--", *added).stdout.rstrip() or "  (no changes)")
    print("Outdated files to remove:")
    for p in removed:
        print(f"  {plan.rel(p)}")
    if not removed:
        print("  (none)")

    if not ask("\ngit add the new/changed files, git rm the outdated ones and commit?"):
        print("\nNothing committed. To do it later, from the RPPcat directory:")
        if added:
            print("  git add " + " ".join(f"'{plan.rel(p)}'" for p in added))
        if removed:
            print("  git rm " + " ".join(f"'{plan.rel(p)}'" for p in removed))
        if removed:
            print("Until then the outdated files stay in place (including any old top-level spectra).")
        return

    paths = []
    if added:
        git(rppcat, "add", "--", *added)
        paths += added
    for p in removed:
        if is_tracked(rppcat, p):
            git(rppcat, "rm", "-q", "--", p)
            paths.append(p)
        else:
            os.remove(p)
            print(f"Deleted untracked {plan.rel(p)}")

    if not paths:
        return
    msg = ask_text("Commit message", f"Update {dest} NICER results")
    res = git(rppcat, "commit", "-m", msg, "--", *paths, check=False)
    print(res.stdout.rstrip())
    if res.returncode != 0:
        print(res.stderr.rstrip())
        print("The commit failed; the files are staged.")
    else:
        print("Committed (not pushed).")


def main(argv=None):
    args = get_parser().parse_args(argv)
    adir = args.analysisdir
    rppcat = os.path.abspath(os.path.expanduser(args.rppcat))

    if not os.path.isdir(adir):
        sys.exit(f"Analysis dir {adir} not found")
    for sub in ("RPP-Profiles", "RPP-OnOff-Spectra", "RPP-parfiles"):
        if not os.path.isdir(os.path.join(rppcat, sub)):
            sys.exit(f"{rppcat} does not look like RPPcat (no {sub}/); use --rppcat")
    if git(rppcat, "rev-parse", "--git-dir", check=False).returncode != 0:
        sys.exit(f"{rppcat} is not a git repository")

    prefixes = find_source_prefix(adir)
    if not prefixes:
        sys.exit(f"No RPP profile or OnOff results found in {adir}")
    if len(prefixes) > 1:
        sys.exit(f"Results for several pulsars in {adir}: {', '.join(prefixes)}")
    src = prefixes[0]
    aliases = load_aliases(rppcat)
    dest = choose_dest_name(src, args, rppcat, aliases)
    print(f"Analysis dir: {adir}")
    print(f"Pulsar:       {src}" + (f" (as {dest} in RPPcat)" if dest != src else ""))
    print(f"RPPcat:       {rppcat}")

    plan = Plan(rppcat)
    plan_profiles(plan, adir, src, dest, rppcat)
    final = plan_spectra(plan, adir, src, dest, rppcat)
    if scan_spec_sets(adir, src):
        best, top = choose_best(final, dest, rppcat, args)
        plan_best(plan, final, best, top, dest, src, rppcat)
    else:
        plan.notes.append("no OnOff spectral results in the analysis dir")
    plan_parfile(plan, adir, src, dest, rppcat, aliases, args)

    touched = [dst for _, dst, _ in plan.copies] + [p for p, _ in plan.removals]
    if touched:
        dirty = git(rppcat, "status", "--porcelain", "--", *touched).stdout.strip()
        if dirty:
            plan.warnings.append(
                "RPPcat already has uncommitted changes to files this would touch:\n" + dirty
            )

    plan.show()
    if plan.empty() or args.dry_run:
        return
    if not ask("\nCopy these files into RPPcat?"):
        print("Nothing changed.")
        return

    for s, d, _ in plan.copies:
        os.makedirs(os.path.dirname(d), exist_ok=True)
        shutil.copy2(s, d)
    print(f"Copied {len(plan.copies)} file(s).")

    do_git(plan, dest)


if __name__ == "__main__":
    main()
