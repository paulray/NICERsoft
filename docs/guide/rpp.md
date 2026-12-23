# RPP spectral analysis

The `RPP-*.py` scripts are the spectral analysis pipeline for the NICER
catalog of rotation-powered pulsars (RPPs). They fit the total and pulsed
spectra of a pulsar with blackbody and power-law models. They need HEASoft and
PyXspec.

## Preparing the data

{ref}`RPP-prep.py <rpp-prep>` does all of the preparation, starting from a
directory of ObsIDs and a timing model. Run it in the directory where you want
the output:

```bash
RPP-prep.py --srcname J0030 J0030+0451.par /data/j0030
```

It:

1. Runs {ref}`psrpipe.py <psrpipe>` on every ObsID, with the cuts used for the
   catalog (`--nomap --emin 0.22 --emax 15.01 --tidy --cormin 1.5 --kpmax 5 --mingti 100 --maxovershoot 1.5 --maxundershoot 600 --medianundershoot=100`), to make phase-tagged event files.
   With `--rephase` it instead recomputes the phases of the existing event
   files with `photonphase`. Either way it saves an exact copy of the par file
   as `RPP-<srcname>.par` (the name from the par file's `PSRJ` or `PSR` line
   without `--srcname`), as the record of what the phases were computed with.
   With `--no_psrpipe` the phases are left alone and the record is not
   changed; the script warns if the given par file differs from it.
   Each completed run adds its command line to `RPP-prep-history.txt`.
2. Merges the event files (`merged.evt`) and makes a 2–10 keV light curve.
3. Removes background flares with {ref}`cr_cut.py <cr-cut>`, cutting at a
   percentile of the count-rate distribution (`--cps_cut_percentile`, default 95%), to make `merged_cut.evt`.
4. Plots a phaseogram with {ref}`niphaseogram.py <niphaseogram>`.
5. Makes a spectrum and a SCORPEON background model with `nicerl3-spect`,
   writing XSPEC and PyXspec load scripts (`load_pulsedspec.xcm` and `load_pulsedspec.py`, respectively).
6. Finds the energy range with the most significant pulsations, with
   {ref}`nioptcuts.py <nioptcuts>`, unless `--emin` and `--emax` are given.
7. Analyzes the pulse profile with {ref}`RPP-profile.py <rpp-profile>`, which
   finds the off-pulse phase range with Bayesian blocks and writes the results
   to a YAML file (`<psr name>_profinfo.yml`). It also estimates the TOA
   accuracy for a 5 ks observation: the Cramér–Rao lower bound computed from
   the measured profile (including background and unpulsed emission), in the
   H-test band (`toa_*` keys in `optres`) and in the energy band that
   minimizes it (`toares`). Values are in phase units; multiply by the period
   for time. `--toa-mc` adds a Monte Carlo check of the bound, which fails
   for faint pulsars and double-peaked profiles. With `--lat3pc` (the
   pulsar's Fermi LAT 3PC data file) and/or `--radio` (an ASCII radio
   template), it also makes a multiband profile, `<psr name>_prof_multi.png`.
   Use `--radio` for pulsars not in 3PC, or whose par file does not use the
   3PC TZR parameters, since the radio and X-ray phases only line up when
   they share a reference phase.
8. Makes on-pulse and off-pulse spectra with
   {ref}`RPP-pulsedspec.py <rpp-pulsedspec>`, for fitting the pulsed spectrum.

## Fitting the total spectrum

{ref}`RPP-driver.py <rpp-driver>` runs {ref}`RPP-spec.py <rpp-spec>` for each
of the standard models (absorbed blackbody, power law, two blackbodies,
blackbody plus power law, and two blackbodies plus power law), with the
SCORPEON background model. `RPP-spec.py` can also add Gaussian emission or
absorption lines. Each fit makes a plot and a YAML file of results, including
fluxes.

If you would rather do a fit by hand in XSPEC, save it with `save all
mymodel.xcm` and use {ref}`RPP-spec-from-xcm.py <rpp-spec-from-xcm>` to refit the spectrum and plot or {ref}`RPP-xcm-plot.py <rpp-xcm-plot>` to plot only, to make the same products.

## Fitting the pulsed spectrum

The pulsed spectrum is the on-pulse spectrum with the off-pulse spectrum as
background. {ref}`RPP-driver-onoff.py <rpp-driver-onoff>` fits the standard
models to it with {ref}`RPP-spec-onoff.py <rpp-spec-onoff>` (`--models` picks
some of them), and {ref}`RPP-xcm-plot-onoff.py <rpp-xcm-plot-onoff>` handles a
fit saved from XSPEC.

To improve a fit, run `RPP-spec-onoff.py` for that model with other starting
values, and with `--freeze` to hold parameters at their starting values. Both
`RPP-spec-onoff.py` and `RPP-xcm-plot-onoff.py` end their log with the command
that made it, so the fit can be repeated.

(rpp-run-all-guide)=
## Running the whole analysis

{ref}`RPP-run-all.py <rpp-run-all>` runs `RPP-prep.py` and then the pulsed
spectral fits, in the pulsar's analysis directory:

```bash
RPP-run-all.py --dry-run /mnt/nicer/pars/J0030+0451.par
```

The first time, give the data directory with `--datadir`. After that, it
repeats the last analysis as closely as it can:

- **Source name:** the one the existing outputs use (`--srcname` to change it).
- **Data directory, `--p0`, `--cps_cut_percentile` and `--radio`:** the last run's.
  RPP-prep.py adds the command line of each completed run to
  `RPP-prep-history.txt`, and the newest line is used. For runs from before
  that record, the data directory comes from `rawmkffiles.txt`, and the other
  two get RPP-prep.py's defaults unless given.
- **Events:** psrpipe.py runs only if there are no `<obsid>_pipe` directories
  (`--psrpipe` to run it anyway; it warns about ObsIDs with no `_pipe`
  directory). The events are rephased with the given par file unless they
  certainly already were: `RPP-<srcname>.par` matches the par file, no event
  file is newer than it, and every event file has phases. `--rephase` and
  `--no-rephase` override this.
- **Energy band:** the one in `<srcname>_profinfo.yml` from the last run, so
  nioptcuts.py does not run (`--optimize-band` to run it, or `--emin` and
  `--emax`).
- **`--par_range`** is used only when given.
- **Multiband profile:** made from the pulsar's 3PC data file, if
  `/Projects/GLAST/3PC_CatalogData/3PC_ProfileData` (`--lat3pc-dir` to use
  another directory) has `<srcname>_3PC_data.fits` or a file for the par
  file's PSRJ name. A radio template given with `--radio` is remembered for
  later runs; `--radio none` stops using it.
- **Spectral fits:** each model is refit the way it was last fit, by repeating
  the command at the end of its newest log, with the same starting values and
  frozen parameters. A fit whose log predates these records starts from its
  best-fit values, except for parameters that the fit had frozen because they
  were pegged or unconstrained, which start from the defaults. A model never
  fit before gets `RPP-driver-onoff.py`'s defaults, as does every model with
  `--fresh`.

`--dry-run` prints what it would run, and why. If `RPP-prep.py` fails to remake
`load_pulsedspec.py`, it stops before the spectral fits.

## Errors and fluxes from XSPEC logs

For fits done by hand in XSPEC:

- {ref}`RPP-scorpeon_errorsfluxes.py <rpp-scorpeon-errorsfluxes>` and
  {ref}`RPP-pulsed_errorsfluxes.py <rpp-pulsed-errorsfluxes>` read the log of
  a best fit and write an XSPEC script that computes parameter errors,
  `steppar` scans and fluxes.
- {ref}`RPP-scorpeon_yml.py <rpp-scorpeon-yml>` and
  {ref}`RPP-pulsed_yml.py <rpp-pulsed-yml>` collect the results from the log
  of that script into a YAML file.

(rpp-catalog-update)=
## Adding results to the catalog

{ref}`RPP-update-RPPcat.py <rpp-update-rppcat>` copies a pulsar's results
from its analysis directory into the RPPcat repo (by default `~/src/RPPcat`;
use `--rppcat` for another clone):

```bash
RPP-update-RPPcat.py --dry-run /mnt/nicer/analysis/RPPcat/J1012+5307/under500
```

- The `<psr>_prof.png`, `<psr>_prof_multi.png` and `<psr>_profinfo.yml` files
  replace the copies in `RPP-Profiles/` when they differ.
- For each model, the newest set of pulsed-spectrum results
  (`<psr>-onoff-<model>-<timestamp>.{yml,log,xcm,png}`) goes into
  `RPP-OnOff-Spectra/<psr>/`. Older sets of that model become outdated.
- The script lists each model's fit statistic and asks for the best model
  (`--best` to give it). An extra copy of that model's set goes at the top
  level of `RPP-OnOff-Spectra/`, replacing the previous one.
- The par file used to phase the events is compared with the one in
  `RPP-parfiles/`, and replaces it as `RPP-<psr>.par` if they differ. That par
  file is the `RPP-<psr>.par` record kept by RPP-prep.py in the analysis
  directory (or its parent), unless `--parfile` names another. For analyses
  phased before RPP-prep.py kept the record, it is the only `.par` file there.

The script prints the plan and asks before copying. It then offers to
`git add` the new and changed files, `git rm` the outdated ones and commit.
It never pushes. `--dry-run` prints the plan without asking or changing
anything.
