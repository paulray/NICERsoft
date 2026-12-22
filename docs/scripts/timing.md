# Pulsar timing

Scripts for pulse phases, profiles, templates and TOAs. See {doc}`../guide/timing` for an overview.

(photon-toa)=
## photon_toa.py

```{argparse}
:filename: ../scripts/photon_toa.py
:func: get_parser
:prog: photon_toa.py
```

(photon-fit)=
## photon_fit.py

```{argparse}
:filename: ../scripts/photon_fit.py
:func: get_parser
:prog: photon_fit.py
```

(niphaseogram)=
## niphaseogram.py

```{argparse}
:filename: ../scripts/niphaseogram.py
:func: get_parser
:prog: niphaseogram.py
```

(plotphist)=
## plotphist.py

```{argparse}
:filename: ../scripts/plotphist.py
:func: get_parser
:prog: plotphist.py
```

(ni2dpulse)=
## ni2dpulse.py

```{argparse}
:filename: ../scripts/ni2dpulse.py
:func: get_parser
:prog: ni2dpulse.py
```

(nitemplate)=
## nitemplate.py

Interactive: the fit is controlled with the mouse and keyboard in the plot window.

```{argparse}
:filename: ../scripts/nitemplate.py
:func: get_parser
:prog: nitemplate.py
```

(fix-template)=
## fix_template.py

```{argparse}
:filename: ../scripts/fix_template.py
:func: get_parser
:prog: fix_template.py
```

(fitharms)=
## fitharms.py

```{argparse}
:filename: ../scripts/fitharms.py
:func: get_parser
:prog: fitharms.py
```

(findffdoterrs)=
## findffdoterrs.py

Refines F0 and F1 from a PRESTO `.bestprof` solution by maximizing the
unbinned photon likelihood. The pulse profile is the empirical Fourier-series
estimate (de Jager, Raubenheimer & Swanepoel 1989), so for weak signals this
maximizes Z²ₘ (Buccheri et al. 1983). Uncertainties come from the Fisher
information, marginalized over the absolute pulse phase. See the module
docstring for references.

```{argparse}
:filename: ../scripts/findffdoterrs.py
:func: get_parser
:prog: findffdoterrs.py
```

(calcrms)=
## calcrms.py

```{argparse}
:filename: ../scripts/calcrms.py
:func: get_parser
:prog: calcrms.py
```

(nioptcuts)=
## nioptcuts.py

Finds the energy range that maximizes the pulsation significance.

```{argparse}
:filename: ../scripts/nioptcuts.py
:func: get_parser
:prog: nioptcuts.py
```

(ni-htest-sortgti)=
## ni_Htest_sortgti.py

```{argparse}
:filename: ../scripts/ni_Htest_sortgti.py
:func: get_parser
:prog: ni_Htest_sortgti.py
```

(toafilt)=
## toafilt.py

```{argparse}
:filename: ../scripts/toafilt.py
:func: get_parser
:prog: toafilt.py
```

(pardiff)=
## pardiff.py

```{argparse}
:filename: ../scripts/pardiff.py
:func: get_parser
:prog: pardiff.py
```

(check-phase-alignment)=
## check_phase_alignment.py

Checks whether timing models give the same absolute phase for an X-ray photon,
and how far that phase can be trusted. Use it before comparing radio and X-ray
profiles, for example with `RPP-profile.py --radio`.

```{argparse}
:filename: ../scripts/check_phase_alignment.py
:func: get_parser
:prog: check_phase_alignment.py
```

(jodrellcrabmonthly2par)=
## jodrellcrabmonthly2par.py

Makes Crab pulsar timing models from the Jodrell Bank monthly ephemeris.

```{argparse}
:filename: ../scripts/jodrellcrabmonthly2par.py
:func: get_parser
:prog: jodrellcrabmonthly2par.py
```

(nicerfits2presto)=
## nicerfits2presto.py

```{argparse}
:filename: ../scripts/nicerfits2presto.py
:func: get_parser
:prog: nicerfits2presto.py
```
