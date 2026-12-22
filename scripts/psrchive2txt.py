#!/usr/bin/env python
"""Convert PSRCHIVE template profile(s) to ASCII (<input>.txt).

Usage: python sm2txt.py file.sm [file2.sm ...]

Output has '#' header lines, then two columns: pulse phase (bin/nbin, 0 to 1)
and total intensity. The profile is not rotated, normalized, or
baseline-subtracted. Read it with:  phase, flux = np.loadtxt(fn, unpack=True)

Note that NANOGrav profiles are named *.sm since they are the smoothed template.
"""

import argparse

import numpy as np
import psrchive


def sm2txt(fname):
    ar = psrchive.Archive_load(fname)
    if ar.get_nchan() != 1 or ar.get_nsubint() != 1:
        raise ValueError(f"{fname}: expected 1 channel and 1 subint")
    # Do NOT call ar.dedisperse(): it rotates even a 1-channel profile if the
    # channel frequency differs from the archive's reference frequency, which
    # would destroy the template's phase zero point.
    ar.pscrunch()  # total intensity
    flux = ar.get_data()[0, 0, 0]
    phase = np.arange(len(flux)) / len(flux)

    header = "\n".join(
        [
            f"Source: {ar.get_source()}",
            f"Receiver: {ar.get_receiver_name()}",
            f"Backend: {ar.get_backend_name()}",
            f"Freq_MHz: {ar.get_Integration(0).get_centre_frequency(0)}",
            f"Nbin: {len(flux)}",
            f"Intensity_scale: {ar.get_scale()}",
            "phase intensity",
        ]
    )
    outname = fname + ".txt"
    np.savetxt(
        outname, np.column_stack([phase, flux]), fmt=["%.8f", "%.8g"], header=header
    )
    return outname


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Convert PSRCHIVE pulse profile templates (e.g. .sm files) to ASCII"
    )
    parser.add_argument("files", nargs="+", help="template file(s)")
    for f in parser.parse_args().files:
        print("Wrote", sm2txt(f))
