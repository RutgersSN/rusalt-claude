# Part of rusalt_claude.  Authors: Saurabh W. Jha (Rutgers) and Claude Opus 5.6 (Anthropic)
"""Classify a supernova spectrum with Superfit (NGSF).

  superfit spectrum.dat -z 0.0057          at a known redshift
  superfit spectrum.dat --zrange 0 0.1     search redshifts, in steps of 0.01

Writes <name>.csv (all matches, best first) and plots of the best few into the
output folder. The spectrum is a text file of wavelength and flux; a third
column is not used unless you give --error included.
"""
import argparse
import csv
import json
import os
import subprocess
import sys

NGSF = os.path.join(sys.prefix, "share", "superfit", "NGSF")
GALAXIES = ["E", "S0", "Sa", "Sb", "SB1", "SB2", "SB3", "SB4", "SB5", "SB6", "Sc"]


def main():
    types = sorted(os.listdir(os.path.join(NGSF, "bank", "original_resolution", "sne")))
    types = [t for t in types if not t.startswith(".")]
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("spectrum")
    z = p.add_mutually_exclusive_group(required=True)
    z.add_argument("-z", type=float, help="known redshift; also masks host galaxy lines")
    z.add_argument("--zrange", type=float, nargs=2, metavar=("MIN", "MAX"))
    p.add_argument("--dz", type=float, default=0.01, help="redshift step (default 0.01)")
    p.add_argument("--av", type=float, nargs=2, metavar=("MIN", "MAX"), default=(-2, 2),
                   help="range of A_V (default -2 2)")
    p.add_argument("--dav", type=float, default=0.2, help="A_V step (default 0.2)")
    p.add_argument("--resolution", type=int, choices=(10, 20, 30), default=10,
                   help="bin size in Angstroms (default 10)")
    p.add_argument("--types", nargs="+", choices=types, metavar="TYPE", default=types,
                   help="only these types: " + ", ".join(types))
    p.add_argument("--error", choices=("sg", "linear", "included"), default="sg",
                   help="noise estimate: Savitzky-Golay (default), linear, or the third column")
    p.add_argument("--keep-telluric", action="store_true", help="do not mask the A band")
    p.add_argument("--plots", type=int, default=3, help="number of best fits to plot (default 3)")
    p.add_argument("-o", "--output", default=".", help="output folder (default: this one)")
    a = p.parse_args()

    spectrum = os.path.abspath(a.spectrum)
    if not os.path.isfile(spectrum):
        p.error(f"no such file: {a.spectrum}")
    out = os.path.abspath(a.output)
    os.makedirs(out, exist_ok=True)
    known = a.z is not None
    params = {
        "object_to_fit": spectrum, "saving_results_path": os.path.join(out, ""),
        "use_exact_z": int(known), "z_exact": a.z if known else 0,
        "z_range_begin": 0 if known else a.zrange[0],
        "z_range_end": 0 if known else a.zrange[1], "z_int": a.dz,
        "resolution": a.resolution, "temp_sn_tr": a.types, "temp_gal_tr": GALAXIES,
        "lower_lam": 0, "upper_lam": 0, "error_spectrum": a.error,
        "show_plot": 0, "show_plot_png": True, "how_many_plots": a.plots,
        "mask_galaxy_lines": int(known), "mask_telluric": int(not a.keep_telluric),
        "minimum_overlap": 0.7, "epoch_high": 0, "epoch_low": 0,
        "Alam_high": a.av[1], "Alam_low": a.av[0], "Alam_interval": a.dav,
    }

    # Superfit finds its template bank relative to the folder it runs in.
    env = dict(os.environ, MPLBACKEND="Agg")
    run = subprocess.Popen([sys.executable, "run.py", json.dumps(params)], cwd=NGSF, env=env,
                           stdout=subprocess.PIPE, text=True)
    for line in run.stdout:
        if not line.startswith(("Selecting templates", "Selected templates")):
            print(line, end="", flush=True)
    if run.wait():
        sys.exit(run.returncode)

    table = os.path.join(out, os.path.splitext(os.path.basename(spectrum))[0] + ".csv")
    with open(table) as f:
        rows = list(csv.DictReader(f))
    print(f"\n{'':3} {'template':52} {'host':5} {'z':>7} {'A_V':>5} {'SN %':>5} {'chi2/dof':>9}")
    for i, r in enumerate(rows[:10], 1):
        print(f"{i:3} {r['SN']:52} {r['GALAXY']:5} {float(r['Z']):7.4f} {float(r['A_v']):5.1f} "
              f"{100 * float(r['Frac(SN)']):5.1f} {float(r['CHI2/dof']):9.2f}")
    print(f"\nAll matches: {table}")


if __name__ == "__main__":
    main()
