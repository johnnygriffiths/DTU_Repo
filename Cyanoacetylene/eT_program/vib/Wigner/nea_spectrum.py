"""Build a nuclear ensemble spectrum from the eT outputs of the Wigner geometries.

For every finished output in eT_inputs/<edge>/ the excitation energies and
oscillator strengths are read. Each stick is broadened with a Voigt profile
(Lorentzian for the core-hole lifetime, Gaussian for the instrument) and the
spectrum is averaged over the geometries.

Writes, per edge:
    <edge>_nea_sticks.dat    sample, state, energy (eV), oscillator strength
    <edge>_nea_spectrum.dat  energy (eV), intensity, standard error

Usage:
    python nea_spectrum.py [edge ...] [--lorentz-fwhm 0.1] [--gauss-fwhm 0.03]
                           [--step 0.005]
"""
import argparse
import glob
import os
import re

import numpy as np
from scipy.special import voigt_profile

ENERGY = re.compile(r"Excitation energy \(n->m\) \[eV\]:\s+([-\d.]+)")
STRENGTH = re.compile(r"Oscillator strength \(length gauge\):\s+([-\d.Ee+]+)")
SAMPLE = re.compile(r"_(\d+)\.out$")


def parse_output(path):
    """Return (energies, strengths), or None if the run did not finish."""
    text = open(path, errors="replace").read()
    if "eT terminated successfully" not in text:
        return None
    energies = [float(v) for v in ENERGY.findall(text)]
    strengths = [float(v) for v in STRENGTH.findall(text)]
    if not energies or len(energies) != len(strengths):
        return None
    return np.array(energies), np.array(strengths)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("edges", nargs="*", default=["C", "N"])
    ap.add_argument("--dir", default="eT_inputs")
    ap.add_argument("--lorentz-fwhm", type=float, default=0.1,
                    help="Lorentzian full width at half maximum per stick (eV)")
    ap.add_argument("--gauss-fwhm", type=float, default=0.03,
                    help="Gaussian full width at half maximum per stick (eV)")
    ap.add_argument("--step", type=float, default=0.005, help="grid step (eV)")
    ap.add_argument("--margin", type=float, default=2.0,
                    help="grid range beyond the lowest and highest stick (eV)")
    args = ap.parse_args()

    sigma = args.gauss_fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))  # Gaussian std
    gamma = args.lorentz_fwhm / 2.0                               # Lorentzian HWHM

    for edge in args.edges:
        inputs = sorted(glob.glob(os.path.join(args.dir, edge, "*.inp")))
        results, missing = {}, []
        for inp in inputs:
            out = inp[:-4] + ".out"
            data = parse_output(out) if os.path.exists(out) else None
            if data is None:
                missing.append(os.path.basename(inp))
            else:
                results[int(SAMPLE.search(out).group(1))] = data

        print(f"{edge} edge: {len(results)} of {len(inputs)} outputs finished")
        if missing:
            print("  not finished:", ", ".join(missing))
        if not results:
            continue

        with open(f"{edge}_nea_sticks.dat", "w") as f:
            f.write("# sample  state  energy_eV  oscillator_strength\n")
            for k in sorted(results):
                for n, (e, s) in enumerate(zip(*results[k]), 1):
                    f.write(f"{k:6d} {n:4d} {e:16.8f} {s:16.10f}\n")

        all_e = np.concatenate([e for e, _ in results.values()])
        grid = np.arange(all_e.min() - args.margin, all_e.max() + args.margin, args.step)

        # One broadened spectrum per geometry, then average over geometries
        per_sample = np.array([
            (s[:, None] * voigt_profile(grid[None, :] - e[:, None], sigma, gamma)).sum(0)
            for e, s in results.values()])
        mean = per_sample.mean(0)
        n = len(per_sample)
        err = per_sample.std(0, ddof=1) / np.sqrt(n) if n > 1 else np.zeros_like(mean)

        np.savetxt(f"{edge}_nea_spectrum.dat", np.column_stack([grid, mean, err]),
                   header="energy_eV  intensity  standard_error", fmt="%16.8f")
        print(f"  wrote {edge}_nea_sticks.dat and {edge}_nea_spectrum.dat "
              f"(maximum at {grid[mean.argmax()]:.2f} eV)")


if __name__ == "__main__":
    main()
