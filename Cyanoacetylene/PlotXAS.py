import numpy as np
import matplotlib.pyplot as plt

BASIS = "pVDZ" # pVDZ (cc-pVDZ), augPVTZ (aug-cc-pVTZ), 6311(6-311++G**)
ATOM = "N" # C or N
INPUT_FILE = f"FilteredQChemOutput/FilteredXAS-{ATOM}-{BASIS}.txt" 

BROADENING = "gaussian"   # "gaussian" or "lorentzian"
FWHM = 0.5                # full width at half maximum, in eV
# width of a spectrum curve measured between those points on the y-axis which are half the maximum amplitude

ENERGY_PADDING = 5.0      # Padding for visual clarity
NPOINTS = 4000             # number of points on the broadened-spectrum grid

def read_data(filename):
    """
    Reads a file like:

        Excitation energy (eV)  Oscillator strength (a.u)
                     404.216610                   0.000235
                     405.463911                   0.000076
                     ...

    i.e. one header line followed by two whitespace-delimited numeric
    columns: excitation energy, oscillator strength.
    """
    data = np.loadtxt(filename, skiprows=1)
    energies = data[:, 0]
    osc_strengths = data[:, 1]
    return energies, osc_strengths


def gaussian(x, x0, fwhm):
    """
    Generate Gaussian distribution 

    g(x) = 1/{1=sigma * sqrt{2\pi}} * exp(-1/2 * ((x-x0)/sigma)**2)
    """
    sigma = fwhm / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    return (1.0 / (sigma * np.sqrt(2.0 * np.pi))) * \
           np.exp(-0.5 * ((x - x0) / sigma) ** 2)


def lorentzian(x, x0, fwhm):
    gamma = fwhm / 2.0
    return (1.0 / np.pi) * gamma / ((x - x0) ** 2 + gamma ** 2)


def broaden_spectrum(energies, osc_strengths, grid, fwhm, kind="gaussian"):
    """Sum of normalized lineshapes, each weighted by its oscillator strength."""
    lineshape = gaussian if kind == "gaussian" else lorentzian
    spectrum = np.zeros_like(grid)
    for e, f in zip(energies, osc_strengths):
        spectrum += f * lineshape(grid, e, fwhm)
    return spectrum

def main():
    energies, osc_strengths = read_data(INPUT_FILE)

    grid = np.linspace(energies.min() - ENERGY_PADDING,
                        energies.max() + ENERGY_PADDING,
                        NPOINTS)

    spectrum = broaden_spectrum(energies, osc_strengths, grid,
                                 FWHM, kind=BROADENING)

    fig, ax = plt.subplots(figsize=(8, 5))

    # Stick spectrum (raw transitions)
    ax.vlines(energies, 0, osc_strengths, color="0.6", lw=1,
               label="Stick spectrum")

    # Broadened spectrum, scaled onto a second axis so both are visible
    ax2 = ax.twinx()
    ax2.plot(grid, spectrum, color="C0", lw=2,
              label=f"{BROADENING.capitalize()} broadened (FWHM={FWHM})")

    ax.set_xlabel("Excitation energy (eV)")
    ax.set_ylabel("Oscillator strength (stick)")

    lines1, labels1 = ax.get_legend_handles_labels()
    
    ax.legend(lines1, labels1, loc="upper right")

    ax.set_title(f"XAS Spectrum for {ATOM} in ({BASIS}) basis set")
    fig.tight_layout()
    fig.savefig(f"xas_{ATOM}_{BASIS}.png", dpi=300)
    plt.show()

    print("Saved plot to xas_spectrum.png")


if __name__ == "__main__":
    main()