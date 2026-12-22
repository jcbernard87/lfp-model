"""Write the electrolyte tables of input/electrolytes/ from the published fits: python scripts/make_electrolytes.py

Each fit takes c [mol/l] and returns D [cm2/s], kappa [S/cm], t+ and the thermodynamic factor 1 + dln f/dln c.
"""
from pathlib import Path

import numpy as np

T = 298.15     # K


def valoen2005(c):
    D = 10.0 ** (-4.43 - 54.0 / (T - 229.0 - 5.0 * c) - 0.22 * c)
    kappa = 1.0e-3 * c * (-10.5 + 0.668 * c + 0.494 * c ** 2 + 0.074 * T - 0.0178 * c * T - 8.86e-4 * c ** 2 * T
                          - 6.96e-5 * T ** 2 + 2.8e-5 * c * T ** 2) ** 2
    t = np.full_like(c, 0.38)
    return D, kappa, t, (0.601 - 0.24 * c ** 0.5 + 0.982 * (1.0 - 0.0052 * (T - 294.0)) * c ** 1.5) / (1.0 - t)


def chen2020(c):
    D = 1.0e4 * (8.794e-11 * c ** 2 - 3.972e-10 * c + 4.862e-10)
    kappa = 1.0e-2 * (0.1297 * c ** 3 - 2.51 * c ** 1.5 + 3.329 * c)
    return D, kappa, np.full_like(c, 0.2594), np.ones_like(c)


# file: (fit, last row [mol/l])
FITS = {"LiPF6_PC-EC-DMC_Valoen2005.dat": (valoen2005, 3.0), "LiPF6_EC-EMC_Chen2020.dat": (chen2020, 2.0)}

HEADER = {
    "LiPF6_PC-EC-DMC_Valoen2005.dat": """\
# LiPF6 in PC/EC/DMC at 25 C: the fits of L. O. Valoen and J. N. Reimers, J. Electrochem. Soc. 152, A882 (2005).
""",
    "LiPF6_EC-EMC_Chen2020.dat": """\
# LiPF6 in EC:EMC 3:7 at 25 C, as used by C.-H. Chen et al., J. Electrochem. Soc. 167, 080534 (2020):
# D and kappa fitted by A. Nyman, M. Behm and G. Lindbergh, Electrochim. Acta 53, 6356 (2008), measured from 0.2 to
# 2 mol/l, with a constant t+ = 0.2594 and a thermodynamic factor of 1 (not Nyman's own t+ and factor).
""",
}


def grid(top):
    """Rows [mol/l]: close enough for 1e-4 between them."""
    low = np.geomspace(0.001, 0.25, 50)
    return np.concatenate([np.round(low, 7), np.arange(11, round(top / 0.025) + 1) * 0.025])


def main():
    out = Path(__file__).resolve().parents[1] / "input" / "electrolytes"
    for name, (fit, top) in FITS.items():
        c = grid(top)
        with open(out / name, "w", encoding="ascii", newline="\n") as fh:
            fh.write(HEADER[name] + "# Written by scripts/make_electrolytes.py. Format: docs/model.md section 14.\n"
                     "# c [mol/cm3]    D [cm2/s]        kappa [S/cm]     t+          1 + dln f/dln c\n")
            for row in zip(c * 1.0e-3, *fit(c)):
                fh.write("{:.6e}  {:.9e}  {:.9e}  {:.9f}  {:.9f}\n".format(*row))


if __name__ == "__main__":
    main()
