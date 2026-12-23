# Concentrated-solution electrolyte from a table: design

Issue: #29. Approved 2026-12-22.

**Intent.** The corrected model derives the conductivity from D and t+ (Nernst-Einstein), about 20 mS/cm at 1 M; a
published LiPF6 fit gives 9.5. Let the electrolyte be described by measured properties instead.

**Goals**
- One input, `electrolyte_file` (`&electrolyte`), empty by default. Empty: the output is unchanged, byte for byte.
- The file is a text table read by Python, Fortran and C++: c, D, kappa, t+, thermodynamic factor (1 + dln f/dln c).
- It works with uniform particles, crystals and agglomerates, whose electrolyte fluxes share one routine per language.
- Two tables in `input/electrolytes/`, both at 25 C.

**Non-goals.** Temperature dependence (#26), a new default electrolyte, nmc111-model, solvent velocity.

**Approaches**
- **Table file, chosen:** any electrolyte without touching the code. Costs a file next to the input.
- Named formulas in the code: no file, but every electrolyte is written three times.
- Extending the exponential fitting to the full diffusion term: rejected. The cation's effective diffusivity becomes
  negative for Valoen-Reimers above about 1.5 M, and the fitted flux jumps where it crosses zero.

**Equations.** With i the ionic current and phi2 = (potential against a lithium reference) - (RT/F) ln(c/c_bulk):

    N+ = -D grad c + t+ i/F,   N- = -D grad c - (1 - t+) i/F
    i  = -kappa grad phi2 + kappa (RT/F) [2 (1 - t+) chi - 1] grad ln c

This choice of phi2 leaves the kinetics (D-14) and the foil (D-15) as they are. Each flux is split into an ideal ion
with diffusivity P+ = t+ L, P- = (1 - t+) L, L = kappa R T/(F^2 c), kept in the exponential fitting, and a remainder
-E grad c, centred:

    E+ = D - 2 t+ (1 - t+) chi L,   E- = D - 2 (1 - t+) L [1 - (1 - t+) chi]

For an ideal dilute salt E+ = E- = 0 and the scheme is today's.

**Interpolation.** PCHIP (monotone cubic) in ln c of D, kappa/c, t+ and chi; the end values are held outside the table
(so kappa is proportional to c below it). The first derivative is continuous between the rows and jumps only where the
values start to be held; zero end slopes would avoid that but distort the end intervals. A run whose concentration passes the last row says so. Face values: the mean of ln c.

**Data**
- `LiPF6_PC-EC-DMC_Valoen2005.dat`: Valoen & Reimers 2005, all four properties. The fits were checked against MPET's
  code (all four) and PyBaMM's (D, kappa), not against the paper, which is not openly readable.
- `LiPF6_EC-EMC_Chen2020.dat`: D and kappa of Nyman et al. 2008 with t+ = 0.2594 and chi = 1, as Chen et al. 2020 use
  them. Nyman's own t+(c) and chi(c) are left out: no readable source for them was found.
