# Validation

When each number was measured (all on macOS arm64: gfortran 14.2, Apple clang 16, Python 3.13, numpy 2.5):

- **2026-09-27**, bandsolver 0.1.1, before deviation D-9: sections 1–4, except as listed below. D-9 halves the active volume fraction, so per-area quantities (currents, a) changed after it; none of the checks depend on it.
- **2026-09-28**: the D-14/D-15 checks and their effects.
- **2026-09-29**, for v0.3.0 (log variables, model.md §10): the corrected-mode rows of section 3 and the D-16 effects. The Fortran and C++ programs used bandsolver 0.1.2; the Python environment still had bandsolver 0.1.1.
- **2026-09-29**, bandsolver 0.1.2: section 6 (crystal model), except the rest row (2026-10-03).
- **2026-12-21**, bandsolver 0.1.3, on GitHub Actions (Ubuntu 24.04, gfortran 14, Python 3.12): section 7 (PyBaMM).

Test results are re-run on every change: the public checks run in CI (`pytest`) and recompute everything; no result files are stored in this repository. The exception is section 7: its tests need PyBaMM, so they run in their own workflow, and its plot is stored.

## 1. Reproduction of the original research code (private)

The original program and its archived outputs are kept privately (they contain third-party-derived solver code and research results). With `LFP_ORACLE_DIR` pointing at that material, `private_checks/` compares the faithful mode of every implementation with the archived `Time_Voltage.txt` files of five constant-current discharges (0.1C, 0.2C, 0.5C, 1C, 2C):

| Implementation | Result | Time at 1C |
|---|---|---|
| original program, rebuilt (`gfortran -O0`) | byte-identical to the archived files | 1.0 s |
| Python (`lfp_model`, faithful) | byte-identical | 3.4 s |
| Fortran (`fortran/lfp.f90`, faithful) | byte-identical | 0.38 s |
| C++ (`cpp/lfp.cpp`, faithful) | byte-identical | 0.23 s |

Byte-identical output required reproducing the original's single-precision literals, its implicit single-precision exchange current, its integer output timer, and building without fused multiply-add contraction (`-ffp-contract=off`). See [deviations.md](deviations.md) D-4.

## 2. Cross-language agreement (public, `tests/test_cross_language.py`)

| Comparison | Mode | Result |
|---|---|---|
| Fortran vs Python, 2C and 0.5C | faithful | identical files |
| C++ vs Python, 2C and 0.5C | faithful | identical files |
| Fortran vs Python, 2C and 0.5C | corrected | agree to rtol 1e-5 (rounding of the printed values) |
| C++ vs Python, 2C and 0.5C | corrected | agree to rtol 1e-5 |
| C++ vs Fortran, 2C and 0.5C | corrected | identical files |
| Full protocol cycle: Fortran, C++, Python | corrected | Fortran and C++ files identical except the Li_Nernst column during the final rest, where c(0) → c_ref and the value is round-off (about 10⁻¹⁴ mV); Python agrees to rtol 1e-5 |

## 3. Physics and numerics (public, `tests/test_physics.py`)

| Check | Corrected mode | Faithful mode |
|---|---|---|
| Assembled residual vs an independent face-by-face implementation of [model.md](model.md) §10 (perturbed mid-discharge state) | agree to 4 × 10⁻¹² relative | cation and current rows differ by O(1): D-2, D-11 |
| `bandsolver.check_jacobian` at a mid-discharge state | max error 5.8 × 10⁻⁷ (finite-difference noise) | sign error at node 1, solid-potential row: D-1 |
| Salt inventory over 1800 s at 1C | constant to 8 × 10⁻¹⁶ | −0.520 %: D-2 |
| Lithium into the solid / (I t/F) | 1 − 3 × 10⁻¹⁶ | 1 − 3 × 10⁻¹⁵ |
| Ionic current across the separator | = I to 10⁻⁹; anion flux < 10⁻⁶ I/F | −0.39 I (D-11) |
| Rest at equilibrium (no current, Φ₁ = U) | no change to 10⁻¹² | not tested |
| OCP Nernst term (D-14) | U(θ, 2c_bulk) − U(θ, c_bulk) = (RT/F)·ln 2 to 10⁻¹² relative | no term |
| OCP tails (D-16) | at most 0.3 mV at θ = 0.01 … 0.99; equal to (RT/F)·ln(10⁻⁴/θ) at θ = 10⁻⁸ and 10⁻¹² (and symmetrically at full) to 10⁻³ relative | no tails |
| Foil reference (D-15): residual unchanged when Φ₁ and Φ₂ are shifted by −(U_Li + η_Li) (perturbed state); V = Φ₁(collector) on the foil scale | to 10⁻⁹ of the largest residual entry | not applicable |
| Time-step convergence (Li-face ln(c/c_bulk) at t = 8 s, 2C, Δt = 1 … 0.125 s) | orders 0.96, 0.98 (backward Euler: 1) | |
| Mesh convergence (Φ₁ at the collector at 900 s, 2C, 26 … 201 nodes) | orders 2.21, 2.11 | |
| End of discharge | `cutoff_low`, located within 0.1 mV of 2.5 V; 0.7970 (2C) and 0.7973 (1C) electron equivalents | ends on a NaN (D-3) |
| Protocol cycle: 2C discharge, rest, 1C charge to 4.0 V, CV to 0.05C, rest (`tests/test_protocol.py`) | completes; the charge returns exactly the initial intercalated lithium (−θ₀·x_max, within 2 %); the final rest relaxes to the OCP (with its tails) within 2 mV | not applicable |

## 4. Effect of each fix on results

Measured by reverting one fix at a time in corrected mode, for a 1C discharge. ΔV is the change in cell voltage over the first 0.9 h, relative to corrected mode. These were measured before D-12 was introduced. D-12 changes only the reported counter-electrode overpotential, which is identical in every row, so the relative effects stand. D-12 itself shifts the cell voltage by −24.5 mV (0.1C) to −82 mV (2C); see [deviations.md](deviations.md#d-12-lithium-counter-electrode-overpotential). D-14 (OCP Nernst term) and D-15 (voltage against the lithium foil), added in v0.2.0, together shift a 1C discharge by −1.6 mV and a 2C discharge by −3.2 mV; see deviations.md for each. The v0.3.0 log formulation reproduces v0.2.0's discharges except for the OCP tails (D-16): at most 0.02 mV away from the ends of the discharge and 0.55 mV on the final drop to the cutoff (1C).

| Reverted | Mean ΔV | Max \|ΔV\| | Notes |
|---|---|---|---|
| D-1 (Li-face Φ₁ row sign) | n/a | n/a | With Newton iteration the doubled-gradient row makes the solve fail at once. The defect was latent in the original only because it does one solve per step from an exactly uniform Φ₁. |
| D-2 (ε on the separator boundary faces) | +0.37 mV | 0.40 mV | |
| D-11 (diffusion current missing from the residual) | +1.90 mV | 1.94 mV | the largest single effect |
| D-6 (finite-difference reaction derivatives) | 0.00 mV | 0.00 mV | Changes only Newton convergence. Near full lithiation, Newton then fails before the cutoff (0.7937 vs 0.7973 equivalents). |
| all (faithful mode: every defect, one solve per step) | +1.85 mV | 2.37 mV | |

For this cell (24 µm cathode, 1 M electrolyte) electrolyte transport is not limiting, so the transport defects shift the voltage by only millivolts. They would matter more for thick electrodes, high rates or dilute electrolytes.

## 5. Not covered yet

- Comparison with experimental data. This is done privately and never published with the repository.
- The original's crystal-scale code, which it never ran (D-8). The v0.4.0 crystal model (§6) is new, not a port.
- The α/β phase change inside the crystals.

## 6. Crystal model (v0.4.0, public, `tests/test_crystal.py`)

Measured on 2026-09-29 (same platform as above, bandsolver 0.1.2).

| Check | Result |
|---|---|
| A crystal under constant inward flux vs the exact long-time solution c₀ + (k+1)Jt/R + (JR/2D)(r²/R² − (k+1)/(k+3)) (backward Euler is exact for it, so the error is spatial) | max error 2.6 × 10⁻⁶ (slab), 3.9 × 10⁻⁶ (cylinder), 5.2 × 10⁻⁶ (sphere) at 41 nodes; mean θ exact to 10⁻¹² |
| Crystal mesh order (surface θ, 11 … 81 nodes) | 2.00, 2.00, 2.00 for all three shapes |
| Full uncondensed Jacobian vs central differences (perturbed mid-discharge state) | max relative error 5 × 10⁻⁹ |
| Condensed Newton step | converges quadratically (1C step: 9 × 10⁻⁴, 2 × 10⁻⁵, 2 × 10⁻⁸, 6 × 10⁻¹⁴); a Newton update of the full system at its solution is ≤ 2 × 10⁻¹⁴ |
| Lithium into the crystals / (I t/F) and salt inventory, 300 s at 1C | 1 − 1 × 10⁻¹⁶; constant to 2 × 10⁻¹⁶ |
| Uniform limit: max \|ΔV\| vs the uniform model over 1800 s at 1C | 3.1 mV (D_c = 10⁻¹¹), 0.33 mV (10⁻¹⁰), 33 µV (10⁻⁹), 3.3 µV (10⁻⁸), 0.033 µV (10⁻⁶): falls like 1/D_c |
| Time order (2C, Δt = 1 … 0.125 s) and electrode mesh order (26 … 201 nodes) | 1 and 2 (asserted in the tests) |
| Crystal nodes (sphere, D_c = 8 × 10⁻¹⁴, 2C): capacity to 2.5 V vs 81 nodes | +1.2 × 10⁻³ (11 nodes), +2.9 × 10⁻⁴ (21), +5.9 × 10⁻⁵ (41) equivalents |
| Small D_c = 10⁻¹⁷ at 1C | ends at `cutoff_low` |
| Rest after a 2C partial discharge (900 s), then 1800 s at I = 0 | voltage relaxes monotonically (by 0.13 mV); Φ₁ − Φ₂ ends within 2.1 µV of the OCP of the mean θ; the largest θ spread inside a crystal falls from 0.999 to 3.7 × 10⁻⁴ (the test asserts < 10⁻³, which D_c = 10⁻¹⁵ fails at 0.27) |
| Protocol cycle (2C discharge, rest, 1C charge to 4.0 V, CV to C/20, rest), D_c = 10⁻¹² | completes (the default D_c also completes; its CV hold lasts 1251 s) |
| CC-CV charge to the default V_max = 4.2 V, default D_c (Fortran, C++; `test_crystal_cccv_to_default_vmax`) | completes; every CV row within 10⁻⁶ V of 4.2 V (the CV hold starts with the crystal surfaces at θ ≈ 10⁻⁸) |
| D_c = 10⁻¹⁷, 2C and 5C charge with a 4.2 V hold (Fortran, C++) | the crystals cannot sustain the hold: both stop identically with `particles_empty`; no off-setpoint CV state is accepted |
| Fortran vs Python (2C; sphere, slab) | agree to rtol 10⁻⁵ |
| C++ vs Fortran (2C; sphere, cylinder) and the cycle | identical files (cycle: except the Li_Nernst round-off column, as in §2) |
| Uniform model and faithful mode | output byte-identical to v0.3.0 |

**Capacity to 2.5 V** (electron equivalents; uniform model 0.7973 at 1C, 0.7970 at 2C):

| D_c [cm²/s] | 1C | 2C |
|---|---|---|
| 10⁻¹² | 0.7914 | 0.7852 |
| 8 × 10⁻¹⁴ (default) | 0.7236 | 0.6498 |
| 10⁻¹⁴ | 0.3506 | 0.2124 |

**Cost.** A 1C discharge takes 9.6 s in Python against 5.9 s for the uniform model.

## 7. Comparison with PyBaMM (public, `tests/test_pybamm.py`)

The uniform-particle corrected model and [PyBaMM](https://pybamm.org) 26.12.1.0's half-cell Doyle-Fuller-Newman model (`working electrode: positive`, `particle: uniform profile`) solve the same equations with independent code, discretizations (box method and finite volumes) and time integrators (backward Euler and SUNDIALS IDA). [`benchmarks/pybamm_dfn.py`](../benchmarks/pybamm_dfn.py) runs both on the same cell. A [workflow](../.github/workflows/pybamm.yml) repeats the comparison weekly and on pull requests that change the model.

| Case | Capacity [equivalents] | PyBaMM − lfp-model | Max \|ΔV\| | Mean \|ΔV\| | Max \|Δc\|/c_bulk | Max \|ΔV\| one level coarser | lfp-model's own change | PyBaMM's own change |
|---|---|---|---|---|---|---|---|---|
| 24 µm, 0.5C | 0.79732 | −9 × 10⁻⁸ | 0.1 µV | < 0.1 µV | 3 × 10⁻⁷ | < 0.1 µV | < 0.1 µV | 0.1 µV |
| 24 µm, 1C | 0.79728 | −1 × 10⁻⁷ | 0.1 µV | < 0.1 µV | 3 × 10⁻⁷ | 0.1 µV | < 0.1 µV | 0.1 µV |
| 24 µm, 2C | 0.79697 | −2 × 10⁻⁷ | 0.1 µV | < 0.1 µV | 4 × 10⁻⁷ | 0.2 µV | < 0.1 µV | 0.1 µV |
| 24 µm, 5C | 0.79391 | −3 × 10⁻⁶ | 3.4 µV | 0.2 µV | 7 × 10⁻⁷ | 6.7 µV | 3.6 µV | 0.5 µV |
| 100 µm, 15C | 0.58898 | −2 × 10⁻⁵ | 22.8 µV | 4.4 µV | 4 × 10⁻⁵ | 60.3 µV | 41.1 µV | 3.6 µV |
| 24 µm, 5C, Valøen–Reimers table | 0.79373 | −3 × 10⁻⁶ | 1.2 µV | < 0.1 µV | 2 × 10⁻⁷ | 2.6 µV | 1.2 µV | 0.2 µV |
| 24 µm, 5C, Chen table | 0.79365 | −1 × 10⁻⁶ | 3.3 µV | 0.2 µV | 4 × 10⁻⁷ | 7.0 µV | 3.2 µV | 0.5 µV |
| 100 µm, 4C, Valøen–Reimers table | 0.78926 | −2 × 10⁻⁶ | 41.2 µV | 3.9 µV | 2 × 10⁻⁵ | 88.0 µV | 41.4 µV | 7.5 µV |
| 100 µm, 10C, Chen table | 0.66371 | −3 × 10⁻⁵ | 41.1 µV | 8.5 µV | 3 × 10⁻⁴ | 125.7 µV | 49.5 µV | 35.2 µV |

Voltages are compared at equal charge from 2 % to 95 % of the capacity, concentration profiles after 900 s divided by the C-rate. That is before the electrolyte runs out in the 100 µm case, so depletion is checked through the voltage and capacity only. "Own change" is the largest voltage change when a code's mesh (and lfp-model's time step) is refined from half the final resolution. The tests require the codes to agree within 5 µV (24 µm) and 0.1 mV (100 µm), each code's own change to be below 0.1 mV, capacities within 10⁻³ equivalents and concentrations within 10⁻³ c_bulk.

- **What remains is discretization error, mostly lfp-model's.** Where the difference exceeds 1 µV, it is about as large as lfp-model's own change or smaller, larger than PyBaMM's, and falls by half or more with one refinement.
- **The table cases test the concentrated-solution transport** (model.md §14). PyBaMM does not read the tables: it evaluates the published fits, most of them its own copies, held above the last row as lfp-model holds them. At 100 µm and 4C the Valøen–Reimers electrolyte reaches 1.8 M at the foil, where the cation's effective diffusivity is negative. At 100 µm and 10C the Chen electrolyte runs out at the back of the cathode and passes 10 M at the foil, five times the table's last row: a test of the numerics, not a prediction.
- **The 100 µm case tests electrolyte transport.** At 15C it delivers 75 % of the 24 µm cell's capacity (96 % at 10C), because the electrolyte runs out at the back of the cathode. The rate is chosen for that, not as a practical one.
- **The comparison detects a transport defect.** Building PyBaMM's separator transport with the cathode's porosity, a defect like D-2, shifts the 1C voltage by 478 µV.

**Mapping.** Both codes get the same OCP (with lfp-model's logarithmic end terms), exchange currents, capacity, effective transport and RT/F; `test_mapping_*` checks each against lfp-model's own functions. PyBaMM's temperature is set so that its RT/F equals lfp-model's rounded constants. Its electrolyte potential is measured against a lithium reference and lfp-model's is that minus (RT/F)·ln(c/c_bulk), the electrostatic potential of an ideal salt (D-14, D-15; model.md §14); the cell voltages are the same because c_Li,ref = c_bulk. Six of PyBaMM's defaults are changed:

| PyBaMM default | Here |
|---|---|
| A film resistance on the lithium foil | set to zero |
| Extra terms added to the OCP near θ = 0 and 1 | subtracted from the OCP passed in |
| Powers of solution variables smoothed below 10⁻³ | exchange currents written with exp and log, which are not smoothed |
| Conductivity averaged arithmetically onto the face between separator and cathode, which makes the voltage first order in the mesh | harmonic mean, second order (`"harmonic flux coefficients"`); the default adds 1.6 to 16.7 µV to the 24 µm cases |
| Conductivity held constant below 10 mol/m³ | limit lowered to 10⁻³ mol/m³ (changes the 100 µm, 15C case by 8 µV and 3 × 10⁻⁵ equivalents) |
| Concentration gradient at the foil set with 1/D extrapolated to it, then multiplied by D extrapolated to it. The product is not one when D depends on c, and the salt inventory drifts (by 0.6 % at 24 µm and 5C with the Chen table on the default mesh) | gradient divided by the same extrapolated D, so that exactly (1 − t₊)i/F enters; the drift is below 10⁻⁷. No effect when D is constant |

![Voltage curves of both codes and their difference](pybamm.png)

![The same for the electrolyte tables](pybamm_tables.png)

The comparison covers the corrected mode with uniform particles at constant current. It says nothing about parameter values, the crystal and agglomerate models, or experiments.
