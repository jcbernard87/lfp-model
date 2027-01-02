# Changelog

## Unreleased

- **bandsolver 0.2.0** (CMake fetch, CI, README): the library's results are bit-identical to 0.1.3, so the output is unchanged.
- **Shared code moved to bandsolver (Python, internal):** the protocol driver, the protocol and input-file readers, restart files, output and the mesh come from `bandsolver.cell`, which nmc111-model and znmno2-model use too. The modules `driver`, `protocol`, `restart` and `output` are gone. The Python package needs bandsolver 0.2.0 or newer. Output files are unchanged, byte for byte.
- **Unused code removed (internal):** the corrected model in concentration form, which no run used since the log variables, is gone from all three languages, with `kinetics.reaction_derivatives_analytic`, `exchange_current_and_slope` and `ocp_slope` in Python. `model.Assembler` accepts faithful mode only. Output is unchanged.
- **Embedded solver checked against bandsolver:** a test compares the C++ program's own copy of the BAND solver with the library (v0.1.3) on 1,600 random systems, singular ones included. They agree exactly.
- **Shorter routines in the Fortran and C++ programs (internal):** each is still one program with the same output. The C++ `main` of over 700 lines is now a cell, an output and a protocol driver; the Fortran program is split the same way.
- **Particle models share their code (Python, internal):** the crystal and agglomerate models use one condensed Newton iteration (`particles.py`), and every output table is written by one function. Output files are unchanged.
- **Fix (Python):** a run stopped by `max_steps` ends with a row of its last state, like every other exit. Before, the last steps since the last row were missing, and the final profile belonged to no row.
- **`pivot` (Python):** `run(p, pivot=...)` is an error in corrected mode, which always uses partial pivoting and ignored it.
- **Default input in the package (Python):** `python -m lfp_model` without an input file works from an installed package too; before, only from a source checkout.
- **Checked parameters** (all three implementations): values no run can use are an error with the parameter's name, when a `Params` is built in Python and before the run starts in the Fortran and C++ programs. Before, a porosity above 1, `write_interval = 0` or `n_steps = 0` ran to meaningless numbers or stopped later with an unrelated message. `cycles` below 1 ran one cycle; it is an error now. Valid inputs give the same output.
- **Strict input files** (all three implementations): a typing mistake in the input file is now an error. Before, an integer setting with a fraction was cut (`nj = 50.7` ran with 50; Fortran rejected it), a group without its closing `/` was skipped and left its settings at their defaults, and extra values, repeated names, NaN and infinity were accepted. Text outside the groups, and repeated keys and NaN in `steps`, are errors too. Files that the three programs read alike are read as before.
- **Fix (Python, faithful mode):** a charge (negative `C_rate`) or zero current stopped with "math domain error" on the first output row. Like the Fortran and C++ programs, Python now writes what the original's formula gives: NaN voltages on charge and infinite ones at zero current (D-12).
- **Concentrated-solution electrolyte** (corrected mode, all particle models and all three languages; #29): `electrolyte_file` names a table of diffusivity, conductivity, transference number and thermodynamic factor against concentration, used instead of `D` and `t_plus` (docs/model.md section 14). Two LiPF₆ tables in `input/electrolytes/`. Checked against PyBaMM with the published fits: the voltages agree within 0.05 mV. Off by default: the output is unchanged.
- **Comparison with PyBaMM** (#28): the uniform-particle corrected model and PyBaMM's half-cell DFN agree within 0.03 mV between 2 % and 95 % of the capacity, from 0.5C to an electrolyte-limited discharge (docs/validation.md section 7). New optional extra `benchmark`, `benchmarks/pybamm_dfn.py`, `tests/test_pybamm.py` and a weekly workflow. No change to the model.

## 0.7.0 (2026-11-10)

- **bandsolver 0.1.3** (CMake fetch, CI, README): its Fortran small-block solve is faster and bit-identical, so the output is unchanged. CI runs on macOS 15 (GitHub retired its macOS 14 runners on 2 November 2026).
- **Configurable output** (corrected mode, all three languages; #22): `columns` chooses the time-series columns; `profile_file` writes c, φ₁, φ₂ and θ (and the crystal or agglomerate surface θ) against x in one long table, with every `profile_every`-th output row, at `profile_times` and at the end; `profile_vars` chooses the variables. Off by default: the output is unchanged.
- **Restart files** (corrected mode, all three languages; #23): `restart_write` writes the final state, time, capacity and current; `restart_read` starts a run from it. A continued run repeats the run it continues exactly (byte for byte in Fortran and C++); the implementations read each other's files.
- **CI** (#27): every supported Python version (3.9-3.13), coverage in the run summary; the native-input test fixture checks every value it sets.

## 0.6.0 (2026-10-14)

- **Agglomerate model** (`particle_model = 'agglomerate'`, corrected mode, all three languages): porous agglomerates of uniform crystals at every cathode volume, with their own pore electrolyte and solid conduction, condensed into the electrode's Newton step. Ported from nmc111-model with LiFePO₄'s kinetics; inputs in a new `&agglomerate` group (`nja`, `R_agg`, `eps_agg`, `tau_agg`, `sigma_agg`), crystals of radius `R_p`. Output columns as for the crystal model; `input/examples/agglomerate.nml`; docs/model.md §13. Fortran and C++ identical, Python to the printed precision; tested for conservation of lithium and salt, the full residuals after a condensed step, quadratic Newton convergence, the uniform limit, first order in time and second order in both meshes.
- **Tests:** the `run_native` fixture now sets a value that shares a line with other names in `default.nml` (e.g. `n_steps`); before, the default on that line overrode it, so a native CV sub-step test ran with 1 s steps instead of 10 s (it passes with 10 s).
- **Fix:** a '/' inside a quoted value (an output path with directories) ended the namelist group in the C++ and Python readers, so the C++ program stopped with "cannot write" and Python lost the value. Both now treat quoted text as text, as the Fortran program does.
- **Adaptive time stepping** (corrected mode, all three languages; #18): `dt_mode = 'adaptive'` chooses each time step from backward Euler's local error estimate (linear predictor), against `rtol` and `atol`, within `dt_min` and `dt_max`; steps land on the output times. The default stays `dt_mode = 'fixed'`, so existing inputs give the same output.

## 0.5.0 (2026-10-05)

- **Example input** `input/examples/crystal.nml`: the default parameters with the crystal model (#17).
- **Output:** the crystal model writes four more columns: the surface and volume-mean θ of the crystals next to the separator and the collector (#16). The uniform output is unchanged.
- **Input checks:** the Fortran and C++ programs reject an unknown namelist group (they skipped it silently), the C++ program rejects a name in the wrong group (it accepted any group), and all three reject a group that appears twice (Fortran read the first, C++ merged them, Python kept the last). The Fortran program names the offending entry.
- **Driver** (corrected mode, all three languages): a constant-voltage step proceeds in sub-steps when no current holds the voltage for a whole time step (halving down to 10⁻¹⁰ s, as constant-current steps do). A 4.2 V hold right after a 2C discharge stopped with `particles_empty` and now runs to its current limit (#11).
- **Tests and CI:** uniform-limit scaling, sigmoid precision, quadratic Newton convergence, a minimal input, electrolyte depletion, a Python crystal CC-CV (#7, #9, #12–#15); ruff lint and a required Windows job (#19, #20); tests read text files as UTF-8.

## 0.4.0 (2026-10-03)

A crystal scale in corrected mode; faithful mode is unchanged, and the uniform model's output is byte-identical to 0.3.0 except in the two driver cases fixed below.

- **Crystal model** (`particle_model = 'crystal'`, docs/model.md §12): each cathode volume holds a crystal with solid-state diffusion, `crystal_shape` = `'sphere'` (default), `'cylinder'` or `'slab'`, solved together with the electrode by a condensed Newton step. The original's inactive crystal code is not ported (D-8); the α/β phase change is not included.
- **Inputs:** `particle_model`, `crystal_shape` and `D_c` (default 8 × 10⁻¹⁴ cm²/s, the original's `diff_c`) in `&active`; `nj_crystal` (default 21) in `&cell`.
- **Notebook** `04_crystal_scale`: profiles inside the crystals, capacity against rate and D_c, the uniform limit and the three shapes.
- Requires bandsolver 0.1.2.
- **Driver fixes** (corrected mode, all three languages): a cc discharge ends only at its `Vmin` and a charge only at its `Vmax`, as documented (both bounds were applied, so a step starting beyond the other bound stopped at once as a cutoff); when a time step cannot be solved, the exit row is the last converged sub-step, not the state at the start of the time step (the capacity of the partial step was lost). Found while porting the Zn/MnO₂ model.

## 0.3.0 (2026-10-03)

Corrected mode is reformulated so that physical limits are reached smoothly; faithful mode is unchanged (still byte-identical to the original).

- **Corrected mode, log variables (model.md §10):** the unknowns are u = ln(c/c_bulk), Φ₁, Φ₂ and the particles' log-odds s = ln(θ/(1−θ)), so c > 0 and 0 < θ < 1 by construction. Ion fluxes use exponential fitting (Scharfetter–Gummel). The electrolyte can run out and particles can fill or empty without clipping. Salt and lithium are conserved to round-off. This supersedes the exchange-current regularization D-13.
- **Corrected mode, OCP tails (D-16):** the LFP open-circuit potential has ideal-solution tails at empty and full (θ_e = 10⁻⁴), so particles approach either end asymptotically. They change U by at most 0.25 mV between 1 % and 99 % lithiation. Discharges change by at most 0.02 mV away from the ends and 0.55 mV on the final drop to the cutoff (1C). After a full charge the rest voltage relaxes to 3.76 V instead of 3.43 V.
- **Input:** new `kappa_bg` in `&electrolyte` (default 10⁻⁸ S/cm), the solvent's background conductivity, which keeps Φ₂ defined where the salt is exhausted.
- **Driver:** sub-steps halve down to 10⁻¹⁰ s and double again after each success; a time step gives up after 200 failures. When a step cannot be solved, the exit reason names the limit reached (`electrolyte_depleted`, `particles_full`, `particles_empty`), or `solver_fail` if none applies, and the last row reports the state at the start of that step.
- Python: `lfp_model.logcore` and `lfp_model.logmodel.LogModel` (with `conc` and `cs` to convert a state to concentrations); `Result.final_state` in corrected mode now holds (u, Φ₁, Φ₂, s). The package's `__version__` was stale at 0.1.0 and is now 0.3.0.

## 0.2.0 (2026-09-28)

Changes to inputs and to corrected-mode results; faithful mode is unchanged (still byte-identical to the original).

- **Input:** the cathode thickness is now `L_cath_um` in µm (default 24) in the `&cell` group, replacing `L_cath` in cm. The original computes the thickness as `24 * 1.0d-4`, which a decimal literal in cm cannot reproduce exactly. Replace `L_cath = 24.0d-4` with `L_cath_um = 24` in existing input files.
- **Corrected mode, voltage reference (D-15):** potentials are referenced to the lithium foil (0 V). The cell voltage now includes the foil's Nernst term, V = Φ₁(collector) − U_Li − η_Li. Constant-voltage steps hold this voltage. The output has a new tenth column, `Li_Nernst` (mV).
- **Corrected mode, OCP (D-14):** the LFP open-circuit potential includes the electrolyte Nernst term (RT/F)·ln(c/c_bulk), with its exact derivative in the Jacobian.
- Together these shift a corrected 1C discharge by −1.6 mV and a 2C discharge by −3.2 mV. Capacities are unchanged.
- Python: `kinetics.ocp(p, cs, c=None)`, `kinetics.li_foil`, `simulate.foil_shift` and `simulate.foil_referenced`.

## 0.1.0 (2026-09-28)

First public version.

- Fortran (`fortran/lfp.f90`), C++ (`cpp/lfp.cpp`) and Python (`lfp_model`) implementations that read one namelist input file and write the same output.
- Faithful mode reproduces the original research program's output byte for byte.
- Corrected mode fixes the defects listed in `docs/deviations.md`:
  - diffusion current in the ionic-current residual
  - separator porosity on the boundary faces
  - voltage cutoffs
  - Newton iteration with exact kinetic derivatives
  - the Li-foil boundary-row sign
  - double precision throughout
  - active fraction of the solid phase
  - Butler–Volmer lithium counter electrode
- Cycling protocols in corrected mode: constant current, constant voltage and rest steps, repeated `cycles` times (`docs/protocol.md`).
- Test suite (conservation, independent residual, Jacobian, convergence, protocols, cross-language agreement), CI, and three tutorial notebooks.
