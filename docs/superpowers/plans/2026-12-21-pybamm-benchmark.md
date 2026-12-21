# PyBaMM benchmark implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Compare lfp-model's uniform-particle corrected model with PyBaMM's half-cell DFN, live, at several rates.

**Architecture:** One module maps `Params` to PyBaMM parameters, runs both codes and compares the curves. A test asserts
the tolerances; a separate workflow runs it. The model code is not touched.

**Tech stack:** Python 3.12 on GitHub Actions, PyBaMM 26.12.1.0, bandsolver 0.1.3, pytest, matplotlib.

**Spec:** [2026-12-21-pybamm-benchmark-design.md](../specs/2026-12-21-pybamm-benchmark-design.md)

## Global constraints

- No change under `python/`, `fortran/`, `cpp/`; PyBaMM is an optional extra (it needs Python >= 3.11; the package keeps 3.9).
- `PYBAMM_DISABLE_TELEMETRY=true` wherever PyBaMM is imported.
- Plateau tolerance target: 0.1 mV, both codes refined. A miss is investigated, never absorbed by loosening.
- Windows application control blocks PyBaMM's and bandsolver's DLLs on the development laptop: all runs are on GitHub.
- Branch `pybamm-benchmark`; do not edit `ci.yml` (PR #32 changes it).

## Review focus

1. PyBaMM not installed: the tests skip, the normal suite still passes (Task 1).
2. A solver that stops early: the case fails with a message; it is not compared over a shorter range (Task 2).
3. Agreement by accident on an unrefined mesh: each code's own refinement error is asserted (Task 3).
4. A benchmark too blunt to see a defect: a deliberate D-2-sized transport error must fail it (Task 3).
5. A PyBaMM release that changes names or defaults: the version is pinned (Task 1).

## Files

- Create `benchmarks/pybamm_dfn.py`: mapping, runs, comparison, command line.
- Create `tests/test_pybamm.py`; `.github/workflows/pybamm.yml`.
- Modify `pyproject.toml` (extra `benchmark`), `docs/validation.md`, `README.md`, `CHANGELOG.md`.

### Task 1: Parameter mapping and workflow

**Produces:** `pybamm_parameters(p: Params) -> pybamm.ParameterValues`; extra `benchmark`.

- [ ] Write `test_mapping`: starts from `pytest.importorskip("pybamm")`; for a default `Params`, evaluating the PyBaMM
  parameters gives, to 1e-12 relative, lfp-model's own OCP with tails, i0 and foil i0 at theta = 0.01, 0.5, 0.99 and
  c = 0.1, 1, 2 M (SI units).
- [ ] Implement the mapping:

  | PyBaMM | Value from `Params` |
  |---|---|
  | T | p.T (p.R/p.F) / (R/F of PyBaMM), so RT/F is identical |
  | c_s,max | lfp-model's, times p.F/F of PyBaMM, so the capacity in coulombs is identical |
  | Transport efficiency | cathode exponent 1.5; separator exponent ln(eps_sep/tau_sep)/ln(eps_sep) |
  | Solid conductivity | (1 - eps) sigma, with electrode exponent 0 |
  | D_e, t+, thermodynamic factor | D, t_plus, 1 |
  | kappa_e(c) | F^2 c (D+ + D-)/(RT) + kappa_bg |
  | OCP | U_fit(theta) + U_tail, without the Nernst term (PyBaMM's potential already contains it) |
  | Foil kinetics | symmetric Butler-Volmer, i0 = F k_Li sqrt(c c_Li_ref) |

- [ ] Add the `benchmark` extra (`pybamm==26.12.1.0; python_version >= '3.11'`, `matplotlib`) and `pybamm.yml`: Python
  3.12 on `ubuntu-24.04`, GCC 14 installed as in PR #32, 30 min limit; weekly, on demand, and on pull requests that touch
  the benchmark's files.
- [ ] Push, open a **draft** pull request, and see `test_mapping` pass there. Commit.

### Task 2: Run and compare

**Produces:** `Case(name, params)`; `Curve(equiv, voltage, x_um, c_e, capacity)`;
`run_lfp(p, refine: int) -> Curve`; `run_pybamm(p, refine: int) -> Curve`;
`compare(a, b) -> Comparison(max_dv, mean_dv, d_capacity, max_dc_rel)`.

- [ ] Write `test_compare` (synthetic curves: a constant 1 mV offset gives max = mean = 1 mV and zero capacity
  difference) and `test_early_stop` (`t_max` too short to reach 2.5 V raises `RuntimeError` naming the case).
- [ ] Implement. `refine` halves the mesh spacing and lfp-model's time step per level. Voltage is compared at fixed
  electron equivalents from 2 % to 95 % of the smaller capacity; the concentration profile at half of it.
- [ ] Cases: 24 um at 0.5C, 1C, 2C, 5C; 100 um at the lowest of 0.5C, 1C, 2C, 3C whose capacity is below 90 % of the 24 um
  cell's at the same rate.
- [ ] Run on GitHub; print a table and write a plot as a workflow artifact. Commit.

### Task 3: Tolerances and sensitivity

- [ ] Write `test_agreement[case]`: each code's change between its last two refinements and the difference between the
  codes are each <= 0.1 mV on the plateau; capacity within 1e-3 equivalents.
- [ ] Write `test_detects_transport_error`: PyBaMM given a separator with the D-2 error (its efficiency built with `eps`
  instead of `eps_sep`) differs from lfp-model by > 0.1 mV at 1C.
- [ ] If a case misses, find the cause (mesh, time step, boundary, equation) and record it before changing any number.
  If the cause is a defect in lfp-model, stop and report it. Commit.

### Task 4: Documentation

- [ ] Add section 7 to `docs/validation.md`: the mapping, measured table, plot, and each systematic difference with its
  cause. Remove nothing else. Add a README line and an "Unreleased" note only if `tests/test_versions.py` allows it.
- [ ] Run ruff and the full suite in CI; mark the pull request ready with "Closes #28". Commit.
