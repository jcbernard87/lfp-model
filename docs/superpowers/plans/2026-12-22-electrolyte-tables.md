# Electrolyte tables: implementation plan

> **For agentic workers:** use superpowers:executing-plans. Steps use checkbox syntax.

**Goal:** optional concentrated-solution transport from a table file, identical in Python, Fortran and C++.
**Architecture:** a table reader and interpolant plus a second flux routine behind the existing face-flux interface;
nothing else in the solvers changes. **Tech stack:** numpy; Fortran 2008; C++17; PyBaMM for the benchmark.
**Spec:** docs/superpowers/specs/2026-12-22-electrolyte-tables-design.md

## Global constraints
- `electrolyte_file = ''` leaves every output byte-identical. Python >= 3.9. Corrected mode only.
- Units mol/cm3, cm2/s, S/cm. Lines starting with `#` or `!` and blank lines are skipped.
- bandsolver and PyBaMM do not load on the development laptop: the full checks run on GitHub Actions.

## Review focus
- c far below the first row (exhausted salt); c above the last row (held, with a warning).
- Malformed tables: missing file, too few rows, wrong column count, c not increasing, values out of range, nan.
- Valoen-Reimers above 1.5 M (negative effective cation diffusivity).
- The agglomerates' pores use the table too.

### Task 1: Python
Files: create `python/lfp_model/electrolyte.py`, `input/electrolytes/*.dat`, `scripts/make_electrolytes.py`,
`tests/test_electrolyte.py`; modify `params.py`, `namelist.py`, `logmodel.py`, `crystal.py`, `agglomerate.py`,
`simulate.py`, `input/default.nml`.
Produces: `Table.load(path)`, `Table(u_c) -> (values, derivatives)`, `TableTransport.fluxes` (same signature as
`Transport.fluxes`), `make_transport(p)`.
- [ ] Tests first: ideal table = dilute fluxes; flux = the concentrated-solution law for small steps; flux derivatives
  against differences; shipped tables = the formulas; salt conservation; quadratic Newton; second order in the mesh;
  rejection messages; held ends and the warning.
- [ ] Watch them fail, implement, watch them pass; full suite; commit.

### Task 2: Fortran and C++
Files: `fortran/lfp.f90`, `cpp/lfp.cpp`, `tests/test_electrolyte.py`.
- [ ] Tests first: the three programs agree for each particle model and table; same rejections; same warning.
- [ ] Implement, run on Actions, commit.

### Task 3: PyBaMM
Files: `benchmarks/pybamm_dfn.py`, `tests/test_pybamm.py`, `.github/workflows/pybamm.yml`.
- [ ] Give PyBaMM the published formulas (not the table); one thin case per electrolyte and one thick, fast case.
- [ ] Limits as for the dilute cases (5 uV thin, 100 uV thick); explain any miss. Commit.

### Task 4: Docs, review, pull request
- [ ] `docs/model.md`, `parameters.md`, `validation.md`, README, CHANGELOG; independent review; PR closing #29.
