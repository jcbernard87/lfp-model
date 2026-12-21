# Benchmark against PyBaMM's DFN: design

Issue: #28. Approved 2026-12-21.

**Intent.** Show, with an implementation written by other people, that the uniform-particle corrected model solves its
equations correctly.

**Goals**
- Run the same half cell in lfp-model and in PyBaMM's DFN (`working electrode: positive`, `particle: uniform profile`).
- Cases: the default 24 um cathode at 0.5C, 1C, 2C and 5C, and a cathode of about 100 um at a rate where the
  electrolyte limits. The default cell alone barely tests transport (validation.md section 4).
- Compare voltage against capacity, capacity at 2.5 V, and electrolyte concentration profiles.
- Aim for 0.1 mV on the plateau after refining mesh and time step in both codes: enough to catch D-2 (about 0.4 mV).
  The steep end of discharge is judged by capacity.
- Explain every systematic difference. A miss is investigated, not absorbed by a looser tolerance.

**Non-goals.** Changes to the model, its output or its normal dependencies; the crystal and agglomerate models;
nmc111-model; experimental data.

**Approaches**
- **A, chosen: run both codes live.** A real check that catches changes in either code; needs a heavy optional dependency.
- B: store PyBaMM's curves. Light, but goes stale and is harder for others to trust.
- C: a one-off notebook. Quick, but guards against nothing.

**Matching the two models**
- PyBaMM's electrolyte potential is measured with a lithium reference electrode; lfp-model's is electrostatic, with
  Nernst terms in the OCP (D-14) and at the foil (D-15). With c_Li_ref = c_bulk the cell voltages are the same, so
  agreement also checks D-14 and D-15.
- lfp-model's kinetics, OCP (with its tails), foil kinetics and transport are passed to PyBaMM as parameters.

**In the repository:** a comparison script, a test that skips without PyBaMM, a separate weekly and on-demand CI
workflow with PyBaMM's telemetry off, and a section with a plot in docs/validation.md.

**Constraint.** If Windows application control blocks PyBaMM's solver on the development laptop, run on GitHub; do not
work around the block.

**Left to the builder:** file names, the thick case's exact thickness and rate, meshes, and solver settings.
