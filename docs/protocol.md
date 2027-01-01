# Cycling protocols

In corrected mode the cell is driven by a **protocol**: a list of steps that run in order, optionally repeated. Faithful mode ignores the protocol and runs the original constant-current discharge.

The protocol is given in the `&protocol` group of the input file, read identically by the Fortran, C++ and Python implementations:

```fortran
&protocol
  steps  = 'cc C=0.5 Vmin=2.5; rest t=1800; cc C=-0.5 Vmax=4.0; cv V=4.0 Imin=0.05; rest t=1800'
  cycles = 3
/
```

Without a `&protocol` group (or with `steps = ''`) the protocol is a single step, `cc C=<C_rate> Vmin=<V_min> Vmax=<V_max>`, i.e. the classic discharge.

## Steps

Steps are separated by `;`. Each step is a keyword followed by `key=value` settings (case-insensitive, any order):

| Step | Settings | Ends when |
|---|---|---|
| `cc` | `C` = C-rate (1/h), **positive = discharge, negative = charge** (required); `t` = maximum duration [s]; `Vmin`, `Vmax` [V] (default: the global `V_min`, `V_max`) | the voltage reaches `Vmin` (discharge) or `Vmax` (charge), or `t` has elapsed |
| `cv` | `V` = held voltage [V] (required); `t` = maximum duration [s]; `Imin` = current magnitude, as a C-rate, below which the step ends | \|I\| ≤ `Imin`, or `t` has elapsed |
| `rest` | `t` = duration [s] (required) | `t` has elapsed |

A step with no possible end (for example `cv` with neither `t` nor `Imin`) is rejected. `cycles = n` runs the whole list n times.

**C-rate.** 1C is the current that would pass the theoretical capacity of the cathode in one hour: I = Q_th · L_cath · ε_AM · ρ (A/cm²).

## How steps are solved

- **Time step.** Every step uses Δt = `t_max/n_steps` (1 s by default). A step's final time step is shortened so the step ends exactly at `t`, and a voltage end condition is located inside a time step by sub-stepping (the same mechanism as the corrected-mode cutoff; the crossing is resolved to within one sub-step).
- **Adaptive time step** (`dt_mode = 'adaptive'`; the default is `'fixed'`). The time step is chosen from an estimate of backward Euler's local error: the difference between the new state and the linear predictor through the two states before it, times h/(h + h_prev), in the RMS norm weighted by `atol + rtol·|x|`. The state is ln(c/c_bulk), Φ₁, Φ₂ [V] and the log-odds of θ (and of each crystal node), so one absolute tolerance suits every variable. A step whose error exceeds 1 is redone with h·max(0.2, 0.9/√err); after an accepted step h grows by up to 2×, bounded by `dt_min` and `dt_max` (0: `write_interval`). Steps are shortened to land on the output times and on the end of a step. Each step of the protocol starts with Δt and no predictor, since a change of current or voltage is a discontinuity. Newton failures, cutoffs and constant-voltage steps are handled inside each time step as above. On a 2C discharge and rest, the default tolerances (`rtol = atol = 10⁻⁴`) take 441 steps against 2399 fixed 1 s steps, with a third of their voltage error (0.005 mV against 0.013 mV, from fixed 0.25 s steps). Corrected mode only.
- **Newton.** Each time step is solved to convergence by Newton's method (docs/model.md section 10). If Newton fails, the sub-step is halved (down to 10⁻¹⁰ s), and after each success it doubles again up to Δt. After 200 failures within one time step the run stops. A cutoff crossing is located by halving the sub-step down to 10⁻¹² s or until the voltage is within 0.1 mV of the cutoff.
- **Constant current and rest** use the applied current directly (rest: I = 0).
- **Constant voltage.** The current is unknown: each time step finds the current I for which the cell voltage equals `V`, by secant iteration on I around the full Newton solve (starting from the previous step's current; |V − V_set| ≤ 10⁻⁹ V). If the search narrows onto the edge of the currents for which a step converges without reaching the set voltage, the step is not accepted (a state is accepted only within 10⁻⁶ V of V_set). If no current holds `V` for a whole time step (e.g. a hold right after a discharge), the step is retried over half the time, down to 10⁻¹⁰ s, and the hold continues from there; only then does the run stop with the limit reason below.
- **Cell voltage.** The voltage between the current collector and the lithium foil, V = Φ₁(collector) − U_Li − η_Li(I), with the foil at 0 V (deviation D-15). U_Li = (RT/F)·ln(c(0)/c_Li,ref) is the foil's Nernst potential. The lithium counter electrode is treated as a symmetric Butler–Volmer interface, η_Li = (RT/(αF))·asinh(I/(2 i₀,Li)) with α = 0.5 and i₀,Li from the electrolyte concentration at x = 0. See deviation D-12: the original used (RT/F)·ln(I/i₀,Li), which is singular at zero current.

## Output

Every output file (`file`, `profile_file`, `restart_write`) has its path relative to the folder the program is run in, in all three implementations.

In corrected mode `Time_Voltage.txt` has the original seven columns plus:

| Column | Header | Meaning |
|---|---|---|
| 8 | Current (mA/cm2) | applied current density, positive on discharge |
| 9 | Step | 1-based index of the step in the expanded list (cycles × steps) |
| 10 | Li_Nernst (mV) | Nernst potential of the lithium foil, U_Li = (RT/F)·ln(c(0)/c_Li,ref) (D-15) |
| 11–14 | Th_surf_sep, Th_mean_sep, Th_surf_col, Th_mean_col | crystal model: θ at the surface and the volume-mean θ of the crystal next to the separator and of the crystal next to the current collector; agglomerate model: the same for the agglomerates (θ of the crystals at the agglomerate surface, and the mean over the agglomerate) |

Column 3 (Voltage) is the cell voltage against the lithium foil. Column 5 (Anode_Eta) is −η_Li, negative on discharge.

Rows are written every `write_interval` seconds (default 18 s) and at the start and end of every step. The State column is `D` (I > 0), `C` (I < 0) or `R` (I = 0).

The run's exit reason is `end_of_protocol` when every step completed, or `nan` or `max_time` (99 h) otherwise. When a time step cannot be solved, the reason names the physical limit the cell has reached: `electrolyte_depleted` (the electrolyte has fallen below 10⁻³ of c_bulk somewhere), `particles_full` or `particles_empty` (some particles, or with the crystal model some crystal surfaces, within 10⁻³ of full or empty); `solver_fail` if none applies. The last row then reports the last converged sub-step, where the limit was reached. A single-step protocol reports how that step ended (`cutoff_low`, `cutoff_high`, `duration` or `current_limit`), which keeps the classic discharge's `cutoff_low`.

## Choosing the output

Both are corrected mode, in `&output`, and off by default (the output is then as above).

- **Columns** (`columns`): the time-series columns to write, by name, comma- or blank-separated, case-insensitive (e.g. `columns = 'Voltage, Current'`). The state and the time are always written; the others keep their order and formats. An unknown name stops the run.
- **Profiles** (`profile_file`): the state against position, in one long table: two header rows (names, units), then one row per node per profile time with `Time` [h], `x` [µm] and the variables `c` [mol/cm³], `phi1`, `phi2` [V, against the lithium foil], `theta` (the particle θ; the volume-mean θ of the crystal or agglomerate) and, for the crystal and agglomerate models, `theta_surf` (θ at the crystal or agglomerate surface). `profile_vars` chooses some (default: all). A value that does not exist at a node (the solid potential and θ in the separator, θ at a node without a crystal or agglomerate) is NaN.
- **When:** profiles are written on output rows, so they never change the time steps: with every `profile_every`-th row (counting the first as 0), at the first row at or after each time in `profile_times` [s], and with the last row. A heat map of a variable against x and t is a pivot of the table.

## Restart files

`restart_write = '<file>'` (group `&output`) writes the state at the end of a run: the electrode state, the crystal or agglomerate state, the time, the capacity and the last current, in plain text with 17 significant digits (an exact round trip). `restart_read = '<file>'` starts a run from it: the protocol runs from its first step at that state, time and capacity, and a first constant-voltage step starts its current search from the stored current. A run continued this way repeats the run it continues exactly (byte for byte in the Fortran and C++ programs; `tests/test_restart.py`); its first output row repeats the last row of that run. The particle model and the mesh sizes must match the input. The three implementations read each other's files. Corrected mode only; both are empty (off) by default.
