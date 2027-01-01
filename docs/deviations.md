# Deviations from the original research code

The faithful mode (`mode = "faithful"`) reproduces the original program, including every item below. The corrected mode (`mode = "corrected"`, the default once T8 is done) applies the fixes marked **fixed**. Each fix is a separate commit that states the effect on results.

**Corrected mode (2026-09-27).** The fixes below are in all three implementations. [validation.md](validation.md) §4 gives each fix's measured effect on a 1C discharge:

| ID | Fix in corrected mode |
|---|---|
| D-1 | the Li-face row imposes (∂Φ₁/∂x)_new = 0 |
| D-2 | every separator face uses ε_sep, for the ion fluxes and for the (inactive) separator solid phase |
| D-3 | voltage cutoffs `V_min`/`V_max` are checked after every Newton sub-step; since v0.3.0 the unknowns ln(c/c_bulk) and ln(θ/(1−θ)) keep c > 0 and 0 < c_s < c_s,max by construction (model.md §10) |
| D-4 | intended decimal values, double precision throughout, float-valued output timer (rows every 18 s) |
| D-5 | the discarded Redlich–Kister sum is not ported |
| D-6 | analytic reaction derivatives, including dU/dθ |
| D-7 | each backward-Euler step is solved with Newton's method (update in the physical variables ≤ 10⁻¹⁰, or stagnated at the round-off floor), with limited steps per iteration and sub-step halving on failure (model.md §10) |
| D-10 | the out-of-bounds read is not ported |
| D-11 | the ionic-current residual includes the diffusion current |
| D-9 | the active-material input is `f_AM`, the active fraction of the **solid phase**; the active volume fraction is f_AM·(1−ε) = 0.4 by default |
| D-12 | the Li counter electrode is a symmetric Butler–Volmer interface, η = (RT/(αF))·asinh(I/(2i₀)) |
| D-13 | superseded in v0.3.0: the exchange current is evaluated in the log variables and needs no regularization |
| D-14 | the OCP includes the electrolyte Nernst term (RT/F)·ln(c/c_bulk) (v0.2.0) |
| D-15 | potentials are referenced to the lithium foil (0 V), so the cell voltage includes the foil's Nernst term (RT/F)·ln(c(0)/c_ref) (v0.2.0) |
| D-16 | the OCP has ideal-solution tails at empty and full, so particles approach either end asymptotically (v0.3.0) |

Status values: **candidate** (suspected from reading the source), **confirmed** (demonstrated by a test or run), **fixed**, **kept** (reviewed and left as is, with the reason).

| ID | Status | Summary |
|---|---|---|
| D-1 | fixed | Li-foil face (j = 1): the solid-potential row doubles the old gradient instead of zeroing it |
| D-2 | fixed | Separator faces next to the boundary nodes use the cathode porosity `ε`: the separator transports as if ε = 0.5 while storing with ε_sep = 0.39, and 0.52 % of the salt is lost during start-up |
| D-3 | fixed | No voltage cutoff: every discharge ends on a NaN |
| D-4 | fixed | Precision and typing: single-precision literals, implicitly single-precision `ex_1`, implicitly integer `last_write_time` |
| D-5 | fixed (not ported) | The OCP routine computes and discards a 31-term Redlich–Kister sum on every call |
| D-6 | fixed | Reaction derivatives use absolute FD steps of 10⁻⁶ (≈ 4 % of c_s,max, 100 % of the initial c_s) |
| D-7 | fixed | One linearized solve per time step (no Newton iteration); nonlinearity error is not controlled |
| D-8 | kept (not ported; see §D-8); v0.4.0 adds a fresh solid-diffusion crystal scale (model.md §12) | The inactive crystal-scale code has undeclared and misspelled variables and inconsistent constants |
| D-9 | fixed (author's decision) | Porosity 0.5 plus active-material fraction 0.8 add up to more than 1 |
| D-11 | fixed | Interior and interface ionic-current rows leave the diffusion current out of the residual, so the model solves Ohm's law for Φ₂ and drops the diffusion potential |
| D-12 | fixed (author's decision) | The lithium-anode overpotential (RT/F)·ln(I/i₀) is singular at zero current and is half the Butler–Volmer slope for α = 0.5 |
| D-13 | superseded (v0.3.0) | The exchange current's c_s^α factors have an infinite slope at an empty or full particle, which makes Newton's method ill-posed |
| D-14 | fixed (author's decision, v0.2.0) | The OCP has no electrolyte-concentration (Nernst) term, although Φ₂ is the electrostatic potential of the Nernst–Planck equations |
| D-15 | fixed (author's decision, v0.2.0) | The reported voltage has no reference electrode: it leaves out the lithium foil's Nernst term |
| D-16 | fixed (author's decision, v0.3.0) | The OCP fit is bounded at θ = 0 and 1, so a particle can empty or fill completely in finite time |
| D-10 | fixed (not ported) | The output routine reads `cprev` at index (SEP_NODE−NJ)/2 = −39 (out of bounds; value unused) |

## D-1. Li-foil face solid-potential row sign

- **Where:** `fillmat`, j = 1, row 2 (L1168–L1169).
- **What:** the row is intended to impose `i₁ = 0` (∂Φ₁/∂x = 0). With the source's row convention, the linearized equation gives `(∂Φ₁/∂x)_new = 2 (∂Φ₁/∂x)_old`. Starting from a uniform Φ₁ hides this. It is the same pattern as numerical-audit §8.19 (NMC crystal model, group 02).
- **Evidence (T3, private instrumented 1C run):** the separator Φ₁ gradient and spread stay **exactly 0** for the whole run, because Φ₁ starts uniform and the row multiplies an exact zero. The defect is therefore latent: it has no effect on the archived results. It would matter for any start from a non-uniform Φ₁ (a restart, a charge after discharge, or a different initial condition). Fix in corrected mode: impose `(∂Φ₁/∂x)_new = 0`, or better, drop Φ₁ from the separator entirely.

## D-2. Separator porosity at the boundary-node faces

- **Where:** j = 1 row 1 (L1138–L1143); j = SEP_NODE rows 1 and 3, west side (L1239–L1256, L1337–L1354).
- **What:** these face fluxes lie in the separator but use `ε` (0.5) with separator transport coefficients. The separator nodes on the other side of the same faces (j = 2 and j = SEP_NODE−1) use `ε_sep` (0.39). The two nodes sharing a face therefore see fluxes that differ by a factor of ε_sep/ε = 0.78, so lithium and charge are not conserved across those faces.
- **Evidence (T3, private instrumented 1C run):**
  - Solid lithium gain equals I·t/F to 7 digits, and total lithium gain / (I·t/F) → 0.99974. Global lithium is conserved to within the salt loss below.
  - The mismatch acts at the two zero-volume nodes. The separator interior balances with ε_sep coefficients, while the boundary rows force the ε-based expression to carry the applied flux. In effect the separator *transports* with ε = 0.5 but *stores* with ε_sep = 0.39. Its steady concentration and potential gradients are therefore ε_sep/ε = 0.78 of the intended values: separator polarization is underestimated by about 22 %.
  - During start-up, while gradients form, the two nodes' creation and destruction don't cancel. The total anion inventory (which should be constant) drops 0.49 % in the first 18 s and settles at −0.520 % by about 170 s, then stays there to within 1 × 10⁻⁵.
- **Fix in corrected mode:** use ε_sep for every separator face. Check it with the anion-conservation test (T7), which should hold to machine precision.

## D-3. No voltage cutoff; the run ends on a NaN

- **Where:** main loop exits (L708–L724).
- **Evidence (L0, private oracle):** all five archived C-rate runs end with `EXIT BECAUSE delC ISNAN`, and the last output row has NaN voltage. Reruns reproduce this exactly.
- **Evidence (T3, private instrumented 1C run):** the first NaN appears at t = 3599 s in the reaction rate itself. Every cathode node has `c_s` slightly above `c_s,max` (θ = 1.00016 at the interface node), so `(c_s,max − c_s)^0.5` in the exchange current is NaN. With no solid diffusion and a flat OCP, lithiation is almost uniform, so the whole electrode reaches θ = 1 at once, at 100 % of theoretical capacity (3600 s at 1C). A single linearized step then overshoots θ = 1.
- **Fix in corrected mode:** voltage cutoff (the protocol engine, T9) and a guard on θ ∈ (0, 1) inside the kinetics.

## D-4. Precision and implicit typing

- Constants given as single-precision literals (see [parameters.md](parameters.md), "stored" column).
- `ex_1` in `echem_rxn` (L262) is implicitly `REAL`, so the exchange current density is rounded to single precision on every evaluation. This also affects the FD reaction derivatives.
- `last_write_time` in the main program is implicitly `INTEGER` (L683, L702), so the output spacing is 17 s rather than the intended 18 s. **Confirmed:** archived rows fall at 0, 18, 35, 52, 69 s …
- **Measured effect of `ex_1` (T3):** declaring `ex_1` double precision changes no digit of the archived 1C `Time_Voltage.txt` (5 printed decimals), so the effect is below 10⁻⁵ V. Faithful mode still reproduces the rounding so that raw values match the oracle closely.
- `10**(0.966)` in `rxn_k` (L98) is evaluated in single precision.
- `kappa` and `N_w_el` in `fillmat` are implicitly `INTEGER` but unused.

## D-5. Discarded Redlich–Kister sum in the OCP

- **Where:** L198–L201.
- **What:** computed on every OCP call (about 10 calls per node per step), then overwritten by the arctangent fit. It doesn't affect results but costs time, and it divides by `(2θ−1)^(1−k)`, which is singular at θ = 0.5.

## D-6. Finite-difference reaction derivatives

- **Where:** L1060–L1083.
- **What:** an absolute step of 10⁻⁶ in `c` (0.1 % of c⁰), in `c_s` (≈ 4 % of c_s,max, and 100 % of c_s at the start, where a one-sided difference is used), and in Φ (1 µV). Analytic derivatives are available.

## D-7. No Newton iteration within a time step

- **Where:** `bound_val_e` (L769–L827).
- **What:** one linear solve per step. The error from the nonlinearity is uncontrolled and depends on Δt.

## D-8. Inactive crystal-scale code

See [model.md §8](model.md#8-inactive-code-present-in-the-source-not-executed-in-any-archived-run). This has no effect on archived results because the code never runs. The original's crystal code is not ported. v0.4.0 adds a crystal scale written fresh, solid diffusion with `particle_model = 'crystal'` in corrected mode ([model.md §12](model.md#12-crystal-scale-solid-diffusion-corrected-mode-v040)); the original's α/β phase-change design is not part of it.

## D-9. Volume fractions add up to more than 1

- `ε = 0.5` and `ε_AM = 0.8`. If `ε_AM` is meant as a fraction of the electrode volume, the solid and pore volumes sum to 1.3. The equations use `ε_AM` directly in `a = 3ε_AM/R_p`, in the solid balance and in the capacity.
- **Decision (author, 2026-09-27):** 0.8 is the active fraction of the solid phase. Corrected mode takes a new input, `f_AM` (default 0.8), and uses the active volume fraction f_AM·(1−ε) = 0.4. Faithful mode keeps `eps_AM` = 0.8 as a volume fraction, as the original did.
- **Effect:** the active-material loading per area halves, from 6.91 to 3.46 mg/cm², and so do the interfacial area a (1.2 × 10⁵ → 6.0 × 10⁴ cm⁻¹) and the 1C current density (1.175 → 0.588 mA/cm²). Specific quantities (per gram of active material, electron equivalents, C-rate) keep their meaning.

## D-10. Out-of-bounds read in the output routine

- **Where:** `write_all_voltage`, L406, L410, L414, L422.
- **Evidence (T3):** a `-fcheck=bounds` build stops at L414: `Index '-39' of dimension 2 of array 'cprev' below lower bound of 1`. The values read (`cs_NJ_2`, and `c0` at L422) are unused or overwritten before use (L464), so results are unaffected. It is still undefined behaviour and must not be ported. The same pattern appears in the NMC sources (numerical audit §8.36).

## D-11. Diffusion current missing from the ionic-current residual

- **Where:** row 3 of the separator interior (L1576–L1578), the separator/cathode interface (L1352–L1354) and the cathode interior (L1664–L1666).
- **What:** the Jacobian includes the diffusion part of the ionic current, `−εF(z₊D₊+z₋D₋)/τ ∂c/∂x` (coefficients `dW(3,1)`, `dE(3,1)`). The residual `smG(3)`, however, contains only the migration part (`dW(3,3)·dcdxW(3)`, `dE(3,3)·dcdxE(3)`). With one linear solve per step, the equation actually enforced is `i_mig(c_new) + [i_diff(c_new) − i_diff(c_old)] = source`. The diffusion current enters only through its change over one step, so in practice the model uses Ohm's law, `i₂ = −κ ∂Φ₂/∂x`, and drops the diffusion potential. The collector row (L1444) is the only one that includes the diffusion term.
- **Evidence (T3, private instrumented 1C run):** on the separator face between nodes 11 and 12, after start-up:
  - migration current = **0.780 I**, which is the ε_sep/ε factor of D-2, so this is the quantity the model conserves
  - diffusion current = −1.170 I
  - the full dilute-solution current is −0.39 I instead of I

  For a binary electrolyte with t₊ = 0.25 and zero anion flux, a consistent solution has migration = 2 I and diffusion = −I. The electrolyte potential gradient in the archived model is therefore about 2.6 times too small in the separator, and the concentration and potential fields are mutually inconsistent.
- **Fix in corrected mode:** include the full current in every residual row. Check it with a steady-state test (zero anion flux, so i₂ = F N₊ in the separator) and with `check_jacobian`, which cannot catch this defect alone because the Jacobian is right and the residual is wrong. A residual-consistency test is needed: G must equal −F(c) computed independently.

## D-12. Lithium counter-electrode overpotential

- **Where:** `write_all_voltage` (L560–L571); it affects only the reported cell voltage, since the counter electrode is not part of the solved system.
- **What:** on discharge the original adds η = −0.5·ln(I/i₀,Li)/(αF/RT) = −(RT/F)·ln(I/i₀,Li), with α = 0.5. (On a charge it takes the logarithm of a negative current, so the voltage is NaN; at zero current it is infinite. All three implementations reproduce both.) This is
  - singular at I = 0 (a rest or a constant-voltage taper would give ±∞)
  - negative for I < i₀,Li, where it should vanish at zero current
  - half the Tafel slope of a Butler–Volmer interface with α = 0.5, since the Tafel limit is (RT/(αF))·ln(I/i₀) = 2(RT/F)·ln(I/i₀)
- **Fix in corrected mode:** symmetric Butler–Volmer inverted exactly, η = −(RT/(αF))·asinh(I/(2 i₀,Li)). It is zero at I = 0, and for I ≫ i₀ it tends to the Tafel form.
- **Effect** (computed at the initial electrolyte concentration):

  | Rate | I/i₀,Li | Original η | Butler–Volmer η | Voltage shift |
  |---|---|---|---|---|
  | 0.1C | 1.22 | −5.1 mV | −29.6 mV | −24.5 mV |
  | 0.2C | 2.44 | −22.9 mV | −52.8 mV | −29.9 mV |
  | 0.5C | 6.09 | −46.4 mV | −94.1 mV | −47.7 mV |
  | 1C | 12.2 | −64.2 mV | −128.7 mV | −64.5 mV |
  | 2C | 24.4 | −82.0 mV | −164.1 mV | −82.1 mV |

  **Decision (author, 2026-09-27):** use Butler–Volmer in corrected mode.

## D-13. Regularized exchange current near an empty or full particle (corrected mode)

**Superseded in v0.3.0.** Corrected mode now solves for s = ln(θ/(1−θ)), in which ln i₀ is smooth with bounded derivatives for every θ (model.md §10). The regularization below applied in v0.1.0 and v0.2.0.


- **What:** i₀ ∝ c_s^α_c (c_s,max − c_s)^α_a has d(i₀)/dc_s → ∞ as c_s → 0 or c_s,max. When particles near the collector empty completely during a charge, their Jacobian rows become dominated by that slope (condition number about 4 × 10¹⁶) and the linear solve fails.
- **Change:** for x = c_s or c_s,max − c_s below δ = 10⁻⁶ c_s,max, x^α is replaced by δ^α[(2−α)u + (α−1)u²] with u = x/δ. This matches x^α and its slope at x = δ and gives g(0) = 0 with a finite slope. Results are unchanged whenever 10⁻⁶ < θ < 1 − 10⁻⁶. The original starts at θ₀ = 4.4 × 10⁻⁴.
- **Related numerics (corrected mode):**
  - Rows are equilibrated before each solve (scaled by their largest entry in B).
  - Voltage cutoffs are located to within 0.1 mV by halving the sub-step.
  - A constant-voltage step treats a current the cell cannot sustain for the whole step as lying beyond the set voltage, and brackets the root.

## D-14. Electrolyte Nernst term in the LFP open-circuit potential (v0.2.0)

- **Where:** `OCP` (the arctangent fit of U(θ)) and its callers in the kinetics.
- **What:** Φ₂ in this model is the electrostatic potential of the dilute-solution (Nernst–Planck) equations, not a potential measured with a reference electrode. With that choice the equilibrium potential of Li⁺ + e⁻ + FePO₄ ⇌ LiFePO₄ depends on the local salt concentration, U = U_fit(θ) + (RT/F)·ln(c/c_bulk). The original drops the concentration term, so the kinetics see no driving force from local depletion or build-up of Li⁺. The fit U_fit(θ) is kept as the value at c = c_bulk.
- **Fix in corrected mode:** η = Φ₁ − Φ₂ − U_fit(θ) − (RT/F)·ln(c/c_bulk). The analytic Jacobian includes dU/dc = RT/(Fc). Faithful mode keeps the original.
- **Effect** (corrected mode, 24 µm cathode): −0.0 mV (0.1C), −0.4 mV (1C) and −0.8 mV (2C) on the discharge plateau. Capacity to 2.5 V is unchanged to 10⁻⁴ equivalents.
- **Decision (author, 2026-09-28):** include the term in corrected mode.

## D-15. Voltage reference: the lithium foil at 0 V (v0.2.0)

- **Where:** the reported voltage (`write_all_voltage`) and the node-1 Φ₂ row.
- **What:** the original fixes Φ₂ = 0 at the foil face and reports Φ₁(collector) + η_Li. That is the voltage against a reference with the electrolyte's electrostatic potential at the foil face. The lithium foil's own equilibrium potential against that point, U_Li = (RT/F)·ln(c(0)/c_Li,ref), is left out (see also model.md §9). In an experiment the voltage is measured between the collector and the lithium foil.
- **Fix in corrected mode:** potentials are referenced to the lithium foil metal (0 V). The foil sits at U_Li + η_Li on the solver's scale, so the cell voltage is V = Φ₁(collector) − U_Li − η_Li, and Φ₂ at the foil face is −(U_Li + η_Li). The solver keeps Φ₂ = 0 at the foil face as its gauge. The equations depend only on potential differences, so the foil-referenced potentials are the solved ones shifted by −(U_Li + η_Li), exactly (`simulate.foil_referenced`, tested in `test_potentials_are_gauge_invariant`). The foil potential cannot be imposed as the boundary condition itself: at rest the node-1 block becomes singular, because the foil then fixes the same electrochemical-potential combination as the cation-flux row. Constant-voltage steps hold this foil-referenced V. The output has a new column, Li_Nernst = U_Li in mV.
- **Effect** (corrected mode): −0.1 mV (0.1C), −1.2 mV (1C) and −2.4 mV (2C), as salt builds up at the foil during discharge (the sign reverses on charge).
- **Decision (author, 2026-09-28):** report the full cell voltage against the lithium foil.

## D-16. Thermodynamic tails of the LFP open-circuit potential (v0.3.0)

- **Where:** `OCP` (the arctangent fit of U(θ)) in corrected mode.
- **What:** the fit is bounded at both ends: U_fit(0) and U_fit(1) are finite. The exchange current vanishes only as θ^α_c (or (1−θ)^α_a), so at a finite overpotential a particle reaches θ = 0 or 1 in finite time. A real insertion compound cannot be emptied or filled completely, because the configurational entropy of the last vacancies (or the last lithium) makes the potential diverge logarithmically. In the log variables the bounded fit shows up as particles emptying without limit during a charge until the step can no longer be solved: without the tail, the test cycle stopped with `particles_empty` before its charge cutoff.
- **Fix in corrected mode:** U = U_fit(θ) + U_tail(s) + (RT/F)·ln(c/c_bulk), with U_tail(s) = (RT/F)·[ln(1 + e^(s_e − s)) − ln(1 + e^(s + s_e))], s = ln(θ/(1−θ)) and s_e = ln(θ_e/(1−θ_e)), θ_e = 10⁻⁴. For θ ≪ θ_e the tail is (RT/F)·ln(θ_e/θ), the ideal-solution term; symmetrically at the full end. The Jacobian includes dU_tail/ds = −(RT/F)·[σ(s_e − s) + σ(s + s_e)], with σ the logistic function. Faithful mode keeps the fit alone.
- **Effect** (corrected mode, 24 µm cathode):
  - The tail changes U by at most 0.25 mV between 1 % and 99 % lithiation. A 1C discharge changes by 0.02 mV near θ = 0.1 and 0.9, less than 0.003 mV mid-plateau, and up to 0.55 mV on the final drop to the cutoff. Capacity to 2.5 V decreases by 3 × 10⁻⁵ (1C) and 6 × 10⁻⁵ (2C) electron equivalents.
  - The test cycle (2C discharge, 600 s rest, 1C charge to 4.0 V, CV to C/20, 600 s rest) takes the same steps as in v0.2.0. The rest after the discharge is up to 4.5 mV lower (the particles are nearly full), and the charge is up to 1.7 mV different. The final rest relaxes to 3.76 V instead of 3.43 V: the charged particles hold θ = 2 × 10⁻¹⁰, well below θ_e, where the tail sets the open-circuit potential.
- **Decision (author, 2026-09-29):** add the thermodynamic tail in corrected mode.
