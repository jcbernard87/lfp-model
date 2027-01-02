"""Reader for the shared input file (a Fortran namelist subset, read by bandsolver.cell.namelist).

The Fortran program reads the same file with native NAMELIST input, and the C++ program uses an equivalent parser.
"""
from __future__ import annotations

from dataclasses import fields

from bandsolver.cell.namelist import parse, settings

from .params import Params, f32

GROUPS = {
    "cell": ["L_cath_um", "L_sep", "nj", "sep_node", "eps", "eps_AM", "f_AM", "eps_sep", "tau_sep", "bruggeman",
             "nj_crystal"],
    "electrolyte": ["D", "t_plus", "c_bulk", "z_plus", "z_minus", "kappa_bg", "electrolyte_file"],
    "active": ["sigma", "M", "rho", "Q_th", "R_p", "k_rxn", "alpha_a", "alpha_c", "k_Li", "c_Li_ref",
               "particle_model", "crystal_shape", "D_c"],
    "constants": ["R", "T", "F"],
    "operation": ["C_rate", "phi1_init", "phi2_init", "cs_init", "t_max", "n_steps", "V_min", "V_max"],
    "numerics": ["fd_step", "newton_tol", "newton_max_iter", "mode", "dt_mode", "rtol", "atol", "dt_min", "dt_max"],
    "agglomerate": ["nja", "R_agg", "eps_agg", "tau_agg", "sigma_agg"],
    "protocol": ["steps", "cycles"],
    "output": ["file", "write_interval", "restart_read", "restart_write", "columns", "profile_file", "profile_vars",
               "profile_every", "profile_times"],
}

# Values the original program stored from single-precision literals (deviation D-4).
# In faithful mode, values read from the input file for these names are rounded to float32.
FAITHFUL_F32 = {"R", "c_bulk", "Q_th", "M", "rho", "phi1_init", "eps_sep", "eps_AM", "C_rate"}


def load(path) -> tuple[Params, dict]:
    """Read an input file; return (Params, extra) where extra holds non-model settings (output file)."""
    with open(path) as fh:
        values, extra = settings(parse(fh.read()), GROUPS, {f.name: f.type for f in fields(Params)})
    mode = values.pop("mode", "faithful")
    if mode == "faithful":
        for name in FAITHFUL_F32 & values.keys():
            values[name] = f32(values[name])
        base = Params.faithful()
        p = base.with_(**values)
    else:
        p = Params(mode=mode, **values)
    return p, extra
