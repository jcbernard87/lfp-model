"""Model parameters.

Defaults are the values of the original research code (see docs/parameters.md).
`Params.faithful()` returns the values that program actually stored: several
constants were written as single-precision Fortran literals and are rounded to
float32 before being used in double-precision arithmetic (deviation D-4).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, fields, replace

import numpy as np

DT_MODES = ("fixed", "adaptive")
MODES = ("faithful", "corrected")
PARTICLE_MODELS = ("uniform", "crystal", "agglomerate")
CRYSTAL_SHAPES = {"slab": 0, "cylinder": 1, "sphere": 2}   # k: face area ~ r**k


def f32(x: float) -> float:
    """Round to the nearest single-precision value, returned as a Python float."""
    return float(np.float32(x))


def check_values(p, *, positive=(), not_negative=(), fraction=(), at_least=()):
    """The named parameters are finite and in range; fraction: above 0, below 1; at_least: (name, smallest)."""
    for f in fields(p):
        x = getattr(p, f.name)
        if isinstance(x, float) and not math.isfinite(x):
            raise ValueError(f"{f.name} must be finite, got {x}")
    for names, ok, rule in ((positive, lambda x: x > 0, "positive"), (not_negative, lambda x: x >= 0, "0 or more"),
                            (fraction, lambda x: 0 < x < 1, "between 0 and 1")):
        for name in names:
            if not ok(getattr(p, name)):
                raise ValueError(f"{name} must be {rule}, got {getattr(p, name)}")
    for name, smallest in at_least:
        if getattr(p, name) < smallest:
            raise ValueError(f"{name} must be at least {smallest}, got {getattr(p, name)}")


def check_limits(p):
    """The limits and tolerances fit together."""
    if p.V_min >= p.V_max:
        raise ValueError(f"V_min must be below V_max, got {p.V_min} and {p.V_max}")
    if p.rtol == 0 and p.atol == 0:
        raise ValueError("rtol and atol must not both be 0")
    if p.dt_min > (p.dt_max or p.write_interval):
        raise ValueError(f"dt_min must be at most dt_max (write_interval if that is 0), got {p.dt_min}")


@dataclass(frozen=True)
class Params:
    # --- geometry and mesh ---
    L_cath_um: float = 24.0        # cathode thickness [um]; L_cath = L_cath_um * 1e-4 cm, as in the original
    L_sep: float = 25.0e-4         # separator thickness [cm]
    nj: int = 101                  # total nodes
    sep_node: int = 22             # separator/cathode interface node (1-based, as in the original)
    eps: float = 0.5               # cathode porosity
    eps_AM: float = 0.8            # faithful mode: active-material volume fraction, as in the original
    f_AM: float = 0.8              # corrected mode: active-material fraction of the solid phase (D-9)
    eps_sep: float = 0.39          # separator porosity
    tau_sep: float = 4.0           # separator tortuosity
    bruggeman: float = -0.5        # cathode tortuosity = eps**bruggeman
    nj_crystal: int = 21           # crystal model: nodes across a crystal (center and surface included)
    # --- electrolyte ---
    D: float = 2.0e-6              # salt diffusivity [cm2/s]
    t_plus: float = 0.25           # cation transference number
    c_bulk: float = 1.0e-3         # initial electrolyte concentration [mol/cm3]
    z_plus: float = 1.0
    z_minus: float = -1.0
    # --- active material ---
    sigma: float = 3.0e-3          # electronic conductivity [S/cm]
    M: float = 125.759             # molar mass [g/mol]
    rho: float = 3.6               # density [g/cm3]
    Q_th: float = 0.170            # theoretical capacity [Ah/g]
    R_p: float = 200.0e-7          # particle radius [cm]
    k_rxn: float = 1.0e-8 * 10 ** 0.966   # rate constant
    alpha_a: float = 0.5
    alpha_c: float = 0.5
    particle_model: str = "uniform"  # corrected mode: 'uniform' particles or 'crystal' (solid diffusion)
    crystal_shape: str = "sphere"    # crystal model: 'sphere', 'cylinder' or 'slab'
    D_c: float = 8.0e-14             # crystal model: solid diffusivity [cm2/s]
    # --- agglomerate model (particle_model = 'agglomerate'; crystals of radius R_p inside) ---
    nja: int = 21                  # nodes along an agglomerate radius (center and surface included)
    R_agg: float = 5.0e-4          # agglomerate radius [cm]
    eps_agg: float = 0.2           # agglomerate porosity
    tau_agg: float = -1.0          # agglomerate-pore tortuosity; <= 0: eps_agg**-0.5 (Bruggeman)
    sigma_agg: float = -1.0        # agglomerate solid conductivity [S/cm]; <= 0: sigma
    # --- lithium counter electrode (output only) ---
    k_Li: float = 1.0e-6
    c_Li_ref: float = 1.0e-3
    # --- constants ---
    R: float = 8.314
    T: float = 298.0
    F: float = 96485.0
    # --- operation ---
    C_rate: float = 1.0            # [1/h], positive = discharge
    phi1_init: float = 3.6         # [V]
    phi2_init: float = 0.0         # [V]
    cs_init: float = 1.0e-5        # [mol/cm3]
    t_max: float = 36000.0         # [s]
    n_steps: int = 36000
    V_min: float = 2.5             # [V] lower cutoff (corrected mode; the original has none, D-3)
    V_max: float = 4.2             # [V] upper cutoff (corrected mode)
    # --- numerics ---
    fd_step: float = 1.0e-6        # absolute step of the finite-difference reaction derivatives
    newton_tol: float = 1.0e-10    # corrected mode: scaled update tolerance per time step (D-7)
    newton_max_iter: int = 25
    dt_mode: str = "fixed"         # corrected mode: 'fixed' steps of t_max/n_steps, or 'adaptive' (docs/protocol.md)
    rtol: float = 1.0e-4           # adaptive: local error tolerance, relative ...
    atol: float = 1.0e-4           # ... and absolute, on the state (ln c, potentials [V], log-odds of theta)
    dt_min: float = 1.0e-6         # [s] adaptive: smallest step
    dt_max: float = 0.0            # [s] adaptive: largest step (0: write_interval)
    kappa_bg: float = 1.0e-8       # corrected mode: background (solvent) ionic conductivity [S/cm]
    electrolyte_file: str = ""     # corrected mode: table of D, kappa, t+, thermodynamic factor; '' = D, t_plus
    # --- protocol and output (corrected mode; docs/protocol.md) ---
    steps: str = ""                # empty: classic discharge at C_rate
    cycles: int = 1
    write_interval: float = 18.0   # [s]
    restart_read: str = ""         # corrected mode: start from this restart file (#23); '' = the initial state
    restart_write: str = ""        # corrected mode: write the final state to this restart file; '' = none
    columns: str = ""              # corrected mode: time-series columns to write (names, comma-separated); '' = all
    profile_file: str = ""         # corrected mode: write profiles against x to this file (#22); '' = none
    profile_vars: str = ""         # profile variables (comma-separated; '' = all of the model's)
    profile_every: int = 0         # a profile with every N-th output row (0: only at profile_times and the end)
    profile_times: str = ""        # [s] a profile at the first output row at or after each of these times
    mode: str = "faithful"

    def __post_init__(self):
        self.validate()

    def validate(self) -> None:
        """Raise ValueError for values no run can use. The Fortran and C++ programs make the same checks."""
        check_values(
            self,
            positive=("L_cath_um", "L_sep", "tau_sep", "D", "c_bulk", "z_plus", "sigma", "M", "rho", "Q_th", "R_p",
                      "k_rxn", "alpha_a", "alpha_c", "D_c", "R_agg", "k_Li", "c_Li_ref", "R", "T", "F", "cs_init",
                      "t_max", "fd_step", "newton_tol", "dt_min", "write_interval"),
            not_negative=("rtol", "atol", "dt_max", "kappa_bg"),
            fraction=("eps", "t_plus", "eps_agg"),
            at_least=(("sep_node", 3), ("n_steps", 1), ("newton_max_iter", 1), ("cycles", 1), ("profile_every", 0)))
        for name in ("eps_sep", "eps_AM", "f_AM"):
            if not 0 < getattr(self, name) <= 1:
                raise ValueError(f"{name} must be above 0 and at most 1, got {getattr(self, name)}")
        if self.z_minus >= 0:
            raise ValueError(f"z_minus must be negative, got {self.z_minus}")
        if self.nj - self.sep_node < 3:
            raise ValueError(f"nj - sep_node must be at least 3, got {self.nj - self.sep_node}")
        check_limits(self)
        if (self.restart_read or self.restart_write) and self.mode != "corrected":
            raise ValueError("restart files need mode='corrected'")
        if (self.columns or self.profile_file) and self.mode != "corrected":
            raise ValueError("columns and profiles need mode='corrected'")
        if self.electrolyte_file and self.mode != "corrected":
            raise ValueError("electrolyte_file needs mode='corrected'")
        if self.dt_mode not in DT_MODES:
            raise ValueError(f"dt_mode must be one of {DT_MODES}, got {self.dt_mode!r}")
        if self.dt_mode == "adaptive" and self.mode != "corrected":
            raise ValueError("dt_mode='adaptive' needs mode='corrected'")
        if self.mode not in MODES:
            raise ValueError(f"mode must be one of {MODES}, got {self.mode!r}")
        if self.particle_model not in PARTICLE_MODELS:
            raise ValueError(f"particle_model must be one of {PARTICLE_MODELS}, got {self.particle_model!r}")
        if self.crystal_shape not in CRYSTAL_SHAPES:
            raise ValueError(f"crystal_shape must be one of {tuple(CRYSTAL_SHAPES)}, got {self.crystal_shape!r}")
        if self.particle_model == "agglomerate":
            if self.mode != "corrected":
                raise ValueError("particle_model='agglomerate' needs mode='corrected'")
            if self.nja < 4:
                raise ValueError(f"nja must be at least 4, got {self.nja}")
            if self.eps + self.vf_AM / (1.0 - self.eps_agg) > 1.0 + 1e-12:
                raise ValueError("porosity + agglomerate volume fraction exceed 1")
        if self.particle_model == "crystal":
            if self.mode != "corrected":
                raise ValueError("particle_model='crystal' needs mode='corrected'")
            if self.nj_crystal < 4:
                raise ValueError(f"nj_crystal must be at least 4, got {self.nj_crystal}")

    @classmethod
    def faithful(cls, **overrides) -> "Params":
        """Parameters exactly as stored by the original program (float32-rounded literals).

        A `C_rate` override is also rounded to float32, because the original run generator
        wrote it into the source as a single-precision literal (for example `C_rate = 0.1`).
        """
        if "C_rate" in overrides:
            overrides["C_rate"] = f32(overrides["C_rate"])
        p = cls(
            R=f32(8.314), c_bulk=f32(0.001), Q_th=f32(0.170), M=f32(125.759), rho=f32(3.6),
            phi1_init=f32(3.6), eps_sep=f32(0.39), eps_AM=f32(0.8),
            k_rxn=1.0e-8 * f32(10.0 ** f32(0.966)), mode="faithful",
        )
        return replace(p, **overrides)

    def with_(self, **changes) -> "Params":
        return replace(self, **changes)

    def as_dict(self) -> dict:
        return {f.name: getattr(self, f.name) for f in fields(self)}

    # --- derived quantities (evaluated in the same order as the original) ---
    @property
    def mol_vol(self) -> float:
        return self.rho / self.M

    @property
    def L_cath(self) -> float:
        """Cathode thickness [cm], computed as the original did (24 * 1.0d-4 is not the same double as 24.0e-4)."""
        return self.L_cath_um * 1.0e-4

    @property
    def vf_AM(self) -> float:
        """Active-material volume fraction of the electrode.

        Faithful mode uses eps_AM directly, as the original did (with eps = 0.5 the volumes then
        add up to 1.3; deviation D-9). Corrected mode treats f_AM as the active fraction of the
        solid phase: vf_AM = f_AM (1 - eps).
        """
        return self.eps_AM if self.mode == "faithful" else self.f_AM * (1.0 - self.eps)

    @property
    def spec_a(self) -> float:
        """Specific interfacial area a = 3 vf_AM / R_p [1/cm]."""
        return 3 * self.vf_AM / self.R_p

    @property
    def tortuosity(self) -> float:
        return self.eps ** self.bruggeman

    @property
    def mass_area(self) -> float:
        """Active-material loading [g/cm2]."""
        return self.L_cath * self.vf_AM * self.rho

    @property
    def i_1C(self) -> float:
        """1C current density [A/cm2]."""
        return self.Q_th * self.mass_area

    @property
    def i_specific(self) -> float:
        """Applied specific current [A/g]."""
        return self.Q_th * self.C_rate

    @property
    def i_app(self) -> float:
        """Applied current density [A/cm2]."""
        return self.i_specific * self.L_cath * self.vf_AM * self.rho

    @property
    def dt(self) -> float:
        return self.t_max / float(self.n_steps)
