"""The uniform-particle corrected model and PyBaMM's half-cell DFN on the same cell (docs/validation.md section 7).

PyBaMM's electrolyte potential is measured with a lithium reference electrode, while lfp-model's is electrostatic, with
Nernst terms in the OCP (D-14) and at the foil (D-15). The cell voltages are the same when c_Li_ref = c_bulk, so
PyBaMM gets the OCP without a Nernst term.
"""
from __future__ import annotations

import math
import os

os.environ.setdefault("PYBAMM_DISABLE_TELEMETRY", "true")

import pybamm  # noqa: E402
from pybamm.parameters.lithium_ion_parameters import U_asymptotes  # noqa: E402

from lfp_model import kinetics  # noqa: E402
from lfp_model.logcore import LogKinetics, Transport, logit  # noqa: E402
from lfp_model.params import Params  # noqa: E402

OPTIONS = {"working electrode": "positive", "particle": "uniform profile"}


def pybamm_parameters(p: Params) -> pybamm.ParameterValues:
    """The cell `p` as PyBaMM parameter values (SI units, 1 m2 of electrode)."""
    if p.mode != "corrected" or p.particle_model != "uniform":
        raise ValueError("the comparison needs mode='corrected' and particle_model='uniform'")
    if (p.alpha_a, p.alpha_c) != (0.5, 0.5):
        raise ValueError("PyBaMM's symmetric Butler-Volmer kinetics need alpha_a = alpha_c = 0.5")
    if p.c_Li_ref != p.c_bulk:
        raise ValueError("the voltage references agree only for c_Li_ref = c_bulk")
    F_pb, R_pb = pybamm.constants.F.value, pybamm.constants.R.value
    rtf = p.R * p.T / p.F
    T = rtf * F_pb / R_pb                                    # the same RT/F with PyBaMM's R and F
    cs_max = kinetics.cs_max(p)
    a0, a1, b1, c1, a2, b2, c2 = kinetics._ocp_coeffs(p)
    s_e = logit(LogKinetics.THETA_TAIL)
    tr = Transport(D0=p.D, t_plus=p.t_plus, c_bulk=p.c_bulk, kappa_bg=p.kappa_bg, R=p.R, T=p.T, F=p.F)

    def ocp(sto):
        s = pybamm.log(sto / (1 - sto))
        fit = a0 + a1 * pybamm.arctan(c1 - b1 * sto) - a2 * pybamm.arctan(c2 - b2 * sto)
        tail = rtf * (pybamm.log(1 + pybamm.exp(s_e - s)) - pybamm.log(1 + pybamm.exp(s + s_e)))
        return fit + tail - U_asymptotes(sto)                # PyBaMM adds its own end terms: take them out

    def j0(c_e, c_s_surf, c_s_max, T):
        th = c_s_surf / c_s_max
        return 1.0e4 * p.F * p.k_rxn * cs_max * (c_e * 1.0e-6 * th * (1 - th)) ** 0.5

    def j0_li(c_e, c_Li, T):
        return 1.0e4 * p.F * p.k_Li * (c_e * 1.0e-6 * p.c_Li_ref) ** 0.5

    def kappa(c_e, T):
        return 100.0 * (p.F ** 2 * c_e * 1.0e-6 * (tr.Dp + tr.Dm) / (p.R * p.T) + p.kappa_bg)

    pv = pybamm.ParameterValues("Xu2019")                    # a lithium-metal half cell; what matters is replaced
    pv.update({
        "Separator thickness [m]": p.L_sep * 1.0e-2,
        "Positive electrode thickness [m]": p.L_cath * 1.0e-2,
        "Electrode height [m]": 1.0,
        "Electrode width [m]": 1.0,
        "Current function [A]": p.i_app * 1.0e4,
        "Contact resistance [Ohm]": 0,
        "Lower voltage cut-off [V]": p.V_min,
        "Upper voltage cut-off [V]": 5.0,
        # lithium foil: no film (PyBaMM's default half cell has one, about 12 mV at 1C) and no ohmic drop
        "SEI resistivity [Ohm.m]": 0.0,
        "Negative electrode OCP [V]": 0.0,
        "Negative electrode conductivity [S.m-1]": 1.0e12,
        "Exchange-current density for lithium metal electrode [A.m-2]": j0_li,
        # cathode
        "Positive electrode conductivity [S.m-1]": (1.0 - p.eps) * p.sigma * 100.0,
        "Positive electrode Bruggeman coefficient (electrode)": 0.0,
        "Positive electrode porosity": p.eps,
        "Positive electrode Bruggeman coefficient (electrolyte)": 1.0 - p.bruggeman,
        "Positive electrode active material volume fraction": p.vf_AM,
        "Positive particle radius [m]": p.R_p * 1.0e-2,
        "Maximum concentration in positive electrode [mol.m-3]": cs_max * 1.0e6 * p.F / F_pb,
        "Initial concentration in positive electrode [mol.m-3]": p.cs_init * 1.0e6 * p.F / F_pb,
        "Positive electrode OCP [V]": ocp,
        "Positive electrode OCP entropic change [V.K-1]": 0.0,
        "Positive electrode exchange-current density [A.m-2]": j0,
        # separator and electrolyte
        "Separator porosity": p.eps_sep,
        "Separator Bruggeman coefficient (electrolyte)": math.log(p.eps_sep / p.tau_sep) / math.log(p.eps_sep),
        "Initial concentration in electrolyte [mol.m-3]": p.c_bulk * 1.0e6,
        "Cation transference number": p.t_plus,
        "Thermodynamic factor": 1.0,
        "Electrolyte diffusivity [m2.s-1]": p.D * 1.0e-4,
        "Electrolyte conductivity [S.m-1]": kappa,
        "Ambient temperature [K]": T,
        "Reference temperature [K]": T,
        "Initial temperature [K]": T,
    })
    return pv
