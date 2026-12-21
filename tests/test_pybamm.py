"""The uniform-particle corrected model against PyBaMM's half-cell DFN (benchmarks/pybamm_dfn.py; docs/validation.md
section 7). Skipped without PyBaMM: pip install -e ".[benchmark,test]"."""
import math
import os

import pytest

os.environ.setdefault("PYBAMM_DISABLE_TELEMETRY", "true")
pybamm = pytest.importorskip("pybamm")

from lfp_model import kinetics  # noqa: E402
from lfp_model.logcore import logit  # noqa: E402
from lfp_model.logmodel import LogModel  # noqa: E402
from lfp_model.params import Params  # noqa: E402


@pytest.fixture(scope="module")
def mapped():
    from benchmarks.pybamm_dfn import OPTIONS, pybamm_parameters
    p = Params(mode="corrected")
    return p, pybamm_parameters(p), pybamm.LithiumIonParameters(OPTIONS)


@pytest.mark.parametrize("theta", [0.01, 0.5, 0.99])
def test_mapping_ocp(mapped, theta):
    """PyBaMM's OCP, with everything PyBaMM adds to it, is lfp-model's at c = c_bulk (tails included)."""
    p, pv, lp = mapped
    got = pv.evaluate(lp.p.prim.U(pybamm.Scalar(theta), lp.T_ref))
    assert got == pytest.approx(float(LogModel(p).kin.ocp(0.0, logit(theta))), rel=1e-12)


@pytest.mark.parametrize("theta", [0.01, 0.5, 0.99])
@pytest.mark.parametrize("c", [0.1e-3, 1.0e-3, 2.0e-3])
def test_mapping_exchange_current(mapped, theta, c):
    p, pv, lp = mapped
    cs = pybamm.Scalar(theta) * lp.p.prim.c_max
    got = pv.evaluate(lp.p.prim.j0(pybamm.Scalar(c * 1.0e6), cs, lp.T_ref))
    want = float(kinetics.exchange_current(p, c, theta * kinetics.cs_max(p)))
    assert got == pytest.approx(want * 1.0e4, rel=1e-12)


@pytest.mark.parametrize("c", [0.1e-3, 1.0e-3, 2.0e-3])
def test_mapping_foil_and_electrolyte(mapped, c):
    """The foil's exchange current, the conductivity and the diffusion potential of a dilute binary salt."""
    p, pv, lp = mapped
    ce = pybamm.Scalar(c * 1.0e6)
    j0 = pv.evaluate(lp.j0_Li_metal(ce, pybamm.Scalar(1.0), lp.T_ref))
    assert j0 == pytest.approx(float(kinetics.li_exchange_current(p, c)) * 1.0e4, rel=1e-12)
    tr = LogModel(p).tr
    kappa = p.F ** 2 * c * (tr.Dp + tr.Dm) / (p.R * p.T) + p.kappa_bg
    assert pv.evaluate(lp.kappa_e(ce, lp.T_ref)) == pytest.approx(kappa * 100.0, rel=1e-12)
    # against a lithium reference: (1 - 2 t+) from the diffusion potential plus 1 from the reference's Nernst term
    assert pv.evaluate(lp.chi(ce, lp.T_ref)) == pytest.approx((tr.Dm - tr.Dp) / (tr.Dm + tr.Dp) + 1.0, rel=1e-12)


def test_mapping_scales(mapped):
    """The same RT/F, capacity per electrode volume, applied current and effective transport."""
    p, pv, lp = mapped
    assert pv.evaluate(lp.R * lp.T_ref / lp.F) == pytest.approx(p.R * p.T / p.F, rel=1e-12)
    assert pv.evaluate(lp.p.prim.c_max * lp.F) == pytest.approx(kinetics.cs_max(p) * p.F * 1.0e6, rel=1e-12)
    assert pv["Current function [A]"] == pytest.approx(p.i_app * 1.0e4, rel=1e-12)
    assert pv.evaluate(lp.s.epsilon_init ** lp.s.b_e) == pytest.approx(p.eps_sep / p.tau_sep, rel=1e-12)
    assert p.eps ** pv["Positive electrode Bruggeman coefficient (electrolyte)"] == pytest.approx(
        p.eps / p.tortuosity, rel=1e-12)


def test_mapping_rejects_what_pybamm_cannot_match():
    from benchmarks.pybamm_dfn import pybamm_parameters
    for bad in ({"alpha_a": 0.4}, {"particle_model": "crystal"}, {"mode": "faithful"}):
        with pytest.raises(ValueError):
            pybamm_parameters(Params(**{"mode": "corrected", **bad}))


def test_isothermal_reference_is_physical(mapped):
    p, pv, _ = mapped
    assert math.isclose(pv["Ambient temperature [K]"], p.T, rel_tol=1e-4)


def test_compare_measures_a_known_offset():
    import numpy as np

    from benchmarks.pybamm_dfn import Curve, compare
    q = np.linspace(0.0, 0.8, 801)
    x = np.linspace(0.0, 49.0, 50)
    a = Curve(q, 3.4 - 0.1 * q, x, np.full(50, 1.0e-3), 0.80)
    b = Curve(q, 3.401 - 0.1 * q, x, np.full(50, 1.01e-3), 0.79)
    d = compare(a, b)
    assert d.max_dv == pytest.approx(1.0e-3, rel=1e-9)
    assert d.mean_dv == pytest.approx(1.0e-3, rel=1e-9)
    assert d.d_capacity == pytest.approx(-0.01, rel=1e-9)
    assert d.max_dc_rel == pytest.approx(0.01, rel=1e-9)


@pytest.mark.parametrize("code", ["run_lfp", "run_pybamm"])
def test_a_run_that_stops_early_is_an_error(code):
    """A discharge that does not reach V_min must not be compared over the shorter range."""
    from benchmarks import pybamm_dfn
    with pytest.raises(RuntimeError, match="did not reach"):
        getattr(pybamm_dfn, code)(Params(mode="corrected", C_rate=2.0), refine=0, t_end=300.0)
