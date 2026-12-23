"""Concentrated-solution electrolyte from a table (electrolyte_file; docs/model.md section 14)."""
import subprocess
import warnings
from pathlib import Path

import numpy as np
import pytest

from lfp_model import electrolyte
from lfp_model.logcore import P2, S, U, P1, Transport
from lfp_model.logmodel import LogModel
from lfp_model.params import Params
from lfp_model.simulate import run

from .test_physics import inventories
from .reference_residual import to_physical

DATA = Path(__file__).resolve().parents[1] / "input" / "electrolytes"
VALOEN = str(DATA / "LiPF6_PC-EC-DMC_Valoen2005.dat")
CHEN = str(DATA / "LiPF6_EC-EMC_Chen2020.dat")
TABLES = [VALOEN, CHEN]


def corrected(**kw):
    return Params(mode="corrected", **kw)


def write_table(path, rows):
    path.write_text("# c D kappa t+ chi\n" + "".join(" ".join(f"{v:.17g}" for v in r) + "\n" for r in rows))
    return str(path)


def ideal_table(path, p, c=(1e-5, 3e-4, 1e-3, 3e-3)):
    """The dilute model's own electrolyte as a table."""
    kappa = p.F ** 2 * p.D / (2.0 * p.t_plus * (1.0 - p.t_plus) * p.R * p.T)
    return write_table(path, [(x, p.D, kappa * x, p.t_plus, 1.0) for x in c])


def states(n, seed=0, spread=1.0):
    rng = np.random.default_rng(seed)
    xa, xb = rng.standard_normal((2, n, 4))
    for x in (xa, xb):
        x[:, U] *= spread
        x[:, P2] *= 0.05 * spread
    return xa, xb


# ------------------------------------------------------------------ the table

@pytest.mark.parametrize("path", TABLES)
def test_shipped_tables_follow_their_formulas(path):
    """Interpolated between the rows, each table is within 1e-4 of the published fit it samples."""
    from scripts.make_electrolytes import FITS
    fit, top = FITS[Path(path).name]
    t = electrolyte.Table.load(path)
    c = np.linspace(0.002, 0.999 * top, 3001)
    (D, L, tp, chi), _ = t(np.log(c * 1e-3))
    want = fit(c)
    for got, w in zip((D, L * c * 1e-3, tp, chi), want):
        assert np.abs(got / w - 1.0).max() < 1e-4


def test_ends_are_held():
    t = electrolyte.Table.load(VALOEN)
    lo, hi = np.log(t.c[0]), np.log(t.c[-1])
    for x, end in ((lo - 50.0, lo), (hi + 2.0, hi)):
        v, dv = t(np.array(x))
        assert np.array_equal(v, t(np.array(end))[0]) and not dv.any()


@pytest.mark.parametrize("n", [2, 3, 9])
def test_interpolant_is_pchip(n):
    """Against SciPy's PCHIP, on rough data with extrema."""
    from scipy.interpolate import PchipInterpolator
    rng = np.random.default_rng(n)
    c = np.cumsum(rng.uniform(1e-4, 1e-3, n))
    rows = np.column_stack([c, rng.uniform(1e-6, 5e-6, n), rng.uniform(1e-3, 1e-2, n), rng.uniform(0.1, 0.9, n),
                            rng.uniform(0.5, 4.0, n)])
    t = electrolyte.Table(rows)
    x = np.linspace(np.log(c[0]), np.log(c[-1]), 501)[1:-1]
    v, dv = t(x)
    for k, y in enumerate((rows[:, 1], rows[:, 2] / c, rows[:, 3], rows[:, 4])):
        ref = PchipInterpolator(np.log(c), y)
        np.testing.assert_allclose(v[k], ref(x), rtol=1e-12)
        np.testing.assert_allclose(dv[k], ref(x, 1), rtol=1e-9, atol=1e-9 * np.abs(y).max())


def test_table_derivative():
    t = electrolyte.Table.load(VALOEN)
    x = np.linspace(np.log(t.c[0]) + 1e-3, np.log(t.c[-1]) - 1e-3, 997)
    h = 1e-6
    fd = (t(x + h)[0] - t(x - h)[0]) / (2 * h)
    dv = t(x)[1]
    assert (np.abs(fd - dv).max(axis=1) < 1e-4 * np.abs(dv).max(axis=1) + 1e-9 * np.abs(t(x)[0]).max(axis=1)).all()


BAD = [
    ("1e-3 1e-6 1e-2 0.3 1.0\n", "at least 2 rows"),
    ("1e-3 1e-6 1e-2 0.3\n2e-3 1e-6 1e-2 0.3\n", "row 1: expected 5 numbers"),
    ("1e-3 1e-6 1e-2 0.3 1.0 7\n2e-3 1e-6 1e-2 0.3 1.0 7\n", "row 1: expected 5 numbers"),
    ("1e-3 1e-6 1e-2 0.3 1.0\n2e-3 1e-6 x 0.3 1.0\n", "row 2: expected 5 numbers"),
    ("2e-3 1e-6 1e-2 0.3 1.0\n1e-3 1e-6 1e-2 0.3 1.0\n", "row 2: c must increase"),
    ("0.0 1e-6 1e-2 0.3 1.0\n1e-3 1e-6 1e-2 0.3 1.0\n", "row 1: c, D, kappa and the thermodynamic factor must be"),
    ("1e-3 1e-6 1e-2 0.3 1.0\n2e-3 -1e-6 1e-2 0.3 1.0\n", "row 2: c, D, kappa and the thermodynamic factor must be"),
    ("1e-3 1e-6 1e-2 0.3 1.0\n2e-3 1e-6 nan 0.3 1.0\n", "row 2: c, D, kappa and the thermodynamic factor must be"),
    ("1e-3 1e-6 1e-2 0.3 1.0\n2e-3 1e-6 1e-2 1.0 1.0\n", "row 2: t+ must be between 0 and 1"),
    # forms that a Fortran list-directed read takes: a note, commas, an empty cell, d exponents, no exponent letter
    ("1e-3 1e-6 1e-2 0.3 1.0\n2e-3 1e-6 1e-2 0.3 1.0 # note\n", "row 2: expected 5 numbers"),
    ("1e-3,1e-6,1e-2,0.3,1.0\n2e-3,1e-6,1e-2,0.3,1.0\n", "row 1: expected 5 numbers"),
    ("1e-3 1e-6 1e-2 0.3 1.0\n2e-3,,1e-2,0.3,1.0\n", "row 2: expected 5 numbers"),
    ("1e-3 1e-6 1e-2 0.3 1.0\n2e-3 1d-6 1e-2 0.3 1.0\n", "row 2: expected 5 numbers"),
    ("1e-3 1e-6 1e-2 0.3 1.0\n2e-3 1.0-6 1e-2 0.3 1.0\n", "row 2: expected 5 numbers"),
]


@pytest.mark.parametrize("text,msg", BAD)
def test_bad_tables_are_rejected(tmp_path, text, msg):
    f = tmp_path / "bad.dat"
    f.write_text("# comment\n\n! comment\n" + text)
    with pytest.raises(ValueError, match="bad.dat") as err:
        electrolyte.Table.load(f)
    assert msg in str(err.value)


def test_a_comment_in_another_encoding_is_skipped(tmp_path):
    f = tmp_path / "latin.dat"
    f.write_bytes("# Val\u00f8en, 25 \u00b0C\n1e-3 1e-6 1e-2 0.3 1.0\n2e-3 1e-6 1e-2 0.3 1.0\n".encode("latin-1"))
    assert len(electrolyte.Table.load(f).x) == 2


def test_a_missing_table_and_faithful_mode_are_rejected(tmp_path):
    with pytest.raises(ValueError, match="cannot read .*none.dat"):
        LogModel(corrected(electrolyte_file=str(tmp_path / "none.dat")))
    with pytest.raises(ValueError, match="electrolyte_file needs mode='corrected'"):
        Params(electrolyte_file=VALOEN)


# ------------------------------------------------------------------ the fluxes

def test_ideal_table_gives_the_dilute_fluxes(tmp_path):
    p = corrected()
    q = p.with_(electrolyte_file=ideal_table(tmp_path / "ideal.dat", p))
    a, b = LogModel(p).tr, LogModel(q).tr
    assert type(a) is Transport and type(b) is not Transport
    xa, xb = states(200, spread=3.0)
    for u, v in zip(a.fluxes(xa, xb, 2.0, 3.0), b.fluxes(xa, xb, 2.0, 3.0)):
        assert np.abs(u - v).max() < 1e-12 * np.abs(u).max()


@pytest.mark.parametrize("path", TABLES)
@pytest.mark.parametrize("c", [1e-7, 2e-4, 1e-3, 1.7e-3, 2.8e-3])
def test_fluxes_are_the_concentrated_solution_law(path, c):
    """For small differences: i = -kappa grad(phi) + 2 kappa RT/F (1 - t+) chi grad(ln c) with phi against a lithium
    reference, and N+ = -D grad(c) + t+ i/F. Written here from the law, with phi = phi2 + (RT/F) ln c."""
    p = corrected(electrolyte_file=path, kappa_bg=0.0)
    tr = LogModel(p).tr
    (D, L, t, chi), _ = tr.table(np.log(c))
    rtf, h = p.R * p.T / p.F, 1e-5
    for du, dphi2 in ((h, 0.0), (0.0, h), (h, -2 * h)):
        xa, xb = np.zeros((2, 4))
        xa[U], xb[U] = np.log(c / p.c_bulk) - du / 2, np.log(c / p.c_bulk) + du / 2
        xb[P2] = dphi2 * rtf
        (N, _, i), _, _ = tr.fluxes(xa, xb, 1.0, 1.0)
        dphi = rtf * (dphi2 + du)
        i_want = -L * c * (dphi - 2.0 * rtf * (1.0 - t) * chi * du)
        assert i == pytest.approx(i_want, rel=1e-6)
        assert N == pytest.approx(-D * c * du + t * i_want / p.F, rel=1e-6)


@pytest.mark.parametrize("path", TABLES)
def test_flux_derivatives(path):
    tr = LogModel(corrected(electrolyte_file=path)).tr
    xa, xb = states(300, seed=2)
    _, dFa, dFb = tr.fluxes(xa, xb, 2.0, 3.0)
    h = 1e-6
    for k in range(4):
        e = np.zeros(4); e[k] = h
        fa = (tr.fluxes(xa + e, xb, 2.0, 3.0)[0] - tr.fluxes(xa - e, xb, 2.0, 3.0)[0]) / (2 * h)
        fb = (tr.fluxes(xa, xb + e, 2.0, 3.0)[0] - tr.fluxes(xa, xb - e, 2.0, 3.0)[0]) / (2 * h)
        for fd, an in ((fa, dFa[..., k]), (fb, dFb[..., k])):
            scale = np.abs(an).max(axis=0) + 1e-300
            assert (np.abs(fd - an).max(axis=0) <= 1e-5 * scale + 1e-12).all()


# ------------------------------------------------------------------ the model

@pytest.mark.parametrize("model", ["uniform", "crystal", "agglomerate"])
def test_ideal_table_gives_the_dilute_run(tmp_path, model):
    p = corrected(C_rate=2.0, particle_model=model, nj=41, sep_node=12, nja=9, nj_crystal=9)
    q = p.with_(electrolyte_file=ideal_table(tmp_path / "ideal.dat", p))
    a, b = (run(x, max_steps=300).array for x in (p, q))
    assert np.abs(a - b).max(axis=0) == pytest.approx(0.0, abs=1e-8)


@pytest.mark.parametrize("model", ["uniform", "crystal", "agglomerate"])
def test_a_table_changes_every_model(model):
    p = corrected(C_rate=5.0, particle_model=model, nj=41, sep_node=12, nja=9, nj_crystal=9)
    a, b = (run(x, max_steps=60).array for x in (p, p.with_(electrolyte_file=CHEN)))
    assert b[-1, 1] < a[-1, 1] - 1e-3                      # half the conductivity: a lower voltage


@pytest.mark.parametrize("path", TABLES)
def test_conservation(path):
    p = corrected(C_rate=2.0, electrolyte_file=path)
    x0 = LogModel(p).initial_state()
    x = run(p, max_steps=900).final_state
    s0, so0 = inventories(p, to_physical(p, x0))
    s1, so1 = inventories(p, to_physical(p, x))
    assert abs(s1 - s0) / s0 < 1e-12
    assert abs((so1 - so0) / (p.i_app * 900 / p.F) - 1) < 1e-12


@pytest.mark.parametrize("path", TABLES)
def test_newton_converges_quadratically(path):
    p = corrected(C_rate=2.0, newton_tol=1e-14, electrolyte_file=path)
    old = run(p, max_steps=300).final_state
    m = LogModel(p)
    sol = m.newton_step(old, p.dt, p.i_app)
    rng = np.random.default_rng(3)
    x = sol.copy()
    x[:, P1:P2 + 1] += 1e-3 * rng.standard_normal((p.nj, 2))
    x[:, U] += 1e-2 * rng.standard_normal(p.nj)
    x[:, S] += 1e-2 * rng.standard_normal(p.nj)
    hist = []
    m.newton_step(old, p.dt, p.i_app, start=x, history=hist)
    assert len(hist) <= 6 and hist[-1] < 1e-12
    for a, b in zip(hist, hist[1:]):
        if a > 1e-7:
            assert b < 10.0 * a ** 2


def test_mesh_convergence_second_order():
    vals = []
    for sep, nj in ((7, 26), (12, 51), (22, 101), (42, 201)):
        p = corrected(C_rate=2.0, sep_node=sep, nj=nj, electrolyte_file=VALOEN)
        vals.append(run(p, max_steps=300).final_state[-1, 1])
    d = np.diff(vals)
    orders = np.log2(np.abs(d[:-1] / d[1:]))
    assert np.all((orders > 1.8) & (orders < 2.6)), orders


def thick(C_rate, path):
    return corrected(C_rate=C_rate, L_cath_um=100.0, t_max=4000.0 / C_rate, n_steps=4000, write_interval=36.0 / C_rate,
                     electrolyte_file=path)


def test_a_negative_effective_diffusivity_is_harmless():
    """Valoen-Reimers above 1.5 mol/l, where all of the cation's diffusion in the exponential fitting would have a
    negative diffusivity: a thick cell at 4C reaches 1.8 mol/l at the foil and discharges to the cutoff."""
    p = thick(4.0, VALOEN)
    tr = LogModel(p).tr
    (D, L, t, chi), _ = tr.table(np.log(1.7e-3))
    assert D - t * L / (tr.F * tr.f) * (2.0 * (1.0 - t) * chi - 1.0) < 0.0
    r = run(p)
    assert r.exit_reason == "cutoff_low" and r.array[-1, 2] > 0.75
    assert 1.7e-3 < r.array[:, 5].max() < 3.0e-3


@pytest.mark.filterwarnings("ignore:the electrolyte concentration")
def test_exhausted_salt_runs_to_the_cutoff():
    p = thick(10.0, CHEN)
    r = run(p)
    assert r.exit_reason == "cutoff_low"
    assert LogModel(p).conc(r.final_state).min() < 1e-5


def test_warns_above_the_table():
    p = thick(10.0, CHEN)
    with pytest.warns(UserWarning, match="above the last row of .*Chen2020.dat"):
        run(p)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        run(corrected(C_rate=1.0, electrolyte_file=CHEN), max_steps=60)


# ------------------------------------------------------------------ Fortran and C++

def _tokens(path):
    return [ln.split() for ln in path.read_text().splitlines()]


@pytest.mark.parametrize("model,path,kw", [
    ("uniform", VALOEN, {}), ("uniform", CHEN, {}), ("crystal", VALOEN, {}), ("agglomerate", VALOEN, {}),
    ("uniform", CHEN, dict(C_rate=10.0, L_cath_um=100.0, t_max=400.0, n_steps=4000, write_interval=3.6, steps=None)),
], ids=["uniform-valoen", "uniform-chen", "crystal", "agglomerate", "exhausted"])
@pytest.mark.filterwarnings("ignore:the electrolyte concentration")
def test_native_programs_agree(fortran_exe, cpp_exe, run_native, tmp_path, model, path, kw):
    """The Fortran and C++ programs write the same files (Li_Nernst, token 9, to round-off) and Python agrees to the
    printed precision."""
    kw = {**dict(mode="corrected", particle_model=model, nj=41, sep_node=12, electrolyte_file=path, C_rate=2.0,
                 steps="cc C=2 Vmin=2.5; rest t=300; cc C=-2 t=600"), **kw}
    if kw["steps"] is None:
        del kw["steps"]
    f, c = (_tokens(run_native(exe, name=n, **kw)) for exe, n in ((fortran_exe, "f.txt"), (cpp_exe, "c.txt")))
    assert len(f) == len(c) and [r[:9] + r[10:] for r in f] == [r[:9] + r[10:] for r in c]
    py = tmp_path / "p.txt"
    run(Params(**kw)).write(py)
    q = _tokens(py)
    assert len(q) == len(f)
    fa, qa = (np.array([[float(x) for x in r[1:]] for r in rows[2:]]) for rows in (f, q))
    np.testing.assert_allclose(fa[:, :3], qa[:, :3], rtol=0, atol=1.1e-5)
    np.testing.assert_allclose(fa[:, 3:], qa[:, 3:], rtol=2e-5, atol=1e-7)


@pytest.mark.parametrize("which", ["fortran", "cpp"])
def test_native_programs_reject_bad_tables(fortran_exe, cpp_exe, tmp_path, which):
    """The same message as Python, for every bad table, a missing one and faithful mode."""
    exe = fortran_exe if which == "fortran" else cpp_exe
    cases = [("corrected", text, "bad.dat", msg) for text, msg in BAD]
    cases += [("corrected", BAD[0][0], "none.dat", "cannot read electrolyte_file none.dat"),
              ("faithful", BAD[0][0], "bad.dat", "electrolyte_file needs mode='corrected'")]
    for mode, text, name, msg in cases:
        (tmp_path / "bad.dat").write_text("# comment\n\n! comment\n" + text)
        (tmp_path / "in.nml").write_text(f"&electrolyte\n  electrolyte_file = '{name}'\n/\n"
                                         f"&numerics\n  mode = '{mode}'\n/\n")
        r = subprocess.run([str(exe), "in.nml"], cwd=tmp_path, capture_output=True, text=True)
        assert r.returncode != 0 and msg in r.stderr, (msg, r.returncode, r.stderr)


@pytest.mark.parametrize("which", ["fortran", "cpp"])
def test_native_programs_warn_above_the_table(fortran_exe, cpp_exe, tmp_path, which):
    exe = fortran_exe if which == "fortran" else cpp_exe
    rows = [(1e-4, 1e-6, 1e-3, 0.3, 1.0), (1.001e-3, 1e-6, 1e-2, 0.3, 1.0)]
    write_table(tmp_path / "low.dat", rows)
    for steps, warned in (("cc C=2 t=60", True), ("rest t=60", False)):
        (tmp_path / "in.nml").write_text(f"&electrolyte\n  electrolyte_file = 'low.dat'\n/\n&numerics\n"
                                         f"  mode = 'corrected'\n/\n&protocol\n  steps = '{steps}'\n/\n")
        r = subprocess.run([str(exe), "in.nml"], cwd=tmp_path, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        assert ("above the last row of low.dat (1.001E-03)" in r.stderr) == warned, r.stderr


def test_crlf_and_tabs_are_read(fortran_exe, cpp_exe, tmp_path):
    """A table saved on Windows, or separated by tabs, is the same table."""
    text = "# c\n1e-4 1e-6 1e-3 0.3 1.0\n3e-3 2e-6 1e-2 0.4 1.5\n"
    (tmp_path / "in.nml").write_text("&electrolyte\n  electrolyte_file = 't.dat'\n/\n"
                                     "&numerics\n  mode = 'corrected'\n/\n"
                                     "&protocol\n  steps = 'cc C=2 t=30'\n/\n&output\n  file = 'o.txt'\n/\n")
    for exe in (fortran_exe, cpp_exe):
        out = []
        for data in (text, text.replace("\n", "\r\n"), text.replace(" ", "\t")):
            (tmp_path / "t.dat").write_bytes(data.encode())
            subprocess.run([str(exe), "in.nml"], cwd=tmp_path, check=True, capture_output=True)
            out.append((tmp_path / "o.txt").read_bytes())
        assert out[0] == out[1] == out[2], exe
