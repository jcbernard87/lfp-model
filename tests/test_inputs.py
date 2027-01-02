"""The programs' built-in defaults are the documented ones: a minimal input gives the same run as the full
input file, in Fortran, C++ and Python."""
import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SHORT = "cc C=1 t=600; rest t=300"


def _full(model, name):
    text = (ROOT / "input" / "default.nml").read_text(encoding="utf-8")
    text = re.sub(r"particle_model = '\w+'", f"particle_model = '{model}'", text)
    text = re.sub(r"steps = '[^']*'", f"steps = '{SHORT}'", text)
    return text.replace("file = 'Time_Voltage.txt'", f"file = '{name}'")


def _minimal(model, name):
    return (f"&active\n  particle_model = '{model}'\n/\n&numerics\n  mode = 'corrected'\n/\n"
            f"&protocol\n  steps = '{SHORT}'\n/\n&output\n  file = '{name}'\n/\n")


@pytest.mark.parametrize("model", ["uniform", "crystal"])
def test_programs_default_to_the_input_file(model, fortran_exe, cpp_exe, tmp_path):
    """A minimal input (particle model, mode, protocol, output file) gives the same run as default.nml."""
    (tmp_path / "full.nml").write_text(_full(model, "full.txt"))
    (tmp_path / "min.nml").write_text(_minimal(model, "min.txt"))
    for exe in (fortran_exe, cpp_exe):
        for nml in ("full.nml", "min.nml"):
            subprocess.run([str(exe), nml], cwd=tmp_path, check=True, capture_output=True)
        assert (tmp_path / "full.txt").read_bytes() == (tmp_path / "min.txt").read_bytes(), exe


@pytest.mark.parametrize("model", ["uniform", "crystal"])
def test_python_defaults_to_the_input_file(model, tmp_path):
    from lfp_model.namelist import load
    (tmp_path / "full.nml").write_text(_full(model, "full.txt"))
    (tmp_path / "min.nml").write_text(_minimal(model, "min.txt"))
    assert load(tmp_path / "full.nml")[0] == load(tmp_path / "min.nml")[0]


BAD = [
    ("&cellz\n  nj = 30\n/\n", "unknown namelist group &cellz"),
    ("&numerics\n  nj = 30\n/\n", ("nj", "&numerics")),                       # a name in the wrong group
    ("&cell\n  nj = 30\n/\n&cell\n  nj = 40\n/\n", "namelist group &cell appears twice"),
    ("&cell\n  nj = 50.7\n/\n", "integer"),                                     # was cut to 50
    ("&cell\n  nj = '30'\n/\n", "integer"),
    ("&cell\n  eps = 0.4\n", "&cell has no closing /"),                         # left eps at its default
    ("&cell\n  eps = 0.4 0.9\n/\n", "&cell: expected name = value"),            # kept 0.4
    ("&cell\n  eps = , nj = 30\n/\n", "&cell: expected name = value"),
    ("&cell\n  eps = 0.4, EPS = 0.5\n/\n", "'eps' appears twice in &cell"),     # kept the last
    ("&cell\n  eps = nan\n/\n", "'eps' must be a finite number"),
    ("&cell\n  eps = 1e999\n/\n", "'eps' must be a finite number"),
    ("&numerics\n  mode = corrected\n/\n", "corrected"),                       # no quotes
    ("cell\n  nj = 30\n/\n", "text outside a namelist group"),                 # no &
]
BAD_STEPS = [("cc C=1 C=2", "appears twice"), ("cv V=nan t=60", "bad number"), ("cc C=1x", "bad number"),
             ("rest t=1e999", "bad number")]


def _bad_nml(text, tmp_path):
    nml = tmp_path / "bad.nml"
    nml.write_text(text + "&output\n  file = 'out.txt'\n/\n")
    return nml


def _stops(exe, nml, msgs):
    r = subprocess.run([str(exe), str(nml)], cwd=nml.parent, capture_output=True, text=True)
    return r.returncode != 0 and all(m in r.stdout + r.stderr for m in msgs), r.stdout + r.stderr


@pytest.mark.parametrize("text,msg", BAD)
def test_python_rejects_bad_input(text, msg, tmp_path):
    from lfp_model.namelist import load
    with pytest.raises(ValueError) as err:
        load(_bad_nml(text, tmp_path))
    assert all(m in str(err.value) for m in (msg if isinstance(msg, tuple) else (msg,))), str(err.value)


@pytest.mark.parametrize("text,msg", BAD)
def test_programs_reject_bad_input(text, msg, fortran_exe, cpp_exe, tmp_path):
    """A typing mistake in the input file stops every implementation with a message naming the problem; most were
    skipped silently, or read differently by the three."""
    nml = _bad_nml(text, tmp_path)
    # a wrong type is found by the Fortran library, whose message names the group but not the type
    for exe in (fortran_exe, cpp_exe):
        want = "&cell" if msg == "integer" and exe == fortran_exe else msg
        ok, out = _stops(exe, nml, want if isinstance(want, tuple) else (want,))
        assert ok, (exe, out)


@pytest.mark.parametrize("steps,msg", BAD_STEPS)
def test_python_rejects_bad_protocols(steps, msg):
    from lfp_model.params import Params
    from lfp_model.simulate import run
    with pytest.raises(ValueError, match=msg):
        run(Params(mode="corrected", steps=steps))


@pytest.mark.parametrize("steps,msg", BAD_STEPS)
def test_programs_reject_bad_protocols(steps, msg, fortran_exe, cpp_exe, tmp_path):
    nml = _bad_nml(f"&numerics\n  mode = 'corrected'\n/\n&protocol\n  steps = '{steps}'\n/\n", tmp_path)
    for exe in (fortran_exe, cpp_exe):
        ok, out = _stops(exe, nml, (msg,))
        assert ok, (exe, out)


def test_a_quoted_path_with_slashes_is_one_value(fortran_exe, cpp_exe, tmp_path):
    """A '/' inside a quoted value (an output path with directories) does not end the namelist group: the C++
    and Python readers ended the group there, so the output file name was lost."""
    from lfp_model.namelist import load
    out = tmp_path / "sub" / "out.txt"
    out.parent.mkdir()
    nml = tmp_path / "in.nml"
    nml.write_text(f"&numerics\n  mode = 'corrected'\n/\n&protocol\n  steps = 'cc C=1 t=60'\n/\n"
                   f"&output\n  file = '{out}', write_interval = 30.0\n/\n")
    for exe in (fortran_exe, cpp_exe):
        out.unlink(missing_ok=True)
        r = subprocess.run([str(exe), str(nml)], cwd=tmp_path, capture_output=True, text=True)
        assert r.returncode == 0 and out.exists(), (exe, r.stdout + r.stderr)
    p, extra = load(nml)
    assert extra["file"] == str(out) and p.write_interval == 30.0


def test_fixture_values_reach_the_input(tmp_path):
    """The native-input fixture sets every value it is given, also names that share a line with others in
    default.nml (an earlier version left those at the default: the line set them again after the new entry)."""
    from lfp_model.namelist import load
    from .conftest import native_input
    over = dict(nj=31, sep_node=12, eps=0.45, n_steps=7200, D=1.5e-6, write_interval=30.0, R_p=1.5e-5,
                particle_model="agglomerate", nja=9, R_agg=4.0e-4, dt_mode="adaptive", rtol=1e-5)
    nml = tmp_path / "in.nml"
    nml.write_text(native_input(mode="corrected", C_rate=2.0, steps="cc C=2 t=60", **over))
    p, _ = load(nml)
    for k, v in over.items():
        assert getattr(p, k) == v, k
    assert (p.mode, p.C_rate, p.steps) == ("corrected", 2.0, "cc C=2 t=60")
    with pytest.raises(KeyError):
        native_input(not_a_name=1)


# values no run can use, as entries of the input file
IMPOSSIBLE = [
    ("cell", "nj = 24, sep_node = 22", "nj - sep_node must be at least 3"),
    ("cell", "sep_node = 2", "sep_node must be at least 3"),
    ("cell", "eps = 1.5", "eps must be between 0 and 1"),
    ("cell", "eps = -0.1", "eps must be between 0 and 1"),
    ("cell", "eps_sep = 0", "eps_sep must be above 0"),
    ("cell", "eps_AM = 0", "eps_AM must be above 0"),
    ("cell", "L_sep = -1e-3", "L_sep must be positive"),
    ("electrolyte", "t_plus = 1", "t_plus must be between 0 and 1"),
    ("active", "k_rxn = 0", "k_rxn must be positive"),
    ("operation", "n_steps = 0", "n_steps must be at least 1"),
    ("operation", "cs_init = 0", "cs_init must be positive"),
    ("operation", "V_min = 4.5", "V_min must be below V_max"),
    ("output", "write_interval = 0", "write_interval must be positive"),
    ("numerics", "rtol = 0, atol = 0", "rtol and atol must not both be 0"),
    ("numerics", "newton_max_iter = 0", "newton_max_iter must be at least 1"),
    ("numerics", "dt_min = 10, dt_max = 5", "dt_min must be at most dt_max"),
    ("protocol", "cycles = 0", "cycles must be at least 1"),
    ("protocol", "cycles = -3", "cycles must be at least 1"),
]


def _impossible_nml(group, entry, tmp_path):
    """A corrected-mode input file with the entry added to its group."""
    groups = {"numerics": ["mode = 'corrected'"], "output": ["file = 'out.txt'"]}
    groups.setdefault(group, []).append(entry)
    nml = tmp_path / "bad.nml"
    nml.write_text("".join(f"&{g}\n  " + ", ".join(e) + "\n/\n" for g, e in groups.items()))
    return nml


@pytest.mark.parametrize("group,entry,msg", IMPOSSIBLE)
def test_python_rejects_impossible_values(group, entry, msg, tmp_path):
    from lfp_model.namelist import load
    with pytest.raises(ValueError, match=msg):
        load(_impossible_nml(group, entry, tmp_path))


@pytest.mark.parametrize("group,entry,msg", IMPOSSIBLE)
def test_programs_reject_impossible_values(group, entry, msg, fortran_exe, cpp_exe, tmp_path):
    """Each program stops before the run; most of these ran to meaningless results or failed later."""
    nml = _impossible_nml(group, entry, tmp_path)
    for exe in (fortran_exe, cpp_exe):
        r = subprocess.run([str(exe), str(nml)], cwd=tmp_path, capture_output=True, text=True, timeout=60)
        assert r.returncode != 0 and msg in r.stdout + r.stderr, (exe, r.stdout + r.stderr)


def test_params_built_in_python_are_checked():
    from lfp_model.params import Params
    with pytest.raises(ValueError, match="nj - sep_node must be at least 3, got -12"):
        Params(nj=10, sep_node=22)
    with pytest.raises(ValueError, match="sigma must be finite"):
        Params(sigma=float("nan"))
    with pytest.raises(ValueError, match="cycles must be at least 1"):
        Params().with_(cycles=-3)
