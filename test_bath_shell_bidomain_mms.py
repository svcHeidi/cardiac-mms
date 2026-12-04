import os
import re
import tempfile

import pytest

import bath_shell_bidomain_mms as B
import mms_codegen as codegen


CASE = codegen.cardiacfoam_path("tutorials", "manufacturedSolutions", "bathBidomain", "sphericalShell")


@pytest.mark.skipif(not os.path.isdir(CASE), reason="tutorial case absent (cardiacFoam-only)")
def test_tutorial_matches():
    """The tutorial's radii, ionic constants and defaults are the generator's."""
    p = B.default_params()
    geo = open(os.path.join(CASE, "shell.geo.template")).read()
    for name in ("r1", "r2", "r3"):
        assert float(re.search(r"^%s\s*=\s*([0-9.]+);" % name, geo, re.M).group(1)) == p[name]
    props = open(os.path.join(CASE, "constant", "electroProperties")).read()
    # Cm = 2 and Chi = 3 are the constants of the ionic closure (ionic_residual)
    assert re.search(r"\bchi\s*\[[^\]]*\]\s*(\S+);", props).group(1) == "3"
    assert re.search(r"\bcm\s*\[[^\]]*\]\s*(\S+);", props).group(1) == "2"
    assert re.search(r"\bouterClosure\s+(\S+);", props).group(1) == B.SOLUTIONS[0]
    assert re.search(r"\bparameterSet\s+(\S+);", props).group(1) == "default"
    allrun = open(os.path.join(CASE, "Allrun")).read()
    assert "oneOf -outer \"$outer\" " + " ".join(B.SOLUTIONS) in allrun
    assert "oneOf -parameterSet \"$parameterSet\" default alternate" in allrun


def test_shared_construction():
    B.check_shared_construction()


def test_interfaces():
    B.check_interfaces()


def test_outer_closure():
    B.check_outer_closure()


def test_sources_match_fd():
    B.check_sources_match_fd()


def test_bounded_and_finite():
    B.check_bounded_and_finite()


def test_denominators():
    B.check_denominators()


def test_richness():
    B.check_richness()


def test_compatibility():
    B.check_compatibility()


def test_common_mode_keeps_vm():
    B.check_common_mode_keeps_vm()


def test_ionic_closure():
    B.check_ionic_closure()


def test_reference_point():
    B.check_reference_point()


# Regenerating the header takes about half an hour (sympy cse of the
# sources of both outer closures): run it with pytest -m slow
@pytest.mark.slow
@pytest.mark.cardiacfoam
def test_header_check():
    assert B.header_matches(B.HEADER_PATH)


def test_emitted_files_up_to_date():
    assert B.outputs_match()


def test_emitted_files_regenerate(tmp_path):
    B.write_outputs(str(tmp_path), numpy=False)
    for rel, text in B.render_outputs(numpy=False).items():
        assert (tmp_path/rel).read_text() == text


def test_write_refuses_after_failed_self_check():
    path = os.path.join(tempfile.mkdtemp(), "h.H")
    saved = B.SELF_CHECKS
    try:
        B.SELF_CHECKS = (lambda: B._require(False, "forced failure"),)
        assert B.main(["--write", path]) == 1
        assert B.main(["--emit"]) == 1
    finally:
        B.SELF_CHECKS = saved
    assert not os.path.exists(path)


# ---- the emitted NumPy module ---------------------------------------------------------

import importlib.util
import numpy as np

REFERENCE = os.path.join(B.HERE, "reference", "bath_shell_bidomain.py")
HEART_NAMES = ("phiE", "phiI", "Vm", "gradVm", "divGiGradPhiI", "phiESource", "J")
BATH_NAMES = ("phiE", "gradPhiE", "phiESource", "sigmaB")


def _reference():
    spec = importlib.util.spec_from_file_location("bath_shell_bidomain_ref", REFERENCE)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _points(zone, p, n=6):
    """Fixed points of a zone, away from the origin and the interfaces."""
    rng = np.random.default_rng(7 + zone)
    lo, hi = {0: (0.12, 0.45), 1: (0.55, 0.95), 2: (1.05, 1.45)}[zone]
    d = rng.normal(size=(n, 3))
    d /= np.linalg.norm(d, axis=1)[:, None]
    return d*rng.uniform(lo, hi, size=(n, 1))


def test_emitted_module_is_numpy_only():
    text = open(REFERENCE).read()
    imports = [l for l in text.splitlines() if l.startswith(("import ", "from "))]
    assert imports == ["import numpy"], imports


@pytest.mark.parametrize("solution", B.SOLUTIONS)
@pytest.mark.parametrize("which", ["default", "alternate"])
def test_emitted_module_matches_generator(solution, which):
    ref = _reference()
    params = B.default_params() if which == "default" else B.alternate_params()
    model = B.build(solution, params)
    for zone, label, names in ((0, "pool", BATH_NAMES), (1, "heart", HEART_NAMES),
                               (2, "bath", BATH_NAMES)):
        pts = _points(zone, params)
        for tt in (0.0, 0.37):
            for name in names:
                want = model.eval_xyz(zone, name, pts, tt)
                got = ref.field(solution, label, name, pts[:, 0], pts[:, 1], pts[:, 2], tt,
                                params=ref.PARAMS[which])
                got = np.asarray(got, dtype=float)
                if got.ndim == want.ndim and got.shape[0] == want.shape[-1] and want.ndim > 1:
                    got = np.moveaxis(got, 0, -1)
                scale = max(1.0, float(np.abs(want).max()))
                np.testing.assert_allclose(got, want, rtol=1e-9, atol=1e-10*scale,
                                           err_msg="%s %s %s t=%g" % (solution, label, name, tt))


@pytest.mark.slow
def test_emitted_module_up_to_date():
    assert B.outputs_match(numpy=True)
