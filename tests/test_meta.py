import math

import numpy as np
import pytest
from scipy import stats

from replicell import meta
from replicell.meta import MetaError, synthesize


def _s(ys: list[float], ses: list[float]) -> list[dict[str, object]]:
    return [
        {"label": f"s{i}", "estimate": y, "se": s, "extra": "x"}
        for i, (y, s) in enumerate(zip(ys, ses, strict=True))
    ]


def test_k2_no_pooling() -> None:
    out = synthesize(_s([1.0, 2.0], [1.0, 1.0]))
    assert set(out) == {"pooled", "leave_one_out", "notes"}
    assert out["pooled"] is None and out["leave_one_out"] == []
    assert out["notes"]


def test_zero_boundary_q_equals_df_hand_case() -> None:
    out = synthesize(_s([0.0, 1.0, 2.0], [1.0, 1.0, 1.0]))
    p = out["pooled"]
    assert p["tau2"] == 0.0 and p["q"] == pytest.approx(2.0)
    assert p["i2_percent"] == 0.0
    assert p["estimate"] == pytest.approx(1.0)
    assert p["se"] == pytest.approx(math.sqrt(1 / 3))
    t = stats.t.ppf(0.975, 2)
    assert p["ci_low"] == pytest.approx(1 - t * math.sqrt(1 / 3))
    assert p["pred_low"] is None and p["pred_high"] is None
    assert out["leave_one_out"] == []


def test_identical_estimates_q0_zero() -> None:
    p = synthesize(_s([2.0] * 4, [1.0, 2.0, 0.5, 1.0]))["pooled"]
    assert p["q"] == pytest.approx(0.0, abs=1e-12)
    assert p["i2_percent"] == 0.0 and p["tau2"] == 0.0


def test_equal_se_heterogeneity_closed_form() -> None:
    ys = [0.0, 3.0, 6.0, 9.0, 12.0]
    p = synthesize(_s(ys, [1.0] * 5))["pooled"]
    s2 = float(np.var(ys, ddof=1))
    assert p["tau2"] == pytest.approx(s2 - 1.0, rel=1e-9)
    q0 = 4 * s2
    assert p["q"] == pytest.approx(q0)
    assert p["i2_percent"] == pytest.approx(100 * (q0 - 4) / q0)
    se = math.sqrt(s2 / 5)  # Q(tau2)=df -> q*=1
    assert p["se"] == pytest.approx(se, rel=1e-9)
    half = stats.t.ppf(0.975, 3) * math.sqrt(s2 - 1 + se**2)
    assert p["pred_high"] == pytest.approx(6.0 + half, rel=1e-9)
    assert sum(p["weights"]) == pytest.approx(1.0)


def test_knapp_hartung_floor_and_unequal_se() -> None:
    ys, ses = [0.1, 0.3, -0.2, 0.5], [0.1, 0.2, 0.3, 0.15]
    p = synthesize(_s(ys, ses))["pooled"]
    w = 1 / (np.asarray(ses) ** 2 + p["tau2"])
    mu = float(np.sum(w * ys) / w.sum())
    qt = float(np.sum(w * (np.asarray(ys) - mu) ** 2))
    if p["tau2"] > 0:
        assert qt == pytest.approx(3.0, rel=1e-8)
    assert p["estimate"] == pytest.approx(mu)
    assert p["se"] == pytest.approx(math.sqrt(max(1, qt / 3) / w.sum()))


def test_invariance_order_shift_scale() -> None:
    ys, ses = [0.1, 0.9, -0.4, 0.5, 1.2], [0.2, 0.3, 0.25, 0.1, 0.4]
    a = synthesize(_s(ys, ses))["pooled"]
    rev = synthesize(_s(ys[::-1], ses[::-1]))["pooled"]
    assert rev["estimate"] == pytest.approx(a["estimate"])
    assert rev["weights"] == pytest.approx(a["weights"][::-1])
    sh = synthesize(_s([y + 5 for y in ys], ses))["pooled"]
    assert sh["estimate"] == pytest.approx(a["estimate"] + 5)
    assert sh["tau2"] == pytest.approx(a["tau2"])
    sc = synthesize(_s([3 * y for y in ys], [3 * s for s in ses]))["pooled"]
    assert sc["tau2"] == pytest.approx(9 * a["tau2"], rel=1e-8)
    assert sc["se"] == pytest.approx(3 * a["se"], rel=1e-8)
    assert sc["i2_percent"] == pytest.approx(a["i2_percent"])


def test_loo_and_notes() -> None:
    out = synthesize(_s([0.5, 0.6, 0.4, -3.0], [0.1, 0.1, 0.1, 0.1]))
    loo = out["leave_one_out"]
    assert [r["omitted"] for r in loo] == ["s0", "s1", "s2", "s3"]
    assert set(loo[0]) == {"omitted", "estimate", "ci_low", "ci_high", "tau2"}
    sub = synthesize(_s([0.5, 0.6, 0.4], [0.1, 0.1, 0.1]))["pooled"]
    assert loo[3]["estimate"] == pytest.approx(sub["estimate"])
    text = " ".join(out["notes"])
    assert "sign changes when omitting" in text
    assert "Prediction interval not reported" in text


@pytest.mark.parametrize(
    "bad",
    [
        [{"label": "a", "estimate": 1.0, "se": 1.0}],
        _s([0.0] * 31, [1.0] * 31),
        _s([True, 1.0, 2.0], [1.0] * 3),
        _s([1.0, 2.0, 3.0], [1.0, True, 1.0]),
        _s([math.nan, 1.0, 2.0], [1.0] * 3),
        _s([1.0, 2.0, 3.0], [math.inf, 1.0, 1.0]),
        _s([1.0, 2.0, 3.0], [0.0, 1.0, 1.0]),
        _s([1.0, 2.0, 3.0], [-1.0, 1.0, 1.0]),
        _s([1.0, 2.0, 3.0], [1e-200, 1.0, 1.0]),
        _s(["1", 2.0, 3.0], [1.0] * 3),
        [{"label": "a", "estimate": 1.0, "se": 1.0}] * 3,
        [{"label": "Bad Label", "estimate": 1.0, "se": 1.0}] * 2,
        [{"label": "a", "se": 1.0}, {"label": "b", "estimate": 1.0, "se": 1.0}],
        "nope",
    ],
)
def test_rejects_invalid(bad: object) -> None:
    with pytest.raises(MetaError):
        synthesize(bad)  # type: ignore[arg-type]


def test_no_convergence_fails(monkeypatch: pytest.MonkeyPatch) -> None:
    def boom(*a: object, **k: object) -> object:
        raise RuntimeError("no")

    monkeypatch.setattr(meta.optimize, "brentq", boom)
    with pytest.raises(MetaError, match="converge"):
        synthesize(_s([0.0, 5.0, 10.0], [1.0] * 3))


def test_dominance_and_variance_ratio_notes() -> None:
    out = synthesize(_s([0.5, 0.6, 0.4, 0.5], [0.1, 0.1, 0.1, 0.005]))
    text = " ".join(out["notes"])
    assert "s3 carries >50%" in text and "ratio exceeds 100" in text
    assert "no sign changes" in text
