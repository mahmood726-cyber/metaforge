"""metaforge engine tests — correctness of all four analysis types.

Run: python -m pytest tests/test_engine.py -v
"""
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from metaforge import common, pairwise, proportions, nma, doseresponse


# ---- common -----------------------------------------------------------------
def test_norm_ppf_roundtrip():
    for p in (0.025, 0.5, 0.975, 0.1, 0.9):
        z = common.norm_ppf(p)
        assert abs(common.norm_cdf(z) - p) < 1e-6


def test_t_quantiles():
    assert abs(common.t_ppf975(1) - 12.706) < 0.01
    assert abs(common.t_ppf975(10) - 2.228) < 0.01
    assert abs(common.t_ppf975(1000) - 1.962) < 0.01


def test_chi2_sf():
    # chi2(1) at 3.841 -> ~0.05
    assert abs(common.chi2_sf(3.841, 1) - 0.05) < 0.005
    # chi2(3) at 7.815 -> ~0.05
    assert abs(common.chi2_sf(7.815, 3) - 0.05) < 0.005


def test_tau2_estimators_agree_on_homogeneous():
    yis = [0.1, 0.12, 0.09, 0.11]
    vis = [0.01, 0.012, 0.011, 0.009]
    for m in ("PM", "DL", "REML"):
        t2 = common.TAU2_METHODS[m](yis, vis)
        assert t2 >= 0 and t2 < 0.01


def test_tau2_pm_high_heterogeneity():
    yis = [-12.4, -10.3, -7.9]
    vis = [0.235, 0.752, 0.315]
    t2 = common.tau2_paule_mandel(yis, vis)
    assert 2.0 < t2 < 8.0


# ---- pairwise ---------------------------------------------------------------
def test_pairwise_or_reference():
    trials = [
        {"name": "A", "tE": 367, "tN": 2833, "cE": 420, "cN": 2841},
        {"name": "B", "tE": 458, "tN": 3686, "cE": 519, "cN": 3666},
        {"name": "C", "tE": 624, "tN": 3003, "cE": 719, "cN": 2998},
    ]
    pool, eff, skip = pairwise.analyze(trials, "OR")
    assert pool.k == 3
    assert abs(pool.extra["display"]["estimate"] - 0.848) < 0.01
    assert pool.tau2 == 0.0


def test_pairwise_rr_direction():
    # intervention halves the event rate -> RR ~ 0.5
    trials = [
        {"name": "A", "tE": 50, "tN": 1000, "cE": 100, "cN": 1000},
        {"name": "B", "tE": 45, "tN": 1000, "cE": 90, "cN": 1000},
    ]
    pool, _, _ = pairwise.analyze(trials, "RR")
    assert 0.45 < pool.extra["display"]["estimate"] < 0.55


def test_pairwise_smd_hedges():
    trials = [
        {"name": "A", "m1": 10, "sd1": 2, "n1": 50, "m0": 12, "sd0": 2, "n0": 50},
        {"name": "B", "m1": 9, "sd1": 2.5, "n1": 40, "m0": 11, "sd0": 2.5, "n0": 40},
    ]
    pool, _, _ = pairwise.analyze(trials, "SMD")
    # SMD ~ -1 (2-point diff on sd 2-2.5)
    assert -1.3 < pool.estimate < -0.7


def test_pairwise_zero_cell_correction():
    trials = [
        {"name": "A", "tE": 0, "tN": 100, "cE": 10, "cN": 100},
        {"name": "B", "tE": 2, "tN": 100, "cE": 12, "cN": 100},
    ]
    pool, eff, skip = pairwise.analyze(trials, "OR")
    assert len(eff) == 2 and not skip


# ---- proportions ------------------------------------------------------------
def test_proportion_das():
    studies = [
        {"name": "A", "e": 20, "n": 100},
        {"name": "B", "e": 25, "n": 120},
        {"name": "C", "e": 18, "n": 90},
    ]
    pool, ps, skip = proportions.analyze(studies, method="DAS")
    p = pool.extra["display"]["estimate"]
    assert 0.15 < p < 0.30  # around 20%


def test_proportion_logit_matches_roughly():
    studies = [{"name": f"S{i}", "e": 30, "n": 100} for i in range(5)]
    pool, _, _ = proportions.analyze(studies, method="logit")
    assert abs(pool.extra["display"]["estimate"] - 0.30) < 0.03


def test_proportion_handles_zero_events():
    studies = [
        {"name": "A", "e": 0, "n": 50},
        {"name": "B", "e": 1, "n": 60},
        {"name": "C", "e": 0, "n": 55},
    ]
    pool, _, skip = proportions.analyze(studies, method="DAS")
    assert pool is not None and not skip
    assert 0.0 <= pool.extra["display"]["estimate"] < 0.1


# ---- NMA --------------------------------------------------------------------
def test_nma_consistency_two_studies():
    # A vs B and B vs C -> indirect A vs C should be consistent
    studies = [
        {"name": "S1", "arms": [{"t": "A", "e": 100, "n": 500}, {"t": "B", "e": 70, "n": 500}]},
        {"name": "S2", "arms": [{"t": "B", "e": 70, "n": 500}, {"t": "C", "e": 50, "n": 500}]},
    ]
    res = nma.analyze(studies, measure="OR", reference="A")
    assert res is not None
    assert set(res["treatments"]) == {"A", "B", "C"}
    # B vs A: fewer events on B -> OR < 1
    bva = next(p for p in res["pairwise"] if p["a"] == "B" and p["b"] == "A")
    assert bva["estimate"] < 1.0
    # indirect C vs A should be even lower (C has fewest events)
    cva = next(p for p in res["pairwise"] if p["a"] == "C" and p["b"] == "A")
    assert cva["estimate"] < bva["estimate"]
    # SUCRA: C best (smaller_better default) -> highest SUCRA
    assert res["ranking"][0]["treatment"] == "C"


def test_nma_recovers_direct_pairwise():
    # A single 2-arm comparison NMA should match the pairwise OR
    studies = [
        {"name": "S1", "arms": [{"t": "A", "e": 100, "n": 500}, {"t": "B", "e": 70, "n": 500}]},
        {"name": "S2", "arms": [{"t": "A", "e": 110, "n": 520}, {"t": "B", "e": 75, "n": 515}]},
    ]
    res = nma.analyze(studies, measure="OR", reference="A")
    bva = next(p for p in res["pairwise"] if p["a"] == "B" and p["b"] == "A")
    # compare with direct pairwise pool
    trials = [
        {"name": "S1", "tE": 70, "tN": 500, "cE": 100, "cN": 500},
        {"name": "S2", "tE": 75, "tN": 515, "cE": 110, "cN": 520},
    ]
    pool, _, _ = pairwise.analyze(trials, "OR")
    assert abs(bva["estimate"] - pool.extra["display"]["estimate"]) < 0.05


# ---- dose-response ----------------------------------------------------------
def test_doseresponse_positive_trend():
    # higher dose -> higher risk (RR rises with dose)
    studies = [
        {"name": "A", "doses": [
            {"dose": 0, "e": 10, "n": 200},
            {"dose": 10, "e": 20, "n": 200},
            {"dose": 20, "e": 35, "n": 200}]},
        {"name": "B", "doses": [
            {"dose": 0, "e": 12, "n": 220},
            {"dose": 10, "e": 22, "n": 220},
            {"dose": 20, "e": 40, "n": 220}]},
    ]
    pool, slopes, skip = doseresponse.analyze(studies, measure="RR")
    assert pool.extra["slope_per_unit"] > 0          # positive trend (log scale)
    assert pool.extra["slope_display_per_unit"] > 1  # RR per unit > 1
    # predicted RR at dose 20 should be clearly > 1
    last = pool.extra["curve"][-1]
    assert last["effect"] > 1.2


def test_doseresponse_precomputed_input():
    studies = [
        {"name": "A", "doses": [
            {"dose": 0, "effect": 1.0, "ci_low": 1.0, "ci_high": 1.0},
            {"dose": 5, "effect": 1.3, "ci_low": 1.1, "ci_high": 1.5},
            {"dose": 10, "effect": 1.7, "ci_low": 1.4, "ci_high": 2.0}]},
        {"name": "B", "doses": [
            {"dose": 0, "effect": 1.0, "ci_low": 1.0, "ci_high": 1.0},
            {"dose": 5, "effect": 1.25, "ci_low": 1.05, "ci_high": 1.5},
            {"dose": 10, "effect": 1.6, "ci_low": 1.3, "ci_high": 2.0}]},
    ]
    pool, _, skip = doseresponse.analyze(studies, measure="RR")
    assert pool is not None and not skip
    assert pool.extra["slope_display_per_unit"] > 1


if __name__ == "__main__":
    import traceback, inspect, tempfile
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    passed = 0
    for fn in fns:
        try:
            fn()
            print(f"  PASS {fn.__name__}")
            passed += 1
        except Exception:
            print(f"  FAIL {fn.__name__}")
            traceback.print_exc()
    print(f"\n{passed}/{len(fns)} passed")
    sys.exit(0 if passed == len(fns) else 1)
