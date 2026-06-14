"""truth-recovery/dgp.py — Python port of _kit/dgp.mjs (verbatim in spirit).

Known-truth data-generating process for meta-analyses with a parameterised
PUBLICATION-SELECTION mechanism on top of a known (mu, tau^2). Seeded ->
fully reproducible (no random module global state; explicit mulberry32).

A "meta-analysis" is the set of PUBLISHED studies a reviewer sees. Studies are
drawn from the true random-effects model; a selection rule decides which get
published; we oversample until k published studies are collected. So k is the
observed (published) count while the true mu is the unconditional mean any
honest method must recover.

Ported from the JS reference (_kit/dgp.mjs) so the same DGP that benchmarks
the JS sibling engines benchmarks this Python engine.
"""
import math

SCENARIOS = ["none", "step_weak", "step_strong", "copas_weak", "copas_strong"]

STEP_CUTS = [0.025, 0.05]
STEP_WEIGHTS = {
    "weak":   [1.0, 0.75, 0.55],
    "strong": [1.0, 0.35, 0.10],
}
COPAS = {
    "weak":   {"g0": -0.10, "g1": 0.12, "rho": 0.50},
    "strong": {"g0": -0.20, "g1": 0.12, "rho": 0.90},
}


def make_rng(seed):
    """Seeded PRNG: mulberry32 (matches dgp.mjs bit-for-bit)."""
    a = seed & 0xFFFFFFFF

    def _rng():
        nonlocal a
        a = (a + 0x6D2B79F5) & 0xFFFFFFFF
        t = (a ^ (a >> 15)) & 0xFFFFFFFF
        t = (t * (1 | a)) & 0xFFFFFFFF
        t2 = (t + (((t ^ (t >> 7)) * (61 | t)) & 0xFFFFFFFF)) & 0xFFFFFFFF
        t2 ^= t
        t2 &= 0xFFFFFFFF
        return ((t2 ^ (t2 >> 14)) & 0xFFFFFFFF) / 4294967296.0

    return _rng


def randn(rng):
    """Standard normal via Box-Muller (fresh draw each call; no cached spare)."""
    u1 = rng()
    u2 = rng()
    if u1 < 1e-12:
        u1 = 1e-12
    return math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * u2)


def _normal_cdf(x):
    """Normal CDF (Abramowitz & Stegun 7.1.26 erf approximation)."""
    t = 1.0 / (1.0 + 0.3275911 * abs(x) / math.sqrt(2.0))
    y = 1.0 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t
                - 0.284496736) * t + 0.254829592) * t * math.exp(-x * x / 2.0)
    cdf = 0.5 * (1.0 + (y if x >= 0 else -y))
    return min(1.0, max(0.0, cdf))


def _draw_se(rng, k, se_lo, se_hi):
    lo, hi = math.log(se_lo), math.log(se_hi)
    return [math.exp(lo + (hi - lo) * rng()) for _ in range(k)]


def _step_weight(p_one, weights):
    if p_one < STEP_CUTS[0]:
        return weights[0]
    if p_one < STEP_CUTS[1]:
        return weights[1]
    return weights[2]


def generate(mu, tau2, k, scenario, rng,
             se_lo=0.10, se_hi=0.70, max_factor=400):
    """Return (yi, vi, info) for one published meta-analysis of observed size k."""
    sd = math.sqrt(tau2)

    if scenario == "none":
        se = _draw_se(rng, k, se_lo, se_hi)
        yi = [mu + sd * randn(rng) + s * randn(rng) for s in se]
        vi = [s * s for s in se]
        return yi, vi, {"nExamined": k, "k": k, "selFrac": 1.0, "degenerate": False}

    kind = "weak" if scenario.endswith("weak") else "strong"
    is_step = scenario.startswith("step")
    weights = STEP_WEIGHTS[kind] if is_step else None
    cp = None if is_step else COPAS[kind]

    keep_y, keep_se = [], []
    n_examined = 0
    cap = max_factor * k

    while len(keep_y) < k and n_examined < cap:
        b = max(k, 64)
        se = _draw_se(rng, b, se_lo, se_hi)
        for i in range(b):
            eps = randn(rng)
            theta = mu + sd * randn(rng)
            y = theta + se[i] * eps
            if is_step:
                p_one = 1.0 - _normal_cdf(y / se[i])  # one-sided p (favours +)
                publish = rng() < _step_weight(p_one, weights)
            else:
                d = cp["rho"] * eps + math.sqrt(1 - cp["rho"] ** 2) * randn(rng)
                z = cp["g0"] + cp["g1"] / se[i] + d
                publish = z > 0
            n_examined += 1
            if publish:
                keep_y.append(y)
                keep_se.append(se[i])
                if len(keep_y) >= k:
                    break

    degenerate = len(keep_y) < k
    while len(keep_y) < k:  # top up so downstream always sees k
        s = math.exp(math.log(se_lo) + (math.log(se_hi) - math.log(se_lo)) * rng())
        keep_y.append(mu + sd * randn(rng) + s * randn(rng))
        keep_se.append(s)

    yi = keep_y[:k]
    vi = [s * s for s in keep_se[:k]]
    return yi, vi, {
        "nExamined": n_examined,
        "k": k,
        "selFrac": k / max(1, n_examined),
        "degenerate": degenerate,
    }
