"""truth-recovery/harness.py — known-truth benchmark for metaforge pooling.

Injects a KNOWN (mu, tau^2) plus optional publication-selection via dgp.py,
then measures, per pooling method, how well it recovers the truth:

  * COVERAGE of the true mu by the 95% CI       (target 0.95)
  * BIAS and RMSE of the point estimate          (mu_hat - mu)
  * PI COVERAGE of a NEW study's true effect      (target 0.95)

Methods compared (all use metaforge's OWN pool_inverse_variance):
  * DL+Wald   — RevMan/RevMan-style default (DerSimonian-Laird tau^2, z CI)
  * PM+HKSJ   — metaforge's shipped default (Paule-Mandel tau^2, Knapp-Hartung)
  * REML+HKSJ — REML tau^2 + Knapp-Hartung

The engine's prediction interval uses t_{k-1} (Cochrane v6.5). To test the
t_{k-1} vs t_{k-2} question honestly we reconstruct BOTH intervals from the
engine's own (mu, se, tau^2) outputs and measure new-study coverage of each.
"""
import math
import statistics

from engine import pool_inverse_variance, t_ppf975
from dgp import make_rng, generate, randn, SCENARIOS  # noqa: F401


def _t_ppf975_df(df):
    """t 97.5% quantile for arbitrary df>=1; falls back to engine table fn."""
    if df < 1:
        return float("nan")
    return t_ppf975(int(df))


def run_method(mu, tau2, k, scenario, n_iter, seed, tau2_method, knha):
    """Return dict of coverage/bias/rmse over n_iter replicate meta-analyses."""
    rng = make_rng(seed)
    sd = math.sqrt(tau2)
    covered = 0
    pi_cov_km1 = 0  # t_{k-1}
    pi_cov_km2 = 0  # t_{k-2}
    pi_total = 0
    errs = []
    width_sum = 0.0
    n_ok = 0

    for _ in range(n_iter):
        yi, vi, info = generate(mu, tau2, k, scenario, rng)
        # A NEW study's true effect (unconditional), drawn fresh.
        new_theta = mu + sd * randn(rng)

        pool = pool_inverse_variance(yi, vi, tau2_method=tau2_method, knha=knha)
        if pool is None:
            continue
        n_ok += 1
        mu_hat = pool.estimate
        errs.append(mu_hat - mu)
        width_sum += (pool.ci_high - pool.ci_low)
        if pool.ci_low <= mu <= pool.ci_high:
            covered += 1

        # Prediction interval coverage of a NEW study's true effect.
        if k >= 3 and pool.pi_low is not None:
            se = pool.se
            pi_sd = math.sqrt(pool.tau2 + se * se)
            # t_{k-1} (engine default)
            c1 = _t_ppf975_df(k - 1)
            lo1, hi1 = mu_hat - c1 * pi_sd, mu_hat + c1 * pi_sd
            if lo1 <= new_theta <= hi1:
                pi_cov_km1 += 1
            # t_{k-2} (superseded df)
            if k - 2 >= 1:
                c2 = _t_ppf975_df(k - 2)
                lo2, hi2 = mu_hat - c2 * pi_sd, mu_hat + c2 * pi_sd
                if lo2 <= new_theta <= hi2:
                    pi_cov_km2 += 1
            pi_total += 1

    bias = statistics.fmean(errs) if errs else float("nan")
    rmse = math.sqrt(statistics.fmean([e * e for e in errs])) if errs else float("nan")
    return {
        "n": n_ok,
        "coverage": covered / n_ok if n_ok else float("nan"),
        "bias": bias,
        "rmse": rmse,
        "mean_width": width_sum / n_ok if n_ok else float("nan"),
        "pi_cov_km1": pi_cov_km1 / pi_total if pi_total else float("nan"),
        "pi_cov_km2": pi_cov_km2 / pi_total if pi_total else float("nan"),
        "pi_total": pi_total,
    }


METHODS = [
    ("DL+Wald",   {"tau2_method": "DL",   "knha": False}),
    ("PM+HKSJ",   {"tau2_method": "PM",   "knha": True}),
    ("REML+HKSJ", {"tau2_method": "REML", "knha": True}),
]


def grid(n_iter=2000, seed0=12345):
    """Return results keyed by (scenario, k, tau2, method)."""
    mu = 0.30
    out = {}
    configs = [
        ("none", 5, 0.05),
        ("none", 5, 0.15),
        ("none", 10, 0.05),
        ("none", 10, 0.15),
        ("step_strong", 8, 0.10),
        ("copas_strong", 8, 0.10),
    ]
    seed = seed0
    for scen, k, tau2 in configs:
        for mname, opts in METHODS:
            seed += 1
            r = run_method(mu, tau2, k, scen, n_iter, seed, **opts)
            out[(scen, k, tau2, mname)] = r
    return out, mu


def _fmt(x, w=7, p=3):
    if x != x:  # nan
        return "  n/a  "
    return f"{x:{w}.{p}f}"


def main():
    import sys
    n_iter = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    results, mu = grid(n_iter=n_iter)

    print(f"# metaforge truth-recovery — coverage of true mu={mu}, {n_iter} iters/cell\n")
    print(f"{'scenario':<14}{'k':>3}{'tau2':>7}  {'method':<10}"
          f"{'cover':>8}{'bias':>9}{'rmse':>8}{'width':>8}")
    print("-" * 75)
    seen = []
    for (scen, k, tau2, mname), r in results.items():
        if (scen, k, tau2) not in seen:
            seen.append((scen, k, tau2))
            if len(seen) > 1:
                print()
        print(f"{scen:<14}{k:>3}{tau2:>7.2f}  {mname:<10}"
              f"{_fmt(r['coverage'])}{_fmt(r['bias'],9,4)}"
              f"{_fmt(r['rmse'])}{_fmt(r['mean_width'])}")

    # PI df comparison (none scenarios only — selection collapses everything).
    print("\n\n# Prediction-interval df: coverage of a NEW study's true effect")
    print(f"{'scenario':<14}{'k':>3}{'tau2':>7}  {'method':<10}"
          f"{'PI t_(k-1)':>12}{'PI t_(k-2)':>12}")
    print("-" * 62)
    for (scen, k, tau2, mname), r in results.items():
        if scen != "none" or mname != "PM+HKSJ":
            continue
        print(f"{scen:<14}{k:>3}{tau2:>7.2f}  {mname:<10}"
              f"{_fmt(r['pi_cov_km1'],12):>12}{_fmt(r['pi_cov_km2'],12):>12}")


if __name__ == "__main__":
    main()
