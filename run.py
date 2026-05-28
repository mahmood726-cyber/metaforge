#!/usr/bin/env python
"""metaforge — one command, many meta-analysis types.

USAGE
    python run.py configs/your_analysis.json
    python run.py configs/your_analysis.json --out output/custom.html

The config's "type" field selects the analysis:
    "pairwise"      pairwise meta-analysis  (OR/RR/RD/MD/SMD/generic)
    "proportion"    single-arm proportion / prevalence
    "nma"           network meta-analysis (+ SUCRA ranking)
    "doseresponse"  two-stage dose-response trend + curve

All statistics are computed in Python (no network, no LLM calls), so this
is cheap to run repeatedly and a CLI only ever writes the small config.

Exit codes: 0 ok, 2 bad config.
"""
from __future__ import annotations
import argparse, json, sys, io
from pathlib import Path

if hasattr(sys.stdout, "buffer"):
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from metaforge import pairwise, proportions, nma, doseresponse, report  # noqa: E402


def die(msg):
    print(f"\n[CONFIG ERROR] {msg}\n", file=sys.stderr)
    print("See README.md or copy a file from configs/.", file=sys.stderr)
    sys.exit(2)


def main():
    ap = argparse.ArgumentParser(description="metaforge — multi-type meta-analysis from a config.")
    ap.add_argument("config")
    ap.add_argument("--out")
    args = ap.parse_args()

    p = Path(args.config)
    if not p.exists():
        die(f"config not found: {p}")
    try:
        cfg = json.loads(p.read_text(encoding="utf-8"))
    except json.JSONDecodeError as e:
        die(f"config is not valid JSON: {e}")

    typ = (cfg.get("type") or "").lower()
    tau2_method = cfg.get("tau2_method", "PM")
    out = Path(args.out) if args.out else (HERE / "output" / f"{p.stem}.html")
    out.parent.mkdir(parents=True, exist_ok=True)

    if typ == "pairwise":
        measure = (cfg.get("measure") or "OR").upper()
        trials = cfg.get("studies") or cfg.get("trials")
        if not trials:
            die("pairwise needs a 'studies' (or 'trials') array.")
        pool, eff, skip = pairwise.analyze(trials, measure, tau2_method)
        if pool is None:
            die("no usable studies for pairwise analysis.")
        html_doc = report.render_pairwise(cfg, pool, measure)
        summary = (f"{pool.k} studies · {measure} {pool.extra['display']['estimate']:.3f} "
                   f"(95% CI {pool.extra['display']['ci_low']:.3f}-{pool.extra['display']['ci_high']:.3f}) "
                   f"· I2={pool.i2:.0f}%")
        if skip:
            summary += f" · skipped {len(skip)}"

    elif typ == "proportion":
        method = cfg.get("method", "DAS")
        studies = cfg.get("studies")
        if not studies:
            die("proportion needs a 'studies' array of {name, e, n}.")
        pool, ps, skip = proportions.analyze(studies, method, tau2_method)
        if pool is None:
            die("no usable studies for proportion analysis.")
        html_doc = report.render_proportion(cfg, pool)
        d = pool.extra["display"]
        summary = (f"{pool.k} studies · pooled proportion {d['estimate']*100:.1f}% "
                   f"({d['ci_low']*100:.1f}-{d['ci_high']*100:.1f}%) · I2={pool.i2:.0f}%")

    elif typ == "nma":
        studies = cfg.get("studies")
        if not studies:
            die("nma needs a 'studies' array of {name, arms:[{t,e,n}|{t,m,sd,n}]}.")
        res = nma.analyze(
            studies, measure=(cfg.get("measure") or "OR").upper(),
            reference=cfg.get("reference"),
            smaller_better=cfg.get("smaller_better", True),
            tau2_assumed=cfg.get("tau2_assumed"))
        if res is None:
            die("NMA failed — need >=2 treatments and connected studies.")
        html_doc = report.render_nma(cfg, res)
        best = res["ranking"][0]
        summary = (f"{res['n_studies']} studies · {len(res['treatments'])} treatments · "
                   f"top SUCRA: {best['treatment']} ({best['sucra']:.0f}%) · "
                   f"tau={res['tau']:.3f}")

    elif typ == "doseresponse":
        studies = cfg.get("studies")
        if not studies:
            die("doseresponse needs a 'studies' array, each with a 'doses' list.")
        pool, slopes, skip = doseresponse.analyze(
            studies, measure=(cfg.get("measure") or "RR").upper(),
            tau2_method=tau2_method, predict_doses=cfg.get("predict_doses"))
        if pool is None:
            die("no usable studies for dose-response (each needs >=2 dose levels).")
        html_doc = report.render_doseresponse(cfg, pool)
        summary = (f"{pool.k} studies · {pool.extra['measure']} per unit "
                   f"{pool.extra['slope_display_per_unit']:.3f} · I2={pool.i2:.0f}%")

    else:
        die(f"unknown type '{typ}'. Use one of: pairwise, proportion, nma, doseresponse.")

    out.write_text(html_doc, encoding="utf-8")
    print(f"\nBuilt: {out}")
    print(f"  {summary}")
    print(f"\nOpen the file in any browser (works offline).")


if __name__ == "__main__":
    main()
