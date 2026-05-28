# AGENTS.md — instructions for AI CLIs (Gemini CLI, Claude Code, etc.)

metaforge runs **four kinds of meta-analysis** from one small JSON config.
Your job is cheap: write the config, run one command. Do **not** write
statistics code or HTML — the engine (`metaforge/`) is finished and tested.

## Workflow

1. Copy the matching example from `configs/` to `configs/<name>.json`.
2. Fill in the user's study data.
3. Run: `python run.py configs/<name>.json`
4. Open `output/<name>.html` (a complete report with plots, offline).

The config's `"type"` selects the analysis. `run.py` is deterministic and
makes **zero API calls**, so you can build many analyses without using quota.
On a `[CONFIG ERROR]`, fix only the field it names.

## Pick the type

| Question | type | measure |
|---|---|---|
| Two groups, event counts | `pairwise` | `OR`, `RR`, `RD` |
| Two groups, means±SD | `pairwise` | `MD`, `SMD` |
| Two groups, a published effect+CI | `pairwise` | `HR`/`OR`/`RR`/`MD` |
| One group, "what % had X" | `proportion` | (method `DAS` or `logit`) |
| 3+ treatments compared in a network | `nma` | `OR` or `MD` |
| Effect changes with dose | `doseresponse` | `RR` or `OR` |

## Config templates

### pairwise (binary)
```json
{ "type":"pairwise", "measure":"OR",
  "title":"Drug vs placebo for outcome",
  "intervention":"Drug", "comparator":"Placebo",
  "studies":[
    {"name":"T1","year":2020,"tE":50,"tN":500,"cE":70,"cN":500},
    {"name":"T2","year":2021,"tE":45,"tN":480,"cE":66,"cN":470} ] }
```
binary fields: `tE,tN,cE,cN` (intervention events/total, comparator events/total).
continuous: `m1,sd1,n1,m0,sd0,n0`. precomputed: `effect,ci_low,ci_high`.

### proportion (single-arm)
```json
{ "type":"proportion", "method":"DAS",
  "title":"Pooled response rate", "outcome":"Clinical response",
  "studies":[ {"name":"A","e":42,"n":120}, {"name":"B","e":55,"n":140} ] }
```
`method`: `DAS` (Freeman-Tukey double arcsine, handles 0/100%) or `logit`.

### nma (network)
```json
{ "type":"nma", "measure":"OR", "reference":"Placebo",
  "smaller_better":true, "title":"NMA of treatments",
  "studies":[
    {"name":"S1","arms":[{"t":"Placebo","e":120,"n":500},{"t":"DrugA","e":90,"n":500}]},
    {"name":"S2","arms":[{"t":"DrugA","e":85,"n":460},{"t":"DrugB","e":72,"n":455}]} ] }
```
Each arm: `{t, e, n}` (binary) or `{t, m, sd, n}` (continuous, measure `MD`).
Multi-arm studies: list 3+ arms. `smaller_better` controls SUCRA direction.
The network must be connected (treatments linked by shared studies).

### doseresponse
```json
{ "type":"doseresponse", "measure":"RR",
  "title":"Dose vs risk", "dose_unit":"mg",
  "studies":[
    {"name":"Cohort A","doses":[
       {"dose":0,"e":40,"n":1000},{"dose":10,"e":78,"n":1000},{"dose":20,"e":120,"n":1000}]} ] }
```
Each study's `doses` list: `{dose, e, n}` (binary) or `{dose, effect, ci_low, ci_high}`.
Lowest dose is the reference. Need >=2 dose levels per study.

## Rules
- Use real numbers from the user's source. Never invent study data.
- pairwise/proportion/doseresponse need >=2 studies to pool; nma needs >=2 treatments.
- Optional: `"tau2_method"` = `PM` (default) / `DL` / `REML`.
- The report already carries a "verify against source" disclaimer.

## Don't
- Don't `pip install` (pure stdlib Python 3.8+; numpy used only if already present).
- Don't edit `metaforge/` or `run.py`.
