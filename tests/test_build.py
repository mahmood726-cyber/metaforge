"""End-to-end build tests: every example config produces valid HTML with
no Python-None leaks. Run: python -m pytest tests/test_build.py -v
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _build(cfg_name, tmp_path):
    out = tmp_path / (cfg_name + ".html")
    r = subprocess.run(
        [sys.executable, str(ROOT / "run.py"),
         str(ROOT / "configs" / (cfg_name + ".json")), "--out", str(out)],
        capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stderr
    html = out.read_text(encoding="utf-8")
    # No raw Python None / NaN leaks
    for bad in (">None<", "None%", ">nan<", "NaN%", "/None.", "${"):
        assert bad not in html, f"{bad!r} leaked into {cfg_name}"
    assert "<svg" in html
    return html


def test_build_pairwise(tmp_path):
    h = _build("example_pairwise", tmp_path)
    assert "Odds ratio" in h


def test_build_proportion(tmp_path):
    h = _build("example_proportion", tmp_path)
    assert "proportion" in h.lower()


def test_build_nma(tmp_path):
    h = _build("example_nma", tmp_path)
    assert "SUCRA" in h
    assert "DrugC" in h


def test_build_doseresponse(tmp_path):
    h = _build("example_doseresponse", tmp_path)
    assert "Dose-response" in h or "dose-response" in h


def test_unknown_type_rejected(tmp_path):
    cfg = tmp_path / "bad.json"
    cfg.write_text('{"type":"xyz","studies":[]}', encoding="utf-8")
    r = subprocess.run(
        [sys.executable, str(ROOT / "run.py"), str(cfg)],
        capture_output=True, text=True, timeout=60)
    assert r.returncode == 2
    assert "unknown type" in r.stderr


def test_pairwise_missing_studies_rejected(tmp_path):
    cfg = tmp_path / "bad2.json"
    cfg.write_text('{"type":"pairwise","measure":"OR"}', encoding="utf-8")
    r = subprocess.run(
        [sys.executable, str(ROOT / "run.py"), str(cfg)],
        capture_output=True, text=True, timeout=60)
    assert r.returncode == 2


if __name__ == "__main__":
    import tempfile, traceback
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    passed = 0
    for fn in fns:
        try:
            with tempfile.TemporaryDirectory() as td:
                fn(Path(td))
            print(f"  PASS {fn.__name__}"); passed += 1
        except Exception:
            print(f"  FAIL {fn.__name__}"); traceback.print_exc()
    print(f"\n{passed}/{len(fns)} passed")
    sys.exit(0 if passed == len(fns) else 1)
