import json

from flint import fmpq

from hydroff import compute
from hydroff.config import build_jobs, load_config, run_config, run_file

CONFIG = """
[parameters]
rho = 1.31          # a TOML float, read as the exact decimal 131/100
q = ["0.66", 15]

[accuracy]
digits = 12

[run]
targets = ["form_factor_aligned", "radial_integral", "form_factor_general"]
include_exact = true

[[transition]]
initial = [2, 1, 0]
final = [2, 1, 0]

[[sweep]]
initial = [3, 2, 1]
n2 = [1, 3]
m2 = "aligned"
"""


def test_config_matches_api_and_keeps_decimals_exact(tmp_path):
    path = tmp_path / "run.toml"
    path.write_text(CONFIG)
    cfg = load_config(path)
    jobs, duplicates = build_jobs(cfg)
    assert duplicates == 0
    assert {j["rho"] for j in jobs} == {"1.31"}
    # sweep: n2 = 1..3, all l2, m2 = m1 = 1 where allowed -> (2,1,1), (3,1,1), (3,2,1)
    assert len(jobs) == 2 * (1 + 3)

    out = run_file(path, tmp_path / "out.json")
    report = json.loads(out.read_text())
    assert report["settings"]["digits"] == 12
    for entry in report["results"]:
        assert entry["rho"] == "131/100"
        api = compute(tuple(entry["initial"].values()), tuple(entry["final"].values()),
                      "1.31", entry["q"], ("form_factor_aligned",), 12)
        assert entry["form_factor_aligned"]["real"] == api.form_factor_aligned.real
        assert entry["form_factor_aligned"]["imag"] == api.form_factor_aligned.imag
        assert entry["form_factor_aligned"]["error_bound_kind"] == "rigorous"
        assert "exact" in entry["form_factor_aligned"]


MINIMAL = """
[parameters]
rho = "1.31"
q = "2"

[[transition]]
initial = [3, 2, 1]
final = [2, 1, 1]
"""


def test_defaults_without_accuracy_or_run_sections(tmp_path):
    """Every [accuracy] and [run] item has a default; the default target is the aligned F only."""
    path = tmp_path / "minimal.toml"
    path.write_text(MINIMAL)
    out = run_file(path)
    assert out == tmp_path / "minimal.json"
    raw = out.read_bytes()
    assert b"\r" not in raw  # LF on every operating system
    report = json.loads(raw)
    assert report["settings"] == {"targets": ["form_factor_aligned"], "digits": 10, "abs_floor": "0",
                                  "workers": 1, "flint_threads": 1, "hypergeometric_cache": 4096,
                                  "include_exact": False,
                                  "radial_powers": []}
    entry = report["results"][0]
    for name in ("form_factor_general", "normalization", "radial_integral", "gradient"):
        assert name not in entry
    api = compute((3, 2, 1), (2, 1, 1), "1.31", "2")
    assert entry["form_factor_aligned"]["imag"] == api.form_factor_aligned.imag
    assert api.form_factor_general is None and api.normalization is None


def test_parallel_workers_match_serial(tmp_path):
    path = tmp_path / "run.toml"
    path.write_text(CONFIG)
    cfg = load_config(path)
    serial = run_config(cfg, workers=1)["results"]
    parallel = run_config(cfg, workers=2)["results"]
    strip = lambda rs: [{k: v for k, v in r.items() if k != "seconds"} for r in rs]  # noqa: E731
    assert strip(serial) == strip(parallel)


def test_exact_round_trip_from_json(tmp_path):
    path = tmp_path / "run.toml"
    path.write_text(CONFIG)
    report = run_config(load_config(path))
    entry = report["results"][0]
    exact = entry["form_factor_aligned"]["exact"]
    res = compute((2, 1, 0), (2, 1, 0), "1.31", entry["q"], ("form_factor_aligned",))
    ref = res.exact.form_factor_aligned
    assert exact["i_power"] == ref.ipow and exact["rho"] == "131/100"
    assert [(t["sqrt"], fmpq(*map(int, (t["coefficient"] + "/1").split("/")[:2]))) for t in exact["terms"]] \
        == list(ref.terms)


def test_hypergeometric_cache_option(tmp_path):
    """[run] hypergeometric_cache sets the cache limit for the run, in workers too; it is
    recorded, results do not depend on it, and the caller's limit is restored afterwards."""
    import pytest

    from hydroff import radial
    from hydroff.config import _init_worker

    path = tmp_path / "run.toml"
    path.write_text(CONFIG)
    strip = lambda rs: [{k: v for k, v in r.items() if k != "seconds"} for r in rs]  # noqa: E731
    default = run_config(load_config(path))
    assert default["settings"]["hypergeometric_cache"] == 4096

    path.write_text(CONFIG.replace("include_exact = true", "include_exact = true\nhypergeometric_cache = 0"))
    cfg = load_config(path)
    for workers in (1, 2):
        report = run_config(cfg, workers=workers)
        assert report["settings"]["hypergeometric_cache"] == 0
        assert strip(report["results"]) == strip(default["results"])
        assert radial.hypergeometric_cache_limit() == 4096

    try:
        _init_worker(1, 7)  # what each worker process runs first
        assert radial.hypergeometric_cache_limit() == 7
    finally:
        radial.set_hypergeometric_cache_limit(radial.DEFAULT_HYPERGEOMETRIC_CACHE_LIMIT)

    for bad in ("-1", "1.5", "true", '"8"'):
        path.write_text(CONFIG.replace("include_exact = true", f"include_exact = true\nhypergeometric_cache = {bad}"))
        with pytest.raises(ValueError, match="hypergeometric_cache"):
            run_config(load_config(path))
