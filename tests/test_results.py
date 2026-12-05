"""Results database, report and API on a small synthetic benchmark table (no datasets needed)."""
import numpy as np
import pandas as pd
import pytest

from ngx import results as R
from ngx.report import build
from ngx.tasks import default_specs, spec_id, spec_slug, specs_by_slug


def bench_table(seed: int = 0) -> pd.DataFrame:
    """Two tasks with different cell types (so columns differ), three methods, one failure."""
    rng = np.random.default_rng(seed)
    rows = []
    for task, types in [("intra:a", ["alpha", "beta"]), ("mixture:b", ["T1", "T2", "T3"])]:
        for method, base in [("good", 0.9), ("ok", 0.7), ("broken", None)]:
            r = {"task": task, "kind": task.split(":")[0], "method": method,
                 "seconds": float(rng.random()), "status": "ok" if base else "error: boom"}
            if base:
                r.update({"P_pcc": base, "P_rmse": 1 - base, "P_ccc": base - 0.01,
                          "P_pcc_sample_mean": base, "P_pcc_meanbaseline": 0.8,
                          "P_rmse_meanbaseline": 0.15})
                for t in types:
                    r[f"P_pcc[{t}]"] = base - 0.1
                    r[f"P_rmse[{t}]"] = 0.05
            rows.append(r)
    return pd.DataFrame(rows)


@pytest.fixture
def db(tmp_path):
    p = tmp_path / "r.sqlite"
    R.load(bench_table(), p, "run1")
    return p


def test_split_metric():
    assert R.split_metric("P_pcc") == ("P_pcc", None)
    assert R.split_metric("P_pcc[T.cells.CD4]") == ("P_pcc", "T.cells.CD4")


def test_roundtrip_overall(db):
    o = R.overall(db)
    assert len(o) == 6
    good = o[(o.task == "intra:a") & (o.method == "good")].iloc[0]
    assert good.P_pcc == pytest.approx(0.9) and good.P_rmse == pytest.approx(0.1)
    broken = o[o.method == "broken"]
    assert broken.status.str.startswith("error").all() and broken.P_pcc.isna().all()


def test_column_order_does_not_matter(tmp_path):
    df = bench_table()
    shuffled = df[list(reversed(df.columns))]
    R.load(df, tmp_path / "a.sqlite", "x")
    R.load(shuffled, tmp_path / "b.sqlite", "x")
    a = R.overall(tmp_path / "a.sqlite").drop(columns="run_id")
    b = R.overall(tmp_path / "b.sqlite").drop(columns="run_id")
    pd.testing.assert_frame_equal(a, b)


def test_reload_replaces_run(db):
    R.load(bench_table(1), db, "run1")
    assert len(R.overall(db, "run1")) == 6
    R.load(bench_table(), db, "run2")
    assert set(R.runs(db).run_id) == {"run1", "run2"}


def test_per_cell_type(db):
    ct = R.per_cell_type(db, "P_pcc")
    assert set(ct.cell_type) == {"alpha", "beta", "T1", "T2", "T3"}
    assert len(ct) == 2 * 5        # two successful methods x five types


def test_leaderboard(db):
    lb = R.leaderboard(db, "P_pcc")
    assert lb.method.tolist()[:2] == ["good", "ok"]
    assert lb.set_index("method").loc["good", "wins"] == 2
    assert lb.set_index("method").loc["broken", "failures"] == 2
    # lower-is-better metrics rank the other way round
    assert R.leaderboard(db, "P_rmse").method.iloc[0] == "good"


def test_baseline_gap(db):
    g = R.baseline_gap(db)
    assert (g.best_method == "good").all()
    assert g.rmse_vs_baseline.tolist() == pytest.approx([0.1 / 0.15] * 2)
    assert g.pooled_pcc_beats_baseline.all()
    assert g.type_pcc_mean.tolist() == pytest.approx([0.8, 0.8])


def test_report(db, tmp_path):
    out = build(db, tmp_path / "report.html")
    text = out.read_text()
    assert text.startswith("<!DOCTYPE html>") and "Leaderboard" in text and "run1" in text


def test_task_slugs_unique_and_safe():
    for quick in (False, True):
        slugs = specs_by_slug(quick)
        assert len(slugs) == len(default_specs(quick))
        assert all(s.replace("_", "").isalnum() for s in slugs)
    assert spec_slug({"kind": "inter", "ref_ds": "baron", "bulk_ds": "muraro"}) == "inter_baron_muraro"
    assert spec_id({"kind": "wholeblood", "ref": "lm22"}) == "wholeblood:lm22"


def test_api(db, monkeypatch):
    from fastapi.testclient import TestClient

    from api.app import app
    monkeypatch.setenv("NGX_RESULTS_DB", str(db))
    c = TestClient(app)
    assert c.get("/health").json()["db_exists"] is True
    assert [r["run_id"] for r in c.get("/runs").json()] == ["run1"]
    res = c.get("/results", params={"method": "broken"}).json()
    assert len(res) == 2 and res[0]["P_pcc"] is None
    assert c.get("/leaderboard").json()[0]["method"] == "good"
    assert c.get("/results", params={"run_id": "nope"}).status_code == 404
    assert c.get("/leaderboard", params={"metric": "bogus"}).status_code == 422
    assert "Leaderboard" in c.get("/report").text
    monkeypatch.setenv("NGX_RESULTS_DB", str(db.parent / "missing.sqlite"))
    assert c.get("/runs").status_code == 503
