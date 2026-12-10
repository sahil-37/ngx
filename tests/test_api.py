"""Interactive API routes (learn, challenges, jobs, upload) without the local datasets."""
import json

import numpy as np
import pandas as pd
import pytest
from fastapi.testclient import TestClient

from ngx import paths


@pytest.fixture
def client(tmp_path, monkeypatch):
    monkeypatch.setattr(paths, "RUNS", tmp_path)
    from api.app import app
    with TestClient(app) as c:
        yield c


def test_learn_mix_recovers_truth_without_challenges(client):
    r = client.post("/learn/mix", json={"proportions": {"T cell": 0.5, "B cell": 0.2, "Monocyte": 0.2,
                                                        "Neutrophil": 0.1}, "noise": 0.0})
    assert r.status_code == 200
    d = r.json()
    for m in ("nnls", "dssc3", "epic_open"):
        for t, v in d["truth"].items():
            assert abs(d["estimates"][m][t] - v) < 0.02, (m, t)
    assert len(d["bulk"]) == 40


def test_learn_missing_type_goes_to_other_in_open_model(client):
    d = client.post("/learn/mix", json={"missing_type": "Neutrophil", "noise": 0.0,
                                        "proportions": {"T cell": 0.3, "B cell": 0.2, "Monocyte": 0.2,
                                                        "Neutrophil": 0.3}}).json()
    assert "Neutrophil" not in d["reference_types"]
    # The open model leaves part (not all) of the missing 30% as 'other' and so inflates the
    # known types less than closed NNLS does.
    other = d["estimates"]["epic_open"].get("other", 0)
    assert 0.05 < other < 0.3
    assert abs(sum(d["estimates"]["nnls"].values()) - 1) < 1e-6
    err = {m: sum(abs(d["estimates"][m][t] - d["truth"][t]) for t in ("T cell", "B cell", "Monocyte"))
           for m in ("nnls", "epic_open")}
    assert err["epic_open"] < err["nnls"]
    assert "30%" in d["explain"]


def _fake_run(root, quick=True):
    """A minimal challenge run on disk, laid out as write_output() writes it."""
    d = root / "challenges" / "r1" / "c9_fake"
    d.mkdir(parents=True)
    rows = [{"dataset": "x", "stressor": "noise", "level": lv, "seed": 0, "arm": arm, "metric": "P_pcc",
             "value": v} for lv in (0.0, 0.5) for arm, v in (("base", 0.9 - lv), ("fix", 0.95 - lv / 2))]
    pd.DataFrame(rows).to_csv(d / "results.tsv", sep="\t", index=False)
    deltas = [{"dataset": "x", "stressor": "noise", "level": lv, "seed": 0, "arm": "fix", "metric": "P_pcc",
               "delta": 0.05 + lv / 2, "lo": 0.01, "hi": 0.3, "higher_is_better": True, "verdict": "helps"}
              for lv in (0.0, 0.5)]
    pd.DataFrame(deltas).to_csv(d / "deltas.tsv", sep="\t", index=False)
    # a stale verdict, as written by older code: the API must recompute it
    (d / "summary.json").write_text(json.dumps({
        "id": "c9_fake", "title": "Fake", "question": "?", "baseline": "base", "primary": ["P_pcc"],
        "sanity": {}, "arms": [], "notes": [], "seconds": 1.0,
        "verdicts": [{"arm": "fix", "metric": "P_pcc", "overall": "hurts"}]}))
    (d / "plots.json").write_text(json.dumps({"curves": {"P_pcc": {"x | noise": {
        "base": {"x": [0.0, 0.5], "y": [0.9, 0.4]}, "fix": {"x": [0.0, 0.5], "y": [0.95, 0.7]}}}},
        "odd": float("nan")}))
    (d.parent / "manifest.json").write_text(json.dumps({"quick": quick, "created": "2026-01-01T00:00:00"}))


def test_challenge_runs_and_detail(client, tmp_path):
    _fake_run(tmp_path)
    runs = client.get("/challenges/runs").json()
    assert runs == [{"run": "r1", "quick": True, "created": "2026-01-01T00:00:00", "complete": False,
                     "challenges": ["c9_fake"]}]
    d = client.get("/challenges/runs/r1/c9_fake").json()
    assert d["summary"]["verdicts"] == [{"arm": "fix", "metric": "P_pcc", "mean_delta": pytest.approx(0.175),
                                         "n_units": 2, "helps": 2, "hurts": 0, "overall": "helps"}]
    assert d["plots"]["odd"] is None                    # NaN is not valid JSON
    assert {m["arm"] for m in d["means"]} == {"base", "fix"}
    assert client.get("/challenges/runs/r1/report").status_code == 404     # still in progress
    assert client.get("/challenges/runs/nope/c9_fake").status_code == 404


def test_challenge_definitions(client):
    defs = client.get("/challenges").json()
    assert [d["key"] for d in defs] == ["c1", "c2", "c3", "c4", "c5", "c6"]


def test_jobs_validate_and_list(client):
    r = client.post("/jobs", json={"kind": "deconvolve", "params": {"task": "no_such_task"}})
    assert r.status_code == 422
    assert client.post("/jobs", json={"kind": "bogus"}).status_code == 422
    assert client.get("/jobs").json() == []
    assert client.get("/jobs/abc").status_code == 404


def test_upload_deconvolve(client):
    rng = np.random.default_rng(0)
    genes = [f"g{i}" for i in range(60)]
    C = pd.DataFrame(rng.gamma(2, 5, (60, 3)) * np.repeat(np.eye(3), 20, axis=0).clip(0.05) * 10,
                     index=genes, columns=["A", "B", "C"])
    P = rng.dirichlet(np.ones(3), 8).T
    X = pd.DataFrame(C.values @ P, index=genes, columns=[f"s{j}" for j in range(8)])
    files = {"bulk": ("bulk.tsv", X.to_csv(sep="\t")), "reference": ("ref.tsv", C.to_csv(sep="\t"))}
    r = client.post("/deconvolve", files=files, data={"methods": "nnls", "scaling": "none", "marker_mode": "all"})
    assert r.status_code == 200, r.text
    est = pd.DataFrame(r.json()["results"]["nnls"]["P"]).T.loc[["A", "B", "C"], X.columns]
    assert np.abs(est.values - P).max() < 0.01
    bad = client.post("/deconvolve", files=files, data={"methods": "nope", "marker_mode": "all"})
    assert bad.status_code == 422


def test_applications_served_from_disk(client, tmp_path):
    lst = client.get("/applications").json()
    assert [a["name"] for a in lst] == ["immune_profile", "high_res_panel", "deconfounded_de", "cohort_scaling"]
    assert not any(a["available"] for a in lst)
    assert client.get("/applications/cohort_scaling").status_code == 404
    assert client.get("/applications/nope").status_code == 404
    (tmp_path / "applications" / "cohort_scaling.json").write_text('{"rows": []}')
    assert client.get("/applications/cohort_scaling").json() == {"rows": []}


def test_dna_served_from_disk(client, tmp_path):
    assert [x["name"] for x in client.get("/dna").json()] == [
        "pooled", "cnv", "mosaic", "real_pooled", "real_cnv", "real_mosaic"]
    assert client.get("/dna/cnv").status_code == 404
    (tmp_path / "dna" / "cnv.json").write_text('{"sensitivity": []}')
    assert client.get("/dna/cnv").json() == {"sensitivity": []}
    r = client.get("/dna/real_cnv")
    assert r.status_code == 404 and "dna-real" in r.text
    (tmp_path / "dna" / "real_cnv.json").write_text('{"events": []}')
    assert client.get("/dna/real_cnv").json() == {"events": []}
    assert client.get("/dna/nope").status_code == 404
