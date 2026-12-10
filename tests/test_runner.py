"""`ngx run`: YAML pipeline on user-style files (no local datasets needed)."""
import json

import numpy as np
import pandas as pd
import pytest

from ngx.pipeline.runner import load_config, run_config


@pytest.fixture
def files(tmp_path):
    rng = np.random.default_rng(1)
    genes = [f"g{i}" for i in range(90)]
    C = pd.DataFrame(rng.gamma(2, 5, (90, 3)) * (np.repeat(np.eye(3), 30, axis=0) * 20 + 1),
                     index=genes, columns=["A", "B", "C"])
    P = pd.DataFrame(rng.dirichlet(np.ones(3), 10).T, index=C.columns, columns=[f"s{j}" for j in range(10)])
    X = C @ P
    for name, df in (("bulk", X), ("ref", C), ("truth", P)):
        df.to_csv(tmp_path / f"{name}.tsv", sep="\t")
    cfg = tmp_path / "run.yaml"
    cfg.write_text("""
name: t
input: {bulk: bulk.tsv, reference: ref.tsv, truth: truth.tsv}
markers: all
scaling: none
methods:
  - nnls
  - {method: dssc3, label: dssc3_short, params: {max_iter: 50}}
""")
    return tmp_path, cfg


def test_run_evaluates_and_caches(files):
    tmp, cfg = files
    out = run_config(cfg, tmp / "out", log=lambda *_: None)
    m = pd.read_csv(out / "metrics.tsv", sep="\t").set_index("label")
    assert m.loc["nnls", "P_pcc"] > 0.999
    assert not m.cached.any()
    assert set(pd.read_csv(out / "P_nnls.tsv", sep="\t", index_col=0).index) == {"A", "B", "C"}
    again = run_config(cfg, tmp / "out", log=lambda *_: None)
    assert pd.read_csv(again / "metrics.tsv", sep="\t").cached.all()
    assert json.loads((out / "manifest.json").read_text())["evaluated"] is True


def test_changed_params_invalidate_only_that_method(files):
    tmp, cfg = files
    run_config(cfg, tmp / "out", log=lambda *_: None)
    cfg.write_text(cfg.read_text().replace("max_iter: 50", "max_iter: 60"))
    m = pd.read_csv(run_config(cfg, tmp / "out", log=lambda *_: None) / "metrics.tsv", sep="\t").set_index("label")
    assert bool(m.loc["nnls", "cached"]) and not bool(m.loc["dssc3_short", "cached"])


def test_config_validation(tmp_path):
    bad = tmp_path / "bad.yaml"
    bad.write_text("input: {bulk: x.tsv}\n")
    with pytest.raises(ValueError, match="reference"):
        load_config(bad)
    bad.write_text("input: {task: x}\nmethods: [nope]\n")
    with pytest.raises(ValueError, match="unknown method"):
        load_config(bad)
