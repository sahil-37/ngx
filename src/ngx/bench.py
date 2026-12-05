"""Plain benchmark: every method on every task (no stressors). `ngx bench bulk`."""
from __future__ import annotations

import time
import warnings

import pandas as pd

from ngx import tasks as T
from ngx.core.metrics import evaluate_C, evaluate_P
from ngx.deconv.registry import deconvolve

DEFAULT_METHODS = ["ols", "nnls", "ridge", "nusvr", "trimmed_nnls", "wnnls", "music_lite",
                   "dssc3", "dssc2", "nmf"]


def run_bulk(specs: list[dict], methods: list[str] = DEFAULT_METHODS, marker_mode: str = "de",
             max_samples: int | None = None, log=print) -> pd.DataFrame:
    rows = []
    for spec in specs:
        task = T.build(spec)
        X = task.X if not max_samples else task.X.iloc[:, :max_samples]
        markers = task.marker_genes(marker_mode)
        for m in methods:
            t0 = time.time()
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    res = deconvolve(m, X, task.ref, markers=markers)
                Pt, Pe = task.evaluate_frame(res.P)
                met = evaluate_P(Pt, Pe)
                if res.C is not None and task.C_true is not None:
                    met.update(evaluate_C(task.C_true, res.C))
                status = "ok"
            except Exception as e:      # keep the benchmark going; record the failure
                met, status = {}, f"error: {e!r}"
            sec = time.time() - t0
            rows.append({"task": task.name, "kind": task.meta.get("kind"), "method": m,
                         "seconds": sec, "status": status, **met})
            log(f"{task.name:32s} {m:13s} P_pcc={met.get('P_pcc', float('nan')):.3f} "
                f"rmse={met.get('P_rmse', float('nan')):.3f} ({sec:.1f}s) {status if status != 'ok' else ''}")
    return pd.DataFrame(rows)
