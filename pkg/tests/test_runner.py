"""Tests for benchmark runner utilities (including error recording and pairwise reference comparison)."""
import numpy as np

from cellpca_adapters import (
    BasePCAAdapter,
    CellPCARobustcovAdapter,
    PCAAdapter,
    ROBPCAAdapter,
    evaluate_on_dataset,
    run_synthetic_grid,
)
from cellpca_adapters.scenarios import generate_with_mask


class _FailingAdapter(BasePCAAdapter):
    name = "AlwaysFail"
    short_name = "fail"

    def _fit_impl(self, X, q):
        raise RuntimeError("boom")


def test_evaluate_on_dataset_records_errors_and_reference():
    X, U, _, mask = generate_with_mask(p=20, gamma=4.0, seed=1000, n=60)
    df = evaluate_on_dataset(
        X,
        adapters=[PCAAdapter(), CellPCARobustcovAdapter(), _FailingAdapter()],
        q=2,
        true_subspace=U,
        true_flags=mask,
        reference_adapter=CellPCARobustcovAdapter(),
        dataset_name="synth_test",
    )
    assert len(df) == 3
    ok_rows = df[df.status == "ok"]
    err_rows = df[df.status != "ok"]
    assert len(ok_rows) == 2
    assert len(err_rows) == 1
    assert "RuntimeError: boom" in err_rows.iloc[0]["status"]
    # Self-comparison against reference should be ~0 deg and F1 == 1.0
    cp_row = df[df.method == "CellPCA (robustcov)"].iloc[0]
    assert cp_row["angle_vs_ref"] < 1e-4
    assert np.isclose(cp_row["f1_vs_ref"], 1.0)
    assert 0.0 <= cp_row["f1_vs_truth"] <= 1.0


def test_run_synthetic_grid():
    df = run_synthetic_grid(
        adapters=[PCAAdapter(), ROBPCAAdapter()],
        ps=(20,),
        gammas=(0.0, 2.0),
        n_seeds=2,
        n=60,
        reference_adapter=PCAAdapter(),
    )
    assert len(df) == 8  # 2 adapters * 1 p * 2 gammas * 2 seeds
    assert (df.status == "ok").all()
    assert set(df.columns) >= {"p", "gamma", "seed", "angle_vs_truth", "angle_vs_ref"}

    empty = run_synthetic_grid(adapters=[PCAAdapter()], ps=(), gammas=(), n_seeds=0)
    assert empty.empty
