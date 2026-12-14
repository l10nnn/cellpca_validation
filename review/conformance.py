"""Audit archived comparisons. R-R here means two algorithms on the same input."""
from pathlib import Path
import numpy as np
import pandas as pd
from adapters import SHORT
from r_bridge.compare_py_vs_r import R_METHODS

RES = Path(__file__).resolve().parents[1] / "results"
CP, MP = R_METHODS["cellpca"], R_METHODS["macropca"]
KEY = ["p", "gamma", "r_method", "python_method"]


def evaluate(raw, summary):
    data = raw.set_index(KEY + ["seed"]).sort_index()
    if not data.index.is_unique:
        raise ValueError("Duplicate comparison")
    expected = {(p,g,r,m) for p in (20,200) for g in (0,2,4,6)
                for r in (CP, MP) for m in [*SHORT.values(), MP] if m != MP or r == CP}
    grouped = data.groupby(level=KEY)
    if set(grouped.groups) != expected or not all(
        set(frame.index.get_level_values("seed")) == set(range(1000,1025))
        for _, frame in grouped
    ):
        raise ValueError("Incomplete comparison grid")
    angles = data[["angle_py_vs_U", "angle_r_vs_U", "angle_py_vs_r"]]
    if not (angles.ge(0) & angles.le(90)).all().all():
        raise ValueError("Invalid angle")
    np.testing.assert_allclose(data.angle_py_vs_U - data.angle_r_vs_U, data.diff_vs_U, atol=1e-10)
    actual = grouped.agg(
        med_py_vs_U=("angle_py_vs_U","median"), med_r_vs_U=("angle_r_vs_U","median"),
        med_py_vs_r=("angle_py_vs_r","median"), q25_py_vs_r=("angle_py_vs_r",lambda s:s.quantile(.25)),
        q75_py_vs_r=("angle_py_vs_r",lambda s:s.quantile(.75)), max_py_vs_r=("angle_py_vs_r","max"),
        pass_5deg=("angle_py_vs_r",lambda s:(s<=5).mean()),
        pass_10deg=("angle_py_vs_r",lambda s:(s<=10).mean()),
        med_seconds=("py_seconds","median"), n_runs=("angle_py_vs_r","size"))
    pd.testing.assert_frame_equal(actual.round(3), summary.set_index(KEY).sort_index(),
                                  check_dtype=False, atol=1e-10, rtol=0)
    limits = grouped.angle_py_vs_r.quantile(.95).xs((CP,MP),level=KEY[2:]).clip(lower=1)
    result = actual.xs(CP, level="r_method").drop(MP, level="python_method")
    result = result[["med_py_vs_U","med_py_vs_r","n_runs"]].join(limits.rename("rr_limit_deg"))
    result["agrees"] = result.med_py_vs_r <= result.rr_limit_deg
    return result.reset_index()


if __name__ == "__main__":
    result = evaluate(pd.read_csv(RES/"py_vs_r_angles_raw.csv"), pd.read_csv(RES/"py_vs_r_summary.csv"))
    result.to_csv(RES/"conformance.csv", index=False)
    print(result.groupby("python_method").agrees.sum())
