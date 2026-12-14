"""Exploratory Python-only extension, fixed n=100 and q=2."""
from pathlib import Path
import pandas as pd
from cellpca_adapters import get_adapter, largest_principal_angle
from cellpca_adapters.scenarios import generate_with_mask
from review.replay import digest


def main():
    rows = []
    for p in (50, 500, 1000):
        for gamma in (0, 6):
            for seed in range(1000, 1005):
                X, U, _, _ = generate_with_mask(p, gamma, seed)
                for name in (["pca","cellpca","ddc_wrap"] if p == 50 else ["pca","cellpca"]):
                    result = get_adapter(name).fit(X.copy())
                    rows.append(dict(p=p, gamma=gamma, seed=seed, method=name,
                                     X_hash=digest(X), U_hash=digest(U),
                                     angle=largest_principal_angle(result.loadings, U)))
    df = pd.DataFrame(rows)
    df.to_csv(Path(__file__).resolve().parents[1] / "results/reduced_grid.csv", index=False)
    print(df.groupby(["p","gamma","method"]).angle.median())


if __name__ == "__main__":
    main()
