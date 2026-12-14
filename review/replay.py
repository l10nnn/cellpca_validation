"""Fresh Linux run. Never join fresh loadings to archived R fits by seed alone."""
from hashlib import sha256
from pathlib import Path
import numpy as np
import pandas as pd
import robustcov
from robpy.outliers import DDC
from robpy.univariate.onestep_m import OneStepWrapping
from cellpca_adapters import get_adapter, largest_principal_angle as angle
from cellpca_adapters.scenarios import generate_with_mask

OUT = Path(__file__).resolve().parents[1] / "results"


class Traced(robustcov.CellPCA):
    use_wrap = False

    def _initialize(self, X, observed):
        start = X
        if self.use_wrap:
            frame = pd.DataFrame(X.copy())
            ddc = DDC(scale_estimator=OneStepWrapping()).fit(frame)
            start = ddc.impute(frame, impute_outliers=True).to_numpy()
        center, loadings, scores = super()._initialize(start, observed)
        self.initial = loadings.copy()
        return center, loadings, scores


def digest(a):
    return sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def main():
    rows, paired = [], []
    for p in (20, 200):
        for gamma in (0, 2, 4, 6):
            for seed in range(1000, 1025):
                X, U, _, mask = generate_with_mask(p, gamma, seed)
                keys = dict(p=p, gamma=gamma, seed=seed)
                model = Traced(n_components=2).fit(X.copy())
                V = model.components_.T
                W = get_adapter("pca")(X)
                rows.append(dict(**keys, X_hash=digest(X), U_hash=digest(U),
                                 mask_hash=digest(mask & (gamma > 0)),
                                 pca=angle(W, U), cellpca=angle(V, U),
                                 pca_hash=digest(W), cellpca_hash=digest(V)))
                if p == 20 and gamma == 6:
                    other = Traced(n_components=2)
                    other.use_wrap = True
                    other.fit(X.copy())
                    for label, fit in [('default', model), ('wrap_start', other)]:
                        paired.append(dict(**keys, start=label, initial=angle(fit.initial, U),
                                           final=angle(fit.components_.T, U),
                                           converged=fit.converged_, iterations=fit.n_iter_,
                                           objective_last=fit.objective_history_[-1]))
                    if seed == 1000:
                        np.savez_compressed(OUT / "control_p20_g6_s1000.npz", X=X, U=U,
                                            mask=mask, pca=W, cellpca=V, wrap=other.components_.T)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "replay.csv", index=False)
    pairs = pd.DataFrame(paired)
    pairs.to_csv(OUT / "initialization.csv", index=False)
    print(df.groupby(["p","gamma"])[["pca","cellpca"]].median())
    print(pairs.groupby("start")[["initial","final","converged"]].median())


if __name__ == "__main__":
    main()
