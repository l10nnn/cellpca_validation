"""CellPCA adapter with a deferred dependency."""
import numpy as np


def cellpca_robustcov(X, q=2):
    import robustcov as rc
    C = np.asarray(rc.CellPCA(n_components=q).fit(X).components_)
    p = X.shape[1]
    return (C.T if C.shape[1] == p else C)[:, :q]  # same orientation handling as setting_check.py
