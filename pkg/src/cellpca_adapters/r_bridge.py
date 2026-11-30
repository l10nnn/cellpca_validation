"""Optional black-box R CLI bridge (Rscript + CSV, strictly no rpy2 and no copied R code)."""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Literal

import numpy as np

from .base import BasePCAAdapter

RMethod = Literal["macropca", "cellpca"]


def _build_r_script(method: RMethod, scale: bool, fast_ddc: bool) -> str:
    """Return a minimal driver R script that invokes installed R packages as a black box."""
    scale_r = "TRUE" if scale else "FALSE"
    fast_r = "TRUE" if fast_ddc else "FALSE"
    if method == "macropca":
        return "\n".join([
            '.libPaths(c(Sys.getenv("RLIB"), .libPaths()))',
            "suppressPackageStartupMessages(library(cellWise))",
            "args <- commandArgs(trailingOnly = TRUE)",
            "X <- as.matrix(read.csv(args[1], header = FALSE, na.strings = 'NaN'))",
            "q <- as.integer(args[2])",
            f"fit <- MacroPCA(X, k = q, MacroPCApars = list(scale = {scale_r}, "
            f"DDCpars = list(fastDDC = {fast_r}, silent = TRUE), silent = TRUE))",
            "V <- fit$loadings[, 1:q, drop = FALSE]",
            "flags <- matrix(0L, nrow = nrow(X), ncol = ncol(X))",
            "if (length(fit$indcells) > 0 && nrow(fit$remX) == nrow(X) && ncol(fit$remX) == ncol(X)) flags[fit$indcells] <- 1L",
            "write.table(V, args[3], sep = ',', row.names = FALSE, col.names = FALSE)",
            "write.table(flags, args[4], sep = ',', row.names = FALSE, col.names = FALSE)",
        ])
    return "\n".join([
        '.libPaths(c(Sys.getenv("RLIB"), .libPaths()))',
        "suppressPackageStartupMessages({ library(cellWise); library(rrcov); library(RobStatTM) })",
        "args <- commandArgs(trailingOnly = TRUE)",
        "source(args[5])",
        "X <- as.matrix(read.csv(args[1], header = FALSE, na.strings = 'NaN'))",
        "q <- as.integer(args[2])",
        "fit <- cellPCA(X, q = q, trace = FALSE)",
        "V <- fit$V[, 1:q, drop = FALSE]",
        "flags <- matrix(0L, nrow = nrow(X), ncol = ncol(X))",
        "if (!is.null(fit$weights_c)) flags[which(!is.na(X) & fit$weights_c < 0.5)] <- 1L",
        "write.table(V, args[3], sep = ',', row.names = FALSE, col.names = FALSE)",
        "write.table(flags, args[4], sep = ',', row.names = FALSE, col.names = FALSE)",
    ])


class RReferenceAdapter(BasePCAAdapter):
    """Black-box R adapter running ``cellWise::MacroPCA`` or user-supplied ``cellPCA_code.R`` via ``Rscript``."""

    supports_nan = True

    def __init__(
        self,
        method: RMethod = "macropca",
        *,
        rscript: str | None = None,
        rlib: str | None = None,
        cellpca_code_path: str | Path | None = None,
        scale: bool = False,
        fast_ddc: bool = False,
        timeout: float = 180.0,
    ) -> None:
        if method not in ("macropca", "cellpca"):
            raise ValueError(f"method must be 'macropca' or 'cellpca', got {method!r}")
        if method == "cellpca" and cellpca_code_path is None:
            raise ValueError("cellpca_code_path is required when method='cellpca' (authors' R code is not bundled)")
        self.method: RMethod = method
        self.rscript = rscript or os.environ.get("RSCRIPT") or shutil.which("Rscript") or "Rscript"
        self.rlib = rlib if rlib is not None else os.environ.get("RLIB", "")
        self.cellpca_code_path = Path(cellpca_code_path) if cellpca_code_path is not None else None
        self.scale = scale
        self.fast_ddc = fast_ddc
        self.timeout = timeout
        self.name = (
            "R cellWise::MacroPCA (reference)"
            if method == "macropca"
            else "R cellPCA, authors' code (reference)"
        )
        self.short_name = f"r_{method}"

    def _fit_impl(
        self, X: np.ndarray, q: int
    ) -> tuple[np.ndarray, np.ndarray | None, dict[str, Any]]:
        if self.method == "cellpca":
            assert self.cellpca_code_path is not None
            if not self.cellpca_code_path.exists():
                raise FileNotFoundError(f"cellPCA R code not found: {self.cellpca_code_path}")

        with tempfile.TemporaryDirectory(prefix="cellpca_rbridge_") as tmp:
            work = Path(tmp)
            in_csv = work / "X.csv"
            out_v = work / "V.csv"
            out_flags = work / "flags.csv"
            driver = work / "driver.R"

            # Save CSV with explicit NaN tokens so R read.csv(..., na.strings='NaN') restores NAs
            np.savetxt(in_csv, X, delimiter=",", fmt="%.17g")
            driver.write_text(_build_r_script(self.method, self.scale, self.fast_ddc), encoding="utf-8")

            cmd = [str(self.rscript), str(driver), str(in_csv), str(q), str(out_v), str(out_flags)]
            if self.method == "cellpca":
                assert self.cellpca_code_path is not None
                local_code = work / "cellPCA_code.R"
                shutil.copy2(self.cellpca_code_path, local_code)
                cmd.append(str(local_code))

            env = {**os.environ}
            if self.rlib:
                env["RLIB"] = self.rlib

            try:
                proc = subprocess.run(
                    cmd, env=env, capture_output=True, text=True, timeout=self.timeout
                )
            except FileNotFoundError as exc:
                raise FileNotFoundError(
                    f"Rscript executable not found ({self.rscript!r}); set rscript= or RSCRIPT env var."
                ) from exc
            except subprocess.TimeoutExpired as exc:
                raise TimeoutError(f"R {self.method} exceeded timeout={self.timeout}s") from exc

            if proc.returncode != 0 or not out_v.exists():
                detail = (proc.stderr or proc.stdout).strip()[-500:]
                raise RuntimeError(f"Rscript ({self.method}) failed (rc={proc.returncode}): {detail}")

            V = np.loadtxt(out_v, delimiter=",", ndmin=2)
            flags = np.loadtxt(out_flags, delimiter=",", ndmin=2) > 0.5 if out_flags.exists() else None
            return V, flags, {"r_method": self.method, "scale": self.scale}
