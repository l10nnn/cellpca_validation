"""Build a clean, runnable Team4_Code.zip archive for Moodle submission.

Strictly excludes:
  - .git/, .venv/, __pycache__/, *.pyc, .pytest_cache/, .coverage
  - vendor/ (unlicensed third-party code: pcp_dfm.py and authors' cellPCA_code.R)
  - data/ (large raw datasets; r_bridge/export_real_data.py downloads them on demand)
  - results/.r_*_cache/, results/.py_*_cache/, results/log_*.txt
  - pkg/dist/, pkg/build/, pkg/src/*.egg-info/
  - report/, slides/, submission/, HDDA_audit_RU.pdf, draft FINAL_REPORT_*.md
"""
from __future__ import annotations

import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT_ZIP = ROOT / "submission" / "Team4_Code.zip"

# Explicit top-level files to include
TOP_FILES = [
    "README.md",
    "requirements.txt",
    "VERSIONS.md",
    "REVIEW.md",
    "metrics.py",
    "run_experiment.py",
    "summarize.py",
    "check_equivalence.py",
    "make_figure.py",
    "build_applicability_map.py",
]

# Explicit subdirectories to walk
TOP_DIRS = [
    "pkg",
    "examples",
    "adapters",
    "scenarios",
    "r_bridge",
    "review",
    "results",
]

SKIP_DIR_NAMES = {
    "__pycache__",
    ".pytest_cache",
    ".git",
    ".venv",
    "dist",
    "build",
    ".r_ddc_cache",
    ".r_loadings_cache",
    ".r_macropca_scale_cache",
    ".r_real_cache",
    ".py_loadings_cache",
    ".py_real_cache",
}


def should_include(rel: Path) -> bool:
    for part in rel.parts:
        if part in SKIP_DIR_NAMES or part.endswith(".egg-info"):
            return False
    name = rel.name
    if name.endswith((".pyc", ".pyo", ".zip")) or name.startswith("~$"):
        return False
    if rel.parts[0] == "results" and name.startswith("log_") and name.endswith(".txt"):
        return False
    return True


def main() -> None:
    OUT_ZIP.parent.mkdir(parents=True, exist_ok=True)
    if OUT_ZIP.exists():
        OUT_ZIP.unlink()

    files: list[Path] = []
    for f in TOP_FILES:
        p = ROOT / f
        if p.exists():
            files.append(p)
        else:
            raise FileNotFoundError(f"Expected top-level file missing: {p}")

    for d in TOP_DIRS:
        base = ROOT / d
        if not base.exists():
            raise FileNotFoundError(f"Expected directory missing: {base}")
        for p in sorted(base.rglob("*")):
            if p.is_file():
                rel = p.relative_to(ROOT)
                if should_include(rel):
                    files.append(p)

    with zipfile.ZipFile(OUT_ZIP, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as zf:
        for p in files:
            arcname = Path("Team4_Code") / p.relative_to(ROOT)
            zf.write(p, arcname.as_posix())

    size_mb = OUT_ZIP.stat().st_size / (1024 * 1024)
    print(f"Built {OUT_ZIP} ({len(files)} files, {size_mb:.2f} MiB)")
    for p in files:
        print("  ", p.relative_to(ROOT).as_posix())


if __name__ == "__main__":
    main()
