"""Shared Wilson CI, pass-rule, and JSON helpers for consolidated validation (P4-X10)."""

from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import subprocess
import time
from pathlib import Path
from typing import Any

from scipy import stats as sp_stats

RESULTS_DIR = Path(__file__).resolve().parent / "results"


def current_git_commit() -> str:
    """Return short HEAD SHA for provenance logging in result JSONs (DMK-D13)."""
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=Path(__file__).resolve().parents[1],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
        return out or "unknown"
    except Exception:
        return "unknown"


def current_git_dirty(repo_root: Path | None = None) -> bool | None:
    """Return True if tracked/untracked source, build, or ``sandbox/*.py`` files differ from HEAD.

    Excludes ``sandbox/results/`` and ``sandbox/*.md`` summaries so writing
    results does not mark later drivers dirty. Returns ``None`` if git cannot
    be read (never ``False``).
    """
    root = Path(__file__).resolve().parents[1] if repo_root is None else Path(repo_root)
    try:
        proc = subprocess.run(
            [
                "git",
                "status",
                "--porcelain",
                "--untracked-files=all",
                "--",
                "src",
                "CMakeLists.txt",
                "pyproject.toml",
                "scripts",
                "sandbox",
            ],
            cwd=root,
            capture_output=True,
            text=True,
            check=False,
        )
    except Exception:
        return None
    if proc.returncode != 0:
        return None
    for raw_line in proc.stdout.splitlines():
        if len(raw_line) < 4:
            continue
        path_part = raw_line[3:].strip()
        for rel in (p.strip().strip('"') for p in path_part.split(" -> ")):
            rel_posix = rel.replace("\\", "/")
            if rel_posix in ("CMakeLists.txt", "pyproject.toml"):
                return True
            if rel_posix.startswith("src/") or rel_posix.startswith("scripts/"):
                return True
            if rel_posix.startswith("sandbox/"):
                if rel_posix.startswith("sandbox/results/"):
                    continue
                if rel_posix.endswith(".py"):
                    return True
    return False


def current_kernel_sha256(repo_root: Path | None = None) -> str | None:
    """Return SHA-256 hex digest of the compiled ``damask._core`` extension, or ``None`` (DMK-D15)."""
    target: Path | None = None
    try:
        import damask
        core_mod = getattr(damask, "_core", None)
        core_file = getattr(core_mod, "__file__", None) if core_mod is not None else None
        if core_file:
            p = Path(core_file)
            if p.is_file():
                target = p
    except Exception:
        target = None
    if target is None:
        root = Path(__file__).resolve().parents[1] if repo_root is None else Path(repo_root)
        cands = sorted((root / "src" / "damask").glob("_core*.so"))
        if len(cands) == 1 and cands[0].is_file():
            target = cands[0]
    if target is None:
        return None
    try:
        h = hashlib.sha256()
        with open(target, "rb") as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                h.update(chunk)
        return h.hexdigest()
    except Exception:
        return None


def wilson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact-style Wilson score (1 - alpha) confidence interval for k / n."""
    if n <= 0:
        return (0.0, 1.0)
    z = float(sp_stats.norm.isf(0.5 * alpha))
    p = float(k) / float(n)
    denom = 1.0 + (z * z) / float(n)
    center = (p + (z * z) / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + (z * z) / (4.0 * n)) / float(n))) / denom
    return (max(0.0, center - half), min(1.0, center + half))


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    """Exact Clopper-Pearson (1 - alpha) confidence interval for k / n."""
    if n <= 0:
        return (0.0, 1.0)
    lo = 0.0 if k <= 0 else float(sp_stats.beta.ppf(0.5 * alpha, k, n - k + 1))
    hi = 1.0 if k >= n else float(sp_stats.beta.ppf(1.0 - 0.5 * alpha, k + 1, n - k))
    return (lo, hi)


def rate_record(k: int, n: int, *, nominal: float = 0.05, upper_tol: float = 0.10) -> dict[str, Any]:
    """Single canonical null-rate record and pass rule (P4-X10).

    Passes iff Wilson CI lower bound does not exceed ``nominal`` OR empirical rate
    stays within ``upper_tol`` (default 0.10) for finite-sample FWER checks.
    """
    rate = float(k) / float(n) if n > 0 else 0.0
    lo, hi = wilson_ci(k, n)
    cp_lo, cp_hi = clopper_pearson_ci(k, n)
    passed = bool((lo <= nominal) and (rate <= upper_tol))
    return {
        "k": int(k),
        "n": int(n),
        "fwer": rate,
        "wilson_ci95_low": lo,
        "wilson_ci95_high": hi,
        "cp_ci95_low": cp_lo,
        "cp_ci95_high": cp_hi,
        "nominal": float(nominal),
        "status": "PASS" if passed else "FAIL",
        "passed": passed,
    }


def _sanitize_json(obj: Any) -> Any:
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    return obj


def save_result_json(name: str, payload: dict[str, Any], elapsed_sec: float) -> Path:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = dict(payload)
    out.setdefault("elapsed_sec", float(elapsed_sec))
    out.setdefault("omp_num_threads", os.environ.get("OMP_NUM_THREADS", "unset"))
    out.setdefault("git_commit", current_git_commit())
    out.setdefault("git_dirty", current_git_dirty())
    out.setdefault("kernel_sha256", current_kernel_sha256())
    out.setdefault("platform", platform.platform())
    out.setdefault("timestamp_utc", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    path = RESULTS_DIR / name
    path.write_text(json.dumps(_sanitize_json(out), indent=2, allow_nan=False), encoding="utf-8")
    return path
