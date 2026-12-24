"""Damask: lattice-residual statistical tests for sparse (gapped) k-mers."""

from __future__ import annotations

from typing import Any

from damask import (
    calibration,
    contrasts,
    counting,
    decomposition,
    fibre,
    io,
    ipf,
    masks,
    multiplicity,
    pipeline,
    priors,
    regions,
    signature,
    stats,
    surrogates,
    synth,
    types,
)
from damask.masks import (
    build_canonical_mask_map,
    build_rc_word_perm,
    enumerate_masks,
    family_size,
    format_sparse_word,
    palindromic_sym_df,
    str_to_word_code,
    tuple_to_word_code,
    word_code_to_str,
    word_code_to_tuple,
)
from damask.pipeline import explore, scan_background, scan_contrast, scan_trend, scan_within_sequence
from damask.regions import WindowRecord, WindowsResult, windows_from_annotation
from damask.signature import (
    FrozenSignature,
    ProjectionResult,
    ReproducibilityResult,
    build_signature,
    load_signature,
    project_signature,
    project_signatures,
    reproducibility_cosine,
    save_signature,
)
from damask.types import (
    ALPHABET_SIZE,
    BASE_A,
    BASE_C,
    BASE_CHARS,
    BASE_G,
    BASE_INVALID,
    BASE_T,
    BlockCountTables,
    CanonicalMaskMap,
    ContrastResult,
    ContrastScanTable,
    Corpus,
    DecompositionConfig,
    DiffuseSubtype,
    GeometryFamilySummary,
    IPFResult,
    Mask,
    MaskCountTable,
    MaskDecompositionCard,
    MaskTestResult,
    MaxTAccumulator,
    MultiplicitySummary,
    NullSpaceFisher,
    PostPeelState,
    RegimeLabel,
    ScanConfig,
    WordScanTable,
    WordTestResult,
)

try:
    from damask import _core as _core  # type: ignore[attr-defined]
except ImportError:  # pragma: no cover - pure-Python fallback before build.sh
    _core = None

__version__ = "0.1.0"


def core_available() -> bool:
    """Return True if the compiled C++20/OpenMP extension ``damask._core`` is loaded."""
    return _core is not None


def core_info() -> dict[str, Any]:
    """Return CPU ISA / OpenMP metadata for ``damask._core``."""
    if _core is None:
        return {
            "openmp": False,
            "max_threads": 1,
            "bmi2": False,
            "avx2": False,
            "avx512f": False,
            "version": __version__,
        }
    return dict(_core.core_info())


__all__ = [
    "__version__",
    "ALPHABET_SIZE",
    "BASE_A",
    "BASE_C",
    "BASE_G",
    "BASE_T",
    "BASE_INVALID",
    "BASE_CHARS",
    "BlockCountTables",
    "CanonicalMaskMap",
    "ContrastResult",
    "ContrastScanTable",
    "Corpus",
    "DecompositionConfig",
    "DiffuseSubtype",
    "FrozenSignature",
    "GeometryFamilySummary",
    "IPFResult",
    "Mask",
    "MaskCountTable",
    "MaskDecompositionCard",
    "MaskTestResult",
    "MaxTAccumulator",
    "MultiplicitySummary",
    "NullSpaceFisher",
    "PostPeelState",
    "ProjectionResult",
    "RegimeLabel",
    "ReproducibilityResult",
    "ScanConfig",
    "WindowRecord",
    "WindowsResult",
    "WordScanTable",
    "WordTestResult",
    "build_canonical_mask_map",
    "build_rc_word_perm",
    "build_signature",
    "calibration",
    "contrasts",
    "core_available",
    "core_info",
    "counting",
    "decomposition",
    "enumerate_masks",
    "explore",
    "family_size",
    "fibre",
    "format_sparse_word",
    "io",
    "ipf",
    "load_signature",
    "masks",
    "multiplicity",
    "palindromic_sym_df",
    "pipeline",
    "priors",
    "project_signature",
    "project_signatures",
    "regions",
    "reproducibility_cosine",
    "save_signature",
    "scan_background",
    "scan_contrast",
    "scan_trend",
    "scan_within_sequence",
    "signature",
    "stats",
    "str_to_word_code",
    "surrogates",
    "synth",
    "tuple_to_word_code",
    "types",
    "windows_from_annotation",
    "word_code_to_str",
    "word_code_to_tuple",
]
