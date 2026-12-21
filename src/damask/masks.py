"""Mask enumeration, anchoring, MSB-first word coding, and strand canonicalisation."""

from __future__ import annotations

import itertools
from typing import Sequence

import numpy as np

from damask.types import (
    ALPHABET_SIZE,
    BASE_CHARS,
    CanonicalMaskMap,
    Mask,
    StrandMode,
)

_CHAR_TO_BASE: dict[str, int] = {ch: idx for idx, ch in enumerate(BASE_CHARS)}
_CHAR_TO_BASE["U"] = 3


def enumerate_masks(max_span: int, orders: Sequence[int]) -> list[Mask]:
    """Enumerate all position masks anchored at 0 with span <= max_span."""
    if max_span < 2:
        raise ValueError(f"max_span must be >= 2, got {max_span}")
    masks: list[Mask] = []
    for r in orders:
        if r < 2:
            raise ValueError(f"Mask order must be >= 2, got {r}")
        if r > max_span:
            continue
        for tail in itertools.combinations(range(1, max_span), r - 1):
            masks.append(Mask((0,) + tail))
    return masks


def palindromic_sym_df(order: int) -> int:
    """Dimension d_+(r) of the tau-symmetric subspace of col(C^{\\otimes r}).

    Under double-strand counting on a palindromic mask (S == mirror(S)), the
    reverse-complement involution splits col(B) into V_- (zero variance) and V_+
    (eigenvalue 2), so T1 satisfies G^2 -> 2 * chi^2_{d_+(r)}:
        r even: (3^r + 3^(r/2)) / 2      (r=2 -> 6,  r=4 -> 45)
        r odd:  (3^r - 3^((r-1)/2)) / 2  (r=3 -> 12, r=5 -> 117)
    """
    if order < 2:
        raise ValueError(f"order must be >= 2, got {order}")
    if order % 2 == 0:
        return (3 ** order + 3 ** (order // 2)) // 2
    return (3 ** order - 3 ** ((order - 1) // 2)) // 2


def word_code_to_tuple(code: int, order: int) -> tuple[int, ...]:
    """Decode MSB-first C-order word code into base tuple (a_0, ..., a_{r-1})."""
    if order < 1:
        raise ValueError(f"order must be >= 1, got {order}")
    n_words = ALPHABET_SIZE ** order
    if not (0 <= code < n_words):
        raise ValueError(f"word code {code} out of range [0, {n_words})")
    return tuple((code >> (2 * (order - 1 - j))) & 0b11 for j in range(order))


def tuple_to_word_code(word: Sequence[int]) -> int:
    """Encode base tuple (a_0, ..., a_{r-1}) into MSB-first C-order word code."""
    code = 0
    for b in word:
        if not (0 <= b < ALPHABET_SIZE):
            raise ValueError(f"Invalid base code {b}; expected 0..3")
        code = (code << 2) | int(b)
    return code


def word_code_to_str(code: int, order: int) -> str:
    """Format MSB-first word code as uppercase DNA string (e.g. 'ACGT')."""
    return "".join(BASE_CHARS[b] for b in word_code_to_tuple(code, order))


def str_to_word_code(s: str) -> int:
    """Parse DNA/RNA string (uppercase/lowercase, U->T) into MSB-first word code."""
    code = 0
    for ch in s.upper():
        if ch not in _CHAR_TO_BASE:
            raise ValueError(f"Invalid nucleotide character {ch!r} in {s!r}")
        code = (code << 2) | _CHAR_TO_BASE[ch]
    return code


def format_sparse_word(mask: Mask, word_code: int) -> str:
    """Format (mask, word_code) as e.g. 'A..C.GT'."""
    chars = ["."] * mask.span
    word = word_code_to_tuple(word_code, mask.order)
    for pos, b in zip(mask.positions, word):
        chars[pos] = BASE_CHARS[b]
    return "".join(chars)


def build_rc_word_perm(order: int) -> np.ndarray:
    """Build exact reverse-complement involution array rc_perm[code] = rc(code)."""
    if order < 1:
        raise ValueError(f"order must be >= 1, got {order}")
    n_words = ALPHABET_SIZE ** order
    dtype = np.uint16 if order <= 8 else np.uint32
    codes = np.arange(n_words, dtype=np.uint64)
    rc = np.zeros(n_words, dtype=np.uint64)
    for j in range(order):
        base = (codes >> (2 * (order - 1 - j))) & 0b11
        rc_base = 3 - base
        # Position j maps to reversed position (order - 1 - j), i.e. LSB shift 2 * j
        rc |= rc_base << (2 * j)
    return rc.astype(dtype)


def build_canonical_mask_map(
    max_span: int,
    order: int,
    strand_mode: StrandMode = "both",
) -> CanonicalMaskMap:
    """Build canonical mask & conjugate-orbit map for a given (max_span, order)."""
    if strand_mode not in ("single", "both"):
        raise ValueError(f"Invalid strand_mode: {strand_mode}")
    all_masks = tuple(enumerate_masks(max_span, (order,)))

    pos_to_canon_idx: dict[tuple[int, ...], int] = {}
    canonical_list: list[Mask] = []
    mask_to_canon = np.empty(len(all_masks), dtype=np.int32)
    mask_is_mirrored = np.zeros(len(all_masks), dtype=bool)

    for idx, mask in enumerate(all_masks):
        if strand_mode == "single":
            c_idx = len(canonical_list)
            canonical_list.append(mask)
            pos_to_canon_idx[mask.positions] = c_idx
            mask_to_canon[idx] = c_idx
            mask_is_mirrored[idx] = False
        else:
            mir = mask.mirror()
            canon_pos = min(mask.positions, mir.positions)
            if canon_pos not in pos_to_canon_idx:
                pos_to_canon_idx[canon_pos] = len(canonical_list)
                canonical_list.append(Mask(canon_pos))
            mask_to_canon[idx] = pos_to_canon_idx[canon_pos]
            mask_is_mirrored[idx] = mask.positions != canon_pos

    canonical_masks = tuple(canonical_list)
    mask_is_palindromic = np.array([m.is_palindromic for m in canonical_masks], dtype=bool)

    rc_perm = build_rc_word_perm(order)
    n_words = ALPHABET_SIZE ** order
    dtype = np.uint16 if order <= 8 else np.uint32
    codes = np.arange(n_words, dtype=dtype)
    is_self_conj = rc_perm == codes

    # Canonical word orbits under reverse complement (always computed for palindromic masks)
    rep = np.minimum(codes, rc_perm)
    canon_words = np.unique(rep).astype(dtype)
    word_to_orbit = np.searchsorted(canon_words, rep).astype(dtype)
    orbit_sizes = np.where(is_self_conj[canon_words], 1, 2).astype(np.uint8)

    return CanonicalMaskMap(
        max_span=max_span,
        order=order,
        strand_mode=strand_mode,
        all_masks=all_masks,
        canonical_masks=canonical_masks,
        mask_to_canonical_idx=mask_to_canon,
        mask_is_mirrored=mask_is_mirrored,
        mask_is_palindromic=mask_is_palindromic,
        rc_word_perm=rc_perm,
        canonical_word_indices=canon_words,
        word_to_orbit_id=word_to_orbit,
        orbit_sizes=orbit_sizes,
        is_self_conjugate=is_self_conj,
        palindromic_sym_df=palindromic_sym_df(order),
    )


def family_size(
    max_span: int,
    orders: Sequence[int],
    strand_mode: StrandMode = "single",
) -> int:
    """Count total unique sparse-word hypotheses across ``orders`` up to ``max_span``.

    - ``strand_mode='single'``: sum_r C(w - 1, r - 1) * 4^r
      (matches Proposal §6: (12, 5) -> 383,856; (13, 5) -> 567,616).
    - ``strand_mode='both'``: asymmetric canonical masks carry 4^r hypotheses,
      palindromic canonical masks carry (4^r + 4^(r/2)) / 2 (even r) or 4^r / 2 (odd r).
    """
    total = 0
    for r in orders:
        cmap = build_canonical_mask_map(max_span, r, strand_mode=strand_mode)
        if strand_mode == "single":
            total += len(cmap.canonical_masks) * cmap.n_words_per_mask
        else:
            n_pal = int(cmap.mask_is_palindromic.sum())
            n_asym = len(cmap.canonical_masks) - n_pal
            total += n_asym * cmap.n_words_per_mask + n_pal * cmap.n_orbits_per_palindromic_mask
    return total
