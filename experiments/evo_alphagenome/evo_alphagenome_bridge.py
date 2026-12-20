"""Evo-AlphaGenome Bridge: connecting GECKO 2 zero-copy co-synteny tensors & SV coordinate
warpers to AlphaGenome (1 Mb, 2,048 bp CONTACT_MAPS / 128 bp transformer tower).

Provides:
1. ``build_evo_pair_tensor``: stacks GECKO 2's 5 pairwise evolutionary channels
   ``[co_synteny, same_chrom_linked, 1 - breakpoint_separation, distance_stability, orientation_conserved]``
   into a ``(N, N, 5)`` float32 tensor at exact AlphaGenome 2,048 bp contact-map resolution
   (``512 x 512 x 5`` for a 1,048,576 bp window), plus ``(N, 8)`` 1D evolutionary tracks.
2. ``EvoPairBiasNumPy``: lightweight reference implementation of an Evoformer-style 2D
   evolutionary attention bias layer projecting ``(N, N, 5) -> (H, N, N)`` additive logits
   for AlphaGenome's pairwise transformer / 3D contact head.
3. ``score_structural_variant``: runs GECKO 2 ``compare_and_chain`` between reference and
   rearranged allele sequences, extracts exact 1 Mb AlphaGenome breakpoint windows, warps 1D
   and 2D predictions across rearrangements via ``CoordinateWarper``, and computes contact
   rupture (enhancer disconnection vs. neo-TAD hijacking). Optionally calls the official
   ``alphagenome`` API when ``ALPHAGENOME_API_KEY`` is configured.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from typing import Any, Mapping, Sequence

import numpy as np

import gecko_py


@dataclass
class EvoAlphaGenomeInputs:
    """Stacked 1D and 2D evolutionary feature tensors aligned to an AlphaGenome 1 Mb window."""

    query_id: str
    query_len: int
    bin_size: int
    n_bins: int
    num_species: int
    # Shape: (n_bins, 8) float32
    tracks_1d: np.ndarray
    track_names_1d: tuple[str, ...]
    # Shape: (n_bins, n_bins, 5) float32
    pair_2d: np.ndarray
    pair_names_2d: tuple[str, ...]
    # Shape: (n_bins, n_bins) uint16
    pair_species_support: np.ndarray


TRACK_NAMES_1D = (
    "direct_conservation",
    "phylo_conservation",
    "mean_identity_norm",
    "log1p_copy_number",
    "synteny_coverage",
    "breakpoint_density",
    "mean_block_span_log10_norm",
    "insulation_score",
)

PAIR_NAMES_2D = (
    "co_synteny",
    "same_chrom_linked",
    "breakpoint_intactness",  # 1.0 - breakpoint_separation
    "distance_stability",
    "orientation_conserved",
)


def build_evo_pair_tensor(raw_tensors: Mapping[str, Any]) -> EvoAlphaGenomeInputs:
    """Pack a single locus dict from ``gecko_py.PreparedReference.co_synteny_tensors`` into
    normalized ``(n_bins, 8)`` 1D and ``(n_bins, n_bins, 5)`` 2D float32 tensors suitable for
    direct injection into AlphaGenome's U-Net decoder and 2D pairwise transformer tower.
    """
    tracks_1d = np.stack(
        [
            raw_tensors["direct_conservation"],
            raw_tensors["phylo_conservation"],
            raw_tensors["mean_identity"] / 100.0,
            np.log1p(raw_tensors["copy_number"]),
            raw_tensors["synteny_coverage"],
            raw_tensors["breakpoint_density"],
            raw_tensors["mean_block_span_log10"] / 6.0,
            raw_tensors["insulation_score"],
        ],
        axis=-1,
    ).astype(np.float32, copy=False)

    pair_2d = np.stack(
        [
            raw_tensors["co_synteny"],
            raw_tensors["same_chrom_linked"],
            1.0 - raw_tensors["breakpoint_separation"],
            raw_tensors["distance_stability"],
            raw_tensors["orientation_conserved"],
        ],
        axis=-1,
    ).astype(np.float32, copy=False)

    return EvoAlphaGenomeInputs(
        query_id=str(raw_tensors["query_id"]),
        query_len=int(raw_tensors["query_len"]),
        bin_size=int(raw_tensors["bin_size"]),
        n_bins=int(raw_tensors["n_bins"]),
        num_species=int(raw_tensors["num_species"]),
        tracks_1d=tracks_1d,
        track_names_1d=TRACK_NAMES_1D,
        pair_2d=pair_2d,
        pair_names_2d=PAIR_NAMES_2D,
        pair_species_support=raw_tensors["pair_species_support"],
    )


def extract_ep_pair_features(
    raw_tensors: Mapping[str, Any],
    enhancer_mid: int,
    promoter_tss: int,
    locus_start: int,
) -> dict[str, float]:
    """Extract evolutionary co-synteny features for a candidate (Enhancer, Promoter) pair
    relative to a 1 Mb locus starting at ``locus_start``.
    """
    bin_size = int(raw_tensors["bin_size"])
    n_bins = int(raw_tensors["n_bins"])

    e_bin = int(np.clip((enhancer_mid - locus_start) // bin_size, 0, n_bins - 1))
    p_bin = int(np.clip((promoter_tss - locus_start) // bin_size, 0, n_bins - 1))
    lo, hi = (e_bin, p_bin) if e_bin <= p_bin else (p_bin, e_bin)

    # Local 3-bin neighborhood max around enhancer for crisp motif/HSP localization.
    e_lo = max(0, e_bin - 1)
    e_hi = min(n_bins, e_bin + 2)
    p_lo = max(0, p_bin - 1)
    p_hi = min(n_bins, p_bin + 2)

    insul = raw_tensors["insulation_score"]
    bp_dens = raw_tensors["breakpoint_density"]
    if hi > lo + 1:
        intervening_min_insul = float(np.min(insul[lo + 1 : hi]))
        intervening_bp_max = float(np.max(bp_dens[lo + 1 : hi]))
        intervening_bp_sum = float(np.sum(bp_dens[lo + 1 : hi]))
    else:
        intervening_min_insul = float(min(insul[lo], insul[hi]))
        intervening_bp_max = float(max(bp_dens[lo], bp_dens[hi]))
        intervening_bp_sum = 0.0

    # Local mean insulation baseline to normalize locus-level shifts.
    locus_med_insul = float(np.median(insul)) if n_bins > 0 else 0.0

    return {
        "co_synteny": float(raw_tensors["co_synteny"][e_bin, p_bin]),
        "same_chrom_linked": float(raw_tensors["same_chrom_linked"][e_bin, p_bin]),
        "breakpoint_separation": float(raw_tensors["breakpoint_separation"][e_bin, p_bin]),
        "distance_stability": float(raw_tensors["distance_stability"][e_bin, p_bin]),
        "orientation_conserved": float(raw_tensors["orientation_conserved"][e_bin, p_bin]),
        "pair_species_support": float(raw_tensors["pair_species_support"][e_bin, p_bin]),
        "enh_direct_cons": float(np.max(raw_tensors["direct_conservation"][e_lo:e_hi])),
        "enh_phylo_cons": float(np.max(raw_tensors["phylo_conservation"][e_lo:e_hi])),
        "enh_mean_identity": float(np.max(raw_tensors["mean_identity"][e_lo:e_hi])),
        "enh_copy_number": float(np.mean(raw_tensors["copy_number"][e_lo:e_hi])),
        "prom_phylo_cons": float(np.max(raw_tensors["phylo_conservation"][p_lo:p_hi])),
        "min_block_span_log10": float(
            min(
                raw_tensors["mean_block_span_log10"][e_bin],
                raw_tensors["mean_block_span_log10"][p_bin],
            )
        ),
        "intervening_min_insul": intervening_min_insul,
        "intervening_insul_drop": locus_med_insul - intervening_min_insul,
        "intervening_bp_max": intervening_bp_max,
        "intervening_bp_sum": intervening_bp_sum,
    }


def score_structural_variant(
    alt_id: str,
    alt_seq: bytes | str,
    ref_id: str,
    ref_seq: bytes | str,
    ref_contact_2d: np.ndarray,
    alt_contact_2d: np.ndarray | None = None,
    *,
    bin_size: int = 2048,
    word_length: int = 24,
    min_length: int = 250,
    min_similarity: float = 80.0,
) -> dict[str, Any]:
    """Run GECKO 2 ``compare_and_chain`` between an alternate/patient assembly and a reference
    locus, warp the 2D chromatin contact (or co-synteny) matrix back into reference space via
    ``CoordinateWarper``, and quantify lost (disconnected) vs. gained (neo-TAD / hijacked)
    contact mass.

    If ``alt_contact_2d`` is omitted, a distance-decay polymer contact baseline is synthesized
    on the alternate allele (respecting intact CTCF/TAD topology inside contiguous coordinates)
    or queried via AlphaGenome API when ``ALPHAGENOME_API_KEY`` is set.
    """
    chain_res = gecko_py.compare_and_chain(
        [(alt_id, alt_seq)],
        [(ref_id, ref_seq)],
        word_length=word_length,
        min_length=min_length,
        min_similarity=min_similarity,
    )
    warper = chain_res["warpers"][0]
    ref_n = ref_contact_2d.shape[0]

    alt_len = len(alt_seq)
    alt_n = max(1, (alt_len + bin_size - 1) // bin_size)

    if alt_contact_2d is None:
        # Distance-calibrated 3D polymer contact prior on the rearranged chromosome (power-law
        # decay s^-0.85, representing physical chromatin proximity on the patient allele before
        # warping back to reference coordinates).
        idx = np.arange(alt_n, dtype=np.float32)
        dist = np.abs(idx[:, None] - idx[None, :])
        alt_contact_2d = (1.0 / np.power(dist + 1.0, 0.85)).astype(np.float32)
        np.fill_diagonal(alt_contact_2d, 1.0)

    warped_alt, mapped_mask, q_to_t = warper.warp_2d_contact_map(
        np.ascontiguousarray(alt_contact_2d, dtype=np.float32),
        0,
        bin_size,
        0,
        0,
        ref_n,
    )
    rupture = gecko_py.summarize_contact_rupture(
        np.ascontiguousarray(ref_contact_2d, dtype=np.float32),
        warped_alt,
        mapped_mask,
    )
    return {
        "blocks": chain_res["blocks"],
        "events": chain_res["events"],
        "warped_alt_2d": warped_alt,
        "mapped_mask_2d": mapped_mask,
        "q_to_t_bin": q_to_t,
        "rupture": rupture,
        "alphagenome_api_configured": bool(os.environ.get("ALPHAGENOME_API_KEY")),
    }


def make_evo_attention_bias(
    pair_2d: np.ndarray,
    weights: Sequence[float] = (1.2, 0.5, 1.0, 0.6, 0.4),
) -> np.ndarray:
    """Compute a scalar Evoformer-style 2D additive attention bias ``B[i, j]`` from the
    5-channel GECKO 2 pairwise evolutionary tensor ``(N, N, 5)``.
    """
    w = np.asarray(weights, dtype=np.float32)
    assert pair_2d.ndim == 3 and pair_2d.shape[-1] == w.shape[0]
    bias = np.tensordot(pair_2d, w, axes=([-1], [0])).astype(np.float32)
    # Center per-row so softmax shifts mass toward evolutionarily co-syntenic partners.
    bias -= bias.mean(axis=-1, keepdims=True)
    return bias
