"""Reproducible Forensic Audit & Stress-Test Verification Script for Evo-AlphaGenome x GECKO 2.

Computes EVERY empirical statistic live from primary cached biological datasets,
JSON outputs, Jupyter notebook cells, repository source files, and live `gecko_py`
and `torch` executions — with ZERO hardcoded forensic results.

Canonical invocation:
    /home/antigravity/otorreno/gecko/.venv/bin/python \
        experiments/alphagenome_next_level/forensic_audit_repro.py \
        --output experiments/alphagenome_next_level/results/forensic_audit_verified.json

Environment overrides (optional):
    EVO_DATA_DIR    — root of cached evo_alphagenome_data/
    EVO_FIG_DIR     — root of cached evo_alphagenome_figures/
    GECKO_REPO_ROOT — root of otorreno/gecko repository
"""

from __future__ import annotations

import argparse
import ast
import concurrent.futures
import datetime as dt
import gzip
import json
import multiprocessing as mp
import os
import platform
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

# Force single-threaded BLAS/OpenMP before importing numpy/torch to prevent 4x OpenMP thrashing.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import scipy
from scipy import stats
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold, StratifiedGroupKFold
import torch
import torch.nn as nn

import gecko_py

DEFAULT_ARTIFACT_ROOT = Path(
    "/home/antigravity/.gemini/jetski/brain/v1/default/"
    "jetski_remote_agents_3p_devbox/e6a52987-eb2e-4954-9273-2c26a84b842c"
)
DEFAULT_REPO_ROOT = Path(__file__).resolve().parents[2]

FOUR_TILING_LOCI = {
    "CRISPR_DHPS_chr19",
    "CRISPR_CCDC22_chrX",
    "CRISPR_ADGRE2_chr19",
    "CRISPR_DAZAP1_chr19",
}

CHROM_COLS = ["H3K27ac.RPM", "DHS.RPM", "H3K4me1.RPM", "CTCF.RPM", "H3K27me3.RPM"]
PHYLOP_1D_COLS = [
    "phyloP100way_mean",
    "phyloP447way_mean",
    "phyloP447way_p90",
    "phastCons100way_mean",
]
DNA_1D_COLS = ["enh_dna_gc", "enh_dna_cpg", "enh_dna_ctcf", "inter_ctcf_sum"]
EVO_2D_ATTN_REPORTED_COLS = [
    "evo_joint_enrich",
    "evo_row_enrich",
    "evo_loc_z_cs",
    "evo_ring_z_cs",
    "intervening_insul_drop",
    "co_synteny",
]
EVO_2D_ATTN_STRICT_NORM_COLS = [
    "evo_joint_enrich",
    "evo_row_enrich",
    "evo_loc_z_cs",
    "evo_ring_z_cs",
    "intervening_insul_drop_z",
    "co_synteny_z",
]
EVO_2D_ATTN_NO_RAW_CS_COLS = [
    "evo_joint_enrich",
    "evo_row_enrich",
    "evo_loc_z_cs",
    "evo_ring_z_cs",
]
FULL_MAT_2D_CORE_COLS = ["evo_ring_z_cs", "evo_loc_z_cs"]
FULL_MAT_2D_RICH_COLS = [
    "evo_ring_z_cs",
    "evo_loc_z_cs",
    "evo_ring_z_lk",
    "evo_ring_z_bp",
    "evo_ring_z_insul",
    "evo_diag_z_cs",
]
PHYLOP447_MAX_P90_COLS = ["phyloP447way_max", "phyloP447way_p90"]

REVCOMP_TABLE = bytes.maketrans(b"ACGTacgtNn", b"TGCAtgcaNn")


# ============================================================================
# Tie-Aware Exact Pure-NumPy AP & ROC-AUC (< 1e-12 parity with scikit-learn)
# ============================================================================


def fast_ap_roc(y_true: np.ndarray, y_score: np.ndarray) -> tuple[float, float]:
    """Exact tie-aware Average Precision and ROC-AUC matching scikit-learn to <1e-12.

    Follows the exact threshold grouping of `sklearn.metrics.precision_recall_curve`
    and trapezoidal integration of `sklearn.metrics.roc_curve`, avoiding Python/sklearn
    validation overhead during thousands of bootstrap resamples.
    """
    y = np.asarray(y_true, dtype=np.float64)
    s = np.asarray(y_score, dtype=np.float64)
    if not (np.isfinite(y).all() and np.isfinite(s).all()):
        raise ValueError("fast_ap_roc requires finite y_true and y_score")
    n = y.size
    if n == 0:
        return float("nan"), float("nan")
    n_pos = float(np.sum(y > 0.5))
    n_neg = float(n) - n_pos
    if n_pos == 0.0 or n_neg == 0.0:
        return float("nan"), float("nan")

    order = np.argsort(s, kind="mergesort")[::-1]
    s_sorted = s[order]
    y_sorted = (y[order] > 0.5).astype(np.float64)

    distinct_idx = np.where(s_sorted[:-1] != s_sorted[1:])[0]
    thr_idx = np.empty(distinct_idx.size + 1, dtype=np.int64)
    thr_idx[:-1] = distinct_idx
    thr_idx[-1] = n - 1

    tps = np.cumsum(y_sorted)[thr_idx]
    fps = (thr_idx + 1).astype(np.float64) - tps

    # Average Precision: sum((recall[k] - recall[k-1]) * precision[k])
    precision = tps / (tps + fps)
    recall = tps / n_pos
    recall_diff = np.empty_like(recall)
    recall_diff[0] = recall[0]
    recall_diff[1:] = recall[1:] - recall[:-1]
    ap = float(np.sum(recall_diff * precision))

    # ROC-AUC: exact trapezoidal area over grouped thresholds
    tpr = np.empty(tps.size + 1, dtype=np.float64)
    fpr = np.empty(fps.size + 1, dtype=np.float64)
    tpr[0] = 0.0
    fpr[0] = 0.0
    tpr[1:] = tps / n_pos
    fpr[1:] = fps / n_neg
    roc = float(np.sum((fpr[1:] - fpr[:-1]) * 0.5 * (tpr[1:] + tpr[:-1])))
    return ap, roc


def within_locus_metrics(
    loci: np.ndarray, y: np.ndarray, scores: np.ndarray
) -> dict[str, Any]:
    """Strictly within-locus mean AUROC and AUPRC across loci with >=1 pos and >=1 neg."""
    aucs: list[float] = []
    aps: list[float] = []
    per_locus: dict[str, tuple[float, float]] = {}
    for loc in np.unique(loci):
        m = loci == loc
        yl = y[m]
        sl = scores[m]
        valid = np.isfinite(sl) & np.isfinite(yl)
        yl, sl = yl[valid], sl[valid]
        n_pos = int(np.sum(yl > 0.5))
        if len(yl) >= 2 and 1 <= n_pos <= len(yl) - 1:
            ap, roc = fast_ap_roc(yl, sl)
            aucs.append(roc)
            aps.append(ap)
            per_locus[str(loc)] = (ap, roc)
    return {
        "within_locus_auroc": round(float(np.mean(aucs)), 4) if aucs else None,
        "within_locus_auprc": round(float(np.mean(aps)), 4) if aps else None,
        "n_within_loci": len(aucs),
        "n_loci_gt_050": int(sum(a > 0.5 for a in aucs)),
        "_per_locus": per_locus,
    }


def _bootstrap_comparison(
    y: np.ndarray,
    loci: np.ndarray,
    pa: np.ndarray,
    pb: np.ndarray,
    n_boot: int = 500,
    seed: int = 123,
) -> dict[str, Any]:
    """Compute both i.i.d.-pair bootstrap (as in evo_pairformer.py) and locus-cluster bootstrap."""
    ap_a, roc_a = fast_ap_roc(y, pa)
    ap_b, roc_b = fast_ap_roc(y, pb)
    wl_a = within_locus_metrics(loci, y, pa)
    wl_b = within_locus_metrics(loci, y, pb)

    # 1. i.i.d. pair bootstrap (identical RNG protocol to evo_pairformer.py:768-791)
    rng_iid = np.random.default_rng(seed)
    n = len(y)
    w_iid_ap = w_iid_roc = valid_iid = 0
    for _ in range(n_boot):
        idx = rng_iid.integers(0, n, size=n)
        yb = y[idx]
        s_y = int(yb.sum())
        if s_y == 0 or s_y == n:
            continue
        valid_iid += 1
        apa, roca = fast_ap_roc(yb, pa[idx])
        apb, rocb = fast_ap_roc(yb, pb[idx])
        if apa > apb:
            w_iid_ap += 1
        if roca > rocb:
            w_iid_roc += 1

    # 2. Locus-cluster bootstrap (resampling whole loci with replacement)
    uniq_loci = np.unique(loci)
    n_loc = len(uniq_loci)
    loc_indices = [np.where(loci == loc)[0] for loc in uniq_loci]
    # Precompute per-locus (ap_a - ap_b, roc_a - roc_b) for exact O(1) within-locus cluster boot
    info_loci = sorted(set(wl_a["_per_locus"]).intersection(wl_b["_per_locus"]))
    wl_diff_ap = np.array(
        [wl_a["_per_locus"][k][0] - wl_b["_per_locus"][k][0] for k in info_loci],
        dtype=np.float64,
    )
    wl_diff_roc = np.array(
        [wl_a["_per_locus"][k][1] - wl_b["_per_locus"][k][1] for k in info_loci],
        dtype=np.float64,
    )

    rng_cl = np.random.default_rng(seed)
    deltas_pool_ap: list[float] = []
    deltas_pool_roc: list[float] = []
    w_cl_ap = w_cl_roc = valid_cl = 0
    for _ in range(n_boot):
        chosen = rng_cl.integers(0, n_loc, size=n_loc)
        idx = np.concatenate([loc_indices[c] for c in chosen])
        yb = y[idx]
        s_y = int(yb.sum())
        if s_y == 0 or s_y == len(yb):
            continue
        valid_cl += 1
        apa, roca = fast_ap_roc(yb, pa[idx])
        apb, rocb = fast_ap_roc(yb, pb[idx])
        dap = apa - apb
        droc = roca - rocb
        deltas_pool_ap.append(dap)
        deltas_pool_roc.append(droc)
        if dap > 0.0:
            w_cl_ap += 1
        if droc > 0.0:
            w_cl_roc += 1

    # Within-locus cluster bootstrap over informative loci (vectorized)
    rng_wl = np.random.default_rng(seed)
    m_info = len(info_loci)
    if m_info > 0:
        draws = rng_wl.integers(0, m_info, size=(n_boot, m_info))
        boot_wl_ap = wl_diff_ap[draws].mean(axis=1)
        boot_wl_roc = wl_diff_roc[draws].mean(axis=1)
        cl_wl_p_ap = float(1.0 - np.mean(boot_wl_ap > 0.0))
        cl_wl_p_roc = float(1.0 - np.mean(boot_wl_roc > 0.0))
        ci_wl_ap = [
            round(float(np.percentile(boot_wl_ap, 2.5)), 4),
            round(float(np.percentile(boot_wl_ap, 97.5)), 4),
        ]
        ci_wl_roc = [
            round(float(np.percentile(boot_wl_roc, 2.5)), 4),
            round(float(np.percentile(boot_wl_roc, 97.5)), 4),
        ]
    else:
        cl_wl_p_ap = cl_wl_p_roc = float("nan")
        ci_wl_ap = ci_wl_roc = [None, None]

    ci_pool_ap = (
        [
            round(float(np.percentile(deltas_pool_ap, 2.5)), 4),
            round(float(np.percentile(deltas_pool_ap, 97.5)), 4),
        ]
        if deltas_pool_ap
        else [None, None]
    )

    return {
        "n_boot": n_boot,
        "delta_pooled_ap": round(float(ap_a - ap_b), 4),
        "delta_pooled_roc": round(float(roc_a - roc_b), 4),
        "delta_wl_ap": round(
            float((wl_a["within_locus_auprc"] or 0.0) - (wl_b["within_locus_auprc"] or 0.0)),
            4,
        ),
        "delta_wl_roc": round(
            float((wl_a["within_locus_auroc"] or 0.0) - (wl_b["within_locus_auroc"] or 0.0)),
            4,
        ),
        "iid_p_ap": round(1.0 - w_iid_ap / max(valid_iid, 1), 4),
        "iid_p_roc": round(1.0 - w_iid_roc / max(valid_iid, 1), 4),
        "cluster_pooled_p_ap": round(1.0 - w_cl_ap / max(valid_cl, 1), 4),
        "cluster_pooled_p_roc": round(1.0 - w_cl_roc / max(valid_cl, 1), 4),
        "cluster_pooled_ap_ci95": ci_pool_ap,
        "cluster_wl_p_ap": round(cl_wl_p_ap, 4),
        "cluster_wl_p_roc": round(cl_wl_p_roc, 4),
        "cluster_wl_ap_ci95": ci_wl_ap,
        "cluster_wl_roc_ci95": ci_wl_roc,
    }


def _shared_cluster_bootstrap_vs_base(
    y: np.ndarray,
    loci: np.ndarray,
    model_preds: dict[str, np.ndarray],
    base_key: str,
    n_boot: int = 2000,
    seed: int = 123,
) -> dict[str, dict[str, Any]]:
    """Fast exact locus-cluster bootstrap sharing resample draws across all models."""
    uniq_loci = np.unique(loci)
    n_loc = len(uniq_loci)
    loc_indices = [np.where(loci == loc)[0] for loc in uniq_loci]

    # Point estimates & per-locus tables
    point_ap: dict[str, float] = {}
    point_roc: dict[str, float] = {}
    wl_tables: dict[str, dict[str, Any]] = {}
    for k, p in model_preds.items():
        ap, roc = fast_ap_roc(y, p)
        point_ap[k] = ap
        point_roc[k] = roc
        wl_tables[k] = within_locus_metrics(loci, y, p)

    other_keys = [k for k in model_preds if k != base_key]
    deltas_pool_ap: dict[str, list[float]] = {k: [] for k in other_keys}
    deltas_pool_roc: dict[str, list[float]] = {k: [] for k in other_keys}
    w_pool_ap = {k: 0 for k in other_keys}
    w_pool_roc = {k: 0 for k in other_keys}

    rng_cl = np.random.default_rng(seed)
    valid_cl = 0
    for _ in range(n_boot):
        chosen = rng_cl.integers(0, n_loc, size=n_loc)
        idx = np.concatenate([loc_indices[c] for c in chosen])
        yb = y[idx]
        s_y = int(yb.sum())
        if s_y == 0 or s_y == len(yb):
            continue
        valid_cl += 1
        ap_b, roc_b = fast_ap_roc(yb, model_preds[base_key][idx])
        for k in other_keys:
            ap_k, roc_k = fast_ap_roc(yb, model_preds[k][idx])
            dap = ap_k - ap_b
            droc = roc_k - roc_b
            deltas_pool_ap[k].append(dap)
            deltas_pool_roc[k].append(droc)
            if dap > 0.0:
                w_pool_ap[k] += 1
            if droc > 0.0:
                w_pool_roc[k] += 1

    # Vectorized within-locus cluster bootstrap
    out: dict[str, dict[str, Any]] = {}
    base_wl = wl_tables[base_key]
    for k in other_keys:
        wl_k = wl_tables[k]
        info_loci = sorted(set(wl_k["_per_locus"]).intersection(base_wl["_per_locus"]))
        wl_diff_ap = np.array(
            [wl_k["_per_locus"][loc][0] - base_wl["_per_locus"][loc][0] for loc in info_loci],
            dtype=np.float64,
        )
        wl_diff_roc = np.array(
            [wl_k["_per_locus"][loc][1] - base_wl["_per_locus"][loc][1] for loc in info_loci],
            dtype=np.float64,
        )
        rng_wl = np.random.default_rng(seed)
        m_info = len(info_loci)
        draws = rng_wl.integers(0, m_info, size=(n_boot, m_info))
        boot_wl_ap = wl_diff_ap[draws].mean(axis=1)
        boot_wl_roc = wl_diff_roc[draws].mean(axis=1)

        out[k] = {
            "n_boot": n_boot,
            "delta_pooled_ap": round(float(point_ap[k] - point_ap[base_key]), 4),
            "delta_pooled_roc": round(float(point_roc[k] - point_roc[base_key]), 4),
            "delta_wl_ap": round(
                float((wl_k["within_locus_auprc"] or 0.0) - (base_wl["within_locus_auprc"] or 0.0)),
                4,
            ),
            "delta_wl_roc": round(
                float((wl_k["within_locus_auroc"] or 0.0) - (base_wl["within_locus_auroc"] or 0.0)),
                4,
            ),
            "cluster_pooled_p_ap": round(1.0 - w_pool_ap[k] / max(valid_cl, 1), 4),
            "cluster_pooled_p_roc": round(1.0 - w_pool_roc[k] / max(valid_cl, 1), 4),
            "cluster_pooled_ap_ci95": [
                round(float(np.percentile(deltas_pool_ap[k], 2.5)), 4),
                round(float(np.percentile(deltas_pool_ap[k], 97.5)), 4),
            ],
            "cluster_wl_p_ap": round(float(1.0 - np.mean(boot_wl_ap > 0.0)), 4),
            "cluster_wl_p_roc": round(float(1.0 - np.mean(boot_wl_roc > 0.0)), 4),
            "cluster_wl_ap_ci95": [
                round(float(np.percentile(boot_wl_ap, 2.5)), 4),
                round(float(np.percentile(boot_wl_ap, 97.5)), 4),
            ],
            "cluster_wl_roc_ci95": [
                round(float(np.percentile(boot_wl_roc, 2.5)), 4),
                round(float(np.percentile(boot_wl_roc, 97.5)), 4),
            ],
        }
    return out


# ============================================================================
# Exact `EvoEPAttentionNet` Mirror & Picklable Spawn Workers (threads=1)
# ============================================================================


class _EvoEPAttentionNet(nn.Module):
    """Exact mirror of `experiments/evo_alphagenome/evo_pairformer.py:675-698`."""

    def __init__(self, in_dim: int, hidden: int = 24, dropout: float = 0.25) -> None:
        super().__init__()
        self.linear_skip = nn.Linear(in_dim, 1)
        self.mlp = nn.Sequential(
            nn.Linear(in_dim, hidden),
            nn.LayerNorm(hidden),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden // 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden // 2, 1),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return (self.linear_skip(x) + 0.35 * self.mlp(x)).squeeze(-1)


def _set_seed(seed: int) -> None:
    np.random.seed(seed)
    torch.manual_seed(seed)


def _fit_predict_pytorch_ep(
    X_tr: np.ndarray,
    y_tr: np.ndarray,
    X_te: np.ndarray,
    seed: int = 42,
    epochs: int = 55,
    lr: float = 1.5e-2,
    weight_decay: float = 1.5e-1,
) -> np.ndarray:
    """Exact deterministic replica of `evo_pairformer.fit_predict_pytorch_ep`."""
    med = np.nanmedian(X_tr, axis=0)
    med = np.where(np.isnan(med), 0.0, med)
    xtr = np.where(np.isnan(X_tr), med, X_tr)
    xte = np.where(np.isnan(X_te), med, X_te)
    mu = xtr.mean(axis=0)
    sd = xtr.std(axis=0) + 1e-6
    xtr = ((xtr - mu) / sd).astype(np.float32)
    xte = ((xte - mu) / sd).astype(np.float32)

    xt_tr = torch.from_numpy(xtr)
    yt_tr = torch.from_numpy(y_tr.astype(np.float32))
    xt_te = torch.from_numpy(xte)

    preds = []
    for s in range(2):
        _set_seed(seed + s * 17)
        net = _EvoEPAttentionNet(xtr.shape[1], hidden=24, dropout=0.25)
        opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=weight_decay)
        sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
        loss_fn = nn.BCEWithLogitsLoss()
        net.train()
        for _ in range(epochs):
            opt.zero_grad()
            loss = loss_fn(net(xt_tr), yt_tr)
            loss.backward()
            opt.step()
            sched.step()
        net.eval()
        with torch.no_grad():
            preds.append(torch.sigmoid(net(xt_te)).numpy())
    return np.mean(preds, axis=0)


def _fit_predict_logreg(
    X_tr: np.ndarray, y_tr: np.ndarray, X_te: np.ndarray, alpha: float = 2.0
) -> np.ndarray:
    """L2-regularized LogisticRegression (alpha=2.0 equivalent to C=0.5, zero sklearn 1.10 warnings)."""
    med = np.nanmedian(X_tr, axis=0)
    med = np.where(np.isnan(med), 0.0, med)
    xtr = np.where(np.isnan(X_tr), med, X_tr)
    xte = np.where(np.isnan(X_te), med, X_te)
    mu = xtr.mean(axis=0)
    sd = xtr.std(axis=0) + 1e-6
    xtr = (xtr - mu) / sd
    xte = (xte - mu) / sd
    clf = LogisticRegression(alpha=alpha, max_iter=1000, random_state=42)
    clf.fit(xtr, y_tr)
    return clf.predict_proba(xte)[:, 1]


def _worker_init() -> None:
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    torch.set_num_threads(1)


def _fit_cv_worker(
    task: tuple[str, str, str, np.ndarray, np.ndarray, np.ndarray, int],
) -> tuple[str, str, str, np.ndarray]:
    """Top-level picklable worker for `mp.get_context('spawn')` 5-fold chrom GroupKFold."""
    regime, clf_type, mname, X, y, groups, seed = task
    gkf = GroupKFold(n_splits=min(5, len(set(groups.tolist()))))
    oof = np.zeros(len(y), dtype=np.float64)
    for tr, te in gkf.split(X, y, groups):
        if clf_type in ("mlp", "mlp_clean"):
            oof[te] = _fit_predict_pytorch_ep(X[tr], y[tr], X[te], seed=seed)
        else:
            oof[te] = _fit_predict_logreg(X[tr], y[tr], X[te], alpha=2.0)
    return regime, clf_type, mname, oof


def _fit_2c_worker(
    task: tuple[str, str, np.ndarray, np.ndarray, np.ndarray, int],
) -> tuple[str, str, np.ndarray]:
    """Top-level picklable worker for Benchmark 2C Train-K562 -> Held-out."""
    regime, mname, X_tr, y_tr, X_te, seed = task
    pred = _fit_predict_pytorch_ep(X_tr, y_tr, X_te, seed=seed)
    return regime, mname, pred


# ============================================================================
# Full-Matrix Feature Recomputation (Strict Zero-Leak Check from .npz)
# ============================================================================


def recompute_full_matrix_features(
    ep_df: pd.DataFrame, data_dir: Path
) -> tuple[pd.DataFrame, dict[str, float]]:
    """Recompute strictly full-N×N-matrix-normalized 2D features directly from
    `tensor_cache_10spp/*.npz`, verifying exact parity with stored `evo_ring_z_cs`
    and `evo_loc_z_cs` and adding `evo_ring_z_bp`, `evo_ring_z_insul`, `evo_diag_z_cs`.
    """
    df = ep_df.reset_index(drop=True).copy()
    npz_dir = data_dir / "tensor_cache_10spp"
    loci_dir = data_dir / "loci"

    ring_z_cs_rec = np.zeros(len(df), dtype=np.float64)
    loc_z_cs_rec = np.zeros(len(df), dtype=np.float64)
    ring_z_lk_rec = np.zeros(len(df), dtype=np.float64)
    ring_z_bp_rec = np.zeros(len(df), dtype=np.float64)
    ring_z_insul_rec = np.zeros(len(df), dtype=np.float64)
    diag_z_cs_rec = np.zeros(len(df), dtype=np.float64)

    for lname, grp in df.groupby("locus", sort=False):
        meta = json.loads((loci_dir / str(lname) / "metadata.json").read_text())
        ls = int(meta["start"])
        arrs = np.load(npz_dir / f"{lname}.npz")
        cs = arrs["co_synteny"]
        lk = arrs["same_chrom_linked"]
        bp = arrs["breakpoint_separation"]
        ins = arrs["insulation_score"]
        n = cs.shape[0]

        cs_mean, cs_std = float(np.mean(cs)), float(np.std(cs)) + 1e-4
        j_idx = np.arange(n, dtype=np.float32)

        # Precompute diagonal distance matrix once per locus for fast diagonal-band z-scores
        ii, jj = np.triu_indices(n, k=1)
        tri_dists = jj - ii
        tri_cs = cs[ii, jj]
        diag_cache: dict[tuple[int, int], tuple[float, float]] = {}

        for row_idx, rec in grp.iterrows():
            eb = int(np.clip((int(rec["e_mid"]) - ls) // 2048, 0, n - 1))
            pb = int(np.clip((int(rec["tss"]) - ls) // 2048, 0, n - 1))
            lo, hi = (eb, pb) if eb <= pb else (pb, eb)
            d_ep = abs(eb - pb)

            loc_z_cs_rec[row_idx] = (float(cs[eb, pb]) - cs_mean) / cs_std

            dist_bins = np.abs(j_idx - float(pb))
            ring_lo = max(1, int(0.65 * d_ep))
            ring_hi = max(ring_lo + 4, int(1.35 * d_ep))
            ring_mask = (dist_bins >= ring_lo) & (dist_bins <= ring_hi)
            ring_js = np.where(ring_mask)[0]
            if ring_js.size >= 5:
                r_cs = cs[pb, ring_js]
                ring_z_cs_rec[row_idx] = (float(cs[pb, eb]) - float(np.mean(r_cs))) / (
                    float(np.std(r_cs)) + 1e-4
                )
                r_lk = lk[pb, ring_js]
                ring_z_lk_rec[row_idx] = (float(lk[pb, eb]) - float(np.mean(r_lk))) / (
                    float(np.std(r_lk)) + 1e-4
                )
                r_bp = bp[pb, ring_js]
                ring_z_bp_rec[row_idx] = (float(bp[pb, eb]) - float(np.mean(r_bp))) / (
                    float(np.std(r_bp)) + 1e-4
                )
                # Intervening insulation valley for all equidistant ring bins around pb
                ins_ep = max(
                    0.0,
                    0.5 * (float(ins[eb]) + float(ins[pb])) - float(np.min(ins[lo : hi + 1])),
                )
                r_ins = np.empty(ring_js.size, dtype=np.float64)
                for k_j, jv in enumerate(ring_js):
                    j_lo, j_hi = (int(jv), pb) if int(jv) <= pb else (pb, int(jv))
                    r_ins[k_j] = max(
                        0.0,
                        0.5 * (float(ins[jv]) + float(ins[pb]))
                        - float(np.min(ins[j_lo : j_hi + 1])),
                    )
                ring_z_insul_rec[row_idx] = (ins_ep - float(np.mean(r_ins))) / (
                    float(np.std(r_ins)) + 1e-4
                )

            d_lo = max(1, int(0.80 * d_ep))
            d_hi = max(d_lo + 2, int(1.20 * d_ep))
            key = (d_lo, d_hi)
            if key not in diag_cache:
                dm = (tri_dists >= d_lo) & (tri_dists <= d_hi)
                if dm.sum() >= 5:
                    vals = tri_cs[dm]
                    diag_cache[key] = (float(np.mean(vals)), float(np.std(vals)) + 1e-4)
                else:
                    diag_cache[key] = (cs_mean, cs_std)
            d_mu, d_sd = diag_cache[key]
            diag_z_cs_rec[row_idx] = (float(cs[eb, pb]) - d_mu) / d_sd

    parity = {
        "max_abs_diff_evo_ring_z_cs": float(
            np.max(np.abs(ring_z_cs_rec - df["evo_ring_z_cs"].to_numpy()))
        ),
        "max_abs_diff_evo_loc_z_cs": float(
            np.max(np.abs(loc_z_cs_rec - df["evo_loc_z_cs"].to_numpy()))
        ),
        "max_abs_diff_evo_ring_z_lk": float(
            np.max(np.abs(ring_z_lk_rec - df["evo_ring_z_lk"].to_numpy()))
        ),
    }
    df["evo_ring_z_bp"] = ring_z_bp_rec
    df["evo_ring_z_insul"] = ring_z_insul_rec
    df["evo_diag_z_cs"] = diag_z_cs_rec
    return df, parity


# ============================================================================
# Univariate Distance Confounding & Dual OLS Residualization (D7)
# ============================================================================


def compute_univariate_distance_audit(
    rdf: pd.DataFrame,
    features: list[tuple[str, float]],
    four_tiling_loci: set[str] | None = None,
) -> dict[str, Any]:
    """Compute raw within-locus AUROC, within-locus Spearman with abs_dist, per-locus OLS
    distance-residualized AUROC, equal-locus median-slope distance-residualized AUROC
    (primary common-slope estimator with zero-variance & collinearity guards), and
    pair-weighted fixed-effects diagnostic exposing tiling-locus Sxx domination.
    """
    tiling_set = four_tiling_loci if four_tiling_loci is not None else FOUR_TILING_LOCI
    out: dict[str, Any] = {}
    loci = rdf["locus"].to_numpy()
    y = rdf["regulated"].to_numpy(dtype=np.float64)
    log_d = rdf["log_dist"].to_numpy(dtype=np.float64)
    abs_d = rdf["abs_dist"].to_numpy(dtype=np.float64)

    def _mean_wl_spearman(
        sub_loci: np.ndarray,
        a: np.ndarray,
        b: np.ndarray,
        restrict_loci: set[str] | None = None,
    ) -> float:
        rs: list[float] = []
        for loc in np.unique(sub_loci):
            if restrict_loci is not None and str(loc) not in restrict_loci:
                continue
            m = sub_loci == loc
            if m.sum() >= 3 and np.std(a[m]) > 1e-12 and np.std(b[m]) > 1e-12:
                r, _ = stats.spearmanr(a[m], b[m])
                if np.isfinite(r):
                    rs.append(float(r))
        return round(float(np.mean(rs)), 4) if rs else 0.0

    # Prepend neg_log_dist live inside the exact same loop (ZERO hardcoded 0.5 / 1.0!)
    all_items: list[tuple[str, float, np.ndarray]] = [("neg_log_dist", 1.0, -log_d)]
    for col, sign in features:
        all_items.append((col, float(sign), rdf[col].to_numpy(dtype=np.float64)))

    for col, sign, vals in all_items:
        valid = np.isfinite(vals) & np.isfinite(log_d) & np.isfinite(y)
        sub_loci = loci[valid]
        sub_y = y[valid]
        sub_v = vals[valid]
        sub_ld = log_d[valid]
        sub_ad = abs_d[valid]

        wl_raw = within_locus_metrics(sub_loci, sub_y, sign * sub_v)
        wl_informative_loci = set(wl_raw["_per_locus"].keys())

        # Within-locus mean Spearman with abs_dist (raw feature value vs abs_dist)
        raw_rho_abs_dist = _mean_wl_spearman(sub_loci, sub_v, sub_ad)

        # Estimator A: Per-locus OLS (v ~ [1, log_dist]) + collect informative per-locus slopes
        resid_per_locus = np.full_like(sub_v, np.nan)
        informative_locus_slopes: list[float] = []
        for loc in np.unique(sub_loci):
            m = sub_loci == loc
            if m.sum() >= 3:
                x_l = sub_ld[m]
                v_l = sub_v[m]
                if np.std(v_l) < 1e-12:
                    resid_per_locus[m] = 0.0
                elif np.std(x_l) > 1e-12:
                    xc = x_l - x_l.mean()
                    vc = v_l - v_l.mean()
                    slope = float(np.dot(xc, vc) / (np.dot(xc, xc) + 1e-12))
                    informative_locus_slopes.append(slope)
                    res_l = vc - slope * xc
                    if np.std(res_l) < 1e-10 * (np.std(vc) + 1e-12):
                        res_l = np.zeros_like(res_l)
                    resid_per_locus[m] = res_l
                else:
                    resid_per_locus[m] = v_l - v_l.mean()
        wl_ols = within_locus_metrics(sub_loci, sub_y, sign * resid_per_locus)

        # Estimator B (Primary common-slope): Equal-locus median slope with zero-var & collinearity guards
        beta_med = float(np.median(informative_locus_slopes)) if informative_locus_slopes else 0.0
        resid_med = np.zeros_like(sub_v)
        for loc in np.unique(sub_loci):
            m = sub_loci == loc
            x_l = sub_ld[m]
            v_l = sub_v[m]
            if np.std(v_l) < 1e-12:
                resid_med[m] = 0.0
            else:
                xc = x_l - x_l.mean()
                vc = v_l - v_l.mean()
                res_l = vc - beta_med * xc
                if np.std(res_l) < 1e-10 * (np.std(vc) + 1e-12):
                    res_l = np.zeros_like(res_l)
                resid_med[m] = res_l
        wl_med = within_locus_metrics(sub_loci, sub_y, sign * resid_med)
        r_med_neg_log_d = _mean_wl_spearman(
            sub_loci, sign * resid_med, -sub_ld, restrict_loci=wl_informative_loci
        )

        # Diagnostic Estimator C: Unguarded pair-weighted fixed-effects common-slope OLS
        vc_all = np.zeros_like(sub_v)
        xd_all = np.zeros_like(sub_ld)
        for loc in np.unique(sub_loci):
            m = sub_loci == loc
            vc_all[m] = sub_v[m] - sub_v[m].mean()
            xd_all[m] = sub_ld[m] - sub_ld[m].mean()
        sxx_total = float(np.dot(xd_all, xd_all))
        beta_fe = float(np.dot(xd_all, vc_all) / (sxx_total + 1e-12))
        resid_fe = vc_all - beta_fe * xd_all
        # Guard only exact collinearity (e.g. neg_log_dist where vc == -xd), preserving zero-var diagnostic
        for loc in np.unique(sub_loci):
            m = sub_loci == loc
            if np.std(vc_all[m]) >= 1e-12 and np.std(resid_fe[m]) < 1e-10 * (
                np.std(vc_all[m]) + 1e-12
            ):
                resid_fe[m] = 0.0
        wl_fe = within_locus_metrics(sub_loci, sub_y, sign * resid_fe)
        r_fe_neg_log_d = _mean_wl_spearman(
            sub_loci, sign * resid_fe, -sub_ld, restrict_loci=wl_informative_loci
        )

        tiling_mask = np.isin(sub_loci, list(tiling_set))
        sxx_tiling = float(np.dot(xd_all[tiling_mask], xd_all[tiling_mask]))
        sxx_share = round(sxx_tiling / (sxx_total + 1e-12), 4)

        fe_diag: dict[str, Any] = {
            "resid_wl_auroc": wl_fe["within_locus_auroc"],
            "beta_fe": round(beta_fe, 4),
            "resid_wl_spearman_neg_log_dist": r_fe_neg_log_d,
            "tiling_4_loci_sxx_share": sxx_share,
        }

        entry: dict[str, Any] = {
            "sign": sign,
            "raw_wl_auroc": wl_raw["within_locus_auroc"],
            "n_within_loci": wl_raw["n_within_loci"],
            "per_locus_ols_resid_wl_auroc": wl_ols["within_locus_auroc"],
            "equal_locus_median_slope_resid_wl_auroc": wl_med["within_locus_auroc"],
            "equal_locus_median_slope": round(beta_med, 4),
            "equal_locus_median_slope_resid_wl_spearman_neg_log_dist": r_med_neg_log_d,
            "pair_weighted_fe_diagnostic": fe_diag,
            "wl_mean_spearman_abs_dist": raw_rho_abs_dist,
        }

        if col == "evo_ring_z_cs":
            sxx_nt = float(np.dot(xd_all[~tiling_mask], xd_all[~tiling_mask]))
            t_slope = round(
                float(np.dot(xd_all[tiling_mask], vc_all[tiling_mask]) / (sxx_tiling + 1e-12)), 4
            )
            nt_slope = round(
                float(np.dot(xd_all[~tiling_mask], vc_all[~tiling_mask]) / (sxx_nt + 1e-12)), 4
            )
            fe_diag["tiling_4_loci_slope"] = t_slope
            fe_diag["non_tiling_loci_slope"] = nt_slope
            entry["pair_weighted_fe_artifact_note"] = (
                f"Four dense chr19/chrX tiling loci contribute {100.0 * sxx_share:.2f}% of within-locus "
                f"log_dist Sxx with opposite slope ({t_slope:+.4f}) vs non-tiling loci ({nt_slope:+.4f}), "
                f"pulling pair-weighted beta_fe to {beta_fe:+.4f} and injecting residual "
                f"Spearman(resid, -log_dist) = {r_fe_neg_log_d:+.4f} (inflating AUROC to "
                f"{wl_fe['within_locus_auroc']:.4f} vs equal-locus median-slope "
                f"{wl_med['within_locus_auroc']:.4f}, resid rho = {r_med_neg_log_d:+.4f})."
            )

        if col == "phastCons100way_max" and "CRISPR_CITED2_chr6" in wl_med["_per_locus"]:
            entry["zero_var_locus_guard_check_CRISPR_CITED2_chr6"] = {
                "equal_locus_median_slope_auroc": round(
                    float(wl_med["_per_locus"]["CRISPR_CITED2_chr6"][1]), 4
                ),
                "unguarded_pair_weighted_fe_auroc": round(
                    float(wl_fe["_per_locus"]["CRISPR_CITED2_chr6"][1]), 4
                ),
            }

        out[col] = entry
    return out


def build_expanded_table_1a(
    d50: pd.DataFrame,
    d100: pd.DataFrame,
    full_mat_parity: dict[str, float],
    four_tiling_loci: set[str] | None = None,
) -> dict[str, Any]:
    """Audit all 14 raw, EvoAG_STRICT_NORM, FullMat2D_Rich, and PhyloP447 features for:
    (1) locus-level Spearman rho vs locus positive base rate,
    (2) pair-level TilingSep_AUC (4 dense chr19/chrX tiling loci vs 26 other loci) & Mann-Whitney p,
    (3) out-of-locus StratifiedGroupKFold(4) LogisticRegression(alpha=2.0) TilingSep_AUC.
    """
    tiling_set = four_tiling_loci if four_tiling_loci is not None else FOUR_TILING_LOCI

    table_1a_features: list[tuple[str, str]] = [
        ("co_synteny_raw", "co_synteny"),
        ("intervening_insul_drop_raw", "intervening_insul_drop"),
        ("evo_joint_enrich_strict_norm", "evo_joint_enrich"),
        ("evo_row_enrich_strict_norm", "evo_row_enrich"),
        ("co_synteny_z_pairset", "co_synteny_z"),
        ("intervening_insul_drop_z_pairset", "intervening_insul_drop_z"),
        ("evo_ring_z_cs_fullmat", "evo_ring_z_cs"),
        ("evo_loc_z_cs_fullmat", "evo_loc_z_cs"),
        ("evo_ring_z_lk_fullmat", "evo_ring_z_lk"),
        ("evo_ring_z_bp_fullmat", "evo_ring_z_bp"),
        ("evo_ring_z_insul_fullmat", "evo_ring_z_insul"),
        ("evo_diag_z_cs_fullmat", "evo_diag_z_cs"),
        ("phyloP447way_max", "phyloP447way_max"),
        ("phyloP447way_p90", "phyloP447way_p90"),
    ]

    loc_br = d50.groupby("locus")["regulated"].mean()
    d50_loc_br = d50["locus"].map(loc_br).to_numpy(dtype=np.float64)
    is_tiling_50 = d50["locus"].isin(tiling_set).to_numpy(dtype=np.float64)

    locus_spear_out: dict[str, Any] = {}
    pair_tiling_out: dict[str, Any] = {}

    for key_name, col in table_1a_features:
        loc_means = d50.groupby("locus")[col].mean().reindex(loc_br.index)
        r_loc, p_loc = stats.spearmanr(loc_means.to_numpy(dtype=np.float64), loc_br.to_numpy(dtype=np.float64))
        locus_spear_out[key_name] = {"rho": round(float(r_loc), 4), "p_value": float(p_loc)}

        vals = d50[col].to_numpy(dtype=np.float64)
        valid = np.isfinite(vals)
        v_ok = vals[valid]
        t_ok = is_tiling_50[valid]
        br_ok = d50_loc_br[valid]
        _, roc_raw = fast_ap_roc(t_ok, v_ok)
        roc_sym = max(roc_raw, 1.0 - roc_raw)
        _, mw_p = stats.mannwhitneyu(v_ok[t_ok > 0.5], v_ok[t_ok <= 0.5], alternative="two-sided")
        r_pair, p_pair = stats.spearmanr(v_ok, br_ok)
        pair_tiling_out[key_name] = {
            "tiling_sep_auroc_raw": round(float(roc_raw), 4),
            "tiling_sep_auroc": round(float(roc_sym), 4),
            "mann_whitney_p": float(mw_p),
            "pair_spearman_vs_locus_base_rate": round(float(r_pair), 4),
            "pair_spearman_p": float(p_pair),
        }

    sgkf_feature_sets: dict[str, list[str]] = {
        "REPORTED_6": EVO_2D_ATTN_REPORTED_COLS,
        "STRICT_NORM_6": EVO_2D_ATTN_STRICT_NORM_COLS,
        "NO_RAW_CS_4": EVO_2D_ATTN_NO_RAW_CS_COLS,
        "FullMat2D_Core": FULL_MAT_2D_CORE_COLS,
        "FullMat2D_Rich": FULL_MAT_2D_RICH_COLS,
        "evo_ring_z_cs_only": ["evo_ring_z_cs"],
        "evo_loc_z_cs_only": ["evo_loc_z_cs"],
        "PhyloP447_max_p90": PHYLOP447_MAX_P90_COLS,
    }

    out_of_locus_sgkf: dict[str, dict[str, float]] = {}
    for reg_name, rdf in [("distal_ge_50kb", d50), ("ultra_distal_ge_100kb", d100)]:
        y_tile = rdf["locus"].isin(tiling_set).to_numpy(dtype=np.int64)
        groups = rdf["locus"].to_numpy()
        sgkf = StratifiedGroupKFold(n_splits=4)
        splits = list(sgkf.split(rdf, y_tile, groups))
        reg_scores: dict[str, float] = {}
        for fs_name, cols in sgkf_feature_sets.items():
            X = rdf[cols].to_numpy(dtype=np.float64)
            oof = np.zeros(len(y_tile), dtype=np.float64)
            for tr, te in splits:
                oof[te] = _fit_predict_logreg(X[tr], y_tile[tr], X[te], alpha=2.0)
            _, roc_t = fast_ap_roc(y_tile, oof)
            reg_scores[fs_name] = round(float(roc_t), 4)
        out_of_locus_sgkf[reg_name] = reg_scores

    return {
        "full_matrix_recomputation_parity": full_mat_parity,
        "locus_spearman_vs_base_rate_ge_50kb": locus_spear_out,
        "pair_level_tiling_sep_ge_50kb": pair_tiling_out,
        "out_of_locus_logreg_tiling_sep_auc_sgkf4": out_of_locus_sgkf,
    }


# ============================================================================
# Mantel-Haenszel Stratified 2x2 Odds Ratio & Continuity-Free Exact CMH Test
# ============================================================================


def mantel_haenszel_test(
    df: pd.DataFrame,
    strata_col: str,
    exposure_mask: np.ndarray,
    outcome_mask: np.ndarray,
) -> dict[str, Any]:
    """Cochran-Mantel-Haenszel stratified 2x2 odds ratio and two-sided normal z-test."""
    num_or = 0.0
    den_or = 0.0
    sum_a = 0.0
    sum_ea = 0.0
    sum_va = 0.0
    n_informative = 0

    strata_vals = df[strata_col].to_numpy()
    for st in np.unique(strata_vals):
        m = strata_vals == st
        ex = exposure_mask[m]
        oc = outcome_mask[m]
        a = float(np.sum(ex & oc))
        b = float(np.sum(ex & ~oc))
        c = float(np.sum(~ex & oc))
        d = float(np.sum(~ex & ~oc))
        n = a + b + c + d
        r1 = a + b
        r0 = c + d
        c1 = a + c
        c0 = b + d
        if n <= 1.0 or r1 == 0.0 or r0 == 0.0 or c1 == 0.0 or c0 == 0.0:
            continue
        n_informative += 1
        num_or += (a * d) / n
        den_or += (b * c) / n
        sum_a += a
        sum_ea += (r1 * c1) / n
        sum_va += (r1 * r0 * c1 * c0) / (n * n * (n - 1.0))

    or_mh = num_or / den_or if den_or > 0.0 else float("inf")
    z = (sum_a - sum_ea) / np.sqrt(sum_va) if sum_va > 0.0 else 0.0
    p_two = float(2.0 * stats.norm.sf(abs(z)))
    return {
        "n_informative_strata": int(n_informative),
        "mh_or": round(float(or_mh), 4) if np.isfinite(or_mh) else None,
        "z_stat": round(float(z), 4),
        "p_two_sided": float(p_two),
    }


# ============================================================================
# FASTA Reader & Live GECKO 2 Helpers
# ============================================================================


def read_single_fasta(path: str | Path) -> tuple[str, bytes]:
    p = Path(path)
    opener = gzip.open if str(p).endswith(".gz") else open
    seq_id = p.stem
    chunks: list[bytes] = []
    with opener(p, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if not chunks:
                    seq_id = line[1:].strip().split()[0].decode("ascii", errors="replace")
                else:
                    break
            else:
                chunks.append(line.strip())
    return seq_id, b"".join(chunks)


def revcomp_bytes(seq: bytes) -> bytes:
    return seq.translate(REVCOMP_TABLE)[::-1]


# ============================================================================
# Section Builders
# ============================================================================


def inspect_evo_scripts_and_bridge(repo_root: Path) -> dict[str, Any]:
    """AST-scan all 7 scripts in `experiments/evo_alphagenome/` for AlphaGenome imports,
    confirm feature count of `EvoAlphaGenome_Epi_plus_2D_Attn` (16), and verify
    `evo_alphagenome_bridge.py` stacks 5 float32 2D channels (not 6).
    """
    scripts_dir = repo_root / "experiments" / "evo_alphagenome"
    py_files = sorted(p for p in scripts_dir.glob("*.py"))
    ag_imports: list[dict[str, Any]] = []
    def _is_external_ag(mod_name: str) -> bool:
        root = mod_name.split(".")[0].lower()
        return root == "alphagenome" or root.startswith("alphagenome_")

    for pf in py_files:
        tree = ast.parse(pf.read_text(encoding="utf-8"), filename=str(pf))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    if _is_external_ag(alias.name):
                        ag_imports.append({"file": pf.name, "line": node.lineno, "name": alias.name})
            elif isinstance(node, ast.ImportFrom):
                mod = node.module or ""
                if _is_external_ag(mod):
                    ag_imports.append({"file": pf.name, "line": node.lineno, "module": mod})

    # Inspect PAIR_NAMES_2D in evo_alphagenome_bridge.py via AST
    bridge_path = scripts_dir / "evo_alphagenome_bridge.py"
    bridge_tree = ast.parse(bridge_path.read_text(encoding="utf-8"))
    pair_names_2d: list[str] = []
    for node in ast.walk(bridge_tree):
        if isinstance(node, ast.Assign):
            for tgt in node.targets:
                if isinstance(tgt, ast.Name) and tgt.id == "PAIR_NAMES_2D":
                    if isinstance(node.value, (ast.Tuple, ast.List)):
                        pair_names_2d = [
                            elt.value
                            for elt in node.value.elts
                            if isinstance(elt, ast.Constant) and isinstance(elt.value, str)
                        ]

    # Inspect evo_2d_attn_cols in evo_pairformer.py via AST
    ep_path = scripts_dir / "evo_pairformer.py"
    ep_tree = ast.parse(ep_path.read_text(encoding="utf-8"))
    evo_2d_cols_ast: list[str] = []
    for node in ast.walk(ep_tree):
        if isinstance(node, ast.Assign):
            for tgt in node.targets:
                if isinstance(tgt, ast.Name) and tgt.id == "evo_2d_attn_cols":
                    if isinstance(node.value, (ast.List, ast.Tuple)):
                        evo_2d_cols_ast = [
                            elt.value
                            for elt in node.value.elts
                            if isinstance(elt, ast.Constant) and isinstance(elt.value, str)
                        ]

    return {
        "n_python_scripts_scanned": len(py_files),
        "scripts_scanned": [p.name for p in py_files],
        "alphagenome_imports_found": ag_imports,
        "n_alphagenome_imports": len(ag_imports),
        "bridge_pair_2d_names": pair_names_2d,
        "bridge_pair_2d_channel_count": len(pair_names_2d),
        "evo_pairformer_evo_2d_attn_cols": evo_2d_cols_ast,
        "contains_raw_co_synteny": "co_synteny" in evo_2d_cols_ast,
        "contains_raw_intervening_insul_drop": "intervening_insul_drop" in evo_2d_cols_ast,
        "evo_alphagenome_reported_feature_count": (
            1 + len(CHROM_COLS) + len(PHYLOP_1D_COLS) + len(evo_2d_cols_ast)
        ),
    }


def run_section_3_step3_dark_enhancers(
    ep_df: pd.DataFrame, data_dir: Path, fig_dir: Path
) -> dict[str, Any]:
    u_crispri = pd.read_parquet(data_dir / "ucsc_conservation_crispri.parquet")
    u_gwas = pd.read_parquet(data_dir / "ucsc_conservation_dark_gwas.parquet")
    step3_json = json.loads((fig_dir / "step3_dark_enhancers.json").read_text())

    d50 = ep_df[ep_df["abs_dist"] >= 50_000].copy()
    pos50 = d50[d50["regulated"] == 1]
    dark_pos50 = pos50[pos50["phyloP447way_mean"] <= 0.50]

    # Enhancer widths across all 4 subsets (Reconciliation D2)
    def _width_stats(widths: np.ndarray) -> dict[str, Any]:
        return {
            "n": int(len(widths)),
            "mean": round(float(np.mean(widths)), 2),
            "median": round(float(np.median(widths)), 2),
            "iqr_25": round(float(np.percentile(widths, 25)), 2),
            "iqr_75": round(float(np.percentile(widths, 75)), 2),
            "max": int(np.max(widths)),
        }

    enhancer_widths = {
        "ucsc_920_unique": _width_stats((u_crispri["end"] - u_crispri["start"]).to_numpy()),
        "d50_all_2290": _width_stats((d50["chromEnd"] - d50["chromStart"]).to_numpy()),
        "pos50_106": _width_stats((pos50["chromEnd"] - pos50["chromStart"]).to_numpy()),
        "dark_pos50_79": _width_stats((dark_pos50["chromEnd"] - dark_pos50["chromStart"]).to_numpy()),
    }

    # Reconciliation D1: phyloP447way_max > 2.0 on all 106 distal pos vs 79 dark pos
    n_pos50 = int(len(pos50))
    n_dark_mean = int(len(dark_pos50))
    all_max_gt2 = int((pos50["phyloP447way_max"] > 2.0).sum())
    all_p100_max_gt2 = int((pos50["phyloP100way_max"] > 2.0).sum())
    dark_max_gt2 = int((dark_pos50["phyloP447way_max"] > 2.0).sum())
    dark_max_ge4 = int((dark_pos50["phyloP447way_max"] >= 4.0).sum())
    neg50 = d50[d50["regulated"] == 0]
    neg_max_gt2 = int((neg50["phyloP447way_max"] > 2.0).sum())
    gwas_max_ge2 = int((u_gwas["phyloP447way_max"] >= 2.0).sum())

    phylop_dilution = {
        "n_distal_pos_ge_50kb": n_pos50,
        "dark_mean_le_050_count": n_dark_mean,
        "dark_mean_le_050_frac": round(n_dark_mean / n_pos50, 4),
        "all_distal_pairs_mean_le_050_count": int((d50["phyloP447way_mean"] <= 0.50).sum()),
        "all_distal_pairs_mean_le_050_frac": round(
            float((d50["phyloP447way_mean"] <= 0.50).mean()), 4
        ),
        "all_distal_pos_max_gt_2_count": all_max_gt2,
        "all_distal_pos_max_gt_2_frac": round(all_max_gt2 / n_pos50, 4),
        "all_distal_pos_phylop100_max_gt_2_count": all_p100_max_gt2,
        "all_distal_pos_phylop100_max_gt_2_frac": round(all_p100_max_gt2 / n_pos50, 4),
        "all_distal_pos_median_mean": round(float(pos50["phyloP447way_mean"].median()), 4),
        "all_distal_pos_median_p90": round(float(pos50["phyloP447way_p90"].median()), 4),
        "all_distal_pos_median_max": round(float(pos50["phyloP447way_max"].median()), 4),
        "dark_pos_max_gt_2_count": dark_max_gt2,
        "dark_pos_max_gt_2_frac": round(dark_max_gt2 / n_dark_mean, 4),
        "dark_pos_max_ge_4_count": dark_max_ge4,
        "dark_pos_max_ge_4_frac": round(dark_max_ge4 / n_dark_mean, 4),
        "distal_neg_max_gt_2_frac": round(neg_max_gt2 / len(neg50), 4),
        "gwas_45_candidates_max_ge_2_count": gwas_max_ge2,
        "gwas_45_candidates_total": int(len(u_gwas)),
        "gwas_45_candidates_max_ge_2_frac": round(gwas_max_ge2 / len(u_gwas), 4),
    }

    # 2x2 DARK contingency table inside low1d (phyloP447way_mean <= 0.50)
    low1d = d50[d50["phyloP447way_mean"] <= 0.50].copy()
    high2d_mask = (low1d["co_synteny"] >= 0.75).to_numpy()
    pos_mask = (low1d["regulated"] == 1).to_numpy()
    a = int(np.sum(high2d_mask & pos_mask))
    b = int(np.sum(high2d_mask & ~pos_mask))
    c = int(np.sum(~high2d_mask & pos_mask))
    d = int(np.sum(~high2d_mask & ~pos_mask))
    fisher_or, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="greater")

    # Reconciliation D4: 4 tiling chr19+chrX loci vs all 5 chr19+chrX loci
    four_tiling = {
        "CRISPR_DHPS_chr19",
        "CRISPR_CCDC22_chrX",
        "CRISPR_ADGRE2_chr19",
        "CRISPR_DAZAP1_chr19",
    }
    low2d_df = low1d[~high2d_mask]
    high2d_df = low1d[high2d_mask]
    four_in_low2d = low2d_df[low2d_df["locus"].isin(four_tiling)]
    all_19x_in_low2d = low2d_df[low2d_df["chrom"].isin(["chr19", "chrX"])]
    all_19x_in_high2d = high2d_df[high2d_df["chrom"].isin(["chr19", "chrX"])]

    # Excluding chr19+chrX
    no19x = low1d[~low1d["chrom"].isin(["chr19", "chrX"])]
    h2_no19x = (no19x["co_synteny"] >= 0.75).to_numpy()
    p_no19x = (no19x["regulated"] == 1).to_numpy()
    a2, b2 = int(np.sum(h2_no19x & p_no19x)), int(np.sum(h2_no19x & ~p_no19x))
    c2, d2 = int(np.sum(~h2_no19x & p_no19x)), int(np.sum(~h2_no19x & ~p_no19x))
    or_no19x, p_no19x_val = stats.fisher_exact([[a2, b2], [c2, d2]], alternative="greater")

    # Distance medians inside low1d
    dark_pos_med_kb = round(float(high2d_df[high2d_df["regulated"] == 1]["abs_dist"].median()) / 1e3, 1)
    dark_neg_med_kb = round(float(high2d_df[high2d_df["regulated"] == 0]["abs_dist"].median()) / 1e3, 1)
    bg_pos_med_kb = round(float(low2d_df[low2d_df["regulated"] == 1]["abs_dist"].median()) / 1e3, 1)
    bg_neg_med_kb = round(float(low2d_df[low2d_df["regulated"] == 0]["abs_dist"].median()) / 1e3, 1)

    # Stratified Mantel-Haenszel tests
    low1d["dist_bin_50kb"] = (low1d["abs_dist"] // 50_000).astype(int)
    low1d["locus_x_dist50kb"] = low1d["locus"].astype(str) + "__" + low1d["dist_bin_50kb"].astype(str)
    mh_locus = mantel_haenszel_test(low1d, "locus", high2d_mask, pos_mask)
    mh_dist = mantel_haenszel_test(low1d, "dist_bin_50kb", high2d_mask, pos_mask)
    mh_loc_dist = mantel_haenszel_test(low1d, "locus_x_dist50kb", high2d_mask, pos_mask)

    # Within-locus AUROC inside low1d
    _, pooled_cs_roc = fast_ap_roc(pos_mask.astype(int), low1d["co_synteny"].to_numpy())
    wl_dark_cs = within_locus_metrics(
        low1d["locus"].to_numpy(), pos_mask.astype(int), low1d["co_synteny"].to_numpy()
    )
    wl_dark_dist = within_locus_metrics(
        low1d["locus"].to_numpy(), pos_mask.astype(int), -low1d["log_dist"].to_numpy()
    )

    # Region-wide CoSyn == 1.000 saturation on IRX3_FTO_GRB and PAX6_SIMO_GRB (Reconciliation D5)
    region_saturation: dict[str, Any] = {}
    for lname, primary_anchor in (("IRX3_FTO_GRB", "IRX3"), ("PAX6_SIMO_GRB", "PAX6")):
        meta = json.loads((data_dir / "loci" / lname / "metadata.json").read_text())
        ann = json.loads((data_dir / "loci" / lname / "ucsc_annotations.json").read_text())
        arrs = np.load(data_dir / "tensor_cache_10spp" / f"{lname}.npz")
        ls = int(meta["start"])
        cs = arrs["co_synteny"]
        n = cs.shape[0]
        p_tss = int(meta["anchor_genes"][primary_anchor]["tss"])
        pb = int(np.clip((p_tss - ls) // 2048, 0, n - 1))
        dels = [c for c in ann["ccres"] if "enhD" in c.get("label", "") or "dELS" in c.get("label", "")]

        all_best_cs = []
        distal_best_cs = []
        for c_item in dels:
            e_mid = (int(c_item["start"]) + int(c_item["end"])) // 2
            eb = int(np.clip((e_mid - ls) // 2048, 0, n - 1))
            val = float(cs[eb, pb])
            all_best_cs.append(val)
            if 50_000 <= abs(e_mid - p_tss) <= 1_500_000:
                distal_best_cs.append(val)

        all_arr = np.array(all_best_cs, dtype=np.float64)
        dist_arr = np.array(distal_best_cs, dtype=np.float64)
        region_saturation[lname] = {
            "primary_anchor_gene": primary_anchor,
            "all_dels": {
                "n_total": int(len(all_arr)),
                "n_eq_1": int(np.sum(all_arr >= 0.999999)),
                "frac_eq_1": round(float(np.mean(all_arr >= 0.999999)), 4),
                "n_ge_078": int(np.sum(all_arr >= 0.78)),
                "frac_ge_078": round(float(np.mean(all_arr >= 0.78)), 4),
            },
            "distal_ge_50kb_dels": {
                "n_total": int(len(dist_arr)),
                "n_eq_1": int(np.sum(dist_arr >= 0.999999)),
                "frac_eq_1": round(float(np.mean(dist_arr >= 0.999999)), 4),
                "n_ge_078": int(np.sum(dist_arr >= 0.78)),
                "frac_ge_078": round(float(np.mean(dist_arr >= 0.78)), 4),
            },
        }

    # Programmatically extract RPN1->GATA2 mis-assignment & 4 named GWAS dark enhancers from STEP3_JSON
    top25_gwas = step3_json.get("gwas_dark_ccres_top25", [])
    rpn1_hit = next(
        (rec for rec in top25_gwas if rec.get("ccre_id") == "EH38E2236659"),
        None,
    )
    named_rsids = {"rs10949790", "rs75582195", "rs1370926", "rs116026278"}
    named_hits = [
        rec
        for rec in top25_gwas
        if named_rsids.intersection(set(rec.get("gwas_rsids", [])))
    ]

    return {
        "phylop447_dilution": phylop_dilution,
        "enhancer_widths_bp": enhancer_widths,
        "contingency_and_confounding": {
            "n_low1d_total": int(len(low1d)),
            "table_high2d_vs_low2d": [[a, b], [c, d]],
            "high2d_pos_rate": round(a / (a + b), 4),
            "low2d_pos_rate": round(c / (c + d), 4),
            "pooled_fisher_or": round(float(fisher_or), 4),
            "pooled_fisher_p_greater": float(fisher_p),
            "low1d_low2d_four_tiling_loci": {
                "n_pairs": int(len(four_in_low2d)),
                "n_total_low2d": int(len(low2d_df)),
                "share": round(len(four_in_low2d) / len(low2d_df), 4),
                "n_pos": int(four_in_low2d["regulated"].sum()),
            },
            "low1d_low2d_all_chr19_chrX": {
                "n_pairs": int(len(all_19x_in_low2d)),
                "n_total_low2d": int(len(low2d_df)),
                "share": round(len(all_19x_in_low2d) / len(low2d_df), 4),
                "n_pos": int(all_19x_in_low2d["regulated"].sum()),
            },
            "low1d_high2d_all_chr19_chrX": {
                "n_pairs": int(len(all_19x_in_high2d)),
                "n_total_high2d": int(len(high2d_df)),
                "share": round(len(all_19x_in_high2d) / len(high2d_df), 4),
            },
            "excluding_chr19_chrX": {
                "table": [[a2, b2], [c2, d2]],
                "fisher_or": round(float(or_no19x), 4),
                "fisher_p_greater": float(p_no19x_val),
            },
            "median_distance_kb": {
                "dark_pos": dark_pos_med_kb,
                "dark_neg": dark_neg_med_kb,
                "bg_pos": bg_pos_med_kb,
                "bg_neg": bg_neg_med_kb,
                "bg_neg_over_dark_pos_ratio": round(bg_neg_med_kb / max(dark_pos_med_kb, 1e-6), 2),
            },
        },
        "mantel_haenszel": {
            "by_locus": mh_locus,
            "by_50kb_distance_bin": mh_dist,
            "by_locus_x_50kb_bin": mh_loc_dist,
        },
        "within_locus_dark_auroc": {
            "pooled_co_synteny_auroc": round(float(pooled_cs_roc), 4),
            "within_locus_co_synteny_auroc": wl_dark_cs["within_locus_auroc"],
            "within_locus_neg_log_dist_auroc": wl_dark_dist["within_locus_auroc"],
            "n_within_loci": wl_dark_cs["n_within_loci"],
        },
        "region_saturation": region_saturation,
        "rpn1_gata2_misassignment": rpn1_hit,
        "named_gwas_dark_enhancers": named_hits,
    }


def run_section_4_step1_scaling_audit(data_dir: Path, fig_dir: Path) -> dict[str, Any]:
    step1_json = json.loads((fig_dir / "step1_scaling_results.json").read_text())
    evo_json = json.loads((fig_dir / "evo_alphagenome_results.json").read_text())
    loci32_dir = data_dir / "loci_32spp"
    loci10_dir = data_dir / "loci"
    npz_dir = data_dir / "tensor_cache_10spp"

    # 1. Live gecko_py Sauropsida 320 Mya comparison across 4 GRBs + OR5 control
    sauropsida_spp = {"chicken", "zebra_finch", "anole_lizard", "painted_turtle"}
    grb_loci = ["SHH_ZRS_GRB", "PAX6_SIMO_GRB", "IRX3_FTO_GRB", "EPHA4_LIMB_TAD"]
    sauro_per_locus: dict[str, Any] = {}

    for lname in grb_loci + ["OR5_CLUSTER_CTRL"]:
        meta = json.loads((loci32_dir / lname / "metadata_32spp.json").read_text())
        q_id, q_seq = read_single_fasta(meta["human_fasta"])
        sp_files = [
            (sp["short_name"], sp["fasta"], 1.0)
            for sp in meta["species"]
            if sp["short_name"] in sauropsida_spp
        ]
        prep = gecko_py.PreparedReference.from_species_fastas(
            sp_files,
            name=f"audit_sauro_{lname}",
            spaced_seed="w12s18",
            min_length=45,
            min_similarity=55.0,
            freq_limit=100,
            soft_mask=True,
            compare_reverse=True,
            transitions=1,
            transition_penalty=1,
            two_hit=40,
        )
        t = prep.co_synteny_tensors(
            [(q_id, q_seq)],
            bin_size=2048,
            max_link_dist=2_500_000,
            insulation_window_bins=12,
            max_gap_x=250_000,
            max_gap_y=400_000,
            max_diag_drift=250_000,
            min_chain_score=100,
            min_chain_bases=45,
        )[0]
        n = int(t["n_bins"])
        idx = np.arange(n)
        dist_bp = np.abs(idx[:, None] - idx[None, :]) * 2048
        band = (dist_bp >= 100_000) & (dist_bp <= 500_000)
        d_1d = float(np.mean(t["direct_conservation"]))
        s_1d = float(np.mean(t["synteny_coverage"]))
        cs_2d = float(np.mean(t["co_synteny"][band])) if band.any() else 0.0
        lk_2d = float(np.mean(t["same_chrom_linked"][band])) if band.any() else 0.0
        sauro_per_locus[lname] = {
            "n_sauropsids_present": len(sp_files),
            "species_present": [s[0] for s in sp_files],
            "n_bins": n,
            "1d_direct_conservation": round(d_1d, 4),
            "1d_synteny_coverage": round(s_1d, 4),
            "2d_co_synteny_100_500kb": round(cs_2d, 4),
            "2d_same_chrom_linked_100_500kb": round(lk_2d, 4),
        }

    grb_1d_direct_mean = float(np.mean([sauro_per_locus[k]["1d_direct_conservation"] for k in grb_loci]))
    grb_1d_syn_mean = float(np.mean([sauro_per_locus[k]["1d_synteny_coverage"] for k in grb_loci]))
    grb_2d_cs_mean = float(np.mean([sauro_per_locus[k]["2d_co_synteny_100_500kb"] for k in grb_loci]))

    # 2. Non-monotonic N=5, 10, 20, 32 scaling curve parsed from STEP1_JSON
    scaling_summary: dict[str, Any] = {}
    for depth_key in ("5", "10", "20", "32"):
        entry = step1_json["scaling_curve"][depth_key]
        tv = entry["tad_validation"]
        scaling_summary[f"N_{depth_key}"] = {
            "n_multi_tad_loci": tv["n_multi_tad_loci"],
            "n_per_class": tv["n_per_class"],
            "bp_sep_wl_auroc": tv["bp_sep"]["within_locus_mean_auroc"],
            "bp_sep_pooled_auroc": tv["bp_sep"]["auroc"],
            "co_synteny_wl_auroc": tv["co_synteny"]["within_locus_mean_auroc"],
            "co_synteny_pooled_auroc": tv["co_synteny"]["auroc"],
            "same_chrom_linked_pooled_auroc": tv["same_chrom_linked"]["auroc"],
            "min_insul_wl_auroc": tv["min_insul"]["within_locus_mean_auroc"],
            "min_insul_pooled_auroc": tv["min_insul"]["auroc"],
        }

    # 3. Live per-locus TAD AUROC on the 8 showcase loci (10-spp cache) proving EPHA4 anti-correlation
    per_locus_tad: dict[str, Any] = {}
    rng_tad = np.random.default_rng(42)
    total_dm_pairs = 0
    for lname in sorted(p.name for p in loci32_dir.iterdir() if (p / "metadata_32spp.json").exists()):
        meta = json.loads((loci32_dir / lname / "metadata_32spp.json").read_text())
        npz_path = npz_dir / f"{lname}.npz"
        if not npz_path.exists():
            continue
        arrs = np.load(npz_path)
        l_start, l_end = int(meta["start"]), int(meta["end"])
        tads = meta.get("tads", {})
        raw_doms = tads.get("tadsDixonHESC") or tads.get("tadsDixonIMR90") or []
        domains = []
        for item in raw_doms:
            s = max(0, int(item["chromStart"]) - l_start)
            e = min(l_end - l_start, int(item["chromEnd"]) - l_start)
            if e > s + 20_000:
                domains.append((s, e))
        cs = arrs["co_synteny"]
        sc = arrs["same_chrom_linked"]
        bp = arrs["breakpoint_separation"]
        ins = arrs["insulation_score"]
        n = cs.shape[0]
        bs = 2048
        bin_tad = np.full(n, -1, dtype=np.int32)
        for tid, (ds, de) in enumerate(domains):
            bin_tad[max(0, ds // bs) : min(n, (de + bs - 1) // bs)] = tid
        step = 4
        intra, cross = [], []
        for i in range(0, n, step):
            if bin_tad[i] < 0:
                continue
            for j in range(i + step, n, step):
                if bin_tad[j] < 0:
                    continue
                d_bp = (j - i) * bs
                if d_bp < 100_000 or d_bp > 600_000:
                    continue
                row = (
                    d_bp // 50_000,
                    float(cs[i, j]),
                    float(sc[i, j]),
                    float(np.min(ins[i : j + 1])),
                    float(bp[i, j]),
                )
                if bin_tad[i] == bin_tad[j]:
                    intra.append(row)
                else:
                    cross.append(row)
        if len(intra) < 10 or len(cross) < 10:
            per_locus_tad[lname] = {
                "n_dixon_tads": len(domains),
                "included_multi_tad": False,
            }
            continue
        in_df = pd.DataFrame(intra, columns=["dbin", "co_synteny", "same_chrom_linked", "min_insul", "bp_sep"])
        cr_df = pd.DataFrame(cross, columns=["dbin", "co_synteny", "same_chrom_linked", "min_insul", "bp_sep"])
        mi, mc = [], []
        for db in sorted(set(in_df["dbin"]).intersection(cr_df["dbin"])):
            si = in_df[in_df["dbin"] == db]
            sc_ = cr_df[cr_df["dbin"] == db]
            k = min(len(si), len(sc_))
            if k >= 3:
                mi.append(si.sample(n=k, random_state=int(rng_tad.integers(1, 10000))))
                mc.append(sc_.sample(n=k, random_state=int(rng_tad.integers(1, 10000))))
        if not mi:
            continue
        dmi = pd.concat(mi, ignore_index=True)
        dmc = pd.concat(mc, ignore_index=True)
        n_per = len(dmi)
        total_dm_pairs += n_per
        y_loc = np.concatenate([np.ones(n_per), np.zeros(n_per)])
        aucs_loc = {}
        for col, sign in [("co_synteny", 1.0), ("same_chrom_linked", 1.0), ("min_insul", 1.0), ("bp_sep", -1.0)]:
            vals = np.concatenate([dmi[col].to_numpy(), dmc[col].to_numpy()])
            _, roc = fast_ap_roc(y_loc, sign * vals)
            aucs_loc[col] = round(float(roc), 4)
        per_locus_tad[lname] = {
            "n_dixon_tads": len(domains),
            "included_multi_tad": True,
            "n_per_class": int(n_per),
            "auroc": aucs_loc,
        }

    if "EPHA4_LIMB_TAD" in per_locus_tad and total_dm_pairs > 0:
        per_locus_tad["EPHA4_LIMB_TAD"]["share_of_all_pairs"] = round(
            per_locus_tad["EPHA4_LIMB_TAD"]["n_per_class"] / total_dm_pairs, 4
        )

    # 4. Omitted Study 1 negative results from EVO_AG_JSON
    tad_val = evo_json["study1_tad_grb"]["tad_validation"]
    omitted_negatives = {
        "mcarthur_boundary_insulation": tad_val["mcarthur_boundary_insulation"],
        "distance_stability": tad_val["dist_matched_metrics"]["distance_stability"],
    }

    # 5. Ensembl Compara slice sizes across all 8 loci x 28-32 species from metadata_32spp.json
    slice_totals_per_locus_mb: dict[str, dict[str, Any]] = {}
    all_sp_slice_mb: list[float] = []
    grand_total_bp = 0
    for p in sorted(loci32_dir.iterdir()):
        mp_path = p / "metadata_32spp.json"
        if not mp_path.exists():
            continue
        meta = json.loads(mp_path.read_text())
        per_sp_mb = []
        for sp in meta["species"]:
            regs = sp.get("regions", [])
            sp_bp = sum(int(r[3]) for r in regs if len(r) >= 4)
            grand_total_bp += sp_bp
            per_sp_mb.append(sp_bp / 1e6)
        all_sp_slice_mb.extend(per_sp_mb)
        slice_totals_per_locus_mb[p.name] = {
            "n_species": len(meta["species"]),
            "mean_slice_mb_per_species": round(float(np.mean(per_sp_mb)), 2),
            "total_locus_ref_mb": round(float(np.sum(per_sp_mb)), 2),
        }

    mean_per_locus_vals = [v["mean_slice_mb_per_species"] for v in slice_totals_per_locus_mb.values()]

    return {
        "sharded_parity": step1_json.get("sharded_parity"),
        "sauropsida_320mya_live_gecko_py": {
            "grb_4_mean_1d_direct_conservation": round(grb_1d_direct_mean, 4),
            "grb_4_mean_1d_synteny_coverage": round(grb_1d_syn_mean, 4),
            "grb_4_mean_2d_co_synteny_100_500kb": round(grb_2d_cs_mean, 4),
            "ratio_2d_over_1d_direct": round(grb_2d_cs_mean / max(grb_1d_direct_mean, 1e-9), 2),
            "ratio_1d_synteny_over_2d_co_synteny": round(
                grb_1d_syn_mean / max(grb_2d_cs_mean, 1e-9), 4
            ),
            "per_locus": sauro_per_locus,
        },
        "scaling_curve_non_monotonicity": scaling_summary,
        "per_locus_tad_auroc_10spp": {
            "total_dm_pairs_per_class": int(total_dm_pairs),
            "loci": per_locus_tad,
        },
        "omitted_study1_negative_results": omitted_negatives,
        "compara_slice_sizes_mb": {
            "min_locus_mean_mb_per_species": round(float(min(mean_per_locus_vals)), 2),
            "max_locus_mean_mb_per_species": round(float(max(mean_per_locus_vals)), 2),
            "overall_mean_mb_per_species": round(float(np.mean(all_sp_slice_mb)), 2),
            "grand_total_mb_8loci_32spp": round(grand_total_bp / 1e6, 1),
            "fraction_of_3gb_genome_min": round(min(mean_per_locus_vals) / 3000.0, 5),
            "fraction_of_3gb_genome_max": round(max(mean_per_locus_vals) / 3000.0, 5),
            "per_locus": slice_totals_per_locus_mb,
        },
    }


def run_section_5_pilot_b_bugs_and_proxy(
    data_dir: Path, fig_dir: Path, repo_root: Path, script_audit: dict[str, Any]
) -> dict[str, Any]:
    evo_json = json.loads((fig_dir / "evo_alphagenome_results.json").read_text())
    epha4_meta = json.loads((data_dir / "loci_32spp" / "EPHA4_LIMB_TAD" / "metadata_32spp.json").read_text())
    _, epha4_seq = read_single_fasta(epha4_meta["human_fasta"])
    epha4_npz = np.load(data_dir / "tensor_cache_10spp" / "EPHA4_LIMB_TAD.npz")

    # 1. Exact analytical verification of toy power-law surge in Study 3
    sv_epha4 = evo_json["study3_clinical_sv"]["EPHA4_F_syndrome_inv"]
    cs_10 = epha4_npz["co_synteny"]
    n_bins = cs_10.shape[0]
    bs = 2048
    bp1 = int(sv_epha4["true_bp1"])
    bp2 = int(sv_epha4["true_bp2"])
    b_wnt6 = int(sv_epha4["bins"]["wnt6"])
    b_epha4 = int(sv_epha4["bins"]["epha4"])
    b_enh = int(sv_epha4["bins"]["enh"])

    def _ref_contact_val(i: int, j: int) -> float:
        return float(cs_10[i, j]) / ((abs(i - j) + 1.0) ** 0.75)

    # Under exact inversion [bp1, bp2), position x inside [bp1, bp2) moves to bp1 + (bp2 - x)
    enh_bp = b_enh * bs + bs // 2
    enh_alt_bp = bp1 + (bp2 - enh_bp) if bp1 <= enh_bp < bp2 else enh_bp
    epha4_bp = b_epha4 * bs + bs // 2
    epha4_alt_bp = bp1 + (bp2 - epha4_bp) if bp1 <= epha4_bp < bp2 else epha4_bp
    wnt6_bp = b_wnt6 * bs + bs // 2
    wnt6_alt_bp = bp1 + (bp2 - wnt6_bp) if bp1 <= wnt6_bp < bp2 else wnt6_bp

    alt_b_enh = enh_alt_bp // bs
    alt_b_wnt6 = wnt6_alt_bp // bs
    alt_b_epha4 = epha4_alt_bp // bs

    ref_w = _ref_contact_val(b_wnt6, b_enh)
    alt_w = 0.85 / ((abs(alt_b_wnt6 - alt_b_enh) + 1.0) ** 0.75)
    ref_e = _ref_contact_val(b_epha4, b_enh)
    alt_e = 0.85 / ((abs(alt_b_epha4 - alt_b_enh) + 1.0) ** 0.75)

    toy_powerlaw = {
        "formula_ref": "co_synteny[i, j] * (|i - j| + 1)^(-0.75)",
        "formula_alt": "0.85 * (|i_alt - j_alt| + 1)^(-0.75)",
        "n_bins_3_74_mb_matrix": int(n_bins),
        "wnt6_enh_ref_analytical": round(ref_w, 4),
        "wnt6_enh_alt_analytical": round(alt_w, 4),
        "wnt6_enh_surge_analytical": round(alt_w / max(ref_w, 1e-12), 2),
        "wnt6_enh_ref_published_json": sv_epha4["wnt6_enh_ref_contact"],
        "wnt6_enh_alt_published_json": sv_epha4["wnt6_enh_alt_warped"],
        "epha4_enh_ref_analytical": round(ref_e, 4),
        "epha4_enh_alt_analytical": round(alt_e, 4),
        "epha4_enh_delta_pct_analytical": round(100.0 * (alt_e - ref_e) / max(ref_e, 1e-12), 1),
        "epha4_enh_ref_published_json": sv_epha4["epha4_enh_ref_contact"],
        "epha4_enh_alt_published_json": sv_epha4["epha4_enh_alt_warped"],
    }

    # 2. Live gecko_py.compare_and_chain Bug #1 — Colab Cell 14 450 kb EPHA4 inversion
    #    PLUS exact min(len(A), len(C)) > len(B)/2 theorem tests 1A, 1B, 1C!
    win_len = 1_048_576
    l_start = int(epha4_meta["start"])
    boundary_offset = (219_450_000 - l_start) - win_len // 2
    # Exact match to Colab Cell 14 line 59: `.upper()` unmasks soft-masked repeats for AlphaGenome
    win_ref = epha4_seq[boundary_offset : boundary_offset + win_len].upper()

    def _run_inv_test(
        name: str, inv_a: int, inv_b: int, *, xdrop: int | None = None
    ) -> dict[str, Any]:
        win_alt = win_ref[:inv_a] + revcomp_bytes(win_ref[inv_a:inv_b]) + win_ref[inv_b:]
        res = gecko_py.compare_and_chain(
            [(name, win_alt)],
            [("epha4_1mb_ref", win_ref)],
            word_length=24,
            min_length=400,
            min_similarity=85.0,
            xdrop=xdrop,
        )
        warper = res["warpers"][0]
        dummy = np.ones((512, 512), dtype=np.float32)
        _, mask, q_to_t = warper.warp_2d_contact_map(dummy, 0, 2048, 0, 0, 512)
        q_to_t_arr = np.asarray(q_to_t)
        unmapped = int(np.sum(q_to_t_arr < 0))
        prim = [
            {
                "id": b["id"],
                "q_start": b["q_start"],
                "q_end": b["q_end"],
                "t_start": b["t_start"],
                "t_end": b["t_end"],
                "strand": b["strand"],
            }
            for b in res["blocks"]
            if b["is_primary"]
        ]
        ev_kinds = [e["kind"] for e in res["events"]]
        right_flank_covered = any(
            b["strand"] == "+" and b["q_end"] >= win_len - 5000 and b["q_start"] <= inv_b + 5000
            for b in prim
        )
        return {
            "xdrop": xdrop,
            "len_A": inv_a,
            "len_B": inv_b - inv_a,
            "len_C": win_len - inv_b,
            "half_len_B": (inv_b - inv_a) // 2,
            "theorem_predicts_deletion": min(inv_a, win_len - inv_b) > (inv_b - inv_a) // 2,
            "right_flank_C_survived": bool(right_flank_covered),
            "n_primary_blocks": len(prim),
            "primary_blocks": prim,
            "unmapped_bins": unmapped,
            "total_bins": 512,
            "unmapped_frac": round(unmapped / 512.0, 4),
            "n_inversion_events": sum(1 for k in ev_kinds if k == "inversion"),
            "event_kinds": ev_kinds,
            "n_events_total": len(ev_kinds),
        }

    # Historical pre-patch drop-to-zero (`xdrop=None`) theorem verification (1A, 1B, 1C)
    test_1a = _run_inv_test("test_1a_short_C", 398_576, 848_576, xdrop=None)
    test_1b = _run_inv_test("test_1b_colab_cell14_450kb", 280_000, 730_000, xdrop=None)
    test_1c = _run_inv_test("test_1c_short_A", 100_000, 550_000, xdrop=None)
    # Post-patch default (`xdrop=400`) live verification on Colab Cell 14 450 kb inversion
    test_1b_patched = _run_inv_test(
        "test_1b_colab_cell14_450kb_patched_xdrop400", 280_000, 730_000, xdrop=400
    )

    # 3. Live gecko_py.compare_and_chain Bug #2 (patched) — Patient tandem duplication A+B+B+C
    #    plus clean hg38 EPHA4 self-comparison verifying 0 endogenous repeat FPs
    rng_dup = np.random.default_rng(42)
    alphabet = np.frombuffer(b"ACGT", dtype=np.uint8)
    seq_a = alphabet[rng_dup.integers(0, 4, size=50_000)].tobytes()
    seq_b = alphabet[rng_dup.integers(0, 4, size=20_000)].tobytes()
    seq_c = alphabet[rng_dup.integers(0, 4, size=50_000)].tobytes()
    ref_dup = seq_a + seq_b + seq_c
    qry_dup = seq_a + seq_b + seq_b + seq_c
    dup_res = gecko_py.compare_and_chain(
        [("patient_tandem_dup", qry_dup)],
        [("ref_single_copy", ref_dup)],
        word_length=24,
        min_length=400,
        min_similarity=85.0,
    )
    dup_events = [
        {
            "kind": e["kind"],
            "q_start": e["q_start"],
            "q_end": e["q_end"],
            "delta_q": e.get("delta_q"),
            "delta_t": e.get("delta_t"),
        }
        for e in dup_res["events"]
    ]
    dup_prim = [
        {
            "id": b["id"],
            "q_start": b["q_start"],
            "q_end": b["q_end"],
            "t_start": b["t_start"],
            "t_end": b["t_end"],
            "strand": b["strand"],
        }
        for b in dup_res["blocks"]
        if b["is_primary"]
    ]
    clean_self_res = gecko_py.compare_and_chain(
        [("epha4_1mb_self", win_ref)],
        [("epha4_1mb_ref", win_ref)],
        word_length=24,
        min_length=400,
        min_similarity=85.0,
    )
    clean_self_fp_dups = sum(
        1 for e in clean_self_res["events"] if e["kind"] == "tandem_duplication"
    )

    # 4. Historical endogenous false-positive tandem_duplication events in pre-patch Study 3 JSON
    fp_dups: dict[str, int] = {}
    for sv_case, payload in evo_json["study3_clinical_sv"].items():
        evs = payload.get("detected_events", [])
        fp_dups[sv_case] = sum(1 for e in evs if e.get("kind") == "tandem_duplication")

    # 5. Live post-patch verification of Bug #3 (multi-window translocation warper) & Bug #4 (stranded 1D swap)
    chr1_arm = alphabet[rng_dup.integers(0, 4, size=10_000)].tobytes()
    chr2_arm = alphabet[rng_dup.integers(0, 4, size=10_000)].tobytes()
    tr_res = gecko_py.compare_and_chain(
        [("der_t1_2", chr1_arm[:5_000] + chr2_arm[5_000:])],
        [("chr1", chr1_arm), ("chr2", chr2_arm)],
        word_length=16,
        min_length=200,
        min_similarity=85.0,
    )
    tr_warper = tr_res["warpers"][0]
    q_c2d = np.zeros((10, 10), dtype=np.float32)
    q_c2d[2, 7] = 0.91
    q_c2d[7, 2] = 0.91
    multi_out = tr_warper.warp_2d_contact_map_multi(
        q_c2d, 0, 1_000, [(0, 0, 10), (1, 0, 10)], agg="max"
    )
    w_multi = multi_out["warped"]
    m_multi = multi_out["mapped_mask"]
    mult_multi = multi_out["multiplicity"]
    win_idx = multi_out["window_idx"]
    inv_warper_patched = gecko_py.compare_and_chain(
        [("inv_bug4_check", win_ref[:280_000] + revcomp_bytes(win_ref[280_000:730_000]) + win_ref[730_000:])],
        [("epha4_1mb_ref", win_ref)],
        word_length=24,
        min_length=400,
        min_similarity=85.0,
    )["warpers"][0]
    qp_s = np.zeros(512, dtype=np.float32)
    qm_s = np.zeros(512, dtype=np.float32)
    qp_s[200] = 17.0  # inside inverted B [280k, 730k)
    qm_s[200] = 3.0
    tp_s, tm_s, mask_s, _ = inv_warper_patched.warp_stranded_1d_tracks(
        qp_s, qm_s, 0, 2048, 0, 0, 512, agg="mean", minus_bp_roll=False
    )

    return {
        "zero_alphagenome_imports": script_audit,
        "toy_powerlaw_verification": toy_powerlaw,
        "live_bug1_colab_450kb_inversion": test_1b,
        "live_bug1_colab_450kb_patched_xdrop400": test_1b_patched,
        "live_bug1_theorem_tests_1a_1b_1c": {
            "theorem": "min(len(A), len(C)) > len(B) / 2 under +4/-4 drop-to-zero extension (legacy xdrop=None)",
            "test_1a_lenA_399k_lenC_200k": test_1a,
            "test_1b_lenA_280k_lenC_319k_colab_cell14": test_1b,
            "test_1c_lenA_100k_lenC_499k": test_1c,
        },
        "live_bug2_tandem_duplication_patched": {
            "ref_len": len(ref_dup),
            "qry_len": len(qry_dup),
            "primary_blocks": dup_prim,
            "events": dup_events,
            "n_tandem_duplication_events": sum(
                1 for e in dup_events if e["kind"] == "tandem_duplication"
            ),
            "n_intra_chrom_translocation_events": sum(
                1 for e in dup_events if e["kind"] == "intra_chrom_translocation"
            ),
            "clean_hg38_self_fp_tandem_dups": int(clean_self_fp_dups),
        },
        "live_bug3_multi_window_translocation_patched": {
            "n_partner_chr2_bins_mapped": int(np.sum(np.asarray(win_idx) == 1)),
            "trans_neo_contact_preserved": round(float(w_multi[2, 17]), 6),
            "trans_neo_contact_mask": int(m_multi[2, 17]),
            "trans_neo_contact_multiplicity": int(mult_multi[2, 17]),
        },
        "live_bug4_stranded_inversion_swap_patched": {
            "mapped_bins": int(np.sum(np.asarray(mask_s) == 1)),
            "swapped_q_plus_to_t_minus_max": round(float(np.max(tm_s)), 6),
            "swapped_q_minus_to_t_plus_max": round(float(np.max(tp_s)), 6),
        },
        "endogenous_false_positive_duplications": {
            "per_case": fp_dups,
            "total": int(sum(fp_dups.values())),
        },
    }


def run_section_6_colab_receipts_check(repo_root: Path) -> dict[str, Any]:
    nb_path = repo_root / "notebooks" / "evo_alphagenome_colab_t4.ipynb"
    nb = json.loads(nb_path.read_text(encoding="utf-8"))
    cells = nb.get("cells", [])
    n_null_exec = sum(1 for c in cells if c.get("execution_count") is None)
    n_empty_out = sum(1 for c in cells if len(c.get("outputs", [])) == 0)
    full_src = "\n".join("".join(c.get("source", [])) for c in cells)
    return {
        "notebook_path": str(nb_path),
        "notebook_bytes": nb_path.stat().st_size,
        "total_cells": len(cells),
        "cells_with_null_execution_count": n_null_exec,
        "cells_with_empty_outputs": n_empty_out,
        "run_local_alphagenome_pytorch_default_false": (
            "RUN_LOCAL_ALPHAGENOME_PYTORCH = False" in full_src
        ),
        "run_pillar3_api_requires_key_default_skip": (
            "ALPHAGENOME_API_KEY" in full_src and "no ALPHAGENOME_API_KEY configured" in full_src
        ),
    }


# ============================================================================
# Main Orchestrator
# ============================================================================


def run_forensic_audit(
    data_dir: Path, fig_dir: Path, repo_root: Path, n_boot_2b: int = 500, n_boot_clean: int = 2000
) -> dict[str, Any]:
    t0 = time.perf_counter()
    torch.set_num_threads(1)

    crispr_path = data_dir / "crispr_expanded_36loci_scored.parquet"
    ep_raw = pd.read_parquet(crispr_path)
    step2_json = json.loads((fig_dir / "step2_evo_pairformer_results.json").read_text())

    # Recompute strictly full-matrix 2D features from tensor_cache_10spp/*.npz
    ep_df, full_mat_parity = recompute_full_matrix_features(ep_raw, data_dir)

    # AST scan of scripts & bridge
    script_audit = inspect_evo_scripts_and_bridge(repo_root)

    # ------------------------------------------------------------------
    # Benchmark 2B & Clean Full-Matrix Baseline + Benchmark 2C (Parallel Spawn Pool)
    # ------------------------------------------------------------------
    d50 = ep_df[ep_df["abs_dist"] >= 50_000].reset_index(drop=True)
    d100 = ep_df[ep_df["abs_dist"] >= 100_000].reset_index(drop=True)
    regimes_2b = {"distal_ge_50kb": d50, "ultra_distal_ge_100kb": d100}

    model_specs_2b_ablation: dict[str, list[str]] = {
        "Epi_Dist": ["log_dist"] + CHROM_COLS,
        "Epi_PhyloP447": ["log_dist"] + CHROM_COLS + PHYLOP_1D_COLS,
        "EvoAG_REPORTED": ["log_dist"] + CHROM_COLS + PHYLOP_1D_COLS + EVO_2D_ATTN_REPORTED_COLS,
        "Epi_RawCS_Only": ["log_dist"] + CHROM_COLS + PHYLOP_1D_COLS + ["co_synteny"],
        "Epi_NoRawCS": ["log_dist"] + CHROM_COLS + PHYLOP_1D_COLS + EVO_2D_ATTN_NO_RAW_CS_COLS,
        "EvoAG_STRICT_NORM": ["log_dist"] + CHROM_COLS + PHYLOP_1D_COLS + EVO_2D_ATTN_STRICT_NORM_COLS,
        "PureDNA_2D_REPORTED": ["log_dist"] + DNA_1D_COLS + EVO_2D_ATTN_REPORTED_COLS,
        "PureDNA_2D_STRICT_NORM": ["log_dist"] + DNA_1D_COLS + EVO_2D_ATTN_STRICT_NORM_COLS,
    }
    model_specs_clean_fullmat: dict[str, list[str]] = {
        "Epi_Dist": ["log_dist"] + CHROM_COLS,
        "Epi_PhyloP447_max_p90": ["log_dist"] + CHROM_COLS + PHYLOP447_MAX_P90_COLS,
        "Epi_FullMat2D_Core": ["log_dist"] + CHROM_COLS + FULL_MAT_2D_CORE_COLS,
        "Epi_PhyloP_max_p90_plus_FullMat2D_Core": (
            ["log_dist"] + CHROM_COLS + PHYLOP447_MAX_P90_COLS + FULL_MAT_2D_CORE_COLS
        ),
        "Epi_FullMat2D_Rich": ["log_dist"] + CHROM_COLS + FULL_MAT_2D_RICH_COLS,
    }
    model_specs_2c: dict[str, list[str]] = {
        "Epi_Dist": model_specs_2b_ablation["Epi_Dist"],
        "Epi_PhyloP447": model_specs_2b_ablation["Epi_PhyloP447"],
        "EvoAG_REPORTED": model_specs_2b_ablation["EvoAG_REPORTED"],
        "EvoAG_STRICT_NORM": model_specs_2b_ablation["EvoAG_STRICT_NORM"],
    }

    # Build task lists (deduplicating Epi_Dist MLP which appears in both 2B & clean)
    cv_tasks: list[tuple[str, str, str, np.ndarray, np.ndarray, np.ndarray, int]] = []
    for rname, rdf in regimes_2b.items():
        y = rdf["regulated"].to_numpy()
        groups = rdf["chrom"].to_numpy()
        for mname, cols in model_specs_2b_ablation.items():
            cv_tasks.append((rname, "mlp", mname, rdf[cols].to_numpy(dtype=np.float64), y, groups, 42))
        for mname, cols in model_specs_clean_fullmat.items():
            if mname != "Epi_Dist":
                cv_tasks.append((rname, "mlp_clean", mname, rdf[cols].to_numpy(dtype=np.float64), y, groups, 42))
            cv_tasks.append((rname, "logreg_clean", mname, rdf[cols].to_numpy(dtype=np.float64), y, groups, 42))

    # Benchmark 2C tasks
    tr_all = ep_df[ep_df["split"] == "training_K562"]
    te_all = ep_df[ep_df["split"] == "heldout_5_cell_types"]
    tasks_2c: list[tuple[str, str, np.ndarray, np.ndarray, np.ndarray, int]] = []
    regimes_2c_df: dict[str, tuple[pd.DataFrame, pd.DataFrame]] = {}
    for rname, min_d in [("distal_ge_50kb", 50_000), ("ultra_distal_ge_100kb", 100_000)]:
        tr_sub = tr_all[tr_all["abs_dist"] >= min_d].reset_index(drop=True)
        te_sub = te_all[te_all["abs_dist"] >= min_d].reset_index(drop=True)
        regimes_2c_df[rname] = (tr_sub, te_sub)
        for mname, cols in model_specs_2c.items():
            tasks_2c.append(
                (
                    rname,
                    mname,
                    tr_sub[cols].to_numpy(dtype=np.float64),
                    tr_sub["regulated"].to_numpy(),
                    te_sub[cols].to_numpy(dtype=np.float64),
                    77,
                )
            )

    oof_results: dict[tuple[str, str, str], np.ndarray] = {}
    pred_2c_results: dict[tuple[str, str], np.ndarray] = {}

    n_workers = min(4, os.cpu_count() or 1)
    ctx = mp.get_context("spawn")
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=n_workers, mp_context=ctx, initializer=_worker_init
    ) as pool:
        futs_cv = [pool.submit(_fit_cv_worker, t) for t in cv_tasks]
        futs_2c = [pool.submit(_fit_2c_worker, t) for t in tasks_2c]
        for f in concurrent.futures.as_completed(futs_cv):
            rname, clf_t, mname, oof = f.result()
            oof_results[(rname, clf_t, mname)] = oof
        for f in concurrent.futures.as_completed(futs_2c):
            rname, mname, pred = f.result()
            pred_2c_results[(rname, mname)] = pred

    # Share Epi_Dist MLP prediction into mlp_clean cleanly
    for rname in regimes_2b:
        oof_results[(rname, "mlp_clean", "Epi_Dist")] = oof_results[(rname, "mlp", "Epi_Dist")]

    # ------------------------------------------------------------------
    # Assemble Section 1: benchmark_2b_ablation
    # ------------------------------------------------------------------
    loc_stats = (
        d50.groupby("locus")
        .agg(
            n_pairs=("regulated", "count"),
            n_pos=("regulated", "sum"),
            base_rate=("regulated", "mean"),
            mean_cs=("co_synteny", "mean"),
            std_cs=("co_synteny", "std"),
            mean_insul=("intervening_insul_drop", "mean"),
            mean_cs_z=("co_synteny_z", "mean"),
            mean_ring_z_cs=("evo_ring_z_cs", "mean"),
            mean_loc_z_cs=("evo_loc_z_cs", "mean"),
            mean_ring_z_bp=("evo_ring_z_bp", "mean"),
            mean_ring_z_insul=("evo_ring_z_insul", "mean"),
            mean_diag_z_cs=("evo_diag_z_cs", "mean"),
            mean_phylop447_max=("phyloP447way_max", "mean"),
            mean_phylop447_p90=("phyloP447way_p90", "mean"),
        )
        .reset_index()
    )

    def _spear(col: str) -> dict[str, Any]:
        r, p = stats.spearmanr(loc_stats[col], loc_stats["base_rate"])
        return {"rho": round(float(r), 4), "p_value": float(p)}

    four_tiling = FOUR_TILING_LOCI
    d50_4t = d50[d50["locus"].isin(four_tiling)]
    d50_19x = d50[d50["chrom"].isin(["chr19", "chrX"])]
    zero_var_loci = sorted(loc_stats[loc_stats["std_cs"].fillna(0.0) <= 1e-12]["locus"].tolist())

    cross_locus_confounding = {
        "n_loci_ge_50kb": int(len(loc_stats)),
        "spearman_n_pairs_vs_base_rate": _spear("n_pairs"),
        "spearman_mean_cs_vs_base_rate": _spear("mean_cs"),
        "spearman_mean_insul_vs_base_rate": _spear("mean_insul"),
        "zero_variance_cs_loci_count": len(zero_var_loci),
        "zero_variance_cs_loci": zero_var_loci,
        "four_tiling_chr19_chrX_loci": {
            "loci": sorted(four_tiling),
            "n_pairs": int(len(d50_4t)),
            "share_of_d50": round(len(d50_4t) / len(d50), 4),
            "n_pos": int(d50_4t["regulated"].sum()),
            "base_rate": round(float(d50_4t["regulated"].mean()), 4),
        },
        "all_chr19_chrX_loci": {
            "n_pairs": int(len(d50_19x)),
            "share_of_d50": round(len(d50_19x) / len(d50), 4),
            "n_pos": int(d50_19x["regulated"].sum()),
            "base_rate": round(float(d50_19x["regulated"].mean()), 4),
        },
    }

    univariate_feature_list = [
        ("H3K27ac.RPM", 1.0),
        ("intervening_insul_drop", -1.0),
        ("co_synteny", 1.0),
        ("evo_joint_enrich", 1.0),
        ("evo_ring_z_cs", 1.0),
        ("evo_ring_z_insul", 1.0),
        ("evo_loc_z_cs", 1.0),
        ("phyloP447way_mean", 1.0),
        ("phyloP447way_p90", 1.0),
        ("phyloP447way_max", 1.0),
        ("phastCons100way_mean", 1.0),
        ("phastCons100way_max", 1.0),
    ]

    bench_2b_out: dict[str, Any] = {
        "feature_counts": {
            "Epi_Dist": len(model_specs_2b_ablation["Epi_Dist"]),
            "Epi_PhyloP447": len(model_specs_2b_ablation["Epi_PhyloP447"]),
            "EvoAG_REPORTED": len(model_specs_2b_ablation["EvoAG_REPORTED"]),
            "EvoAG_STRICT_NORM": len(model_specs_2b_ablation["EvoAG_STRICT_NORM"]),
            "contains_raw_co_synteny_in_reported": script_audit["contains_raw_co_synteny"],
            "contains_raw_insul_drop_in_reported": script_audit["contains_raw_intervening_insul_drop"],
        },
        "cross_locus_confounding": cross_locus_confounding,
        "benchmark_2a_heldout_tad_from_step2_json": step2_json["benchmark_2a_heldout_tad"]["models"],
    }

    boot_pairs_2b = [
        ("EvoAG_REPORTED", "Epi_Dist"),
        ("EvoAG_REPORTED", "Epi_PhyloP447"),
        ("EvoAG_STRICT_NORM", "Epi_Dist"),
        ("EvoAG_STRICT_NORM", "Epi_PhyloP447"),
        ("Epi_NoRawCS", "Epi_PhyloP447"),
        ("Epi_RawCS_Only", "Epi_PhyloP447"),
    ]

    for rname, rdf in regimes_2b.items():
        y = rdf["regulated"].to_numpy()
        loci_arr = rdf["locus"].to_numpy()
        models_out: dict[str, Any] = {}
        for mname in model_specs_2b_ablation:
            oof = oof_results[(rname, "mlp", mname)]
            ap, roc = fast_ap_roc(y, oof)
            wl = within_locus_metrics(loci_arr, y, oof)
            models_out[mname] = {
                "pooled_auprc": round(ap, 4),
                "pooled_auroc": round(roc, 4),
                "within_locus_auprc": wl["within_locus_auprc"],
                "within_locus_auroc": wl["within_locus_auroc"],
                "n_within_loci": wl["n_within_loci"],
            }
        boots_out: dict[str, Any] = {}
        for ma, mb in boot_pairs_2b:
            boots_out[f"{ma}_vs_{mb}"] = _bootstrap_comparison(
                y,
                loci_arr,
                oof_results[(rname, "mlp", ma)],
                oof_results[(rname, "mlp", mb)],
                n_boot=n_boot_2b,
                seed=123,
            )

        univ = compute_univariate_distance_audit(rdf, univariate_feature_list)
        mlp_dist_only = step2_json["benchmark_2b_chr_cv_crispri"]["regimes"][rname]["models"][
            "Distance_Only"
        ]
        bench_2b_out[rname] = {
            "n_pairs": int(len(rdf)),
            "n_positives": int(y.sum()),
            "n_loci": int(rdf["locus"].nunique()),
            "n_chroms": int(rdf["chrom"].nunique()),
            "models": models_out,
            "bootstraps": boots_out,
            "raw_neg_log_dist_wl_auroc": univ["neg_log_dist"]["raw_wl_auroc"],
            "mlp_distance_only_wl_auroc_from_step2_json": mlp_dist_only["within_locus_auroc"],
            "univariate_distance_confounding": univ,
        }

    # ------------------------------------------------------------------
    # Assemble Section 2: benchmark_2c_leakage
    # ------------------------------------------------------------------
    def _cell_breakdown(df_sub: pd.DataFrame) -> dict[str, Any]:
        tot_n = int(len(df_sub))
        tot_pos = int(df_sub["regulated"].sum())
        per_ct = {}
        for ct in ["K562", "HCT116", "WTC11", "GM12878", "Jurkat"]:
            sub_ct = df_sub[df_sub["cell_type"] == ct]
            n_ct = int(len(sub_ct))
            p_ct = int(sub_ct["regulated"].sum())
            per_ct[ct] = {
                "n_pairs": n_ct,
                "share_of_pairs": round(n_ct / max(tot_n, 1), 4),
                "n_pos": p_ct,
                "share_of_pos": round(p_ct / max(tot_pos, 1), 4),
            }
        return {"total_pairs": tot_n, "total_pos": tot_pos, "by_cell_type": per_ct}

    tr_loci_set = set(tr_all["locus"].unique())
    te_loci_set = set(te_all["locus"].unique())
    tr_chr_set = set(tr_all["chrom"].unique())
    te_chr_set = set(te_all["chrom"].unique())
    tr_gene_set = set(tr_all["gene"].unique())
    te_gene_set = set(te_all["gene"].unique())
    tr_enh_set = set(zip(tr_all["chrom"], tr_all["chromStart"], tr_all["chromEnd"]))
    te_enh_set = set(zip(te_all["chrom"], te_all["chromStart"], te_all["chromEnd"]))

    wtc11_50 = te_all[(te_all["cell_type"] == "WTC11") & (te_all["abs_dist"] >= 50_000)]
    wtc11_adgre2 = wtc11_50[wtc11_50["locus"] == "CRISPR_ADGRE2_chr19"]

    bench_2c_out: dict[str, Any] = {
        "n_train_k562": int(len(tr_all)),
        "pos_train_k562": int(tr_all["regulated"].sum()),
        "heldout_cell_types_in_step2_json": step2_json["benchmark_2c_heldout_celltypes"][
            "heldout_cell_types"
        ],
        "split_cell_type_counts": {
            "all_pairs": _cell_breakdown(te_all),
            "distal_ge_50kb": _cell_breakdown(te_all[te_all["abs_dist"] >= 50_000]),
            "ultra_distal_ge_100kb": _cell_breakdown(te_all[te_all["abs_dist"] >= 100_000]),
        },
        "wtc11_ge_50kb_adgre2_chr19_count": int(len(wtc11_adgre2)),
        "wtc11_ge_50kb_adgre2_chr19_share": round(len(wtc11_adgre2) / max(len(wtc11_50), 1), 4),
        "overlap_with_training_k562": {
            "shared_loci": len(tr_loci_set & te_loci_set),
            "total_test_loci": len(te_loci_set),
            "test_rows_in_training_loci": int(te_all["locus"].isin(tr_loci_set).sum()),
            "test_rows_in_training_loci_share": round(
                float(te_all["locus"].isin(tr_loci_set).mean()), 4
            ),
            "shared_chroms": len(tr_chr_set & te_chr_set),
            "total_test_chroms": len(te_chr_set),
            "test_rows_in_training_chroms_share": round(
                float(te_all["chrom"].isin(tr_chr_set).mean()), 4
            ),
            "shared_genes": len(tr_gene_set & te_gene_set),
            "total_test_genes": len(te_gene_set),
            "shared_exact_enhancer_intervals": len(tr_enh_set & te_enh_set),
        },
    }

    for rname, (_, te_sub) in regimes_2c_df.items():
        yte = te_sub["regulated"].to_numpy()
        loci_te = te_sub["locus"].to_numpy()
        k562_m = (te_sub["cell_type"] == "K562").to_numpy()
        unseen_m = (te_sub["cell_type"] != "K562").to_numpy()
        m_out: dict[str, Any] = {}
        for mname in model_specs_2c:
            pred = pred_2c_results[(rname, mname)]
            ap_all, roc_all = fast_ap_roc(yte, pred)
            wl = within_locus_metrics(loci_te, yte, pred)
            ap_k562, roc_k562 = fast_ap_roc(yte[k562_m], pred[k562_m])
            ap_unseen, roc_unseen = fast_ap_roc(yte[unseen_m], pred[unseen_m])
            m_out[mname] = {
                "all_ap": round(ap_all, 4),
                "all_auroc": round(roc_all, 4),
                "wl_ap": wl["within_locus_auprc"],
                "wl_auroc": wl["within_locus_auroc"],
                "n_within_loci": wl["n_within_loci"],
                "k562_only_ap": round(ap_k562, 4),
                "k562_only_auroc": round(roc_k562, 4),
                "unseen_hct116_wtc11_ap": round(ap_unseen, 4),
                "unseen_hct116_wtc11_auroc": round(roc_unseen, 4),
            }
        bench_2c_out[rname] = {
            "n_test": int(len(te_sub)),
            "pos_test": int(yte.sum()),
            "n_unseen_hct116_wtc11": int(unseen_m.sum()),
            "pos_unseen_hct116_wtc11": int(yte[unseen_m].sum()),
            "models": m_out,
        }

    # ------------------------------------------------------------------
    # Sections 3, 4, 5, 6 (sequential after PyTorch pool exits -> Rust Rayon uses 4 cores)
    # ------------------------------------------------------------------
    step3_out = run_section_3_step3_dark_enhancers(ep_df, data_dir, fig_dir)
    step1_out = run_section_4_step1_scaling_audit(data_dir, fig_dir)
    pilot_b_out = run_section_5_pilot_b_bugs_and_proxy(data_dir, fig_dir, repo_root, script_audit)
    colab_out = run_section_6_colab_receipts_check(repo_root)

    # ------------------------------------------------------------------
    # Section 7: clean_signal_check (Table 1A-1C from iter1_2 + reconciled summary)
    # ------------------------------------------------------------------
    table_1a_leak_check = build_expanded_table_1a(d50, d100, full_mat_parity, FOUR_TILING_LOCI)

    table_1c_clean_cv: dict[str, Any] = {}
    for rname, rdf in regimes_2b.items():
        y = rdf["regulated"].to_numpy()
        loci_arr = rdf["locus"].to_numpy()
        reg_entry: dict[str, Any] = {}
        for clf_label, clf_key in [("mlp", "mlp_clean"), ("logreg_c05", "logreg_clean")]:
            preds_map = {
                mname: oof_results[(rname, clf_key, mname)] for mname in model_specs_clean_fullmat
            }
            shared_boots = _shared_cluster_bootstrap_vs_base(
                y, loci_arr, preds_map, base_key="Epi_Dist", n_boot=n_boot_clean, seed=123
            )
            clf_dict: dict[str, Any] = {}
            for mname in model_specs_clean_fullmat:
                oof = preds_map[mname]
                ap, roc = fast_ap_roc(y, oof)
                wl = within_locus_metrics(loci_arr, y, oof)
                entry_m: dict[str, Any] = {
                    "pooled_auprc": round(ap, 4),
                    "pooled_auroc": round(roc, 4),
                    "within_locus_auprc": wl["within_locus_auprc"],
                    "within_locus_auroc": wl["within_locus_auroc"],
                    "n_within_loci": wl["n_within_loci"],
                }
                if mname != "Epi_Dist":
                    entry_m["vs_epi_dist_cluster_boot"] = shared_boots[mname]
                clf_dict[mname] = entry_m
            reg_entry[clf_label] = clf_dict
        table_1c_clean_cv[rname] = reg_entry

    clean_signal_out = {
        "table_1a_cross_locus_leak_check": table_1a_leak_check,
        "evo_ring_z_cs": {
            "distal_ge_50kb": bench_2b_out["distal_ge_50kb"]["univariate_distance_confounding"][
                "evo_ring_z_cs"
            ],
            "ultra_distal_ge_100kb": bench_2b_out["ultra_distal_ge_100kb"][
                "univariate_distance_confounding"
            ]["evo_ring_z_cs"],
        },
        "phyloP447way_max": {
            "distal_ge_50kb": bench_2b_out["distal_ge_50kb"]["univariate_distance_confounding"][
                "phyloP447way_max"
            ],
            "ultra_distal_ge_100kb": bench_2b_out["ultra_distal_ge_100kb"][
                "univariate_distance_confounding"
            ]["phyloP447way_max"],
        },
        "mantel_haenszel_dark_rescue": step3_out["mantel_haenszel"],
        "strict_norm_within_locus_ap_delta_vs_epi_phylop447": {
            "distal_ge_50kb": bench_2b_out["distal_ge_50kb"]["bootstraps"][
                "EvoAG_STRICT_NORM_vs_Epi_PhyloP447"
            ],
            "ultra_distal_ge_100kb": bench_2b_out["ultra_distal_ge_100kb"]["bootstraps"][
                "EvoAG_STRICT_NORM_vs_Epi_PhyloP447"
            ],
        },
        "table_1c_full_matrix_clean_cv_b2000": table_1c_clean_cv,
    }

    # Provenance & git metadata
    def _git_cmd(args: list[str]) -> str:
        try:
            return (
                subprocess.check_output(["git", *args], cwd=str(repo_root), stderr=subprocess.DEVNULL)
                .decode("utf-8")
                .strip()
            )
        except Exception:
            return "unknown"

    input_paths = {
        "crispr_36loci": crispr_path,
        "ucsc_cons_crispri": data_dir / "ucsc_conservation_crispri.parquet",
        "ucsc_cons_gwas": data_dir / "ucsc_conservation_dark_gwas.parquet",
        "step1_json": fig_dir / "step1_scaling_results.json",
        "step2_json": fig_dir / "step2_evo_pairformer_results.json",
        "step3_json": fig_dir / "step3_dark_enhancers.json",
        "evo_ag_json": fig_dir / "evo_alphagenome_results.json",
        "colab_notebook": repo_root / "notebooks" / "evo_alphagenome_colab_t4.ipynb",
    }
    input_paths_verified = {
        k: {"path": str(p), "bytes": int(p.stat().st_size) if p.exists() else -1}
        for k, p in input_paths.items()
    }

    elapsed = time.perf_counter() - t0
    return {
        "provenance": {
            "timestamp_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "python_version": platform.python_version(),
            "torch_version": torch.__version__,
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "sklearn_version": sklearn.__version__,
            "pandas_version": pd.__version__,
            "gecko_py_backends": list(gecko_py.available_backends()),
            "cpu_count": os.cpu_count(),
            "torch_num_threads_per_worker": 1,
            "seed": 42,
            "git_branch": _git_cmd(["rev-parse", "--abbrev-ref", "HEAD"]),
            "git_head_sha": _git_cmd(["rev-parse", "--short", "HEAD"]),
            "elapsed_secs": round(elapsed, 2),
            "input_paths_verified": input_paths_verified,
        },
        "benchmark_2b_ablation": bench_2b_out,
        "benchmark_2c_leakage": bench_2c_out,
        "step3_dark_enhancers": step3_out,
        "step1_scaling_audit": step1_out,
        "pilot_b_bugs_and_proxy": pilot_b_out,
        "colab_receipts_check": colab_out,
        "clean_signal_check": clean_signal_out,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproducible forensic audit for Evo-AlphaGenome x GECKO 2")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().parent / "results" / "forensic_audit_verified.json",
        help="Output path for forensic_audit_verified.json",
    )
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=Path(os.environ.get("EVO_DATA_DIR", str(DEFAULT_ARTIFACT_ROOT / "scratch" / "evo_alphagenome_data"))),
    )
    parser.add_argument(
        "--fig-dir",
        type=Path,
        default=Path(os.environ.get("EVO_FIG_DIR", str(DEFAULT_ARTIFACT_ROOT / "evo_alphagenome_figures"))),
    )
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=Path(os.environ.get("GECKO_REPO_ROOT", str(DEFAULT_REPO_ROOT))),
    )
    args = parser.parse_args()

    result = run_forensic_audit(args.data_dir, args.fig_dir, args.repo_root)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(
        f"[forensic_audit_repro] Wrote {args.output} in {result['provenance']['elapsed_secs']}s "
        f"(2B >=50kb REPORTED={result['benchmark_2b_ablation']['distal_ge_50kb']['models']['EvoAG_REPORTED']['pooled_auprc']}, "
        f"STRICT_NORM={result['benchmark_2b_ablation']['distal_ge_50kb']['models']['EvoAG_STRICT_NORM']['pooled_auprc']}, "
        f"Sauro 1D_syn={result['step1_scaling_audit']['sauropsida_320mya_live_gecko_py']['grb_4_mean_1d_synteny_coverage']}, "
        f"Bug1 unmapped={result['pilot_b_bugs_and_proxy']['live_bug1_colab_450kb_inversion']['unmapped_bins']}/512)",
        flush=True,
    )


if __name__ == "__main__":
    main()
