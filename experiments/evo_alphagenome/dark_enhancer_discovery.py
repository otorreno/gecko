"""Step 3 — Systematic "Dark Enhancer / Dark GRB" Biological Discovery Scan.

Tests the central biological hypothesis on 100% real human data:
  Do distal human enhancers (>=50 kb) that are INVISIBLE to state-of-the-art 1D conservation
  (UCSC `phyloP100way` AND Zoonomia 447-mammal `phyloP447way`) — because their TF binding sites
  underwent rapid 1D motif turnover — remain identifiable via GECKO 2's 2D pairwise co-synteny
  because purifying selection preserves the overarching 2D regulatory basin?

Outputs:
  - 2x2 Quadrant causal hit-rate analysis (1D Zoonomia PhyloP447way x 2D GECKO 2 Co-Synteny)
  - Quantitative rescue of strictly 1D-invisible causal CRISPRi enhancers
  - Verified catalog of named real human "Dark Enhancers" (CRISPRi-validated + GWAS-linked dELS)
  - Publication Figure 7 (`fig7_dark_enhancer_discovery.png`) + `step3_dark_enhancers.json`
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score, roc_curve

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_breakthrough_data import fetch_ucsc_conservation_for_intervals  # noqa: E402

DATA_DIR = Path(
    os.environ.get(
        "EVO_DATA_DIR",
        "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/e6a52987-eb2e-4954-9273-2c26a84b842c/scratch/evo_alphagenome_data",
    )
)
OUT_DIR = Path(
    os.environ.get(
        "EVO_OUT_DIR",
        "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/e6a52987-eb2e-4954-9273-2c26a84b842c/evo_alphagenome_figures",
    )
)
TENSOR_CACHE_DIR = DATA_DIR / "tensor_cache_10spp"
OUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 150,
    }
)


def scan_gwas_dark_ccres(manifest: dict[str, Any]) -> list[dict[str, Any]]:
    """Scan all 36 real human loci for distal ENCODE enhancers (dELS) overlapping real NHGRI-EBI
    GWAS Catalog disease/trait SNPs that sit inside unbroken 2D syntenic regulatory basins
    (high GECKO 2 co-synteny to anchor genes / TSS bins) while exhibiting low 1D base conservation.
    """
    candidates: list[dict[str, Any]] = []

    for loc in manifest["all_loci"]:
        lname = loc["name"]
        l_dir = DATA_DIR / "loci" / lname
        ann_path = l_dir / "ucsc_annotations.json"
        meta_path = l_dir / "metadata.json"
        npz_path = TENSOR_CACHE_DIR / f"{lname}.npz"
        if not (ann_path.exists() and meta_path.exists() and npz_path.exists()):
            continue
        meta = json.loads(meta_path.read_text())
        ann = json.loads(ann_path.read_text())
        arrs = np.load(npz_path)

        ccres = [c for c in ann.get("ccres", []) if "enhD" in c.get("label", "") or "dELS" in c.get("label", "")]
        gwas = ann.get("gwas", [])
        if not ccres or not gwas:
            continue

        ch = meta["chrom"]
        ls = int(meta["start"])
        cs = arrs["co_synteny"]
        bp = arrs["breakpoint_separation"]
        lk = arrs["same_chrom_linked"]
        dir1d = arrs["direct_conservation"]
        n = cs.shape[0]

        # Build anchor TSS bins from locus anchor_genes (if present) or promoter-like cCREs (prom / PLS).
        anchors: list[tuple[str, int]] = []
        for gname, ginfo in meta.get("anchor_genes", {}).items():
            if "tss" in ginfo:
                anchors.append((gname, int(ginfo["tss"])))
        if not anchors:
            # Use locus symbol + PLS cCREs closest to center.
            pls = [c for c in ann.get("ccres", []) if "prom" in c.get("label", "") or "PLS" in c.get("label", "")]
            g_lbl = lname.replace("CRISPR_", "").split("_")[0]
            for p in pls[:6]:
                anchors.append((f"{g_lbl}_PLS", (int(p["start"]) + int(p["end"])) // 2))

        if not anchors:
            continue

        # Index GWAS SNPs by coordinate for O(log G) lookup around each distal enhancer (+-500 bp).
        gwas_sorted = sorted(gwas, key=lambda g: g["start"])
        g_starts = np.array([g["start"] for g in gwas_sorted], dtype=np.int64)

        for c in ccres:
            cs_bp, ce_bp = int(c["start"]), int(c["end"])
            lo = int(np.searchsorted(g_starts, cs_bp - 500, side="left"))
            hi = int(np.searchsorted(g_starts, ce_bp + 500, side="right"))
            if hi <= lo:
                continue
            hits = gwas_sorted[lo:hi]
            e_mid = (cs_bp + ce_bp) // 2
            eb = int(np.clip((e_mid - ls) // 2048, 0, n - 1))
            if float(dir1d[eb]) > 0.35:
                continue

            # Find best distal (>=50 kb) syntenically locked anchor gene!
            best_anchor = None
            for gname, tss in anchors:
                dist = abs(e_mid - tss)
                if dist < 50_000 or dist > 1_500_000:
                    continue
                pb = int(np.clip((tss - ls) // 2048, 0, n - 1))
                c_val = float(cs[eb, pb])
                b_val = float(bp[eb, pb])
                if c_val >= 0.78 and b_val <= 0.05:
                    if best_anchor is None or c_val > best_anchor[2]:
                        best_anchor = (gname, dist, c_val, float(lk[eb, pb]), b_val)

            if best_anchor is not None:
                traits = sorted({h["trait"] for h in hits if h.get("trait")})
                rsids = sorted({h["rsid"] for h in hits if h.get("rsid")})
                candidates.append(
                    {
                        "locus": lname,
                        "chrom": ch,
                        "start": cs_bp,
                        "end": ce_bp,
                        "ccre_id": c["name"],
                        "anchor_gene": best_anchor[0],
                        "dist_kb": round(best_anchor[1] / 1000.0, 1),
                        "co_synteny": round(best_anchor[2], 4),
                        "same_chrom_linked": round(best_anchor[3], 4),
                        "bp_sep": round(best_anchor[4], 4),
                        "gecko_1d_direct": round(float(dir1d[eb]), 4),
                        "gwas_rsids": rsids[:4],
                        "gwas_traits": traits[:4],
                    }
                )

    # Deduplicate by ccre_id and verify exact UCSC Zoonomia PhyloP447way for the top 45 candidates!
    dedup: dict[str, dict[str, Any]] = {}
    for item in sorted(candidates, key=lambda d: (-d["co_synteny"], d["gecko_1d_direct"], -d["dist_kb"])):
        if item["ccre_id"] not in dedup:
            dedup[item["ccre_id"]] = item
    top_cands = list(dedup.values())[:45]

    if top_cands:
        ivs = [(c["chrom"], c["start"], c["end"]) for c in top_cands]
        cons_df = fetch_ucsc_conservation_for_intervals(
            ivs, DATA_DIR / "ucsc_conservation_dark_gwas.parquet"
        )
        cmap = {
            (str(r["chrom"]), int(r["start"]), int(r["end"])): r
            for r in cons_df.to_dict("records")
        }
        verified = []
        for c in top_cands:
            u = cmap.get((c["chrom"], c["start"], c["end"]), {})
            p447 = float(u.get("phyloP447way_mean", np.nan))
            p100 = float(u.get("phyloP100way_mean", np.nan))
            c["phyloP447way_mean"] = round(p447, 4) if np.isfinite(p447) else None
            c["phyloP100way_mean"] = round(p100, 4) if np.isfinite(p100) else None
            # Keep strictly confirmed 1D-dark enhancers (Zoonomia PhyloP447way <= 0.50!).
            if np.isfinite(p447) and p447 <= 0.50:
                verified.append(c)
        return verified
    return []


def main() -> None:
    print("=== Step 3: Dark Enhancer / Dark GRB Biological Discovery Scan ===", flush=True)
    ep_df = pd.read_parquet(DATA_DIR / "crispr_expanded_36loci_scored.parquet")
    manifest = json.loads((DATA_DIR / "breakthrough_loci_manifest.json").read_text())

    # Focus on distal Enhancer-Promoter pairs (>=50 kb) with valid real Zoonomia PhyloP447way scores!
    dist_df = ep_df[(ep_df["abs_dist"] >= 50_000) & ep_df["phyloP447way_mean"].notna()].copy()
    print(
        f"[cohort] Distal (>=50 kb) real CRISPRi pairs with Zoonomia PhyloP447way: "
        f"n={len(dist_df)}, pos={int(dist_df['regulated'].sum())}",
        flush=True,
    )

    # 1. 2x2 Quadrant Analysis:
    #    1D Conservation Axis: Zoonomia `phyloP447way_mean` > 0.50 (conserved) vs <= 0.50 (1D-Dark / neutral-or-fast-evolving!)
    #    2D Synteny Axis: GECKO 2 `co_synteny` >= 0.75 (2D-Locked) vs < 0.75 (2D-Broken/Unstable)
    p447_thr = 0.50
    cs_thr = 0.75
    dist_df["high_1d"] = dist_df["phyloP447way_mean"] > p447_thr
    dist_df["high_2d"] = dist_df["co_synteny"] >= cs_thr

    quads: dict[str, dict[str, Any]] = {}
    for q_key, h1, h2, label in [
        ("low1d_low2d", False, False, "Low 1D (<=0.5) & Low 2D (<0.75)"),
        ("high1d_low2d", True, False, "High 1D (>0.5) & Low 2D (<0.75)"),
        ("low1d_high2d_DARK", False, True, "DARK: Low 1D (<=0.5) & High 2D (>=0.75)"),
        ("high1d_high2d", True, True, "High 1D (>0.5) & High 2D (>=0.75)"),
    ]:
        sub = dist_df[(dist_df["high_1d"] == h1) & (dist_df["high_2d"] == h2)]
        n_q = int(len(sub))
        p_q = int(sub["regulated"].sum())
        rate = p_q / max(n_q, 1)
        quads[q_key] = {
            "label": label,
            "n_pairs": n_q,
            "n_pos": p_q,
            "hit_rate_pct": round(rate * 100.0, 2),
        }
        print(f"  [quad] {label:42s}: {p_q:3d}/{n_q:4d} ({rate*100:5.2f}% causal hit rate)", flush=True)

    # Fisher exact test: DARK (low1d_high2d) vs Background (low1d_low2d) strictly inside 1D-dark enhancers!
    dark_df = dist_df[~dist_df["high_1d"]].copy()
    tbl_dark = [
        [quads["low1d_high2d_DARK"]["n_pos"], quads["low1d_high2d_DARK"]["n_pairs"] - quads["low1d_high2d_DARK"]["n_pos"]],
        [quads["low1d_low2d"]["n_pos"], quads["low1d_low2d"]["n_pairs"] - quads["low1d_low2d"]["n_pos"]],
    ]
    or_dark, p_fisher_dark = stats.fisher_exact(tbl_dark, alternative="greater")
    print(
        f"\n[DARK RESCUE] Strictly inside 1D-invisible enhancers (Zoonomia PhyloP447way <= {p447_thr}, "
        f"n={len(dark_df)}, pos={int(dark_df['regulated'].sum())}): "
        f"High 2D Co-Synteny Fisher OR={or_dark:.2f}x, p={p_fisher_dark:.2e}!",
        flush=True,
    )

    # 2. Quantitative ROC & Mann-Whitney rescue strictly inside 1D-invisible enhancers!
    dark_metrics: dict[str, Any] = {
        "threshold_phyloP447way": p447_thr,
        "threshold_co_synteny": cs_thr,
        "n_dark_pairs": int(len(dark_df)),
        "n_dark_positives": int(dark_df["regulated"].sum()),
        "dark_fraction_of_all_distal_pos": round(
            float(dark_df["regulated"].sum()) / max(float(dist_df["regulated"].sum()), 1.0), 4
        ),
        "fisher_odds_ratio_high2d_vs_low2d": round(float(or_dark), 3),
        "fisher_p_value": float(p_fisher_dark),
        "feature_rescue_auroc": {},
    }

    y_dark = dark_df["regulated"].to_numpy()
    for col, sign, alt in [
        ("phyloP447way_mean", 1.0, "greater"),
        ("phyloP100way_mean", 1.0, "greater"),
        ("co_synteny", 1.0, "greater"),
        ("co_synteny_z", 1.0, "greater"),
        ("evo_joint_enrich", 1.0, "greater"),
        ("evo_row_enrich", 1.0, "greater"),
        ("intervening_insul_drop", -1.0, "less"),
    ]:
        sub_v = dark_df[dark_df[col].notna()]
        if len(sub_v) >= 20 and sub_v["regulated"].sum() >= 5:
            p_v = sub_v[sub_v["regulated"] == 1][col]
            n_v = sub_v[sub_v["regulated"] == 0][col]
            _, pv = stats.mannwhitneyu(p_v, n_v, alternative=alt)
            auc = float(roc_auc_score(sub_v["regulated"], sign * sub_v[col]))
            dark_metrics["feature_rescue_auroc"][col] = {
                "pos_mean": round(float(p_v.mean()), 4),
                "neg_mean": round(float(n_v.mean()), 4),
                "auroc": round(auc, 4),
                "p_value": float(pv),
            }
            print(f"  [dark-rescue] {col:26s} | AUROC={auc:.4f} | p={pv:.2e}", flush=True)

    # 3. Verified Catalog of Real Experimentally Validated CRISPRi "Dark Human Enhancers"!
    # Criteria: regulated==1, abs_dist>=50kb, phyloP447way_mean<=0.50, co_synteny>=0.75
    dark_pos = dark_df[(dark_df["regulated"] == 1) & (dark_df["co_synteny"] >= cs_thr)].copy()
    dark_pos = dark_pos.sort_values(["co_synteny", "abs_dist"], ascending=[False, False])
    verified_crispri_dark: list[dict[str, Any]] = []
    for rec in dark_pos.to_dict("records"):
        verified_crispri_dark.append(
            {
                "locus": rec["locus"],
                "gene": rec["gene"],
                "cell_type": rec["cell_type"],
                "split": rec["split"],
                "enhancer_hg38": f"{rec['chrom']}:{int(rec['chromStart'])}-{int(rec['chromEnd'])}",
                "dist_kb": round(float(rec["abs_dist"]) / 1000.0, 1),
                "crispri_effect_size": round(float(rec["effect_size"]), 4),
                "phyloP447way_mean": round(float(rec["phyloP447way_mean"]), 3),
                "phyloP100way_mean": round(float(rec["phyloP100way_mean"]), 3) if pd.notna(rec["phyloP100way_mean"]) else None,
                "co_synteny": round(float(rec["co_synteny"]), 4),
                "same_chrom_linked": round(float(rec["same_chrom_linked"]), 4),
                "bp_sep": round(float(rec["breakpoint_separation"]), 4),
                "evo_loc_z_cs": round(float(rec["evo_loc_z_cs"]), 2),
            }
        )
    print(f"\n[catalog] Verified experimentally active CRISPRi Dark Enhancers: {len(verified_crispri_dark)}", flush=True)
    for item in verified_crispri_dark[:12]:
        print(
            f"  * {item['gene']:8s} ({item['cell_type']:6s}) {item['enhancer_hg38']:28s} "
            f"d={item['dist_kb']:6.1f}kb | eff={item['crispri_effect_size']:+.3f} "
            f"| phyloP447={item['phyloP447way_mean']:+.3f} | CoSyn={item['co_synteny']:.3f}",
            flush=True,
        )

    # 4. Scan across all 36 loci for GWAS-associated ENCODE distal enhancers (dELS) in Dark GRBs!
    print("\n[gwas-scan] Scanning 36 loci for GWAS-linked ENCODE dELS Dark Disease Enhancers...", flush=True)
    gwas_dark = scan_gwas_dark_ccres(manifest)
    print(f"  -> Confirmed {len(gwas_dark)} GWAS-linked 1D-dark (PhyloP447way <= 0.50) & 2D-locked (>=0.78) dELS!", flush=True)
    for g in gwas_dark[:10]:
        print(
            f"  * {g['ccre_id']} ({g['chrom']}:{g['start']}-{g['end']}) -> {g['anchor_gene']} "
            f"({g['dist_kb']}kb) | PhyloP447={g['phyloP447way_mean']} | CoSyn={g['co_synteny']} "
            f"| GWAS={g['gwas_rsids'][:2]} {g['gwas_traits'][:1]}",
            flush=True,
        )

    # 5. Publication Figure 7: Dark Enhancer Discovery!
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.6))

    # Panel A: 1D Zoonomia PhyloP447way vs. 2D GECKO 2 Co-Synteny Scatter highlighting the DARK ZONE!
    neg_d = dist_df[dist_df["regulated"] == 0]
    pos_d = dist_df[dist_df["regulated"] == 1]
    axes[0].fill_between([-2.5, p447_thr], cs_thr, 1.12, color="#0f766e", alpha=0.11, zorder=0)
    axes[0].axvline(p447_thr, color="#475569", ls="--", lw=1.1)
    axes[0].axhline(cs_thr, color="#0f766e", ls="--", lw=1.1)
    axes[0].scatter(
        neg_d["phyloP447way_mean"].clip(-2.2, 4.5),
        neg_d["co_synteny"],
        s=11,
        c="#94a3b8",
        alpha=0.35,
        label=f"Non-functional (n={len(neg_d)})",
    )
    axes[0].scatter(
        pos_d[pos_d["high_1d"]]["phyloP447way_mean"].clip(-2.2, 4.5),
        pos_d[pos_d["high_1d"]]["co_synteny"],
        s=34,
        c="#f59e0b",
        edgecolors="#78350f",
        lw=0.6,
        zorder=3,
        label="Conserved Causal (1D+)",
    )
    dark_pos_plot = pos_d[~pos_d["high_1d"]]
    axes[0].scatter(
        dark_pos_plot["phyloP447way_mean"].clip(-2.2, 4.5),
        dark_pos_plot["co_synteny"],
        s=44,
        c="#dc2626",
        edgecolors="white",
        lw=0.7,
        zorder=4,
        label=f"DARK Causal Enhancers (n={len(dark_pos_plot)})",
    )
    # Annotate 4 distinct top verified Dark Enhancers cleanly fanned into empty whitespace!
    annotated_genes: set[str] = set()
    label_targets = [
        (-1.85, 1.055),
        (1.05, 1.055),
        (1.55, 0.945),
        (1.65, 0.845),
    ]
    ann_i = 0
    for rec in dark_pos.to_dict("records"):
        if rec["gene"] not in annotated_genes and ann_i < 4:
            annotated_genes.add(rec["gene"])
            tx, ty = label_targets[ann_i]
            px = max(-2.1, float(rec["phyloP447way_mean"]))
            py = float(rec["co_synteny"])
            axes[0].annotate(
                f"{rec['gene']} ({rec['abs_dist']/1e3:.0f}kb)",
                xy=(px, py),
                xytext=(tx, ty),
                fontsize=7.3,
                fontweight="bold",
                color="#991b1b",
                arrowprops=dict(arrowstyle="->", color="#991b1b", lw=0.75, shrinkA=1, shrinkB=3),
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#fecaca", alpha=0.92),
            )
            ann_i += 1
    axes[0].text(
        -2.10,
        0.86,
        "DARK ZONE\n(1D-Blind,\n2D-Locked)",
        fontsize=7.4,
        fontweight="bold",
        color="#0f766e",
        va="center",
    )
    axes[0].set_xlim(-2.2, 4.6)
    axes[0].set_ylim(-0.02, 1.12)
    axes[0].set_xlabel("1D Zoonomia PhyloP447way Mean Score")
    axes[0].set_ylabel("2D GECKO 2 Co-Synteny C(enh, TSS)")
    axes[0].set_title("A. Distal CRISPRi Enhancers (>=50 kb): 1D vs. 2D", fontweight="bold", fontsize=9.8)
    axes[0].legend(loc="lower right", fontsize=7.2, frameon=True, framealpha=0.90)

    # Panel B: 2x2 Quadrant Causal Hit Rate Bar Chart!
    q_order = ["low1d_low2d", "high1d_low2d", "low1d_high2d_DARK", "high1d_high2d"]
    q_lbls = ["Low 1D\nLow 2D\n(Background)", "High 1D\nLow 2D\n(1D Only)", "Low 1D\nHigh 2D\n(DARK)", "High 1D\nHigh 2D\n(Both)"]
    q_clrs = ["#94a3b8", "#0284c7", "#dc2626", "#0f766e"]
    q_rates = [quads[k]["hit_rate_pct"] for k in q_order]
    q_ns = [f"{quads[k]['n_pos']}/{quads[k]['n_pairs']}" for k in q_order]
    bars = axes[1].bar(range(4), q_rates, color=q_clrs, width=0.62, alpha=0.92)
    for b, r_val, n_str in zip(bars, q_rates, q_ns):
        axes[1].text(
            b.get_x() + b.get_width() / 2,
            r_val + 0.35,
            f"{r_val:.1f}%\n({n_str})",
            ha="center",
            va="bottom",
            fontsize=8.0,
            fontweight="bold",
        )
    axes[1].set_xticks(range(4))
    axes[1].set_xticklabels(q_lbls, fontsize=8.3)
    axes[1].set_ylim(0, max(q_rates) * 1.32 + 1.0)
    axes[1].set_ylabel("Causal CRISPRi Enhancer Hit Rate (%)")
    axes[1].set_title(
        f"B. 2D Rescue of 1D-Dark Enhancers (OR={or_dark:.1f}×, p={p_fisher_dark:.1e})",
        fontweight="bold",
        fontsize=9.5,
    )

    # Panel C: ROC curves strictly inside 1D-invisible enhancers (PhyloP447way <= 0.50)!
    roc_specs = [
        ("co_synteny", "2D GECKO 2 Co-Synteny C(i,j)", 1.0, "#0f766e", "-"),
        ("intervening_insul_drop", "2D Intervening Insul. Drop", -1.0, "#dc2626", "-"),
        ("evo_joint_enrich", "2D Evo-Attn Length-Inv.", 1.0, "#7c3aed", "--"),
        ("co_synteny_z", "2D Within-Locus Co-Synteny (z)", 1.0, "#f59e0b", "--"),
        ("phyloP447way_mean", "1D Zoonomia PhyloP447way", 1.0, "#0284c7", ":"),
        ("phyloP100way_mean", "1D UCSC PhyloP100way", 1.0, "#64748b", ":"),
    ]
    for col, lbl, sign, clr, ls in roc_specs:
        sub_v = dark_df[dark_df[col].notna()]
        fpr, tpr, _ = roc_curve(sub_v["regulated"], sign * sub_v[col])
        auc = roc_auc_score(sub_v["regulated"], sign * sub_v[col])
        axes[2].plot(fpr, tpr, ls=ls, color=clr, lw=2.0, label=f"{lbl} (AUC={auc:.3f})")
    axes[2].plot([0, 1], [0, 1], "k:", lw=0.8)
    axes[2].set_xlabel("False Positive Rate")
    axes[2].set_ylabel("True Positive Rate")
    axes[2].set_title(
        f"C. Inside 1D-Blind Enhancers (n={len(dark_df)}, pos={int(dark_df['regulated'].sum())})",
        fontweight="bold",
        fontsize=9.5,
    )
    axes[2].legend(loc="lower right", fontsize=7.1, frameon=False)

    fig.tight_layout()
    fig7_path = OUT_DIR / "fig7_dark_enhancer_discovery.png"
    fig.savefig(fig7_path, bbox_inches="tight")
    plt.close(fig)

    out_payload = {
        "quadrants": quads,
        "dark_rescue_stats": dark_metrics,
        "verified_crispri_dark_enhancers_count": len(verified_crispri_dark),
        "verified_crispri_dark_enhancers_top25": verified_crispri_dark[:25],
        "gwas_dark_ccres_count": len(gwas_dark),
        "gwas_dark_ccres_top25": gwas_dark[:25],
        "figure": str(fig7_path),
    }
    out_json = OUT_DIR / "step3_dark_enhancers.json"
    out_json.write_text(json.dumps(out_payload, indent=2))
    print(f"\n[done] Step 3 saved -> {out_json} and {fig7_path}", flush=True)


if __name__ == "__main__":
    main()
