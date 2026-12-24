#!/usr/bin/env python3
"""Generate publication-grade 300-DPI PDF & PNG figures for the BMC Bioinformatics GECKO 2 manuscript."""
import csv
import io
import json
import zipfile
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import numpy as np

PAPER_DIR = Path(__file__).resolve().parent
FIG_DIR = PAPER_DIR / "figures"
FIG_DIR.mkdir(exist_ok=True)

ZIP_LEGACY = Path("/home/antigravity/gecko2_paper_results.zip")
ZIP_EXPS16 = Path("/home/antigravity/upload/29e4b471-402b-40da-81e3-912497a2c31d/gecko2_paper_results_(1).zip")
ZIP_EXP7   = Path("/home/antigravity/upload/8f358bc9-b139-42e9-a276-901d493de362/gecko2_paper_results_(2).zip")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def main():
    zf_old = zipfile.ZipFile(ZIP_LEGACY)
    zf_new = zipfile.ZipFile(ZIP_EXPS16)
    zf_e7  = zipfile.ZipFile(ZIP_EXP7)

    # Merge unchanged legacy_v1 / c_fast baselines with refreshed cpu / cuda results (commit 254e719)
    e1_old = json.loads(zf_old.read("exp1_original_paper_pairwise.json"))
    e1_new = json.loads(zf_new.read("exp1_original_paper_pairwise.json"))
    e1 = {}
    for k, row_new in e1_new.items():
        merged = dict(e1_old.get(k, {}))
        merged.update(row_new)
        e1[k] = merged

    e2_rows = list(csv.DictReader(zf_new.read("exp2_all_vs_all_45pairs.csv").decode().splitlines()))
    e3_old = json.loads(zf_old.read("exp3_human_vs_chimp_24chr.json"))
    e3_new = json.loads(zf_new.read("exp3_human_vs_chimp_24chr.json"))
    e4a_rows = list(csv.DictReader(zf_new.read("exp4a_slab_memory.csv").decode().splitlines()))
    e4b_rows = list(csv.DictReader(zf_new.read("exp4b_wl_fl_sensitivity.csv").decode().splitlines()))
    e5_json = json.loads(zf_new.read("exp5_human_chimp_all_at_once.json"))
    e6_json = json.loads(zf_new.read("exp6_yeast_plants_gpu_showcase.json"))
    e7_json = json.loads(zf_e7.read("exp7_kegalign_comparison.json"))

    chr_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    chr24 = []
    for ch in chr_order:
        if ch in e3_new:
            chr24.append({
                "chr": ch,
                "cpu_wall": e3_new[ch]["cpu"]["wall_s"],
                "c_fast_wall": e3_old[ch]["c_fast"]["wall_s"],
                "cuda_wall": e3_new[ch]["cuda"]["wall_s"],
            })

    # =========================================================================
    # FIGURE 2: 4-Panel Primary Performance Overview (Exp 1, 2, 3)
    # =========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.0))

    # --- Panel A: Exp 1 (2015 Table 2 Replication, 4 kb -> 249 Mb) ---
    ax = axes[0, 0]
    ids = ["tylcv", "buchnera", "ecoli", "drosophila", "hs_pt_chr1"]
    short_names = ["TYLCV\n(4 kb)", "Buchnera\n(0.64 Mb)", "E. coli\n(5 Mb)", "Drosophila\n(20 Mb)", "HS×PT chr1\n(249 Mb)"]
    x = np.arange(len(ids))

    pub_2015 = [0.36, 1.60, 17.20, 48.72, 11848.15]
    ax.plot(x, pub_2015, marker="D", linestyle=":", color="#7f8c8d", linewidth=1.6, markersize=5.5,
            label="GECKO v1 (2015 published)")

    for b, lbl, col, mk, ls in [
        ("legacy_v1", "Legacy GECKO v1 (Colab, disk)", "#95a5a6", "s", "--"),
        ("c_fast",    "C gecko_fast (-march=native)",  "#e67e22", "^", "-"),
        ("cpu",       "GECKO 2 Rust CPU (2 vCPUs)",    "#2980b9", "o", "-"),
        ("cuda",      "GECKO 2 CUDA (Tesla T4)",       "#27ae60", "*", "-"),
    ]:
        ys = [e1[i][b]["wall_s"] if (b in e1[i] and e1[i][b].get("ok")) else np.nan for i in ids]
        ms = 9.0 if mk == "*" else 6.0
        ax.plot(x, ys, marker=mk, linestyle=ls, color=col, linewidth=2.0, markersize=ms, label=lbl)

    dros_sp = e1["drosophila"]["legacy_v1"]["wall_s"] / e1["drosophila"]["cuda"]["wall_s"]
    chr1_pub_sp = 11848.15 / e1["hs_pt_chr1"]["cuda"]["wall_s"]
    chr1_cpu_sp = e1["hs_pt_chr1"]["cpu"]["wall_s"] / e1["hs_pt_chr1"]["cuda"]["wall_s"]
    ax.annotate(f"{dros_sp:.0f}× vs v1\n(0 B disk)", xy=(3, e1["drosophila"]["cuda"]["wall_s"]),
                xytext=(2.05, 0.055), fontsize=7.8, fontweight="bold", color="#1e8449",
                arrowprops=dict(arrowstyle="->", color="#1e8449", lw=1.0))
    ax.annotate(f"{chr1_pub_sp:,.0f}× vs 2015 v1\n{chr1_cpu_sp:.1f}× vs Rust CPU",
                xy=(4, e1["hs_pt_chr1"]["cuda"]["wall_s"]),
                xytext=(2.82, 0.13), fontsize=7.6, fontweight="bold", color="#1e8449",
                arrowprops=dict(arrowstyle="->", color="#1e8449", lw=1.0))

    ax.set_yscale("log")
    ax.set_ylim(0.005, 45000)
    ax.set_xticks(x); ax.set_xticklabels(short_names)
    ax.set_ylabel("Wall Time (s, log scale)")
    ax.set_title("(A) Original 2015 Table 2 Replication (4 kb → 249 Mb)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # --- Panel B: Exp 2 (45-Pair Mammalian Chr1 All-vs-All vs 2015 Table 4) ---
    ax = axes[0, 1]
    cu_tot = sum(float(r["cuda_wall_s"]) for r in e2_rows)
    labels = ["GECKO 2\nCUDA (T4)", "GECKO v1\n(2015 cached)", "MUMmer\n(2015 HPC)", "Gepard\n(2015 HPC)", "LASTZ\n(2015)"]
    vals   = [cu_tot, 142954.0, 558360.0, 576889.0, 4752315.0]
    cols   = ["#27ae60", "#7f8c8d", "#95a5a6", "#aeb6bf", "#566573"]
    bars = ax.bar(labels, vals, color=cols, edgecolor="black", linewidth=0.6, width=0.62)
    ax.set_yscale("log")
    ax.set_ylim(20, 4.5e7)
    ax.set_ylabel("Total Wall Time for 45 Pairs (s, log scale)")
    ax.set_title("(B) 10-Species Mammalian Chr1 All-vs-All (45 Pairs)")
    ax.grid(True, axis="y", which="both", alpha=0.22)
    for bar, v in zip(bars, vals):
        if v < 3600:
            txt = f"{v:.1f} s\n({v/60:.2f} min)"
        elif v < 172800:
            txt = f"{v/3600:.1f} h\n({v/cu_tot:,.0f}×)"
        else:
            txt = f"{v/86400:.1f} d\n({v/cu_tot:,.0f}×)"
        ax.text(bar.get_x() + bar.get_width()/2, v * 1.32, txt, ha="center", va="bottom",
                fontsize=7.8, fontweight="bold", color="#1e8449" if v == cu_tot else "#2c3e50")

    # --- Panel C: Exp 3 (Full 24-Chromosome Human x Chimp Scaling) ---
    ax = axes[1, 0]
    xc = np.arange(len(chr24))
    cpu_tot3 = sum(r["cpu_wall"] for r in chr24)
    cf_tot3  = sum(r["c_fast_wall"] for r in chr24)
    cu_tot3  = sum(r["cuda_wall"] for r in chr24)
    cu_stream2 = e5_json["mode_5a"]["cuda_2streams"]["wall_s"]
    ax.plot(xc, [r["c_fast_wall"] for r in chr24], marker="^", color="#e67e22", lw=1.5, ms=4.5, ls="--",
            label=f"C gecko_fast ({cf_tot3:.1f} s total)")
    ax.plot(xc, [r["cpu_wall"] for r in chr24], marker="o", color="#2980b9", lw=1.7, ms=4.5,
            label=f"GECKO 2 Rust CPU ({cpu_tot3:.1f} s total)")
    ax.plot(xc, [r["cuda_wall"] for r in chr24], marker="*", color="#27ae60", lw=1.9, ms=7.0,
            label=f"GECKO 2 CUDA T4 ({cu_tot3:.1f} s, {cpu_tot3/cu_tot3:.1f}×; {cu_stream2:.1f} s streamed)")
    ax.set_yscale("log")
    ax.set_ylim(0.25, 120)
    ax.set_xticks(xc)
    ax.set_xticklabels([r["chr"].replace("chr", "") for r in chr24], rotation=45)
    ax.set_xlabel("Chromosome (Human GRCh38.p14 × Chimp Clint_PTRv2)")
    ax.set_ylabel("Wall Time (s, log scale)")
    ax.set_title("(C) Full 24-Chromosome Whole-Genome Scaling (3.09 Gb × 2.83 Gb)")
    ax.grid(True, which="both", alpha=0.22)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.6)

    # --- Panel D: Exp 2 Subset (HS chr1 x 9 Mammals: Same-Machine CPU vs CUDA) ---
    ax = axes[1, 1]
    hs_rows = [r for r in e2_rows if r["q"] == "HS"]
    sp_labels = [r["r"] for r in hs_rows]
    xd = np.arange(len(sp_labels))
    w = 0.37
    cpu_v = [float(r["cpu_wall_s"]) for r in hs_rows]
    cu_v  = [float(r["cuda_wall_s"]) for r in hs_rows]
    ax.bar(xd - w/2, cpu_v, width=w, color="#2980b9", edgecolor="black", lw=0.5, label="GECKO 2 Rust CPU (2 vCPUs)")
    ax.bar(xd + w/2, cu_v,  width=w, color="#27ae60", edgecolor="black", lw=0.5, label="GECKO 2 CUDA (Tesla T4)")
    for i, (cv, gv) in enumerate(zip(cpu_v, cu_v)):
        ax.text(i, max(cv, gv) + 0.9, f"{cv/gv:.1f}×", ha="center", va="bottom",
                fontsize=7.8, fontweight="bold", color="#1e8449")
    ax.set_xticks(xd); ax.set_xticklabels(sp_labels)
    ax.set_ylim(0, max(cpu_v) * 1.22)
    ax.set_xlabel("Target Mammalian Chromosome 1 (vs. Homo sapiens chr1)")
    ax.set_ylabel("Wall Time (s)")
    ax.set_title("(D) Same-Machine CPU vs. CUDA Across 9 Mammals (2015 Fig. 2)")
    ax.grid(True, axis="y", alpha=0.22)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    plt.tight_layout(pad=1.4)
    plt.savefig(FIG_DIR / "gecko2_paper_figures.pdf", bbox_inches="tight")
    plt.savefig(FIG_DIR / "gecko2_paper_figures.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 3: 2-Panel (10x10 All-vs-All CUDA Matrix + Disk/RAM Resource Comparison)
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.9), gridspec_kw={"width_ratios": [1.15, 1.0]})

    # --- Panel A: 10x10 All-vs-All CUDA Runtime Heatmap ---
    codes = ["HS", "PT", "MM", "PA", "GG", "MMU", "RN", "BT", "CF", "SS"]
    mat = np.full((10, 10), np.nan)
    lookup = {(r["q"], r["r"]): float(r["cuda_wall_s"]) for r in e2_rows}
    for i, a in enumerate(codes):
        for j, b in enumerate(codes):
            if j > i and (a, b) in lookup:
                mat[i, j] = lookup[(a, b)]
    im = ax1.imshow(mat, cmap="YlGnBu", vmin=0.5, vmax=2.2)
    for i in range(10):
        for j in range(10):
            if not np.isnan(mat[i, j]):
                val = mat[i, j]
                ax1.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=6.9,
                         color="white" if val > 1.65 else "#1c2833", fontweight="bold")
            elif i == j:
                ax1.text(j, i, "—", ha="center", va="center", fontsize=8, color="#bdc3c7")
    ax1.set_xticks(range(10)); ax1.set_xticklabels(codes)
    ax1.set_yticks(range(10)); ax1.set_yticklabels(codes)
    ax1.spines["top"].set_visible(True); ax1.spines["right"].set_visible(True)
    ax1.set_title(f"(A) 10-Species Chr1 All-vs-All CUDA Wall Time (s) — Total: {cu_tot:.1f} s")
    cbar = plt.colorbar(im, ax=ax1, fraction=0.046, pad=0.04)
    cbar.set_label("Wall Time (s)")

    # --- Panel B: Legacy v1 Temp Disk Explosion vs GECKO 2 Host RSS ---
    ds_lbls = ["TYLCV\n(4 kb)", "Buchnera\n(0.64 Mb)", "E. coli\n(5 Mb)", "Drosophila\n(20 Mb)", "HS×PT chr1\n(249 Mb)"]
    xb = np.arange(len(ds_lbls))
    w = 0.25
    v1_wr  = [e1[i]["legacy_v1"]["total_written_mib"] if "legacy_v1" in e1[i] and e1[i]["legacy_v1"].get("ok") else np.nan for i in ids]
    cpu_r  = [e1[i]["cpu"]["rss_mib"] for i in ids]
    cu_r   = [e1[i]["cuda"]["rss_mib"] for i in ids]

    ax2.bar(xb - w, v1_wr, width=w, color="#c0392b", alpha=0.85, edgecolor="black", lw=0.5, label="Legacy v1 Total Disk Written (MiB)")
    ax2.bar(xb,     cpu_r, width=w, color="#2980b9", alpha=0.85, edgecolor="black", lw=0.5, label="GECKO 2 Rust CPU Peak RSS (MiB)")
    ax2.bar(xb + w, cu_r,  width=w, color="#27ae60", alpha=0.85, edgecolor="black", lw=0.5, label="GECKO 2 CUDA Peak Host RSS (MiB)")
    ax2.set_yscale("log")
    ax2.set_ylim(0.4, 25000)
    ax2.set_xticks(xb); ax2.set_xticklabels(ds_lbls)
    ax2.set_ylabel("Memory / Temp Disk Footprint (MiB, log)")
    ax2.set_title("(B) Legacy v1 Disk I/O Amplification vs. GECKO 2 Host RAM")
    ax2.grid(True, axis="y", which="both", alpha=0.22)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)

    ax2.set_xlim(-0.55, 5.10)
    ax2.text(3 - w, v1_wr[3] * 1.25, "7.3 GiB\ndisk", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#922b21")
    ax2.text(4, cpu_r[4] * 1.28, f"{cpu_r[4]/1024:.2f} GiB\n0 B disk", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#1f618d")
    ax2.annotate(f"{cu_r[4]:.0f} MiB\n({cpu_r[4]/cu_r[4]:.1f}× less)", xy=(4 + w, cu_r[4]), xytext=(4 + w + 0.30, cu_r[4] * 2.5),
                 ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#1e8449",
                 arrowprops=dict(arrowstyle="->", color="#1e8449", lw=0.9))

    plt.tight_layout(pad=1.4)
    plt.savefig(FIG_DIR / "gecko2_allvsall_resources.pdf", bbox_inches="tight")
    plt.savefig(FIG_DIR / "gecko2_allvsall_resources.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 4: 2-Panel Experiment 4 Ablations (4A Slab Memory + 4B WL x FL)
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.7), gridspec_kw={"width_ratios": [1.0, 1.15]})

    # --- Panel A: Ablation 4A (Zero-Spill Slab Memory Scaling on HS x PT chr1) ---
    budgets = ["512M", "1G", "2G", "4G"]
    b_map = {(r["backend"], r["mem_budget"]): r for r in e4a_rows}
    cpu_rss = [float(b_map[("cpu", b)]["rss_mib"]) for b in budgets]
    cu_rss  = [float(b_map[("cuda", b)]["rss_mib"]) for b in budgets]
    cpu_wt  = [float(b_map[("cpu", b)]["wall_s"]) for b in budgets]
    cu_wt   = [float(b_map[("cuda", b)]["wall_s"]) for b in budgets]

    xa = np.arange(len(budgets))
    w = 0.34
    ax1.bar(xa - w/2, cpu_rss, width=w, color="#2980b9", alpha=0.80, edgecolor="black", lw=0.5,
            label="Rust CPU Peak RSS (MiB)")
    ax1.bar(xa + w/2, cu_rss,  width=w, color="#27ae60", alpha=0.80, edgecolor="black", lw=0.5,
            label="CUDA T4 Peak Host RSS (MiB)")
    ax1.set_xticks(xa); ax1.set_xticklabels(budgets)
    ax1.set_xlabel("Host RAM Budget (-m) on HS×PT chr1 (0 B temp disk, 100.0% exact)")
    ax1.set_ylabel("Peak Host RSS (MiB)")
    ax1.set_ylim(0, 1750)
    ax1.grid(True, axis="y", alpha=0.22)
    ax1.set_title("(A) Ablation 4A: Zero-Spill Global-FL Slab Memory Scaling")

    ax1_r = ax1.twinx()
    ax1_r.plot(xa, cpu_wt, marker="o", ls="--", color="#1f618d", lw=2.0, ms=6.0, label="Rust CPU Wall (s)")
    ax1_r.plot(xa, cu_wt,  marker="*", ls="-",  color="#1e8449", lw=2.0, ms=8.5, label="CUDA T4 Wall (s)")
    ax1_r.set_ylabel("Wall Time (s)")
    ax1_r.set_ylim(0, 50)
    ax1_r.spines["top"].set_visible(False)

    sp_512 = cpu_wt[0] / cu_wt[0]
    ax1_r.annotate(f"{sp_512:.1f}× faster\n({cu_wt[0]:.2f} s vs {cpu_wt[0]:.1f} s)",
                   xy=(0, cu_wt[0]), xytext=(0.75, 16),
                   fontsize=7.5, fontweight="bold", color="#1e8449",
                   bbox=dict(boxstyle="round,pad=0.25", fc="#eafaf1", ec="#27ae60", lw=0.7),
                   arrowprops=dict(arrowstyle="->", color="#1e8449", lw=1.0, connectionstyle="arc3,rad=-0.12"))
    ax1.annotate("165,910 HSPs\n(100.0% invariant)", xy=(0 - w/2, cpu_rss[0]), xytext=(0.05, 1340),
                 fontsize=7.4, fontweight="bold", color="#1f618d",
                 arrowprops=dict(arrowstyle="->", color="#1f618d", lw=0.9))

    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1_r.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="upper right", frameon=True, framealpha=0.92, fontsize=7.2)

    # --- Panel B: Ablation 4B ((WL, FL) Sensitivity Frontier on Drosophila 2R x 3) ---
    wls = [12, 16, 24, 32]
    m4b = {(int(r["wl"]), int(r["fl"])): r for r in e4b_rows}
    fl20_sp   = [float(m4b[(wl, 20)]["cpu_wall_s"]) / float(m4b[(wl, 20)]["cuda_wall_s"]) for wl in wls]
    fl100_sp  = [float(m4b[(wl, 100)]["cpu_wall_s"]) / float(m4b[(wl, 100)]["cuda_wall_s"]) for wl in wls]
    fl1000_sp = [float(m4b[(wl, 1000)]["cpu_wall_s"]) / float(m4b[(wl, 1000)]["cuda_wall_s"]) for wl in wls]
    fl20_comp = [float(m4b[(wl, 20)]["cpu_compute_s"]) / float(m4b[(wl, 20)]["cuda_compute_s"]) for wl in wls]
    hsps_hi   = ["11.0k–13.4k\nHSPs", "9.8k–11.2k\nHSPs", "5.7k–6.0k\nHSPs", "3.5k\nHSPs"]

    xb = np.arange(len(wls))
    wb = 0.25
    b1 = ax2.bar(xb - wb, fl20_sp,   width=wb, color="#27ae60", edgecolor="black", lw=0.5, label="FL = 20 (Wall Speedup)")
    b2 = ax2.bar(xb,      fl100_sp,  width=wb, color="#2ecc71", edgecolor="black", lw=0.5, label="FL = 100 (Wall Speedup)")
    b3 = ax2.bar(xb + wb, fl1000_sp, width=wb, color="#1e8449", edgecolor="black", lw=0.5, label="FL = 1,000 (Wall Speedup)")
    ax2.plot(xb - wb, fl20_comp, marker="D", ls="None", color="#d35400", ms=5.5, zorder=5,
             label="FL = 20 Compute Speedup")

    for b_idx, (bars, vals) in enumerate([(b1, fl20_sp), (b2, fl100_sp), (b3, fl1000_sp)]):
        for i, (bar, v) in enumerate(zip(bars, vals)):
            tx = bar.get_x() + bar.get_width()/2
            ty = v + 0.30
            ha = "center"
            if b_idx == 0 and abs(fl20_comp[i] - v) < 1.1:
                tx -= 0.11
                ty = v + 0.10
                ha = "right"
            ax2.text(tx, ty, f"{v:.1f}×", ha=ha, va="bottom",
                     fontsize=7.0, fontweight="bold", color="#1c2833")
    ax2.text(0 - wb, fl20_comp[0] + 0.55, f"{fl20_comp[0]:.1f}× comp", ha="center", va="bottom",
             fontsize=7.4, fontweight="bold", color="#d35400")
    for i, htxt in enumerate(hsps_hi):
        if i > 0:
            ax2.text(i, 6.8, htxt, ha="center", va="bottom", fontsize=7.2, color="#566573",
                     bbox=dict(boxstyle="round,pad=0.22", fc="#f8f9f9", ec="#d5d8dc", lw=0.6))
        else:
            ax2.text(0.55, 16.5, "WL=12: 3.8× more HSPs\n(13,414; 100.0% exact)", ha="left", va="center",
                     fontsize=7.4, fontweight="bold", color="#1e8449",
                     bbox=dict(boxstyle="round,pad=0.28", fc="#eafaf1", ec="#27ae60", lw=0.7))

    ax2.set_xticks(xb); ax2.set_xticklabels([f"WL = {wl}" for wl in wls])
    ax2.set_xlabel("Seed Word Length (D. melanogaster 2R × D. pseudoobscura 3, 20 Mb)")
    ax2.set_ylabel("CUDA T4 Speedup over Rust CPU (×)")
    ax2.set_ylim(0, 20.5)
    ax2.grid(True, axis="y", alpha=0.22)
    ax2.set_title("(B) Ablation 4B: Dense Short-Seed & Frequency-Limit Frontier")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.4)

    plt.tight_layout(pad=1.4)
    plt.savefig(FIG_DIR / "gecko2_ablations.pdf", bbox_inches="tight")
    plt.savefig(FIG_DIR / "gecko2_ablations.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 5: Eukaryotic Multi-Genome GPU Showcase + 3 Synteny Dotplots (Exp 5 & 6)
    # =========================================================================
    fig = plt.figure(figsize=(13.2, 8.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[0.95, 1.35], hspace=0.34, wspace=0.14)

    ax_top = fig.add_subplot(gs[0, :])
    suites = [
        "Yeast Clade\n(6 spp., 15 pairs,\n71 Mb, k=16)",
        "Arabidopsis Clade\n(4 gen., 6 pairs,\n621 Mb, k=20)",
        "Oryza sativa Rice\n(4 cv., 6 pairs,\n1.53 Gb, k=28)",
        "Human × Chimp\n(24 chrs matched,\n5.92 Gb, k=32)",
    ]
    cpu_times = [
        e6_json["yeast_saccharomyces"]["runs"]["cpu_all"]["wall_s"],
        e6_json["plant_arabidopsis"]["runs"]["cpu_all"]["wall_s"],
        e6_json["plant_oryza_rice"]["runs"]["cpu_1pair_sample"]["wall_s"] * 6.0,
        cpu_tot3,
    ]
    cu1_times = [
        e6_json["yeast_saccharomyces"]["runs"]["cuda_1stream"]["wall_s"],
        e6_json["plant_arabidopsis"]["runs"]["cuda_1stream"]["wall_s"],
        e6_json["plant_oryza_rice"]["runs"]["cuda_1stream"]["wall_s"],
        e5_json["mode_5a"]["cuda_1stream"]["wall_s"],
    ]
    cu2_times = [
        e6_json["yeast_saccharomyces"]["runs"]["cuda_2streams"]["wall_s"],
        e6_json["plant_arabidopsis"]["runs"]["cuda_2streams"]["wall_s"],
        e6_json["plant_oryza_rice"]["runs"]["cuda_2streams"]["wall_s"],
        e5_json["mode_5a"]["cuda_2streams"]["wall_s"],
    ]
    xt = np.arange(len(suites))
    wt = 0.25
    ax_top.bar(xt - wt, cpu_times, width=wt, color="#2980b9", edgecolor="black", lw=0.5, label="GECKO 2 Rust CPU (2 vCPUs)")
    ax_top.bar(xt,      cu1_times, width=wt, color="#2ecc71", edgecolor="black", lw=0.5, label="GECKO 2 CUDA T4 (1 stream)")
    ax_top.bar(xt + wt, cu2_times, width=wt, color="#1e8449", edgecolor="black", lw=0.5, label="GECKO 2 CUDA T4 (2 streams)")
    ax_top.set_yscale("log")
    ax_top.set_ylim(0.45, 1600)
    ax_top.set_xticks(xt); ax_top.set_xticklabels(suites)
    ax_top.set_ylabel("Total Wall Time (s, log)")
    ax_top.set_title("(A) Multi-Species Eukaryotic All-vs-All & Streaming Whole-Genome GPU Throughput (Experiments 5A & 6)")
    ax_top.grid(True, axis="y", which="both", alpha=0.22)
    ax_top.legend(loc="upper left", frameon=True, framealpha=0.92, ncol=3, fontsize=8.0)

    for i in range(len(suites)):
        best_cu = min(cu1_times[i], cu2_times[i])
        sp = cpu_times[i] / best_cu
        est_tag = "*" if i == 2 else ""
        ax_top.text(i - wt, cpu_times[i] * 1.18, f"{cpu_times[i]:.1f}s{est_tag}", ha="center", va="bottom",
                    fontsize=7.6, color="#1f618d", fontweight="bold")
        best_x = (i + wt) if cu2_times[i] < cu1_times[i] else i
        ax_top.text(best_x, best_cu * 1.24, f"{best_cu:.2f}s\n({sp:.1f}×)", ha="center", va="bottom",
                    fontsize=7.6, color="#1e8449", fontweight="bold")

    dot_specs = [
        ("exp6_yeast_saccharomyces_S_cerevisiae-S_paradoxus.png",
         "(B) S. cerevisiae × S. paradoxus\n(12.2 Mb, 16 chrs; 15,745 HSPs)"),
        ("exp6_plant_arabidopsis_A_thaliana_ColCC-A_thaliana_Ler0.png",
         "(C) A. thaliana Col-CC × Ler-0\n(142 Mb, 5 chrs; 590,634 HSPs)"),
        ("exp6_plant_oryza_rice_Osativa_Nipponbare-Osativa_R498.png",
         "(D) O. sativa Nipponbare × R498\n(391 Mb, 12 chrs; 546,271 HSPs)"),
    ]
    for col_idx, (fname, title) in enumerate(dot_specs):
        ax_d = fig.add_subplot(gs[1, col_idx])
        img = mpimg.imread(io.BytesIO(zf_new.read(fname)))
        ax_d.imshow(img)
        ax_d.set_xticks([]); ax_d.set_yticks([])
        for sp_name in ("top", "right", "left", "bottom"):
            ax_d.spines[sp_name].set_visible(True)
            ax_d.spines[sp_name].set_color("#bdc3c7")
            ax_d.spines[sp_name].set_linewidth(0.7)
        ax_d.set_title(title, fontsize=9.0, fontweight="bold", pad=6)

    plt.savefig(FIG_DIR / "gecko2_eukaryote_showcase.pdf", bbox_inches="tight")
    plt.savefig(FIG_DIR / "gecko2_eukaryote_showcase.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # FIGURE 6: Experiment 7 — Head-to-Head GPU HSP Benchmark (GECKO 2 CUDA vs KegAlign)
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.45), gridspec_kw={"width_ratios": [1.35, 1.0, 1.0]})

    ds_keys = ["drosophila", "hs_pt_chr1_sm", "hs_mmu_chr1_sm"]
    ds_short = [
        "Drosophila\n2R × 3\n(21 × 20 Mb)",
        "Human × Chimp\nchr1 (SM)\n(249 × 228 Mb)",
        "Human × Mouse\nchr1 (SM)\n(249 × 195 Mb)",
    ]
    xd = np.arange(len(ds_keys))

    # --- Panel A: Wall Time (log scale) across Regimes A, C, and KegAlign Default ---
    ax = axes[0]
    w7 = 0.16
    g2_a20  = [e7_json[k]["A_gecko2_matched_fl20"]["wall_s"]  for k in ds_keys]
    g2_a100 = [e7_json[k]["A_gecko2_matched_fl100"]["wall_s"] for k in ds_keys]
    keg_a   = [e7_json[k]["A_kegalign_matched"]["wall_s"]     for k in ds_keys]
    g2_c20  = [e7_json[k]["C_gecko2_ts1_k3000_fl20"]["wall_s"] for k in ds_keys]
    keg_b   = [e7_json[k]["B_kegalign_default"]["wall_s"]     for k in ds_keys]
    keg_b_to = [not e7_json[k]["B_kegalign_default"].get("ok", False) for k in ds_keys]

    ax.bar(xd - 2*w7, g2_a20,  width=w7, color="#1e8449", edgecolor="black", lw=0.5, label="GECKO 2 A (matched, FL=20)")
    ax.bar(xd - w7,   g2_a100, width=w7, color="#2ecc71", edgecolor="black", lw=0.5, label="GECKO 2 A (matched, FL=100)")
    ax.bar(xd,        keg_a,   width=w7, color="#e67e22", edgecolor="black", lw=0.5, label="KegAlign A (matched, T=0)")
    ax.bar(xd + w7,   g2_c20,  width=w7, color="#2980b9", edgecolor="black", lw=0.5, label="GECKO 2 C (T=1, ts=1, FL=20)")
    b_kb = ax.bar(xd + 2*w7, keg_b, width=w7, color="#c0392b", edgecolor="black", lw=0.5, label="KegAlign Default (T=1)")
    for i, (bar, is_to) in enumerate(zip(b_kb, keg_b_to)):
        if is_to:
            bar.set_hatch("///")
            bar.set_facecolor("#e74c3c")
            ax.text(bar.get_x() + bar.get_width()/2, keg_b[i] * 1.15, ">600s\n(TO)",
                    ha="center", va="bottom", fontsize=6.8, fontweight="bold", color="#922b21")
        else:
            ax.text(bar.get_x() + bar.get_width()/2, keg_b[i] * 1.15, f"{keg_b[i]:.1f}s",
                    ha="center", va="bottom", fontsize=6.8, color="#922b21")

    for i in range(len(ds_keys)):
        sp_a = keg_a[i] / g2_a20[i]
        ax.text(xd[i] - 2.18*w7, g2_a20[i] * 1.15, f"{g2_a20[i]:.2f}s", ha="center", va="bottom",
                fontsize=6.3, fontweight="bold", color="#1e8449")
        ax.text(xd[i], keg_a[i] * 1.16, f"{keg_a[i]:.1f}s\n({sp_a:.1f}×)", ha="center", va="bottom",
                fontsize=6.6, fontweight="bold", color="#a04000")

    ax.axhline(600, color="#c0392b", linestyle=":", linewidth=0.9, alpha=0.65)
    ax.set_yscale("log")
    ax.set_ylim(0.22, 2600)
    ax.set_xticks(xd); ax.set_xticklabels(ds_short)
    ax.set_ylabel("GPU HSP Wall Time (s, log)")
    ax.set_title("(A) Runtime: GECKO 2 CUDA vs. KegAlign")
    ax.grid(True, axis="y", which="both", alpha=0.22)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.6)

    # --- Panel B: Peak Host RAM (RSS) & VRAM Comparison (Regime A Matched) ---
    ax = axes[1]
    wm = 0.20
    g2_rss  = [e7_json[k]["A_gecko2_matched_fl20"]["rss_mib"]       for k in ds_keys]
    keg_rss = [e7_json[k]["A_kegalign_matched"]["rss_mib"]          for k in ds_keys]
    g2_vram = [e7_json[k]["A_gecko2_matched_fl20"]["peak_vram_mib"] for k in ds_keys]
    keg_vram = [e7_json[k]["A_kegalign_matched"]["peak_vram_mib"]   for k in ds_keys]

    ax.bar(xd - 1.5*wm, g2_rss,   width=wm, color="#27ae60", edgecolor="black", lw=0.5, label="GECKO 2 Host RSS")
    ax.bar(xd - 0.5*wm, keg_rss,  width=wm, color="#e67e22", edgecolor="black", lw=0.5, label="KegAlign Host RSS")
    ax.bar(xd + 0.5*wm, g2_vram,  width=wm, color="#1f618d", edgecolor="black", lw=0.5, label="GECKO 2 Peak VRAM")
    ax.bar(xd + 1.5*wm, keg_vram, width=wm, color="#922b21", edgecolor="black", lw=0.5, label="KegAlign Peak VRAM")

    for i in range(len(ds_keys)):
        rss_ratio = keg_rss[i] / g2_rss[i]
        x_off = -0.95*wm if i == 0 else -0.55*wm
        ax.text(xd[i] + x_off, keg_rss[i] + 95, f"{rss_ratio:.1f}×\nRAM", ha="center", va="bottom",
                fontsize=6.7, fontweight="bold", color="#a04000")

    ax.set_ylim(0, 4450)
    ax.set_xticks(xd); ax.set_xticklabels(ds_short)
    ax.set_ylabel("Peak Memory Footprint (MiB)")
    ax.set_title("(B) Host RAM & VRAM (Regime A)")
    ax.grid(True, axis="y", alpha=0.22)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.7)

    # --- Panel C: Query Coverage (%) Across Sensitivity Regimes ---
    ax = axes[2]
    wc = 0.19
    cov_b   = [e7_json[k]["B_gecko2_default"]["query_cov_pct"]       for k in ds_keys]
    cov_a20 = [e7_json[k]["A_gecko2_matched_fl20"]["query_cov_pct"]  for k in ds_keys]
    cov_ka  = [e7_json[k]["A_kegalign_matched"]["query_cov_pct"]     for k in ds_keys]
    cov_c20 = [e7_json[k]["C_gecko2_ts1_k3000_fl20"]["query_cov_pct"] for k in ds_keys]

    ax.bar(xd - 1.5*wc, cov_b,   width=wc, color="#95a5a6", edgecolor="black", lw=0.5, label="GECKO 2 Default (exact k)")
    ax.bar(xd - 0.5*wc, cov_a20, width=wc, color="#27ae60", edgecolor="black", lw=0.5, label="GECKO 2 A (w12s18, T=0)")
    ax.bar(xd + 0.5*wc, cov_ka,  width=wc, color="#e67e22", edgecolor="black", lw=0.5, label="KegAlign A (w12s18, T=0)")
    ax.bar(xd + 1.5*wc, cov_c20, width=wc, color="#2980b9", edgecolor="black", lw=0.5, label="GECKO 2 C (w12s18, T=1)")

    # Annotate exact percentages cleanly with zero overlap
    for i in range(len(ds_keys)):
        if i == 0:
            ax.text(xd[i] - 0.5*wc, cov_a20[i] + 1.4, f"{cov_a20[i]:.1f}%", ha="center", va="bottom",
                    fontsize=6.4, fontweight="bold", color="#1e8449", rotation=90)
            ax.text(xd[i] + 0.5*wc, cov_ka[i] + 1.4, f"{cov_ka[i]:.1f}%", ha="center", va="bottom",
                    fontsize=6.4, color="#a04000", rotation=90)
            ax.text(xd[i] + 1.5*wc, cov_c20[i] + 1.4, f"{cov_c20[i]:.1f}%", ha="center", va="bottom",
                    fontsize=6.4, fontweight="bold", color="#1f618d", rotation=90)
        elif i == 2:
            ax.text(xd[i] - 0.5*wc, cov_a20[i] + 1.5, f"{cov_a20[i]:.2f}%", ha="center", va="bottom",
                    fontsize=6.4, fontweight="bold", color="#1e8449", rotation=90)
            ax.text(xd[i] + 0.5*wc, cov_ka[i] + 1.5, f"{cov_ka[i]:.2f}%", ha="center", va="bottom",
                    fontsize=6.4, color="#a04000", rotation=90)
            ax.text(xd[i] + 1.5*wc, cov_c20[i] + 1.5, f"{cov_c20[i]:.2f}%", ha="center", va="bottom",
                    fontsize=6.4, fontweight="bold", color="#1f618d", rotation=90)
        else:
            ax.text(xd[i] - 0.5*wc, cov_a20[i] + 1.4, f"{cov_a20[i]:.1f}%", ha="center", va="bottom",
                    fontsize=6.5, fontweight="bold", color="#1e8449")
            ax.text(xd[i] + 0.5*wc, cov_ka[i] + 1.4, f"{cov_ka[i]:.1f}%", ha="center", va="bottom",
                    fontsize=6.4, color="#a04000", rotation=90)
            ax.text(xd[i] + 1.5*wc, cov_c20[i] + 1.4, f"{cov_c20[i]:.1f}%", ha="center", va="bottom",
                    fontsize=6.5, fontweight="bold", color="#1f618d")

    ax.set_ylim(0, 92)
    ax.set_xticks(xd); ax.set_xticklabels(ds_short)
    ax.set_ylabel("Query Sequence Coverage (%)")
    ax.set_title("(C) Sensitivity: Query Coverage (%)")
    ax.grid(True, axis="y", alpha=0.22)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.5)

    plt.tight_layout(pad=1.2)
    plt.savefig(FIG_DIR / "gecko2_kegalign_benchmark.pdf", bbox_inches="tight")
    plt.savefig(FIG_DIR / "gecko2_kegalign_benchmark.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    print("Generated all 5 publication figures in paper/figures/:")
    for p in sorted(FIG_DIR.glob("gecko2_*")):
        print(f"  {p.name:38s} {p.stat().st_size:8,d} B")


if __name__ == "__main__":
    main()
