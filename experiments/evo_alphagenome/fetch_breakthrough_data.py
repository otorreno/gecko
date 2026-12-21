"""Download and cache the expanded real biological datasets for the 3-step Evo-AlphaGenome
scientific breakthrough study:

1. Expanded 36-locus 10-species real human/vertebrate cohort (~2,500-4,000+ ENCODE-rE2G CRISPRi
   pairs across 15+ human chromosomes and 5 cell types, including ~85-100 ultra-distal >=100 kb
   positives and heldout_5_cell_types).
2. Deep 32-species vertebrate phylogeny (6 Mya Chimp -> 435 Mya Spotted Gar / Zebrafish, spanning
   all 4 placental superorders, marsupials, monotreme, birds, reptiles, amphibian, and fish) for
   8 landmark scaling-law and evolutionary-turnover loci.
3. Real UCSC gold-standard 1D conservation baselines (`phyloP100way`, Zoonomia `phyloP447way`,
   `phastCons100way`) for every unique CRISPRi enhancer, plus `encodeCcreCombined` distal
   enhancers and `gwasCatalog` disease/trait associations across all 36 loci.

Reuses all previously cached sequences so downloads are incremental and resumable.
"""

from __future__ import annotations

import concurrent.futures
import gzip
import json
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

# Reuse battle-tested Ensembl / UCSC download helpers from fetch_real_data.py.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_real_data import (  # noqa: E402
    UCSC,
    VERTEBRATE_PANEL,
    _get_json,
    download_locus_bundle,
    fetch_crispr_benchmarks,
    fetch_ensembl_seq_chunked,
    resolve_orthologous_regions,
)

DATA_DIR = Path(
    os.environ.get(
        "EVO_DATA_DIR",
        "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/e6a52987-eb2e-4954-9273-2c26a84b842c/scratch/evo_alphagenome_data",
    )
)

# 32 phylogenetically stratified vertebrate species spanning 6 Mya -> 435 Mya!
# Tuple: (ensembl_species, short_name, divergence_mya, phylo_weight, clade)
VERTEBRATE_PANEL_32: list[tuple[str, str, float, float, str]] = [
    # Primates (6-74 Mya)
    ("pan_troglodytes", "chimp", 6.0, 0.15, "primate"),
    ("gorilla_gorilla", "gorilla", 9.0, 0.20, "primate"),
    ("pongo_abelii", "orangutan", 15.0, 0.25, "primate"),
    ("macaca_mulatta", "macaque", 29.0, 0.40, "primate"),
    ("callithrix_jacchus", "marmoset", 43.0, 0.55, "primate"),
    ("microcebus_murinus", "mouse_lemur", 74.0, 0.75, "primate"),
    # Glires: Rodentia + Lagomorpha (87-90 Mya)
    ("mus_musculus", "mouse", 90.0, 0.90, "glires"),
    ("rattus_norvegicus", "rat", 90.0, 0.75, "glires"),
    ("cavia_porcellus", "guinea_pig", 90.0, 0.85, "glires"),
    ("ictidomys_tridecemlineatus", "squirrel", 90.0, 0.90, "glires"),
    ("oryctolagus_cuniculus", "rabbit", 87.0, 0.90, "glires"),
    # Laurasiatheria (~94-96 Mya)
    ("canis_lupus_familiaris", "dog", 95.0, 0.95, "laurasiatheria"),
    ("felis_catus", "cat", 95.0, 0.90, "laurasiatheria"),
    ("bos_taurus", "cow", 95.0, 0.95, "laurasiatheria"),
    ("sus_scrofa", "pig", 95.0, 0.95, "laurasiatheria"),
    ("ovis_aries", "sheep", 95.0, 0.85, "laurasiatheria"),
    ("equus_caballus", "horse", 95.0, 0.95, "laurasiatheria"),
    ("myotis_lucifugus", "bat", 95.0, 1.00, "laurasiatheria"),
    ("erinaceus_europaeus", "hedgehog", 95.0, 1.00, "laurasiatheria"),
    # Afrotheria + Xenarthra (~100-105 Mya: deepest placental roots!)
    ("loxodonta_africana", "elephant", 102.0, 1.25, "afrotheria_xenarthra"),
    ("dasypus_novemcinctus", "armadillo", 102.0, 1.25, "afrotheria_xenarthra"),
    ("echinops_telfairi", "tenrec", 102.0, 1.20, "afrotheria_xenarthra"),
    # Marsupialia + Monotremata (160-180 Mya)
    ("monodelphis_domestica", "opossum", 160.0, 1.50, "marsupial_monotreme"),
    ("sarcophilus_harrisii", "tasmanian_devil", 160.0, 1.45, "marsupial_monotreme"),
    ("ornithorhynchus_anatinus", "platypus", 180.0, 1.65, "marsupial_monotreme"),
    # Sauropsida: Birds + Reptiles (~320 Mya)
    ("gallus_gallus", "chicken", 320.0, 2.00, "sauropsida"),
    ("taeniopygia_guttata", "zebra_finch", 320.0, 1.90, "sauropsida"),
    ("anolis_carolinensis", "anole_lizard", 320.0, 2.00, "sauropsida"),
    ("chrysemys_picta_bellii", "painted_turtle", 320.0, 2.00, "sauropsida"),
    # Amphibia + Ray-finned Fish (350-435 Mya)
    ("xenopus_tropicalis", "xenopus", 352.0, 2.25, "amphibia_fish"),
    ("lepisosteus_oculatus", "spotted_gar", 435.0, 2.50, "amphibia_fish"),
    ("danio_rerio", "zebrafish", 435.0, 2.25, "amphibia_fish"),
]

SCALING_LOCI_NAMES = [
    "SHH_ZRS_GRB",
    "PAX6_SIMO_GRB",
    "IRX3_FTO_GRB",
    "EPHA4_LIMB_TAD",
    "MYC_PVT1_SE",
    "GATA2_RPN1_SE",
    "CRISPR_HBB_chr11",
    "OR5_CLUSTER_CTRL",
]


def select_additional_crispr_loci(
    crispr_df: pd.DataFrame,
    existing_loci: list[dict[str, Any]],
    n_new: int = 18,
) -> list[dict[str, Any]]:
    """Select high-yield distal (>=50 kb and >=100 kb) ENCODE-rE2G CRISPRi windows across diverse
    human chromosomes that complement our 18 already-cached loci.
    """
    df = crispr_df.copy()
    df["abs_d"] = df["distanceToTSS"].abs()

    # Build candidate windows anchored on every regulated gene with distal positives.
    # Always include an expanded MYC 2.4 Mb window (chr8:127.25-129.65 Mb) that captures all
    # 20 ultra-distal MYC super-enhancers (>=100 kb)!
    selected: list[dict[str, Any]] = []
    myc_ext = {
        "name": "CRISPR_MYC_EXT_chr8",
        "category": "crispri_distal_locus",
        "chrom": "chr8",
        "ensembl_chrom": "8",
        "start": 127_250_000,
        "end": 129_650_000,
        "anchor_genes": {},
        "description": "Extended 2.4 Mb MYC distal enhancer desert (20 CRISPRi positives >=100 kb)",
    }
    selected.append(myc_ext)

    # Track occupied intervals (excluding MYC_PVT1_SE since CRISPR_MYC_EXT_chr8 supersedes it for CRISPRi).
    occupied = [
        (l["chrom"], int(l["start"]), int(l["end"]))
        for l in existing_loci
        if l["name"] != "MYC_PVT1_SE"
    ]
    occupied.append((myc_ext["chrom"], myc_ext["start"], myc_ext["end"]))

    # Group CRISPRi positives by gene and propose centered 1.31-2.20 Mb windows around each gene's
    # regulatory neighborhood.
    candidates: list[tuple[float, dict[str, Any]]] = []
    pos_df = df[df["Regulated"].astype(bool)]
    for (chrom, gene), gpos in pos_df.groupby(["chrom", "measuredGeneSymbol"]):
        if chrom == "chr8" and gene == "MYC":
            continue
        p_min = int(min(gpos["chromStart"].min(), gpos["startTSS"].min()))
        p_max = int(max(gpos["chromEnd"].max(), gpos["endTSS"].max()))
        mid = (p_min + p_max) // 2
        # Span enough to enclose all positives + 250 kb flanks, clamped to [1.05 Mb, 2.20 Mb].
        span = min(2_200_000, max(1_310_720, (p_max - p_min) + 500_000))
        # Round to multiple of 2048 bp for crisp bin alignment.
        span = (span // 2048) * 2048
        w_start = max(0, ((mid - span // 2) // 2048) * 2048)
        w_end = w_start + span

        # Score how many CRISPRi pairs & distal positives fall cleanly inside [w_start, w_end].
        sub = df[
            (df["chrom"] == chrom)
            & (df["chromStart"] >= w_start)
            & (df["chromEnd"] <= w_end)
            & (df["startTSS"] >= w_start)
            & (df["endTSS"] <= w_end)
        ]
        n_pos = int(sub["Regulated"].sum())
        n_neg = int(len(sub) - n_pos)
        if n_pos < 2 or len(sub) < 4:
            continue
        n_50 = int(sub[sub["abs_d"] >= 50_000]["Regulated"].sum())
        n_100 = int(sub[sub["abs_d"] >= 100_000]["Regulated"].sum())
        has_heldout = int((sub["split"] == "heldout_5_cell_types").any())
        # Prioritize ultra-distal >=100 kb and >=50 kb positives + cell-type diversity.
        score = 5.0 * n_100 + 2.5 * n_50 + 0.6 * n_pos + 1.5 * has_heldout + 0.004 * min(n_neg, 400)
        safe_gene = "".join(c if c.isalnum() else "_" for c in str(gene))
        candidates.append(
            (
                score,
                {
                    "name": f"CRISPR_{safe_gene}_{chrom}",
                    "category": "crispri_distal_locus",
                    "chrom": str(chrom),
                    "ensembl_chrom": str(chrom).replace("chr", ""),
                    "start": w_start,
                    "end": w_end,
                    "anchor_genes": {},
                    "crispr_n_pairs": int(len(sub)),
                    "crispr_n_pos": n_pos,
                    "crispr_n_pos_50kb": n_50,
                    "crispr_n_pos_100kb": n_100,
                    "description": (
                        f"ENCODE-rE2G locus around {gene} ({len(sub)} pairs, "
                        f"{n_pos} pos, {n_50} >=50kb, {n_100} >=100kb)"
                    ),
                },
            )
        )

    candidates.sort(key=lambda x: -x[0])
    seen_names = {l["name"] for l in existing_loci} | {l["name"] for l in selected}

    for _sc, cand in candidates:
        if len(selected) >= n_new:
            break
        if cand["name"] in seen_names:
            continue
        ch, s, e = cand["chrom"], cand["start"], cand["end"]
        # Reject heavy overlaps (>250 kb) with already-chosen loci.
        overlaps = any(
            och == ch and (min(e, oe) - max(s, os_)) > 250_000
            for och, os_, oe in occupied
        )
        if overlaps:
            continue
        selected.append(cand)
        seen_names.add(cand["name"])
        occupied.append((ch, s, e))

    return selected


def upgrade_locus_to_32_species(
    base_locus_dir: Path,
    out_32_dir: Path,
    panel32: list[tuple[str, str, float, float, str]] = VERTEBRATE_PANEL_32,
) -> Path:
    """Upgrade an already-cached 10-species locus to the full 32-species vertebrate panel
    (6 Mya -> 435 Mya), symlinking/reusing the 10 cached FASTAs and fetching only the 22 new
    species from Ensembl REST.
    """
    out_32_dir.mkdir(parents=True, exist_ok=True)
    meta32_path = out_32_dir / "metadata_32spp.json"
    if meta32_path.exists():
        return out_32_dir

    base_meta = json.loads((base_locus_dir / "metadata.json").read_text())
    existing_by_sp = {sp["short_name"]: sp for sp in base_meta.get("species", [])}
    missing_panel = [
        (ens, short, mya, w)
        for ens, short, mya, w, _clade in panel32
        if short not in existing_by_sp
    ]
    clade_map = {short: clade for _ens, short, _mya, _w, clade in panel32}
    weight_map = {short: w for _ens, short, _mya, w, _clade in panel32}

    print(
        f"[32spp] Upgrading {base_meta['name']} ({base_meta['chrom']}:{base_meta['start']:,}-{base_meta['end']:,}): "
        f"reusing {len(existing_by_sp)} cached + fetching {len(missing_panel)} new vertebrates...",
        flush=True,
    )

    orth_regions = resolve_orthologous_regions(
        base_meta["ensembl_chrom"],
        int(base_meta["start"]),
        int(base_meta["end"]),
        panel=missing_panel,
    )

    tasks: list[tuple[str, str, float, str, int, int]] = []
    for ens_sp, short, _mya, w in missing_panel:
        for ch, rs, re in orth_regions.get(ens_sp, []):
            tasks.append((ens_sp, short, w, ch, rs, re))

    def _fetch_one(task: tuple[str, str, float, str, int, int]):
        ens_sp, short, w, ch, rs, re = task
        seq = fetch_ensembl_seq_chunked(ens_sp, ch, rs, re)
        return (ens_sp, short, w, ch, rs, re, seq)

    by_sp_seqs: dict[str, list[tuple[str, int, int, str]]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for ens_sp, short, w, ch, rs, re, seq in ex.map(_fetch_one, tasks):
            if seq:
                by_sp_seqs.setdefault(short, []).append((ch, rs, re, seq))

    species_manifest: list[dict[str, Any]] = []
    for ens_sp, short, mya, w, clade in panel32:
        if short in existing_by_sp:
            sp_entry = dict(existing_by_sp[short])
            sp_entry["weight"] = weight_map[short]
            sp_entry["clade"] = clade
            species_manifest.append(sp_entry)
            continue
        entries = by_sp_seqs.get(short, [])
        if not entries:
            continue
        fa_path = out_32_dir / f"{short}.fa.gz"
        with gzip.open(fa_path, "wt") as fh:
            for idx, (ch, rs, re, seq) in enumerate(entries):
                fh.write(f">{ch}_{idx}|{rs}-{re}\n")
                for i in range(0, len(seq), 80):
                    fh.write(seq[i : i + 80] + "\n")
        species_manifest.append(
            {
                "ensembl_species": ens_sp,
                "short_name": short,
                "divergence_mya": mya,
                "weight": w,
                "clade": clade_map[short],
                "fasta": str(fa_path),
                "regions": [(ch, rs, re, len(seq)) for ch, rs, re, seq in entries],
            }
        )

    meta32 = {
        **base_meta,
        "species": species_manifest,
        "num_species_32panel": len(species_manifest),
    }
    meta32_path.write_text(json.dumps(meta32, indent=2))
    print(
        f"  -> [32spp] {base_meta['name']}: cached {len(species_manifest)}/{len(panel32)} vertebrates!",
        flush=True,
    )
    return out_32_dir


def fetch_ucsc_conservation_for_intervals(
    intervals: list[tuple[str, int, int]],
    cache_path: Path,
    tracks: tuple[str, ...] = ("phyloP100way", "phyloP447way", "phastCons100way"),
    merge_gap: int = 8_000,
) -> pd.DataFrame:
    """Fetch real UCSC base-level 1D conservation scores (`phyloP100way`, Zoonomia `phyloP447way`,
    `phastCons100way`) for a list of unique `(chrom, start, end)` intervals by clustering nearby
    intervals into <=12 kb REST windows and computing exact per-interval mean, max, and 90th
    percentile scores.
    """
    existing: dict[tuple[str, int, int], dict[str, Any]] = {}
    if cache_path.exists():
        old_df = pd.read_parquet(cache_path)
        for rec in old_df.to_dict("records"):
            # Only treat as cached if primary Zoonomia phyloP447way score was actually populated.
            if pd.notna(rec.get("phyloP447way_mean")) and pd.notna(rec.get("phyloP100way_mean")):
                existing[(str(rec["chrom"]), int(rec["start"]), int(rec["end"]))] = rec

    missing = sorted({(c, int(s), int(e)) for c, s, e in intervals if (c, int(s), int(e)) not in existing})
    if not missing:
        return pd.read_parquet(cache_path)

    print(
        f"[ucsc] Fetching {', '.join(tracks)} for {len(missing)} unique intervals "
        f"({len(existing)} already cached)...",
        flush=True,
    )

    # Cluster nearby missing intervals on the same chromosome into windows <=12 kb to slash REST calls.
    windows: list[tuple[str, int, int, list[tuple[str, int, int]]]] = []
    by_chr: dict[str, list[tuple[int, int]]] = {}
    for c, s, e in missing:
        by_chr.setdefault(c, []).append((s, e))

    for ch, pts in by_chr.items():
        pts.sort()
        cur_s, cur_e = pts[0]
        cur_list = [(ch, cur_s, cur_e)]
        for s, e in pts[1:]:
            if s <= cur_e + merge_gap and (max(cur_e, e) - cur_s) <= 10_000:
                cur_e = max(cur_e, e)
                cur_list.append((ch, s, e))
            else:
                windows.append((ch, cur_s, cur_e, cur_list))
                cur_s, cur_e = s, e
                cur_list = [(ch, s, e)]
        windows.append((ch, cur_s, cur_e, cur_list))

    print(f"  -> Batched {len(missing)} intervals into {len(windows)} UCSC REST windows", flush=True)

    def _fetch_window(win: tuple[str, int, int, list[tuple[str, int, int]]]) -> list[dict[str, Any]]:
        ch, ws, we, members = win
        track_arrays: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        for trk in tracks:
            url = f"{UCSC}/getData/track?genome=hg38;track={trk};chrom={ch};start={ws};end={we};maxItemsOutput=25000"
            js = _get_json(url, retries=4, timeout=25)
            pts = js.get(ch, js.get(trk, [])) if isinstance(js, dict) else []
            if isinstance(pts, list) and pts:
                starts = np.fromiter((int(p["start"]) for p in pts), dtype=np.int64, count=len(pts))
                vals = np.fromiter((float(p["value"]) for p in pts), dtype=np.float32, count=len(pts))
                # UCSC BigWig REST points can arrive unsorted across chunks — sort strictly before searchsorted!
                order = np.argsort(starts, kind="mergesort")
                track_arrays[trk] = (starts[order], vals[order])
            else:
                track_arrays[trk] = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.float32))

        out_rows = []
        for mc, ms, me in members:
            row: dict[str, Any] = {"chrom": mc, "start": ms, "end": me}
            for trk in tracks:
                starts, vals = track_arrays[trk]
                if len(starts) > 0:
                    lo = int(np.searchsorted(starts, ms, side="left"))
                    hi = int(np.searchsorted(starts, me, side="left"))
                    sub_v = vals[lo:hi]
                else:
                    sub_v = np.empty(0, dtype=np.float32)
                if len(sub_v) > 0:
                    row[f"{trk}_mean"] = float(np.mean(sub_v))
                    row[f"{trk}_max"] = float(np.max(sub_v))
                    row[f"{trk}_p90"] = float(np.percentile(sub_v, 90))
                else:
                    row[f"{trk}_mean"] = float("nan")
                    row[f"{trk}_max"] = float("nan")
                    row[f"{trk}_p90"] = float("nan")
            out_rows.append(row)
        return out_rows

    new_rows: list[dict[str, Any]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        done_cnt = 0
        for batch_rows in ex.map(_fetch_window, windows):
            new_rows.extend(batch_rows)
            done_cnt += 1
            if done_cnt % 60 == 0 or done_cnt == len(windows):
                print(f"  -> UCSC conservation windows: {done_cnt}/{len(windows)}", flush=True)

    for r in new_rows:
        existing[(r["chrom"], int(r["start"]), int(r["end"]))] = r

    out_df = pd.DataFrame(list(existing.values()))
    out_df.to_parquet(cache_path, index=False)
    print(f"[ucsc] Cached conservation scores for {len(out_df)} intervals -> {cache_path}", flush=True)
    return out_df


def fetch_ucsc_ccre_and_gwas_for_locus(locus_dir: Path) -> None:
    """Download & cache real ENCODE cCREs (`encodeCcreCombined`) and NHGRI-EBI GWAS Catalog SNPs
    (`gwasCatalog`) for one locus (used in Study 3 Dark Disease Enhancer discovery).
    """
    ann_path = locus_dir / "ucsc_annotations.json"
    if ann_path.exists():
        return
    meta = json.loads((locus_dir / "metadata.json").read_text())
    ch, s, e = meta["chrom"], int(meta["start"]), int(meta["end"])

    ccres: list[dict[str, Any]] = []
    js_c = _get_json(f"{UCSC}/getData/track?genome=hg38;track=encodeCcreCombined;chrom={ch};start={s};end={e}")
    if isinstance(js_c, dict):
        for item in js_c.get("encodeCcreCombined", []):
            if isinstance(item, dict) and "chromStart" in item:
                ccres.append(
                    {
                        "start": int(item["chromStart"]),
                        "end": int(item["chromEnd"]),
                        "name": str(item.get("name", "")),
                        "label": str(item.get("ucscLabel", item.get("encodeLabel", ""))),
                    }
                )

    gwas: list[dict[str, Any]] = []
    js_g = _get_json(f"{UCSC}/getData/track?genome=hg38;track=gwasCatalog;chrom={ch};start={s};end={e}")
    if isinstance(js_g, dict):
        for item in js_g.get("gwasCatalog", []):
            if isinstance(item, dict) and "chromStart" in item:
                gwas.append(
                    {
                        "start": int(item["chromStart"]),
                        "end": int(item["chromEnd"]),
                        "rsid": str(item.get("name", "")),
                        "trait": str(item.get("trait", "")),
                        "p_value": str(item.get("pValue", "")),
                    }
                )

    ann_path.write_text(json.dumps({"ccres": ccres, "gwas": gwas}))


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--stage",
        choices=["all", "step1", "step2", "step3", "step4", "step34"],
        default="all",
    )
    parser.add_argument("--loci-32-subset", type=str, default="")
    args = parser.parse_args()

    t0 = time.perf_counter()
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    crispr_df = fetch_crispr_benchmarks(DATA_DIR)
    manifest_path = DATA_DIR / "breakthrough_loci_manifest.json"
    if manifest_path.exists():
        manifest = json.loads(manifest_path.read_text())
        existing_loci = manifest["existing_18"]
        new_loci = manifest["added_18"]
        all_loci_36 = manifest["all_loci"]
    else:
        base_manifest = json.loads((DATA_DIR / "loci_manifest.json").read_text())
        existing_loci = list(base_manifest["all_loci"])
        new_loci = select_additional_crispr_loci(crispr_df, existing_loci, n_new=18)
        all_loci_36 = existing_loci + new_loci
        manifest_path.write_text(
            json.dumps(
                {
                    "existing_18": existing_loci,
                    "added_18": new_loci,
                    "all_loci": all_loci_36,
                    "scaling_loci": SCALING_LOCI_NAMES,
                    "panel_32": VERTEBRATE_PANEL_32,
                },
                indent=2,
            )
        )

    if args.stage in ("all", "step1"):
        print(
            f"[step1] Expanding from {len(existing_loci)} -> {len(all_loci_36)} real 10-species loci...",
            flush=True,
        )
        for loc in new_loci:
            download_locus_bundle(loc, DATA_DIR, panel=VERTEBRATE_PANEL)

    if args.stage in ("all", "step2"):
        targets = (
            [s.strip() for s in args.loci_32_subset.split(",") if s.strip()]
            if args.loci_32_subset
            else SCALING_LOCI_NAMES
        )
        print(
            f"\n[step2] Upgrading {len(targets)} loci to 32 vertebrate species (6-435 Mya)...",
            flush=True,
        )
        for lname in targets:
            base_dir = DATA_DIR / "loci" / lname
            if (base_dir / "metadata.json").exists():
                upgrade_locus_to_32_species(base_dir, DATA_DIR / "loci_32spp" / lname)

    if args.stage in ("all", "step3", "step34"):
        print("\n[step3] Collecting unique CRISPRi enhancer intervals across all 36 loci...", flush=True)
        enh_intervals: set[tuple[str, int, int]] = set()
        for loc in all_loci_36:
            meta_path = DATA_DIR / "loci" / loc["name"] / "metadata.json"
            if not meta_path.exists():
                continue
            meta = json.loads(meta_path.read_text())
            ch, ls, le = meta["chrom"], int(meta["start"]), int(meta["end"])
            sub = crispr_df[
                (crispr_df["chrom"] == ch)
                & (crispr_df["chromStart"] >= ls)
                & (crispr_df["chromEnd"] <= le)
                & (crispr_df["startTSS"] >= ls)
                & (crispr_df["endTSS"] <= le)
            ]
            for rec in sub[["chrom", "chromStart", "chromEnd"]].drop_duplicates().to_dict("records"):
                enh_intervals.add((str(rec["chrom"]), int(rec["chromStart"]), int(rec["chromEnd"])))

        fetch_ucsc_conservation_for_intervals(
            sorted(enh_intervals),
            DATA_DIR / "ucsc_conservation_crispri.parquet",
        )

    if args.stage in ("all", "step4", "step34"):
        print("\n[step4] Fetching UCSC ENCODE cCREs & NHGRI-EBI GWAS Catalog for all 36 loci...", flush=True)
        locus_dirs = [
            DATA_DIR / "loci" / loc["name"]
            for loc in all_loci_36
            if (DATA_DIR / "loci" / loc["name"] / "metadata.json").exists()
        ]
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
            list(ex.map(fetch_ucsc_ccre_and_gwas_for_locus, locus_dirs))

    elapsed = time.perf_counter() - t0
    print(f"\n[done] Stage '{args.stage}' finished in {elapsed:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
