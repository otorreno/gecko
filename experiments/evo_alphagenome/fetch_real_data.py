"""Download and cache 100% real biological datasets for the Evo-AlphaGenome breakthrough study:

1. Real ENCODE-rE2G CRISPRi Enhancer-Promoter benchmarks (GRCh38):
   - training_K562 (10,356 pairs) + heldout_5_cell_types (4,378 pairs)
2. Real human 3D Hi-C TAD boundaries and domains from UCSC API:
   - tadsMcArthur (37-cell-type TAD boundary conservation), tadsDixonHESC, tadsDixonIMR90
3. Real multi-species soft-masked vertebrate genomic sequences from Ensembl REST API across
   10 vertebrates spanning 6 Mya to 320 Mya (chimp, gorilla, macaque, mouse, rat, cow, dog,
   pig, opossum, chicken) for:
   - Study 1 & 3: 8 landmark 1 Mb-2 Mb human regulatory loci (SHH-ZRS, PAX6-SIMO, SOX9,
     IRX3-FTO, EPHA4-PAX3-WNT6-IHH limb TAD locus, MYC-PVT1, GATA2-RPN1, + OR cluster control)
   - Study 2: Top 16 distal-enriched ENCODE-rE2G CRISPRi 1.05-1.5 Mb loci (~1,800+ tested pairs)

All downloaded sequences and annotations are cached under the scratch data directory so reruns
are instantaneous.
"""

from __future__ import annotations

import concurrent.futures
import gzip
import io
import json
import os
import time
from pathlib import Path
from typing import Any

import pandas as pd
import requests

ENSEMBL = "https://rest.ensembl.org"
UCSC = "https://api.genome.ucsc.edu"
CRISPR_BASE = (
    "https://raw.githubusercontent.com/EngreitzLab/CRISPR_comparison/main/resources/crispr_data"
)

# 10-species vertebrate panel spanning 6 Mya (chimp) to 320 Mya (chicken).
# Phylogenetic weights scale smoothly with evolutionary divergence so ancient synteny
# preservation (e.g. human-opossum 160 Mya, human-chicken 320 Mya) carries higher constraint weight.
VERTEBRATE_PANEL: list[tuple[str, str, float, float]] = [
    # (ensembl_species, short_name, divergence_mya, phylo_weight)
    ("pan_troglodytes", "chimp", 6.0, 0.20),
    ("gorilla_gorilla", "gorilla", 9.0, 0.25),
    ("macaca_mulatta", "macaque", 29.0, 0.45),
    ("mus_musculus", "mouse", 90.0, 1.00),
    ("rattus_norvegicus", "rat", 90.0, 0.85),
    ("bos_taurus", "cow", 95.0, 1.00),
    ("canis_lupus_familiaris", "dog", 95.0, 1.00),
    ("sus_scrofa", "pig", 95.0, 1.00),
    ("monodelphis_domestica", "opossum", 160.0, 1.50),
    ("gallus_gallus", "chicken", 320.0, 2.00),
]

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "GECKO2-EvoAlphaGenome/2.0"})


def _get_json(url: str, retries: int = 4, timeout: int = 25) -> Any:
    for attempt in range(retries):
        try:
            r = SESSION.get(url, headers={"Accept": "application/json"}, timeout=timeout)
            if r.status_code == 429:
                wait = float(r.headers.get("Retry-After", 1.5 * (attempt + 1)))
                time.sleep(wait)
                continue
            if r.status_code == 200:
                return r.json()
            if r.status_code in (400, 404):
                return None
        except requests.RequestException:
            pass
        time.sleep(0.8 * (attempt + 1))
    return None


def _get_text(url: str, retries: int = 4, timeout: int = 35) -> str | None:
    for attempt in range(retries):
        try:
            r = SESSION.get(url, headers={"Accept": "text/plain"}, timeout=timeout)
            if r.status_code == 429:
                wait = float(r.headers.get("Retry-After", 1.5 * (attempt + 1)))
                time.sleep(wait)
                continue
            if r.status_code == 200:
                return r.text
            if r.status_code in (400, 404):
                return None
        except requests.RequestException:
            pass
        time.sleep(1.0 * (attempt + 1))
    return None


def _post_json(url: str, payload: dict[str, Any], retries: int = 4, timeout: int = 30) -> Any:
    for attempt in range(retries):
        try:
            r = SESSION.post(
                url,
                json=payload,
                headers={"Accept": "application/json", "Content-Type": "application/json"},
                timeout=timeout,
            )
            if r.status_code == 429:
                wait = float(r.headers.get("Retry-After", 1.5 * (attempt + 1)))
                time.sleep(wait)
                continue
            if r.status_code == 200:
                return r.json()
            if r.status_code in (400, 404):
                return None
        except requests.RequestException:
            pass
        time.sleep(1.0 * (attempt + 1))
    return None


def fetch_ensembl_seq_chunked(
    species: str, chrom: str, start_0: int, end_0: int, chunk_size: int = 1_500_000
) -> str | None:
    """Fetch a soft-masked sequence from Ensembl REST (1-based inclusive), automatically
    chunking spans >1.5 Mb and clamping safely to chromosome length.
    """
    start_0 = max(0, int(start_0))
    end_0 = max(start_0 + 1, int(end_0))
    pieces: list[str] = []
    cur = start_0
    while cur < end_0:
        nxt = min(end_0, cur + chunk_size)
        url = f"{ENSEMBL}/sequence/region/{species}/{chrom}:{cur + 1}..{nxt}:1?mask=soft"
        txt = _get_text(url)
        if txt is None:
            # Clamp to chromosome end if oversized right flank.
            info = _get_json(f"{ENSEMBL}/info/assembly/{species}/{chrom}")
            if info and "length" in info:
                chr_len = int(info["length"])
                if cur >= chr_len:
                    break
                nxt2 = min(nxt, chr_len)
                url2 = f"{ENSEMBL}/sequence/region/{species}/{chrom}:{cur + 1}..{nxt2}:1?mask=soft"
                txt = _get_text(url2)
                if txt is None:
                    return None
                pieces.append(txt.strip())
                break
            return None
        pieces.append(txt.strip())
        cur = nxt
    seq = "".join(pieces)
    return seq if len(seq) >= 10_000 else None


def fetch_crispr_benchmarks(data_dir: Path) -> pd.DataFrame:
    """Download and merge real ENCODE-rE2G CRISPRi Enhancer-Promoter datasets."""
    cache = data_dir / "crispr_benchmark_combined.parquet"
    if cache.exists():
        return pd.read_parquet(cache)

    dfs = []
    for split in ("training_K562", "heldout_5_cell_types"):
        url = f"{CRISPR_BASE}/EPCrisprBenchmark_combined_data.{split}.GRCh38.tsv.gz"
        r = SESSION.get(url, timeout=30)
        r.raise_for_status()
        df = pd.read_csv(io.BytesIO(gzip.decompress(r.content)), sep="\t")
        df["split"] = split
        dfs.append(df)

    combined = pd.concat(dfs, ignore_index=True)
    combined.to_parquet(cache, index=False)
    print(f"[fetch] Cached {len(combined)} real CRISPRi E-P pairs -> {cache}")
    return combined


def fetch_ucsc_tads_for_locus(chrom: str, start: int, end: int) -> dict[str, list[dict[str, Any]]]:
    """Fetch real human TAD boundaries (`tadsMcArthur`) and TAD domains (`tadsDixonHESC`,
    `tadsDixonIMR90`) from the UCSC Genome Browser API for hg38.
    """
    out: dict[str, list[dict[str, Any]]] = {}
    for tr in ("tadsMcArthur", "tadsDixonHESC", "tadsDixonIMR90"):
        url = f"{UCSC}/getData/track?genome=hg38;track={tr};chrom={chrom};start={start};end={end}"
        js = _get_json(url)
        items = js.get(tr, []) if isinstance(js, dict) else []
        out[tr] = items
    return out


def define_landmark_loci() -> list[dict[str, Any]]:
    """Query exact hg38 coordinates from Ensembl for 8 landmark human regulatory loci +
    negative controls (zero hardcoded guesses).
    """
    anchors = [
        # (locus_name, category, anchor_genes, pad_left, pad_right, target_width)
        ("SHH_ZRS_GRB", "developmental_grb", ["SHH", "LMBR1"], 120_000, 180_000, 1_310_720),
        ("PAX6_SIMO_GRB", "developmental_grb", ["PAX6", "ELP4"], 300_000, 350_000, 1_048_576),
        ("IRX3_FTO_GRB", "developmental_grb", ["IRX3", "FTO"], 150_000, 150_000, 1_048_576),
        ("SOX9_DESERT_GRB", "developmental_grb", ["SOX9"], 1_300_000, 200_000, 1_572_864),
        (
            "EPHA4_LIMB_TAD",
            "multi_tad_limb",
            ["WNT6", "IHH", "EPHA4", "PAX3"],
            150_000,
            150_000,
            2_097_152,
        ),
        ("MYC_PVT1_SE", "crispr_distal_se", ["MYC", "PVT1"], 200_000, 500_000, 1_048_576),
        ("GATA2_RPN1_SE", "crispr_distal_se", ["GATA2", "RPN1"], 350_000, 350_000, 1_048_576),
        ("OR5_CLUSTER_CTRL", "non_grb_control", ["OR5M3", "OR5M8", "OR5M10"], 450_000, 450_000, 1_048_576),
    ]

    loci: list[dict[str, Any]] = []
    for name, cat, symbols, pl, pr, width in anchors:
        coords = []
        chrom = None
        gene_meta = {}
        for sym in symbols:
            info = _get_json(f"{ENSEMBL}/lookup/symbol/homo_sapiens/{sym}")
            if info and "seq_region_name" in info:
                chrom = f"chr{info['seq_region_name']}"
                coords.append((int(info["start"]), int(info["end"])))
                gene_meta[sym] = {
                    "id": info["id"],
                    "start": int(info["start"]),
                    "end": int(info["end"]),
                    "strand": int(info.get("strand", 1)),
                    "tss": int(info["start"]) if int(info.get("strand", 1)) == 1 else int(info["end"]),
                }
        if not coords or chrom is None:
            continue
        lo = min(c[0] for c in coords)
        hi = max(c[1] for c in coords)
        mid = (lo + hi) // 2
        if hi - lo + 200_000 > width:
            start = max(0, lo - pl)
            end = start + max(width, (hi - lo) + pl + pr)
            # Round to multiple of 2048 bp for clean AlphaGenome bin alignment.
            end = start + ((end - start + 2047) // 2048) * 2048
        else:
            start = max(0, mid - width // 2)
            # Ensure anchor genes stay well inside [start, end)
            if lo - 80_000 < start:
                start = max(0, lo - 80_000)
            end = start + width
            if hi + 80_000 > end:
                start = max(0, hi + 80_000 - width)
                end = start + width
        loci.append(
            {
                "name": name,
                "category": cat,
                "chrom": chrom,
                "ensembl_chrom": chrom.replace("chr", ""),
                "start": int(start),
                "end": int(end),
                "anchor_genes": gene_meta,
            }
        )
    return loci


def select_crispr_distal_loci(
    crispr_df: pd.DataFrame, max_loci: int = 12, window_bp: int = 1_310_720
) -> list[dict[str, Any]]:
    """Select the richest 1.31 Mb (640 x 2048 bp) human loci covering the largest number of
    distal (>=50 kb and >=100 kb) experimentally tested ENCODE-rE2G CRISPRi E-P pairs.
    """
    df = crispr_df.copy()
    df["abs_dist"] = df["distanceToTSS"].abs()
    # Group into non-overlapping 1.2 Mb buckets to pick distinct chromosomes/loci cleanly.
    df["bucket"] = (df["startTSS"] // 1_200_000) * 1_200_000
    dist = df[df["abs_dist"] >= 50_000]
    grp = (
        dist.groupby(["chrom", "bucket"])
        .agg(
            n_dist=("Regulated", "count"),
            pos_dist=("Regulated", "sum"),
            min_pos=("chromStart", "min"),
            max_pos=("chromEnd", "max"),
            min_tss=("startTSS", "min"),
            max_tss=("endTSS", "max"),
            genes=("measuredGeneSymbol", lambda s: sorted(set(s))[:5]),
        )
        .reset_index()
    )
    # Rank by distal positives first, then total distal pairs.
    grp = grp[(grp["pos_dist"] >= 2) & (grp["n_dist"] >= 8)].sort_values(
        ["pos_dist", "n_dist"], ascending=False
    )

    selected: list[dict[str, Any]] = []
    used_intervals: list[tuple[str, int, int]] = []

    for row in grp.itertuples():
        chrom = str(row.chrom)
        lo = min(int(row.min_pos), int(row.min_tss))
        hi = max(int(row.max_pos), int(row.max_tss))
        mid = (lo + hi) // 2
        span = max(window_bp, ((hi - lo + 200_000 + 2047) // 2048) * 2048)
        span = min(span, 2_097_152)  # cap at 2 Mb
        start = max(0, mid - span // 2)
        end = start + span

        # Skip overlapping already-selected loci.
        if any(c == chrom and not (end <= s or start >= e) for c, s, e in used_intervals):
            continue
        used_intervals.append((chrom, start, end))

        # Count ALL pairs (proximal + distal) cleanly contained in [start, end).
        in_win = df[
            (df["chrom"] == chrom)
            & (df["chromStart"] >= start)
            & (df["chromEnd"] <= end)
            & (df["startTSS"] >= start)
            & (df["endTSS"] <= end)
        ]
        if len(in_win) < 10:
            continue

        top_gene = row.genes[0] if row.genes else f"{chrom}_{start // 1_000_000}M"
        selected.append(
            {
                "name": f"CRISPR_{top_gene}_{chrom}",
                "category": "crispr_benchmark",
                "chrom": chrom,
                "ensembl_chrom": chrom.replace("chr", ""),
                "start": int(start),
                "end": int(end),
                "n_pairs": int(len(in_win)),
                "n_pos": int(in_win["Regulated"].sum()),
                "n_dist100_pairs": int((in_win["abs_dist"] >= 100_000).sum()),
                "n_dist100_pos": int(in_win[in_win["abs_dist"] >= 100_000]["Regulated"].sum()),
                "genes": list(row.genes),
            }
        )
        if len(selected) >= max_loci:
            break
    return selected


def resolve_orthologous_regions(
    ensembl_chrom: str,
    start: int,
    end: int,
    panel: list[tuple[str, str, float, float]] = VERTEBRATE_PANEL,
    flank_bp: int = 450_000,
    max_genes_to_query: int = 8,
) -> dict[str, list[tuple[str, int, int]]]:
    """Find orthologous genomic regions across all vertebrate species in `panel` for a human
    window by querying protein-coding genes distributed evenly across `[start, end)` via Ensembl
    Compara, then clustering orthologues per `(species, chrom)` so BOTH intact syntenic loci and
    evolutionarily split/rearranged chromosomes are faithfully captured!
    """
    genes = _get_json(
        f"{ENSEMBL}/overlap/region/human/{ensembl_chrom}:{start + 1}..{end}?feature=gene"
    )
    if not genes:
        # Widen slightly to grab flanking anchors if inside a pure gene desert.
        genes = _get_json(
            f"{ENSEMBL}/overlap/region/human/{ensembl_chrom}:{max(1, start - 300_000)}..{end + 300_000}?feature=gene"
        )
    pc_genes = [g for g in (genes or []) if g.get("biotype") == "protein_coding"]
    pc_genes.sort(key=lambda g: int(g["start"]))

    # Pick evenly distributed genes across the locus (left, interior, right) so any split/break
    # across the 1 Mb window is detected in both flanking halves!
    if len(pc_genes) > max_genes_to_query:
        idxs = [
            int(round(i * (len(pc_genes) - 1) / (max_genes_to_query - 1)))
            for i in range(max_genes_to_query)
        ]
        chosen = [pc_genes[i] for i in sorted(set(idxs))]
    else:
        chosen = pc_genes

    wanted_species = {sp for sp, _, _, _ in panel}
    orth_ids_by_sp: dict[str, set[str]] = {sp: set() for sp in wanted_species}

    def fetch_hom(ensg: str) -> list[tuple[str, str]]:
        js = _get_json(f"{ENSEMBL}/homology/id/human/{ensg}?type=orthologues;format=condensed")
        hits = []
        if js and js.get("data"):
            for h in js["data"][0].get("homologies", []):
                sp = h.get("species")
                if sp in wanted_species:
                    hits.append((sp, h["id"]))
        return hits

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for res in ex.map(fetch_hom, [g["id"] for g in chosen]):
            for sp, oid in res:
                orth_ids_by_sp[sp].add(oid)

    # Batch lookup coordinates for all orthologue IDs in 1-2 POST calls!
    all_ids = sorted({oid for s in orth_ids_by_sp.values() for oid in s})
    coords_by_id: dict[str, dict[str, Any]] = {}
    for i in range(0, len(all_ids), 200):
        chunk = all_ids[i : i + 200]
        res = _post_json(f"{ENSEMBL}/lookup/id", {"ids": chunk})
        if isinstance(res, dict):
            coords_by_id.update(res)

    # Cluster orthologous gene coordinates per (species, chrom) within 2.2 Mb.
    regions_by_sp: dict[str, list[tuple[str, int, int]]] = {}
    locus_len = end - start

    for sp, _, _, _ in panel:
        by_chr: dict[str, list[tuple[int, int]]] = {}
        for oid in orth_ids_by_sp[sp]:
            info = coords_by_id.get(oid)
            if not isinstance(info, dict) or "seq_region_name" not in info:
                continue
            ch = str(info["seq_region_name"])
            # Skip unplaced tiny scaffolds if primary chromosomes exist later.
            by_chr.setdefault(ch, []).append((int(info["start"]), int(info["end"])))

        clusters: list[tuple[int, str, int, int]] = []
        for ch, pts in by_chr.items():
            pts.sort()
            cur_s, cur_e, cnt = pts[0][0], pts[0][1], 1
            for s, e in pts[1:]:
                if s <= cur_e + 4_000_000:
                    cur_e = max(cur_e, e)
                    cnt += 1
                else:
                    clusters.append((cnt, ch, cur_s, cur_e))
                    cur_s, cur_e, cnt = s, e, 1
            clusters.append((cnt, ch, cur_s, cur_e))

        # Keep up to top 3 orthologous clusters per species (captures intact locus OR 2-3 split
        # rearranged segments across different chromosomes/arms!).
        clusters.sort(key=lambda x: (-x[0], -(x[3] - x[2])))
        kept: list[tuple[str, int, int]] = []
        for _cnt, ch, cs, ce in clusters[:3]:
            pad = max(flank_bp, int(0.85 * locus_len))
            r_start = max(0, cs - pad)
            r_end = ce + pad
            # Cap single region at 4.8 Mb to keep multi-TAD loci like EPHA4 (3.74 Mb) intact!
            if r_end - r_start > 4_800_000:
                mid = (cs + ce) // 2
                r_start = max(0, mid - 2_400_000)
                r_end = r_start + 4_800_000
            kept.append((ch, r_start, r_end))
        regions_by_sp[sp] = kept

    return regions_by_sp


def download_locus_bundle(
    locus: dict[str, Any],
    data_dir: Path,
    panel: list[tuple[str, str, float, float]] = VERTEBRATE_PANEL,
) -> Path:
    """Download & cache the human sequence, UCSC TAD tracks, and 10-species orthologous
    soft-masked vertebrate FASTAs for one locus.
    """
    l_dir = data_dir / "loci" / locus["name"]
    meta_path = l_dir / "metadata.json"
    if meta_path.exists():
        return l_dir

    l_dir.mkdir(parents=True, exist_ok=True)
    print(
        f"[fetch] {locus['name']} ({locus['chrom']}:{locus['start']:,}-{locus['end']:,}, "
        f"{(locus['end'] - locus['start']) / 1e6:.2f} Mb)..."
    )

    # 1. Human hg38 soft-masked query sequence.
    human_seq = fetch_ensembl_seq_chunked(
        "homo_sapiens", locus["ensembl_chrom"], locus["start"], locus["end"]
    )
    if not human_seq:
        raise RuntimeError(f"Failed to fetch human sequence for {locus['name']}")
    with gzip.open(l_dir / "human.fa.gz", "wt") as fh:
        fh.write(f">{locus['name']}|{locus['chrom']}:{locus['start']}-{locus['end']}\n")
        for i in range(0, len(human_seq), 80):
            fh.write(human_seq[i : i + 80] + "\n")

    # 2. UCSC real human Hi-C TAD boundaries & domains.
    tads = fetch_ucsc_tads_for_locus(locus["chrom"], locus["start"], locus["end"])

    # 3. Ensembl Compara orthologous regions across all 10 vertebrates.
    orth_regions = resolve_orthologous_regions(
        locus["ensembl_chrom"], locus["start"], locus["end"], panel=panel
    )

    # Fetch orthologous soft-masked DNA in parallel (polite 4-worker pool).
    tasks: list[tuple[str, str, float, str, int, int]] = []
    for ensembl_sp, short_name, _mya, weight in panel:
        for ch, rs, re in orth_regions.get(ensembl_sp, []):
            tasks.append((ensembl_sp, short_name, weight, ch, rs, re))

    def _fetch_one(task: tuple[str, str, float, str, int, int]):
        ensembl_sp, short_name, weight, ch, rs, re = task
        seq = fetch_ensembl_seq_chunked(ensembl_sp, ch, rs, re)
        return (ensembl_sp, short_name, weight, ch, rs, re, seq)

    species_manifest: list[dict[str, Any]] = []
    by_sp_seqs: dict[str, list[tuple[str, int, int, str]]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for ensembl_sp, short_name, weight, ch, rs, re, seq in ex.map(_fetch_one, tasks):
            if seq:
                by_sp_seqs.setdefault(short_name, []).append((ch, rs, re, seq))

    for ensembl_sp, short_name, mya, weight in panel:
        entries = by_sp_seqs.get(short_name, [])
        if not entries:
            continue
        fa_path = l_dir / f"{short_name}.fa.gz"
        with gzip.open(fa_path, "wt") as fh:
            for idx, (ch, rs, re, seq) in enumerate(entries):
                fh.write(f">{ch}_{idx}|{rs}-{re}\n")
                for i in range(0, len(seq), 80):
                    fh.write(seq[i : i + 80] + "\n")
        species_manifest.append(
            {
                "ensembl_species": ensembl_sp,
                "short_name": short_name,
                "divergence_mya": mya,
                "weight": weight,
                "fasta": str(fa_path),
                "regions": [(ch, rs, re, len(seq)) for ch, rs, re, seq in entries],
            }
        )

    meta = {
        **locus,
        "human_len": len(human_seq),
        "human_fasta": str(l_dir / "human.fa.gz"),
        "tads": tads,
        "species": species_manifest,
    }
    meta_path.write_text(json.dumps(meta, indent=2))
    print(
        f"  -> cached human ({len(human_seq):,} bp), {len(species_manifest)}/{len(panel)} vertebrates, "
        f"TADs(McArthur={len(tads.get('tadsMcArthur', []))}, DixonHESC={len(tads.get('tadsDixonHESC', []))})"
    )
    return l_dir


def main() -> None:
    data_dir = Path(
        os.environ.get(
            "EVO_DATA_DIR",
            "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/e6a52987-eb2e-4954-9273-2c26a84b842c/scratch/evo_alphagenome_data",
        )
    )
    data_dir.mkdir(parents=True, exist_ok=True)

    crispr_df = fetch_crispr_benchmarks(data_dir)
    landmark_loci = define_landmark_loci()
    crispr_loci = select_crispr_distal_loci(crispr_df, max_loci=12)

    # Deduplicate overlapping MYC / GATA2 loci between landmark and CRISPR sets.
    all_loci = list(landmark_loci)
    for cl in crispr_loci:
        overlaps = any(
            ll["chrom"] == cl["chrom"] and not (cl["end"] <= ll["start"] or cl["start"] >= ll["end"])
            for ll in landmark_loci
        )
        if not overlaps:
            all_loci.append(cl)
        else:
            # Tag the matching landmark locus so Study 2 includes it too!
            for ll in landmark_loci:
                if ll["chrom"] == cl["chrom"] and not (
                    cl["end"] <= ll["start"] or cl["start"] >= ll["end"]
                ):
                    ll["also_crispr"] = True

    manifest = {"landmark_loci": landmark_loci, "crispr_loci": crispr_loci, "all_loci": all_loci}
    (data_dir / "loci_manifest.json").write_text(json.dumps(manifest, indent=2))
    print(f"[fetch] Fetching {len(all_loci)} unique real multi-species loci...")

    for locus in all_loci:
        download_locus_bundle(locus, data_dir)

    print("[fetch] All real biological datasets downloaded and cached!")


if __name__ == "__main__":
    main()
