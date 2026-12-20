//! End-to-end CLI tests for `gecko synteny` (CSB chaining, SV event classification,
//! block-annotated `.frags` emission, and 1 Mb breakpoint window calculation).

use std::process::Command;

use gecko_core::formats::frags::read_frags_path;
use gecko_core::seq::complement_base;
use tempfile::tempdir;

fn pseudo_dna(seed: u64, len: usize) -> Vec<u8> {
    const BASES: [u8; 4] = *b"ACGT";
    let mut x = seed | 1;
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        out.push(BASES[(x as usize) & 3]);
    }
    out
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement_base(b)).collect()
}

fn write_fasta(path: &std::path::Path, id: &str, seq: &[u8]) {
    let mut content = format!(">{id}\n");
    for chunk in seq.chunks(80) {
        content.push_str(std::str::from_utf8(chunk).unwrap());
        content.push('\n');
    }
    std::fs::write(path, content).unwrap();
}

#[test]
fn cli_synteny_chains_inversion_and_annotates_frags() {
    let dir = tempdir().unwrap();
    let a = pseudo_dna(71, 3_000);
    let b = pseudo_dna(72, 7_000);
    let c = pseudo_dna(73, 3_000);

    let mut ref_seq = Vec::new();
    ref_seq.extend_from_slice(&a);
    ref_seq.extend_from_slice(&b);
    ref_seq.extend_from_slice(&c);

    let mut qry_seq = Vec::new();
    qry_seq.extend_from_slice(&a);
    qry_seq.extend_from_slice(&revcomp(&b));
    qry_seq.extend_from_slice(&c);

    let ref_fa = dir.path().join("ref.fa");
    let qry_fa = dir.path().join("qry.fa");
    write_fasta(&ref_fa, "chr1_ref", &ref_seq);
    write_fasta(&qry_fa, "chr1_inv", &qry_seq);

    let cmp_out = dir.path().join("cmp");
    let bin = env!("CARGO_BIN_EXE_gecko");

    let st1 = Command::new(bin)
        .args([
            "compare",
            qry_fa.to_str().unwrap(),
            ref_fa.to_str().unwrap(),
            "-l",
            "200",
            "-s",
            "80",
            "-k",
            "16",
            "--backend",
            "cpu",
            "-f",
            "frags",
            "-o",
            cmp_out.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st1.success(), "gecko compare failed");

    let frags_path = cmp_out.join("qry-ref.frags");
    let syn_json = dir.path().join("synteny.json");
    let out_frags = dir.path().join("annotated.frags");

    let st2 = Command::new(bin)
        .args([
            "synteny",
            frags_path.to_str().unwrap(),
            qry_fa.to_str().unwrap(),
            ref_fa.to_str().unwrap(),
            "-o",
            syn_json.to_str().unwrap(),
            "--out-frags",
            out_frags.to_str().unwrap(),
        ])
        .status()
        .unwrap();
    assert!(st2.success(), "gecko synteny failed");

    let parsed: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&syn_json).unwrap()).unwrap();
    let blocks = parsed["blocks"].as_array().unwrap();
    let primary_blocks: Vec<&serde_json::Value> = blocks
        .iter()
        .filter(|b| b["is_primary"].as_bool() == Some(true))
        .collect();
    assert_eq!(primary_blocks.len(), 3);
    assert_eq!(primary_blocks[1]["strand"].as_str(), Some("-"));

    let events = parsed["events"].as_array().unwrap();
    let inv_cnt = events
        .iter()
        .filter(|e| e["kind"].as_str() == Some("inversion"))
        .count();
    assert_eq!(inv_cnt, 2);

    let annotated = read_frags_path(&out_frags).unwrap();
    assert!(
        annotated.fragments.iter().any(|f| f.block > 0),
        "annotated .frags should have non-zero block IDs"
    );
}
