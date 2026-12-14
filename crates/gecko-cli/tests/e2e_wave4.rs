//! Opaque-box 4-tier E2E test suite for GECKO v2 (Wave 4: High-Impact Rust CPU
//! & CUDA Optimization — Regime C `--transitions 1` + `--transition-penalty`,
//! `w12s18` Spaced `DirectCsr`, Lossless Valley-Trimmed Skipping, Parallel
//! Minimizer `k=32 --no-soft-mask`, and Wave 4 CUDA Static/Host-Parity Contracts).
//!
//! Design rules:
//! - Strictly opaque-box: imports ONLY `std`, `serde_json`, and `tempfile`
//!   (ZERO imports from `gecko_core`, `gecko_cuda`, or `gecko_wgpu`).
//! - Deterministic on CPU-only VMs: every `gecko` comparison invocation passes
//!   `--backend cpu` and strips inherited `GECKO_BACKEND` & `GECKO_PROFILE`.
//! - Isolated hygiene: every test writes solely inside its own RAII
//!   `tempfile::TempDir` and never modifies repository files or untracked FASTAs.
//! - Independent pure-Rust reference oracle derives exact ground-truth `.frags`
//!   directly from GECKO's mathematical specification (with zero SIMD, zero
//!   diagonal-cache shortcuts, and zero internal crate imports).
//! - 4-tier naming (23 tests total):
//!   - `tier1_w4_*` (10 tests: 5 CPU feature coverage + 5 ungated CUDA static/host-parity)
//!   - `tier2_w4_*` (6 tests: boundary, valley-trimming, IUPAC/N/SEQ_SEP, weights, multi-slab)
//!   - `tier3_w4_*` (3 tests: pairwise cross-feature matrix, multi-FASTA reverse order, k=32 parity)
//!   - `tier4_w4_*` (4 tests: real chimp/gorilla/mouse chromosome workloads, graceful skip if absent)

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};
use std::sync::{Mutex, OnceLock};

// ============================================================================
// Common Opaque-Box Process, DNA Synthesis & FASTA Helpers
// ============================================================================

fn gecko_bin() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_gecko"))
}

fn repo_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("crates dir")
        .parent()
        .expect("repo root")
        .to_path_buf()
}

fn run_gecko(args: &[&str]) -> Output {
    Command::new(gecko_bin())
        .args(args)
        .env_remove("GECKO_PROFILE")
        .env_remove("GECKO_BACKEND")
        .output()
        .expect("failed to spawn gecko binary")
}

fn run_gecko_with_env(args: &[&str], envs: &[(&str, Option<&str>)]) -> Output {
    let mut cmd = Command::new(gecko_bin());
    cmd.args(args)
        .env_remove("GECKO_PROFILE")
        .env_remove("GECKO_BACKEND");
    for &(k, v) in envs {
        match v {
            Some(val) => {
                cmd.env(k, val);
            }
            None => {
                cmd.env_remove(k);
            }
        }
    }
    cmd.output().expect("failed to spawn gecko binary")
}

fn assert_success(out: &Output, ctx: &str) {
    assert!(
        out.status.success(),
        "{ctx}: expected exit 0, got {:?}\nstdout:\n{}\nstderr:\n{}",
        out.status.code(),
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr),
    );
}

fn assert_clean_failure(out: &Output, ctx: &str) {
    let code = out.status.code();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success(),
        "{ctx}: expected non-zero exit, got 0\nstdout:\n{}\nstderr:\n{}",
        String::from_utf8_lossy(&out.stdout),
        stderr,
    );
    assert_ne!(
        code,
        Some(101),
        "{ctx}: binary panicked (exit 101)\nstderr:\n{stderr}"
    );
    assert!(
        !stderr.contains("panicked at") && !stderr.contains("RUST_BACKTRACE"),
        "{ctx}: stderr contains panic markers:\n{stderr}"
    );
}

fn pseudo_dna(seed: u64, len: usize) -> String {
    const BASES: [u8; 4] = *b"ACGT";
    let mut x = seed;
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        x = x
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        out.push(BASES[((x >> 32) & 3) as usize]);
    }
    String::from_utf8(out).unwrap()
}

/// Exact GECKO reverse-complement base mapping: A<->T, C<->G (case-preserving),
/// U/u->A/a, and all other bytes (`N`, `SEQ_SEP`, rare IUPAC) unchanged.
fn complement_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' | b'u' => b'a',
        other => other,
    }
}

fn revcomp(s: &str) -> String {
    s.bytes()
        .rev()
        .map(complement_base)
        .map(|b| b as char)
        .collect()
}

/// Transversion mutation (`A->C->G->T->A`, case-preserving): always XOR 0b01 or 0b11.
fn transversion_base(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        b'T' => b'A',
        b'a' => b'c',
        b'c' => b'g',
        b'g' => b't',
        b't' => b'a',
        other => other,
    }
}

/// Transition mutation (`A<->G`, `C<->T`, case-preserving): always 2-bit XOR 0b10.
fn transition_base(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'A',
        b'C' => b'T',
        b'T' => b'C',
        b'a' => b'g',
        b'g' => b'a',
        b'c' => b't',
        b't' => b'c',
        other => other,
    }
}

fn all_transversions(orig: &str) -> String {
    orig.bytes()
        .map(transversion_base)
        .map(|b| b as char)
        .collect()
}

fn mutate_transitions_at(s: &str, positions: &[usize]) -> String {
    let set: HashSet<usize> = positions.iter().copied().collect();
    s.bytes()
        .enumerate()
        .map(|(i, b)| {
            if set.contains(&i) {
                transition_base(b)
            } else {
                b
            }
        })
        .map(|b| b as char)
        .collect()
}

fn mutate_transversions_at(s: &str, positions: &[usize]) -> String {
    let set: HashSet<usize> = positions.iter().copied().collect();
    s.bytes()
        .enumerate()
        .map(|(i, b)| {
            if set.contains(&i) {
                transversion_base(b)
            } else {
                b
            }
        })
        .map(|b| b as char)
        .collect()
}

fn lowercase_at(s: &str, positions: &[usize]) -> String {
    let set: HashSet<usize> = positions.iter().copied().collect();
    s.bytes()
        .enumerate()
        .map(|(i, b)| {
            if set.contains(&i) {
                b.to_ascii_lowercase()
            } else {
                b
            }
        })
        .map(|b| b as char)
        .collect()
}

/// Repeat `(match_run matches, mismatch_run transversions)` with period `match_run + mismatch_run`.
fn pattern_mutate_tv(orig: &str, match_run: usize, mismatch_run: usize) -> String {
    let period = match_run + mismatch_run;
    assert!(period > 0);
    orig.bytes()
        .enumerate()
        .map(|(i, b)| {
            if i % period < match_run {
                b
            } else {
                transversion_base(b)
            }
        })
        .map(|b| b as char)
        .collect()
}

/// Encode `v` in `0..1024` as a unique 5-base ACGT string.
fn encode_base4_5mer(v: usize) -> String {
    const BASES: [u8; 4] = *b"ACGT";
    assert!(v < 1024);
    let mut out = [0u8; 5];
    for (k, slot) in out.iter_mut().enumerate() {
        *slot = BASES[(v >> (2 * k)) & 3];
    }
    String::from_utf8(out.to_vec()).unwrap()
}

fn write_fasta(path: &Path, records: &[(&str, &str)]) {
    let mut f = File::create(path).expect("create fasta");
    for (header, seq) in records {
        writeln!(f, ">{header}").unwrap();
        for chunk in seq.as_bytes().chunks(80) {
            f.write_all(chunk).unwrap();
            f.write_all(b"\n").unwrap();
        }
        if seq.is_empty() {
            f.write_all(b"\n").unwrap();
        }
    }
}

/// Streamingly slice `[start_base..end_base)` (0-based) from a read-only chromosome FASTA
/// into a temporary FASTA file without ever modifying the source file.
fn slice_real_fasta_to_temp(
    src_path: &Path,
    dst_path: &Path,
    header: &str,
    start_base: usize,
    end_base: usize,
) -> usize {
    let file = File::open(src_path).expect("open real fasta");
    let mut reader = BufReader::with_capacity(256 * 1024, file);
    let mut out = File::create(dst_path).expect("create sliced fasta");
    writeln!(out, ">{header}").unwrap();

    let mut pos = 0usize;
    let mut written = 0usize;
    let mut line = String::new();
    let mut buf = Vec::with_capacity(60);

    loop {
        line.clear();
        let n = reader.read_line(&mut line).expect("read fasta line");
        if n == 0 {
            break;
        }
        if line.starts_with('>') {
            continue;
        }
        let trimmed = line.trim_end_matches(['\r', '\n']);
        let line_len = trimmed.len();
        let line_end = pos + line_len;
        if line_end <= start_base {
            pos = line_end;
            continue;
        }
        if pos >= end_base {
            break;
        }
        let s = start_base.saturating_sub(pos);
        let e = (end_base - pos).min(line_len);
        for &b in &trimmed.as_bytes()[s..e] {
            buf.push(b);
            written += 1;
            if buf.len() == 60 {
                out.write_all(&buf).unwrap();
                out.write_all(b"\n").unwrap();
                buf.clear();
            }
        }
        pos = line_end;
        if pos >= end_base {
            break;
        }
    }
    if !buf.is_empty() {
        out.write_all(&buf).unwrap();
        out.write_all(b"\n").unwrap();
    }
    written
}

// ============================================================================
// Pure-Rust FIPS 180-4 SHA-256 Helper (Zero External Crates)
// ============================================================================

fn sha256_bytes(data: &[u8]) -> [u8; 32] {
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];

    let mut h: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];

    let bit_len = (data.len() as u64).wrapping_mul(8);
    let mut padded = Vec::with_capacity(data.len() + 72);
    padded.extend_from_slice(data);
    padded.push(0x80);
    while (padded.len() % 64) != 56 {
        padded.push(0);
    }
    padded.extend_from_slice(&bit_len.to_be_bytes());

    for chunk in padded.as_chunks::<64>().0 {
        let mut w = [0u32; 64];
        for (i, word) in chunk.as_chunks::<4>().0.iter().enumerate() {
            w[i] = u32::from_be_bytes(*word);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }

        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let temp1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let temp2 = s0.wrapping_add(maj);

            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(temp1);
            d = c;
            c = b;
            b = a;
            a = temp1.wrapping_add(temp2);
        }

        h[0] = h[0].wrapping_add(a);
        h[1] = h[1].wrapping_add(b);
        h[2] = h[2].wrapping_add(c);
        h[3] = h[3].wrapping_add(d);
        h[4] = h[4].wrapping_add(e);
        h[5] = h[5].wrapping_add(f);
        h[6] = h[6].wrapping_add(g);
        h[7] = h[7].wrapping_add(hh);
    }

    let mut digest = [0u8; 32];
    for (i, word) in h.iter().enumerate() {
        digest[i * 4..(i + 1) * 4].copy_from_slice(&word.to_be_bytes());
    }
    digest
}

fn sha256_hex(data: &[u8]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let digest = sha256_bytes(data);
    let mut out = String::with_capacity(64);
    for b in digest {
        out.push(HEX[(b >> 4) as usize] as char);
        out.push(HEX[(b & 0xf) as usize] as char);
    }
    out
}

fn verify_sha256_self_test() {
    static VERIFIED: OnceLock<()> = OnceLock::new();
    VERIFIED.get_or_init(|| {
        assert_eq!(
            sha256_hex(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
            "FIPS 180-4 SHA-256 self-test failed for b\"abc\""
        );
        assert_eq!(
            sha256_hex(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
            "FIPS 180-4 SHA-256 self-test failed for empty input"
        );
    });
}

fn assert_frags_sha256_identical(a: &Path, b: &Path, ctx: &str) {
    verify_sha256_self_test();
    let ba = fs::read(a).unwrap_or_else(|e| panic!("{ctx}: read {}: {e}", a.display()));
    let bb = fs::read(b).unwrap_or_else(|e| panic!("{ctx}: read {}: {e}", b.display()));
    let ha = sha256_hex(&ba);
    let hb = sha256_hex(&bb);
    if ha != hb || ba != bb {
        let fa = parse_frags_file(a);
        let fb = parse_frags_file(b);
        panic!(
            "{ctx}: .frags SHA-256 mismatch:\n  A ({}): sha256={ha} ({} bytes, {} frags)\n  B ({}): sha256={hb} ({} bytes, {} frags)",
            a.display(),
            ba.len(),
            fa.fragments.len(),
            b.display(),
            bb.len(),
            fb.fragments.len(),
        );
    }
}

// ============================================================================
// Standalone Opaque-Box Parsers (`.frags`, `.MAT`, All 9 Formats)
// ============================================================================

const FRAG_WIRE_SIZE: usize = 93;

#[derive(Debug, Clone)]
struct ParsedFrag {
    diag: i64,
    x_start: u64,
    y_start: u64,
    x_end: u64,
    y_end: u64,
    length: u64,
    ident: u64,
    score: u64,
    similarity: f32,
    seq_x: u64,
    seq_y: u64,
    block: i64,
    strand: char,
}

impl PartialEq for ParsedFrag {
    fn eq(&self, other: &Self) -> bool {
        self.diag == other.diag
            && self.x_start == other.x_start
            && self.y_start == other.y_start
            && self.x_end == other.x_end
            && self.y_end == other.y_end
            && self.length == other.length
            && self.ident == other.ident
            && self.score == other.score
            && self.similarity.to_bits() == other.similarity.to_bits()
            && self.seq_x == other.seq_x
            && self.seq_y == other.seq_y
            && self.block == other.block
            && self.strand == other.strand
    }
}

impl Eq for ParsedFrag {}

impl ParsedFrag {
    fn pct_identity(&self) -> f64 {
        if self.length == 0 {
            0.0
        } else {
            (self.ident as f64) * 100.0 / (self.length as f64)
        }
    }
}

#[derive(Debug, Clone)]
struct ParsedFragsFile {
    x_total: u64,
    y_total: u64,
    fragments: Vec<ParsedFrag>,
}

fn parse_frags_file(path: &Path) -> ParsedFragsFile {
    let bytes = fs::read(path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    assert!(
        bytes.len() >= 16,
        ".frags file {} shorter than 16-byte header ({} bytes)",
        path.display(),
        bytes.len()
    );
    assert_eq!(
        (bytes.len() - 16) % FRAG_WIRE_SIZE,
        0,
        ".frags file {} body size {} is not a multiple of {FRAG_WIRE_SIZE}",
        path.display(),
        bytes.len() - 16
    );
    let x_total = u64::from_be_bytes(bytes[0..8].try_into().unwrap());
    let y_total = u64::from_be_bytes(bytes[8..16].try_into().unwrap());
    let n = (bytes.len() - 16) / FRAG_WIRE_SIZE;
    let mut fragments = Vec::with_capacity(n);
    for i in 0..n {
        let b = &bytes[16 + i * FRAG_WIRE_SIZE..16 + (i + 1) * FRAG_WIRE_SIZE];
        let strand = match b[92] {
            b'f' => 'f',
            b'r' => 'r',
            other => panic!("invalid strand byte 0x{other:02x} in {}", path.display()),
        };
        fragments.push(ParsedFrag {
            diag: i64::from_be_bytes(b[0..8].try_into().unwrap()),
            x_start: u64::from_be_bytes(b[8..16].try_into().unwrap()),
            y_start: u64::from_be_bytes(b[16..24].try_into().unwrap()),
            x_end: u64::from_be_bytes(b[24..32].try_into().unwrap()),
            y_end: u64::from_be_bytes(b[32..40].try_into().unwrap()),
            length: u64::from_be_bytes(b[40..48].try_into().unwrap()),
            ident: u64::from_be_bytes(b[48..56].try_into().unwrap()),
            score: u64::from_be_bytes(b[56..64].try_into().unwrap()),
            similarity: f32::from_be_bytes(b[64..68].try_into().unwrap()),
            seq_x: u64::from_be_bytes(b[68..76].try_into().unwrap()),
            seq_y: u64::from_be_bytes(b[76..84].try_into().unwrap()),
            block: i64::from_be_bytes(b[84..92].try_into().unwrap()),
            strand,
        });
    }
    ParsedFragsFile {
        x_total,
        y_total,
        fragments,
    }
}

fn assert_canonical_frag_order(frags: &[ParsedFrag], ctx: &str) {
    for w in frags.windows(2) {
        let a = &w[0];
        let b = &w[1];
        let ord = a
            .strand
            .cmp(&b.strand)
            .then_with(|| a.diag.cmp(&b.diag))
            .then_with(|| a.seq_x.cmp(&b.seq_x))
            .then_with(|| a.seq_y.cmp(&b.seq_y))
            .then_with(|| a.x_start.cmp(&b.x_start))
            .then_with(|| b.x_end.cmp(&a.x_end))
            .then_with(|| b.score.cmp(&a.score));
        assert!(
            ord != std::cmp::Ordering::Greater,
            "{ctx}: fragments out of canonical order:\n  prev={a:?}\n  next={b:?}"
        );
        if a.strand == b.strand && a.diag == b.diag && a.seq_x == b.seq_x && a.seq_y == b.seq_y {
            assert!(
                b.x_end > a.x_end,
                "{ctx}: non-deduplicated contained fragment:\n  prev={a:?}\n  next={b:?}"
            );
        }
    }
}

fn parse_mat_file(path: &Path) -> Vec<Vec<u64>> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(
        lines.len(),
        1000,
        ".MAT {} must have 1000 rows, got {}",
        path.display(),
        lines.len()
    );
    let mut rows = Vec::with_capacity(1000);
    for (r, line) in lines.iter().enumerate() {
        assert!(
            line.ends_with('\t'),
            ".MAT {} row {r} missing trailing tab",
            path.display()
        );
        let vals: Vec<u64> = line
            .split_whitespace()
            .map(|s| s.parse::<u64>().expect("valid u64 in .MAT"))
            .collect();
        assert_eq!(
            vals.len(),
            100,
            ".MAT {} row {r} must have 100 columns, got {}",
            path.display(),
            vals.len()
        );
        rows.push(vals);
    }
    rows
}

fn assert_mat_covers_frags(mat: &[Vec<u64>], frags: &[ParsedFrag]) {
    let total: u64 = mat.iter().flat_map(|r| r.iter()).copied().sum();
    assert!(
        total >= frags.len() as u64,
        ".MAT total ({total}) < fragment count ({})",
        frags.len()
    );
    for f in frags {
        let row = (f.length as usize).min(999);
        let col = (f.similarity.max(0.0) as usize).min(99);
        assert!(
            mat[row][col] >= 1,
            ".MAT[{row}][{col}] is 0 for accepted frag (len={}, sim={})",
            f.length,
            f.similarity
        );
    }
}

fn validate_all_9_formats(
    out_dir: &Path,
    stem: &str,
    expect_forward_only: bool,
) -> ParsedFragsFile {
    for suffix in [
        ".frags",
        ".csv",
        ".frags.INF",
        ".frags.MAT",
        ".paf",
        ".blast.tsv",
        ".bedpe",
        ".jsonl",
        ".png",
    ] {
        let p = out_dir.join(format!("{stem}{suffix}"));
        assert!(
            p.exists(),
            "missing expected --format all output {}",
            p.display()
        );
    }

    let ff = parse_frags_file(&out_dir.join(format!("{stem}.frags")));
    let n = ff.fragments.len();

    let inf_text = fs::read_to_string(out_dir.join(format!("{stem}.frags.INF"))).unwrap();
    let inf_lines: Vec<&str> = inf_text.lines().collect();
    assert_eq!(inf_lines.len(), 14, ".frags.INF must have 14 lines");
    assert_eq!(inf_lines[13], "=".repeat(56));
    assert!(inf_lines[6].ends_with(&ff.x_total.to_string()));
    assert!(inf_lines[7].ends_with(&ff.y_total.to_string()));
    assert!(inf_lines[12].ends_with(&n.to_string()));

    let csv_text = fs::read_to_string(out_dir.join(format!("{stem}.csv"))).unwrap();
    let csv_lines: Vec<&str> = csv_text.lines().collect();
    assert_eq!(csv_lines.len(), 17 + n);
    assert_eq!(&csv_lines[..14], &inf_lines[..14]);
    assert_eq!(csv_lines[14], "Total CSB: 0");
    assert_eq!(csv_lines[15], "=".repeat(56));
    assert_eq!(
        csv_lines[16],
        "Type,xStart,yStart,xEnd,yEnd,strand(f/r),block,length,score,ident,similarity,%ident,SeqX,SeqY"
    );
    for (f, row) in ff.fragments.iter().zip(&csv_lines[17..]) {
        let cols: Vec<&str> = row.split(',').collect();
        assert_eq!(cols.len(), 14, "CSV row must have 14 cols: {row}");
        assert_eq!(cols[0], "Frag");
        assert_eq!(cols[5], f.strand.to_string());
        assert_eq!(cols[7].parse::<u64>().unwrap(), f.length);
        assert_eq!(cols[8].parse::<u64>().unwrap(), f.score);
        assert_eq!(cols[9].parse::<u64>().unwrap(), f.ident);
        assert_eq!(cols[12].parse::<u64>().unwrap(), f.seq_x);
        assert_eq!(cols[13].parse::<u64>().unwrap(), f.seq_y);
    }

    let mat = parse_mat_file(&out_dir.join(format!("{stem}.frags.MAT")));
    assert_mat_covers_frags(&mat, &ff.fragments);

    let paf_lines: Vec<String> = fs::read_to_string(out_dir.join(format!("{stem}.paf")))
        .unwrap()
        .lines()
        .map(str::to_string)
        .collect();
    assert_eq!(paf_lines.len(), n);
    for (f, line) in ff.fragments.iter().zip(&paf_lines) {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 15, "PAF must have 15 cols: {line}");
        let expected_strand = if f.strand == 'f' { "+" } else { "-" };
        assert_eq!(cols[4], expected_strand);
        if expect_forward_only {
            assert_eq!(cols[4], "+", "PAF must be '+' under --forward-only");
        }
        assert_eq!(cols[9].parse::<u64>().unwrap(), f.ident);
        assert_eq!(cols[10].parse::<u64>().unwrap(), f.length);
        assert_eq!(cols[11], "255");
        assert_eq!(cols[12], format!("AS:i:{}", f.score));
        assert!(cols[13].starts_with("si:f:"));
        assert_eq!(cols[14], format!("cg:Z:{}M", f.length));
    }

    let blast_lines: Vec<String> = fs::read_to_string(out_dir.join(format!("{stem}.blast.tsv")))
        .unwrap()
        .lines()
        .map(str::to_string)
        .collect();
    assert_eq!(blast_lines.len(), n);
    for (f, line) in ff.fragments.iter().zip(&blast_lines) {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 12, "BLAST must have 12 cols: {line}");
        assert_eq!(cols[2], format!("{:.2}", f.pct_identity()));
        assert_eq!(cols[3].parse::<u64>().unwrap(), f.length);
        assert_eq!(cols[4].parse::<u64>().unwrap(), f.length - f.ident);
        assert_eq!(cols[5], "0");
        let sstart: u64 = cols[8].parse().unwrap();
        let send: u64 = cols[9].parse().unwrap();
        if f.strand == 'f' {
            assert!(sstart <= send);
        } else {
            assert!(sstart >= send);
        }
    }

    let bedpe_lines: Vec<String> = fs::read_to_string(out_dir.join(format!("{stem}.bedpe")))
        .unwrap()
        .lines()
        .map(str::to_string)
        .collect();
    assert_eq!(bedpe_lines.len(), n);
    for (i, (f, line)) in ff.fragments.iter().zip(&bedpe_lines).enumerate() {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 10, "BEDPE must have 10 cols: {line}");
        assert_eq!(cols[6], format!("frag_{i}"));
        assert_eq!(cols[7].parse::<u64>().unwrap(), f.score);
        assert_eq!(cols[8], "+");
        assert_eq!(cols[9], if f.strand == 'f' { "+" } else { "-" });
    }

    let expected_keys: HashSet<&str> = [
        "query_id",
        "query_start",
        "query_end",
        "query_len",
        "target_id",
        "target_start",
        "target_end",
        "target_len",
        "strand",
        "length",
        "ident",
        "pct_identity",
        "score",
        "similarity",
        "seq_x",
        "seq_y",
    ]
    .into_iter()
    .collect();
    let jsonl_lines: Vec<String> = fs::read_to_string(out_dir.join(format!("{stem}.jsonl")))
        .unwrap()
        .lines()
        .map(str::to_string)
        .collect();
    assert_eq!(jsonl_lines.len(), n);
    for line in &jsonl_lines {
        let obj: serde_json::Map<String, serde_json::Value> = serde_json::from_str(line).unwrap();
        let keys: HashSet<&str> = obj.keys().map(String::as_str).collect();
        assert_eq!(keys, expected_keys);
    }

    let png = fs::read(out_dir.join(format!("{stem}.png"))).unwrap();
    assert!(png.len() > 32);
    assert_eq!(&png[0..8], &[137, 80, 78, 71, 13, 10, 26, 10]);
    assert_eq!(&png[12..16], b"IHDR");
    let w = u32::from_be_bytes(png[16..20].try_into().unwrap());
    let h = u32::from_be_bytes(png[20..24].try_into().unwrap());
    assert!(w >= 200 && h >= 200);

    ff
}

// ============================================================================
// Non-Brittle `GECKO_PROFILE=1` Stderr Parser
// ============================================================================

#[derive(Debug, Clone)]
struct ProfileLine {
    stage: String,
    kv: BTreeMap<String, String>,
}

fn parse_profile_lines(stderr: &str) -> Vec<ProfileLine> {
    let mut out = Vec::new();
    for line in stderr.lines() {
        let Some((_, rest)) = line.split_once("[GECKO_PROFILE]") else {
            continue;
        };
        let mut tokens = rest.split_whitespace();
        let Some(stage) = tokens.next() else {
            continue;
        };
        let mut kv = BTreeMap::new();
        for tok in tokens {
            if let Some((k, v)) = tok.split_once('=') {
                kv.insert(k.to_string(), v.to_string());
            }
        }
        out.push(ProfileLine {
            stage: stage.to_string(),
            kv,
        });
    }
    out
}

fn used_minimizer(lines: &[ProfileLine]) -> bool {
    lines.iter().any(|l| {
        l.stage == "minimizer_query"
            || l.stage == "minimizer_build"
            || l.stage == "minimizer_multislab"
    })
}

fn used_exact_stream(lines: &[ProfileLine]) -> bool {
    lines.iter().any(|l| {
        l.stage == "stream_query" || l.stage == "index_build" || l.stage == "index_multislab"
    })
}

fn first_u64_key(lines: &[ProfileLine], stage: &str, key: &str) -> Option<u64> {
    lines
        .iter()
        .find(|l| l.stage == stage)
        .and_then(|l| l.kv.get(key))
        .and_then(|v| v.parse::<u64>().ok())
}

fn sum_u64_key(lines: &[ProfileLine], stage: &str, key: &str) -> Option<u64> {
    let mut found = false;
    let mut sum = 0u64;
    for l in lines {
        if l.stage == stage
            && let Some(val) = l.kv.get(key)
            && let Ok(n) = val.parse::<u64>()
        {
            found = true;
            sum = sum.saturating_add(n);
        }
    }
    found.then_some(sum)
}

fn count_stage(lines: &[ProfileLine], stage: &str) -> usize {
    lines.iter().filter(|l| l.stage == stage).count()
}

fn all_str_keys<'a>(lines: &'a [ProfileLine], stage: &str, key: &str) -> Vec<&'a str> {
    lines
        .iter()
        .filter(|l| l.stage == stage)
        .filter_map(|l| l.kv.get(key).map(String::as_str))
        .collect()
}

// ============================================================================
// Independent Pure-Rust Mathematical Reference Oracle (Zero Internal Imports)
// ============================================================================

const W12S18_PATTERN: &[u8] = b"111010110011010111";
const W14S20_PATTERN: &[u8] = b"11110101100110101111";
const W16S22_PATTERN: &[u8] = b"1111011010110101101111";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct OracleScoring {
    match_score: i64,
    mismatch_penalty: i64,
    transition_penalty: i64,
    n_penalty: i64,
}

impl OracleScoring {
    const DEFAULT: Self = Self {
        match_score: 4,
        mismatch_penalty: 4,
        transition_penalty: 4,
        n_penalty: 1,
    };

    const REGIME_C: Self = Self {
        match_score: 4,
        mismatch_penalty: 5,
        transition_penalty: 1,
        n_penalty: 1,
    };
}

#[derive(Debug, Clone, Copy)]
struct OracleConfig<'a> {
    seed_pattern: &'a [u8],
    max_transitions: u8,
    scoring: OracleScoring,
    min_length: u64,
    min_similarity: f32,
    freq_limit: u64,
    soft_mask: bool,
    forward_only: bool,
}

struct OracleSeq {
    raw: Vec<u8>,
    upper: Vec<u8>,
    seq_idx: Vec<usize>,
    num_records: usize,
}

fn build_oracle_seq(records: &[&str]) -> OracleSeq {
    let mut raw = Vec::new();
    let mut upper = Vec::new();
    let mut seq_idx = Vec::new();
    for (r_idx, seq) in records.iter().enumerate() {
        if r_idx > 0 {
            raw.push(0u8);
            upper.push(0u8);
            seq_idx.push(r_idx);
        }
        for b in seq.bytes() {
            if b == b'*' || b == 0 {
                raw.push(0u8);
                upper.push(0u8);
                seq_idx.push(r_idx);
            } else if b.is_ascii_alphabetic() {
                let norm = match b {
                    b'U' => b'T',
                    b'u' => b't',
                    other => other,
                };
                raw.push(norm);
                upper.push(norm.to_ascii_uppercase());
                seq_idx.push(r_idx);
            }
        }
    }
    OracleSeq {
        raw,
        upper,
        seq_idx,
        num_records: records.len(),
    }
}

fn reverse_complement_oracle_seq(fwd: &OracleSeq) -> OracleSeq {
    let raw: Vec<u8> = fwd.raw.iter().rev().map(|&b| complement_base(b)).collect();
    let upper: Vec<u8> = raw
        .iter()
        .map(|&b| if b == 0 { 0 } else { b.to_ascii_uppercase() })
        .collect();
    let mut seq_idx = Vec::with_capacity(raw.len());
    let mut cur = 0usize;
    for &b in &raw {
        if b == 0 {
            cur += 1;
            seq_idx.push(cur);
        } else {
            seq_idx.push(cur);
        }
    }
    OracleSeq {
        raw,
        upper,
        seq_idx,
        num_records: fwd.num_records,
    }
}

fn is_valid_seed_base(raw_b: u8, soft_mask: bool) -> bool {
    if soft_mask {
        matches!(raw_b, b'A' | b'C' | b'G' | b'T')
    } else {
        matches!(raw_b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't')
    }
}

fn base_to_2bit(upper_b: u8) -> u64 {
    match upper_b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        other => panic!("base_to_2bit called on non-ACGT byte {other}"),
    }
}

fn is_transition_upper(a: u8, b: u8) -> bool {
    matches!(
        (a, b),
        (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C')
    )
}

fn oracle_score_pair(vx: u8, vy: u8, s: &OracleScoring) -> (i64, bool) {
    if vx == b'N' || vy == b'N' {
        (-s.n_penalty, false)
    } else if vx == vy {
        (s.match_score, true)
    } else if is_transition_upper(vx, vy) {
        (-s.transition_penalty, false)
    } else {
        (-s.mismatch_penalty, false)
    }
}

fn extract_care_key(seq: &OracleSeq, pos: usize, pat: &[u8], soft_mask: bool) -> Option<u64> {
    let span = pat.len();
    if pos + span > seq.raw.len() {
        return None;
    }
    let mut key = 0u64;
    for (j, &p) in pat.iter().enumerate() {
        let rb = seq.raw[pos + j];
        if !is_valid_seed_base(rb, soft_mask) {
            return None;
        }
        if p == b'1' {
            key |= base_to_2bit(seq.upper[pos + j]) << (2 * j);
        }
    }
    Some(key)
}

fn dedup_canonical_frags(mut frags: Vec<ParsedFrag>) -> Vec<ParsedFrag> {
    frags.sort_by(|a, b| {
        a.strand
            .cmp(&b.strand)
            .then_with(|| a.diag.cmp(&b.diag))
            .then_with(|| a.seq_x.cmp(&b.seq_x))
            .then_with(|| a.seq_y.cmp(&b.seq_y))
            .then_with(|| a.x_start.cmp(&b.x_start))
            .then_with(|| b.x_end.cmp(&a.x_end))
            .then_with(|| b.score.cmp(&a.score))
    });
    let mut out: Vec<ParsedFrag> = Vec::with_capacity(frags.len());
    for f in frags {
        if let Some(prev) = out.last()
            && prev.strand == f.strand
            && prev.diag == f.diag
            && prev.seq_x == f.seq_x
            && prev.seq_y == f.seq_y
            && f.x_end <= prev.x_end
        {
            continue;
        }
        out.push(f);
    }
    out
}

/// Independent brute-force mathematical oracle for GECKO `compare`.
/// Computes exact `Vec<ParsedFrag>` directly from the mathematical definition
/// without diagonal-cache shortcuts or internal crate imports.
fn oracle_compare(
    query_records: &[&str],
    ref_records: &[&str],
    cfg: &OracleConfig<'_>,
) -> Vec<ParsedFrag> {
    assert!(cfg.max_transitions <= 1);
    let span = cfg.seed_pattern.len();
    assert!((4..=32).contains(&span));
    let care_positions: Vec<usize> = cfg
        .seed_pattern
        .iter()
        .enumerate()
        .filter_map(|(i, &b)| (b == b'1').then_some(i))
        .collect();

    let q = build_oracle_seq(query_records);
    let ref_fwd = build_oracle_seq(ref_records);
    let ref_rev = reverse_complement_oracle_seq(&ref_fwd);

    let mut raw_frags = Vec::new();
    let strands: &[(&OracleSeq, char)] = if cfg.forward_only {
        &[(&ref_fwd, 'f')]
    } else {
        &[(&ref_fwd, 'f'), (&ref_rev, 'r')]
    };

    for &(t, strand) in strands {
        if t.raw.len() < span || q.raw.len() < span {
            continue;
        }
        // Index all valid target seeds by exact masked care-key, applying per-strand freq_limit.
        let mut target_index: HashMap<u64, Vec<usize>> = HashMap::new();
        for pos_y in 0..=(t.raw.len() - span) {
            if let Some(k) = extract_care_key(t, pos_y, cfg.seed_pattern, cfg.soft_mask) {
                target_index.entry(k).or_default().push(pos_y);
            }
        }
        target_index.retain(|_, positions| (positions.len() as u64) <= cfg.freq_limit);

        let mut probe_keys = Vec::with_capacity(1 + care_positions.len());
        for pos_x in 0..=(q.raw.len() - span) {
            let Some(qk) = extract_care_key(&q, pos_x, cfg.seed_pattern, cfg.soft_mask) else {
                continue;
            };
            probe_keys.clear();
            probe_keys.push(qk);
            if cfg.max_transitions == 1 {
                for &j in &care_positions {
                    probe_keys.push(qk ^ (2u64 << (2 * j)));
                }
            }

            for &pk in &probe_keys {
                let Some(hits) = target_index.get(&pk) else {
                    continue;
                };
                for &pos_y in hits {
                    // Seed score over ALL `span` positions (including don't-care and any T=1 flip).
                    let mut seed_score = 0i64;
                    let mut seed_ident = 0u64;
                    for j in 0..span {
                        let (delta, is_match) =
                            oracle_score_pair(q.upper[pos_x + j], t.upper[pos_y + j], &cfg.scoring);
                        seed_score += delta;
                        if is_match {
                            seed_ident += 1;
                        }
                    }

                    // Phase 1: forward extension (strict `>` peak, strict `< 0` stop after step).
                    let mut xfil_max = pos_x + span - 1;
                    let mut ycol_max = pos_y + span - 1;
                    let mut fscore = seed_score;
                    let mut fscore_max = seed_score;
                    let mut n_ident = seed_ident;
                    let mut max_ident = seed_ident;
                    let max_fwd =
                        (q.upper.len() - (pos_x + span)).min(t.upper.len() - (pos_y + span));
                    for d in 0..max_fwd {
                        let xf = pos_x + span + d;
                        let yc = pos_y + span + d;
                        let vx = q.upper[xf];
                        let vy = t.upper[yc];
                        if vx == 0 || vy == 0 {
                            break;
                        }
                        let (delta, is_match) = oracle_score_pair(vx, vy, &cfg.scoring);
                        fscore += delta;
                        if is_match {
                            n_ident += 1;
                            if fscore > fscore_max {
                                fscore_max = fscore;
                                xfil_max = xf;
                                ycol_max = yc;
                                max_ident = n_ident;
                            }
                        }
                        if fscore < 0 {
                            break;
                        }
                    }

                    // Phase 2: backward extension initialized from forward peak.
                    let mut xfil_max2 = pos_x;
                    let mut ycol_max2 = pos_y;
                    let mut bscore = fscore_max;
                    let mut bscore_max = fscore_max;
                    let mut bn_ident = max_ident;
                    let mut bmax_ident = max_ident;
                    let max_bwd = pos_x.min(pos_y);
                    for d in 1..=max_bwd {
                        let xf = pos_x - d;
                        let yc = pos_y - d;
                        let vx = q.upper[xf];
                        let vy = t.upper[yc];
                        if vx == 0 || vy == 0 {
                            break;
                        }
                        let (delta, is_match) = oracle_score_pair(vx, vy, &cfg.scoring);
                        bscore += delta;
                        if is_match {
                            bn_ident += 1;
                            if bscore > bscore_max {
                                bscore_max = bscore;
                                xfil_max2 = xf;
                                ycol_max2 = yc;
                                bmax_ident = bn_ident;
                            }
                        }
                        if bscore < 0 {
                            break;
                        }
                    }

                    // Phase 3: strict `>` acceptance + exact f64->f32 similarity cast.
                    let length = (xfil_max - xfil_max2 + 1) as u64;
                    let score = bscore_max.max(0) as u64;
                    let similarity = ((score as f64) * 100.0
                        / ((length as f64) * (cfg.scoring.match_score as f64)))
                        as f32;
                    if length > cfg.min_length && similarity > cfg.min_similarity {
                        let diag = pos_x as i64 - pos_y as i64;
                        let sx = q.seq_idx[pos_x] as u64;
                        let sy_target = t.seq_idx[pos_y] as u64;
                        let sy_out = if strand == 'f' {
                            sy_target
                        } else {
                            (t.num_records as u64 - 1) - sy_target
                        };
                        raw_frags.push(ParsedFrag {
                            diag,
                            x_start: xfil_max2 as u64 - sx,
                            y_start: ycol_max2 as u64 - sy_target,
                            x_end: xfil_max as u64 - sx,
                            y_end: ycol_max as u64 - sy_target,
                            length,
                            ident: bmax_ident,
                            score,
                            similarity,
                            seq_x: sx,
                            seq_y: sy_out,
                            block: 0,
                            strand,
                        });
                    }
                }
            }
        }
    }

    dedup_canonical_frags(raw_frags)
}

fn assert_matches_oracle(
    actual: &[ParsedFrag],
    expected: &[ParsedFrag],
    ctx: &str,
) {
    assert_canonical_frag_order(actual, ctx);
    if actual != expected {
        panic!(
            "{ctx}: fragment mismatch vs independent oracle\n  actual   ({}): {:?}\n  expected ({}): {:?}",
            actual.len(),
            &actual[..actual.len().min(8)],
            expected.len(),
            &expected[..expected.len().min(8)],
        );
    }
}

// ============================================================================
// Shared CUDA Static Verification Harness (Ungated — Matches e2e_wave3.rs)
// ============================================================================

const CUDA_REQUIRED_ARCHS: [&str; 4] = ["sm_75", "sm_80", "sm_86", "sm_89"];

struct CudaCheckResult {
    success: bool,
    exit_code: Option<i32>,
    out_dir: Option<PathBuf>,
    cfgs: Vec<String>,
    linked_libs: Vec<String>,
    warnings: Vec<String>,
    errors: Vec<String>,
    stderr: String,
}

#[derive(Debug, Clone)]
struct CudaResourceInfo {
    member: String,
    fn_name: String,
    reg: u32,
    stack: u64,
    local: u64,
}

#[derive(Debug, Clone, Default)]
struct CudaSassStats {
    member: String,
    fn_name: String,
    total_insns: usize,
    stl_count: usize,
    ldl_count: usize,
}

fn cached_cuda_cargo_check() -> &'static CudaCheckResult {
    static RESULT: OnceLock<CudaCheckResult> = OnceLock::new();
    RESULT.get_or_init(|| {
        let out = Command::new("cargo")
            .args([
                "check",
                "-p",
                "gecko-cli",
                "--features",
                "cuda",
                "--message-format=json",
            ])
            .current_dir(repo_root())
            .env_remove("GECKO_CUDA_ARCH")
            .output()
            .expect("failed to run cargo check --features cuda");

        let stdout = String::from_utf8_lossy(&out.stdout);
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        let mut out_dir = None;
        let mut cfgs = Vec::new();
        let mut linked_libs = Vec::new();
        let mut warnings = Vec::new();
        let mut errors = Vec::new();

        for line in stdout.lines() {
            let Ok(v) = serde_json::from_str::<serde_json::Value>(line) else {
                continue;
            };
            let reason = v["reason"].as_str().unwrap_or("");
            let pkg = v["package_id"].as_str().unwrap_or("");
            if reason == "build-script-executed" && pkg.contains("gecko-cuda") {
                if let Some(d) = v["out_dir"].as_str() {
                    out_dir = Some(PathBuf::from(d));
                }
                if let Some(arr) = v["cfgs"].as_array() {
                    cfgs = arr
                        .iter()
                        .filter_map(|x| x.as_str().map(str::to_string))
                        .collect();
                }
                if let Some(arr) = v["linked_libs"].as_array() {
                    linked_libs = arr
                        .iter()
                        .filter_map(|x| x.as_str().map(str::to_string))
                        .collect();
                }
            } else if reason == "compiler-message"
                && (pkg.contains("gecko-cuda") || pkg.contains("gecko-cli"))
            {
                let level = v["message"]["level"].as_str().unwrap_or("");
                let rendered = v["message"]["rendered"].as_str().unwrap_or("").to_string();
                if level == "warning" {
                    warnings.push(rendered);
                } else if level == "error" {
                    errors.push(rendered);
                }
            }
        }

        CudaCheckResult {
            success: out.status.success(),
            exit_code: out.status.code(),
            out_dir,
            cfgs,
            linked_libs,
            warnings,
            errors,
            stderr,
        }
    })
}

fn cuda_archive_path() -> PathBuf {
    let res = cached_cuda_cargo_check();
    assert!(
        res.success,
        "cargo check -p gecko-cli --features cuda failed (exit {:?}):\nerrors: {:?}\nstderr:\n{}",
        res.exit_code, res.errors, res.stderr
    );
    let out_dir = res
        .out_dir
        .as_ref()
        .expect("gecko-cuda build script out_dir must be reported by cargo check");
    let archive = out_dir.join("libgecko_cuda_kernels.a");
    assert!(
        archive.exists(),
        "missing static CUDA kernel archive {}",
        archive.display()
    );
    archive
}

fn is_third_party_cuda_kernel(mangled: &str) -> bool {
    const THIRD_PARTY_PREFIXES: &[&str] = &[
        "_ZN3cub",
        "_ZN6thrust",
        "_ZN4cuda",
        "_ZN4cccl",
        "_ZN3std",
        "_ZN6nvidia",
        "_ZN18cooperative_groups",
    ];
    THIRD_PARTY_PREFIXES.iter().any(|p| mangled.starts_with(p))
}

fn is_itanium_single_char_builtin(b: u8) -> bool {
    matches!(
        b,
        b'v' | b'w'
            | b'b'
            | b'c'
            | b'a'
            | b'h'
            | b's'
            | b't'
            | b'i'
            | b'j'
            | b'l'
            | b'm'
            | b'x'
            | b'y'
            | b'n'
            | b'o'
            | b'f'
            | b'd'
            | b'e'
            | b'g'
            | b'z'
    )
}

/// Pure-Rust recursive-descent cursor for the subset of the Itanium C++ ABI
/// grammar used by CUDA `__global__` template instantiations:
/// `<source-name>`, `<nested-name>`, `<template-args>`, `<template-arg>`,
/// `<expr-primary>` (`L<type><value>E` / `L_Z...E`), `<type>` (builtins,
/// qualifiers, structs/enums, arrays, functions, pointer-to-member,
/// substitutions, template params), and argument packs (`J...E`).
struct ItaniumCursor<'a> {
    bytes: &'a [u8],
    pos: usize,
}

impl<'a> ItaniumCursor<'a> {
    const MAX_DEPTH: usize = 64;

    fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, pos: 0 }
    }

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.pos).copied()
    }

    fn consume_byte(&mut self, expected: u8) -> Option<()> {
        if self.peek() == Some(expected) {
            self.pos += 1;
            Some(())
        } else {
            None
        }
    }

    fn skip_source_name(&mut self) -> Option<&'a str> {
        let first = self.peek()?;
        if !first.is_ascii_digit() || first == b'0' {
            return None;
        }
        let digit_start = self.pos;
        while let Some(b) = self.peek() {
            if b.is_ascii_digit() {
                self.pos += 1;
            } else {
                break;
            }
        }
        let len_str = std::str::from_utf8(&self.bytes[digit_start..self.pos]).ok()?;
        let len: usize = len_str.parse().ok()?;
        if len == 0 {
            return None;
        }
        let name_start = self.pos;
        let name_end = name_start.checked_add(len)?;
        if name_end > self.bytes.len() {
            return None;
        }
        self.pos = name_end;
        std::str::from_utf8(&self.bytes[name_start..name_end]).ok()
    }

    fn skip_abi_tags(&mut self) -> Option<()> {
        while self.peek() == Some(b'B') {
            self.pos += 1;
            self.skip_source_name()?;
        }
        Some(())
    }

    fn skip_unqualified_name(&mut self) -> Option<()> {
        if self.peek() == Some(b'L') {
            self.pos += 1;
        }
        self.skip_source_name()?;
        self.skip_abi_tags()
    }

    fn skip_seq_id_and_underscore(&mut self) -> Option<()> {
        while let Some(b) = self.peek() {
            if b == b'_' {
                self.pos += 1;
                return Some(());
            }
            if b.is_ascii_digit() || b.is_ascii_uppercase() {
                self.pos += 1;
            } else {
                return None;
            }
        }
        None
    }

    fn skip_substitution(&mut self, depth: usize) -> Option<()> {
        if depth > Self::MAX_DEPTH {
            return None;
        }
        self.consume_byte(b'S')?;
        match self.peek()? {
            b'_' | b'0'..=b'9' | b'A'..=b'Z' => {
                self.skip_seq_id_and_underscore()?;
            }
            b't' => {
                self.pos += 1;
                self.skip_unqualified_name()?;
            }
            b'a' | b'b' | b's' | b'i' | b'o' | b'd' => {
                self.pos += 1;
            }
            _ => return None,
        }
        if self.peek() == Some(b'I') {
            self.skip_template_args(depth + 1)?;
        }
        Some(())
    }

    fn skip_nested_name(&mut self, depth: usize) -> Option<()> {
        if depth > Self::MAX_DEPTH {
            return None;
        }
        self.consume_byte(b'N')?;
        while let Some(b) = self.peek() {
            match b {
                b'E' => {
                    self.pos += 1;
                    return Some(());
                }
                b'r' | b'V' | b'K' | b'R' | b'O' => {
                    self.pos += 1;
                }
                b'I' => self.skip_template_args(depth + 1)?,
                b'S' => self.skip_substitution(depth + 1)?,
                b'T' => {
                    self.pos += 1;
                    self.skip_seq_id_and_underscore()?;
                    if self.peek() == Some(b'I') {
                        self.skip_template_args(depth + 1)?;
                    }
                }
                b'L' => {
                    self.pos += 1;
                    self.skip_source_name()?;
                    self.skip_abi_tags()?;
                }
                b'1'..=b'9' => {
                    self.skip_source_name()?;
                    self.skip_abi_tags()?;
                }
                b'D' => {
                    let next = *self.bytes.get(self.pos + 1)?;
                    match next {
                        b'0'..=b'2' => self.pos += 2,
                        b't' | b'T' => {
                            self.pos += 2;
                            self.skip_balanced_until_e(depth + 1)?;
                        }
                        _ => return None,
                    }
                }
                b'C' => {
                    let next = *self.bytes.get(self.pos + 1)?;
                    if matches!(next, b'1'..=b'3') {
                        self.pos += 2;
                    } else {
                        return None;
                    }
                }
                _ => return None,
            }
        }
        None
    }

    fn skip_type(&mut self, depth: usize) -> Option<()> {
        if depth > Self::MAX_DEPTH {
            return None;
        }
        let b = self.peek()?;
        match b {
            b'r' | b'V' | b'K' | b'P' | b'R' | b'O' | b'C' | b'G' => {
                self.pos += 1;
                self.skip_type(depth + 1)
            }
            b'U' => {
                self.pos += 1;
                self.skip_source_name()?;
                if self.peek() == Some(b'I') {
                    self.skip_template_args(depth + 1)?;
                }
                self.skip_type(depth + 1)
            }
            c if is_itanium_single_char_builtin(c) => {
                self.pos += 1;
                Some(())
            }
            b'D' => {
                let next = *self.bytes.get(self.pos + 1)?;
                match next {
                    b'd' | b'e' | b'f' | b'h' | b'i' | b's' | b'u' | b'n' | b'a' | b'c' => {
                        self.pos += 2;
                        Some(())
                    }
                    b'F' => {
                        self.pos += 2;
                        while let Some(c) = self.peek() {
                            self.pos += 1;
                            if c == b'_' {
                                return Some(());
                            }
                        }
                        None
                    }
                    b'p' => {
                        self.pos += 2;
                        self.skip_type(depth + 1)
                    }
                    b't' | b'T' => {
                        self.pos += 2;
                        self.skip_balanced_until_e(depth + 1)
                    }
                    _ => None,
                }
            }
            b'u' => {
                self.pos += 1;
                self.skip_source_name()?;
                if self.peek() == Some(b'I') {
                    self.skip_template_args(depth + 1)?;
                }
                Some(())
            }
            b'N' => self.skip_nested_name(depth + 1),
            b'1'..=b'9' => {
                self.skip_source_name()?;
                self.skip_abi_tags()?;
                if self.peek() == Some(b'I') {
                    self.skip_template_args(depth + 1)?;
                }
                Some(())
            }
            b'S' => self.skip_substitution(depth + 1),
            b'T' => {
                self.pos += 1;
                self.skip_seq_id_and_underscore()?;
                if self.peek() == Some(b'I') {
                    self.skip_template_args(depth + 1)?;
                }
                Some(())
            }
            b'A' => {
                self.pos += 1;
                while let Some(c) = self.peek() {
                    self.pos += 1;
                    if c == b'_' {
                        return self.skip_type(depth + 1);
                    }
                }
                None
            }
            b'F' => {
                self.pos += 1;
                if self.peek() == Some(b'Y') {
                    self.pos += 1;
                }
                while self.peek() != Some(b'E') {
                    self.skip_type(depth + 1)?;
                }
                self.consume_byte(b'E')
            }
            b'M' => {
                self.pos += 1;
                self.skip_type(depth + 1)?;
                self.skip_type(depth + 1)
            }
            _ => None,
        }
    }

    fn skip_expr_primary(&mut self, depth: usize) -> Option<()> {
        if depth > Self::MAX_DEPTH {
            return None;
        }
        self.consume_byte(b'L')?;
        if self.bytes[self.pos..].starts_with(b"_Z") {
            self.pos += 2;
            return self.skip_balanced_until_e(depth + 1);
        }
        // Standard literal: `L <type> [n] <digits-or-lower-hex> E`.
        // Parsing `<type>` first consumes single-char builtins (`b`, `i`, `j`, `m`, ...),
        // length-prefixed enum types (`6MyEnum`), and nested enum types (`N3ns16MyEnumE`),
        // then consumes the literal value without confusing value digits for `<source-name>` lengths.
        self.skip_type(depth + 1)?;
        if self.peek() == Some(b'n') {
            self.pos += 1;
        }
        while let Some(b) = self.peek() {
            if b == b'E' {
                break;
            }
            if b.is_ascii_digit() || matches!(b, b'a'..=b'f') {
                self.pos += 1;
            } else {
                return None;
            }
        }
        self.consume_byte(b'E')
    }

    fn skip_balanced_until_e(&mut self, depth: usize) -> Option<()> {
        if depth > Self::MAX_DEPTH {
            return None;
        }
        while let Some(b) = self.peek() {
            match b {
                b'E' => {
                    self.pos += 1;
                    return Some(());
                }
                b'L' => self.skip_expr_primary(depth + 1)?,
                b'I' => self.skip_template_args(depth + 1)?,
                b'N' => self.skip_nested_name(depth + 1)?,
                b'X' | b'J' => {
                    self.pos += 1;
                    self.skip_balanced_until_e(depth + 1)?;
                }
                b'S' => self.skip_substitution(depth + 1)?,
                b'1'..=b'9' => {
                    self.skip_source_name()?;
                    self.skip_abi_tags()?;
                }
                _ => self.pos += 1,
            }
        }
        None
    }

    fn skip_template_arg(
        &mut self,
        mut out_top_builtin: Option<&mut Vec<char>>,
        depth: usize,
    ) -> Option<()> {
        if depth > Self::MAX_DEPTH {
            return None;
        }
        match self.peek()? {
            b'L' => self.skip_expr_primary(depth + 1),
            b'X' => {
                self.pos += 1;
                self.skip_balanced_until_e(depth + 1)
            }
            b'J' => {
                self.pos += 1;
                while self.peek() != Some(b'E') {
                    self.skip_template_arg(out_top_builtin.as_deref_mut(), depth + 1)?;
                }
                self.consume_byte(b'E')
            }
            _ => {
                if let Some(out) = out_top_builtin {
                    let saved = self.pos;
                    while matches!(self.peek(), Some(b'K' | b'V' | b'r')) {
                        self.pos += 1;
                    }
                    if let Some(b) = self.peek()
                        && is_itanium_single_char_builtin(b)
                    {
                        self.pos += 1;
                        out.push(b as char);
                        return Some(());
                    }
                    self.pos = saved;
                }
                self.skip_type(depth + 1)
            }
        }
    }

    fn skip_template_args(&mut self, depth: usize) -> Option<()> {
        if depth > Self::MAX_DEPTH {
            return None;
        }
        self.consume_byte(b'I')?;
        if self.peek() == Some(b'E') {
            return None;
        }
        while self.peek() != Some(b'E') {
            self.skip_template_arg(None, depth + 1)?;
        }
        self.consume_byte(b'E')
    }
}

/// Pure-Rust Itanium ABI parser for top-level `__global__` symbols
/// `_Z[L]<len><name>[I<tmpl>E]<sig>`. Returns `None` for namespaced `_ZN...` symbols
/// or malformed encodings.
fn parse_itanium_top_level_kernel(mangled: &str) -> Option<(&str, Option<&str>)> {
    let rest = mangled.strip_prefix("_Z")?;
    let rest = rest.strip_prefix('L').unwrap_or(rest);
    let mut cur = ItaniumCursor::new(rest.as_bytes());
    let base_name = cur.skip_source_name()?;
    cur.skip_abi_tags()?;
    if cur.peek() != Some(b'I') {
        return Some((base_name, None));
    }
    let tmpl_start = cur.pos + 1;
    cur.skip_template_args(0)?;
    let tmpl_end = cur.pos - 1;
    Some((base_name, Some(&rest[tmpl_start..tmpl_end])))
}

/// Extract parsed top-level builtin type template argument codes
/// (e.g. `"Lb0ELb1Ejj"` -> `Some(['j', 'j'])`, `"11SpacedParam"` -> `Some([])`,
/// `"9EILPolicym"` -> `Some(['m'])`).
fn extract_builtin_type_template_args(tmpl: &str) -> Option<Vec<char>> {
    let mut cur = ItaniumCursor::new(tmpl.as_bytes());
    let mut builtins = Vec::new();
    while cur.pos < cur.bytes.len() {
        cur.skip_template_arg(Some(&mut builtins), 0)?;
    }
    Some(builtins)
}

/// True iff this custom kernel instantiation is a 32-bit fast-path variant
/// (not `_u64` and no 64-bit integer builtin type template arg: `m`/`l`/`y`/`x`).
fn is_32bit_fast_instantiation(base_name: &str, tmpl_args: Option<&str>) -> bool {
    if base_name.contains("_u64") {
        return false;
    }
    match tmpl_args {
        None => true,
        Some(t) => {
            let builtins = extract_builtin_type_template_args(t).unwrap_or_else(|| {
                panic!(
                    "failed to parse Itanium ABI template args `{t}` for kernel `{base_name}`"
                )
            });
            !builtins
                .iter()
                .any(|&code| matches!(code, 'm' | 'l' | 'y' | 'x'))
        }
    }
}

/// Deterministic inline self-test covering non-zero literals, negative literals,
/// enum literals, struct names containing `'m'`/`'L'`, nested names/templates,
/// qualifiers/substitutions, 64-bit builtins (`m`/`l`/`y`/`x`), `_u64`, and malformed inputs.
fn assert_itanium_abi_parser_self_test() {
    type ItaniumSelfTestCase<'a> = (&'a str, &'a str, Option<&'a str>, &'a [char], bool);
    let valid_cases: &[ItaniumSelfTestCase<'_>] = &[
        ("_Z25query_left_maximal_kernelILb0ELb1EjjEvv", "query_left_maximal_kernel", Some("Lb0ELb1Ejj"), &['j', 'j'], true),
        ("_Z25query_left_maximal_kernelILb1ELb0EjjEvv", "query_left_maximal_kernel", Some("Lb1ELb0Ejj"), &['j', 'j'], true),
        ("_Z24query_transitions_kernelILb1EjjEvv", "query_transitions_kernel", Some("Lb1Ejj"), &['j', 'j'], true),
        ("_Z24query_transitions_kernelILb1EjmEvv", "query_transitions_kernel", Some("Lb1Ejm"), &['j', 'm'], false),
        ("_Z26direct_spaced_probe_kernelILi32EjjEvv", "direct_spaced_probe_kernel", Some("Li32Ejj"), &['j', 'j'], true),
        ("_Z26direct_spaced_probe_kernelILb1ELi16ELin1ELj32EjjEvv", "direct_spaced_probe_kernel", Some("Lb1ELi16ELin1ELj32Ejj"), &['j', 'j'], true),
        ("_Z26direct_spaced_probe_kernelILm0EjjEvv", "direct_spaced_probe_kernel", Some("Lm0Ejj"), &['j', 'j'], true),
        ("_Z26direct_spaced_probe_kernelI11SpacedParamEvv", "direct_spaced_probe_kernel", Some("11SpacedParam"), &[], true),
        ("_Z26direct_spaced_probe_kernelI11SpacedParammEvv", "direct_spaced_probe_kernel", Some("11SpacedParamm"), &['m'], false),
        ("_Z26direct_spaced_probe_kernelI9EILPolicyEvv", "direct_spaced_probe_kernel", Some("9EILPolicy"), &[], true),
        ("_Z26direct_spaced_probe_kernelI9EILPolicymEvv", "direct_spaced_probe_kernel", Some("9EILPolicym"), &['m'], false),
        ("_Z26direct_spaced_probe_kernelIL6MyEnum0EEvv", "direct_spaced_probe_kernel", Some("L6MyEnum0E"), &[], true),
        ("_Z26direct_spaced_probe_kernelILN3ns16MyEnumEn1EjjEvv", "direct_spaced_probe_kernel", Some("LN3ns16MyEnumEn1Ejj"), &['j', 'j'], true),
        ("_Z26direct_spaced_probe_kernelIN3ns18MyStructEEvv", "direct_spaced_probe_kernel", Some("N3ns18MyStructE"), &[], true),
        ("_Z26direct_spaced_probe_kernelIN3ns18MyStructIjmEEjjEvv", "direct_spaced_probe_kernel", Some("N3ns18MyStructIjmEEjj"), &['j', 'j'], true),
        ("_Z26direct_spaced_probe_kernelIPKmjEvv", "direct_spaced_probe_kernel", Some("PKmj"), &['j'], true),
        ("_Z26direct_spaced_probe_kernelIKmjEvv", "direct_spaced_probe_kernel", Some("Kmj"), &['m', 'j'], false),
        ("_Z26direct_spaced_probe_kernelI3BarIiES0_IlEEvv", "direct_spaced_probe_kernel", Some("3BarIiES0_IlE"), &[], true),
        ("_Z26direct_spaced_probe_kernelISt4pairIjjES0_IjmEEvv", "direct_spaced_probe_kernel", Some("St4pairIjjES0_IjmE"), &[], true),
        ("_Z26direct_spaced_probe_kernelILb1ElEvv", "direct_spaced_probe_kernel", Some("Lb1El"), &['l'], false),
        ("_Z26direct_spaced_probe_kernelILb1EyEvv", "direct_spaced_probe_kernel", Some("Lb1Ey"), &['y'], false),
        ("_Z26direct_spaced_probe_kernelILb1ExEvv", "direct_spaced_probe_kernel", Some("Lb1Ex"), &['x'], false),
        ("_ZL26direct_spaced_probe_kernelILb1EEvv", "direct_spaced_probe_kernel", Some("Lb1E"), &[], true),
        ("_Z23extend_short_kernel_u64PKm", "extend_short_kernel_u64", None, &[], false),
        ("_Z19extend_short_kernelPKm", "extend_short_kernel", None, &[], true),
    ];
    for &(sym, exp_base, exp_tmpl, exp_builtins, exp_fast32) in valid_cases {
        let parsed = parse_itanium_top_level_kernel(sym);
        assert_eq!(
            parsed,
            Some((exp_base, exp_tmpl)),
            "Itanium parser self-test failed for `{sym}`"
        );
        if let Some(t) = exp_tmpl {
            assert_eq!(
                extract_builtin_type_template_args(t).as_deref(),
                Some(exp_builtins),
                "builtin extraction self-test failed for `{sym}` (`{t}`)"
            );
        }
        assert_eq!(
            is_32bit_fast_instantiation(exp_base, exp_tmpl),
            exp_fast32,
            "32-bit fast classification self-test failed for `{sym}`"
        );
    }
    // Namespaced and malformed symbols must return None
    assert_eq!(
        parse_itanium_top_level_kernel("_ZN3cub11EmptyKernelIvEEvv"),
        None
    );
    assert_eq!(
        parse_itanium_top_level_kernel("_Z26direct_spaced_probe_kernelILb1E"),
        None
    );
    assert_eq!(
        parse_itanium_top_level_kernel("_Z26direct_spaced_probe_kernelIEvv"),
        None
    );
}

fn extract_member_name(trimmed: &str) -> Option<String> {
    let rest = trimmed.strip_prefix("member ")?;
    let without_colon = rest.strip_suffix(':').unwrap_or(rest);
    let member_name = without_colon
        .rsplit_once(':')
        .map(|(_, obj)| obj)
        .unwrap_or(without_colon);
    Some(member_name.to_string())
}

fn parse_cuobjdump_archive_members(
    stdout: &str,
    entry_marker: &str,
) -> BTreeMap<String, Vec<String>> {
    let mut by_member: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut current_member: Option<String> = None;
    for line in stdout.lines() {
        let trimmed = line.trim();
        if let Some(member_name) = extract_member_name(trimmed) {
            by_member.entry(member_name.clone()).or_default();
            current_member = Some(member_name);
        } else if trimmed.contains(entry_marker)
            && let Some(member) = current_member.as_ref()
        {
            by_member
                .entry(member.clone())
                .or_default()
                .push(trimmed.to_string());
        }
    }
    by_member
}

fn load_cuda_resource_usage(arch: &str) -> Vec<CudaResourceInfo> {
    let archive = cuda_archive_path();
    let out = Command::new("cuobjdump")
        .args([
            "-arch",
            arch,
            "--dump-resource-usage",
            archive.to_str().unwrap(),
        ])
        .output()
        .expect("failed to execute cuobjdump --dump-resource-usage");
    assert!(
        out.status.success(),
        "cuobjdump -arch {arch} --dump-resource-usage failed:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    let mut entries = Vec::new();
    let mut current_member = String::new();
    let mut pending_fn: Option<String> = None;

    for line in stdout.lines() {
        let trimmed = line.trim();
        if let Some(member) = extract_member_name(trimmed) {
            current_member = member;
            pending_fn = None;
        } else if let Some(rest) = trimmed.strip_prefix("Function ")
            && let Some(name) = rest.strip_suffix(':')
        {
            pending_fn = Some(name.trim().to_string());
        } else if trimmed.contains("REG:")
            && let Some(fn_name) = pending_fn.take()
        {
            let mut reg = 0u32;
            let mut stack = 0u64;
            let mut local = 0u64;
            for tok in trimmed.split_whitespace() {
                if let Some(v) = tok.strip_prefix("REG:") {
                    reg = v.parse().expect("valid REG integer");
                } else if let Some(v) = tok.strip_prefix("STACK:") {
                    stack = v.parse().expect("valid STACK integer");
                } else if let Some(v) = tok.strip_prefix("LOCAL:") {
                    local = v.parse().expect("valid LOCAL integer");
                }
            }
            entries.push(CudaResourceInfo {
                member: current_member.clone(),
                fn_name,
                reg,
                stack,
                local,
            });
        }
    }
    entries
}

fn cached_cuda_resource_usage(arch: &str) -> &'static Vec<CudaResourceInfo> {
    static RES_75: OnceLock<Vec<CudaResourceInfo>> = OnceLock::new();
    static RES_80: OnceLock<Vec<CudaResourceInfo>> = OnceLock::new();
    static RES_86: OnceLock<Vec<CudaResourceInfo>> = OnceLock::new();
    static RES_89: OnceLock<Vec<CudaResourceInfo>> = OnceLock::new();
    match arch {
        "sm_75" => RES_75.get_or_init(|| load_cuda_resource_usage("sm_75")),
        "sm_80" => RES_80.get_or_init(|| load_cuda_resource_usage("sm_80")),
        "sm_86" => RES_86.get_or_init(|| load_cuda_resource_usage("sm_86")),
        "sm_89" => RES_89.get_or_init(|| load_cuda_resource_usage("sm_89")),
        other => panic!("unsupported arch cache key: {other}"),
    }
}

fn load_cuda_sass_stats(arch: &str) -> Vec<CudaSassStats> {
    let archive = cuda_archive_path();
    let out = Command::new("cuobjdump")
        .args(["-arch", arch, "--dump-sass", archive.to_str().unwrap()])
        .output()
        .expect("failed to execute cuobjdump --dump-sass");
    assert!(
        out.status.success(),
        "cuobjdump -arch {arch} --dump-sass failed:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8_lossy(&out.stdout);
    let mut stats = Vec::new();
    let mut current_member = String::new();
    let mut active: Option<CudaSassStats> = None;

    for line in stdout.lines() {
        let trimmed = line.trim();
        if let Some(member) = extract_member_name(trimmed) {
            if let Some(cur) = active.take() {
                stats.push(cur);
            }
            current_member = member;
        } else if let Some(rest) = trimmed.strip_prefix("Function :") {
            if let Some(cur) = active.take() {
                stats.push(cur);
            }
            active = Some(CudaSassStats {
                member: current_member.clone(),
                fn_name: rest.trim().to_string(),
                ..CudaSassStats::default()
            });
        } else if let Some(cur) = active.as_mut()
            && trimmed.starts_with("/*")
            && let Some((_, after_pc)) = trimmed.split_once("*/")
            && after_pc.contains(';')
        {
            let body = after_pc.split(';').next().unwrap_or("");
            let Some(opcode) = body.split_whitespace().find(|tok| !tok.starts_with('@')) else {
                continue;
            };
            if opcode.starts_with('.') {
                continue;
            }
            let base_op = opcode.split('.').next().unwrap_or(opcode);
            cur.total_insns += 1;
            match base_op {
                "STL" => cur.stl_count += 1,
                "LDL" => cur.ldl_count += 1,
                _ => {}
            }
        }
    }
    if let Some(cur) = active.take() {
        stats.push(cur);
    }
    stats
}

fn cached_cuda_sass_stats(arch: &str) -> &'static Vec<CudaSassStats> {
    static SASS_75: OnceLock<Vec<CudaSassStats>> = OnceLock::new();
    static SASS_80: OnceLock<Vec<CudaSassStats>> = OnceLock::new();
    static SASS_86: OnceLock<Vec<CudaSassStats>> = OnceLock::new();
    static SASS_89: OnceLock<Vec<CudaSassStats>> = OnceLock::new();
    match arch {
        "sm_75" => SASS_75.get_or_init(|| load_cuda_sass_stats("sm_75")),
        "sm_80" => SASS_80.get_or_init(|| load_cuda_sass_stats("sm_80")),
        "sm_86" => SASS_86.get_or_init(|| load_cuda_sass_stats("sm_86")),
        "sm_89" => SASS_89.get_or_init(|| load_cuda_sass_stats("sm_89")),
        other => panic!("unsupported arch cache key: {other}"),
    }
}

// ============================================================================
// TIER 1 — Feature Coverage (10 Tests: 5 CPU + 5 CUDA)
// ============================================================================

#[test]
fn tier1_w4_transitions_1_weighted_scoring_regimes_vs_oracle() {
    let tmp = tempfile::tempdir().unwrap();

    // Craft 5 isolated synthetic blocks separated by unmatchable random spacers so we test:
    //  1. Single-care transition (pos 6 in w12s18) + don't-care transversions (pos 3, 8, 12)
    //     on EVERY 18-bp window -> found ONLY by T=1, missed by T=0!
    //  2. Two care-position transitions on every 18-bp window (every 7 bp) -> rejected even by T=1!
    //  3. One care-position transversion in every 18-bp window -> rejected even by T=1!
    //  4. Reverse-strand single-care transition HSP (A<->G and C<->T on revcomp) -> found ONLY by T=1!
    //  5. Exact match block with mixed transitions & transversions in flanks -> found by T=0 & T=1,
    //     scoring & similarity differ strictly across weighted regimes.
    // Period-8 transitions (`0, 8, 16, ...`) mathematically guarantee for w12s18 (`111010110011010111`):
    //  - 0 windows with 0 care transitions (so T=0 finds ZERO seeds!),
    //  - 4/8 windows with exactly 1 care transition + 1 don't-care transition (so T=1 finds the HSP!),
    //  - Similarity = 84.4% under +4/-1/-5 and 75.0% under +4/-4 (both > 55%).
    let b1_q = pseudo_dna(0x4101, 140);
    let ts_pos_b1: Vec<usize> = (0..140).step_by(8).collect();
    let b1_r = mutate_transitions_at(&b1_q, &ts_pos_b1);

    // Block 2: transitions every 4 bp -> every w12s18 window has 3 care transitions (>= 2) -> 0 seeds even for T=1.
    let b2_q = pseudo_dna(0x4102, 140);
    let ts_pos_b2: Vec<usize> = (0..140).step_by(4).collect();
    let b2_r = mutate_transitions_at(&b2_q, &ts_pos_b2);

    // Block 3: transversion every 5 bp -> every w12s18 window has >= 1 care transversion -> 0 seeds even for T=1.
    let b3_q = pseudo_dna(0x4103, 140);
    let tv_pos_b3: Vec<usize> = (1..140).step_by(5).collect();
    let b3_r = mutate_transversions_at(&b3_q, &tv_pos_b3);

    // Block 4: reverse-strand single-care transition HSP (period 8 -> missed by T=0, found by T=1!).
    let b4_q = pseudo_dna(0x4104, 140);
    let b4_ts_pos: Vec<usize> = (0..140).step_by(8).collect();
    let b4_r = revcomp(&mutate_transitions_at(&b4_q, &b4_ts_pos));

    // Block 5: exact core + transition-rich flanks.
    let b5_q = pseudo_dna(0x4105, 160);
    let b5_ts: Vec<usize> = (0..50).step_by(3).chain((110..160).step_by(3)).collect();
    let b5_r = mutate_transitions_at(&b5_q, &b5_ts);

    // Use distinct spacer lengths in query vs reference so blocks sit on distinct diagonals.
    let q_seq = format!(
        "{}{}{}{}{}{}{}{}{}{}{}",
        pseudo_dna(0x4201, 60),
        b1_q,
        pseudo_dna(0x4202, 60),
        b2_q,
        pseudo_dna(0x4203, 60),
        b3_q,
        pseudo_dna(0x4204, 60),
        b4_q,
        pseudo_dna(0x4205, 60),
        b5_q,
        pseudo_dna(0x4206, 60),
    );
    let r_seq = format!(
        "{}{}{}{}{}{}{}{}{}{}{}",
        pseudo_dna(0x4301, 60),
        b1_r,
        pseudo_dna(0x4302, 110),
        b2_r,
        pseudo_dna(0x4303, 130),
        b3_r,
        pseudo_dna(0x4304, 150),
        b4_r,
        pseudo_dna(0x4305, 170),
        b5_r,
        pseudo_dna(0x4306, 60),
    );

    let q_path = tmp.path().join("q.fa");
    let r_path = tmp.path().join("r.fa");
    write_fasta(&q_path, &[("q0", &q_seq)]);
    write_fasta(&r_path, &[("r0", &r_seq)]);

    // Sanity check on the fixture design: T=0 misses b1 & b4, while T=1 finds b1, b4, b5
    // and rejects b2 & b3.
    let regimes: &[(&str, OracleScoring)] = &[
        ("regime_c_4_1_5", OracleScoring::REGIME_C),
        (
            "weighted_4_2_4",
            OracleScoring {
                match_score: 4,
                mismatch_penalty: 4,
                transition_penalty: 2,
                n_penalty: 1,
            },
        ),
        (
            "weighted_2_1_3",
            OracleScoring {
                match_score: 2,
                mismatch_penalty: 3,
                transition_penalty: 1,
                n_penalty: 1,
            },
        ),
        ("default_4_4_4", OracleScoring::DEFAULT),
    ];

    // Verify T=0 vs T=1 on Regime C first.
    let out_t0 = tmp.path().join("t0");
    let res_t0 = run_gecko(&[
        "compare",
        q_path.to_str().unwrap(),
        r_path.to_str().unwrap(),
        "--backend",
        "cpu",
        "--spaced-seed",
        "w12s18",
        "--transitions",
        "0",
        "--match-score",
        "4",
        "--transition-penalty",
        "1",
        "--mismatch-penalty",
        "5",
        "-l",
        "60",
        "-s",
        "55",
        "-f",
        "frags",
        "-o",
        out_t0.to_str().unwrap(),
    ]);
    assert_success(&res_t0, "tier1 T=0 Regime C");
    let frags_t0 = parse_frags_file(&out_t0.join("q-r.frags")).fragments;
    let oracle_t0 = oracle_compare(
        &[&q_seq],
        &[&r_seq],
        &OracleConfig {
            seed_pattern: W12S18_PATTERN,
            max_transitions: 0,
            scoring: OracleScoring::REGIME_C,
            min_length: 60,
            min_similarity: 55.0,
            freq_limit: 1000,
            soft_mask: true,
            forward_only: false,
        },
    );
    assert_matches_oracle(&frags_t0, &oracle_t0, "tier1 T=0 Regime C");
    assert_eq!(
        frags_t0.len(),
        1,
        "T=0 must find only block 5 (missed b1 & b4)"
    );

    for &(label, sc) in regimes {
        let out_dir = tmp.path().join(label);
        let ms = sc.match_score.to_string();
        let tp = sc.transition_penalty.to_string();
        let mp = sc.mismatch_penalty.to_string();
        let np = sc.n_penalty.to_string();
        let res = run_gecko(&[
            "compare",
            q_path.to_str().unwrap(),
            r_path.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--transitions",
            "1",
            "--match-score",
            &ms,
            "--transition-penalty",
            &tp,
            "--mismatch-penalty",
            &mp,
            "--n-penalty",
            &np,
            "-l",
            "60",
            "-s",
            "55",
            "-f",
            "frags",
            "-o",
            out_dir.to_str().unwrap(),
        ]);
        assert_success(&res, label);
        let actual = parse_frags_file(&out_dir.join("q-r.frags")).fragments;
        let expected = oracle_compare(
            &[&q_seq],
            &[&r_seq],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: 1,
                scoring: sc,
                min_length: 60,
                min_similarity: 55.0,
                freq_limit: 1000,
                soft_mask: true,
                forward_only: false,
            },
        );
        assert_matches_oracle(&actual, &expected, label);

        // Must find block 1 ('f'), block 4 ('r'), and block 5 ('f'), while strictly rejecting
        // block 2 (2 care transitions) and block 3 (1 care transversion)!
        assert_eq!(
            actual.len(),
            3,
            "{label}: T=1 must find exactly b1 ('f'), b4 ('r'), b5 ('f') and reject b2/b3; got {actual:?}"
        );
        let fwd_cnt = actual.iter().filter(|f| f.strand == 'f').count();
        let rev_cnt = actual.iter().filter(|f| f.strand == 'r').count();
        assert_eq!(fwd_cnt, 2, "{label}: expected 2 forward HSPs (b1, b5)");
        assert_eq!(rev_cnt, 1, "{label}: expected 1 reverse HSP (b4)");
    }

    // Also verify unconstrained don't-care positions under T=1: isolate a SINGLE w12s18 window
    // [50..68) with ALL 6 don't-care positions transversion-mutated AND 1 care position (56)
    // transition-mutated, surrounded by period-5 transversion flanks (0 T=0 and 0 T=1 flank
    // windows). T=0 must emit 0 fragments while T=1 must emit exactly 1 fragment matching oracle.
    let dc_base = pseudo_dna(0x4199, 180);
    // w12s18 window at offset 50..68: don't-care indices are 3,5,8,9,12,14; care idx 6.
    let mut dc_r = mutate_transversions_at(&dc_base, &[53, 55, 58, 59, 62, 64]);
    dc_r = mutate_transitions_at(&dc_r, &[56]);
    // Period-5 transversions in both flanks guarantee 0 T=0 and 0 T=1 windows outside [50..68).
    let flank_tv: Vec<usize> = (4..50).step_by(5).chain((71..180).step_by(5)).collect();
    dc_r = mutate_transversions_at(&dc_r, &flank_tv);
    let q_dc = tmp.path().join("q_dc.fa");
    let r_dc = tmp.path().join("r_dc.fa");
    write_fasta(&q_dc, &[("qd", &dc_base)]);
    write_fasta(&r_dc, &[("rd", &dc_r)]);

    for t in [0u8, 1u8] {
        let t_s = t.to_string();
        let out_dc = tmp.path().join(format!("out_dc_t{t}"));
        let res_dc = run_gecko(&[
            "compare",
            q_dc.to_str().unwrap(),
            r_dc.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--transitions",
            &t_s,
            "--match-score",
            "4",
            "--transition-penalty",
            "1",
            "--mismatch-penalty",
            "5",
            "-l",
            "40",
            "-s",
            "50",
            "-f",
            "frags",
            "-o",
            out_dc.to_str().unwrap(),
        ]);
        let dc_label = format!("don't-care unconstrained T={t}");
        assert_success(&res_dc, &dc_label);
        let actual_dc = parse_frags_file(&out_dc.join("q_dc-r_dc.frags")).fragments;
        let expected_dc = oracle_compare(
            &[&dc_base],
            &[&dc_r],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: t,
                scoring: OracleScoring::REGIME_C,
                min_length: 40,
                min_similarity: 50.0,
                freq_limit: 1000,
                soft_mask: true,
                forward_only: false,
            },
        );
        assert_matches_oracle(&actual_dc, &expected_dc, &dc_label);
        if t == 0 {
            assert_eq!(
                actual_dc.len(),
                0,
                "don't-care isolated fixture must emit 0 fragments at T=0; got {actual_dc:?}"
            );
        } else {
            assert_eq!(
                actual_dc.len(),
                1,
                "don't-care isolated fixture must emit exactly 1 fragment at T=1; got {actual_dc:?}"
            );
            assert_eq!(actual_dc[0].strand, 'f');
            assert_eq!(actual_dc[0].length, 180);
            assert_eq!(actual_dc[0].ident, 141);
            assert_eq!(actual_dc[0].score, 373);
        }
    }
}

#[test]
fn tier1_w4_transitions_0_with_transition_penalty_vs_oracle() {
    let tmp = tempfile::tempdir().unwrap();

    // Forward and reverse blocks with exact seed cores surrounded by mixed transitions
    // and transversions so `--transition-penalty` visibly shifts peak endpoints, scores,
    // and similarities even when `--transitions 0`.
    let f_core = pseudo_dna(0x4210, 220);
    let mut f_ref = f_core.clone();
    // Left flank: transitions every 3 bp; right flank: alternating transitions & transversions.
    let f_ts: Vec<usize> = (0..80).step_by(3).chain((140..220).step_by(4)).collect();
    let f_tv: Vec<usize> = (142..220).step_by(8).collect();
    f_ref = mutate_transitions_at(&f_ref, &f_ts);
    f_ref = mutate_transversions_at(&f_ref, &f_tv);

    let r_core = pseudo_dna(0x4211, 200);
    let r_ts: Vec<usize> = (0..70).step_by(3).chain((130..200).step_by(3)).collect();
    let r_ref = revcomp(&mutate_transitions_at(&r_core, &r_ts));

    let q_seq = format!(
        "{}{}{}{}{}",
        pseudo_dna(0x4220, 50),
        f_core,
        pseudo_dna(0x4221, 50),
        r_core,
        pseudo_dna(0x4222, 50)
    );
    let r_seq = format!(
        "{}{}{}{}{}",
        pseudo_dna(0x4230, 50),
        f_ref,
        pseudo_dna(0x4231, 50),
        r_ref,
        pseudo_dna(0x4232, 50)
    );

    let q_path = tmp.path().join("q.fa");
    let r_path = tmp.path().join("r.fa");
    write_fasta(&q_path, &[("q0", &q_seq)]);
    write_fasta(&r_path, &[("r0", &r_seq)]);

    let regimes: &[(&str, OracleScoring)] = &[
        ("t0_4_1_5", OracleScoring::REGIME_C),
        (
            "t0_4_2_4",
            OracleScoring {
                match_score: 4,
                mismatch_penalty: 4,
                transition_penalty: 2,
                n_penalty: 1,
            },
        ),
        (
            "t0_2_1_3",
            OracleScoring {
                match_score: 2,
                mismatch_penalty: 3,
                transition_penalty: 1,
                n_penalty: 1,
            },
        ),
        (
            "t0_4_0_5",
            OracleScoring {
                match_score: 4,
                mismatch_penalty: 5,
                transition_penalty: 0,
                n_penalty: 1,
            },
        ),
    ];

    let mut scores_by_regime = Vec::new();
    for &(label, sc) in regimes {
        let out_dir = tmp.path().join(label);
        let ms = sc.match_score.to_string();
        let tp = sc.transition_penalty.to_string();
        let mp = sc.mismatch_penalty.to_string();
        let np = sc.n_penalty.to_string();
        let res = run_gecko(&[
            "compare",
            q_path.to_str().unwrap(),
            r_path.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--transitions",
            "0",
            "--match-score",
            &ms,
            "--transition-penalty",
            &tp,
            "--mismatch-penalty",
            &mp,
            "--n-penalty",
            &np,
            "-l",
            "40",
            "-s",
            "50",
            "-f",
            "frags",
            "-o",
            out_dir.to_str().unwrap(),
        ]);
        assert_success(&res, label);
        let actual = parse_frags_file(&out_dir.join("q-r.frags")).fragments;
        let expected = oracle_compare(
            &[&q_seq],
            &[&r_seq],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: 0,
                scoring: sc,
                min_length: 40,
                min_similarity: 50.0,
                freq_limit: 1000,
                soft_mask: true,
                forward_only: false,
            },
        );
        assert_matches_oracle(&actual, &expected, label);
        assert_eq!(actual.len(), 2, "{label}: expected 1 fwd + 1 rev HSP");
        scores_by_regime.push((label, actual[0].score));
    }

    // `+4/-0/-5` must yield a strictly higher score on the transition-rich flank than `+4/-1/-5`.
    let score_4_1_5 = scores_by_regime
        .iter()
        .find(|(l, _)| *l == "t0_4_1_5")
        .unwrap()
        .1;
    let score_4_0_5 = scores_by_regime
        .iter()
        .find(|(l, _)| *l == "t0_4_0_5")
        .unwrap()
        .1;
    assert!(
        score_4_0_5 > score_4_1_5,
        "t0_4_0_5 score ({score_4_0_5}) must strictly exceed t0_4_1_5 ({score_4_1_5})"
    );
}

#[test]
fn tier1_w4_transitions_and_scoring_negative_cli_validation() {
    let tmp = tempfile::tempdir().unwrap();
    let q_path = tmp.path().join("q.fa");
    let r_path = tmp.path().join("r.fa");
    let seq = pseudo_dna(0x4300, 120);
    write_fasta(&q_path, &[("q0", &seq)]);
    write_fasta(&r_path, &[("r0", &seq)]);

    let q_s = q_path.to_str().unwrap();
    let r_s = r_path.to_str().unwrap();

    let invalid_cases: &[(&str, &[&str])] = &[
        ("transitions 2", &["--transitions", "2"]),
        ("transitions 255", &["--transitions", "255"]),
        ("transitions -1", &["--transitions", "-1"]),
        ("transitions abc", &["--transitions", "abc"]),
        ("match-score 0", &["--match-score", "0"]),
        ("match-score=-1", &["--match-score=-1"]),
        ("match-score -1", &["--match-score", "-1"]),
        ("mismatch-penalty=-1", &["--mismatch-penalty=-1"]),
        ("mismatch-penalty -1", &["--mismatch-penalty", "-1"]),
        ("transition-penalty=-1", &["--transition-penalty=-1"]),
        ("transition-penalty -1", &["--transition-penalty", "-1"]),
        ("n-penalty=-1", &["--n-penalty=-1"]),
        ("n-penalty -1", &["--n-penalty", "-1"]),
        ("spaced-seed empty", &["--spaced-seed", ""]),
        ("spaced-seed span<4", &["--spaced-seed", "111"]),
        ("spaced-seed leading 0", &["--spaced-seed", "011110"]),
        ("spaced-seed asymmetric", &["--spaced-seed", "111011"]),
        ("spaced-seed weight<4", &["--spaced-seed", "100001"]),
        ("spaced-seed invalid preset", &["--spaced-seed", "w99s99"]),
        ("spaced-seed invalid char", &["--spaced-seed", "11211"]),
        ("two-hit 0", &["--two-hit", "0"]),
        ("seeding bogus", &["--seeding", "bogus"]),
        ("memory 2T", &["--memory", "2T"]),
        (
            "spaced-seed span>32",
            &["--spaced-seed", "111111111111111111111111111111111"],
        ),
        ("min-similarity 101", &["-s", "101"]),
        ("min-similarity=-1", &["--min-similarity=-1"]),
        ("min-similarity -1", &["-s", "-1"]),
        ("word-length 3", &["-k", "3"]),
        ("word-length 33", &["-k", "33"]),
    ];

    for (idx, &(label, extra_args)) in invalid_cases.iter().enumerate() {
        let out_dir = tmp.path().join(format!("neg_{idx}"));
        let mut args = vec![
            "compare",
            q_s,
            r_s,
            "--backend",
            "cpu",
            "-f",
            "frags",
            "-o",
            out_dir.to_str().unwrap(),
        ];
        args.extend_from_slice(extra_args);
        let out = run_gecko(&args);
        assert_clean_failure(&out, label);
    }
}

#[test]
fn tier1_w4_spaced_seeds_presets_and_custom_weights_fl20_fl100() {
    let tmp = tempfile::tempdir().unwrap();

    // Build a synthetic fixture with:
    //  - A high-copy 30-bp tandem repeat repeated 35 times in the reference (> fl=20, <= fl=100)
    //    so fl=20 drops those repeat seeds while fl=100 keeps them!
    //  - A 160-bp forward HSP and a 900-bp reverse HSP (so both `-l 50 -s 50` and `-l 750 -s 75`
    //    produce non-empty, verified fragments!).
    let repeat_unit = pseudo_dna(0x4401, 30);
    let hsp_short = pseudo_dna(0x4402, 160);
    let hsp_long = pseudo_dna(0x4403, 900);
    let hsp_long_mut = mutate_transversions_at(&hsp_long, &(40..860).step_by(30).collect::<Vec<_>>());

    let mut r_seq = String::new();
    r_seq.push_str(&pseudo_dna(0x4410, 60));
    for _ in 0..35 {
        r_seq.push_str(&repeat_unit);
        r_seq.push_str("NNNN"); // break cross-boundary seeds so repeat count is exact
    }
    r_seq.push_str(&pseudo_dna(0x4411, 60));
    r_seq.push_str(&hsp_short);
    r_seq.push_str(&pseudo_dna(0x4412, 60));
    r_seq.push_str(&revcomp(&hsp_long_mut));
    r_seq.push_str(&pseudo_dna(0x4413, 60));

    // Query contains a 90-bp block of the repeat (3 copies separated by 0? No, 1 clean 70-bp
    // block built from repeat_unit + flank so fl=100 finds the repeat HSPs while fl=20 skips them!)
    let q_repeat_hsp = format!("{}{}{}", repeat_unit, "AA", repeat_unit);
    let q_seq = format!(
        "{}{}{}{}{}{}{}",
        pseudo_dna(0x4420, 60),
        q_repeat_hsp,
        pseudo_dna(0x4421, 60),
        hsp_short,
        pseudo_dna(0x4422, 60),
        hsp_long,
        pseudo_dna(0x4423, 60),
    );

    let q_path = tmp.path().join("q.fa");
    let r_path = tmp.path().join("r.fa");
    write_fasta(&q_path, &[("q0", &q_seq)]);
    write_fasta(&r_path, &[("r0", &r_seq)]);

    // Test presets (w12s18, w14s20, w16s22) + custom weight<=12 (w10s14, w12s16) + custom weight>12 (w14s19).
    let custom_w10s14 = b"11101100110111"; // span=14, weight=10 (<=10 -> DirectCsr post-W4-M1 even on tiny ref!)
    let custom_w12s16 = b"1110111001110111"; // span=16, weight=12
    let custom_w14s19 = b"1111011010101101111"; // span=19, weight=14 (>12 -> HashCsr)

    let seeds: &[(&str, &str, &[u8])] = &[
        ("w12s18", "w12s18", W12S18_PATTERN),
        ("w14s20", "w14s20", W14S20_PATTERN),
        ("w16s22", "w16s22", W16S22_PATTERN),
        ("custom_w10s14", "11101100110111", custom_w10s14),
        ("custom_w12s16", "1110111001110111", custom_w12s16),
        ("custom_w14s19", "1111011010101101111", custom_w14s19),
    ];

    for &(label, cli_seed, pat) in seeds {
        for &(fl, min_len, min_sim) in &[(20u64, 50u64, 50.0f32), (100u64, 50u64, 50.0f32), (20u64, 750u64, 75.0f32)] {
            let tag = format!("{label}_fl{fl}_l{min_len}");
            let out_dir = tmp.path().join(&tag);
            let fl_s = fl.to_string();
            let l_s = min_len.to_string();
            let s_s = format!("{min_sim}");
            let res = run_gecko(&[
                "compare",
                q_path.to_str().unwrap(),
                r_path.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                cli_seed,
                "--freq-limit",
                &fl_s,
                "-l",
                &l_s,
                "-s",
                &s_s,
                "-f",
                "frags",
                "-o",
                out_dir.to_str().unwrap(),
            ]);
            assert_success(&res, &tag);
            let actual = parse_frags_file(&out_dir.join("q-r.frags")).fragments;
            let expected = oracle_compare(
                &[&q_seq],
                &[&r_seq],
                &OracleConfig {
                    seed_pattern: pat,
                    max_transitions: 0,
                    scoring: OracleScoring::DEFAULT,
                    min_length: min_len,
                    min_similarity: min_sim,
                    freq_limit: fl,
                    soft_mask: true,
                    forward_only: false,
                },
            );
            assert_matches_oracle(&actual, &expected, &tag);
            assert!(!actual.is_empty(), "{tag}: expected non-empty fragments");
        }
    }

    // Explicitly verify freq_limit repeat filtering on w12s18 with -l 25 -s 50:
    // repeat_unit (len 30) appears 35x in ref (> 20, <= 100), so fl=100 MUST yield strictly
    // more fragments than fl=20, and both MUST match the oracle bit-for-bit.
    let mut fl_counts = Vec::new();
    for fl in [20u64, 100u64] {
        let out_dir = tmp.path().join(format!("rep_fl{fl}"));
        let fl_s = fl.to_string();
        let res = run_gecko(&[
            "compare",
            q_path.to_str().unwrap(),
            r_path.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--freq-limit",
            &fl_s,
            "-l",
            "25",
            "-s",
            "50",
            "-f",
            "frags",
            "-o",
            out_dir.to_str().unwrap(),
        ]);
        assert_success(&res, &format!("repeat fl={fl}"));
        let actual = parse_frags_file(&out_dir.join("q-r.frags")).fragments;
        let expected = oracle_compare(
            &[&q_seq],
            &[&r_seq],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: 0,
                scoring: OracleScoring::DEFAULT,
                min_length: 25,
                min_similarity: 50.0,
                freq_limit: fl,
                soft_mask: true,
                forward_only: false,
            },
        );
        assert_matches_oracle(&actual, &expected, &format!("repeat fl={fl}"));
        fl_counts.push(actual.len());
    }
    assert!(
        fl_counts[1] > fl_counts[0],
        "fl=100 ({}) must find strictly more repeat HSPs than fl=20 ({})",
        fl_counts[1],
        fl_counts[0]
    );
}

#[test]
fn tier1_w4_default_contiguous_k16_k32_seeding_modes_and_flags() {
    let tmp = tempfile::tempdir().unwrap();

    // Fixture with:
    //  - 1 forward HSP with lowercase middle (220 bp) -> tests soft-mask vs --no-soft-mask
    //  - 1 reverse HSP (220 bp) -> tests --forward-only exact forward subset
    //  - 1 isolated single-seed 50-bp HSP (1 exact 16-mer surrounded by 3-match/1-mismatch flanks)
    //    plus a dual-seed 160-bp HSP -> tests --two-hit / --two-hit=40 single-seed suppression
    //    vs dual-seed preservation!
    let hsp_fwd = pseudo_dna(0x4501, 240);
    let hsp_fwd_lower = lowercase_at(&hsp_fwd, &(90..150).collect::<Vec<_>>());
    let hsp_rev = pseudo_dna(0x4502, 240);

    // Single-seed 52-bp hit for k=16: only positions [18..34) form an exact 16-mer; flanks have
    // a transversion every 10 bp so NO second 16-mer exists on this diagonal, yet score = 48*4 - 4*4 = 176
    // (length=52 > 40, sim=84.6% > 60%).
    let single_seed_q = pseudo_dna(0x4503, 52);
    let single_seed_r = mutate_transversions_at(&single_seed_q, &[6, 16, 35, 45]);

    let q_seq = format!(
        "{}{}{}{}{}{}{}",
        pseudo_dna(0x4510, 80),
        hsp_fwd_lower,
        pseudo_dna(0x4511, 80),
        hsp_rev,
        pseudo_dna(0x4512, 80),
        single_seed_q,
        pseudo_dna(0x4513, 80),
    );
    let r_seq = format!(
        "{}{}{}{}{}{}{}",
        pseudo_dna(0x4520, 80),
        hsp_fwd_lower,
        pseudo_dna(0x4521, 80),
        revcomp(&hsp_rev),
        pseudo_dna(0x4522, 80),
        single_seed_r,
        pseudo_dna(0x4523, 80),
    );

    let q_path = tmp.path().join("q.fa");
    let r_path = tmp.path().join("r.fa");
    write_fasta(&q_path, &[("q0", &q_seq)]);
    write_fasta(&r_path, &[("r0", &r_seq)]);

    // 1. -k 16 and -k 32: --seeding auto vs --seeding exact SHA-256 parity (soft-masked & --no-soft-mask).
    for k in [16usize, 32usize] {
        for no_sm in [false, true] {
            let k_s = k.to_string();
            let mut frags_paths = Vec::new();
            for seeding in ["auto", "exact"] {
                let tag = format!("k{k}_nosm{no_sm}_{seeding}");
                let out_dir = tmp.path().join(&tag);
                let mut args = vec![
                    "compare",
                    q_path.to_str().unwrap(),
                    r_path.to_str().unwrap(),
                    "--backend",
                    "cpu",
                    "-k",
                    &k_s,
                    "-l",
                    "40",
                    "-s",
                    "60",
                    "--seeding",
                    seeding,
                    "-f",
                    "frags",
                    "-o",
                    out_dir.to_str().unwrap(),
                ];
                if no_sm {
                    args.push("--no-soft-mask");
                }
                let out = run_gecko_with_env(&args, &[("GECKO_PROFILE", Some("1"))]);
                assert_success(&out, &tag);
                let prof = parse_profile_lines(&String::from_utf8_lossy(&out.stderr));
                if k == 32 && seeding == "auto" {
                    assert!(used_minimizer(&prof), "{tag}: k=32 auto must use minimizer");
                } else {
                    assert!(
                        used_exact_stream(&prof),
                        "{tag}: expected exact stream for k={k} seeding={seeding}"
                    );
                }
                frags_paths.push(out_dir.join("q-r.frags"));
            }
            assert_frags_sha256_identical(
                &frags_paths[0],
                &frags_paths[1],
                &format!("k={k} no_sm={no_sm} auto vs exact"),
            );
            let parsed = parse_frags_file(&frags_paths[0]).fragments;
            assert!(parsed.len() >= 2, "k={k} no_sm={no_sm}: expected >= 2 HSPs");
        }
    }

    // 2. --forward-only exact forward subset on -k 32.
    let out_both = tmp.path().join("k32_both");
    let out_fwd = tmp.path().join("k32_fwd");
    assert_success(
        &run_gecko(&[
            "compare",
            q_path.to_str().unwrap(),
            r_path.to_str().unwrap(),
            "--backend",
            "cpu",
            "-k",
            "32",
            "-l",
            "40",
            "-s",
            "60",
            "-f",
            "frags",
            "-o",
            out_both.to_str().unwrap(),
        ]),
        "k32 both",
    );
    assert_success(
        &run_gecko(&[
            "compare",
            q_path.to_str().unwrap(),
            r_path.to_str().unwrap(),
            "--backend",
            "cpu",
            "-k",
            "32",
            "-l",
            "40",
            "-s",
            "60",
            "--forward-only",
            "-f",
            "frags",
            "-o",
            out_fwd.to_str().unwrap(),
        ]),
        "k32 forward-only",
    );
    let both_frags = parse_frags_file(&out_both.join("q-r.frags")).fragments;
    let fwd_frags = parse_frags_file(&out_fwd.join("q-r.frags")).fragments;
    let expected_fwd: Vec<ParsedFrag> = both_frags
        .iter()
        .filter(|f| f.strand == 'f')
        .cloned()
        .collect();
    assert!(
        both_frags.iter().any(|f| f.strand == 'r'),
        "both-strands fixture must contain reverse HSP"
    );
    assert_eq!(
        fwd_frags, expected_fwd,
        "--forward-only must equal exact forward subset"
    );

    // 3. --two-hit and --two-hit=40: preserve dual-seed HSPs, suppress isolated single-seed hit.
    let out_1hit = tmp.path().join("k16_1hit");
    let out_2hit_def = tmp.path().join("k16_2hit_def");
    let out_2hit_40 = tmp.path().join("k16_2hit_40");
    assert_success(
        &run_gecko(&[
            "compare",
            q_path.to_str().unwrap(),
            r_path.to_str().unwrap(),
            "--backend",
            "cpu",
            "-k",
            "16",
            "-l",
            "40",
            "-s",
            "60",
            "-f",
            "frags",
            "-o",
            out_1hit.to_str().unwrap(),
        ]),
        "k16 1-hit",
    );
    assert_success(
        &run_gecko(&[
            "compare",
            q_path.to_str().unwrap(),
            r_path.to_str().unwrap(),
            "--backend",
            "cpu",
            "-k",
            "16",
            "-l",
            "40",
            "-s",
            "60",
            "--two-hit",
            "-f",
            "frags",
            "-o",
            out_2hit_def.to_str().unwrap(),
        ]),
        "k16 --two-hit",
    );
    assert_success(
        &run_gecko(&[
            "compare",
            q_path.to_str().unwrap(),
            r_path.to_str().unwrap(),
            "--backend",
            "cpu",
            "-k",
            "16",
            "-l",
            "40",
            "-s",
            "60",
            "--two-hit=40",
            "-f",
            "frags",
            "-o",
            out_2hit_40.to_str().unwrap(),
        ]),
        "k16 --two-hit=40",
    );
    assert_frags_sha256_identical(
        &out_2hit_def.join("q-r.frags"),
        &out_2hit_40.join("q-r.frags"),
        "--two-hit default must equal --two-hit=40",
    );
    let frags_1hit = parse_frags_file(&out_1hit.join("q-r.frags")).fragments;
    let frags_2hit = parse_frags_file(&out_2hit_40.join("q-r.frags")).fragments;
    assert_eq!(
        frags_1hit.len(),
        3,
        "1-hit k=16 must find fwd HSP + rev HSP + isolated single-seed hit; got {frags_1hit:?}"
    );
    assert_eq!(
        frags_2hit.len(),
        2,
        "--two-hit=40 must suppress isolated single-seed hit while preserving both long HSPs; got {frags_2hit:?}"
    );
    assert!(
        frags_2hit.iter().all(|f| f.length >= 200),
        "--two-hit must preserve both 240-bp dual-seed HSPs"
    );
}

#[test]
fn tier1_w4_cuda_cargo_check_features_cuda_clean() {
    let res = cached_cuda_cargo_check();
    assert!(
        res.success,
        "cargo check -p gecko-cli --features cuda failed (exit {:?}):\nerrors: {:?}\nstderr:\n{}",
        res.exit_code, res.errors, res.stderr
    );
    assert!(
        res.errors.is_empty(),
        "expected 0 compiler errors in gecko-cuda/gecko-cli, got: {:?}",
        res.errors
    );
    assert!(
        res.warnings.is_empty(),
        "expected 0 compiler warnings in gecko-cuda/gecko-cli, got: {:?}",
        res.warnings
    );
    assert!(
        res.cfgs.iter().any(|c| c == "has_cuda_kernels"),
        "expected has_cuda_kernels cfg from build.rs, got {:?}",
        res.cfgs
    );
    assert!(
        res.linked_libs
            .iter()
            .any(|l| l == "static=gecko_cuda_kernels"),
        "expected static=gecko_cuda_kernels linked lib, got {:?}",
        res.linked_libs
    );
    let archive = cuda_archive_path();
    assert!(
        fs::metadata(&archive).unwrap().len() > 0,
        "libgecko_cuda_kernels.a must be non-empty"
    );
}

#[test]
fn tier1_w4_cuda_all_archive_members_multi_arch_cubins_and_ptx() {
    let archive = cuda_archive_path();
    let archive_str = archive.to_str().unwrap();

    let ar_out = Command::new("ar")
        .args(["t", archive_str])
        .output()
        .expect("failed to execute ar t");
    assert_success(&ar_out, "ar t libgecko_cuda_kernels.a");
    let ar_members: BTreeSet<String> = String::from_utf8_lossy(&ar_out.stdout)
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .map(str::to_string)
        .collect();

    for req in [
        "cuda_index.o",
        "cuda_query.o",
        "cuda_extend.o",
        "cuda_minimizer.o",
        "cuda_bridge.o",
    ] {
        assert!(
            ar_members.contains(req),
            "missing required archive member {req}; found {ar_members:?}"
        );
    }

    let elf_out = Command::new("cuobjdump")
        .args(["--list-elf", archive_str])
        .output()
        .expect("failed to run cuobjdump --list-elf");
    assert_success(&elf_out, "cuobjdump --list-elf");
    let elf_by_member =
        parse_cuobjdump_archive_members(&String::from_utf8_lossy(&elf_out.stdout), "ELF file");

    let ptx_out = Command::new("cuobjdump")
        .args(["--list-ptx", archive_str])
        .output()
        .expect("failed to run cuobjdump --list-ptx");
    assert_success(&ptx_out, "cuobjdump --list-ptx");
    let ptx_by_member =
        parse_cuobjdump_archive_members(&String::from_utf8_lossy(&ptx_out.stdout), "PTX file");

    for member in &ar_members {
        let elfs = elf_by_member
            .get(member)
            .unwrap_or_else(|| panic!("member {member} missing from cuobjdump --list-elf"));
        for arch in CUDA_REQUIRED_ARCHS {
            let marker = format!(".{arch}.cubin");
            assert!(
                elfs.iter().any(|e| e.contains(&marker)),
                "member {member} missing {marker}; found {elfs:?}"
            );
        }
        let ptxs = ptx_by_member
            .get(member)
            .unwrap_or_else(|| panic!("member {member} missing from cuobjdump --list-ptx"));
        assert!(
            ptxs.iter().any(|p| p.contains(".sm_89.ptx")),
            "member {member} missing .sm_89.ptx forward-compat PTX; found {ptxs:?}"
        );
    }
}

#[test]
fn tier1_w4_cuda_all_custom_kernels_zero_stack_no_spills_sm75_sm80_sm86_sm89() {
    let _ = cuda_archive_path();
    // Warm per-arch resource usage and SASS caches in parallel.
    std::thread::scope(|s| {
        for arch in CUDA_REQUIRED_ARCHS {
            s.spawn(move || {
                let _ = cached_cuda_resource_usage(arch);
                let _ = cached_cuda_sass_stats(arch);
            });
        }
    });

    for arch in CUDA_REQUIRED_ARCHS {
        let res_all = cached_cuda_resource_usage(arch);
        let sass_all = cached_cuda_sass_stats(arch);

        let custom_res: Vec<&CudaResourceInfo> = res_all
            .iter()
            .filter(|r| !is_third_party_cuda_kernel(&r.fn_name))
            .collect();
        let custom_sass: Vec<&CudaSassStats> = sass_all
            .iter()
            .filter(|s| !is_third_party_cuda_kernel(&s.fn_name))
            .collect();

        assert!(
            custom_res.len() >= 10,
            "{arch}: expected >= 10 custom kernels, found {}",
            custom_res.len()
        );
        assert_eq!(
            custom_res.len(),
            custom_sass.len(),
            "{arch}: resource-usage ({}) and SASS ({}) custom kernel counts diverged",
            custom_res.len(),
            custom_sass.len()
        );

        let base_names: HashSet<&str> = custom_res
            .iter()
            .filter_map(|r| parse_itanium_top_level_kernel(&r.fn_name).map(|(b, _)| b))
            .collect();
        for anchor in [
            "extend_short_kernel",
            "extend_short_kernel_ts",
            "extend_long_warp_kernel",
            "extend_long_warp_kernel_ts",
            "query_left_maximal_kernel",
            "query_transitions_kernel",
        ] {
            assert!(
                base_names.contains(anchor),
                "{arch}: missing baseline custom kernel anchor `{anchor}`"
            );
        }

        let mut res_violations = Vec::new();
        for r in &custom_res {
            if r.stack != 0 || r.local != 0 {
                res_violations.push(format!(
                    "{}:{} REG:{} STACK:{} LOCAL:{}",
                    r.member, r.fn_name, r.reg, r.stack, r.local
                ));
            }
        }
        assert!(
            res_violations.is_empty(),
            "{arch}: custom kernels violated STACK==0 && LOCAL==0:\n{}",
            res_violations.join("\n")
        );

        let mut sass_violations = Vec::new();
        for s in &custom_sass {
            if s.total_insns == 0 || s.stl_count != 0 || s.ldl_count != 0 {
                sass_violations.push(format!(
                    "{}:{} insns={} STL={} LDL={}",
                    s.member, s.fn_name, s.total_insns, s.stl_count, s.ldl_count
                ));
            }
        }
        assert!(
            sass_violations.is_empty(),
            "{arch}: custom kernels violated total_insns>0 && STL==0 && LDL==0:\n{}",
            sass_violations.join("\n")
        );
    }
}

#[test]
fn tier1_w4_cuda_32bit_fast_kernels_max_64_regs_sm75() {
    assert_itanium_abi_parser_self_test();

    let res_75 = cached_cuda_resource_usage("sm_75");
    let mut violations = Vec::new();
    let mut anchor_counts: BTreeMap<&'static str, usize> = BTreeMap::new();
    let mut parsed_custom_top_level = 0usize;

    for r in res_75 {
        if is_third_party_cuda_kernel(&r.fn_name) {
            continue;
        }
        if r.fn_name.starts_with("_ZN") {
            continue;
        }
        let (base_name, tmpl_args) = if r.fn_name.starts_with("_Z") {
            let parsed = parse_itanium_top_level_kernel(&r.fn_name).unwrap_or_else(|| {
                panic!(
                    "sm_75: failed to parse top-level custom CUDA kernel `{}` in member `{}` (refusing to skip silently)",
                    r.fn_name, r.member
                )
            });
            parsed_custom_top_level += 1;
            parsed
        } else {
            (r.fn_name.as_str(), None)
        };

        let in_scope = base_name.starts_with("extend_short_kernel")
            || base_name.starts_with("extend_long_warp_kernel")
            || base_name.starts_with("query_")
            || base_name.starts_with("direct_spaced_probe_kernel");
        if !in_scope {
            continue;
        }

        let fast_32 = is_32bit_fast_instantiation(base_name, tmpl_args);
        if fast_32 {
            match base_name {
                "extend_short_kernel" => {
                    *anchor_counts.entry("extend_short_kernel").or_default() += 1;
                }
                "extend_short_kernel_ts" => {
                    *anchor_counts.entry("extend_short_kernel_ts").or_default() += 1;
                }
                "extend_long_warp_kernel" => {
                    *anchor_counts.entry("extend_long_warp_kernel").or_default() += 1;
                }
                "extend_long_warp_kernel_ts" => {
                    *anchor_counts
                        .entry("extend_long_warp_kernel_ts")
                        .or_default() += 1;
                }
                "query_left_maximal_kernel" => {
                    *anchor_counts
                        .entry("query_left_maximal_kernel_32")
                        .or_default() += 1;
                }
                "query_transitions_kernel" => {
                    *anchor_counts
                        .entry("query_transitions_kernel_32")
                        .or_default() += 1;
                }
                _ => {}
            }
            if r.reg > 64 || r.stack != 0 || r.local != 0 {
                violations.push(format!(
                    "32-bit fast {}:{base_name} ({}) REG:{} STACK:{} LOCAL:{} (limit: REG<=64, STACK==0, LOCAL==0)",
                    r.member, r.fn_name, r.reg, r.stack, r.local
                ));
            }
        } else if base_name.contains("_u64") {
            *anchor_counts.entry("extend_u64").or_default() += 1;
            if r.reg > 80 || r.stack != 0 || r.local != 0 {
                violations.push(format!(
                    "64-bit wide {}:{base_name} ({}) REG:{} STACK:{} LOCAL:{} (limit: REG<=80, STACK==0, LOCAL==0)",
                    r.member, r.fn_name, r.reg, r.stack, r.local
                ));
            }
        }
    }

    assert!(
        parsed_custom_top_level >= 76,
        "sm_75: expected >= 76 parsed custom top-level kernels, got {parsed_custom_top_level}"
    );

    for &(anchor, min_count) in &[
        ("extend_short_kernel", 1usize),
        ("extend_short_kernel_ts", 1),
        ("extend_long_warp_kernel", 1),
        ("extend_long_warp_kernel_ts", 1),
        ("query_left_maximal_kernel_32", 3),
        ("query_transitions_kernel_32", 2),
        ("extend_u64", 4),
    ] {
        let count = anchor_counts.get(anchor).copied().unwrap_or(0);
        assert!(
            count >= min_count,
            "sm_75 register-budget check saw only {count} instantiations for anchor `{anchor}` (expected >= {min_count}); counts={anchor_counts:?}"
        );
    }

    assert!(
        violations.is_empty(),
        "sm_75 register/stack budget violations:\n{}",
        violations.join("\n")
    );
}

#[test]
fn tier1_w4_cuda_host_parity_suites_pass() {
    static CARGO_TEST_LOCK: Mutex<()> = Mutex::new(());
    // Ensure libgecko_cuda_kernels.a is already built in the shared debug out_dir first.
    let check = cached_cuda_cargo_check();
    assert!(
        check.success,
        "prerequisite cargo check --features cuda failed"
    );

    let _guard = CARGO_TEST_LOCK.lock().unwrap_or_else(|e| e.into_inner());
    let out = Command::new("cargo")
        .args([
            "test",
            "-p",
            "gecko-cuda",
            "--features",
            "cuda-native",
            "--lib",
        ])
        .current_dir(repo_root())
        .env_remove("GECKO_CUDA_ARCH")
        .output()
        .expect("failed to execute cargo test -p gecko-cuda --features cuda-native --lib");
    assert_success(&out, "cargo test -p gecko-cuda --features cuda-native --lib");

    let stdout = String::from_utf8_lossy(&out.stdout);
    let summary_line = stdout
        .lines()
        .find(|l| l.starts_with("test result: ok."))
        .unwrap_or_else(|| panic!("missing `test result: ok.` summary in stdout:\n{stdout}"));
    // Parse "test result: ok. <P> passed; <F> failed; <I> ignored; ..."
    let parts: Vec<&str> = summary_line.split_whitespace().collect();
    let passed: usize = parts
        .iter()
        .position(|&w| w == "passed;")
        .and_then(|i| i.checked_sub(1))
        .and_then(|i| parts[i].parse().ok())
        .unwrap_or_else(|| panic!("failed to parse passed count from `{summary_line}`"));
    let failed: usize = parts
        .iter()
        .position(|&w| w == "failed;")
        .and_then(|i| i.checked_sub(1))
        .and_then(|i| parts[i].parse().ok())
        .unwrap_or_else(|| panic!("failed to parse failed count from `{summary_line}`"));
    let ignored: usize = parts
        .iter()
        .position(|&w| w == "ignored;")
        .and_then(|i| i.checked_sub(1))
        .and_then(|i| parts[i].parse().ok())
        .unwrap_or_else(|| panic!("failed to parse ignored count from `{summary_line}`"));

    assert!(
        passed >= 11 && failed == 0 && ignored == 0,
        "expected >=11 passed, 0 failed, 0 ignored; got `{summary_line}`"
    );

    for anchor in [
        "tests::test_gecko_profile_env_gating_and_cpp_header_parity ... ok",
        "tests::test_cuda_scratch_pool_state_machine_cpp_and_concurrency ... ok",
        "tests::test_w3_m4_cpp_asan_ubsan_parity_suites_p1_to_p7 ... ok",
        "tests::test_cuda_64bit_coordinate_oracle_gt_2gb ... ok",
        "tests::test_p8_multislice_min_build_parity ... ok",
    ] {
        assert!(
            stdout.contains(anchor),
            "missing passing CUDA host-parity anchor `{anchor}` in stdout:\n{stdout}"
        );
    }
}

// ============================================================================
// TIER 2 — Boundary & Corner Cases (6 Tests)
// ============================================================================

#[test]
fn tier2_w4_valley_trimming_w12s18_t0_and_t1_lossless_vs_oracle() {
    let tmp = tempfile::tempdir().unwrap();

    // Case A (W4-F4 TRUE lossless valley-trimmed skip stress under -l 750 -s 75):
    // Construct two fixtures where seed pos_x=100 bridges a zero-valley to xfil_max covering the
    // ENTIRE downstream 800-bp HSP, is REJECTED with exceeded_min_len=true (sim <= 75%), and
    // invokes `exact_rejected_skip_checked_spaced` with xfil_max past the downstream HSP:
    //  - A1 (+4/-4):    100tv + 200m (+800) + 200tv (-800 -> fscore==0) + 800m (+3200) + 100tv
    //                   len=1200 > 750, sim=66.67% <= 75% -> REJECTED with xfil_max=1299!
    //                   Downstream HSP at [500..1299] (800 bp, 100% sim) MUST be recovered!
    //  - A2 (+4/-1/-5): 100tv + 200m (+800) + 160tv (-800 -> fscore==0) + 800m (+3200) + 100tv
    //                   len=1160 > 750, sim=68.97% <= 75% -> REJECTED with xfil_max=1259!
    //                   Exercises WeightedByteStepLut valley-trimming; [460..1259] MUST be recovered!
    let a_wall_l = pseudo_dna(0x5110, 100);
    let a_pre = pseudo_dna(0x5101, 200);
    let a_val1 = pseudo_dna(0x5102, 200);
    let a_val2 = pseudo_dna(0x5122, 160);
    let a_hsp = pseudo_dna(0x5103, 800);
    let a_wall_r = pseudo_dna(0x5111, 100);

    let qa1 = format!("{a_wall_l}{a_pre}{a_val1}{a_hsp}{a_wall_r}");
    let ra1 = format!(
        "{}{}{}{}{}",
        all_transversions(&a_wall_l),
        a_pre,
        all_transversions(&a_val1),
        a_hsp,
        all_transversions(&a_wall_r)
    );
    let qa2 = format!("{a_wall_l}{a_pre}{a_val2}{a_hsp}{a_wall_r}");
    let ra2 = format!(
        "{}{}{}{}{}",
        all_transversions(&a_wall_l),
        a_pre,
        all_transversions(&a_val2),
        a_hsp,
        all_transversions(&a_wall_r)
    );

    let case_a_variants: &[(&str, &str, &str, OracleScoring, u64)] = &[
        ("a1_default", &qa1, &ra1, OracleScoring::DEFAULT, 500),
        ("a2_weighted", &qa2, &ra2, OracleScoring::REGIME_C, 460),
    ];

    for &(v_label, q_str, r_str, sc, exp_start) in case_a_variants {
        let q_path = tmp.path().join(format!("q_{v_label}.fa"));
        let r_path = tmp.path().join(format!("r_{v_label}.fa"));
        write_fasta(&q_path, &[("qa", q_str)]);
        write_fasta(&r_path, &[("ra", r_str)]);
        let ms = sc.match_score.to_string();
        let tp = sc.transition_penalty.to_string();
        let mp = sc.mismatch_penalty.to_string();
        let np = sc.n_penalty.to_string();

        for t in [0u8, 1u8] {
            let out_dir = tmp.path().join(format!("case_{v_label}_t{t}"));
            let t_s = t.to_string();
            let ctx = format!("valley case {v_label} T={t}");
            let res = run_gecko(&[
                "compare",
                q_path.to_str().unwrap(),
                r_path.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                &t_s,
                "--match-score",
                &ms,
                "--transition-penalty",
                &tp,
                "--mismatch-penalty",
                &mp,
                "--n-penalty",
                &np,
                "-l",
                "750",
                "-s",
                "75",
                "-f",
                "frags",
                "-o",
                out_dir.to_str().unwrap(),
            ]);
            assert_success(&res, &ctx);
            let frags_name = format!("q_{v_label}-r_{v_label}.frags");
            let actual = parse_frags_file(&out_dir.join(frags_name)).fragments;
            let expected = oracle_compare(
                &[q_str],
                &[r_str],
                &OracleConfig {
                    seed_pattern: W12S18_PATTERN,
                    max_transitions: t,
                    scoring: sc,
                    min_length: 750,
                    min_similarity: 75.0,
                    freq_limit: 1000,
                    soft_mask: true,
                    forward_only: false,
                },
            );
            assert_matches_oracle(&actual, &expected, &ctx);
            assert_eq!(
                actual.len(),
                1,
                "{ctx}: must recover exact downstream 800-bp HSP [{exp_start}..{}] after rejected zero-valley prefix; got {actual:?}",
                exp_start + 799
            );
            assert_eq!(actual[0].strand, 'f');
            assert_eq!(actual[0].x_start, exp_start);
            assert_eq!(actual[0].y_start, exp_start);
            assert_eq!(actual[0].x_end, exp_start + 799);
            assert_eq!(actual[0].y_end, exp_start + 799);
            assert_eq!(actual[0].length, 800);
            assert_eq!(actual[0].ident, 800);
            assert_eq!(actual[0].score, 3200);
            assert!((actual[0].similarity - 100.0).abs() < 1e-4);
        }
    }

    // Case B (-l 40 -s 40 exact valley boundary: fscore == 0 continues vs fscore == -1 stops):
    // Under +4/-4: a 24-bp exact block builds fscore = +96.
    //  - Sub-block 1: 24 transversions drop fscore from +96 to EXACTLY 0 (must CONTINUE!) -> bridges to 60-bp match block!
    //  - Sub-block 2: 25 transversions drop fscore from +96 to -4 (< 0, must STOP!) -> cannot bridge!
    // Also include a Case B3 where +4/-1/-5 drops fscore to exactly 0 (e.g., 20 matches = +80, 16 tv = -80 -> 0) vs -1 (16 tv + 1 ts = -81 -> -1).
    let b_pre1 = pseudo_dna(0x5201, 20);
    let b_val_zero_q = pseudo_dna(0x5202, 16);
    let b_val_zero_r = all_transversions(&b_val_zero_q); // -80 under -5 -> fscore == 0!
    let b_post1 = pseudo_dna(0x5203, 50);

    let b_pre2 = pseudo_dna(0x5204, 20);
    let b_val_neg1_q = pseudo_dna(0x5205, 17);
    let b_val_neg1_r = format!(
        "{}{}",
        transition_base(b_val_neg1_q.as_bytes()[0]) as char,
        all_transversions(&b_val_neg1_q[1..17])
    ); // -1 - 80 = -81 -> fscore == -1!
    let b_post2 = pseudo_dna(0x5206, 50);

    // Bracket both sub-blocks with 120-bp transversion walls AND distinct diagonals so
    // neither can leak into random flanks or bridge across sub-blocks!
    let bw1_q = pseudo_dna(0x5210, 120);
    let bw1_r = all_transversions(&bw1_q);
    let bw2_q = pseudo_dna(0x5211, 120);
    let bw2_r = all_transversions(&bw2_q);
    let bw3_q = pseudo_dna(0x5212, 120);
    let bw3_r = all_transversions(&bw3_q);
    let bsp_q = pseudo_dna(0x5213, 40);
    let bsp_r = pseudo_dna(0x5223, 95);

    let q_b = format!(
        "{bw1_q}{b_pre1}{b_val_zero_q}{b_post1}{bw2_q}{bsp_q}{bw2_q}{b_pre2}{b_val_neg1_q}{b_post2}{bw3_q}"
    );
    let r_b = format!(
        "{bw1_r}{b_pre1}{b_val_zero_r}{b_post1}{bw2_r}{bsp_r}{bw2_r}{b_pre2}{b_val_neg1_r}{b_post2}{bw3_r}"
    );
    let qb_path = tmp.path().join("qb.fa");
    let rb_path = tmp.path().join("rb.fa");
    write_fasta(&qb_path, &[("qb", &q_b)]);
    write_fasta(&rb_path, &[("rb", &r_b)]);

    for t in [0u8, 1u8] {
        let out_dir = tmp.path().join(format!("case_b_t{t}"));
        let t_s = t.to_string();
        let res = run_gecko(&[
            "compare",
            qb_path.to_str().unwrap(),
            rb_path.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--transitions",
            &t_s,
            "--match-score",
            "4",
            "--transition-penalty",
            "1",
            "--mismatch-penalty",
            "5",
            "-l",
            "40",
            "-s",
            "40",
            "-f",
            "frags",
            "-o",
            out_dir.to_str().unwrap(),
        ]);
        assert_success(&res, &format!("valley fscore==0 vs -1 T={t}"));
        let actual = parse_frags_file(&out_dir.join("qb-rb.frags")).fragments;
        let expected = oracle_compare(
            &[&q_b],
            &[&r_b],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: t,
                scoring: OracleScoring::REGIME_C,
                min_length: 40,
                min_similarity: 40.0,
                freq_limit: 1000,
                soft_mask: true,
                forward_only: false,
            },
        );
        assert_matches_oracle(&actual, &expected, &format!("valley fscore==0 vs -1 T={t}"));
        // Sub-block 1 bridges (length == 20+16+50 == 86), sub-block 2 does NOT bridge (length == 50).
        assert!(
            actual.iter().any(|f| f.length == 86),
            "T={t}: fscore==0 valley must bridge to 86-bp HSP; got {actual:?}"
        );
        assert!(
            actual.iter().any(|f| f.length == 50),
            "T={t}: fscore==-1 valley must split leaving 50-bp HSP; got {actual:?}"
        );
    }

    // Case C (`spaced_prefix_nonneg == false` with `--match-score 4 --mismatch-penalty 12`,
    // AND `seed_score < 0` on a w12s18 seed with 6 don't-care transversions: 12*4 - 6*12 = -24 < 0!).
    let c_prefix = pseudo_dna(0x5301, 40);
    let c_seed_q = pseudo_dna(0x5302, 18);
    // All 6 w12s18 don't-care positions (3, 5, 8, 9, 12, 14) mutated to transversions -> seed_score = -24!
    let c_seed_r = mutate_transversions_at(&c_seed_q, &[3, 5, 8, 9, 12, 14]);
    let c_tail = pseudo_dna(0x5303, 90);
    let q_c = format!(
        "{}{}{}{}{}",
        pseudo_dna(0x5310, 30),
        c_prefix,
        c_seed_q,
        c_tail,
        pseudo_dna(0x5311, 30)
    );
    let r_c = format!(
        "{}{}{}{}{}",
        pseudo_dna(0x5320, 30),
        pattern_mutate_tv(&c_prefix, 10, 2),
        c_seed_r,
        c_tail,
        pseudo_dna(0x5321, 30)
    );
    let qc_path = tmp.path().join("qc.fa");
    let rc_path = tmp.path().join("rc.fa");
    write_fasta(&qc_path, &[("qc", &q_c)]);
    write_fasta(&rc_path, &[("rc", &r_c)]);

    let sc_neg = OracleScoring {
        match_score: 4,
        mismatch_penalty: 12,
        transition_penalty: 2,
        n_penalty: 1,
    };
    for t in [0u8, 1u8] {
        let out_dir = tmp.path().join(format!("case_c_t{t}"));
        let t_s = t.to_string();
        let res = run_gecko(&[
            "compare",
            qc_path.to_str().unwrap(),
            rc_path.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--transitions",
            &t_s,
            "--match-score",
            "4",
            "--transition-penalty",
            "2",
            "--mismatch-penalty",
            "12",
            "-l",
            "40",
            "-s",
            "40",
            "-f",
            "frags",
            "-o",
            out_dir.to_str().unwrap(),
        ]);
        assert_success(&res, &format!("spaced_prefix_nonneg=false & seed_score<0 T={t}"));
        let actual = parse_frags_file(&out_dir.join("qc-rc.frags")).fragments;
        let expected = oracle_compare(
            &[&q_c],
            &[&r_c],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: t,
                scoring: sc_neg,
                min_length: 40,
                min_similarity: 40.0,
                freq_limit: 1000,
                soft_mask: true,
                forward_only: false,
            },
        );
        assert_matches_oracle(
            &actual,
            &expected,
            &format!("spaced_prefix_nonneg=false & seed_score<0 T={t}"),
        );
        assert!(!actual.is_empty(), "case C T={t}: expected non-empty HSPs");
    }

    // Case C2 (strictly isolated surviving `seed_score = -6 < 0` with `match=10, ts=2, tv=21`):
    // Window [50..68) has 12 care matches (+120) and 6 don't-care transversions (-126) ->
    // seed_score = -6 < 0, while -match_score (-10) < -6 so step d=0 (x=68, +10) lifts fscore
    // to +4 >= 0! Period-5 transversions at (0..50).step_by(5) and (72..200).step_by(5) guarantee
    // ZERO other T=0 or T=1 windows anywhere in [0..200), so ONLY the negative-score seed [50..68)
    // can recover the 196-bp HSP [1..196] on BOTH T=0 and T=1.
    let c2_q = pseudo_dna(0x5350, 200);
    let mut c2_tv: Vec<usize> = vec![53, 55, 58, 59, 62, 64];
    c2_tv.extend((0..50).step_by(5));
    c2_tv.extend((72..200).step_by(5));
    let c2_r = mutate_transversions_at(&c2_q, &c2_tv);
    let qc2_path = tmp.path().join("qc2.fa");
    let rc2_path = tmp.path().join("rc2.fa");
    write_fasta(&qc2_path, &[("qc2", &c2_q)]);
    write_fasta(&rc2_path, &[("rc2", &c2_r)]);

    let sc_neg_survive = OracleScoring {
        match_score: 10,
        mismatch_penalty: 21,
        transition_penalty: 2,
        n_penalty: 1,
    };
    for t in [0u8, 1u8] {
        let out_dir = tmp.path().join(format!("case_c2_t{t}"));
        let t_s = t.to_string();
        let ctx = format!("isolated surviving seed_score=-6 T={t}");
        let res = run_gecko(&[
            "compare",
            qc2_path.to_str().unwrap(),
            rc2_path.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--transitions",
            &t_s,
            "--match-score",
            "10",
            "--transition-penalty",
            "2",
            "--mismatch-penalty",
            "21",
            "-l",
            "40",
            "-s",
            "30",
            "-f",
            "frags",
            "-o",
            out_dir.to_str().unwrap(),
        ]);
        assert_success(&res, &ctx);
        let actual = parse_frags_file(&out_dir.join("qc2-rc2.frags")).fragments;
        let expected = oracle_compare(
            &[&c2_q],
            &[&c2_r],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: t,
                scoring: sc_neg_survive,
                min_length: 40,
                min_similarity: 30.0,
                freq_limit: 1000,
                soft_mask: true,
                forward_only: false,
            },
        );
        assert_matches_oracle(&actual, &expected, &ctx);
        assert_eq!(
            actual.len(),
            1,
            "{ctx}: isolated negative-score seed [50..68) must recover exactly 1 HSP; got {actual:?}"
        );
        assert_eq!(actual[0].strand, 'f');
        assert_eq!(actual[0].x_start, 1);
        assert_eq!(actual[0].y_start, 1);
        assert_eq!(actual[0].x_end, 196);
        assert_eq!(actual[0].y_end, 196);
        assert_eq!(actual[0].length, 196);
        assert_eq!(actual[0].ident, 156);
        assert_eq!(actual[0].score, 720);
    }
}

#[test]
fn tier2_w4_n_runs_iupac_and_seq_sep_multifasta_both_strands_vs_oracle() {
    let tmp = tempfile::tempdir().unwrap();

    // 3x3 multi-FASTA testing:
    //  - 'N' runs (N vs N == -n_penalty, NOT match; N vs ACGT == -n_penalty) across n_penalty = 1, 2, 5
    //  - Rare IUPAC: R vs R (+match_score, +ident), R vs A / R vs Y (-mismatch_penalty),
    //    and uncomplemented IUPAC on reverse strand ('r')!
    //  - Adjacent SEQ_SEP zero-bleed on both 'f' and 'r' strands (exact matching bases right up
    //    to the record boundary and continuing into the next record!)
    //  - U/u normalized to T/t!
    let core0 = pseudo_dna(0x5401, 60);
    let tail0 = pseudo_dna(0x5402, 50);
    // Record 0: forward HSP with N-run + N-vs-N + IUPAC R-vs-R + R-vs-Y + boundary-adjacent matches.
    let q0 = format!("{core0}NNNNNNRRRY{tail0}");
    let r0 = format!("{core0}NNNNNNRRAY{tail0}");

    // Record 1: reverse-strand HSP with N-run, uncomplemented R vs R on rev strand, and U->T normalization.
    let core1_fwd = pseudo_dna(0x5403, 55);
    let tail1_fwd = pseudo_dna(0x5404, 55);
    // Put a transition in core1 so T=1 also tests transitions alongside N/IUPAC.
    let core1_ts = mutate_transitions_at(&core1_fwd, &[10, 28, 46]);
    let q1 = format!("{core1_fwd}NNNNRRW{tail1_fwd}").replace('T', "U");
    // In revcomp of r1, we want `core1_ts + NNNNRRA + tail1_fwd`:
    // Since complement_base leaves N, R, W, A->T, revcomp of `revcomp(x)` restores `x` with R/W/N untouched!
    let r1 = revcomp(&format!("{core1_ts}NNNNRRA{tail1_fwd}"));

    // Record 2: identical prefix to end of Record 0/1 to verify zero cross-SEQ_SEP bleed!
    let core2 = pseudo_dna(0x5405, 80);
    let q2 = format!("{core2}{}", pseudo_dna(0x5406, 40));
    let r2 = format!("{core2}{}", pseudo_dna(0x5407, 40));

    let q_records = [q0.as_str(), q1.as_str(), q2.as_str()];
    let r_records = [r0.as_str(), r1.as_str(), r2.as_str()];

    let q_path = tmp.path().join("q_multi.fa");
    let r_path = tmp.path().join("r_multi.fa");
    write_fasta(&q_path, &[("q0", &q0), ("q1", &q1), ("q2", &q2)]);
    write_fasta(&r_path, &[("r0", &r0), ("r1", &r1), ("r2", &r2)]);

    for n_pen in [1i64, 2, 5] {
        for t in [0u8, 1u8] {
            let tag = format!("npen{n_pen}_t{t}");
            let out_dir = tmp.path().join(&tag);
            let np_s = n_pen.to_string();
            let t_s = t.to_string();
            let res = run_gecko(&[
                "compare",
                q_path.to_str().unwrap(),
                r_path.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                &t_s,
                "--match-score",
                "4",
                "--transition-penalty",
                "1",
                "--mismatch-penalty",
                "5",
                "--n-penalty",
                &np_s,
                "-l",
                "40",
                "-s",
                "40",
                "-f",
                "frags",
                "-o",
                out_dir.to_str().unwrap(),
            ]);
            assert_success(&res, &tag);
            let actual = parse_frags_file(&out_dir.join("q_multi-r_multi.frags")).fragments;
            let expected = oracle_compare(
                &q_records,
                &r_records,
                &OracleConfig {
                    seed_pattern: W12S18_PATTERN,
                    max_transitions: t,
                    scoring: OracleScoring {
                        match_score: 4,
                        mismatch_penalty: 5,
                        transition_penalty: 1,
                        n_penalty: n_pen,
                    },
                    min_length: 40,
                    min_similarity: 40.0,
                    freq_limit: 1000,
                    soft_mask: true,
                    forward_only: false,
                },
            );
            assert_matches_oracle(&actual, &expected, &tag);
            assert!(
                actual.iter().any(|f| f.strand == 'f' && f.seq_x == 0 && f.seq_y == 0),
                "{tag}: missing (q0,r0) forward HSP"
            );
            assert!(
                actual.iter().any(|f| f.strand == 'r' && f.seq_x == 1 && f.seq_y == 1),
                "{tag}: missing (q1,r1) reverse HSP with mapped seq_y==1"
            );
            assert!(
                actual.iter().any(|f| f.strand == 'f' && f.seq_x == 2 && f.seq_y == 2),
                "{tag}: missing (q2,r2) forward HSP"
            );
        }
    }
}

#[test]
fn tier2_w4_soft_mask_vs_no_soft_mask_care_and_dontcare_vs_oracle() {
    let tmp = tempfile::tempdir().unwrap();

    // Three 120-bp homologous blocks:
    //  1. Lowercase base on EVERY w12s18 care position (every 10 bp) -> blocked when soft_mask=true,
    //     found under --no-soft-mask!
    //  2. Exact 18-bp w12s18 seed at [50..68) has lowercase ONLY at don't-care position 53 (idx 3),
    //     and flanks are transversion-mutated every 12 bp so ONLY [50..68) can seed -> blocked when
    //     soft_mask=true (proving soft-masking applies to don't-care bases too!), found under --no-soft-mask!
    //  3. Uppercase seed core [40..70) surrounded by lowercase extension flanks [0..40) and [70..120)
    //     -> seeded AND extended seamlessly across lowercase flanks even when soft_mask=true!
    let b1 = pseudo_dna(0x5501, 120);
    let b1_lower = lowercase_at(&b1, &(5..120).step_by(10).collect::<Vec<_>>());

    // Period-5 transversions in flanks guarantee EVERY w12s18 window outside [50..68) has >= 1
    // care transversion (0 seeds even for T=1!), while [50..68) matches completely when unmasked.
    let b2_q = pseudo_dna(0x5502, 120);
    let b2_r_upper = mutate_transversions_at(
        &b2_q,
        &(2..50).step_by(5).chain((68..120).step_by(5)).collect::<Vec<_>>(),
    );
    // Lowercase only at offset 53 (don't-care idx 3 of window 50..68), plus at 49 & 68 so no shifted
    // window avoids lowercase.
    let b2_q_sm = lowercase_at(&b2_q, &[49, 53, 68]);

    let b3 = pseudo_dna(0x5503, 120);
    let b3_ts = mutate_transitions_at(&b3, &[12, 24, 90, 102]);
    let b3_q_sm = lowercase_at(
        &b3,
        &(0..40).chain(70..120).collect::<Vec<_>>(),
    );
    let b3_r_sm = lowercase_at(
        &b3_ts,
        &(0..40).chain(70..120).collect::<Vec<_>>(),
    );

    // Bracket each block with 120-bp transversion walls and put b1/b2/b3 on distinct diagonals
    // so blocks can never bridge into one another and b3 ends at exact length 120!
    let w1_q = pseudo_dna(0x5510, 120);
    let w1_r = all_transversions(&w1_q);
    let w2_q = pseudo_dna(0x5511, 120);
    let w2_r = all_transversions(&w2_q);
    let w3_q = pseudo_dna(0x5512, 120);
    let w3_r = all_transversions(&w3_q);
    let w4_q = pseudo_dna(0x5513, 120);
    let w4_r = all_transversions(&w4_q);

    let q_sm = format!(
        "{w1_q}{b1_lower}{w2_q}{}{w2_q}{b2_q_sm}{w3_q}{}{w3_q}{b3_q_sm}{w4_q}",
        pseudo_dna(0x5514, 40),
        pseudo_dna(0x5515, 40),
    );
    let r_sm = format!(
        "{w1_r}{b1_lower}{w2_r}{}{w2_r}{b2_r_upper}{w3_r}{}{w3_r}{b3_r_sm}{w4_r}",
        pseudo_dna(0x5524, 90),
        pseudo_dna(0x5525, 110),
    );
    let q_up = q_sm.to_ascii_uppercase();
    let r_up = r_sm.to_ascii_uppercase();

    let q_sm_p = tmp.path().join("q_sm.fa");
    let r_sm_p = tmp.path().join("r_sm.fa");
    let q_up_p = tmp.path().join("q_up.fa");
    let r_up_p = tmp.path().join("r_up.fa");
    write_fasta(&q_sm_p, &[("q", &q_sm)]);
    write_fasta(&r_sm_p, &[("r", &r_sm)]);
    write_fasta(&q_up_p, &[("q", &q_up)]);
    write_fasta(&r_up_p, &[("r", &r_up)]);

    for t in [0u8, 1u8] {
        let t_s = t.to_string();
        // 1. Default soft_mask=true vs oracle
        let out_sm = tmp.path().join(format!("sm_t{t}"));
        assert_success(
            &run_gecko(&[
                "compare",
                q_sm_p.to_str().unwrap(),
                r_sm_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                &t_s,
                "--match-score",
                "4",
                "--transition-penalty",
                "1",
                "--mismatch-penalty",
                "5",
                "-l",
                "40",
                "-s",
                "50",
                "-f",
                "frags",
                "-o",
                out_sm.to_str().unwrap(),
            ]),
            &format!("soft-mask T={t}"),
        );
        let frags_sm = parse_frags_file(&out_sm.join("q_sm-r_sm.frags")).fragments;
        let oracle_sm = oracle_compare(
            &[&q_sm],
            &[&r_sm],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: t,
                scoring: OracleScoring::REGIME_C,
                min_length: 40,
                min_similarity: 50.0,
                freq_limit: 1000,
                soft_mask: true,
                forward_only: false,
            },
        );
        assert_matches_oracle(&frags_sm, &oracle_sm, &format!("soft-mask T={t}"));
        // Only b3 is seeded under soft_mask=true, and it MUST extend across its full 120-bp lowercase flanks!
        assert_eq!(frags_sm.len(), 1, "soft_mask T={t}: expected only b3");
        assert_eq!(
            frags_sm[0].length, 120,
            "soft_mask T={t}: b3 must extend seamlessly across lowercase flanks"
        );

        // 2. --no-soft-mask vs oracle AND SHA-256 parity vs uppercase FASTA
        let out_nosm = tmp.path().join(format!("nosm_t{t}"));
        let out_up = tmp.path().join(format!("up_t{t}"));
        assert_success(
            &run_gecko(&[
                "compare",
                q_sm_p.to_str().unwrap(),
                r_sm_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                &t_s,
                "--match-score",
                "4",
                "--transition-penalty",
                "1",
                "--mismatch-penalty",
                "5",
                "--no-soft-mask",
                "-l",
                "40",
                "-s",
                "50",
                "-f",
                "frags",
                "-o",
                out_nosm.to_str().unwrap(),
            ]),
            &format!("--no-soft-mask T={t}"),
        );
        assert_success(
            &run_gecko(&[
                "compare",
                q_up_p.to_str().unwrap(),
                r_up_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                &t_s,
                "--match-score",
                "4",
                "--transition-penalty",
                "1",
                "--mismatch-penalty",
                "5",
                "-l",
                "40",
                "-s",
                "50",
                "-f",
                "frags",
                "-o",
                out_up.to_str().unwrap(),
            ]),
            &format!("uppercase T={t}"),
        );
        assert_frags_sha256_identical(
            &out_nosm.join("q_sm-r_sm.frags"),
            &out_up.join("q_up-r_up.frags"),
            &format!("--no-soft-mask vs uppercase T={t}"),
        );
        let frags_nosm = parse_frags_file(&out_nosm.join("q_sm-r_sm.frags")).fragments;
        let oracle_nosm = oracle_compare(
            &[&q_sm],
            &[&r_sm],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: t,
                scoring: OracleScoring::REGIME_C,
                min_length: 40,
                min_similarity: 50.0,
                freq_limit: 1000,
                soft_mask: false,
                forward_only: false,
            },
        );
        assert_matches_oracle(&frags_nosm, &oracle_nosm, &format!("--no-soft-mask T={t}"));
        assert_eq!(
            frags_nosm.len(),
            3,
            "--no-soft-mask T={t}: must recover all 3 blocks (care lower, don't-care lower, flank lower)"
        );
    }
}

#[test]
fn tier2_w4_exact_min_length_and_min_similarity_boundaries_vs_oracle() {
    let tmp = tempfile::tempdir().unwrap();

    // 1. Exact min_length boundary: 50-bp exact match vs 51-bp exact match, separated by 120-bp
    //    transversion walls (-480 < -400) AND distinct diagonals so neither can extend by even 1 bp
    //    or bridge across. Under `-l 50`, len==50 MUST be rejected and len==51 MUST be accepted!
    let wall_q = pseudo_dna(0x5601, 120);
    let wall_r = all_transversions(&wall_q);
    let sp_q = pseudo_dna(0x5608, 40);
    let sp_r = pseudo_dna(0x5609, 95);
    let h50 = pseudo_dna(0x5602, 50);
    let h51 = pseudo_dna(0x5603, 51);

    // 2. Exact min_similarity boundary (strict `>`):
    //    - Under +4/-4 (match=4, mm=4): 100-bp HSP with 10 mismatches -> 90 matches, 10 mm ->
    //      score = 90*4 - 10*4 = 320, max_score = 400 -> similarity = 80.0f32 EXACTLY!
    //      And 100-bp HSP with 9 mismatches -> score = 328 -> similarity = 82.0f32 (> 80.0)!
    //    - Under +4/-1/-5 (Regime C): 100-bp HSP with 16 transitions -> 84 matches, 16 ts ->
    //      score = 84*4 - 16*1 = 320, max_score = 400 -> similarity = 80.0f32 EXACTLY!
    //      And 100-bp HSP with 15 transitions -> score = 325 -> similarity = 81.25f32 (> 80.0)!
    //    Keep mismatches in the interior [25..75) so peak endpoints stay pinned at [0..100).
    let sim80_mm_q = pseudo_dna(0x5604, 100);
    let sim80_mm_r = mutate_transversions_at(
        &sim80_mm_q,
        &[28, 32, 36, 40, 44, 56, 60, 64, 68, 72], // 10 tv -> sim == 80.0 under +4/-4
    );
    let sim82_mm_q = pseudo_dna(0x5605, 100);
    let sim82_mm_r = mutate_transversions_at(
        &sim82_mm_q,
        &[28, 32, 36, 40, 44, 56, 60, 64, 68], // 9 tv -> sim == 82.0 under +4/-4
    );

    let sim80_ts_q = pseudo_dna(0x5606, 100);
    let ts16: Vec<usize> = (26..74).step_by(3).collect(); // 16 transitions -> sim == 80.0 under +4/-1/-5
    assert_eq!(ts16.len(), 16);
    let sim80_ts_r = mutate_transitions_at(&sim80_ts_q, &ts16);

    let sim81_ts_q = pseudo_dna(0x5607, 100);
    let ts15: Vec<usize> = (26..71).step_by(3).collect(); // 15 transitions -> sim == 81.25 under +4/-1/-5
    assert_eq!(ts15.len(), 15);
    let sim81_ts_r = mutate_transitions_at(&sim81_ts_q, &ts15);

    let q_len = format!("{wall_q}{h50}{wall_q}{sp_q}{wall_q}{h51}{wall_q}");
    let r_len = format!("{wall_r}{h50}{wall_r}{sp_r}{wall_r}{h51}{wall_r}");
    let ql_p = tmp.path().join("q_len.fa");
    let rl_p = tmp.path().join("r_len.fa");
    write_fasta(&ql_p, &[("ql", &q_len)]);
    write_fasta(&rl_p, &[("rl", &r_len)]);

    let q_sim_def = format!("{wall_q}{sim80_mm_q}{wall_q}{sp_q}{wall_q}{sim82_mm_q}{wall_q}");
    let r_sim_def = format!("{wall_r}{sim80_mm_r}{wall_r}{sp_r}{wall_r}{sim82_mm_r}{wall_r}");
    let qsd_p = tmp.path().join("q_sd.fa");
    let rsd_p = tmp.path().join("r_sd.fa");
    write_fasta(&qsd_p, &[("qsd", &q_sim_def)]);
    write_fasta(&rsd_p, &[("rsd", &r_sim_def)]);

    let q_sim_rc = format!("{wall_q}{sim80_ts_q}{wall_q}{sp_q}{wall_q}{sim81_ts_q}{wall_q}");
    let r_sim_rc = format!("{wall_r}{sim80_ts_r}{wall_r}{sp_r}{wall_r}{sim81_ts_r}{wall_r}");
    let qsr_p = tmp.path().join("q_sr.fa");
    let rsr_p = tmp.path().join("r_sr.fa");
    write_fasta(&qsr_p, &[("qsr", &q_sim_rc)]);
    write_fasta(&rsr_p, &[("rsr", &r_sim_rc)]);

    for t in [0u8, 1u8] {
        let t_s = t.to_string();

        // Exact min_length test under +4/-4 and +4/-1/-5
        for &(tag, sc) in &[("def", OracleScoring::DEFAULT), ("rc", OracleScoring::REGIME_C)] {
            let out_dir = tmp.path().join(format!("len_{tag}_t{t}"));
            let tp = sc.transition_penalty.to_string();
            let mp = sc.mismatch_penalty.to_string();
            assert_success(
                &run_gecko(&[
                    "compare",
                    ql_p.to_str().unwrap(),
                    rl_p.to_str().unwrap(),
                    "--backend",
                    "cpu",
                    "--spaced-seed",
                    "w12s18",
                    "--transitions",
                    &t_s,
                    "--match-score",
                    "4",
                    "--transition-penalty",
                    &tp,
                    "--mismatch-penalty",
                    &mp,
                    "-l",
                    "50",
                    "-s",
                    "50",
                    "-f",
                    "frags",
                    "-o",
                    out_dir.to_str().unwrap(),
                ]),
                &format!("min_length {tag} T={t}"),
            );
            let actual = parse_frags_file(&out_dir.join("q_len-r_len.frags")).fragments;
            let expected = oracle_compare(
                &[&q_len],
                &[&r_len],
                &OracleConfig {
                    seed_pattern: W12S18_PATTERN,
                    max_transitions: t,
                    scoring: sc,
                    min_length: 50,
                    min_similarity: 50.0,
                    freq_limit: 1000,
                    soft_mask: true,
                    forward_only: false,
                },
            );
            assert_matches_oracle(&actual, &expected, &format!("min_length {tag} T={t}"));
            assert_eq!(actual.len(), 1, "len==50 must be rejected, len==51 accepted");
            assert_eq!(actual[0].length, 51);
        }

        // Exact min_similarity == 80.0 boundary under +4/-4
        let out_sd = tmp.path().join(format!("sim_def_t{t}"));
        assert_success(
            &run_gecko(&[
                "compare",
                qsd_p.to_str().unwrap(),
                rsd_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                &t_s,
                "-l",
                "50",
                "-s",
                "80",
                "-f",
                "frags",
                "-o",
                out_sd.to_str().unwrap(),
            ]),
            &format!("min_similarity def T={t}"),
        );
        let actual_sd = parse_frags_file(&out_sd.join("q_sd-r_sd.frags")).fragments;
        let expected_sd = oracle_compare(
            &[&q_sim_def],
            &[&r_sim_def],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: t,
                scoring: OracleScoring::DEFAULT,
                min_length: 50,
                min_similarity: 80.0,
                freq_limit: 1000,
                soft_mask: true,
                forward_only: false,
            },
        );
        assert_matches_oracle(&actual_sd, &expected_sd, &format!("min_similarity def T={t}"));
        assert_eq!(
            actual_sd.len(),
            1,
            "def T={t}: sim==80.0 must be rejected, sim==82.0 accepted; got {actual_sd:?}"
        );
        assert!((actual_sd[0].similarity - 82.0).abs() < 1e-4);

        // Exact min_similarity == 80.0 boundary under +4/-1/-5
        let out_sr = tmp.path().join(format!("sim_rc_t{t}"));
        assert_success(
            &run_gecko(&[
                "compare",
                qsr_p.to_str().unwrap(),
                rsr_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                &t_s,
                "--match-score",
                "4",
                "--transition-penalty",
                "1",
                "--mismatch-penalty",
                "5",
                "-l",
                "50",
                "-s",
                "80",
                "-f",
                "frags",
                "-o",
                out_sr.to_str().unwrap(),
            ]),
            &format!("min_similarity rc T={t}"),
        );
        let actual_sr = parse_frags_file(&out_sr.join("q_sr-r_sr.frags")).fragments;
        let expected_sr = oracle_compare(
            &[&q_sim_rc],
            &[&r_sim_rc],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: t,
                scoring: OracleScoring::REGIME_C,
                min_length: 50,
                min_similarity: 80.0,
                freq_limit: 1000,
                soft_mask: true,
                forward_only: false,
            },
        );
        assert_matches_oracle(&actual_sr, &expected_sr, &format!("min_similarity rc T={t}"));
        assert_eq!(
            actual_sr.len(),
            1,
            "rc T={t}: sim==80.0 must be rejected, sim==81.25 accepted; got {actual_sr:?}"
        );
        assert!((actual_sr[0].similarity - 81.25).abs() < 1e-4);
    }
}

#[test]
fn tier2_w4_extreme_scoring_weights_i16_fast_vs_i64_fallback_vs_oracle() {
    let tmp = tempfile::tempdir().unwrap();

    // 3-record multi-FASTA so SEQ_SEP isolates each block even under all-zero penalties (1,0,0,0):
    //  - Record 0 (q0/r0): forward HSP with 15 transitions, 4 transversions, AND `NNN` (N=3)
    //  - Record 1 (q1/r1): reverse-strand HSP with transitions
    //  - Record 2 (q2/r2): period-8 transition-only forward block (0 T=0 windows, 71 T=1 windows)
    let f_base = pseudo_dna(0x5701, 180);
    let mut f_mut = mutate_transitions_at(&f_base, &(10..170).step_by(11).collect::<Vec<_>>());
    f_mut = mutate_transversions_at(&f_mut, &[35, 75, 115, 145]);
    let f_q = format!("{}NNN{}", &f_base[..90], &f_base[90..]);
    let f_r = format!("{}NNN{}", &f_mut[..90], &f_mut[90..]);

    let r_base = pseudo_dna(0x5702, 160);
    let r_mut = revcomp(&mutate_transitions_at(
        &r_base,
        &(12..150).step_by(12).collect::<Vec<_>>(),
    ));

    let t1_base = pseudo_dna(0x5703, 160);
    let t1_mut = mutate_transitions_at(&t1_base, &(4..160).step_by(8).collect::<Vec<_>>());

    let q0 = format!(
        "{}{}{}",
        pseudo_dna(0x5710, 20),
        f_q,
        pseudo_dna(0x5711, 20)
    );
    let r0 = format!(
        "{}{}{}",
        pseudo_dna(0x5720, 20),
        f_r,
        pseudo_dna(0x5721, 20)
    );
    let q1 = format!(
        "{}{}{}",
        pseudo_dna(0x5712, 20),
        r_base,
        pseudo_dna(0x5713, 20)
    );
    let r1 = format!(
        "{}{}{}",
        pseudo_dna(0x5722, 20),
        r_mut,
        pseudo_dna(0x5723, 20)
    );
    let q2 = format!(
        "{}{}{}",
        pseudo_dna(0x5714, 20),
        t1_base,
        pseudo_dna(0x5715, 20)
    );
    let r2 = format!(
        "{}{}{}",
        pseudo_dna(0x5724, 20),
        t1_mut,
        pseudo_dna(0x5725, 20)
    );

    let q_p = tmp.path().join("q.fa");
    let r_p = tmp.path().join("r.fa");
    write_fasta(&q_p, &[("q0", &q0), ("q1", &q1), ("q2", &q2)]);
    write_fasta(&r_p, &[("r0", &r0), ("r1", &r1), ("r2", &r2)]);
    let q_recs = [q0.as_str(), q1.as_str(), q2.as_str()];
    let r_recs = [r0.as_str(), r1.as_str(), r2.as_str()];

    // 14 regimes spanning zero penalties, tv_pen==0 with ts_pen>0, isolated per-parameter 1023/1024
    // i16 vs i64 boundaries, n_pen > i16::MAX under is_2bit_fast(), asymmetric penalties, and 1250x scaling.
    let weight_cases: &[(&str, OracleScoring)] = &[
        (
            "w_1_0_0_0",
            OracleScoring {
                match_score: 1,
                transition_penalty: 0,
                mismatch_penalty: 0,
                n_penalty: 0,
            },
        ),
        (
            "w_1_0_1_0",
            OracleScoring {
                match_score: 1,
                transition_penalty: 0,
                mismatch_penalty: 1,
                n_penalty: 0,
            },
        ),
        (
            "w_4_2_0_1",
            OracleScoring {
                match_score: 4,
                transition_penalty: 2,
                mismatch_penalty: 0,
                n_penalty: 1,
            },
        ),
        (
            "w_1023_256_512_100",
            OracleScoring {
                match_score: 1023,
                transition_penalty: 256,
                mismatch_penalty: 512,
                n_penalty: 100,
            },
        ),
        (
            "w_1024_256_512_100",
            OracleScoring {
                match_score: 1024,
                transition_penalty: 256,
                mismatch_penalty: 512,
                n_penalty: 100,
            },
        ),
        (
            "w_512_1024_512_100",
            OracleScoring {
                match_score: 512,
                transition_penalty: 1024,
                mismatch_penalty: 512,
                n_penalty: 100,
            },
        ),
        (
            "w_512_256_1024_100",
            OracleScoring {
                match_score: 512,
                transition_penalty: 256,
                mismatch_penalty: 1024,
                n_penalty: 100,
            },
        ),
        (
            "w_1023_511_1023_1023",
            OracleScoring {
                match_score: 1023,
                transition_penalty: 511,
                mismatch_penalty: 1023,
                n_penalty: 1023,
            },
        ),
        (
            "w_1023_1023_1023_1023",
            OracleScoring {
                match_score: 1023,
                transition_penalty: 1023,
                mismatch_penalty: 1023,
                n_penalty: 1023,
            },
        ),
        (
            "w_1024_256_1024_1024",
            OracleScoring {
                match_score: 1024,
                transition_penalty: 256,
                mismatch_penalty: 1024,
                n_penalty: 1024,
            },
        ),
        (
            "w_4_1_5_1",
            OracleScoring {
                match_score: 4,
                transition_penalty: 1,
                mismatch_penalty: 5,
                n_penalty: 1,
            },
        ),
        (
            "w_5000_1250_6250_1250",
            OracleScoring {
                match_score: 5000,
                transition_penalty: 1250,
                mismatch_penalty: 6250,
                n_penalty: 1250,
            },
        ),
        (
            "w_asym_4_6_2_1",
            OracleScoring {
                match_score: 4,
                transition_penalty: 6,
                mismatch_penalty: 2,
                n_penalty: 1,
            },
        ),
        (
            "w_4_1_5_50000",
            OracleScoring {
                match_score: 4,
                transition_penalty: 1,
                mismatch_penalty: 5,
                n_penalty: 50_000,
            },
        ),
    ];

    let mut results_by_t: [HashMap<&str, Vec<ParsedFrag>>; 2] = [HashMap::new(), HashMap::new()];
    for t in [0u8, 1u8] {
        let t_s = t.to_string();
        for &(label, sc) in weight_cases {
            let tag = format!("{label}_t{t}");
            let out_dir = tmp.path().join(&tag);
            let ms = sc.match_score.to_string();
            let tp = sc.transition_penalty.to_string();
            let mp = sc.mismatch_penalty.to_string();
            let np = sc.n_penalty.to_string();
            let res = run_gecko(&[
                "compare",
                q_p.to_str().unwrap(),
                r_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                &t_s,
                "--match-score",
                &ms,
                "--transition-penalty",
                &tp,
                "--mismatch-penalty",
                &mp,
                "--n-penalty",
                &np,
                "-l",
                "40",
                "-s",
                "50",
                "-f",
                "frags",
                "-o",
                out_dir.to_str().unwrap(),
            ]);
            assert_success(&res, &tag);
            let actual = parse_frags_file(&out_dir.join("q-r.frags")).fragments;
            let expected = oracle_compare(
                &q_recs,
                &r_recs,
                &OracleConfig {
                    seed_pattern: W12S18_PATTERN,
                    max_transitions: t,
                    scoring: sc,
                    min_length: 40,
                    min_similarity: 50.0,
                    freq_limit: 1000,
                    soft_mask: true,
                    forward_only: false,
                },
            );
            assert_matches_oracle(&actual, &expected, &tag);
            assert!(!actual.is_empty(), "{tag}: expected non-empty fragments");
            results_by_t[t as usize].insert(label, actual);
        }

        // w_1_0_0_0 must retain f_q (seq_x == 0, seq_y == 0, strand == 'f') thanks to SEQ_SEP isolation.
        let z_frags = &results_by_t[t as usize]["w_1_0_0_0"];
        assert_eq!(
            z_frags.len(),
            if t == 0 { 2 } else { 3 },
            "w_1_0_0_0 T={t}: expected {} frags, got {z_frags:?}",
            if t == 0 { 2 } else { 3 }
        );
        assert!(
            z_frags
                .iter()
                .any(|f| f.seq_x == 0 && f.seq_y == 0 && f.strand == 'f'),
            "w_1_0_0_0 T={t}: f_q (N=3) record 0 must survive"
        );

        // w_4_1_5_50000 (`n_pen > i16::MAX` under is_2bit_fast) must split record 0 at `NNN` into 2 frags
        // (vs 1 frag in w_4_1_5_1), catching any `n_pen as i16` sign-wrap bug.
        let n1_rec0 = results_by_t[t as usize]["w_4_1_5_1"]
            .iter()
            .filter(|f| f.seq_x == 0 && f.seq_y == 0)
            .count();
        let n50k_rec0 = results_by_t[t as usize]["w_4_1_5_50000"]
            .iter()
            .filter(|f| f.seq_x == 0 && f.seq_y == 0)
            .count();
        assert_eq!(n1_rec0, 1, "w_4_1_5_1 T={t}: record 0 must bridge NNN as 1 frag");
        assert_eq!(
            n50k_rec0, 2,
            "w_4_1_5_50000 T={t}: record 0 must split at NNN into 2 frags"
        );

        // Exact scaling invariance check: (5000, 1250, 6250, 1250) == 1250 * (4, 1, 5, 1)
        // bridges the i16 fast tier (4,1,5,1) and the i64 scalar fallback (5000,1250,6250,1250)!
        let base_frags = &results_by_t[t as usize]["w_4_1_5_1"];
        let scaled_frags = &results_by_t[t as usize]["w_5000_1250_6250_1250"];
        assert_eq!(
            base_frags.len(),
            scaled_frags.len(),
            "T={t}: scaled i64 fallback must produce exact same fragment count as (4,1,5,1)"
        );
        for (a, b) in base_frags.iter().zip(scaled_frags.iter()) {
            assert_eq!(a.strand, b.strand);
            assert_eq!(a.diag, b.diag);
            assert_eq!(a.x_start, b.x_start);
            assert_eq!(a.x_end, b.x_end);
            assert_eq!(a.y_start, b.y_start);
            assert_eq!(a.y_end, b.y_end);
            assert_eq!(a.length, b.length);
            assert_eq!(a.ident, b.ident);
            assert_eq!(b.score, a.score * 1250);
            assert_eq!(a.similarity.to_bits(), b.similarity.to_bits());
        }
    }

    // Across ALL 14 scoring regimes, T=1 must recover the period-8 record-2 block (absent at T=0).
    for &(label, _) in weight_cases {
        let f0 = &results_by_t[0][label];
        let f1 = &results_by_t[1][label];
        assert_eq!(
            f1.len(),
            f0.len() + 1,
            "{label}: T=1 ({}) must emit exactly 1 more frag than T=0 ({})",
            f1.len(),
            f0.len()
        );
        assert!(
            f0.iter().all(|f| f.seq_x != 2),
            "{label}: T=0 must emit 0 frags on period-8 record 2; got {f0:?}"
        );
        assert!(
            f1.iter()
                .any(|f| f.seq_x == 2 && f.seq_y == 2 && f.strand == 'f'),
            "{label}: T=1 must recover period-8 record 2 forward HSP; got {f1:?}"
        );
    }
}

#[test]
fn tier2_w4_single_vs_multislab_sha256_parity_w12s18_and_k32() {
    let tmp = tempfile::tempdir().unwrap();

    // Part 1: Synthetic 4.5 Mb unmasked ref x 40 Kb query with embedded forward, reverse,
    // and transition-mutated HSPs -> 4.5M > 4.0M valid k-mers guarantees `index_multislab slabs >= 2`
    // at `--memory 16M` for BOTH T=0 and T=1 Regime C!
    let mut ref_4m5 = pseudo_dna(0x5801, 4_500_000).into_bytes();
    let mut qry_40k = pseudo_dna(0x5802, 40_000).into_bytes();

    let hsp1 = pseudo_dna(0x5811, 300);
    let hsp2 = pseudo_dna(0x5812, 300);
    let hsp2_rc = revcomp(&hsp2);
    let hsp3_q = pseudo_dna(0x5813, 240);
    let hsp3_r = mutate_transitions_at(&hsp3_q, &(6..240).step_by(8).collect::<Vec<_>>());

    qry_40k[2_000..2_300].copy_from_slice(hsp1.as_bytes());
    ref_4m5[500_000..500_300].copy_from_slice(hsp1.as_bytes());

    qry_40k[15_000..15_300].copy_from_slice(hsp2.as_bytes());
    ref_4m5[2_100_000..2_100_300].copy_from_slice(hsp2_rc.as_bytes());

    qry_40k[30_000..30_240].copy_from_slice(hsp3_q.as_bytes());
    ref_4m5[3_800_000..3_800_240].copy_from_slice(hsp3_r.as_bytes());

    let q40_p = tmp.path().join("q40k.fa");
    let r45_p = tmp.path().join("r4m5.fa");
    write_fasta(&q40_p, &[("q40", std::str::from_utf8(&qry_40k).unwrap())]);
    write_fasta(&r45_p, &[("r45", std::str::from_utf8(&ref_4m5).unwrap())]);

    for t in [0u8, 1u8] {
        let t_s = t.to_string();
        let out_1 = tmp.path().join(format!("w12_1slab_t{t}"));
        let out_m = tmp.path().join(format!("w12_mslab_t{t}"));

        let res_1 = run_gecko_with_env(
            &[
                "compare",
                q40_p.to_str().unwrap(),
                r45_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                &t_s,
                "--match-score",
                "4",
                "--transition-penalty",
                "1",
                "--mismatch-penalty",
                "5",
                "-l",
                "60",
                "-s",
                "55",
                "--freq-limit",
                "20",
                "--memory",
                "2G",
                "-f",
                "frags",
                "-o",
                out_1.to_str().unwrap(),
            ],
            &[("GECKO_PROFILE", Some("1"))],
        );
        assert_success(&res_1, &format!("w12s18 1-slab T={t}"));
        let prof_1 = parse_profile_lines(&String::from_utf8_lossy(&res_1.stderr));
        assert_eq!(
            first_u64_key(&prof_1, "index_build", "slabs"),
            Some(1),
            "w12s18 T={t} --memory 2G must run 1 slab"
        );

        let res_m = run_gecko_with_env(
            &[
                "compare",
                q40_p.to_str().unwrap(),
                r45_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                &t_s,
                "--match-score",
                "4",
                "--transition-penalty",
                "1",
                "--mismatch-penalty",
                "5",
                "-l",
                "60",
                "-s",
                "55",
                "--freq-limit",
                "20",
                "--memory",
                "16M",
                "-f",
                "frags",
                "-o",
                out_m.to_str().unwrap(),
            ],
            &[("GECKO_PROFILE", Some("1"))],
        );
        assert_success(&res_m, &format!("w12s18 multi-slab T={t}"));
        let prof_m = parse_profile_lines(&String::from_utf8_lossy(&res_m.stderr));
        let slabs = first_u64_key(&prof_m, "index_multislab", "slabs").unwrap_or(0);
        assert!(
            slabs >= 2,
            "w12s18 T={t} --memory 16M on 4.5 Mb ref must trigger index_multislab slabs >= 2, got {slabs}\nstderr:\n{}",
            String::from_utf8_lossy(&res_m.stderr)
        );
        assert!(
            count_stage(&prof_m, "stream_query") >= 2,
            "w12s18 T={t} multi-slab must execute >= 2 stream_query passes"
        );

        assert_frags_sha256_identical(
            &out_1.join("q40k-r4m5.frags"),
            &out_m.join("q40k-r4m5.frags"),
            &format!("w12s18 T={t} 1-slab vs multi-slab"),
        );
        let parsed_1 = parse_frags_file(&out_1.join("q40k-r4m5.frags")).fragments;
        let parsed_m = parse_frags_file(&out_m.join("q40k-r4m5.frags")).fragments;
        let expected_count = if t == 0 { 2 } else { 3 };
        assert_eq!(
            parsed_1.len(),
            expected_count,
            "w12s18 T={t} 1-slab: expected exactly {expected_count} embedded HSPs (T=0: 2, T=1: 3), got {parsed_1:?}"
        );
        assert_eq!(
            parsed_m.len(),
            expected_count,
            "w12s18 T={t} multi-slab: expected exactly {expected_count} embedded HSPs (T=0: 2, T=1: 3), got {parsed_m:?}"
        );
    }

    // Part 2: Synthetic 300 Kb unmasked ref with HF repeats (> 500x) for `k=32 --no-soft-mask`:
    // `--seeding auto --memory 2G` vs `--seeding auto --memory 256K` (`minimizer_multislab slabs >= 2`)
    // vs `--seeding exact` -> 100% SHA-256 parity!
    let mut ref_300k = pseudo_dna(0x5830, 300_000).into_bytes();
    let mut qry_20k = pseudo_dna(0x5831, 20_000).into_bytes();

    // Embed 600 copies of a shared 21-mer minimizer prefix with distinct 5-mer suffixes to
    // trigger overflow handling in MinimizerIndex (OverflowKmerCsr), plus lowercase bases.
    let hf_prefix = pseudo_dna(0x5832, 27);
    for i in 0..600usize {
        let mut block = format!("{}{}", hf_prefix, encode_base4_5mer(i));
        if i % 3 == 0 {
            block = block.to_ascii_lowercase();
        }
        let off = 1_000 + i * 40;
        ref_300k[off..off + 32].copy_from_slice(block.as_bytes());
    }
    let k32_hsp_f = pseudo_dna(0x5833, 260).to_ascii_lowercase();
    let k32_hsp_r = pseudo_dna(0x5834, 260);
    // Also place a 120-bp HSP that contains one of the overflowed 27-mer prefixes!
    let k32_ovf_hsp = format!(
        "{}{}{}{}",
        pseudo_dna(0x5835, 40),
        hf_prefix,
        encode_base4_5mer(17),
        pseudo_dna(0x5836, 48)
    );

    qry_20k[1_000..1_260].copy_from_slice(k32_hsp_f.as_bytes());
    ref_300k[120_000..120_260].copy_from_slice(k32_hsp_f.as_bytes());
    qry_20k[6_000..6_260].copy_from_slice(k32_hsp_r.as_bytes());
    ref_300k[200_000..200_260].copy_from_slice(revcomp(&k32_hsp_r).as_bytes());
    qry_20k[12_000..12_120].copy_from_slice(k32_ovf_hsp.as_bytes());
    ref_300k[260_000..260_120].copy_from_slice(k32_ovf_hsp.as_bytes());

    let q20_p = tmp.path().join("q20k.fa");
    let r300_p = tmp.path().join("r300k.fa");
    write_fasta(&q20_p, &[("q20", std::str::from_utf8(&qry_20k).unwrap())]);
    write_fasta(&r300_p, &[("r300", std::str::from_utf8(&ref_300k).unwrap())]);

    let out_auto_1 = tmp.path().join("k32_auto_1");
    let out_auto_m = tmp.path().join("k32_auto_m");
    let out_exact = tmp.path().join("k32_exact");

    let r_a1 = run_gecko_with_env(
        &[
            "compare",
            q20_p.to_str().unwrap(),
            r300_p.to_str().unwrap(),
            "--backend",
            "cpu",
            "-k",
            "32",
            "-l",
            "80",
            "-s",
            "60",
            "--freq-limit",
            "20",
            "--no-soft-mask",
            "--seeding",
            "auto",
            "--memory",
            "2G",
            "-f",
            "frags",
            "-o",
            out_auto_1.to_str().unwrap(),
        ],
        &[("GECKO_PROFILE", Some("1"))],
    );
    assert_success(&r_a1, "k32 auto 2G");
    let prof_a1 = parse_profile_lines(&String::from_utf8_lossy(&r_a1.stderr));
    assert!(used_minimizer(&prof_a1), "k32 auto must use minimizer");

    let r_am = run_gecko_with_env(
        &[
            "compare",
            q20_p.to_str().unwrap(),
            r300_p.to_str().unwrap(),
            "--backend",
            "cpu",
            "-k",
            "32",
            "-l",
            "80",
            "-s",
            "60",
            "--freq-limit",
            "20",
            "--no-soft-mask",
            "--seeding",
            "auto",
            "--memory",
            "256K",
            "-f",
            "frags",
            "-o",
            out_auto_m.to_str().unwrap(),
        ],
        &[("GECKO_PROFILE", Some("1"))],
    );
    assert_success(&r_am, "k32 auto 256K multi-slab");
    let prof_am = parse_profile_lines(&String::from_utf8_lossy(&r_am.stderr));
    let min_slabs = first_u64_key(&prof_am, "minimizer_multislab", "slabs").unwrap_or(0);
    assert!(
        min_slabs >= 2,
        "k32 --memory 256K on 300 Kb unmasked ref must trigger minimizer_multislab slabs >= 2, got {min_slabs}\nstderr:\n{}",
        String::from_utf8_lossy(&r_am.stderr)
    );

    let r_ex = run_gecko(&[
        "compare",
        q20_p.to_str().unwrap(),
        r300_p.to_str().unwrap(),
        "--backend",
        "cpu",
        "-k",
        "32",
        "-l",
        "80",
        "-s",
        "60",
        "--freq-limit",
        "20",
        "--no-soft-mask",
        "--seeding",
        "exact",
        "-f",
        "frags",
        "-o",
        out_exact.to_str().unwrap(),
    ]);
    assert_success(&r_ex, "k32 exact");

    assert_frags_sha256_identical(
        &out_auto_1.join("q20k-r300k.frags"),
        &out_exact.join("q20k-r300k.frags"),
        "k32 auto 2G vs exact",
    );
    assert_frags_sha256_identical(
        &out_auto_m.join("q20k-r300k.frags"),
        &out_exact.join("q20k-r300k.frags"),
        "k32 auto 256K multi-slab vs exact",
    );
    let parsed_k32 = parse_frags_file(&out_exact.join("q20k-r300k.frags")).fragments;
    assert!(
        parsed_k32.len() >= 3,
        "expected >= 3 embedded k=32 HSPs, got {}",
        parsed_k32.len()
    );
}

// ============================================================================
// TIER 3 — Cross-Feature Combinations (3 Tests)
// ============================================================================

#[test]
fn tier3_w4_pairwise_matrix_w12s18_transitions_scoring_fl_strand_softmask() {
    let tmp = tempfile::tempdir().unwrap();

    // Part 1: 8-row oracle covering array over the first 5 dimensions (40/40 pairs) with
    // strictly distinct diagonals (zero bridging across blocks) so every factor visibly flips output:
    //  - `rep`: 56 bp uppercase repeat unit (25x in ref separated by NNNN -> 25 HSPs at fl=100, 0 at fl=20)
    //  - `h_base`: 60 bp uppercase forward baseline (keeps all 8/8 rows non-empty, incl. Row 5)
    //  - `h_ts`: 110 bp period-8 forward transition block (0 T=0 windows -> 1 HSP at T=1, 0 at T=0; score delta)
    //  - `h_rev`: 130 bp reverse transition-flanked block (1 HSP when !fwd_only, 0 when --forward-only; score delta)
    //  - `h_low`: 100 bp lowercase forward block (1 HSP when --no-soft-mask, 0 when soft-masked)
    let rep = pseudo_dna(0x6101, 56);
    let h_base = pseudo_dna(0x6105, 60);
    let h_ts_q = pseudo_dna(0x6102, 110);
    let h_ts_r = mutate_transitions_at(&h_ts_q, &(4..110).step_by(8).collect::<Vec<_>>());
    let h_rev_q = pseudo_dna(0x6103, 130);
    let h_rev_r = revcomp(&mutate_transitions_at(
        &h_rev_q,
        &(0..35).step_by(3).chain((95..130).step_by(3)).collect::<Vec<_>>(),
    ));
    let h_low = pseudo_dna(0x6104, 100).to_ascii_lowercase();

    let mut r_seq = String::new();
    r_seq.push_str(&pseudo_dna(0x6110, 40));
    r_seq.push_str("NNNN");
    for _ in 0..25 {
        r_seq.push_str(&rep);
        r_seq.push_str("NNNN");
    }
    r_seq.push_str(&pseudo_dna(0x6111, 50));
    r_seq.push_str(&h_base);
    r_seq.push_str(&pseudo_dna(0x6112, 70));
    r_seq.push_str(&h_ts_r);
    r_seq.push_str(&pseudo_dna(0x6113, 90));
    r_seq.push_str(&h_rev_r);
    r_seq.push_str(&pseudo_dna(0x6114, 110));
    r_seq.push_str(&h_low);
    r_seq.push_str(&pseudo_dna(0x6115, 50));

    let q_seq = format!(
        "{}NNNN{}NNNN{}{}{}{}{}{}{}{}{}",
        pseudo_dna(0x6120, 40),
        rep,
        pseudo_dna(0x6121, 130),
        h_base,
        pseudo_dna(0x6122, 160),
        h_ts_q,
        pseudo_dna(0x6123, 190),
        h_rev_q,
        pseudo_dna(0x6124, 220),
        h_low,
        pseudo_dna(0x6125, 50),
    );
    let q_p = tmp.path().join("q.fa");
    let r_p = tmp.path().join("r.fa");
    write_fasta(&q_p, &[("q0", &q_seq)]);
    write_fasta(&r_p, &[("r0", &r_seq)]);

    // 8-row orthogonal/pairwise covering array over:
    //   (transitions: 0|1, scoring: DEFAULT|REGIME_C, fl: 20|100, forward_only: bool, soft_mask: bool)
    let cases: &[(u8, OracleScoring, u64, bool, bool)] = &[
        (0, OracleScoring::DEFAULT, 20, false, true),
        (0, OracleScoring::REGIME_C, 100, true, false),
        (1, OracleScoring::DEFAULT, 100, true, true),
        (1, OracleScoring::REGIME_C, 20, false, false),
        (0, OracleScoring::DEFAULT, 100, false, false),
        (0, OracleScoring::REGIME_C, 20, true, true),
        (1, OracleScoring::DEFAULT, 20, true, false),
        (1, OracleScoring::REGIME_C, 100, false, true),
    ];

    let overlaps = |f: &ParsedFrag, lo: u64, hi: u64| f.x_start <= hi && f.x_end >= lo;
    let mut ts_scores_default = Vec::new();
    let mut ts_scores_rc = Vec::new();
    let mut rev_scores_default = Vec::new();
    let mut rev_scores_rc = Vec::new();

    for (idx, &(t, sc, fl, fwd_only, soft_mask)) in cases.iter().enumerate() {
        let tag = format!("pw_{idx}_t{t}_fl{fl}_fwd{fwd_only}_sm{soft_mask}");
        let out_dir = tmp.path().join(&tag);
        let t_s = t.to_string();
        let ms = sc.match_score.to_string();
        let tp = sc.transition_penalty.to_string();
        let mp = sc.mismatch_penalty.to_string();
        let fl_s = fl.to_string();

        // Exercise --format all + --json-stats + GECKO_PROFILE=1 on rows 3 & 7 (both T=1 Regime C)
        // to confirm stdout JSON isolation and all 9 output formats under Wave 4 flags!
        let check_all_formats = idx == 3 || idx == 7;
        let mut args = vec![
            "compare",
            q_p.to_str().unwrap(),
            r_p.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--transitions",
            &t_s,
            "--match-score",
            &ms,
            "--transition-penalty",
            &tp,
            "--mismatch-penalty",
            &mp,
            "--freq-limit",
            &fl_s,
            "-l",
            "40",
            "-s",
            "50",
            "-f",
            if check_all_formats { "all" } else { "frags" },
            "-o",
            out_dir.to_str().unwrap(),
        ];
        if fwd_only {
            args.push("--forward-only");
        }
        if !soft_mask {
            args.push("--no-soft-mask");
        }
        if check_all_formats {
            args.push("--json-stats");
        }

        let out = run_gecko_with_env(
            &args,
            if check_all_formats {
                &[("GECKO_PROFILE", Some("1"))]
            } else {
                &[]
            },
        );
        assert_success(&out, &tag);

        let actual = if check_all_formats {
            // Stdout must remain strictly valid JSON even with GECKO_PROFILE=1 on stderr!
            let stdout = String::from_utf8_lossy(&out.stdout);
            let stderr = String::from_utf8_lossy(&out.stderr);
            assert!(
                !stdout.contains("[GECKO_PROFILE]"),
                "{tag}: [GECKO_PROFILE] leaked into stdout!"
            );
            let prof = parse_profile_lines(&stderr);
            assert!(
                used_exact_stream(&prof),
                "{tag}: expected [GECKO_PROFILE] lines on stderr"
            );
            let stats: serde_json::Value = serde_json::from_str(&stdout)
                .unwrap_or_else(|e| panic!("{tag}: invalid --json-stats stdout: {e}\n{stdout}"));
            let ff = validate_all_9_formats(&out_dir, "q-r", fwd_only);
            assert_eq!(
                stats["fragments"].as_u64(),
                Some(ff.fragments.len() as u64),
                "{tag}: --json-stats fragments mismatch"
            );
            let backend = stats["backend"].as_str().unwrap_or("");
            assert!(
                backend.starts_with("cpu"),
                "{tag}: expected cpu backend in --json-stats, got `{backend}`"
            );
            ff.fragments
        } else {
            parse_frags_file(&out_dir.join("q-r.frags")).fragments
        };

        let expected = oracle_compare(
            &[&q_seq],
            &[&r_seq],
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: t,
                scoring: sc,
                min_length: 40,
                min_similarity: 50.0,
                freq_limit: fl,
                soft_mask,
                forward_only: fwd_only,
            },
        );
        assert_matches_oracle(&actual, &expected, &tag);
        assert!(
            !actual.is_empty(),
            "{tag}: every covering-array row must be non-empty"
        );

        let n_rep = actual
            .iter()
            .filter(|f| f.strand == 'f' && overlaps(f, 44, 100))
            .count();
        let n_base = actual
            .iter()
            .filter(|f| f.strand == 'f' && overlaps(f, 234, 294))
            .count();
        let ts_frags: Vec<&ParsedFrag> = actual
            .iter()
            .filter(|f| f.strand == 'f' && overlaps(f, 454, 564))
            .collect();
        let rev_frags: Vec<&ParsedFrag> = actual
            .iter()
            .filter(|f| f.strand == 'r' && overlaps(f, 754, 884))
            .collect();
        let n_low = actual
            .iter()
            .filter(|f| f.strand == 'f' && overlaps(f, 1104, 1204))
            .count();

        assert_eq!(n_base, 1, "{tag}: baseline block h_base must emit 1 HSP");
        assert_eq!(
            n_rep,
            if fl == 100 { 25 } else { 0 },
            "{tag}: rep block must emit 25 HSPs at fl=100 and 0 at fl=20"
        );
        assert_eq!(
            ts_frags.len(),
            if t == 1 { 1 } else { 0 },
            "{tag}: h_ts must emit 1 HSP at T=1 and 0 at T=0"
        );
        assert_eq!(
            rev_frags.len(),
            if fwd_only { 0 } else { 1 },
            "{tag}: h_rev must emit 0 HSPs when --forward-only else 1"
        );
        assert_eq!(
            n_low,
            if soft_mask { 0 } else { 1 },
            "{tag}: h_low must emit 0 HSPs when soft-masked else 1"
        );
        assert_eq!(
            actual.len(),
            n_rep + n_base + ts_frags.len() + rev_frags.len() + n_low,
            "{tag}: unexpected stray fragments in pairwise matrix: {actual:?}"
        );

        if let Some(f) = ts_frags.first() {
            if sc == OracleScoring::DEFAULT {
                ts_scores_default.push(f.score);
            } else {
                ts_scores_rc.push(f.score);
            }
        }
        if let Some(f) = rev_frags.first() {
            if sc == OracleScoring::DEFAULT {
                rev_scores_default.push(f.score);
            } else {
                rev_scores_rc.push(f.score);
            }
        }
    }

    assert_eq!(ts_scores_default.len(), 2);
    assert_eq!(ts_scores_rc.len(), 2);
    assert!(
        ts_scores_rc[0] > ts_scores_default[0],
        "REGIME_C ({}) must score h_ts strictly higher than DEFAULT ({})",
        ts_scores_rc[0],
        ts_scores_default[0]
    );
    assert_eq!(rev_scores_default.len(), 2);
    assert_eq!(rev_scores_rc.len(), 2);
    assert!(
        rev_scores_rc[0] > rev_scores_default[0],
        "REGIME_C ({}) must score h_rev strictly higher than DEFAULT ({})",
        rev_scores_rc[0],
        rev_scores_default[0]
    );

    // Part 2: 2-row complementary multi-slab mini-matrix (`4.05 Mb x 20 Kb`, `-l 48 -s 55`)
    // pairing EVERY value of the 5 factors with BOTH single-slab (`--memory 2G`) and multi-slab
    // (`--memory 16M`, `index_multislab slabs >= 2`), achieving 60/60 (100%) pairwise coverage
    // across all 6 dimensions.
    let mut ref_4m = pseudo_dna(0x6150, 4_050_000).into_bytes();
    let mut qry_20k = pseudo_dna(0x6151, 20_000).into_bytes();
    let rep_fenced = format!("NNNN{rep}NNNN");

    qry_20k[1_000..1_060].copy_from_slice(h_base.as_bytes());
    ref_4m[300_000..300_060].copy_from_slice(h_base.as_bytes());

    qry_20k[4_000..4_064].copy_from_slice(rep_fenced.as_bytes());
    for k in 0..25usize {
        let off = 900_000 + k * 64;
        ref_4m[off..off + 64].copy_from_slice(rep_fenced.as_bytes());
    }

    qry_20k[9_000..9_110].copy_from_slice(h_ts_q.as_bytes());
    ref_4m[1_900_000..1_900_110].copy_from_slice(h_ts_r.as_bytes());

    qry_20k[13_000..13_130].copy_from_slice(h_rev_q.as_bytes());
    ref_4m[2_900_000..2_900_130].copy_from_slice(h_rev_r.as_bytes());

    qry_20k[17_000..17_100].copy_from_slice(h_low.as_bytes());
    ref_4m[3_800_000..3_800_100].copy_from_slice(h_low.as_bytes());

    let q20_p = tmp.path().join("q20k.fa");
    let r4m_p = tmp.path().join("r4m.fa");
    write_fasta(&q20_p, &[("q20k", std::str::from_utf8(&qry_20k).unwrap())]);
    write_fasta(&r4m_p, &[("r4m", std::str::from_utf8(&ref_4m).unwrap())]);

    let mslab_rows: &[(&str, u8, OracleScoring, u64, bool, bool, usize)] = &[
        ("m0", 0, OracleScoring::DEFAULT, 20, false, true, 2),
        ("m1", 1, OracleScoring::REGIME_C, 100, true, false, 28),
    ];
    for &(rname, t, sc, fl, fwd_only, soft_mask, exp_n) in mslab_rows {
        let t_s = t.to_string();
        let ms = sc.match_score.to_string();
        let tp = sc.transition_penalty.to_string();
        let mp = sc.mismatch_penalty.to_string();
        let fl_s = fl.to_string();
        let out_1 = tmp.path().join(format!("pw_{rname}_1slab"));
        let out_m = tmp.path().join(format!("pw_{rname}_mslab"));

        let run_row = |mem: &str, out_dir: &Path| -> Output {
            let mut args = vec![
                "compare",
                q20_p.to_str().unwrap(),
                r4m_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                &t_s,
                "--match-score",
                &ms,
                "--transition-penalty",
                &tp,
                "--mismatch-penalty",
                &mp,
                "--freq-limit",
                &fl_s,
                "-l",
                "48",
                "-s",
                "55",
                "--memory",
                mem,
                "-f",
                "frags",
                "-o",
                out_dir.to_str().unwrap(),
            ];
            if fwd_only {
                args.push("--forward-only");
            }
            if !soft_mask {
                args.push("--no-soft-mask");
            }
            run_gecko_with_env(&args, &[("GECKO_PROFILE", Some("1"))])
        };

        let r1 = run_row("2G", &out_1);
        assert_success(&r1, &format!("pw {rname} 1-slab"));
        let prof_1 = parse_profile_lines(&String::from_utf8_lossy(&r1.stderr));
        assert_eq!(
            first_u64_key(&prof_1, "index_build", "slabs"),
            Some(1),
            "pw {rname}: --memory 2G must run 1 slab"
        );

        let rm = run_row("16M", &out_m);
        assert_success(&rm, &format!("pw {rname} multi-slab"));
        let prof_m = parse_profile_lines(&String::from_utf8_lossy(&rm.stderr));
        let slabs = first_u64_key(&prof_m, "index_multislab", "slabs").unwrap_or(0);
        assert!(
            slabs >= 2,
            "pw {rname}: --memory 16M on 4.05 Mb ref must trigger index_multislab slabs >= 2, got {slabs}\nstderr:\n{}",
            String::from_utf8_lossy(&rm.stderr)
        );
        assert!(
            count_stage(&prof_m, "stream_query") >= 2,
            "pw {rname}: multi-slab must run >= 2 stream_query passes"
        );

        assert_frags_sha256_identical(
            &out_1.join("q20k-r4m.frags"),
            &out_m.join("q20k-r4m.frags"),
            &format!("pw {rname} 1-slab vs multi-slab"),
        );
        let parsed = parse_frags_file(&out_1.join("q20k-r4m.frags")).fragments;
        assert_eq!(
            parsed.len(),
            exp_n,
            "pw {rname}: expected exact {exp_n} HSPs across 1-slab & multi-slab, got {}",
            parsed.len()
        );
        if fwd_only {
            assert!(parsed.iter().all(|f| f.strand == 'f'));
        }
    }
}

#[test]
fn tier3_w4_multifasta_reverse_strand_record_ordering_parity() {
    let tmp = tempfile::tempdir().unwrap();

    // Asymmetric multi-FASTA: n_seqs_x = 4, n_seqs_y = 5 with forward and reverse HSPs
    // distributed across non-diagonal record pairs `(seq_x, seq_y)` to strictly test
    // reverse record index mapping `seq_y = 5 - 1 - sy_rev`, separator-free coordinates,
    // and canonical output ordering across BOTH `w12s18` (T=0/T=1 +4/-1/-5 vs oracle)
    // AND `k=32 --no-soft-mask` (`--seeding auto` vs `--seeding exact` SHA-256 parity).
    let m0_4 = pseudo_dna(0x6201, 140); // q0 -> r4 ('r')
    let m1_2 = pseudo_dna(0x6202, 150); // q1 -> r2 ('f')
    let m2_0 = pseudo_dna(0x6203, 140); // q2 -> r0 ('r', with transitions)
    let m2_0_ts = mutate_transitions_at(&m2_0, &(4..140).step_by(8).collect::<Vec<_>>());
    let m3_3 = pseudo_dna(0x6204, 160).to_ascii_lowercase(); // q3 -> r3 ('f', lowercase!)
    let m3_1 = pseudo_dna(0x6205, 130); // q3 -> r1 ('r')

    let q0 = format!("{}{}{}", pseudo_dna(0x6210, 40), m0_4, pseudo_dna(0x6211, 40));
    let q1 = format!("{}{}{}", pseudo_dna(0x6212, 30), m1_2, pseudo_dna(0x6213, 50));
    let q2 = format!("{}{}{}", pseudo_dna(0x6214, 50), m2_0, pseudo_dna(0x6215, 30));
    let q3 = format!(
        "{}{}{}{}{}",
        pseudo_dna(0x6216, 35),
        m3_3,
        pseudo_dna(0x6217, 45),
        m3_1,
        pseudo_dna(0x6218, 35)
    );

    let r0 = format!("{}{}{}", pseudo_dna(0x6220, 40), revcomp(&m2_0_ts), pseudo_dna(0x6221, 40));
    let r1 = format!("{}{}{}", pseudo_dna(0x6222, 30), revcomp(&m3_1), pseudo_dna(0x6223, 30));
    let r2 = format!("{}{}{}", pseudo_dna(0x6224, 60), m1_2, pseudo_dna(0x6225, 25));
    let r3 = format!("{}{}{}", pseudo_dna(0x6226, 25), m3_3, pseudo_dna(0x6227, 55));
    let r4 = format!("{}{}{}", pseudo_dna(0x6228, 45), revcomp(&m0_4), pseudo_dna(0x6229, 45));

    let q_recs = [q0.as_str(), q1.as_str(), q2.as_str(), q3.as_str()];
    let r_recs = [r0.as_str(), r1.as_str(), r2.as_str(), r3.as_str(), r4.as_str()];

    let q_p = tmp.path().join("q4.fa");
    let r_p = tmp.path().join("r5.fa");
    write_fasta(
        &q_p,
        &[("q0", &q0), ("q1", &q1), ("q2", &q2), ("q3", &q3)],
    );
    write_fasta(
        &r_p,
        &[("r0", &r0), ("r1", &r1), ("r2", &r2), ("r3", &r3), ("r4", &r4)],
    );

    // 1. w12s18 T=0 & T=1 Regime C (--no-soft-mask so q3->r3 lowercase matches too) vs oracle.
    let mut counts = [0usize; 2];
    for t in [0u8, 1u8] {
        let tag = format!("mf_w12_t{t}");
        let out_dir = tmp.path().join(&tag);
        let t_s = t.to_string();
        let res = run_gecko(&[
            "compare",
            q_p.to_str().unwrap(),
            r_p.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--transitions",
            &t_s,
            "--match-score",
            "4",
            "--transition-penalty",
            "1",
            "--mismatch-penalty",
            "5",
            "--no-soft-mask",
            "-l",
            "50",
            "-s",
            "50",
            "-f",
            "frags",
            "-o",
            out_dir.to_str().unwrap(),
        ]);
        assert_success(&res, &tag);
        let actual = parse_frags_file(&out_dir.join("q4-r5.frags")).fragments;
        let expected = oracle_compare(
            &q_recs,
            &r_recs,
            &OracleConfig {
                seed_pattern: W12S18_PATTERN,
                max_transitions: t,
                scoring: OracleScoring::REGIME_C,
                min_length: 50,
                min_similarity: 50.0,
                freq_limit: 1000,
                soft_mask: false,
                forward_only: false,
            },
        );
        assert_matches_oracle(&actual, &expected, &tag);
        counts[t as usize] = actual.len();
        // Verify exact forward/reverse (seq_x, seq_y) record mappings:
        assert!(actual.iter().any(|f| f.strand == 'r' && f.seq_x == 0 && f.seq_y == 4));
        assert!(actual.iter().any(|f| f.strand == 'f' && f.seq_x == 1 && f.seq_y == 2));
        assert!(actual.iter().any(|f| f.strand == 'f' && f.seq_x == 3 && f.seq_y == 3));
        assert!(actual.iter().any(|f| f.strand == 'r' && f.seq_x == 3 && f.seq_y == 1));
        let has_m2_0 = actual
            .iter()
            .any(|f| f.strand == 'r' && f.seq_x == 2 && f.seq_y == 0);
        if t == 0 {
            assert!(
                !has_m2_0,
                "T=0 must NOT recover period-8 transition block (seq_x=2, seq_y=0, 'r')"
            );
        } else {
            assert!(
                has_m2_0,
                "T=1 must recover period-8 transition block (seq_x=2, seq_y=0, 'r')"
            );
        }
    }
    assert!(
        counts[1] > counts[0],
        "T=1 ({}) must find strictly more multi-FASTA HSPs than T=0 ({})",
        counts[1],
        counts[0]
    );

    // 2. k=32 --no-soft-mask: --seeding auto vs --seeding exact SHA-256 parity + canonical sort order.
    let out_auto = tmp.path().join("mf_k32_auto");
    let out_exact = tmp.path().join("mf_k32_exact");
    for (seeding, dir) in [("auto", &out_auto), ("exact", &out_exact)] {
        assert_success(
            &run_gecko(&[
                "compare",
                q_p.to_str().unwrap(),
                r_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "-k",
                "32",
                "-l",
                "50",
                "-s",
                "50",
                "--no-soft-mask",
                "--seeding",
                seeding,
                "-f",
                "frags",
                "-o",
                dir.to_str().unwrap(),
            ]),
            &format!("mf k32 {seeding}"),
        );
    }
    assert_frags_sha256_identical(
        &out_auto.join("q4-r5.frags"),
        &out_exact.join("q4-r5.frags"),
        "multi-FASTA k=32 --no-soft-mask auto vs exact",
    );
    let k32_frags = parse_frags_file(&out_exact.join("q4-r5.frags")).fragments;
    assert_canonical_frag_order(&k32_frags, "multi-FASTA k=32 canonical order");
    assert_eq!(k32_frags.len(), 4, "k=32 must find the 4 exact multi-FASTA HSPs");
}

#[test]
fn tier3_w4_k32_auto_vs_exact_sha256_parity_softmask_and_no_softmask_and_multislab() {
    let tmp = tempfile::tempdir().unwrap();

    // HF-repeat-heavy synthetic 3-record multi-FASTA designed to stress W4-F6 (parallel
    // OverflowKmerCsr build, uninitialized coarse_mid sentinel zeroing, packed 16-B kmer_items):
    //  - 650 copies of `hf_prefix + 5mer` AND 371 copies of `5mer + ovf_seed[5..]` guarantee
    //    EVERY 21-mer in `ovf_seed` overflows into OverflowKmerCsr regardless of minimizer hash!
    //  - `hsp_ovf` has period-25 transversion flanks so ONLY `ovf_seed` ([60..92)) can seed it!
    //  - Boundary repeats `rep20` & `rep21` (110 bp > -l 100, fenced by NNNN) at exact count 20
    //    (emits 20 HSPs under --freq-limit 20) vs count 21 (emits 0 HSPs)!
    //  - Mix of uppercase and lowercase bases + forward & reverse HSPs across records
    //  - Ref total ~280 Kb so `--memory 256K` forces `minimizer_multislab slabs >= 2`.
    let hf_prefix = pseudo_dna(0x6301, 27);
    let ovf_seed = format!("{}{}", hf_prefix, encode_base4_5mer(651)); // 32 bp, unique exact 32-mer
    let rep20 = pseudo_dna(0x6302, 110); // exactly 20 copies (> -l 100) -> KEPT at fl=20
    let rep21 = pseudo_dna(0x6303, 110); // exactly 21 copies (> -l 100) -> DROPPED at fl=20

    let flank_l_q = pseudo_dna(0x6320, 60);
    let flank_r_q = pseudo_dna(0x6321, 60);
    // Period-25 transversions immediately bracketing ovf_seed (at l[59] & r[0]) ensure
    // max match run in flanks is 24 < 32: ONLY ovf_seed ([60..92)) is an exact 32-mer match!
    let flank_l_r = mutate_transversions_at(&flank_l_q, &[9, 34, 59]);
    let flank_r_r = mutate_transversions_at(&flank_r_q, &[0, 25, 50]);
    let hsp_ovf_q = format!("{flank_l_q}{ovf_seed}{flank_r_q}");
    let hsp_ovf_r = format!("{flank_l_r}{ovf_seed}{flank_r_r}");

    // Inline sanity check: ONLY offset 60 is an exact 32-mer match between hsp_ovf_q and hsp_ovf_r.
    let exact_32_matches: Vec<usize> = (0..=hsp_ovf_q.len() - 32)
        .filter(|&i| hsp_ovf_q.as_bytes()[i..i + 32] == hsp_ovf_r.as_bytes()[i..i + 32])
        .collect();
    assert_eq!(
        exact_32_matches,
        vec![60],
        "hsp_ovf must have ONLY ovf_seed [60..92) as an exact 32-mer match"
    );

    let mut r0 = String::with_capacity(140_000);
    r0.push_str(&pseudo_dna(0x6310, 10_000));
    for i in 0..650usize {
        let mut unit = format!("{}{}", hf_prefix, encode_base4_5mer(i));
        if i % 4 == 0 {
            unit = unit.to_ascii_lowercase();
        }
        r0.push_str(&unit);
        r0.push_str(&pseudo_dna(0x7000 + i as u64, 16));
    }
    let ovf_prefix5 = &ovf_seed[..5];
    let ovf_suffix27 = &ovf_seed[5..];
    let mut suf_cnt = 0usize;
    for i in 652..1024usize {
        let p5 = encode_base4_5mer(i);
        if p5 == ovf_prefix5 {
            continue;
        }
        let mut unit = format!("{p5}{ovf_suffix27}");
        if suf_cnt.is_multiple_of(4) {
            unit = unit.to_ascii_lowercase();
        }
        suf_cnt += 1;
        r0.push_str(&unit);
        r0.push_str(&pseudo_dna(0x7800 + i as u64, 16));
    }
    for i in 0..20usize {
        r0.push_str("NNNN");
        r0.push_str(&rep20);
        r0.push_str("NNNN");
        r0.push_str(&pseudo_dna(0x8000 + i as u64, 16));
    }
    for i in 0..21usize {
        r0.push_str("NNNN");
        r0.push_str(&rep21);
        r0.push_str("NNNN");
        r0.push_str(&pseudo_dna(0x9000 + i as u64, 16));
    }
    let hsp_low = pseudo_dna(0x6322, 180).to_ascii_lowercase();
    let hsp_rev = pseudo_dna(0x6323, 180);

    r0.push_str("NNNN");
    r0.push_str(&hsp_ovf_r);
    r0.push_str("NNNN");
    r0.push_str(&pseudo_dna(0x6311, 50_000));
    let r1 = format!(
        "{}{}{}",
        pseudo_dna(0x6312, 40_000),
        hsp_low,
        pseudo_dna(0x6313, 40_000)
    );
    let r2 = format!(
        "{}{}{}",
        pseudo_dna(0x6314, 40_000),
        revcomp(&hsp_rev),
        pseudo_dna(0x6315, 40_000)
    );

    // Query embeds the isolated overflow HSP, the 110-bp rep20 block (fenced by NNNN),
    // the 110-bp rep21 block (should be dropped!), the lowercase HSP, and the reverse HSP.
    let q0 = format!(
        "{}NNNN{}NNNN{}{}{}",
        pseudo_dna(0x6330, 500),
        hsp_ovf_q,
        pseudo_dna(0x6331, 500),
        hsp_low,
        pseudo_dna(0x6332, 500)
    );
    let q1 = format!(
        "{}NNNN{}NNNN{}NNNN{}NNNN{}{}{}",
        pseudo_dna(0x6333, 400),
        rep20,
        pseudo_dna(0x6334, 400),
        rep21,
        pseudo_dna(0x6335, 400),
        hsp_rev,
        pseudo_dna(0x6336, 400)
    );

    let q1_off = q0.len() as u64;
    let q_rep20 = (q1_off + 404, q1_off + 514);
    let q_rep21 = (q1_off + 922, q1_off + 1032);

    let q_p = tmp.path().join("q_hf.fa");
    let r_p = tmp.path().join("r_hf.fa");
    write_fasta(&q_p, &[("q0", &q0), ("q1", &q1)]);
    write_fasta(&r_p, &[("r0", &r0), ("r1", &r1), ("r2", &r2)]);

    for no_sm in [false, true] {
        for fwd_only in [false, true] {
            let suffix = format!("nosm{no_sm}_fwd{fwd_only}");
            let out_auto = tmp.path().join(format!("auto_{suffix}"));
            let out_mslab = tmp.path().join(format!("mslab_{suffix}"));
            let out_exact = tmp.path().join(format!("exact_{suffix}"));

            let run_mode = |seeding: &str, mem: &str, out_dir: &Path| -> Output {
                let mut args = vec![
                    "compare",
                    q_p.to_str().unwrap(),
                    r_p.to_str().unwrap(),
                    "--backend",
                    "cpu",
                    "-k",
                    "32",
                    "-l",
                    "100",
                    "-s",
                    "60",
                    "--freq-limit",
                    "20",
                    "--seeding",
                    seeding,
                    "--memory",
                    mem,
                    "-f",
                    "frags",
                    "-o",
                    out_dir.to_str().unwrap(),
                ];
                if no_sm {
                    args.push("--no-soft-mask");
                }
                if fwd_only {
                    args.push("--forward-only");
                }
                run_gecko_with_env(&args, &[("GECKO_PROFILE", Some("1"))])
            };

            let r_auto = run_mode("auto", "2G", &out_auto);
            assert_success(&r_auto, &format!("auto {suffix}"));
            let prof_auto = parse_profile_lines(&String::from_utf8_lossy(&r_auto.stderr));
            assert!(used_minimizer(&prof_auto), "auto {suffix}: expected minimizer");
            let ov_entries =
                first_u64_key(&prof_auto, "minimizer_build", "ov_entries").unwrap_or(0);
            assert!(
                ov_entries > 0,
                "auto {suffix}: expected OverflowKmerCsr ov_entries > 0, got {ov_entries}\nstderr:\n{}",
                String::from_utf8_lossy(&r_auto.stderr)
            );

            let r_mslab = run_mode("auto", "256K", &out_mslab);
            assert_success(&r_mslab, &format!("mslab {suffix}"));
            let prof_mslab = parse_profile_lines(&String::from_utf8_lossy(&r_mslab.stderr));
            let mslabs = first_u64_key(&prof_mslab, "minimizer_multislab", "slabs").unwrap_or(0);
            assert!(
                mslabs >= 2,
                "mslab {suffix}: expected minimizer_multislab slabs >= 2, got {mslabs}\nstderr:\n{}",
                String::from_utf8_lossy(&r_mslab.stderr)
            );

            let r_exact = run_mode("exact", "2G", &out_exact);
            assert_success(&r_exact, &format!("exact {suffix}"));
            let prof_exact = parse_profile_lines(&String::from_utf8_lossy(&r_exact.stderr));
            assert!(
                used_exact_stream(&prof_exact),
                "exact {suffix}: expected exact stream"
            );

            assert_frags_sha256_identical(
                &out_auto.join("q_hf-r_hf.frags"),
                &out_exact.join("q_hf-r_hf.frags"),
                &format!("k32 HF-repeat auto vs exact ({suffix})"),
            );
            assert_frags_sha256_identical(
                &out_mslab.join("q_hf-r_hf.frags"),
                &out_exact.join("q_hf-r_hf.frags"),
                &format!("k32 HF-repeat multi-slab vs exact ({suffix})"),
            );
            let parsed = parse_frags_file(&out_exact.join("q_hf-r_hf.frags")).fragments;
            let n_ovf = parsed
                .iter()
                .filter(|f| {
                    f.strand == 'f'
                        && f.seq_x == 0
                        && f.seq_y == 0
                        && f.x_start <= 564
                        && f.x_end >= 595
                })
                .count();
            let n_rep20 = parsed
                .iter()
                .filter(|f| {
                    f.strand == 'f'
                        && f.seq_x == 1
                        && f.seq_y == 0
                        && f.x_start <= q_rep20.1
                        && f.x_end >= q_rep20.0
                })
                .count();
            let n_rep21 = parsed
                .iter()
                .filter(|f| {
                    f.strand == 'f'
                        && f.seq_x == 1
                        && f.seq_y == 0
                        && f.x_start <= q_rep21.1
                        && f.x_end >= q_rep21.0
                })
                .count();
            let n_low = parsed
                .iter()
                .filter(|f| f.strand == 'f' && f.seq_x == 0 && f.seq_y == 1)
                .count();
            let n_rev = parsed
                .iter()
                .filter(|f| f.strand == 'r' && f.seq_x == 1 && f.seq_y == 2)
                .count();

            assert_eq!(
                n_ovf, 1,
                "{suffix}: isolated OverflowKmerCsr seed ovf_seed must recover exactly 1 HSP"
            );
            assert_eq!(
                n_rep20, 20,
                "{suffix}: 110-bp rep20 (count==20 <= fl=20) must emit exactly 20 HSPs"
            );
            assert_eq!(
                n_rep21, 0,
                "{suffix}: 110-bp rep21 (count==21 > fl=20) must emit 0 HSPs"
            );
            assert_eq!(
                n_low,
                if no_sm { 1 } else { 0 },
                "{suffix}: lowercase hsp_low count mismatch"
            );
            assert_eq!(
                n_rev,
                if fwd_only { 0 } else { 1 },
                "{suffix}: reverse hsp_rev count mismatch"
            );
            assert_eq!(
                parsed.len(),
                n_ovf + n_rep20 + n_rep21 + n_low + n_rev,
                "{suffix}: unexpected stray k=32 fragments: {parsed:?}"
            );
            if fwd_only {
                assert!(parsed.iter().all(|f| f.strand == 'f'));
            }
        }
    }
}

// ============================================================================
// TIER 4 — Real-World Application Scenarios (4 Tests, Graceful Skip If Absent)
// ============================================================================

#[test]
fn tier4_w4_real_chimp_gorilla_w12s18_l50_and_l750_fl20_fl100() {
    let root = repo_root();
    let chimp_src = root.join("chimp_chr21.fa");
    let gorilla_src = root.join("gorilla_chr21.fa");
    if !chimp_src.exists() || !gorilla_src.exists() {
        eprintln!(
            "SKIPPED tier4_w4_real_chimp_gorilla_w12s18_l50_and_l750_fl20_fl100: real FASTAs absent"
        );
        return;
    }

    let tmp = tempfile::tempdir().unwrap();

    // Workload A1: chimp[25M..26M] x gorilla[29.65M..30.7M], w12s18 -l 50 -s 50 --freq-limit 20
    let c1m = tmp.path().join("chimp_1m.fa");
    let g1m = tmp.path().join("gorilla_1m.fa");
    assert_eq!(
        slice_real_fasta_to_temp(&chimp_src, &c1m, "chimp_1m", 25_000_000, 26_000_000),
        1_000_000
    );
    assert_eq!(
        slice_real_fasta_to_temp(&gorilla_src, &g1m, "gorilla_1m", 29_650_000, 30_700_000),
        1_050_000
    );

    let out_l50 = tmp.path().join("l50_fl20");
    let out_l50_fwd = tmp.path().join("l50_fl20_fwd");
    let r_l50 = run_gecko_with_env(
        &[
            "compare",
            c1m.to_str().unwrap(),
            g1m.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "-l",
            "50",
            "-s",
            "50",
            "--freq-limit",
            "20",
            "-f",
            "frags,mat",
            "-o",
            out_l50.to_str().unwrap(),
        ],
        &[("GECKO_PROFILE", Some("1"))],
    );
    assert_success(&r_l50, "chimp x gorilla w12s18 -l 50 -s 50 fl=20");
    let ff_l50 = parse_frags_file(&out_l50.join("chimp_1m-gorilla_1m.frags"));
    assert!(
        ff_l50.fragments.len() >= 100,
        "expected >= 100 primate HSPs on 1M x 1.05M w12s18 -l 50, got {}",
        ff_l50.fragments.len()
    );
    assert_canonical_frag_order(&ff_l50.fragments, "chimp x gorilla l50");
    for f in &ff_l50.fragments {
        assert!(f.length > 50 && f.similarity > 50.0);
    }
    let mat_l50 = parse_mat_file(&out_l50.join("chimp_1m-gorilla_1m.frags.MAT"));
    assert_mat_covers_frags(&mat_l50, &ff_l50.fragments);

    // --forward-only exact forward subset invariant
    assert_success(
        &run_gecko(&[
            "compare",
            c1m.to_str().unwrap(),
            g1m.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "-l",
            "50",
            "-s",
            "50",
            "--freq-limit",
            "20",
            "--forward-only",
            "-f",
            "frags",
            "-o",
            out_l50_fwd.to_str().unwrap(),
        ]),
        "chimp x gorilla l50 --forward-only",
    );
    let fwd_l50 = parse_frags_file(&out_l50_fwd.join("chimp_1m-gorilla_1m.frags")).fragments;
    let exp_fwd: Vec<ParsedFrag> = ff_l50
        .fragments
        .iter()
        .filter(|f| f.strand == 'f')
        .cloned()
        .collect();
    assert_eq!(fwd_l50, exp_fwd, "l50 --forward-only must equal exact forward subset");

    // Workload A2: chimp[25M..25.5M] x gorilla[29.65M..30.2M], --no-soft-mask w12s18 -l 750 -s 75
    // at fl=20 vs fl=100 -> genuinely stresses repeat density (kept_entries & raw_hits strictly grow!).
    let c500 = tmp.path().join("chimp_500k.fa");
    let g550 = tmp.path().join("gorilla_550k.fa");
    assert_eq!(
        slice_real_fasta_to_temp(&chimp_src, &c500, "c500", 25_000_000, 25_500_000),
        500_000
    );
    assert_eq!(
        slice_real_fasta_to_temp(&gorilla_src, &g550, "g550", 29_650_000, 30_200_000),
        550_000
    );

    let mut kept_by_fl = Vec::new();
    let mut hits_by_fl = Vec::new();
    for fl in [20u64, 100u64] {
        let out_dir = tmp.path().join(format!("l750_fl{fl}"));
        let fl_s = fl.to_string();
        let res = run_gecko_with_env(
            &[
                "compare",
                c500.to_str().unwrap(),
                g550.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--no-soft-mask",
                "-l",
                "750",
                "-s",
                "75",
                "--freq-limit",
                &fl_s,
                "-f",
                "frags,mat",
                "-o",
                out_dir.to_str().unwrap(),
            ],
            &[("GECKO_PROFILE", Some("1"))],
        );
        assert_success(&res, &format!("chimp x gorilla l750 fl={fl}"));
        let stderr = String::from_utf8_lossy(&res.stderr);
        let prof = parse_profile_lines(&stderr);
        let kept = sum_u64_key(&prof, "stream_query", "kept_entries").unwrap_or(0);
        let raw_hits = sum_u64_key(&prof, "stream_query", "raw_hits").unwrap_or(0);
        kept_by_fl.push(kept);
        hits_by_fl.push(raw_hits);

        let ff = parse_frags_file(&out_dir.join("chimp_500k-gorilla_550k.frags"));
        assert!(
            ff.fragments.len() >= 50,
            "l750 fl={fl}: expected >= 50 long primate HSPs, got {}",
            ff.fragments.len()
        );
        for f in &ff.fragments {
            assert!(f.length > 750 && f.similarity > 75.0);
        }
        let mat = parse_mat_file(&out_dir.join("chimp_500k-gorilla_550k.frags.MAT"));
        assert_mat_covers_frags(&mat, &ff.fragments);
    }
    assert!(
        kept_by_fl[1] > kept_by_fl[0],
        "expected kept_entries(fl=100)={} > kept_entries(fl=20)={}",
        kept_by_fl[1],
        kept_by_fl[0]
    );
    assert!(
        hits_by_fl[1] > hits_by_fl[0],
        "expected raw_hits(fl=100)={} > raw_hits(fl=20)={}",
        hits_by_fl[1],
        hits_by_fl[0]
    );
}

#[test]
fn tier4_w4_real_chimp_gorilla_w12s18_direct_csr_multislab_sha256_parity() {
    let root = repo_root();
    let chimp_src = root.join("chimp_chr21.fa");
    let gorilla_src = root.join("gorilla_chr21.fa");
    if !chimp_src.exists() || !gorilla_src.exists() {
        eprintln!(
            "SKIPPED tier4_w4_real_chimp_gorilla_w12s18_direct_csr_multislab_sha256_parity: real FASTAs absent"
        );
        return;
    }

    let tmp = tempfile::tempdir().unwrap();
    // chimp[25M..25.04M] (40 Kb) x gorilla[22M..30.5M] (8.50 Mb >= 8.39 Mb -> guaranteed DirectCsr
    // post-W4-M1; ~4.21M > 4.00M valid soft-masked k-mers -> guaranteed index_multislab slabs >= 2
    // at --memory 16M!).
    let c40 = tmp.path().join("chimp_40k.fa");
    let g8m5 = tmp.path().join("gorilla_8m5.fa");
    assert_eq!(
        slice_real_fasta_to_temp(&chimp_src, &c40, "c40", 25_000_000, 25_040_000),
        40_000
    );
    assert_eq!(
        slice_real_fasta_to_temp(&gorilla_src, &g8m5, "g8m5", 22_000_000, 30_500_000),
        8_500_000
    );

    // Sub-test 1: T=0, w12s18 -l 750 -s 75 --freq-limit 20 (--memory 2G vs --memory 16M)
    // Sub-test 2: T=1 Regime C, w12s18 --transitions 1 +4/-1/-5 -l 60 -s 55 --freq-limit 20 (--memory 2G vs --memory 16M)
    let configs: &[(&str, &[&str])] = &[
        (
            "t0_l750",
            &[
                "--spaced-seed",
                "w12s18",
                "--transitions",
                "0",
                "-l",
                "750",
                "-s",
                "75",
                "--freq-limit",
                "20",
            ],
        ),
        (
            "t1_regime_c",
            &[
                "--spaced-seed",
                "w12s18",
                "--transitions",
                "1",
                "--match-score",
                "4",
                "--transition-penalty",
                "1",
                "--mismatch-penalty",
                "5",
                "-l",
                "60",
                "-s",
                "55",
                "--freq-limit",
                "20",
            ],
        ),
    ];

    for &(label, extra) in configs {
        let out_1 = tmp.path().join(format!("{label}_1slab"));
        let out_m = tmp.path().join(format!("{label}_mslab"));

        let run_cfg = |mem: &str, out_dir: &Path| -> Output {
            let mut args = vec![
                "compare",
                c40.to_str().unwrap(),
                g8m5.to_str().unwrap(),
                "--backend",
                "cpu",
                "--memory",
                mem,
                "-f",
                "frags",
                "-o",
                out_dir.to_str().unwrap(),
            ];
            args.extend_from_slice(extra);
            run_gecko_with_env(&args, &[("GECKO_PROFILE", Some("1"))])
        };

        let r1 = run_cfg("2G", &out_1);
        assert_success(&r1, &format!("{label} 1-slab"));
        let prof_1 = parse_profile_lines(&String::from_utf8_lossy(&r1.stderr));
        assert_eq!(
            first_u64_key(&prof_1, "index_build", "slabs"),
            Some(1),
            "{label}: --memory 2G must run 1 slab"
        );
        let kinds_1 = all_str_keys(&prof_1, "stream_query", "kind");
        assert!(
            !kinds_1.is_empty()
                && kinds_1
                    .iter()
                    .all(|&k| k == "DirectCsr" || k == "HashCsr"),
            "{label}: unexpected stream_query kind(s): {kinds_1:?}"
        );

        let rm = run_cfg("16M", &out_m);
        assert_success(&rm, &format!("{label} multi-slab"));
        let prof_m = parse_profile_lines(&String::from_utf8_lossy(&rm.stderr));
        let slabs = first_u64_key(&prof_m, "index_multislab", "slabs").unwrap_or(0);
        assert!(
            slabs >= 2,
            "{label}: --memory 16M on 8.50 Mb gorilla ref must trigger index_multislab slabs >= 2, got {slabs}\nstderr:\n{}",
            String::from_utf8_lossy(&rm.stderr)
        );
        let kinds_m = all_str_keys(&prof_m, "stream_query", "kind");
        assert!(
            kinds_m.len() >= 2 && kinds_m.iter().all(|&k| k == kinds_1[0]),
            "{label}: multi-slab kind(s) {kinds_m:?} must be consistent with single-slab {:?}",
            kinds_1[0]
        );

        assert_frags_sha256_identical(
            &out_1.join("chimp_40k-gorilla_8m5.frags"),
            &out_m.join("chimp_40k-gorilla_8m5.frags"),
            &format!("{label}: 1-slab vs multi-slab SHA-256 parity on 8.50 Mb ref"),
        );
        let ff = parse_frags_file(&out_1.join("chimp_40k-gorilla_8m5.frags"));
        assert!(
            !ff.fragments.is_empty(),
            "{label}: expected non-empty primate synteny HSPs"
        );
    }
}

#[test]
fn tier4_w4_real_k32_no_soft_mask_auto_vs_exact_sha256_parity() {
    let root = repo_root();
    let chimp_src = root.join("chimp_chr21.fa");
    let gorilla_src = root.join("gorilla_chr21.fa");
    let mouse_src = root.join("mouse_chr16.fa");
    if !chimp_src.exists() || !gorilla_src.exists() || !mouse_src.exists() {
        eprintln!(
            "SKIPPED tier4_w4_real_k32_no_soft_mask_auto_vs_exact_sha256_parity: real FASTAs absent"
        );
        return;
    }

    let tmp = tempfile::tempdir().unwrap();

    // Pair 1: chimp[25M..27M] (2.0 Mb) x gorilla[29.65M..31.75M] (2.1 Mb)
    let cg_q = tmp.path().join("cg_q.fa");
    let cg_r = tmp.path().join("cg_r.fa");
    assert_eq!(
        slice_real_fasta_to_temp(&chimp_src, &cg_q, "cg_q", 25_000_000, 27_000_000),
        2_000_000
    );
    assert_eq!(
        slice_real_fasta_to_temp(&gorilla_src, &cg_r, "cg_r", 29_650_000, 31_750_000),
        2_100_000
    );

    // Pair 2: chimp[19.4M..20.6M] (1.2 Mb, 0% N) x mouse[90.95M..92.05M] (1.1 Mb, 0% N)
    let cm_q = tmp.path().join("cm_q.fa");
    let cm_r = tmp.path().join("cm_r.fa");
    assert_eq!(
        slice_real_fasta_to_temp(&chimp_src, &cm_q, "cm_q", 19_400_000, 20_600_000),
        1_200_000
    );
    assert_eq!(
        slice_real_fasta_to_temp(&mouse_src, &cm_r, "cm_r", 90_950_000, 92_050_000),
        1_100_000
    );

    for &(label, q_p, r_p, stem, min_frags) in &[
        ("chimp_gorilla_2m", &cg_q, &cg_r, "cg_q-cg_r.frags", 100usize),
        ("chimp_mouse_1m2", &cm_q, &cm_r, "cm_q-cm_r.frags", 1usize),
    ] {
        let out_auto = tmp.path().join(format!("{label}_auto"));
        let out_mslab = tmp.path().join(format!("{label}_mslab"));
        let out_exact = tmp.path().join(format!("{label}_exact"));

        let run_k32 = |seeding: &str, mem: &str, out_dir: &Path| -> Output {
            run_gecko_with_env(
                &[
                    "compare",
                    q_p.to_str().unwrap(),
                    r_p.to_str().unwrap(),
                    "--backend",
                    "cpu",
                    "-k",
                    "32",
                    "-l",
                    "1000",
                    "-s",
                    "75",
                    "--freq-limit",
                    "20",
                    "--no-soft-mask",
                    "--seeding",
                    seeding,
                    "--memory",
                    mem,
                    "-f",
                    "frags",
                    "-o",
                    out_dir.to_str().unwrap(),
                ],
                &[("GECKO_PROFILE", Some("1"))],
            )
        };

        let r_auto = run_k32("auto", "2G", &out_auto);
        assert_success(&r_auto, &format!("{label} auto 2G"));
        let prof_auto = parse_profile_lines(&String::from_utf8_lossy(&r_auto.stderr));
        assert!(used_minimizer(&prof_auto), "{label}: auto must use minimizer");

        let r_mslab = run_k32("auto", "2M", &out_mslab);
        assert_success(&r_mslab, &format!("{label} auto 2M multi-slab"));
        let prof_mslab = parse_profile_lines(&String::from_utf8_lossy(&r_mslab.stderr));
        let mslabs = first_u64_key(&prof_mslab, "minimizer_multislab", "slabs").unwrap_or(0);
        assert!(
            mslabs >= 2,
            "{label}: --memory 2M must trigger minimizer_multislab slabs >= 2, got {mslabs}\nstderr:\n{}",
            String::from_utf8_lossy(&r_mslab.stderr)
        );

        let r_exact = run_k32("exact", "2G", &out_exact);
        assert_success(&r_exact, &format!("{label} exact 2G"));
        let prof_exact = parse_profile_lines(&String::from_utf8_lossy(&r_exact.stderr));
        assert!(used_exact_stream(&prof_exact), "{label}: exact must use exact stream");

        assert_frags_sha256_identical(
            &out_auto.join(stem),
            &out_exact.join(stem),
            &format!("{label}: k=32 --no-soft-mask auto vs exact"),
        );
        assert_frags_sha256_identical(
            &out_mslab.join(stem),
            &out_exact.join(stem),
            &format!("{label}: k=32 --no-soft-mask multi-slab vs exact"),
        );

        let ff = parse_frags_file(&out_exact.join(stem));
        assert!(
            ff.fragments.len() >= min_frags,
            "{label}: expected >= {min_frags} fragments, got {}",
            ff.fragments.len()
        );
        assert_canonical_frag_order(&ff.fragments, label);
    }
}

#[test]
fn tier4_w4_real_regime_c_5mb_transitions_weighted_scoring_and_multislab() {
    let root = repo_root();
    let chimp_src = root.join("chimp_chr21.fa");
    let mouse_src = root.join("mouse_chr16.fa");
    if !chimp_src.exists() || !mouse_src.exists() {
        eprintln!(
            "SKIPPED tier4_w4_real_regime_c_5mb_transitions_weighted_scoring_and_multislab: real FASTAs absent"
        );
        return;
    }

    let tmp = tempfile::tempdir().unwrap();
    // Debug runs fast 300 Kb x 300 Kb (0% N, ~2s even on unoptimized baseline);
    // --release runs FULL 5.0 Mb x 5.0 Mb chimp[19.4M..24.4M] x mouse[89.0M..94.0M] (0% N on mouse)!
    let (q_start, q_end, r_start, r_end) = if cfg!(debug_assertions) {
        (19_900_000usize, 20_200_000usize, 91_350_000usize, 91_650_000usize)
    } else {
        (19_400_000usize, 24_400_000usize, 89_000_000usize, 94_000_000usize)
    };

    let q_p = tmp.path().join("chimp_rc.fa");
    let r_p = tmp.path().join("mouse_rc.fa");
    assert_eq!(
        slice_real_fasta_to_temp(&chimp_src, &q_p, "chimp_rc", q_start, q_end),
        q_end - q_start
    );
    assert_eq!(
        slice_real_fasta_to_temp(&mouse_src, &r_p, "mouse_rc", r_start, r_end),
        r_end - r_start
    );

    // 1. Regime C: w12s18 --transitions 1 --match-score 4 --transition-penalty 1 --mismatch-penalty 5 -l 60 -s 55 --freq-limit 20
    let out_rc = tmp.path().join("regime_c");
    let res_rc = run_gecko_with_env(
        &[
            "compare",
            q_p.to_str().unwrap(),
            r_p.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--transitions",
            "1",
            "--match-score",
            "4",
            "--transition-penalty",
            "1",
            "--mismatch-penalty",
            "5",
            "-l",
            "60",
            "-s",
            "55",
            "--freq-limit",
            "20",
            "-f",
            "frags,mat",
            "-o",
            out_rc.to_str().unwrap(),
        ],
        &[("GECKO_PROFILE", Some("1"))],
    );
    assert_success(&res_rc, "Regime C chimp x mouse");
    let ff_rc = parse_frags_file(&out_rc.join("chimp_rc-mouse_rc.frags"));
    assert!(
        ff_rc.fragments.len() >= 50,
        "Regime C must find >= 50 divergent mammalian HSPs, got {}",
        ff_rc.fragments.len()
    );
    assert_canonical_frag_order(&ff_rc.fragments, "Regime C chimp x mouse");
    for f in &ff_rc.fragments {
        assert!(
            f.length > 60 && f.similarity > 55.0,
            "Regime C fragment violated threshold: {f:?}"
        );
    }
    let mat_rc = parse_mat_file(&out_rc.join("chimp_rc-mouse_rc.frags.MAT"));
    assert_mat_covers_frags(&mat_rc, &ff_rc.fragments);

    // 2. Compare against T=0 + default +4/-4 on the exact same window: Regime C MUST find strictly more HSPs!
    let out_t0 = tmp.path().join("t0_default");
    assert_success(
        &run_gecko(&[
            "compare",
            q_p.to_str().unwrap(),
            r_p.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--transitions",
            "0",
            "-l",
            "60",
            "-s",
            "55",
            "--freq-limit",
            "20",
            "-f",
            "frags",
            "-o",
            out_t0.to_str().unwrap(),
        ]),
        "T=0 +4/-4 baseline comparison",
    );
    let ff_t0 = parse_frags_file(&out_t0.join("chimp_rc-mouse_rc.frags"));
    assert!(
        ff_rc.fragments.len() > ff_t0.fragments.len(),
        "Regime C (T=1, +4/-1/-5: {} HSPs) must find strictly more divergent HSPs than T=0 +4/-4 ({} HSPs)",
        ff_rc.fragments.len(),
        ff_t0.fragments.len()
    );

    // 3. --forward-only exact forward subset invariant on Regime C
    let out_fwd = tmp.path().join("regime_c_fwd");
    assert_success(
        &run_gecko(&[
            "compare",
            q_p.to_str().unwrap(),
            r_p.to_str().unwrap(),
            "--backend",
            "cpu",
            "--spaced-seed",
            "w12s18",
            "--transitions",
            "1",
            "--match-score",
            "4",
            "--transition-penalty",
            "1",
            "--mismatch-penalty",
            "5",
            "-l",
            "60",
            "-s",
            "55",
            "--freq-limit",
            "20",
            "--forward-only",
            "-f",
            "frags",
            "-o",
            out_fwd.to_str().unwrap(),
        ]),
        "Regime C --forward-only",
    );
    let fwd_frags = parse_frags_file(&out_fwd.join("chimp_rc-mouse_rc.frags")).fragments;
    let expected_fwd: Vec<ParsedFrag> = ff_rc
        .fragments
        .iter()
        .filter(|f| f.strand == 'f')
        .cloned()
        .collect();
    assert_eq!(
        fwd_frags, expected_fwd,
        "Regime C --forward-only must equal exact forward subset"
    );

    // 4. In --release: verify --no-soft-mask single-slab (--memory 2G) vs multi-slab (--memory 16M)
    //    SHA-256 parity on the FULL 5.0 Mb 0%-N mouse reference (5.0M > 4.0M valid k-mers -> slabs >= 2!).
    if !cfg!(debug_assertions) {
        let q_sub = tmp.path().join("chimp_300k_sub.fa");
        assert_eq!(
            slice_real_fasta_to_temp(&chimp_src, &q_sub, "chimp_300k", 19_900_000, 20_200_000),
            300_000
        );
        let out_1 = tmp.path().join("rel_5mb_1slab");
        let out_m = tmp.path().join("rel_5mb_mslab");

        let r1 = run_gecko_with_env(
            &[
                "compare",
                q_sub.to_str().unwrap(),
                r_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                "1",
                "--match-score",
                "4",
                "--transition-penalty",
                "1",
                "--mismatch-penalty",
                "5",
                "--no-soft-mask",
                "-l",
                "60",
                "-s",
                "55",
                "--freq-limit",
                "20",
                "--memory",
                "2G",
                "-f",
                "frags",
                "-o",
                out_1.to_str().unwrap(),
            ],
            &[("GECKO_PROFILE", Some("1"))],
        );
        assert_success(&r1, "release 5 Mb --no-soft-mask 1-slab");
        let prof_1 = parse_profile_lines(&String::from_utf8_lossy(&r1.stderr));
        assert_eq!(
            first_u64_key(&prof_1, "index_build", "slabs"),
            Some(1),
            "release 5 Mb --memory 2G must run 1 slab"
        );

        let rm = run_gecko_with_env(
            &[
                "compare",
                q_sub.to_str().unwrap(),
                r_p.to_str().unwrap(),
                "--backend",
                "cpu",
                "--spaced-seed",
                "w12s18",
                "--transitions",
                "1",
                "--match-score",
                "4",
                "--transition-penalty",
                "1",
                "--mismatch-penalty",
                "5",
                "--no-soft-mask",
                "-l",
                "60",
                "-s",
                "55",
                "--freq-limit",
                "20",
                "--memory",
                "16M",
                "-f",
                "frags",
                "-o",
                out_m.to_str().unwrap(),
            ],
            &[("GECKO_PROFILE", Some("1"))],
        );
        assert_success(&rm, "release 5 Mb --no-soft-mask multi-slab");
        let prof_m = parse_profile_lines(&String::from_utf8_lossy(&rm.stderr));
        let slabs = first_u64_key(&prof_m, "index_multislab", "slabs").unwrap_or(0);
        assert!(
            slabs >= 2,
            "release 5 Mb --no-soft-mask --memory 16M must trigger index_multislab slabs >= 2, got {slabs}\nstderr:\n{}",
            String::from_utf8_lossy(&rm.stderr)
        );
        assert_frags_sha256_identical(
            &out_1.join("chimp_300k_sub-mouse_rc.frags"),
            &out_m.join("chimp_300k_sub-mouse_rc.frags"),
            "release 5 Mb --no-soft-mask Regime C 1-slab vs multi-slab",
        );
        let parsed = parse_frags_file(&out_1.join("chimp_300k_sub-mouse_rc.frags")).fragments;
        assert!(
            !parsed.is_empty(),
            "release 5 Mb --no-soft-mask Regime C expected non-empty fragments"
        );
    }
}
