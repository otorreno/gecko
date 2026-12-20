"""End-to-end tests for gecko_py: zero-copy NumPy/Arrow hits, persistent multi-species
batch locus queries, CSB/SV classification, 1D/2D track warping, and Evo-AlphaGenome
co-synteny tensors.
"""

import numpy as np
import pyarrow as pa
import pytest

import gecko_py


def pseudo_dna(seed: int, length: int) -> bytes:
    rng = np.random.default_rng(seed)
    alphabet = np.frombuffer(b"ACGT", dtype=np.uint8)
    return alphabet[rng.integers(0, 4, size=length)].tobytes()


def revcomp(seq: bytes) -> bytes:
    table = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")
    return seq.translate(table)[::-1]


def test_compare_and_chain_inversion_and_track_warping():
    a = pseudo_dna(1, 3000)
    b = pseudo_dna(2, 7000)
    c = pseudo_dna(3, 3000)
    ref_seq = a + b + c
    qry_seq = a + revcomp(b) + c

    res = gecko_py.compare_and_chain(
        [("chr1_inv", qry_seq)],
        [("chr1", ref_seq)],
        word_length=16,
        min_length=200,
        min_similarity=85.0,
    )

    primaries = [blk for blk in res["blocks"] if blk["is_primary"]]
    assert len(primaries) == 3
    assert [blk["strand"] for blk in primaries] == ["+", "-", "+"]

    inv_events = [ev for ev in res["events"] if ev["kind"] == "inversion"]
    assert len(inv_events) == 2
    assert inv_events[0]["window_q_start"] == 0
    assert inv_events[0]["window_q_end"] == len(qry_seq)

    # Zero-copy Arrow conversion over columnar NumPy fragments.
    tbl = gecko_py.to_arrow_table(res["fragments"])
    assert isinstance(tbl, pa.Table)
    assert tbl.num_rows == len(res["fragments"]["q_start"])
    assert tbl.num_rows >= 3

    # 1D and 2D track warping across the inverted middle segment.
    warper = res["warpers"][0]
    n_bins = 13
    bin_size = 1000
    q_track = np.zeros(n_bins, dtype=np.float32)
    q_track[1] = 5.0
    q_track[3] = 12.0  # start of inverted B -> maps to end of B in ref (bin 9)
    w1d, m1d = warper.warp_1d_track(q_track, 0, bin_size, 0, 0, n_bins)
    assert int(m1d.sum()) == n_bins
    assert np.isclose(w1d[1], 5.0)
    assert np.isclose(w1d[9], 12.0)

    q_contact = np.zeros((n_bins, n_bins), dtype=np.float32)
    q_contact[1, 3] = 8.0
    q_contact[3, 1] = 8.0
    w2d, m2d, _ = warper.warp_2d_contact_map(q_contact, 0, bin_size, 0, 0, n_bins)
    assert np.isclose(w2d[1, 9], 8.0)
    assert m2d[1, 9] == 1

    ref_contact = np.zeros((n_bins, n_bins), dtype=np.float32)
    ref_contact[1, 3] = 8.0
    ref_contact[3, 1] = 8.0
    rupture = gecko_py.summarize_contact_rupture(ref_contact, w2d, m2d)
    assert np.isclose(rupture["lost_contact_mass"], 8.0)
    assert np.isclose(rupture["gained_contact_mass"], 8.0)


def test_prepared_reference_batch_and_co_synteny_tensors():
    a = pseudo_dna(10, 5000)
    b = pseudo_dna(20, 5000)
    c = pseudo_dna(30, 5000)
    d = pseudo_dna(40, 5000)
    human = a + b + c + d

    prep = gecko_py.PreparedReference.from_species_records(
        [
            ("chimp", "chr1", human, 0.2),
            ("mouse", "chr1", a + b, 1.0),
            ("mouse", "chr2", c + d, 1.0),
            ("dog", "chr1", a + b + revcomp(c + d), 1.0),
        ],
        word_length=16,
        min_length=200,
        min_similarity=80.0,
    )
    assert prep.num_species == 3
    assert prep.num_records == 4

    batch = prep.query_batch([("locus_grb", human), ("locus_a", a)])
    tbl = gecko_py.to_arrow_table(batch)
    assert tbl.num_rows > 0

    tensors = prep.co_synteny_tensors(
        [("locus_grb", human)],
        bin_size=2000,
        insulation_window_bins=2,
    )[0]
    cs = tensors["co_synteny"]
    bp_sep = tensors["breakpoint_separation"]
    insul = tensors["insulation_score"]

    assert cs.shape == (10, 10)
    assert cs.dtype == np.float32
    assert cs[1, 3] > 0.99
    assert bp_sep[1, 3] < 0.01
    assert cs[3, 6] < 0.15
    assert bp_sep[3, 6] > 0.85
    assert insul[5] < insul[2] and insul[5] < insul[7]
    assert prep.backend in ("cpu", "cuda", "wgpu")
    assert isinstance(prep.device_name, str) and len(prep.device_name) > 0


def test_backend_selection_and_introspection():
    backends = gecko_py.available_backends()
    assert "cpu" in backends
    assert isinstance(gecko_py.cuda_available(), bool)
    assert isinstance(gecko_py.wgpu_available(), bool)

    seq = pseudo_dna(99, 4000)
    prep_cpu = gecko_py.PreparedReference.from_species_records(
        [("sp1", "chr1", seq)],
        word_length=16,
        min_length=200,
        backend="cpu",
    )
    assert prep_cpu.backend == "cpu"
    assert "CPU" in prep_cpu.device_name

    res_cpu = gecko_py.compare_and_chain(
        [("q1", seq)],
        [("r1", seq)],
        word_length=16,
        min_length=200,
        backend="cpu",
    )
    assert res_cpu["backend"] == "cpu"
    assert len(res_cpu["blocks"]) >= 1

    with pytest.raises(ValueError, match="invalid backend"):
        gecko_py.PreparedReference.from_species_records(
            [("sp1", "chr1", seq)],
            backend="tpu_nonexistent",
        )

    if not gecko_py.cuda_available():
        with pytest.raises(RuntimeError):
            gecko_py.PreparedReference.from_species_records(
                [("sp1", "chr1", seq)],
                backend="cuda",
            )

