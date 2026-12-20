"""Zero-copy Python/NumPy/Arrow bindings for GECKO 2.

Provides:
- ``PreparedReference``: persistent single- or multi-genome index supporting zero-FASTA
  batch locus queries and parallel Evo-AlphaGenome 1D/2D evolutionary co-synteny tensors.
- ``compare_and_chain``: in-memory pairwise HSP detection, collinear CSB chaining,
  structural variant breakpoint calling (with clamped 1 Mb AlphaGenome windows), and
  piecewise ``CoordinateWarper`` objects for 1D/2D track warping.
- ``to_arrow_table``: zero-copy PyArrow Table conversion over columnar NumPy hit buffers.
"""

from __future__ import annotations

from typing import Any, Mapping

from ._gecko_py import (
    CoordinateWarper,
    PreparedReference,
    available_backends,
    compare_and_chain,
    cuda_available,
    cuda_device_info,
    py_compute_diamond_insulation as compute_diamond_insulation,
    py_summarize_contact_rupture as summarize_contact_rupture,
    wgpu_available,
    wgpu_device_info,
)

__all__ = [
    "CoordinateWarper",
    "PreparedReference",
    "available_backends",
    "compare_and_chain",
    "compute_diamond_insulation",
    "cuda_available",
    "cuda_device_info",
    "summarize_contact_rupture",
    "to_arrow_table",
    "wgpu_available",
    "wgpu_device_info",
]

_FRAGMENT_ARRAY_KEYS = (
    "locus_idx",
    "species_idx",
    "seq_x",
    "seq_y",
    "q_start",
    "q_end",
    "t_start",
    "t_end",
    "strand",
    "length",
    "ident",
    "score",
    "similarity",
    "block",
)


def to_arrow_table(batch_or_fragments: Mapping[str, Any]):
    """Wrap columnar NumPy arrays returned by ``PreparedReference.query_batch`` or
    ``compare_and_chain(... )['fragments']`` into a zero-copy ``pyarrow.Table``.
    """
    import pyarrow as pa

    cols = {
        k: pa.array(batch_or_fragments[k])
        for k in _FRAGMENT_ARRAY_KEYS
        if k in batch_or_fragments
    }
    return pa.table(cols)
