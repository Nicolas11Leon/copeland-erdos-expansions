"""ceexp.operators — Positional, arithmetic, combinatorial, and modular operators."""

from __future__ import annotations

from ceexp.operators.arithmetic import (
    engel_dual_digits,
    engel_dual_fraction,
    rad,
    rad_sequence,
    rad_sequence_buffer,
    radical_embed_digits,
    staircase_digits,
)
from ceexp.operators.combinators import (
    cross_pad,
    diag_add,
    diag_mul,
    diag_rad,
    hex_combine,
    interleave,
)
from ceexp.operators.modular import (
    extinction_mask,
    iter_modular_residue,
    mobius_teichmuller_antiseq,
    modular_power_residue,
    normalized_residue_fraction,
)
from ceexp.operators.positional import (
    concat_digits,
    format_in_base,
    pad_const,
    pad_func,
    pad_linear,
)

__all__ = [
    "concat_digits",
    "cross_pad",
    "diag_add",
    "diag_mul",
    "diag_rad",
    "engel_dual_digits",
    "engel_dual_fraction",
    "extinction_mask",
    "format_in_base",
    "hex_combine",
    "interleave",
    "iter_modular_residue",
    "mobius_teichmuller_antiseq",
    "modular_power_residue",
    "normalized_residue_fraction",
    "pad_const",
    "pad_func",
    "pad_linear",
    "rad",
    "rad_sequence",
    "rad_sequence_buffer",
    "radical_embed_digits",
    "staircase_digits",
]
