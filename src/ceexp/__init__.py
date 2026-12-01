"""ceexp: expansions, block-wise unit-fraction series and residues of the Copeland-Erdos constant."""
from .constant import (concatenation_digits, copeland_erdos_digits, cumulative_digit_counts,
                       digits_in_base, first_primes, int_from_digits, int_to_digits, primes_up_to)
from .expansions import (certified, certified_interval, continued_fraction, engel,
                         greedy_egyptian, luroth, pierce)
from .residue import (legendre, multiplicative_order, residues, rounding_identity_holds,
                      ten_is_square_mod)
from .series import (BLOCK_RULES, CARRY_MODES, blocks, blockwise_series, nico_leon_series,
                     prime_blockwise_series)

__version__ = "0.5.0"

__all__ = [
    "BLOCK_RULES",
    "CARRY_MODES",
    "__version__",
    "blocks",
    "blockwise_series",
    "certified",
    "certified_interval",
    "concatenation_digits",
    "continued_fraction",
    "copeland_erdos_digits",
    "cumulative_digit_counts",
    "digits_in_base",
    "engel",
    "first_primes",
    "greedy_egyptian",
    "int_from_digits",
    "int_to_digits",
    "legendre",
    "luroth",
    "multiplicative_order",
    "nico_leon_series",
    "pierce",
    "prime_blockwise_series",
    "primes_up_to",
    "residues",
    "rounding_identity_holds",
    "ten_is_square_mod",
]
