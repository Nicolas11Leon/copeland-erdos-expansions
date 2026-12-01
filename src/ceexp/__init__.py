"""ceexp: expansions, block-wise unit-fraction series and residues of the Copeland-Erdos constant."""
from importlib.metadata import PackageNotFoundError, version as _pkg_version

from .constant import (concatenation_digits, copeland_erdos_digits, cumulative_digit_counts,
                       digits_in_base, first_primes, int_from_digits, int_to_digits, primes_up_to)
from .expansions import (certified, certified_interval, continued_fraction, engel,
                         greedy_egyptian, luroth, pierce)
from .residue import (legendre, multiplicative_order, residues, rounding_identity_holds,
                      ten_is_square_mod)
from .series import (BLOCK_RULES, CARRY_MODES, blocks, blockwise_series, nico_leon_series,
                     prime_blockwise_series)

try:
    __version__ = _pkg_version("ceexp")
except PackageNotFoundError:  # pragma: no cover - editable / uninstalled checkout
    __version__ = "0.3.6"
