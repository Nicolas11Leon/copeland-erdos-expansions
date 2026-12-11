"""Optional Rust kernels for ``ceexp``.

``ceexp`` loads this package automatically when it is installed (see
``ceexp._backend``), so there is no need to import it directly. The public API,
the argument checks and the error messages live in ``ceexp``, whose pure-Python
code remains the reference implementation: every function here returns exactly
what its Python counterpart returns.
"""

from ._native import (
    CONTRACT_VERSION,
    __version__,
    champernowne_digits,
    concatenation_digits,
    copeland_erdos_digits,
    primes_up_to,
)

__all__ = [
    "CONTRACT_VERSION",
    "__version__",
    "champernowne_digits",
    "concatenation_digits",
    "copeland_erdos_digits",
    "primes_up_to",
]
