"""Deprecated compatibility shim: canonical implementation lives in ``ceexp.experimental.modular_residues``.

All ``*_nicolian`` (and ``nicolian``) aliases in this module are deprecated since v1.6
and will be removed in v2.0. Import the non-eponymous canonical names from
``ceexp.experimental.modular_residues`` instead.
"""
from __future__ import annotations

from collections.abc import Callable
import functools
from typing import Any, ParamSpec, TypeVar
import warnings

from .experimental import modular_residues as _modular_residues
from .experimental.modular_residues import (
    DiscriminantBridgeResult,
    certify_legendre_constant,
    discriminant_bridge,
    hypercube_corner_rank,
    is_full_product_lattice,
    legendre_bitstream,
)

_P = ParamSpec("_P")
_R = TypeVar("_R")

_DEPRECATED_ALIASES: dict[str, str] = {
    "bivariate_nicolian": "bivariate_residue",
    "fractional_linear_nicolian": "fractional_linear_residue",
    "fractional_nicolian": "fractional_modular_residue",
    "half_nicolian": "half_modular_residue",
    "inverse_nicolian": "inverse_modular_residue",
    "iterated_inverse_nicolian": "iterated_inverse_residue",
    "kth_power_nicolian": "kth_power_modular_residue",
    "matrix_nicolian_gl2": "matrix_residue_gl2",
    "nicolian": "modular_residue_operator",
    "partial_nicolian": "partial_modular_residue",
    "power_nicolian": "power_residue",
}

_WRAPPER_CACHE: dict[str, Callable[..., Any]] = {}


def _deprecation_message(alias_name: str, target_name: str) -> str:
    return (
        f"ceexp.nicolian.{alias_name} is deprecated since v1.6 and will be removed in v2.0; "
        f"use ceexp.experimental.modular_residues.{target_name} instead."
    )


def _make_deprecated_wrapper(
    alias_name: str,
    target_name: str,
    target: Callable[_P, _R],
) -> Callable[_P, _R]:
    msg = _deprecation_message(alias_name, target_name)

    @functools.wraps(target)
    def _deprecated_alias(*args: _P.args, **kwargs: _P.kwargs) -> _R:
        warnings.warn(msg, DeprecationWarning, stacklevel=2)
        return target(*args, **kwargs)

    return _deprecated_alias


def __getattr__(name: str) -> Any:
    target_name = _DEPRECATED_ALIASES.get(name)
    if target_name is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    warnings.warn(
        _deprecation_message(name, target_name),
        DeprecationWarning,
        stacklevel=2,
    )
    wrapper = _WRAPPER_CACHE.get(name)
    if wrapper is None:
        target = getattr(_modular_residues, target_name)
        wrapper = _make_deprecated_wrapper(name, target_name, target)
        _WRAPPER_CACHE[name] = wrapper
    return wrapper


def __dir__() -> list[str]:
    return sorted([*__all__, *_DEPRECATED_ALIASES])


__all__ = [
    "DiscriminantBridgeResult",
    "certify_legendre_constant",
    "discriminant_bridge",
    "hypercube_corner_rank",
    "is_full_product_lattice",
    "legendre_bitstream",
]
