"""ceexp.analyzers — Certified seismograph, dynamics, Borwein, modular & pattern analyzers."""

from __future__ import annotations

from ceexp.analyzers.analytic import BorweinReport, analyze_borwein_staircase
from ceexp.analyzers.dynamics import (
    RootCarryStats,
    root_carry_locking_stats,
    sigma_delta_variance,
)
from ceexp.analyzers.modular_stats import (
    ModularThermometerReport,
    analyze_modular_thermometer,
)
from ceexp.analyzers.pattern_finder import PatternFindings, detect_patterns
from ceexp.analyzers.seismograph import (
    SeismographReport,
    analyze_digits_seismograph,
    detect_float64_engel_divergence,
)

__all__ = [
    "BorweinReport",
    "ModularThermometerReport",
    "PatternFindings",
    "RootCarryStats",
    "SeismographReport",
    "analyze_borwein_staircase",
    "analyze_digits_seismograph",
    "analyze_modular_thermometer",
    "detect_float64_engel_divergence",
    "detect_patterns",
    "root_carry_locking_stats",
    "sigma_delta_variance",
]
