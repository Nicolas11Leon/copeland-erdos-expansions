"""The share of the CPUs that other programs take while a benchmark runs (#517).

A comparison under protocol A5.2 lasts an hour or more, on a machine where a build or a
browser can start at any time. ``Guard`` runs it piece by piece (a configuration of
``ab_release.py`` in a round, a run of ``ab_telemetry.py``) and reads how much CPU time the
rest of the system took during each piece. One during which it took more than the limit is
discarded whole, and run again once the machine is calm. The decision never looks at the
times that the piece measured, so it favours no side.

The share is the CPU time of every process and interrupt (``/proc/stat``), minus that of
this process and of the children it has waited for, over the time of all the logical CPUs.
Linux only; without a limit, ``Guard`` runs each piece once and reads nothing.
"""

from __future__ import annotations

import argparse
import os
import statistics
import sys
import time
from collections.abc import Callable
from typing import Any, Optional, TypeVar

T = TypeVar("T")
STAT = "/proc/stat"


def busy_seconds() -> float:
    """CPU seconds that every process and interrupt has taken since the system started."""
    with open(STAT, encoding="ascii") as stat:
        # user, nice, system, idle, iowait, irq, softirq, steal
        ticks = [int(field) for field in stat.readline().split()[1:9]]
    return (sum(ticks) - ticks[3] - ticks[4]) / os.sysconf("SC_CLK_TCK")


def own_seconds() -> float:
    """CPU seconds of this process and of the children it has waited for."""
    t = os.times()
    return t.user + t.system + t.children_user + t.children_system


def _reading() -> tuple[float, float]:
    """The CPU seconds of the other programs so far, and the time."""
    return busy_seconds() - own_seconds(), time.monotonic()


class Guard:
    """Runs the pieces of a benchmark while other programs take at most ``limit`` of the
    CPUs (0.08 is 8 %). ``read`` and ``sleep`` are replaced by the tests."""

    def __init__(
        self,
        limit: Optional[float] = None,
        read: Callable[[], tuple[float, float]] = _reading,
        sleep: Callable[[float], None] = time.sleep,
        cpus: Optional[int] = None,
    ) -> None:
        self.limit = limit
        self.kept: list[float] = []
        self.discarded: list[float] = []
        self._read, self._sleep = read, sleep
        self._cpus = cpus or os.cpu_count() or 1
        self._calm = False  # checked before the first piece and after each discarded one

    def _share(self, start: tuple[float, float]) -> float:
        others, now = self._read()
        return max(0.0, others - start[0]) / (max(now - start[1], 1e-9) * self._cpus)

    def _wait(self, limit: float) -> None:
        """Returns after two readings in a row, of two seconds each, within the limit."""
        calm = 0
        while calm < 2:
            start = self._read()
            self._sleep(2.0)
            calm = calm + 1 if self._share(start) <= limit else 0
        self._calm = True

    def run(self, work: Callable[[], T], what: str) -> T:
        """The result of ``work()`` from a run that the other programs did not disturb."""
        if self.limit is None:
            return work()
        while True:
            if not self._calm:
                self._wait(self.limit)
            start = self._read()
            result = work()
            share = self._share(start)
            if share <= self.limit:
                self.kept.append(share)
                return result
            self.discarded.append(share)
            self._calm = False
            print(f"{what}: repeated, other programs took {share:.0%} of the CPUs", file=sys.stderr, flush=True)

    def summary(self) -> Optional[dict[str, Any]]:
        """What the report quotes: the limit, the pieces kept and discarded, and the share of
        the other programs over those kept."""
        if self.limit is None:
            return None
        return {
            "limit": self.limit,
            "kept": len(self.kept),
            "discarded": len(self.discarded),
            "median_share": statistics.median(self.kept) if self.kept else None,
            "highest_share": max(self.kept, default=None),
        }


def add_argument(parser: argparse.ArgumentParser, piece: str) -> None:
    """The option ``--max-foreign`` of a script whose pieces are ``piece``."""
    parser.add_argument(
        "--max-foreign",
        type=_limit,
        metavar="SHARE",
        help=f"repeat every {piece} in which other programs took more than this share of the CPUs, "
        "from 0 to 1 (Linux; default: keep them all)",
    )


def _limit(text: str) -> float:
    try:
        value = float(text)
    except ValueError:
        value = -1.0
    if not 0 < value <= 1:
        raise argparse.ArgumentTypeError(f"--max-foreign takes a share between 0 and 1, not {text!r}")
    if not os.path.exists(STAT):
        raise argparse.ArgumentTypeError(f"--max-foreign needs {STAT}")
    return value
