"""The resident set of a benchmark process, in KiB (#427).

``VmHWM`` (the peak) and ``VmRSS`` (the current set) of ``/proc/self/status`` on Linux. A
process image started by ``exec`` gets them afresh, while ``ru_maxrss`` of ``getrusage``
keeps the high-water mark of the image before the ``exec``: a child that ``subprocess``
starts from a parent holding 300 MiB reads about 300 MiB there even when it never holds
more than 10 MiB (measured on Linux 7.0 with Python 3.12: 318,916 KiB against a ``VmHWM``
of 10,500 KiB). Without ``/proc`` (macOS) the peak falls back to ``ru_maxrss``, converted
from bytes, and the current set is ``None``; without ``resource`` either (Windows) both are
``None``.

``SOURCE`` is the code of the three functions, for the children that the benchmarks start
with ``python -c``, which cannot import this module.
"""

from __future__ import annotations

import inspect


def _proc_status_kib(field: str) -> int | None:
    try:
        with open("/proc/self/status", encoding="ascii") as status:
            for line in status:
                if line.startswith(field + ":"):
                    return int(line.split()[1])
    except OSError:
        pass
    return None


def peak_rss_kib() -> int | None:
    """The peak resident set of this process in KiB, or ``None`` where it cannot be read."""
    peak = _proc_status_kib("VmHWM")
    if peak is not None:
        return peak
    try:
        import resource
        import sys
    except ImportError:
        return None
    maxrss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return maxrss // 1024 if sys.platform == "darwin" else maxrss


def rss_kib() -> int | None:
    """The current resident set of this process in KiB, or ``None`` where it cannot be read."""
    return _proc_status_kib("VmRSS")


SOURCE = "\n\n".join(inspect.getsource(f) for f in (_proc_status_kib, peak_rss_kib, rss_kib)) + "\n\n"
