"""Shared helpers for the validation scripts (not part of the package)."""

from __future__ import annotations

import json
import platform
import sys
import time
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))

import flint  # noqa: E402

import hydroff  # noqa: E402

RESULTS = HERE / "results" / f"v{hydroff.__version__}"
RESULTS.mkdir(parents=True, exist_ok=True)


def mid(x) -> Fraction:
    m, e = x.mid().man_exp()
    return Fraction(int(m)) * Fraction(2) ** int(e)


def _windows_peak_bytes() -> int:
    """Peak working set of this process, from GetProcessMemoryInfo."""
    import ctypes
    from ctypes import wintypes

    class Counters(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD),
                    ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t)]

    kernel32, psapi = ctypes.WinDLL("kernel32"), ctypes.WinDLL("psapi")
    kernel32.GetCurrentProcess.restype = wintypes.HANDLE
    psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
    counters = Counters()
    counters.cb = ctypes.sizeof(Counters)
    psapi.GetProcessMemoryInfo(kernel32.GetCurrentProcess(), ctypes.byref(counters), counters.cb)
    return counters.PeakWorkingSetSize


def peak_rss_mib() -> float:
    """Peak resident memory of this process in MiB, on Linux, macOS and Windows.

    getrusage reports ru_maxrss in KiB on Linux and in bytes on macOS; Windows has no resource
    module, so its peak working set is used instead.
    """
    if sys.platform == "win32":
        return _windows_peak_bytes() / 2**20
    import resource
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / 2**20 if sys.platform == "darwin" else peak / 1024


PEAK_MEMORY_METHOD = ("GetProcessMemoryInfo PeakWorkingSetSize" if sys.platform == "win32"
                      else "resource.getrusage(RUSAGE_SELF).ru_maxrss")


def environment() -> dict:
    return {
        "hydroff_version": hydroff.__version__,
        "python_flint_version": flint.__version__,
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "flint_threads": flint.ctx.threads,
        "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "peak_memory_method": PEAK_MEMORY_METHOD,
    }


def write(name: str, payload: dict) -> Path:
    path = RESULTS / name
    path.write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")
    return path


class Timer:
    def __enter__(self):
        self.wall, self.cpu = time.perf_counter(), time.process_time()
        return self

    def __exit__(self, *exc):
        self.wall = time.perf_counter() - self.wall
        self.cpu = time.process_time() - self.cpu
