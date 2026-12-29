"""Limits on the memory and the CPU time of a process on Windows, for web/jobs.py. Other systems set them with
resource.setrlimit. Windows has job objects instead: a process that joins a job is held to the job's limits.

Each function makes a job of its own and puts the current process in it, so the limits hold until the process ends, and
for this process only. A process can be in several jobs since Windows 8, and then every limit holds.
See https://learn.microsoft.com/en-us/windows/win32/procthread/job-objects"""
from __future__ import annotations

import ctypes
import sys
from ctypes import wintypes

from legendrian_links import utils

LOG = utils.get_logger(__name__)

# Type checkers skip the rest of the file when they check for another system
assert sys.platform == 'win32', "job objects exist only on Windows"

# The exit codes of a process that Windows ended because it had used up its CPU time. Windows 11 gives
# STATUS_QUOTA_EXCEEDED; the documentation of job objects names ERROR_NOT_ENOUGH_QUOTA, the same error in another form
CPU_LIMIT_EXIT_CODES = (0xC0000044, 1816)

# From winnt.h
JOB_OBJECT_LIMIT_PROCESS_TIME = 0x2
JOB_OBJECT_LIMIT_PROCESS_MEMORY = 0x100
JOB_OBJECT_EXTENDED_LIMIT_INFORMATION = 9
# Windows counts CPU time in units of 100 nanoseconds
TICKS_PER_SECOND = 10_000_000


class BasicLimits(ctypes.Structure):
    """JOBOBJECT_BASIC_LIMIT_INFORMATION"""
    _fields_ = [
        ('PerProcessUserTimeLimit', wintypes.LARGE_INTEGER),
        ('PerJobUserTimeLimit', wintypes.LARGE_INTEGER),
        ('LimitFlags', wintypes.DWORD),
        ('MinimumWorkingSetSize', ctypes.c_size_t),
        ('MaximumWorkingSetSize', ctypes.c_size_t),
        ('ActiveProcessLimit', wintypes.DWORD),
        ('Affinity', ctypes.c_size_t),
        ('PriorityClass', wintypes.DWORD),
        ('SchedulingClass', wintypes.DWORD),
    ]


class ExtendedLimits(ctypes.Structure):
    """JOBOBJECT_EXTENDED_LIMIT_INFORMATION"""
    _fields_ = [
        ('BasicLimitInformation', BasicLimits),
        ('IoInfo', ctypes.c_ulonglong * 6),
        ('ProcessMemoryLimit', ctypes.c_size_t),
        ('JobMemoryLimit', ctypes.c_size_t),
        ('PeakProcessMemoryUsed', ctypes.c_size_t),
        ('PeakJobMemoryUsed', ctypes.c_size_t),
    ]


class MemoryCounters(ctypes.Structure):
    """PROCESS_MEMORY_COUNTERS"""
    _fields_ = [
        ('cb', wintypes.DWORD),
        ('PageFaultCount', wintypes.DWORD),
        ('PeakWorkingSetSize', ctypes.c_size_t),
        ('WorkingSetSize', ctypes.c_size_t),
        ('QuotaPeakPagedPoolUsage', ctypes.c_size_t),
        ('QuotaPagedPoolUsage', ctypes.c_size_t),
        ('QuotaPeakNonPagedPoolUsage', ctypes.c_size_t),
        ('QuotaNonPagedPoolUsage', ctypes.c_size_t),
        ('PagefileUsage', ctypes.c_size_t),
        ('PeakPagefileUsage', ctypes.c_size_t),
    ]


_kernel32 = ctypes.WinDLL('kernel32', use_last_error=True)
# Without these ctypes would cut 64-bit handles to 32 bits
_kernel32.GetCurrentProcess.restype = wintypes.HANDLE
_kernel32.CreateJobObjectW.argtypes = (wintypes.LPVOID, wintypes.LPCWSTR)
_kernel32.CreateJobObjectW.restype = wintypes.HANDLE
_kernel32.SetInformationJobObject.argtypes = (wintypes.HANDLE, ctypes.c_int, wintypes.LPVOID, wintypes.DWORD)
_kernel32.AssignProcessToJobObject.argtypes = (wintypes.HANDLE, wintypes.HANDLE)
_kernel32.CloseHandle.argtypes = (wintypes.HANDLE,)
_kernel32.K32GetProcessMemoryInfo.argtypes = (wintypes.HANDLE, wintypes.LPVOID, wintypes.DWORD)


def _join_job(limits: ExtendedLimits) -> bool:
    """Put this process in a new job with these limits. Returns whether Windows allowed it."""
    job = _kernel32.CreateJobObjectW(None, None)
    joined = bool(
        job
        and _kernel32.SetInformationJobObject(
            job, JOB_OBJECT_EXTENDED_LIMIT_INFORMATION, ctypes.byref(limits), ctypes.sizeof(limits))
        and _kernel32.AssignProcessToJobObject(job, _kernel32.GetCurrentProcess()))
    if not joined:
        LOG.warning(f"Windows refused a limit on this process: {ctypes.WinError(ctypes.get_last_error())}")
    if job:
        # The job lives on for as long as a process is in it
        _kernel32.CloseHandle(job)
    return joined


def limit_memory(n_bytes: int) -> bool:
    """Let this process allocate at most n_bytes more than it holds now; past that, an allocation raises MemoryError.
    Returns whether the limit could be set.

    What it holds now is left out because numpy's BLAS library allocates memory for every CPU when it is loaded, which
    on a machine with many CPUs can be more than a computation needs."""
    counters = MemoryCounters(cb=ctypes.sizeof(MemoryCounters))
    if not _kernel32.K32GetProcessMemoryInfo(_kernel32.GetCurrentProcess(), ctypes.byref(counters), counters.cb):
        return False
    limits = ExtendedLimits(ProcessMemoryLimit=counters.PagefileUsage + n_bytes)
    limits.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_PROCESS_MEMORY
    return _join_job(limits)


def limit_cpu_time(seconds: int) -> bool:
    """End this process, with one of CPU_LIMIT_EXIT_CODES, once it has used this many seconds of CPU time (time in the
    system does not count, and Windows looks only every few seconds). Returns whether the limit could be set."""
    limits = ExtendedLimits()
    limits.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_PROCESS_TIME
    limits.BasicLimitInformation.PerProcessUserTimeLimit = seconds * TICKS_PER_SECOND
    return _join_job(limits)
