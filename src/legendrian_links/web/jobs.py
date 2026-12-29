"""Running the web app's computations with limits: run_with_timeout runs a function in a child process that is stopped
after a time limit and may use at most a set amount of memory, and JobRunner runs requests in the background, a few
at a time, so a page can say "still computing" and pick up the result when it is ready.

The limits come from environment variables: LEGENDRIAN_WEB_TIMEOUT (seconds, default 120; 0 runs in the server
process with no limits), LEGENDRIAN_WEB_MEMORY_MB (default 1024; 0 for no memory limit) and LEGENDRIAN_WEB_JOBS (how
many computations run at once, default 2).

In a browser (the page built from browser/) there are no threads or child processes, so a job runs at once, with no
limits, and submit returns when it is done. The page's Stop button ends it."""
from __future__ import annotations

import itertools
import multiprocessing
import os
import re
import signal
import sys
import threading
import time
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from legendrian_links import utils

LOG = utils.get_logger(__name__)

# Whether this Python runs in a web browser (Pyodide)
IN_BROWSER = sys.platform == 'emscripten'

TIMEOUT_ENV = 'LEGENDRIAN_WEB_TIMEOUT'
DEFAULT_TIMEOUT = 120.0
MEMORY_ENV = 'LEGENDRIAN_WEB_MEMORY_MB'
DEFAULT_MEMORY_MB = 1024
JOBS_ENV = 'LEGENDRIAN_WEB_JOBS'
DEFAULT_JOBS = 2
# How long a finished job is kept in memory for the page that waits on it, in seconds. Results that went well are
# also saved in the store; errors are kept only this long, so the same request is computed again afterwards.
FINISHED_JOB_SECONDS = 120.0
# How long a stopped job is kept, in seconds: a page that waits on it in a tab or phone asleep asks only when it wakes
STOPPED_JOB_SECONDS = 3600.0
# How often a running computation looks whether the user stopped it, in seconds
STOP_CHECK_SECONDS = 0.2


def read_number_env(name: str, default: float) -> float:
    """A number from an environment variable, at least 0; default if the variable is unset or not a number."""
    text = os.environ.get(name, '').strip()
    if not text:
        return default
    try:
        return max(float(text), 0.0)
    except ValueError:
        LOG.warning(f"{name}={text!r} is not a number; using {default}")
        return default


def read_timeout() -> float:
    """The time limit from LEGENDRIAN_WEB_TIMEOUT, DEFAULT_TIMEOUT if it is not set."""
    return read_number_env(TIMEOUT_ENV, DEFAULT_TIMEOUT)


def read_memory_mb() -> int:
    """The memory limit in MB from LEGENDRIAN_WEB_MEMORY_MB, DEFAULT_MEMORY_MB if it is not set."""
    return int(read_number_env(MEMORY_ENV, DEFAULT_MEMORY_MB))


class ComputationTimeout(Exception):
    """The computation ran past the time limit and was stopped."""


class ComputationStopped(Exception):
    """The user stopped the computation."""


class ComputationCrashed(Exception):
    """The child process running the computation ended without a result."""


class ComputationOutOfMemory(Exception):
    """The computation needed more memory than the limit allows."""


# --- One computation in a child process ---

_MP_CONTEXT: Any = None
# Modules the forkserver imports once, so each child starts with the package loaded
PRELOAD_MODULES = ['legendrian_links.web.app']


def mp_context() -> Any:
    """The multiprocessing context for the computations: forkserver where there is one (a server process that has
    imported the package forks each child, so children start quickly, and safely from a threaded web server), spawn
    otherwise (Windows)."""
    global _MP_CONTEXT
    if _MP_CONTEXT is None:
        if 'forkserver' in multiprocessing.get_all_start_methods():
            forkserver = multiprocessing.get_context('forkserver')
            forkserver.set_forkserver_preload(PRELOAD_MODULES)
            _MP_CONTEXT = forkserver
        else:
            _MP_CONTEXT = multiprocessing.get_context('spawn')
    return _MP_CONTEXT


def data_segment_bytes() -> int:
    """The size of this process's data segment now, as Linux counts it for RLIMIT_DATA: VmData in /proc/self/status.
    0 where there is no such file (macOS) or it has no such line. See https://man7.org/linux/man-pages/man5/proc_pid_status.5.html"""
    try:
        status = Path('/proc/self/status').read_bytes()
    except OSError:
        return 0
    found = re.search(rb'^VmData:\s*(\d+) kB$', status, re.MULTILINE)
    return int(found[1]) * 1024 if found else 0


def set_memory_limit(memory_mb: int) -> bool:
    """Let this process add at most memory_mb MB to the memory it already holds, so an allocation past it raises
    MemoryError. Returns whether the limit could be set.

    What it holds now is left out because numpy's BLAS library reserves memory for every CPU when it is loaded, which
    on a machine with many CPUs can be more than a computation needs.

    On Linux the limit is on the data segment (heap and anonymous memory maps, where numpy arrays live), and on Windows
    it is that of windows_limits.limit_memory. Where the size of the data segment can't be read (macOS), the limit is on
    the whole data segment; macOS accepts it without enforcing it."""
    if sys.platform == 'win32':
        from legendrian_links.web import windows_limits
        return windows_limits.limit_memory(memory_mb * 1024 * 1024)
    try:
        import resource
    except ImportError:
        return False
    limit = data_segment_bytes() + memory_mb * 1024 * 1024
    try:
        _, hard = resource.getrlimit(resource.RLIMIT_DATA)
        if hard != resource.RLIM_INFINITY:
            limit = min(limit, hard)
        resource.setrlimit(resource.RLIMIT_DATA, (limit, hard))
    except (ValueError, OSError):
        return False
    return True


def set_cpu_limit(seconds: float) -> bool:
    """Stop this process once it has used seconds of CPU time (the system sends SIGXCPU, which ends it, or on Windows
    ends it itself). A backstop for the time limit: if the server dies, its computations would otherwise run on with no
    one to stop them. Returns whether the limit could be set."""
    limit = int(seconds) + 1
    if sys.platform == 'win32':
        from legendrian_links.web import windows_limits
        return windows_limits.limit_cpu_time(limit)
    try:
        import resource
    except ImportError:
        return False
    try:
        _, hard = resource.getrlimit(resource.RLIMIT_CPU)
        if hard != resource.RLIM_INFINITY and hard < limit:
            return False
        resource.setrlimit(resource.RLIMIT_CPU, (limit, hard))
    except (ValueError, OSError):
        return False
    return True


def ended_by_cpu_limit(exit_code: int | None) -> bool:
    """Whether a child process with this exit code was ended by the limit of set_cpu_limit."""
    if sys.platform == 'win32':
        from legendrian_links.web import windows_limits
        return exit_code in windows_limits.CPU_LIMIT_EXIT_CODES
    sigxcpu = getattr(signal, 'SIGXCPU', None)
    return sigxcpu is not None and exit_code == -sigxcpu


# CPU seconds a computation may use, past its time limit on every CPU, before the system stops it (set_cpu_limit)
CPU_GRACE_SECONDS = 30.0

# What the child sends back when func ran out of memory
_OUT_OF_MEMORY = '__legendrian_links_out_of_memory__'


def _run_child[T, R](func: Callable[[T], R], arg: T, connection: Any, memory_mb: int, timeout: float = 0) -> None:
    """The child process: set the memory limit and the CPU backstop, then send func(arg) back to the parent, or
    _OUT_OF_MEMORY if the memory runs out while it is computed or sent. send pickles the whole result before it sends
    anything, so the message can still go out."""
    if memory_mb:
        set_memory_limit(memory_mb)
    if timeout:
        # Several threads (numpy's, for instance) can use CPU time faster than the clock runs
        set_cpu_limit(timeout * (os.cpu_count() or 1) + CPU_GRACE_SECONDS)
    out_of_memory = False
    try:
        connection.send(func(arg))
    except MemoryError:
        out_of_memory = True
    except SystemError:
        # An allocation refused inside C code can surface as a SystemError ("error return without exception set")
        if not memory_mb:
            raise
        out_of_memory = True
    # Not in the except blocks: there the exception still holds on to the memory of func, and send needs some too
    if out_of_memory:
        connection.send(_OUT_OF_MEMORY)
    connection.close()


def run_with_timeout[T, R](func: Callable[[T], R], arg: T, timeout: float, memory_mb: int = 0,
                           stop: threading.Event | None = None) -> R:
    """func(arg), run in a child process that is stopped after timeout seconds (ComputationTimeout) and may use at
    most memory_mb MB of memory (ComputationOutOfMemory; 0 for no limit). Setting stop ends it too
    (ComputationStopped). With timeout 0, or in a browser, run here with no limits, and stop does nothing. func must be
    a module-level function, and arg and the result picklable."""
    if not timeout or IN_BROWSER:
        return func(arg)
    context = mp_context()
    receiver, sender = context.Pipe(duplex=False)
    process = context.Process(target=_run_child, args=(func, arg, sender, memory_mb, timeout), daemon=True)
    process.start()
    sender.close()
    end = time.monotonic() + timeout
    try:
        while not receiver.poll(min(STOP_CHECK_SECONDS, max(0.0, end - time.monotonic()))):
            if stop is not None and stop.is_set():
                raise ComputationStopped
            if time.monotonic() >= end:
                raise ComputationTimeout(timeout)
        try:
            result = receiver.recv()
        except EOFError:
            process.join(timeout=1)
            if ended_by_cpu_limit(process.exitcode):
                raise ComputationTimeout(timeout) from None
            raise ComputationCrashed(
                f"the computation stopped without a result (exit code {process.exitcode})") from None
        if isinstance(result, str) and result == _OUT_OF_MEMORY:
            raise ComputationOutOfMemory(memory_mb)
        return result  # type: ignore[no-any-return]
    finally:
        receiver.close()
        process.join(timeout=1)
        if process.is_alive():
            process.terminate()
            process.join()


# --- Background jobs ---

@dataclass
class Job:
    """One request computing in the background. state is 'queued', 'running' or 'done'; when done, result holds what
    the computation returned, or error the exception that stopped it. stop is set when the user stops it. number counts
    the jobs in the order they were made; the clock cannot tell that order, since on Windows it can stand still for
    15 milliseconds."""
    key: str
    number: int = field(default_factory=itertools.count().__next__)
    started: float | None = None
    finished: float | None = None
    state: str = 'queued'
    result: Any = None
    error: BaseException | None = None
    done_event: threading.Event = field(default_factory=threading.Event, repr=False)
    stop: threading.Event = field(default_factory=threading.Event, repr=False)

    def wait(self, seconds: float) -> bool:
        """Wait up to seconds for the job to finish; whether it has."""
        return self.done_event.wait(seconds)

    def seconds_running(self) -> float:
        """How long the job has been computing (0 while it waits for its turn)."""
        if self.started is None:
            return 0.0
        return (self.finished or time.time()) - self.started


class JobRunner:
    """Runs computations in background threads, at most max_jobs at once; the others wait their turn. Each job runs
    run_with_timeout(func, arg, timeout, memory_mb) in a thread of its own, so a request whose computation is already
    running joins it instead of starting another. on_done(job) is called in the job's thread once it finishes, for
    instance to save the result."""

    def __init__(self, max_jobs: int = DEFAULT_JOBS) -> None:
        self.max_jobs = max(1, max_jobs)
        self._slots = threading.Semaphore(self.max_jobs)
        self._lock = threading.Lock()
        self._jobs: dict[str, Job] = {}

    def get(self, key: str) -> Job | None:
        """The job for key, if one is running, waiting or recently finished."""
        with self._lock:
            self._forget_old()
            return self._jobs.get(key)

    def submit[T](self, key: str, func: Callable[[T], Any], arg: T, timeout: float, memory_mb: int,
                  on_done: Callable[[Job], None] | None = None) -> Job:
        """The job for key: the existing one, unless there is none or it was stopped, else a new job running
        func(arg)."""
        with self._lock:
            self._forget_old()
            job = self._jobs.get(key)
            if job is not None and not job.stop.is_set():
                return job
            job = Job(key)
            self._jobs[key] = job
        if IN_BROWSER:
            self._run(job, func, arg, timeout, memory_mb, on_done)
            return job
        thread = threading.Thread(target=self._run, args=(job, func, arg, timeout, memory_mb, on_done),
                                  name=f"legendrian-job-{key[:8]}", daemon=True)
        thread.start()
        return job

    def forget(self, key: str) -> None:
        """Drop a finished job, so the next request for key computes again. A stopped one is kept for the other pages
        that wait on it, and does not keep that request from computing."""
        with self._lock:
            job = self._jobs.get(key)
            if job is not None and job.state == 'done' and not job.stop.is_set():
                del self._jobs[key]

    def stop(self, key: str) -> None:
        """Stop the job for key, if one is running or waiting. A page that waits on it finds the error
        ComputationStopped."""
        with self._lock:
            job = self._jobs.get(key)
            if job is None or job.state == 'done':
                return
            job.stop.set()
            if job.state == 'queued':
                job.error = ComputationStopped()
                job.finished = time.time()
                job.state = 'done'
                job.done_event.set()

    def queue_position(self, job: Job) -> int:
        """How many jobs were submitted before this one and are still waiting for their turn (0 when it is next or
        running)."""
        with self._lock:
            return sum(1 for other in self._jobs.values()
                       if other.state == 'queued' and other.number < job.number)

    def _forget_old(self) -> None:
        """Drop jobs that finished more than FINISHED_JOB_SECONDS ago, or STOPPED_JOB_SECONDS if they were stopped.
        Call with the lock held."""
        now = time.time()
        for key in [key for key, job in self._jobs.items() if job.finished is not None and
                    now - job.finished > (STOPPED_JOB_SECONDS if job.stop.is_set() else FINISHED_JOB_SECONDS)]:
            del self._jobs[key]

    def _run[T](self, job: Job, func: Callable[[T], Any], arg: T, timeout: float, memory_mb: int,
                on_done: Callable[[Job], None] | None) -> None:
        with self._slots:
            with self._lock:
                if job.stop.is_set():
                    return
                job.started = time.time()
                job.state = 'running'
            try:
                job.result = run_with_timeout(func, arg, timeout, memory_mb, job.stop)
            except Exception as e:
                job.error = e
            job.finished = time.time()
        if on_done is not None:
            try:
                on_done(job)
            except Exception:
                LOG.exception(f"Saving job {job.key} failed")
        job.state = 'done'
        job.done_event.set()
