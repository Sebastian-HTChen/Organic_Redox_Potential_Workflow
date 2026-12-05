"""Process spawning, identity checks, locks, and job-scoped termination.

Termination is deliberately narrow: only the job's runner process tree
(identified by PID *and* creation time, so a recycled PID is never targeted)
plus ORCA/MPI processes whose working directory lies inside that job's own
project directory. Other ORCA calculations on the machine are never touched.
"""

from __future__ import annotations

from contextlib import contextmanager
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Iterator

import psutil

_ORCA_NAME_PREFIXES = ("orca", "mpiexec", "smpd", "otool_")
PROJECT_LOCK_SUFFIX = ".redoxcalc_project.lock"
_CREATE_TIME_TOLERANCE = 0.01


def process_identity(pid: int) -> tuple[int, float] | None:
    try:
        return pid, psutil.Process(pid).create_time()
    except (psutil.NoSuchProcess, psutil.AccessDenied, ValueError):
        return None


def is_same_process(pid: int | None, create_time: float | None) -> bool:
    """True if ``pid`` is alive and is the same process that was recorded (not a recycled PID)."""
    if not pid:
        return False
    try:
        process = psutil.Process(pid)
        if process.status() == psutil.STATUS_ZOMBIE:
            return False
        if create_time is None:
            return True
        return abs(process.create_time() - create_time) <= _CREATE_TIME_TOLERANCE
    except (psutil.NoSuchProcess, psutil.AccessDenied, ValueError):
        return False


def spawn_background(cmd: list[str], cwd: Path, log_path: Path, env: dict | None = None) -> subprocess.Popen:
    """Start a process that survives Streamlit reruns and closing the launching console."""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log = open(log_path, "ab")
    kwargs: dict = dict(cwd=str(cwd), stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                        env=env, close_fds=True)
    if sys.platform == "win32":
        # Own hidden console (so ORCA/MPI children do not pop up windows) and own process group.
        kwargs["creationflags"] = subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW
    else:
        kwargs["start_new_session"] = True
    try:
        return subprocess.Popen(cmd, **kwargs)
    finally:
        log.close()


def _normalized(path: str | Path) -> str:
    return os.path.normcase(os.path.realpath(str(path)))


def _inside(path: str, root: str) -> bool:
    return path == root or path.startswith(root.rstrip("\\/") + os.sep)


def find_job_processes(
    runner_pid: int | None, runner_create_time: float | None, project_dir: Path | None
) -> list[psutil.Process]:
    """Processes belonging to one job: the runner tree and ORCA processes running in its project dir."""
    found: dict[int, psutil.Process] = {}
    if runner_pid and is_same_process(runner_pid, runner_create_time):
        root = psutil.Process(runner_pid)
        found[root.pid] = root
        try:
            for child in root.children(recursive=True):
                found[child.pid] = child
        except psutil.NoSuchProcess:
            pass
    if project_dir is not None:
        root_dir = _normalized(project_dir)
        for process in psutil.process_iter(["pid", "name"]):
            name = (process.info.get("name") or "").lower()
            if not name.startswith(_ORCA_NAME_PREFIXES) or process.pid in found:
                continue
            try:
                cwd = process.cwd()
            except (psutil.AccessDenied, psutil.NoSuchProcess, psutil.ZombieProcess, OSError):
                continue
            if cwd and _inside(_normalized(cwd), root_dir):
                found[process.pid] = process
    found.pop(os.getpid(), None)
    return list(found.values())


def terminate_job_processes(
    runner_pid: int | None,
    runner_create_time: float | None,
    project_dir: Path | None,
    timeout: float = 10.0,
) -> list[int]:
    """Terminate only this job's processes. Returns the PIDs that were signalled."""
    processes = find_job_processes(runner_pid, runner_create_time, project_dir)
    if not processes:
        return []
    pids = [p.pid for p in processes]
    # Children first so the runner cannot respawn work, then the runner itself.
    ordered = sorted(processes, key=lambda p: p.pid == runner_pid)
    for process in ordered:
        try:
            process.terminate()
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
    _, alive = psutil.wait_procs(processes, timeout=timeout)
    for process in alive:
        try:
            process.kill()
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
    _, still_alive = psutil.wait_procs(alive, timeout=timeout)
    if still_alive and sys.platform == "win32" and runner_pid and is_same_process(runner_pid, runner_create_time):
        subprocess.run(["taskkill", "/F", "/T", "/PID", str(runner_pid)], capture_output=True, check=False)
    return pids


def project_lock_path(project_dir: Path) -> Path:
    """Lock held by the runner that is executing a job in ``project_dir``."""
    return project_dir.parent / f"{project_dir.name}{PROJECT_LOCK_SUFFIX}"


class ProcessCleanupError(RuntimeError):
    """Raised when processes of a timed-out command could not be terminated."""

    def __init__(self, message: str, survivors: list[int]):
        super().__init__(message)
        self.survivors = survivors


class _WindowsKillOnCloseJob:
    """Windows Job Object that kills every assigned process (and its descendants) when closed.

    Processes are assigned right after creation, so ORCA's MPI children (mpiexec, smpd,
    orca_* ranks) inherit job membership. Breakaway is permitted so that a program which
    explicitly requests it still starts; such processes are caught by the cwd-based sweep.
    """

    _KILL_ON_JOB_CLOSE = 0x2000
    _BREAKAWAY_OK = 0x0800
    _EXTENDED_LIMIT_INFORMATION = 9

    def __init__(self) -> None:
        import ctypes
        from ctypes import wintypes

        class _Basic(ctypes.Structure):
            _fields_ = [
                ("PerProcessUserTimeLimit", ctypes.c_int64), ("PerJobUserTimeLimit", ctypes.c_int64),
                ("LimitFlags", wintypes.DWORD), ("MinimumWorkingSetSize", ctypes.c_size_t),
                ("MaximumWorkingSetSize", ctypes.c_size_t), ("ActiveProcessLimit", wintypes.DWORD),
                ("Affinity", ctypes.c_size_t), ("PriorityClass", wintypes.DWORD),
                ("SchedulingClass", wintypes.DWORD),
            ]

        class _Extended(ctypes.Structure):
            _fields_ = [
                ("BasicLimitInformation", _Basic), ("IoInfo", ctypes.c_uint64 * 6),
                ("ProcessMemoryLimit", ctypes.c_size_t), ("JobMemoryLimit", ctypes.c_size_t),
                ("PeakProcessMemoryUsed", ctypes.c_size_t), ("PeakJobMemoryUsed", ctypes.c_size_t),
            ]

        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel32.CreateJobObjectW.restype = wintypes.HANDLE
        kernel32.CreateJobObjectW.argtypes = [wintypes.LPVOID, wintypes.LPCWSTR]
        kernel32.SetInformationJobObject.argtypes = [wintypes.HANDLE, ctypes.c_int, wintypes.LPVOID, wintypes.DWORD]
        kernel32.OpenProcess.restype = wintypes.HANDLE
        kernel32.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
        kernel32.AssignProcessToJobObject.argtypes = [wintypes.HANDLE, wintypes.HANDLE]
        kernel32.TerminateJobObject.argtypes = [wintypes.HANDLE, wintypes.UINT]
        kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
        self._ctypes = ctypes
        self._kernel32 = kernel32
        self.handle = kernel32.CreateJobObjectW(None, None)
        if not self.handle:
            raise OSError(ctypes.get_last_error(), "CreateJobObjectW failed")
        info = _Extended()
        info.BasicLimitInformation.LimitFlags = self._KILL_ON_JOB_CLOSE | self._BREAKAWAY_OK
        if not kernel32.SetInformationJobObject(
            self.handle, self._EXTENDED_LIMIT_INFORMATION, ctypes.byref(info), ctypes.sizeof(info)
        ):
            error = ctypes.get_last_error()
            self.close()
            raise OSError(error, "SetInformationJobObject failed")

    def assign(self, pid: int) -> None:
        process_handle = self._kernel32.OpenProcess(0x0100 | 0x0001, False, pid)  # SET_QUOTA | TERMINATE
        if not process_handle:
            raise OSError(self._ctypes.get_last_error(), "OpenProcess failed")
        try:
            if not self._kernel32.AssignProcessToJobObject(self.handle, process_handle):
                raise OSError(self._ctypes.get_last_error(), "AssignProcessToJobObject failed")
        finally:
            self._kernel32.CloseHandle(process_handle)

    def terminate(self) -> None:
        if self.handle:
            self._kernel32.TerminateJobObject(self.handle, 1)

    def close(self) -> None:
        if self.handle:
            self._kernel32.CloseHandle(self.handle)
            self.handle = None


def _kill_tree(process: subprocess.Popen, job: _WindowsKillOnCloseJob | None, cwd: Path, grace: float) -> list[int]:
    """Kill a command's whole process tree; return PIDs that are still alive afterwards."""
    root_identity = process_identity(process.pid)
    # Snapshot before killing anything: once a parent dies its children are re-parented
    # and can no longer be found through the tree.
    targets = {p.pid: p for p in find_job_processes(process.pid, root_identity[1] if root_identity else None, cwd)}
    if job is not None:
        job.terminate()
    if sys.platform != "win32":
        try:
            os.killpg(process.pid, 9)
        except (ProcessLookupError, PermissionError):
            pass
    for target in targets.values():
        try:
            target.kill()
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
    try:
        process.kill()
    except OSError:
        pass
    try:
        process.wait(timeout=grace)
    except subprocess.TimeoutExpired:
        pass
    _, alive = psutil.wait_procs(list(targets.values()), timeout=grace)
    # Second sweep catches anything started between the snapshot and the kill.
    late = [p for p in find_job_processes(None, None, cwd) if p.pid not in targets]
    for target in late:
        try:
            target.kill()
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
    _, late_alive = psutil.wait_procs(late, timeout=grace)
    survivors = alive + late_alive
    if survivors and sys.platform == "win32":
        for target in survivors:
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(target.pid)], capture_output=True, check=False)
        _, survivors = psutil.wait_procs(survivors, timeout=grace)
    return sorted(p.pid for p in survivors)


def run_process_tree(
    args: list[str],
    *,
    cwd: Path,
    stdout,
    stderr=subprocess.STDOUT,
    timeout: float | None = None,
    check: bool = False,
    kill_grace: float = 10.0,
) -> subprocess.CompletedProcess:
    """``subprocess.run`` replacement that never leaves descendants running after a timeout.

    On timeout the command, all of its descendants (e.g. mpiexec/smpd/orca_* MPI ranks)
    and any ORCA/MPI process whose working directory lies inside ``cwd`` are killed, and
    ``subprocess.TimeoutExpired`` is raised. If anything survives, ``ProcessCleanupError``
    is raised instead, naming the surviving PIDs. On Windows the command also runs inside
    a kill-on-close Job Object, so its tree dies if this Python process dies.
    """
    kwargs: dict = {}
    if sys.platform != "win32":
        kwargs["start_new_session"] = True
    process = subprocess.Popen(args, cwd=str(cwd), stdin=subprocess.DEVNULL, stdout=stdout, stderr=stderr, **kwargs)
    job: _WindowsKillOnCloseJob | None = None
    if sys.platform == "win32":
        try:
            job = _WindowsKillOnCloseJob()
            job.assign(process.pid)
        except OSError:
            if job is not None:
                job.close()
            job = None  # best effort; the psutil sweep below still applies
    try:
        try:
            returncode = process.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            survivors = _kill_tree(process, job, Path(cwd), kill_grace)
            if survivors:
                raise ProcessCleanupError(
                    f"command timed out after {timeout} s and processes {survivors} could not be terminated",
                    survivors,
                ) from None
            raise subprocess.TimeoutExpired(args, timeout) from None
        except BaseException:
            _kill_tree(process, job, Path(cwd), kill_grace)
            raise
    finally:
        if job is not None:
            job.close()
    if check and returncode:
        raise subprocess.CalledProcessError(returncode, args)
    return subprocess.CompletedProcess(args, returncode)


class LockHeldError(RuntimeError):
    def __init__(self, path: Path, owner: dict):
        super().__init__(f"{path} is held by pid {owner.get('pid')}")
        self.owner = owner


def read_lock(path: Path) -> dict | None:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None


def lock_owner_alive(path: Path) -> dict | None:
    owner = read_lock(path)
    if owner and is_same_process(owner.get("pid"), owner.get("create_time")):
        return owner
    return None


def acquire_lock(path: Path, info: dict | None = None) -> dict:
    """Atomically create a PID lock file; stale locks (dead owner) are replaced."""
    path.parent.mkdir(parents=True, exist_ok=True)
    identity = process_identity(os.getpid())
    record = {"pid": os.getpid(), "create_time": identity[1] if identity else None,
              "acquired_at": time.time(), **(info or {})}
    for _ in range(3):
        try:
            fd = os.open(str(path), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            owner = lock_owner_alive(path)
            if owner:
                raise LockHeldError(path, owner)
            try:
                path.unlink()
            except FileNotFoundError:
                pass
            continue
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            json.dump(record, stream)
        return record
    owner = read_lock(path) or {}
    raise LockHeldError(path, owner)


def release_lock(path: Path) -> None:
    owner = read_lock(path)
    if owner and owner.get("pid") == os.getpid():
        try:
            path.unlink()
        except FileNotFoundError:
            pass


@contextmanager
def pid_lock(path: Path, info: dict | None = None) -> Iterator[dict]:
    record = acquire_lock(path, info)
    try:
        yield record
    finally:
        release_lock(path)
