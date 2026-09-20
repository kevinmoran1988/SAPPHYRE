import sys
from datetime import datetime
from os import environ, getpid, makedirs, path
from time import time
from traceback import format_exc


# ---------------------------------------------------------------------------
# Logging: verbosity-gated console output + optional file sink + inline timing
# ---------------------------------------------------------------------------
# ``logv(msg)`` logs a single message; ``log_step(a, b, lap=, elapsed=)`` logs a
# pipeline step with inline timing; ``logerr(msg)`` logs an error plus the active
# traceback, ungated by verbosity.  ``start_log`` sets the session verbosity and
# (re)starts the timer ``log_step`` reads for its lap/elapsed values.
# ``set_log_file`` opens a file sink both mirror every message to.  All state is
# process-global (set in the main process); the file sink stays main-only.
# Verbosity is mirrored to the SAPPHYRE_VERBOSITY env var so spawned
# multiprocessing workers (which re-import this module with fresh globals)
# inherit it and gate their own logv() output correctly -- no per-worker
# start_log() needed.  The file sink stays main-process only on purpose: a
# shared handle across processes would interleave/corrupt the log.  _LOG_PID
# enforces that rather than leaving it to the start method: fork workers
# inherit the handle and would otherwise write through it, so the behaviour
# would differ between fork (<=3.13) and forkserver (3.14+).
_VERBOSITY_ENV = "SAPPHYRE_VERBOSITY"


def _read_env_verbosity():
    try:
        return int(environ.get(_VERBOSITY_ENV, "0"))
    except ValueError:
        return 0


_LOG_FH = None
_LOG_PID = None  # process that opened _LOG_FH; only it may write
_LOG_VERBOSITY = _read_env_verbosity()
# Timer tiers: individual (_LOG_START, per taxa), module (_LOG_MODULE_START),
# total (owned by auto).
_LOG_START = None
_LOG_LAST_LAP = None
_LOG_MODULE_START = None
_LOG_BANNERED = set()  # abspaths already given a run header this process


def _run_header():
    """Return the ``========== <cmdline> <timestamp>`` run-delimiter line."""
    cmdline = " ".join([path.basename(sys.argv[0])] + sys.argv[1:])
    return f"========== {cmdline} {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}"


def set_log_file(log_path):
    """Route ``logv`` output to ``log_path`` (append mode); falsy disables it.

    Parent directories are created as needed; any previously-open sink is
    closed first.  The first time a given path is opened in this process a
    ``========== <cmdline> <timestamp>`` run header is written, so each run is
    delimited in the appended log even though the sink reopens once per stage.
    """
    global _LOG_FH, _LOG_PID
    close_log_file()
    if log_path:
        _LOG_PID = getpid()
        parent = path.dirname(log_path)
        if parent:
            makedirs(parent, exist_ok=True)
        existed = path.exists(log_path) and path.getsize(log_path) > 0
        _LOG_FH = open(log_path, "a")
        key = path.abspath(log_path)
        if key not in _LOG_BANNERED:
            _LOG_BANNERED.add(key)
            _LOG_FH.write(("\n" if existed else "") + _run_header() + "\n")
            _LOG_FH.flush()


def close_log_file():
    """Close the active ``logv`` log sink, if any."""
    global _LOG_FH, _LOG_PID
    if _LOG_FH is not None:
        _LOG_FH.close()
        _LOG_FH = None
    _LOG_PID = None


def configure_logging(args):
    """Open the ``--log-file`` sink, if one was asked for.

    Without it each taxa logs into its own ``logs/run.log`` (``set_taxa_log``,
    called at every taxa boundary); ``--log-file`` overrides that with a single
    file for the whole run.
    """
    log_file = getattr(args, "log_file", None)
    if log_file:
        set_log_file(log_file)


def start_log(verbosity=0):
    """Set the session verbosity and (re)start the log timer.

    Call once at the top of a run/stage; ``logv`` reads the verbosity to gate
    console output and the timer for its lap/elapsed values.  The verbosity is
    also exported to ``SAPPHYRE_VERBOSITY`` so multiprocessing workers spawned
    afterwards inherit it.
    """
    global _LOG_VERBOSITY, _LOG_START, _LOG_LAST_LAP, _LOG_MODULE_START
    _LOG_VERBOSITY = verbosity
    environ[_VERBOSITY_ENV] = str(verbosity)
    _LOG_START = _LOG_LAST_LAP = _LOG_MODULE_START = time()


def _write_log(line):
    """Append to the file sink, from the process that opened it only."""
    if _LOG_FH is not None and _LOG_PID == getpid():
        _LOG_FH.write(line + "\n")
        _LOG_FH.flush()


def log_sink_fd():
    """Return the sink's fd for a child process to write to, or None.

    Only the process that opened the sink hands it out (see ``_write_log``);
    the buffer is flushed first so the parent's lines land before the child's.
    """
    if _LOG_FH is None or _LOG_PID != getpid():
        return None
    _LOG_FH.flush()
    return _LOG_FH.fileno()


def log_sink_path():
    """Return the active sink's path for this process, or None."""
    if _LOG_FH is None or _LOG_PID != getpid():
        return None
    return _LOG_FH.name


def _emit(line, level):
    """Print ``line`` when the session verbosity allows, and mirror it to the
    log file when a sink is active."""
    if _LOG_VERBOSITY >= level:
        # Redirected stdout is block-buffered, which hides stage progress for
        # minutes at a time and makes a long step look hung.
        print(line, flush=True)
    _write_log(line)


def reset_lap():
    """Reset the lap checkpoint without logging, so the next ``log_step`` with
    ``lap=True`` measures from here (replaces a bare ``timer.lap()`` reset)."""
    global _LOG_LAST_LAP
    _LOG_LAST_LAP = time()


def reset_elapsed():
    """Reset the individual-timer base and lap checkpoint. Call per taxa."""
    global _LOG_START, _LOG_LAST_LAP
    _LOG_START = _LOG_LAST_LAP = time()


def reset_module():
    """Reset the module-timer base. Call once per module invocation."""
    global _LOG_MODULE_START
    _LOG_MODULE_START = time()


def logv(msg, level=1):
    """Log a single message.

    Printed to stdout when the session verbosity (set by ``start_log``) is
    >= ``level``; always written to the log file when a sink is active.
    """
    _emit(msg, level)


def logerr(msg=""):
    """Log an error to the console and log file, ungated by verbosity.

    Unlike ``logv``, this always prints (the session verbosity is ignored) and
    always mirrors to the log file when a sink is active.  When called while an
    exception is being handled (inside an ``except`` block) the full traceback
    is appended automatically, so call sites pass only a short context message.
    """
    parts = []
    if msg:
        parts.append(str(msg))
    if sys.exc_info()[0] is not None:
        parts.append(format_exc().rstrip("\n"))
    line = "\n".join(parts)
    print(line, flush=True)
    _write_log(line)


def log_step(a=None, b=None, *, lap=False, elapsed=False, module=False, level=1):
    """Log a pipeline step with inline timing.

    Renders ``"<a> [Took <lap>s.] [Elapsed <total>s.] [<b>]"`` -- e.g.
    ``log_step("Reclustering done.", "Writing coord data.", lap=True, elapsed=True)``
    -> ``"Reclustering done. Took 1.23s. Elapsed 45.67s. Writing coord data."``
    ``b`` (the next step) may be omitted.

    ``lap`` is since the previous ``lap=True`` call; ``elapsed`` since the last
    ``reset_elapsed`` (this taxa); ``module`` since the last ``reset_module``
    (whole module). Rendered ``Elapsed`` beside a ``lap``, else ``Took``.
    """
    global _LOG_LAST_LAP
    parts = []
    if a:
        parts.append(a)
    now = time()
    if lap:
        base = _LOG_LAST_LAP if _LOG_LAST_LAP is not None else now
        parts.append(f"Took {now - base:.2f}s.")
        _LOG_LAST_LAP = now
    if elapsed:
        base = _LOG_START if _LOG_START is not None else now
        # With a per-step "Took" alongside it this is the running total, so
        # label it "Elapsed"; on its own (a stage-completion summary) it reads
        # as the duration the stage took, so label it "Took".
        label = "Elapsed" if lap else "Took"
        parts.append(f"{label} {now - base:.2f}s.")
    if module:
        base = _LOG_MODULE_START if _LOG_MODULE_START is not None else now
        parts.append(f"Took {now - base:.2f}s.")
    if b:
        parts.append(b)
    _emit(" ".join(parts), level)


def get_temp_dir():
    """Return temp dir.

    Args:
    ----
        None
    Returns:
    -------
        Any: Computed result for get temp dir.
    """
    if path.exists("/dev/shm"):
        return "/dev/shm"
    if path.exists("/run/shm"):
        return "/run/shm"
    return None
