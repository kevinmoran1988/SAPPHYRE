"""Hand-written tests for run_tool's log-sink redirection."""

import os
import subprocess

import pytest

from sapphyre.utils.common import run_tool
from sapphyre.utils.core import close_log_file, log_sink_fd, logv, set_log_file


def _sink(tmp_path):
    log = tmp_path / "run.log"
    set_log_file(str(log))
    return log


def test_tool_output_goes_to_sink_not_console(tmp_path, capfd):
    log = _sink(tmp_path)
    try:
        logv("before", level=0)
        run_tool(["bash", "-c", "echo tool-out; echo tool-err >&2"])
        logv("after", level=0)
    finally:
        close_log_file()
    out, err = capfd.readouterr()
    assert "tool-out" not in out and "tool-err" not in err
    body = log.read_text()
    assert body.index("before") < body.index("tool-out") < body.index("after")
    assert "tool-err" in body


def test_no_sink_leaves_output_inherited(capfd):
    close_log_file()
    run_tool(["bash", "-c", "echo inherited"])
    assert "inherited" in capfd.readouterr()[0]


def test_caller_streams_win(tmp_path):
    _sink(tmp_path)
    try:
        r = run_tool(["bash", "-c", "echo captured"], stdout=subprocess.PIPE, text=True)
        assert r.stdout.strip() == "captured"
        r = run_tool(["bash", "-c", "echo c; echo e >&2"], capture_output=True, text=True)
        assert (r.stdout.strip(), r.stderr.strip()) == ("c", "e")
    finally:
        close_log_file()


def test_failure_names_the_log(tmp_path, capfd):
    log = _sink(tmp_path)
    try:
        with pytest.raises(subprocess.CalledProcessError):
            run_tool(["bash", "-c", "exit 3"], tool="boomtool")
    finally:
        close_log_file()
    assert str(log) in capfd.readouterr()[0]


def test_worker_process_is_not_offered_the_sink(tmp_path, monkeypatch):
    """Only the process that opened the sink writes through it."""
    _sink(tmp_path)
    try:
        monkeypatch.setattr("sapphyre.utils.core.getpid", lambda: os.getpid() + 1)
        assert log_sink_fd() is None
    finally:
        close_log_file()
