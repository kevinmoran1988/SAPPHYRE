"""Tests for RocksDB close() (wrap_rocks) and the pointer registry in sapphyre/rocky."""

import subprocess
import sys

import pytest
from wrap_rocks import RocksDB

from sapphyre import rocky

# Write ~4 MiB of incompressible values with the WAL off under a 1 MiB file-size limit, so the final flush fails.
_FAILING_FLUSH = """
import os, resource, signal, sys
from wrap_rocks import RocksDB
signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
resource.setrlimit(resource.RLIMIT_FSIZE, (1 << 20, 1 << 20))
db = RocksDB(sys.argv[1])
db.disable_wal()
for i in range(4096):
    db.put(f"k{i:05d}", os.urandom(512).hex())
try:
    db.close()
except OSError as e:
    print("raised", e)
"""


def test_close_returns_on_read_write_read_only_and_twice(tmp_path):
    db = RocksDB(str(tmp_path / "db"))
    db.put("a", "1")
    assert db.close() is None
    assert db.close() is None
    ro = RocksDB(str(tmp_path / "db"), read_only=True)
    assert ro.get("a") == "1"
    assert ro.close() is None


@pytest.mark.skipif(sys.platform != "linux", reason="needs RLIMIT_FSIZE")
def test_failed_flush_on_close_raises_and_releases_the_db(tmp_path):
    path = str(tmp_path / "db")
    out = subprocess.run([sys.executable, "-c", _FAILING_FLUSH, path],
                         capture_output=True, text=True, timeout=120).stdout
    assert out.startswith("raised RocksDB flush on close() failed")
    RocksDB(path).close()


def test_close_all_pointers_logs_a_failed_close_and_closes_the_rest(monkeypatch, capsys):
    closed = []

    class _Db:
        def __init__(self, key, fail):
            self.key, self.fail = key, fail

        def close(self):
            closed.append(self.key)
            if self.fail:
                raise OSError("flush failed")

    monkeypatch.setattr(rocky, "rockdb_pointers", {"a": _Db("a", True), "b": _Db("b", False)})
    rocky.close_all_pointers()
    assert closed == ["a", "b"] and rocky.rockdb_pointers == {}
    assert "closing RocksDB pointer a: flush failed" in capsys.readouterr().out
