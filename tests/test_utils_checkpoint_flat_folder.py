"""pack_flat and FlatFolder: exonfill's rows/ and work/ folders gzipped and sealed, then read in place."""
import gzip

from sapphyre.utils.checkpoint import FlatFolder, pack_flat


def _folder(tmp_path):
    d = tmp_path / "work"
    d.mkdir()
    (d / "a.tsv").write_text("x\t1\ny\t2\n")
    (d / "b.fa.gz").write_bytes(gzip.compress(b">h\nMK\n"))
    return d


def test_pack_flat_gzips_plain_files_and_seals_the_folder(tmp_path):
    d = _folder(tmp_path)
    pack_flat(d)
    assert [p.name for p in d.iterdir()] == [".checkpoint.tar"]
    f = FlatFolder(d)
    assert f.members is not None
    assert sorted(f.names) == ["a.tsv.gz", "b.fa.gz"]
    assert f.listdir() == ["a.tsv", "b.fa"]


def test_a_file_reads_alike_loose_plain_loose_gzipped_and_sealed(tmp_path):
    d = _folder(tmp_path)
    loose = FlatFolder(d)
    assert loose.members is None
    want = (loose.read("a.tsv"), loose.read("b.fa"), loose.lines("a.tsv"))
    assert want == (b"x\t1\ny\t2\n", b">h\nMK\n", ["x\t1\n", "y\t2\n"])
    pack_flat(d)
    sealed = FlatFolder(d)
    assert (sealed.read("a.tsv"), sealed.read("b.fa"), sealed.lines("a.tsv")) == want
    assert "a.tsv" in sealed and "a.tsv.gz" in sealed and "c.tsv" not in sealed


def test_an_absent_file_or_folder_reads_as_nothing(tmp_path):
    f = FlatFolder(tmp_path / "missing")
    assert f.read("a.tsv") is None and f.lines("a.tsv") == [] and f.listdir() == []
    pack_flat(tmp_path / "missing")  # no-op
    assert not (tmp_path / "missing").exists()


def test_packing_twice_keeps_the_files(tmp_path):
    d = _folder(tmp_path)
    pack_flat(d)
    pack_flat(d)
    assert FlatFolder(d).lines("a.tsv") == ["x\t1\n", "y\t2\n"]


def test_an_empty_folder_stays_empty(tmp_path):
    d = tmp_path / "rows"
    d.mkdir()
    pack_flat(d)
    assert list(d.iterdir()) == [] and FlatFolder(d).listdir() == []
