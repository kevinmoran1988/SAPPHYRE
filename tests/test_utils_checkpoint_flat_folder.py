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


def _tar_with(path, fmt, names, extra=()):
    import io, tarfile
    with tarfile.open(path, "w", format=fmt) as tar:
        d = tarfile.TarInfo("sub")
        d.type = tarfile.DIRTYPE
        tar.addfile(d)
        for i, name in enumerate(names):
            data = (f"file {i}\n" * (i * 50)).encode()
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
        for info in extra:
            tar.addfile(info)


def _tarfile_files(path):
    import tarfile
    with tarfile.open(path, "r:") as tar:
        return [(m.name, m.offset_data, m.size) for m in tar if m.isfile()]


def test_the_header_index_matches_tarfile_in_every_format(tmp_path):
    import tarfile
    from sapphyre.utils.checkpoint import _scan_tar, _tar_files
    long = "sub/" + "x" * 150 + ".rows.aa.fa.gz"          # GNU long name / pax path / ustar prefix
    names = ["a.tsv.gz", "empty.tsv", "sub/b.fa", "café.tsv"]
    for fmt, last in ((tarfile.GNU_FORMAT, long), (tarfile.PAX_FORMAT, long), (tarfile.USTAR_FORMAT, "sub/" * 30 + "y.tsv")):
        p = tmp_path / f"{fmt}.tar"
        _tar_with(p, fmt, names + [last])
        assert _scan_tar(p) is not None
        assert _tar_files(p) == _tarfile_files(p)


def test_an_unknown_member_type_falls_back_to_tarfile(tmp_path):
    import tarfile
    from sapphyre.utils.checkpoint import _scan_tar, _tar_files
    fifo = tarfile.TarInfo("pipe")
    fifo.type = tarfile.FIFOTYPE
    p = tmp_path / "x.tar"
    _tar_with(p, tarfile.GNU_FORMAT, ["a.tsv", "b.tsv"], [fifo])
    assert _scan_tar(p) is None
    assert _tar_files(p) == _tarfile_files(p) and len(_tar_files(p)) == 2


def test_a_packed_folder_indexes_as_tarfile_does(tmp_path):
    from sapphyre.utils.checkpoint import flat_members, pack_flat
    d = _folder(tmp_path)
    pack_flat(d)
    tar = str(d / ".checkpoint.tar")
    assert flat_members(d) == {name.removeprefix("./"): (tar, o, s) for name, o, s in _tarfile_files(tar)}
