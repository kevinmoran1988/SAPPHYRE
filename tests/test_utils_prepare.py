"""Auto-generated unit tests for sapphyre/utils/prepare.py.

Each assertion records the function's real output, captured by importing
and running it in a clean interpreter under two hash seeds. Regenerate or
extend by hand; see tests/README.md.
"""

from sapphyre.utils.prepare import truncate_taxa
from sapphyre.utils.prepare import check_nt_residues
from sapphyre.utils.prepare import _has_long_sequence


def test_truncate_taxa():
    assert (truncate_taxa('sample_R1', '.fa')) == ('sample.fa')
    assert (truncate_taxa('sample', '.fa')) == ('sample.fa')
    # bcl2fastq segment index after the mate marker: both come off, so every
    # chunk of one library lands on the same taxa name.
    assert (truncate_taxa('sample_L002_R1_002', '.fa')) == ('sample_L002.fa')
    assert (truncate_taxa('sample_L002_R2_004', '.fa')) == ('sample_L002.fa')
    assert (truncate_taxa('SRR11262222_1', '.fa')) == ('SRR11262222.fa')
    assert (truncate_taxa('AB59883955_S39_L001_R1', '.fa')) == ('AB59883955_S39_L001.fa')
    assert (truncate_taxa('GCA_905146935.1_idScaPyra1.1_genomic', '.fa')) == (
        'GCA_905146935.1_idScaPyra1.1_genomic.fa'
    )


def test_check_nt_residues():
    assert (check_nt_residues('rec1', 'ACGTN')) == (None)


def test_has_long_sequence(tmp_path):
    """Genome-vs-reads detection reads blocks, so partial lines must carry."""
    wrapped = "\n".join(("ACGT" * 15000)[i:i + 80] for i in range(0, 60000, 80))
    long_fa = tmp_path / "long.fa"
    long_fa.write_text(f">c1\n{wrapped}\n")
    reads_fa = tmp_path / "reads.fa"
    reads_fa.write_text("".join(f">r{i}\n{'ACGT' * 25}\n" for i in range(500)))
    # A record only long enough at EOF, with no trailing newline.
    eof_fa = tmp_path / "eof.fa"
    eof_fa.write_text(f">c1\n{wrapped}")
    exact_fa = tmp_path / "exact.fa"
    exact_fa.write_text(">c1\n" + "A" * 50000 + "\n")

    assert (_has_long_sequence(long_fa, 50000)) == (True)
    assert (_has_long_sequence(reads_fa, 50000)) == (False)
    assert (_has_long_sequence(eof_fa, 50000)) == (True)
    # Threshold is exclusive: exactly 50000 bases is not a genome.
    assert (_has_long_sequence(exact_fa, 50000)) == (False)
    # A block size that splits lines gives the same answers.
    assert (_has_long_sequence(long_fa, 50000, block=7)) == (True)
    assert (_has_long_sequence(reads_fa, 50000, block=7)) == (False)
    assert (_has_long_sequence(eof_fa, 50000, block=7)) == (True)


def test_scaffold_names_skip_leading_whitespace_and_bad_names_are_refused():
    from types import SimpleNamespace
    import pytest
    from sapphyre.utils.prepare import GenomicProcessor, _Scaffold
    assert _Scaffold(" chr1 some description", 0, False, False).name == "chr1"
    assert _Scaffold("\tNC_1.1|organism", 0, False, False).name == "NC_1.1"

    def end(header, dup=False):
        sc = _Scaffold(header, 0, dup, False)
        fake = SimpleNamespace(_scaffold=sc, input_tags={}, scaffold_names=set())
        GenomicProcessor._end_scaffold(fake, 0, False, [], b"", "g.fa", [])

    for header in (" ", "|chr1|x", "chr 1|x"):
        with pytest.raises(ValueError, match="a scaffold is named by"):
            end(header)
    with pytest.raises(ValueError, match="Duplicate scaffold name 'chr1'.*first word"):
        end("chr1 copy", dup=True)
