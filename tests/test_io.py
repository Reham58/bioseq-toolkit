import io
import pytest
from bioseq.io import parse_fasta, read_fasta, write_fasta
from bioseq.sequence import DNASequence

SAMPLE = """>seq1 first sequence
ATGCATGC
ATGC
>seq2 second sequence
GGGGCCCC
"""


class TestParseFasta:
    def test_reads_two_records(self):
        records = list(parse_fasta(io.StringIO(SAMPLE)))
        assert len(records) == 2

    def test_joins_wrapped_lines(self):
        records = list(parse_fasta(io.StringIO(SAMPLE)))
        assert records[0][2] == "ATGCATGCATGC"

    def test_splits_id_from_description(self):
        records = list(parse_fasta(io.StringIO(SAMPLE)))
        assert records[0][0] == "seq1"
        assert records[0][1] == "first sequence"

    def test_blank_lines_ignored(self):
        records = list(parse_fasta(io.StringIO(">a\n\nATGC\n\n")))
        assert records[0][2] == "ATGC"

    def test_comment_lines_ignored(self):
        records = list(parse_fasta(io.StringIO("; a comment\n>a\nATGC\n")))
        assert len(records) == 1

    def test_sequence_before_header_raises(self):
        with pytest.raises(ValueError, match="before the first header"):
            list(parse_fasta(io.StringIO("ATGC\n>a\nATGC\n")))

    def test_empty_input(self):
        assert list(parse_fasta(io.StringIO(""))) == []


class TestRoundTrip:
    def test_write_then_read(self, tmp_path):
        records = [DNASequence("ATGC" * 30, "r1", "long one"),
                   DNASequence("GGCC", "r2")]
        path = tmp_path / "out.fasta"
        write_fasta(records, path)
        back = read_fasta(path)
        assert back == records

    def test_lines_are_wrapped(self, tmp_path):
        path = tmp_path / "wrapped.fasta"
        write_fasta([DNASequence("A" * 150, "r1")], path, line_length=60)
        body = [l for l in path.read_text().split("\n") if l and not l.startswith(">")]
        assert max(len(l) for l in body) == 60

    def test_description_preserved(self, tmp_path):
        path = tmp_path / "d.fasta"
        write_fasta([DNASequence("ATGC", "r1", "with description")], path)
        assert read_fasta(path)[0].description == "with description"
