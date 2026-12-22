"""Reading and writing FASTA.

Written as a generator so a large file is never held in memory at once.
"""

from .sequence import DNASequence


def parse_fasta(handle):
    """Yield (identifier, description, sequence) from an open file or any
    iterable of lines. Blank lines and comments are skipped.

    Raises ValueError if sequence data appears before any header, which is
    the usual sign of a truncated file.
    """
    identifier, description, chunks = None, "", []
    for raw in handle:
        line = raw.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            if identifier is not None:
                yield identifier, description, "".join(chunks)
            header = line[1:].strip().split(None, 1)
            identifier = header[0] if header else ""
            description = header[1] if len(header) > 1 else ""
            chunks = []
        else:
            if identifier is None:
                raise ValueError("sequence data found before the first header line")
            chunks.append(line)
    if identifier is not None:
        yield identifier, description, "".join(chunks)


def read_fasta(path):
    """Read a FASTA file into a list of DNASequence objects."""
    with open(path) as handle:
        return [DNASequence(seq, identifier, description)
                for identifier, description, seq in parse_fasta(handle)]


def write_fasta(records, path, line_length=60):
    """Write DNASequence objects to a FASTA file, wrapped at line_length."""
    with open(path, "w") as out:
        for rec in records:
            header = f">{rec.id}"
            if rec.description:
                header += f" {rec.description}"
            out.write(header + "\n")
            for i in range(0, len(rec.seq), line_length):
                out.write(rec.seq[i:i + line_length] + "\n")
