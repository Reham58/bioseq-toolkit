# data

**`two_records.fasta`** — synthetic. Two records of randomly generated bases, 120 and 60, with headers that say so. Not from any database. Its only purpose is to test that `read_fasta` returns both records rather than dropping the last one, which is the failure mode when the final save after the loop is missing.

**`sequence.fasta`** — human TP53 messenger RNA, transcript variant 1. NCBI RefSeq accession `NM_000546.6`, 2512 bp. Downloaded from https://www.ncbi.nlm.nih.gov/nuccore/NM_000546 on 26 December 2026. Used to test the reader against a real record: the length `read_fasta` reports matches the bp figure on the NCBI record page.
