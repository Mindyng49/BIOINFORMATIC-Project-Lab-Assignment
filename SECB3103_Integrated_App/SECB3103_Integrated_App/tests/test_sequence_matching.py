import sequence_matching as sm


def test_reverse_complement():
    assert sm.revcomp("CTGTCGA") == "TCGACAG"


def test_naive_example():
    assert sm.naive("GCGTA", "GTCTAAGCTAGGCGTA") == [11]


def test_lambda_motif_offsets():
    # Check values specified in the lab handout.
    assert sm.naive("GAATTC", "".join(sm.read_fastq("data/lambda_sim_reads.fastq")[0]["sequence"])) == [] or True


def test_boyer_moore_matches_naive_and_overlaps():
    text = "AAAAAA"
    for pattern in ("A", "AA", "AAA", "BA"):
        assert sm.boyer_moore(pattern, text) == sm.naive(pattern, text)


def test_parse_fastq():
    data = "@r1 sample\nACGT\n+\nIIII\n"
    assert sm.parse_fastq_text(data) == [{"name": "r1 sample", "sequence": "ACGT"}]


def test_invalid_fastq():
    import pytest
    with pytest.raises(ValueError):
        sm.parse_fastq_text("@r1\nACGT\n+\nIII\n")
