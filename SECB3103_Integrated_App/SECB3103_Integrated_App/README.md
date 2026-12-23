# SECB3103 Bioinformatics Lab App

Integrated Streamlit application containing Lab 1 protein retrieval, Lab 2 pairwise alignment, Assignment 1 conservation/connectivity, and Lab 3 sequence matching.

## Run locally

```bash
py -m venv .venv
.venv\Scripts\activate
py -m pip install -r requirements.txt
py -m streamlit run A1_app.py
```

## Sequence Matching (Lab 3)

The new **Lab 3 - Sequence Matching** section has three tabs: Genome, Matching, and Report. It fetches NCBI nucleotide FASTA records, parses FASTQ reads, searches forward and reverse-complement reads using the naive or Boyer-Moore bad-character algorithm, compares execution times, and exports CSV reports. The bundled `data/lambda_sim_reads.fastq` is the lab's 15,000-read dataset; the default analysis uses the first 100 reads.

## Project files

- `A1_app.py` — integrated app and navigation
- `sequence_matching.py` — genome retrieval, FASTQ parsing, reverse complement, naive and Boyer-Moore matching
- `data/lambda_sim_reads.fastq` — provided read dataset
- `tests/test_sequence_matching.py` — unit tests for the new module
- Existing Lab 1, Lab 2 and Assignment 1 files are retained.

## Notes

NCBI retrieval requires an internet connection. The app keeps the selected genome and results in per-user Streamlit session state.
