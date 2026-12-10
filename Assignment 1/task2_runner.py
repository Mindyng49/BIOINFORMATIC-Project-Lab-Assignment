
from pathlib import Path
import pandas as pd

from msa import build_msa
from conservation import sp_score, conservation_score


# Find the Assignment 1 folder and data file
BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"

INPUT_FILE = DATA_DIR / "protein_sequences.csv"


def run_task2():

    # Read protein sequences
    dataframe = pd.read_csv(INPUT_FILE)

    dataframe["gene"] = (
    dataframe["gene"].str.strip().str.upper()
)

    results = []
    alignments = []

    # Process each protein family
    for gene, group in dataframe.groupby("gene"):

        sequences = group["sequence"].dropna().tolist()

        # Skip families with fewer than two sequences
        if len(sequences) < 2:
            continue

        print(f"\nProcessing {gene}...")
        
        # Build multiple sequence alignment
        alignment = build_msa(sequences)

        # Calculate scores
        pairwise_score = sp_score(alignment)
        conservation = conservation_score(alignment)

        # Save summary
        results.append({
            "gene": gene,
            "number_of_sequences": len(sequences),
            "alignment_length": len(alignment[0]),
            "sp_score": pairwise_score,
            "conservation_score": conservation
        })

        # Save aligned sequences
        for i, aligned_sequence in enumerate(alignment):
            alignments.append({
                "gene": gene,
                "sequence_number": i + 1,
                "aligned_sequence": aligned_sequence
            })

        print("SP score:", pairwise_score)
        print("Conservation score:", conservation)

    # Save results
    results_df = pd.DataFrame(results)
    alignments_df = pd.DataFrame(alignments)

    results_df.to_csv(
        DATA_DIR / "task2_results.csv",
        index=False
    )

    alignments_df.to_csv(
        DATA_DIR / "task2_alignments.csv",
        index=False
    )

    print("\nTask 2 completed!")
    print("Protein families processed:", len(results_df))
    print("Results saved in:", DATA_DIR)


if __name__ == "__main__":
    run_task2()
