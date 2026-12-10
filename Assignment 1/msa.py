
from pathlib import Path
import sys

# Find the BIO_II_LAB folder
PROJECT_ROOT = Path(__file__).resolve().parent.parent

# Allow Python to import files from BIO_II_LAB
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

# Import the pairwise alignment algorithm from Lab 2
import pairwise_alignment as pa


def find_centre(sequences):
    """
    Find the centre sequence using pairwise alignment scores.
    The sequence with the highest total score is selected.
    """

    total_scores = [0] * len(sequences)

    for i in range(len(sequences)):
        for j in range(len(sequences)):

            if i == j:
                continue

            result = pa.align(
                sequences[i],
                sequences[j],
                match=2,
                mismatch=-1,
                gap=-2,
                mode="global"
            )

            total_scores[i] += result.score

    centre_index = total_scores.index(max(total_scores))

    return centre_index


def split_alignment(aligned_centre, aligned_sequence):
    """
    Separate a pairwise alignment into insertions
    and aligned characters relative to the centre.
    """

    insertions = [""]

    aligned_positions = []

    for centre_char, sequence_char in zip(
        aligned_centre, aligned_sequence
    ):

        if centre_char == "-":
            insertions[-1] += sequence_char

        else:
            aligned_positions.append(sequence_char)
            insertions.append("")

    return insertions, aligned_positions


def build_msa(sequences):
    """
    Build a Multiple Sequence Alignment using the Centre-Star method.
    """

    # Step 1: Find the centre sequence
    centre_index = find_centre(sequences)
    centre = sequences[centre_index]

    pairwise_alignments = []

    # Step 2: Align every sequence against the centre
    for i in range(len(sequences)):

        if i == centre_index:
            insertions = [""] * (len(centre) + 1)
            aligned_positions = list(centre)

        else:
            result = pa.align(
                centre,
                sequences[i],
                match=2,
                mismatch=-1,
                gap=-2,
                mode="global"
            )

            insertions, aligned_positions = split_alignment(
                result.aligned1,
                result.aligned2
            )

        pairwise_alignments.append(
            (insertions, aligned_positions)
        )

    # Step 3: Find the maximum insertion length at each position
    max_insertions = []

    for position in range(len(centre) + 1):
        maximum = max(
            len(alignment[0][position])
            for alignment in pairwise_alignments
        )

        max_insertions.append(maximum)

    # Step 4: Combine all pairwise alignments
    final_alignment = []

    for insertions, aligned_positions in pairwise_alignments:

        aligned_sequence = ""

        for position in range(len(centre) + 1):

            # Add insertion and fill missing spaces with gaps
            aligned_sequence += insertions[position].ljust(
                max_insertions[position], "-"
            )

            # Add the centre-aligned amino acid
            if position < len(centre):
                aligned_sequence += aligned_positions[position]

        final_alignment.append(aligned_sequence)

    return final_alignment


if __name__ == "__main__":
    sequences = [
        "ACGT",
        "ATCGT",
        "ATTTCGT"
    ]

    alignment = build_msa(sequences)

    print("Multiple Sequence Alignment:")

    for sequence in alignment:
        print(sequence)

    print("\nAlignment lengths:")

    for sequence in alignment:
        print(len(sequence))

    print("\nCheck original sequences:")

    for sequence in alignment:
        print(sequence.replace("-", ""))

