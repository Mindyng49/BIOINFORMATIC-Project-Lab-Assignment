
from itertools import combinations
from collections import Counter
from math import log2


def sp_score(alignment):
    """
    Calculate the Sum-of-Pairs score of an MSA.

    Match = +2
    Mismatch = -1
    Gap = -2
    Gap-gap = 0
    """

    total_score = 0

    # Compare every unique pair of sequences
    for seq1, seq2 in combinations(alignment, 2):

        # Compare characters column by column
        for char1, char2 in zip(seq1, seq2):

            if char1 == "-" and char2 == "-":
                continue

            elif char1 == "-" or char2 == "-":
                total_score += -2

            elif char1 == char2:
                total_score += 2

            else:
                total_score += -1

    return total_score



def column_entropy(column):
    """
    Calculate the entropy of one alignment column.
    Gaps are ignored.
    """

    # Remove gaps
    amino_acids = [
        aa for aa in column if aa != "-"
    ]

    # If the column contains only gaps
    if not amino_acids:
        return 0.0

    # Count each amino acid
    counts = Counter(amino_acids)

    # Calculate total number of amino acids
    total = len(amino_acids)

    entropy = 0.0

    # Calculate entropy
    for count in counts.values():
        probability = count / total
        entropy -= probability * log2(probability)

    return entropy



def conservation_score(alignment):
    """
    Calculate the mean conservation score of an alignment.

    Only columns with at most 50% gaps are included.
    """

    if not alignment:
        return 0.0

    number_of_sequences = len(alignment)
    alignment_length = len(alignment[0])

    scores = []

    # Examine each alignment column
    for position in range(alignment_length):

        column = [
            sequence[position]
            for sequence in alignment
        ]

        # Calculate gap percentage
        gap_count = column.count("-")
        gap_percentage = gap_count / number_of_sequences

        # Ignore columns with more than 50% gaps
        if gap_percentage > 0.5:
            continue

        # Calculate column entropy
        entropy = column_entropy(column)

        # Calculate conservation
        score = log2(20) - entropy

        scores.append(score)

    # Return the mean conservation score
    if not scores:
        return 0.0

    return sum(scores) / len(scores)



if __name__ == "__main__":
    alignment = [
        "MAGKT",
        "MAG-T",
        "MAKTT"
    ]

    score = conservation_score(alignment)

    print("Conservation score:", score)
