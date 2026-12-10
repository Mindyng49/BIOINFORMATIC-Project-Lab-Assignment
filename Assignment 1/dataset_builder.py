
import time
import json
from pathlib import Path
from datetime import datetime

import pandas as pd

from uniprot_retrieval import retrieve_uniprot_family


def select_eligible_partners(interactions, seed_protein, limit=20):
    """
    Select the first eligible interaction partners from STRING.
    """

    families = {}

    # Retrieve the seed protein family first
    seed_family = retrieve_uniprot_family(seed_protein)

    human_seed = seed_family[
        seed_family["organism_id"] == 9606
    ]

    if seed_family["organism_id"].nunique() < 3:
        raise ValueError("Seed protein has fewer than 3 species.")

    if human_seed.empty or human_seed.iloc[0]["length"] > 1000:
        raise ValueError("Seed protein does not meet the human length rule.")

    families[seed_protein] = seed_family

    selected = []
    report_records = []
    checked = set()

    # Check STRING partners from highest score to lowest
    interactions = interactions.sort_values(
        by="score",
        ascending=False
    )

    for _, row in interactions.iterrows():

        protein_a = row["preferredName_A"]
        protein_b = row["preferredName_B"]

        if protein_a.upper() == seed_protein.upper():
            partner = protein_b
        else:
            partner = protein_a

        if partner.upper() == seed_protein.upper():
            continue

        if partner.upper() in checked:
            continue

        checked.add(partner.upper())

        # Retrieve the partner's reviewed UniProt family
        family = retrieve_uniprot_family(partner)

        species_count = family["organism_id"].nunique()

        human_entries = family[
            family["organism_id"] == 9606
        ]

        human_length = (
            human_entries.iloc[0]["length"]
            if not human_entries.empty
            else None
        )

        eligible = (
            species_count >= 3
            and human_length is not None
            and human_length <= 1000
        )

        report_records.append({
            "gene": partner,
            "score": row["score"],
            "species_count": species_count,
            "human_length": human_length,
            "eligible": eligible
        })

        if eligible:
            selected.append(partner)
            families[partner] = family

            print(
                f"Selected {partner}: "
                f"{species_count} species, "
                f"{human_length} amino acids"
            )

        else:
            print(f"Skipped {partner}")

        if len(selected) == limit:
            break

        time.sleep(1)

    report = pd.DataFrame(report_records)

    print("\nTotal selected partners:", len(selected))
    print("Total proteins including seed:", len(families))

    return families, report



def save_dataset(families, report, network):
    """
    Save selected proteins and UniProt sequences as CSV files.
    """

    from pathlib import Path
    from datetime import datetime

    data_folder = Path(__file__).parent / "data"
    data_folder.mkdir(exist_ok=True)

    retrieval_date = datetime.now().astimezone().isoformat()

    protein_records = []
    sequence_records = []

    for gene, family in families.items():

        human_entries = family[
            family["organism_id"] == 9606
        ]

        human_length = (
            int(human_entries.iloc[0]["length"])
            if not human_entries.empty
            else None
        )

        protein_records.append({
            "gene": gene,
            "species_count": int(
                family["organism_id"].nunique()
            ),
            "human_length": human_length
        })

        for record in family.to_dict(orient="records"):
            record["retrieval_date"] = retrieval_date
            sequence_records.append(record)

    # Save selected proteins
    selected_df = pd.DataFrame(protein_records)

    selected_df.to_csv(
        data_folder / "selected_proteins.csv",
        index=False
    )

    # Save protein sequences
    sequence_df = pd.DataFrame(sequence_records)

    sequence_df.to_csv(
        data_folder / "protein_sequences.csv",
        index=False
    )

        # Add retrieval date to network data
    if not network.empty:
        network["retrieval_date"] = retrieval_date

    # Save STRING network interactions
    network.to_csv(
        data_folder / "ppi_network.csv",
        index=False
    )

    print("\nDataset saved successfully!")
    print("Saved location:", data_folder)


if __name__ == "__main__":

    from ppi_retrieval import (
        retrieve_ppi_string,
        retrieve_ppi_network
    )

    interactions = retrieve_ppi_string("RAD51")

    families, report = select_eligible_partners(
        interactions,
        "RAD51",
        limit=20
    )

        # Get the names of all 21 selected proteins
    protein_names = list(families.keys())

    # Retrieve interactions among the 21 proteins
    network = retrieve_ppi_network(protein_names)

    print("\nSTRING Network:")
    print(network[[
        "preferredName_A",
        "preferredName_B",
        "score"
    ]])

    print("\nTotal network interactions:", len(network))

    print("\nSelection Report:")
    print(report)

    print("\nSelected Proteins:")
    print(list(families.keys()))

    # Save the results
    save_dataset(families, report, network)
