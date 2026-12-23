
import requests
import pandas as pd


SPECIES = {
    9606: "Human",
    10090: "Mouse",
    10116: "Rat",
    9913: "Bovine",
    9031: "Chicken",
    8355: "African clawed frog",
    7955: "Zebrafish",
    7227: "Fruit fly"
}

UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/search"


def retrieve_uniprot_family(gene_name):
    """
    Retrieve reviewed UniProt sequences for one gene
    across the eight required species.
    """

    organism_query = " OR ".join(
        f"organism_id:{tax_id}" for tax_id in SPECIES
    )

    query = (
        f"gene:{gene_name} AND "
        f"reviewed:true AND "
        f"({organism_query})"
    )

    params = {
        "query": query,
        "format": "json",
        "fields": (
            "accession,gene_primary,organism_id,"
            "organism_name,length,sequence"
        ),
        "size": 500
    }

    response = requests.get(
        UNIPROT_URL,
        params=params,
        timeout=30
    )

    response.raise_for_status()

    results = response.json().get("results", [])

    records = []

    for entry in results:

        primary_gene = entry.get("genes", [{}])[0].get(
            "geneName", {}
        ).get("value", "")

        organism_id = entry.get("organism", {}).get("taxonId")

        sequence_data = entry.get("sequence", {})

        sequence = sequence_data.get("value", "")

        length = sequence_data.get("length", 0)

        if primary_gene.upper() != gene_name.upper():
            continue

        if organism_id not in SPECIES:
            continue

        records.append({
            "gene": primary_gene,
            "organism_id": organism_id,
            "organism": SPECIES[organism_id],
            "accession": entry.get("primaryAccession"),
            "length": length,
            "sequence": sequence
        })

    return pd.DataFrame(records, columns=[
        "gene",
        "organism_id",
        "organism",
        "accession",
        "length",
        "sequence"
    ])


if __name__ == "__main__":

    family = retrieve_uniprot_family("RAD51")

    print("RAD51 UniProt Family")

    print(family[[
        "gene",
        "organism",
        "accession",
        "length"
    ]])

    print("\nNumber of entries:", len(family))

    print("\nNumber of species:",
          family["organism_id"].nunique())
