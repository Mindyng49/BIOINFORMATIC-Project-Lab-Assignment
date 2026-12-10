
import requests
import pandas as pd


def retrieve_ppi_string(target_protein):
    """
    Retrieve human protein interaction partners from STRING.

    Parameters:
        target_protein (str): Name of the target protein.

    Returns:
        pd.DataFrame: Interaction partners sorted by combined score.
    """

    url = "https://string-db.org/api/json/interaction_partners"

    params = {
        "identifiers": target_protein,
        "species": 9606,
        "required_score": 700,
        "limit": 1000,
        "caller_identity": "SECB3103_Assignment"
    }

    response = requests.get(url, params=params, timeout=30)

    response.raise_for_status()

    data = response.json()

    dataframe = pd.DataFrame(data)

    if dataframe.empty:
        return dataframe

    dataframe = dataframe[dataframe["score"] >= 0.7]

    dataframe = dataframe.sort_values(
        by="score",
        ascending=False
    ).reset_index(drop=True)

    return dataframe


def retrieve_ppi_network(proteins):
    """
    Retrieve STRING interactions among a list of proteins.

    Parameters:
        proteins (list): List of protein names.

    Returns:
        pd.DataFrame: Interactions among the proteins.
    """

    url = "https://string-db.org/api/json/network"

    # STRING accepts multiple protein names separated by carriage returns
    identifiers = "\r".join(proteins)

    params = {
        "identifiers": identifiers,
        "species": 9606,
        "required_score": 700,
        "caller_identity": "SECB3103_Assignment"
    }

    response = requests.get(
        url,
        params=params,
        timeout=30
    )

    response.raise_for_status()

    data = response.json()

    dataframe = pd.DataFrame(data)

    if dataframe.empty:
        return dataframe

    dataframe = dataframe[
        dataframe["score"] >= 0.7
    ]

    dataframe = dataframe.sort_values(
        by="score",
        ascending=False
    ).reset_index(drop=True)

    return dataframe


if __name__ == "__main__":
    result = retrieve_ppi_string("RAD51")

    print("RAD51 Interaction Partners")
    print(result[["preferredName_A", "preferredName_B", "score"]])

    print("\nTotal interactions:", len(result))
