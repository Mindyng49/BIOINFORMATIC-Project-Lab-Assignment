
from pathlib import Path

import pandas as pd
import streamlit as st


# Locate the data folder
DATA_DIR = Path(__file__).resolve().parent / "data"


@st.cache_data
def load_data():
    """Load saved data for the Task 5 dashboard."""

    selected = pd.read_csv(DATA_DIR / "selected_proteins.csv")
    sequences = pd.read_csv(DATA_DIR / "protein_sequences.csv")
    interactions = pd.read_csv(DATA_DIR / "ppi_network.csv")
    centrality = pd.read_csv(DATA_DIR / "centrality_results.csv")

    return selected, sequences, interactions, centrality


def show_task5_page():

    st.title("Protein Conservation and Connectivity")
    st.write(
        "Explore protein interactions, network centrality, "
        "multiple sequence alignments and conservation scores."
    )

    try:
        selected, sequences, interactions, centrality = load_data()

    except FileNotFoundError as error:
        st.error(f"Cannot find a required data file: {error}")
        st.info("Please check that all CSV files are inside the data folder.")
        return

    st.success("All data files loaded successfully!")

    # Display basic dataset information
    col1, col2, col3 = st.columns(3)

    col1.metric("Selected Proteins", len(selected))
    col2.metric("Protein Interactions", len(interactions))
    col3.metric("Protein Sequences", len(sequences))

    st.subheader("Selected Proteins")
    st.dataframe(selected, use_container_width=True)


if __name__ == "__main__":
    show_task5_page()
