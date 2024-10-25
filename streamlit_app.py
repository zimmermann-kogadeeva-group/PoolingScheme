#!/usr/bin/env python3

import json
import pandas as pd
import streamlit as st

from pooling_scheme import get_scheme


def main():
    st.title("Create a pooling scheme")

    # Give the option to upload table with compound names
    st.markdown(
        """
        Table with compound names (which is optional) should contain columns in
        the following order:
        1. Names  
        2. MZ (optional)  
        3. RT (optional)  
        """
    )
    compounds = st.file_uploader(
        "Upload table with compounds:",
        type=["csv", "xlsx"],
        key="compounds",
    )

    # Create boxes to input parameters
    col1, col2, col3 = st.columns(3)
    with col1:
        num_pools = st.number_input(
            "Number of pools", 10, key="num_pools", max_value=92
        )
    with col2:
        num_repl = st.number_input(
            "Number of replicates", value=4, min_value=2, key="num_repl"
        )
    with col3:
        overlap = st.number_input("Overlap size", 2, key="overlap")

    # Optional arguments
    st.markdown("Optional arguments:")
    col1, col2, col3 = st.columns(3)
    with col1:
        num_drugs = st.number_input("num_drugs", value=None, step=1, key="num_drugs")
    with col2:
        cap = st.number_input("cap", value=None, step=1, key="cap")
    with col3:
        seed = st.number_input("seed", value=None, step=1, key="seed")

    # Create the pooling scheme
    pool_scheme = get_scheme(num_pools, num_repl, overlap, num_drugs, cap, seed)

    # Check if a table with compound names was given
    if compounds is not None:
        # Read in the table correctly based on the format
        if compounds.name.endswith(".csv"):
            df_comps = pd.read_csv(compounds)
        elif compounds.name.endswith(".xlsx"):
            df_comps = pd.read_excel(compounds)
        else:
            raise ValueError("Unknown file format")

        # Make sure that the number of compounds given in the table does not
        # exceed the capacity of the pooling scheme
        num_comps = df_comps.shape[0]
        max_num_comps = pool_scheme.shape[0]

        # If number of compounds exceeds the capacity of the pooling scheme
        # show the message
        if num_comps > max_num_comps:
            st.write(
                "Too many compounds given: increase number "
                "of pools or decrease number of replicates!"
            )
        # Otherwise, add the labels to the pooling scheme
        else:
            comp_names = df_comps.iloc[:, 0]
            pool_scheme = pool_scheme.iloc[:num_comps].set_index(comp_names)
            st.write(pool_scheme)

    else:
        st.write(pool_scheme)


if __name__ == "__main__":
    main()
