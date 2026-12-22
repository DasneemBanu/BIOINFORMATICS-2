
import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import networkx as nx
import pandas as pd
import streamlit as st
from scipy.stats import spearmanr


# --------------------------------------------------
# PATH CONFIGURATION
# --------------------------------------------------

# Locate the ASSIGNMENT_1 directory
ASSIGNMENT_DIR = Path(__file__).resolve().parent.parent

# Add ASSIGNMENT_1 to Python's module search path
# This allows Python to locate rac1_pipeline
if str(ASSIGNMENT_DIR) not in sys.path:
    sys.path.insert(0, str(ASSIGNMENT_DIR))


# --------------------------------------------------
# RAC1 PIPELINE IMPORTS
# --------------------------------------------------

from rac1_pipeline.conservation import (
    build_msa,
    column_entropy,
    conservation_score,
    sp_score,
)

from rac1_pipeline.network_analysis import (
    generate_network,
    get_centralities,
)

from rac1_pipeline.string_uniprot import (
    load_cached_rac1_dataset,
)


# --------------------------------------------------
# DATA CONFIGURATION
# --------------------------------------------------

CACHE_DIR = ASSIGNMENT_DIR / "data" / "cache"

CENTRALITIES = [
    "degree_centrality",
    "betweenness_centrality",
    "closeness_centrality",
    "eigenvector_centrality",
    "pagerank",
]


# --------------------------------------------------
# DATASET LOADING
# --------------------------------------------------

@st.cache_data(show_spinner="Loading cached RAC1 dataset...")
def get_dataset(cache_dir: str):
    return load_cached_rac1_dataset(Path(cache_dir))


# --------------------------------------------------
# NETWORK ANALYSIS
# --------------------------------------------------

@st.cache_data(show_spinner="Computing interaction network and centralities...")
def compute_network_and_centralities(
    net_df: pd.DataFrame,
    proteins_tuple: tuple[str, ...]
):
    graph = generate_network(net_df)

    for protein in proteins_tuple:
        graph.add_node(protein)

    cent = get_centralities(graph)

    return graph, cent


# --------------------------------------------------
# MULTIPLE SEQUENCE ALIGNMENT
# --------------------------------------------------

@st.cache_data(show_spinner="Building MSA for selected protein...")
def cached_msa_for_protein(seqs_tuple: tuple[str, ...]) -> list[str]:
    return build_msa(list(seqs_tuple))


@st.cache_data(show_spinner="Computing MSAs and conservation scores across 21 proteins...")
def compute_all_conservation(
    families_data: dict,
    proteins_tuple: tuple[str, ...]
) -> pd.DataFrame:

    rows = []

    for protein in proteins_tuple:

        seqs = [
            entry["sequence"]
            for species_entries in families_data.get(protein, {}).values()
            for entry in species_entries
            if entry.get("sequence")
        ]

        msa = build_msa(seqs)

        rows.append(
            {
                "protein": protein,
                "conservation": conservation_score(msa),
            }
        )

    return pd.DataFrame(rows)


# --------------------------------------------------
# LOAD RAC1 DATASET
# --------------------------------------------------

data = get_dataset(str(CACHE_DIR))

proteins = data["metadata"]["selected_21_proteins"]
proteins_tuple = tuple(proteins)

families = data["families"]
net_df = data["network_df"]


# --------------------------------------------------
# 1. PPI DATA
# --------------------------------------------------

st.header("1. PPI Data")

st.write(
    f"Proteins: {len(proteins)} | Interactions: {len(net_df)}"
)

st.dataframe(
    net_df,
    use_container_width=True
)

g, cent_df = compute_network_and_centralities(
    net_df,
    proteins_tuple
)

net_col, _ = st.columns([1.35, 0.65])

with net_col:

    fig, ax = plt.subplots(figsize=(5.5, 3.6))

    nx.draw(
        g,
        with_labels=True,
        node_size=300,
        font_size=7.5,
        width=1.1,
        ax=ax
    )

    fig.tight_layout()

    st.pyplot(
        fig,
        use_container_width=True
    )

    plt.close(fig)


# --------------------------------------------------
# 2. CENTRALITY MEASURES
# --------------------------------------------------

st.header("2. Centrality Measures")

st.dataframe(
    cent_df,
    use_container_width=True
)

st.caption(
    "Degree = direct partners (hubs); Betweenness = shortest-path bridges; "
    "Closeness = reach speed; Eigenvector = links to well-connected nodes; "
    "PageRank = overall link/neighbour importance."
)


# --------------------------------------------------
# 3. CONSERVATION FOR CHOSEN PROTEIN
# --------------------------------------------------

st.header("3. Conservation")

chosen = st.selectbox(
    "Select protein",
    proteins
)

chosen_seqs = tuple(
    entry["sequence"]
    for species_entries in families[chosen].values()
    for entry in species_entries
    if entry.get("sequence")
)

msa = cached_msa_for_protein(chosen_seqs)

if msa:

    st.write(
        f"SP score: {sp_score(msa)} | "
        f"Family conservation: {conservation_score(msa):.4f}"
    )

    st.text("\n".join(msa))

    max_bits = math.log2(20)

    n_rows = len(msa)
    width = len(msa[0])

    col_cons = [
        max_bits - column_entropy(
            [
                row[i] if i < len(row) else "-"
                for row in msa
            ]
        )
        if sum(
            1 for row in msa
            if (row[i] if i < len(row) else "-") == "-"
        ) / n_rows <= 0.5
        else float("nan")
        for i in range(width)
    ]

    st.line_chart(
        pd.DataFrame(
            {"conservation": col_cons}
        )
    )

else:

    st.warning(
        f"No sequences available for {chosen}."
    )


# --------------------------------------------------
# 4. ANALYSIS & SPEARMAN CORRELATION
# --------------------------------------------------

st.header("4. Analysis and interpretation")

try:

    fam_cons_df = compute_all_conservation(
        families,
        proteins_tuple
    )

    merged = pd.merge(
        cent_df,
        fam_cons_df,
        on="protein",
        how="inner"
    )

    corr_rows = []

    for measure in CENTRALITIES:

        valid = merged[
            [measure, "conservation"]
        ].dropna()

        if len(valid) >= 2:

            res = spearmanr(
                valid[measure],
                valid["conservation"]
            )

            r_val = (
                round(float(res.statistic), 4)
                if pd.notna(res.statistic)
                else None
            )

            p_val = (
                round(float(res.pvalue), 4)
                if pd.notna(res.pvalue)
                else None
            )

        else:

            r_val, p_val = None, None

        corr_rows.append(
            {
                "measure": measure,
                "spearman_r": r_val,
                "p_value": p_val,
            }
        )

    corr_df = pd.DataFrame(corr_rows)

    left_col, right_col = st.columns(
        [1.25, 1],
        gap="medium"
    )

    with left_col:

        metric = st.selectbox(
            "Centrality for scatter plot",
            CENTRALITIES
        )

        fig2, ax2 = plt.subplots(
            figsize=(5, 3.2)
        )

        ax2.scatter(
            merged[metric],
            merged["conservation"],
            s=28
        )

        ax2.set_xlabel(
            metric,
            fontsize=9
        )

        ax2.set_ylabel(
            "Conservation",
            fontsize=9
        )

        ax2.tick_params(
            labelsize=8
        )

        fig2.tight_layout()

        st.pyplot(
            fig2,
            use_container_width=True
        )

        plt.close(fig2)

    with right_col:

        st.markdown(
            "**Spearman Correlation (All 5 Measures)**"
        )

        st.write("")

        st.dataframe(
            corr_df,
            use_container_width=True,
            hide_index=True,
            column_config={
                "measure": st.column_config.TextColumn(
                    "measure"
                ),
                "spearman_r": st.column_config.NumberColumn(
                    "spearman_r",
                    format="%.4f"
                ),
                "p_value": st.column_config.NumberColumn(
                    "p_value",
                    format="%.4f"
                ),
            },
        )

    st.write(
        "**Biologist's question:** Are proteins with more interaction partners also more conserved?"
    )

    st.write(
        "In this RAC1 set, sequence conservation shows no strong consistent correlation with "
        "network centrality across the five measures. High-centrality proteins often contain "
        "variable regions outside conserved catalytic or binding sites, so high network "
        "importance does not automatically mean uniformly higher sequence conservation."
    )

    st.markdown(
        """
        **Why this may not hold in general:**
        - **Network & sampling bias:** High-confidence STRING filtering (>= 0.7) around a single RAC1 seed and a 21-protein cap create a localized subnetwork with limited species coverage, skewing centrality rankings and conservation estimates.
        - **Alignment & family scope:** Whole-sequence alignments average conservation across full protein lengths rather than specific binding interfaces, while evolutionary pressure on hubs differs across protein families and pathways.
        """
    )

except Exception as exc:

    st.exception(exc)
