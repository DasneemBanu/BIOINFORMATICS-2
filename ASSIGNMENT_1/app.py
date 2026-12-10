import streamlit as st

st.set_page_config(
    page_title="SECB3103-01 BIOINFORMATICS II",
    page_icon="🧬",
    layout="wide",
)

st.markdown(
    """
    <style>
        [data-testid="stSidebar"] {
            background: linear-gradient(180deg, #1B122E 0%, #120C1F 100%);
            border-right: 1px solid rgba(199, 125, 255, 0.22);
        }
        .app-hero {
            background: linear-gradient(135deg, rgba(123, 44, 191, 0.28), rgba(60, 9, 108, 0.35));
            border: 1px solid rgba(199, 125, 255, 0.35);
            border-radius: 14px;
            padding: 1.1rem 1.4rem;
            margin-bottom: 1.2rem;
        }
        .app-hero h2 {
            margin: 0;
            color: #F5F0FF;
            font-size: 1.45rem;
        }
        .app-hero p {
            margin: 0.25rem 0 0 0;
            color: #D8BBFF;
            font-size: 0.92rem;
        }
        .stButton > button, .stDownloadButton > button {
            border-radius: 10px;
            border: 1px solid rgba(199, 125, 255, 0.45);
            transition: all 0.15s ease;
        }
        .stButton > button:hover {
            border-color: #E0AAFF;
            transform: translateY(-1px);
        }
        div[data-testid="stMetric"] {
            background-color: rgba(30, 22, 48, 0.85);
            border: 1px solid rgba(199, 125, 255, 0.22);
            padding: 0.75rem 1rem;
            border-radius: 12px;
        }
    </style>
    """,
    unsafe_allow_html=True,
)

rac1_page = st.Page(
    "pages/3_RAC1_Assignment.py",
    title="Assignment 1 - RAC1",
    default=True,
)
lab1_page = st.Page(
    "pages/1_Lab_1.py",
    title="Lab 1 - Protein Analysis",
)
lab2_page = st.Page(
    "pages/2_Lab_2.py",
    title="Lab 2 - Pairwise Alignment",
)

with st.sidebar:
    st.markdown("### 🧬 SECB3103-01 BIOINFORMATICS II")
    st.markdown("**DASNEEM BANU BINTI HAJA**")
    st.divider()

    st.caption("MAIN ASSIGNMENT")
    st.page_link(rac1_page, label="Assignment 1 - RAC1")

    st.divider()
    st.caption("LABORATORY MODULES")
    st.page_link(lab1_page, label="Lab 1 - Protein Analysis")
    st.page_link(lab2_page, label="Lab 2 - Pairwise Alignment")

st.markdown(
    """
    <div class="app-hero">
        <h2>SECB3103-01 BIOINFORMATICS II</h2>
        <p>DASNEEM BANU BINTI HAJA • Protein Sequence, Alignment &amp; Network Conservation Suite</p>
    </div>
    """,
    unsafe_allow_html=True,
)

pg = st.navigation([rac1_page, lab1_page, lab2_page], position="hidden")
pg.run()