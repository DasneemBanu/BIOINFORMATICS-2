
import streamlit as st

# --------------------------------------------------
# PAGE CONFIGURATION
# --------------------------------------------------

st.set_page_config(
    page_title="SECB3103-01 BIOINFORMATICS II",
    page_icon="🧬",
    layout="wide",
)


# --------------------------------------------------
# CUSTOM UI THEME
# --------------------------------------------------

st.markdown(
    """
    <style>

        /* MAIN APPLICATION BACKGROUND */
        .stApp {
            background: linear-gradient(
                135deg,
                #1A1028 0%,
                #120B1D 50%,
                #1D1030 100%
            );
        }

        /* MAIN CONTENT AREA */
        [data-testid="stMain"] {
            background: transparent;
        }

        /* SIDEBAR BACKGROUND */
        [data-testid="stSidebar"] {
            background: linear-gradient(
                180deg,
                #160D26 0%,
                #100B19 100%
            );
            border-right: 1px solid rgba(166, 107, 224, 0.30);
        }

        /* HERO HEADER */
        .app-hero {
            background: linear-gradient(
                135deg,
                #542078 0%,
                #28113F 100%
            );
            border: 1px solid #A66BE0;
            border-radius: 14px;
            padding: 1.1rem 1.4rem;
            margin-bottom: 1.2rem;
        }

        /* HERO HEADING */
        .app-hero h2 {
            margin: 0;
            color: #F5F0FF;
            font-size: 1.45rem;
        }

        /* HERO SUBTITLE */
        .app-hero p {
            margin: 0.25rem 0 0 0;
            color: #D8BBFF;
            font-size: 0.92rem;
        }

        /* BUTTONS */
        .stButton > button,
        .stDownloadButton > button {
            background-color: #7136A8;
            color: #F5F0FF;
            border-radius: 10px;
            border: 1px solid #A66BE0;
            transition: all 0.15s ease;
        }

        /* BUTTON HOVER */
        .stButton > button:hover,
        .stDownloadButton > button:hover {
            background-color: #542078;
            border-color: #C084FC;
            color: #FFFFFF;
            transform: translateY(-1px);
        }

        /* METRIC CARDS */
        div[data-testid="stMetric"] {
            background-color: #28113F;
            border: 1px solid #A66BE0;
            padding: 0.75rem 1rem;
            border-radius: 12px;
        }

    </style>
    """,
    unsafe_allow_html=True,
)

# --------------------------------------------------
# CENTRAL PAGE NAVIGATION
# --------------------------------------------------

lab1_page = st.Page(
    "LAB_1/lab1-DASNEEM_BANU_BINTI_HAJA.py",
    title="Lab 1 - Protein Analysis",
    icon="🧬",
)

lab2_page = st.Page(
    "ASSIGNMENT_1/pages/2_LAB_2.py",
    title="Lab 2 - Pairwise Alignment",
    icon="🔬",
)

rac1_page = st.Page(
    "ASSIGNMENT_1/pages/3_RAC1_Assignment.py",
    title="Assignment 1 - RAC1",
    icon="🧪",
)

lab3_page = st.Page(
    "LAB_3/lab3_sequence_matching.py",
    title="Lab 3 - Sequence Matching",
    icon="🧬",
)

# --------------------------------------------------
# CUSTOM SIDEBAR
# --------------------------------------------------

with st.sidebar:

    st.markdown("### 🧬 SECB3103-01 BIOINFORMATICS II")

    st.markdown("**DASNEEM BANU BINTI HAJA**")

    st.divider()

    st.caption("LABORATORY MODULES")

    st.page_link(
        lab1_page,
        label="Lab 1 - Protein Analysis",
    )

    st.page_link(
        lab2_page,
        label="Lab 2 - Pairwise Alignment",
    )

    st.page_link(
        lab3_page,
        label="Lab 3 - Sequence Matching",
    )

    st.divider()

    st.caption("ASSIGNMENTS")

    st.page_link(
        rac1_page,
        label="Assignment 1 - RAC1",
    )

# --------------------------------------------------
# MAIN HEADER
# --------------------------------------------------

st.markdown(
    """
    <div class="app-hero">
        <h2>SECB3103-01 BIOINFORMATICS II</h2>
        <p>
            DASNEEM BANU BINTI HAJA
            • Protein Sequence, Alignment &amp;
            Network Conservation Suite
        </p>
    </div>
    """,
    unsafe_allow_html=True,
)

# --------------------------------------------------
# RUN CENTRAL APPLICATION
# --------------------------------------------------

pg = st.navigation(
    [lab1_page, lab2_page, rac1_page, lab3_page],
    position="hidden",
)

pg.run()
