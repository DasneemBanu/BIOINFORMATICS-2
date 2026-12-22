
import streamlit as st
import requests
import time
import pandas as pd
from io import StringIO

# GENOME RETRIEVAL

GENOMES = {
    "Lambda phage": "NC_001416.1",
    "PhiX174": "NC_001422.1"
}


def fetch_genome(accession):
    """
    Retrieve a genome from NCBI using EFetch.
    Returns: description, sequence
    """

    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

    params = {
        "db": "nuccore",
        "id": accession,
        "rettype": "fasta",
        "retmode": "text"
    }

    try:
        response = requests.get(
            url,
            params=params,
            timeout=30
        )

        response.raise_for_status()

        fasta = response.text.strip()

        if not fasta.startswith(">"):
            raise ValueError(
                "NCBI did not return a valid FASTA sequence. "
                "Please check the accession number."
            )

        lines = fasta.splitlines()

        description = lines[0][1:].strip()

        sequence = "".join(
            line.strip()
            for line in lines[1:]
        ).upper()

        if not sequence:
            raise ValueError("The retrieved genome sequence is empty.")

        valid_bases = set("ACGTN")

        if not set(sequence).issubset(valid_bases):
            raise ValueError(
                "The genome contains unexpected characters."
            )

        return description, sequence

    except requests.exceptions.RequestException as error:
        raise RuntimeError(
            f"Unable to retrieve genome from NCBI: {error}"
        )


# REVERSE COMPLEMENT

def revcomp(seq):
    """
    Generate the reverse complement of a DNA sequence.
    """

    complement = str.maketrans(
        "ACGTN",
        "TGCAN"
    )

    return seq.upper().translate(complement)[::-1]


# NAIVE STRING MATCHING

def naive(p, t):
    """
    Naive pattern matching algorithm.
    Returns all matching offsets.
    """

    p = p.upper()
    t = t.upper()

    m = len(p)
    n = len(t)

    offsets = []

    if m == 0 or m > n:
        return offsets

    for i in range(n - m + 1):

        if t[i:i + m] == p:
            offsets.append(i)

    return offsets


# BOYER-MOORE STRING MATCHING
# Bad Character Rule

def boyer_moore(p, t):
    """
    Boyer-Moore pattern matching using
    the bad character rule.
    Returns all matching offsets.
    """

    p = p.upper()
    t = t.upper()

    m = len(p)
    n = len(t)

    offsets = []

    if m == 0 or m > n:
        return offsets

    # Store the last occurrence of each character
    last_occurrence = {}

    for i, char in enumerate(p):
        last_occurrence[char] = i

    shift = 0

    while shift <= n - m:

        j = m - 1

        # Compare from right to left
        while j >= 0 and p[j] == t[shift + j]:
            j -= 1

        # Pattern found
        if j < 0:

            offsets.append(shift)

            # Shift to continue searching, including overlaps
            shift += 1

        else:

            # IMPORTANT: use the mismatched TEXT character
            bad_character_shift = (
                j - last_occurrence.get(t[shift + j], -1)
            )

            shift += max(1, bad_character_shift)

    return offsets


# FASTQ FILE READING

def read_fastq(uploaded_file):
    """
    Read FASTQ records from an uploaded file.

    Each FASTQ record contains:
    1. Read name
    2. DNA sequence
    3. Separator
    4. Quality scores
    """

    content = uploaded_file.getvalue().decode("utf-8")

    lines = content.splitlines()

    if not lines:
        raise ValueError("The uploaded FASTQ file is empty.")

    if len(lines) % 4 != 0:
        raise ValueError(
            "Invalid FASTQ file. "
            "The number of lines must be divisible by four."
        )

    reads = []

    for i in range(0, len(lines), 4):

        name = lines[i].strip()
        sequence = lines[i + 1].strip().upper()
        separator = lines[i + 2].strip()
        quality = lines[i + 3].strip()

        if not name.startswith("@"):
            raise ValueError(
                f"Invalid FASTQ read name at line {i + 1}."
            )

        if not separator.startswith("+"):
            raise ValueError(
                f"Invalid FASTQ separator at line {i + 3}."
            )

        if len(sequence) != len(quality):
            raise ValueError(
                f"Sequence and quality lengths do not match "
                f"for {name}."
            )

        reads.append({
            "name": name[1:],
            "sequence": sequence
        })

    return reads


# MATCHING ALL READS

def match_reads(reads, genome, algorithm):
    """
    Match every read against the genome in:
    1. Forward direction
    2. Reverse-complement direction

    Returns result dataframe and execution time.
    """

    results = []

    start_time = time.perf_counter()

    for read in reads:

        name = read["name"]
        sequence = read["sequence"]

        reverse_sequence = revcomp(sequence)

        # Forward strand matching
        if algorithm == "Naive":
            forward_offsets = naive(sequence, genome)

            reverse_offsets = naive(
                reverse_sequence,
                genome
            )

        elif algorithm == "Boyer-Moore":
            forward_offsets = boyer_moore(sequence, genome)

            reverse_offsets = boyer_moore(
                reverse_sequence,
                genome
            )

        else:
            raise ValueError("Unknown matching algorithm.")

        # Determine strand
        if forward_offsets and reverse_offsets:
            strand = "Forward + Reverse"

        elif forward_offsets:
            strand = "Forward"

        elif reverse_offsets:
            strand = "Reverse Complement"

        else:
            strand = "Unmatched"

        total_matches = (
            len(forward_offsets) +
            len(reverse_offsets)
        )

        results.append({
            "Read Name": name,
            "Read Sequence": sequence,
            "Strand": strand,
            "Forward Offsets": forward_offsets,
            "Reverse Offsets": reverse_offsets,
            "Total Matches": total_matches
        })

    execution_time = time.perf_counter() - start_time

    return pd.DataFrame(results), execution_time


# VISUALISE READ MATCHING

def visualise_read(genome, read, offset, strand):
    """
    Display a genome region and the selected read
    beneath its matching position.
    """

    read_length = len(read)

    start = max(0, offset - 20)
    end = min(len(genome), offset + read_length + 20)

    genome_region = genome[start:end]

    relative_offset = offset - start

    st.markdown("**Genome region:**")

    st.code(genome_region)

    st.markdown("**Selected read alignment:**")

    before = " " * relative_offset

    st.code(
        before + read,
        language="text"
    )

    st.caption(
        f"Genome offset: {offset} | "
        f"Read length: {read_length} bp | "
        f"Strand: {strand}"
    )


# PAGE DESIGN

st.title("🧬 Lab 3 - Sequence Matching")

st.caption(
    "Genome retrieval, DNA sequence matching "
    "and reverse-complement analysis."
)


#THREE REQUIRED TABS

tab1, tab2, tab3 = st.tabs([
    "Genome",
    "Matching",
    "Report"
])


#TAB 1: GENOME

with tab1:

    st.header("Genome Retrieval")

    genome_choice = st.selectbox(
        "Select a genome",
        [
            "Lambda phage",
            "PhiX174",
            "Custom accession"
        ]
    )

    if genome_choice == "Custom accession":

        accession = st.text_input(
            "Enter NCBI accession number",
            placeholder="Example: NC_001416.1"
        )

    else:

        accession = GENOMES[genome_choice]

        st.info(
            f"Selected accession: {accession}"
        )

    if st.button(
        "Fetch Genome",
        type="primary",
        key="fetch_genome"
    ):

        if not accession.strip():

            st.error(
                "Please enter a valid NCBI accession number."
            )

        else:

            try:

                with st.spinner(
                    "Retrieving genome from NCBI..."
                ):

                    description, sequence = fetch_genome(
                        accession.strip()
                    )

                gc_count = (
                    sequence.count("G") +
                    sequence.count("C")
                )

                gc_content = (
                    gc_count / len(sequence)
                ) * 100

                # Save genome information
                st.session_state.genome_description = description

                st.session_state.genome_sequence = sequence

                st.session_state.genome_accession = (
                    accession.strip()
                )

                st.session_state.gc_content = gc_content

                # Clear old matching results
                st.session_state.pop("match_results", None)
                st.session_state.pop("match_algorithm", None)
                st.session_state.pop("match_read_count", None)
                st.session_state.pop("match_times", None)

                st.success("Genome successfully retrieved!")

            except (RuntimeError, ValueError) as error:

                st.error(str(error))

    # Display retrieved genome
    if "genome_sequence" in st.session_state:

        sequence = st.session_state.genome_sequence

        st.divider()

        st.subheader("Genome Information")

        col1, col2, col3 = st.columns(3)

        col1.metric(
            "Genome Length",
            f"{len(sequence):,} bp"
        )

        col2.metric(
            "GC Content",
            f"{st.session_state.gc_content:.2f}%"
        )

        col3.metric(
            "Accession",
            st.session_state.genome_accession
        )

        st.write(
            "**Description:**",
            st.session_state.genome_description
        )

        with st.expander("View genome sequence"):

            st.code(sequence)


#TAB 2: MATCHING

with tab2:

    st.header("DNA Sequence Matching")

    if "genome_sequence" not in st.session_state:

        st.warning(
            "Please retrieve a genome in the Genome tab first."
        )

    else:

        genome = st.session_state.genome_sequence

        st.write(
            f"Current genome: "
            f"**{st.session_state.genome_accession}**"
        )

        uploaded_file = st.file_uploader(
            "Upload lambda_sim_reads.fastq",
            type=["fastq", "fq"],
            key="fastq_upload"
        )

        if uploaded_file is not None:

            try:

                reads = read_fastq(uploaded_file)

                if not reads:

                    st.error("No reads were found in the FASTQ file.")

                else:

                    st.success(
                        f"Successfully loaded {len(reads):,} reads."
                    )

                    number_of_reads = st.number_input(
                        "Number of reads to analyse",
                        min_value=1,
                        max_value=len(reads),
                        value=min(100, len(reads)),
                        step=1
                    )

                    algorithm = st.selectbox(
                        "Select matching algorithm",
                        [
                            "Naive",
                            "Boyer-Moore",
                            "Both"
                        ]
                    )

                    if st.button(
                        "Run Sequence Matching",
                        type="primary",
                        key="run_matching"
                    ):

                        selected_reads = reads[
                            :int(number_of_reads)
                        ]

                        # Clear previous results
                        st.session_state.pop(
                            "match_results", None
                        )

                        st.session_state.pop(
                            "match_times", None
                        )

                        algorithms = (
                            ["Naive", "Boyer-Moore"]
                            if algorithm == "Both"
                            else [algorithm]
                        )

                        result_dictionary = {}
                        time_dictionary = {}

                        with st.spinner(
                            "Matching DNA reads against genome..."
                        ):

                            for method in algorithms:

                                result, elapsed = match_reads(
                                    selected_reads,
                                    genome,
                                    method
                                )

                                result_dictionary[method] = result

                                time_dictionary[method] = elapsed

                        st.session_state.match_results = (
                            result_dictionary
                        )

                        st.session_state.match_times = (
                            time_dictionary
                        )

                        st.session_state.match_algorithm = algorithm

                        st.session_state.match_read_count = (
                            int(number_of_reads)
                        )

                        st.success(
                            "Sequence matching completed!"
                        )

                    # Display results
                    if "match_results" in st.session_state:

                        st.divider()

                        st.subheader("Matching Results")

                        results = st.session_state.match_results

                        times = st.session_state.match_times

                        # Execution time
                        if len(times) == 2:

                            col1, col2 = st.columns(2)

                            col1.metric(
                                "Naive Execution Time",
                                f"{times['Naive']:.6f} seconds"
                            )

                            col2.metric(
                                "Boyer-Moore Execution Time",
                                f"{times['Boyer-Moore']:.6f} seconds"
                            )

                        else:

                            method = list(times.keys())[0]

                            st.metric(
                                f"{method} Execution Time",
                                f"{times[method]:.6f} seconds"
                            )

                        # Side-by-side algorithm results
                        if len(results) == 2:

                            col1, col2 = st.columns(2)

                            with col1:

                                st.subheader("Naive Algorithm")

                                st.dataframe(
                                    results["Naive"],
                                    use_container_width=True
                                )

                            with col2:

                                st.subheader("Boyer-Moore Algorithm")

                                st.dataframe(
                                    results["Boyer-Moore"],
                                    use_container_width=True
                                )

                            same_offsets = (
                                results["Naive"][
                                    ["Forward Offsets", "Reverse Offsets"]
                                ].equals(
                                    results["Boyer-Moore"][
                                        ["Forward Offsets", "Reverse Offsets"]
                                    ]
                                )
                            )

                            if same_offsets:

                                st.success(
                                    "Both algorithms produced identical matching offsets."
                                )

                            else:

                                st.error(
                                    "The algorithms produced different results. "
                                    "Please check the implementation."
                                )

                        else:

                            method = list(results.keys())[0]

                            st.dataframe(
                                results[method],
                                use_container_width=True
                            )

                        # Read visualisation
                        st.divider()

                        st.subheader("Read Alignment Visualisation")

                        display_method = list(results.keys())[0]

                        display_results = results[display_method]

                        read_options = display_results[
                            "Read Name"
                        ].tolist()

                        selected_read_name = st.selectbox(
                            "Select a read to visualise",
                            read_options
                        )

                        selected_row = display_results[
                            display_results["Read Name"]
                            == selected_read_name
                        ].iloc[0]

                        forward_offsets = selected_row[
                            "Forward Offsets"
                        ]

                        reverse_offsets = selected_row[
                            "Reverse Offsets"
                        ]

                        if forward_offsets:

                            visualise_read(
                                genome,
                                selected_row["Read Sequence"],
                                forward_offsets[0],
                                "Forward"
                            )

                        elif reverse_offsets:

                            reverse_read = revcomp(
                                selected_row["Read Sequence"]
                            )

                            visualise_read(
                                genome,
                                reverse_read,
                                reverse_offsets[0],
                                "Reverse Complement"
                            )

                        else:

                            st.warning(
                                "This read does not match the selected genome."
                            )

            except (ValueError, UnicodeDecodeError) as error:

                st.error(f"FASTQ reading error: {error}")


#TAB 3: REPORT

with tab3:

    st.header("Sequence Matching Report")

    if "match_results" not in st.session_state:

        st.info(
            "Run sequence matching in the Matching tab "
            "to generate the report."
        )

    else:

        results = st.session_state.match_results

        times = st.session_state.match_times

        # Use Naive results as the common report
        # when Both algorithms were selected.
        method = list(results.keys())[0]

        report_df = results[method].copy()

        total_reads = len(report_df)

        # Count strand categories
        forward_count = report_df[
            "Forward Offsets"
        ].apply(bool).sum()

        reverse_only_count = sum(
            bool(row["Reverse Offsets"]) and
            not bool(row["Forward Offsets"])
            for _, row in report_df.iterrows()
        )

        unmatched_count = report_df[
            "Strand"
        ].eq("Unmatched").sum()

        matched_count = total_reads - unmatched_count

        # Percentages
        matched_percentage = (
            matched_count / total_reads * 100
            if total_reads else 0
        )

        unmatched_percentage = (
            unmatched_count / total_reads * 100
            if total_reads else 0
        )

        st.subheader("Analysis Information")

        st.write(
            f"**Genome accession:** "
            f"{st.session_state.genome_accession}"
        )

        st.write(
            f"**Number of reads analysed:** {total_reads}"
        )

        st.write(
            f"**Algorithm used:** "
            f"{st.session_state.match_algorithm}"
        )

        st.divider()

        st.subheader("Matching Statistics")

        col1, col2, col3 = st.columns(3)

        col1.metric(
            "Matched Reads",
            matched_count
        )

        col2.metric(
            "Unmatched Reads",
            unmatched_count
        )

        col3.metric(
            "Matching Percentage",
            f"{matched_percentage:.2f}%"
        )

        col1, col2, col3 = st.columns(3)

        col1.metric(
            "Forward Strand",
            forward_count
        )

        col2.metric(
            "Reverse Complement Only",
            reverse_only_count
        )

        col3.metric(
            "Unmatched Percentage",
            f"{unmatched_percentage:.2f}%"
        )

        st.divider()

        st.subheader("Execution Time")

        for algorithm_name, elapsed in times.items():

            st.write(
                f"**{algorithm_name}:** "
                f"{elapsed:.6f} seconds"
            )

        if len(times) == 2:

            naive_time = times["Naive"]

            bm_time = times["Boyer-Moore"]

            if naive_time < bm_time:

                st.info(
                    "Naive was faster for this selected dataset."
                )

            elif bm_time < naive_time:

                st.info(
                    "Boyer-Moore was faster for this selected dataset."
                )

            else:

                st.info(
                    "Both algorithms had the same measured execution time."
                )

        st.divider()

        st.subheader("Detailed Read Report")

        # Include all required per-read information
        report_df["Forward Match Count"] = (
            report_df["Forward Offsets"].apply(len)
        )

        report_df["Reverse Match Count"] = (
            report_df["Reverse Offsets"].apply(len)
        )

        report_df["Total Matches"] = (
            report_df["Forward Match Count"] +
            report_df["Reverse Match Count"]
        )

        report_columns = [
            "Read Name",
            "Strand",
            "Forward Match Count",
            "Forward Offsets",
            "Reverse Match Count",
            "Reverse Offsets",
            "Total Matches"
        ]

        final_report = report_df[report_columns]

        st.dataframe(
            final_report,
            use_container_width=True
        )

        # CSV download
        csv_data = final_report.to_csv(
            index=False
        ).encode("utf-8")

        st.download_button(
            label="Download Report as CSV",
            data=csv_data,
            file_name="sequence_matching_report.csv",
            mime="text/csv",
            type="primary"
        )
