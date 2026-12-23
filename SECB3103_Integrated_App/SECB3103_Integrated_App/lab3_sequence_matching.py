from pathlib import Path

import pandas as pd
import streamlit as st

import sequence_matching as sm


def render_sequence_matching(hero):
    @st.cache_data(show_spinner=False)
    def cached_genome(accession, email):
        return sm.fetch_genome(accession, email)

    @st.cache_data(show_spinner=False)
    def cached_match_reads(reads, genome_sequence, algorithm):
        return sm.match_reads(reads, genome_sequence, algorithm)

    hero("MODULE 03 - GENOME ANALYSIS", "Sequence Matching", "Search DNA reads against a selected reference genome with Naive or Boyer-Moore. Compare strands, inspect match positions and export a report.")

    st.session_state.setdefault("sm_genome", None)
    st.session_state.setdefault("sm_results", {})
    st.session_state.setdefault("sm_timings", {})
    st.session_state.setdefault("sm_reads", None)
    st.session_state.setdefault("sm_algorithm", "Both")

    genome_tab, matching_tab, report_tab = st.tabs(["🧬 1 · Genome", "🔎 2 · Matching", "📊 3 · Report"])

    with genome_tab:
        st.subheader("Reference genome")
        st.caption("Choose one of the lab's sample genomes or enter another NCBI nuccore accession.")
        with st.form("sm_genome_form"):
            preset = st.selectbox("Sample genome", ["Escherichia phage lambda - NC_001416.1", "Escherichia phage phiX174 - NC_001422.1", "Custom accession"])
            custom_accession = st.text_input("Custom NCBI accession", placeholder="e.g. NC_001416.1", disabled=not preset.startswith("Custom"))
            email = st.text_input("Email (optional, for NCBI requests)", placeholder="name@example.com")
            fetch = st.form_submit_button("Download genome from NCBI", type="primary", width="stretch")
        if fetch:
            accession = custom_accession.strip() if preset.startswith("Custom") else ("NC_001416.1" if preset.startswith("Escherichia phage lambda") else "NC_001422.1")
            try:
                with st.spinner(f"Downloading {accession} from NCBI..."):
                    genome_data = cached_genome(accession, email)
                st.session_state["sm_genome"] = genome_data
                st.success(f"Genome {accession} downloaded successfully.")
            except Exception as exc:
                st.error(f"Genome retrieval failed: {exc}")
        genome = st.session_state.get("sm_genome")
        if genome:
            st.divider()
            g1, g2, g3 = st.columns(3)
            g1.metric("Genome length", f"{genome['length']:,} bp")
            g2.metric("GC content", f"{genome['gc_content']:.2f}%")
            g3.metric("Accession", genome["accession"])
            st.markdown("**Description**")
            st.write(genome["description"])
            with st.expander("Preview reference sequence"):
                st.code("\n".join(genome["sequence"][i:i+80] for i in range(0, min(len(genome["sequence"]), 800), 80)))
                st.caption("First 800 bases shown. The complete genome is kept in session state for matching.")
        else:
            st.info("Download a genome here first. The selected genome will be shared with the Matching and Report tabs.")

    with matching_tab:
        st.subheader("Read matching")
        genome = st.session_state.get("sm_genome")
        if not genome:
            st.warning("Please download a reference genome in the Genome tab first.")
        else:
            default_fastq = Path(__file__).resolve().parent / "data" / "lambda_sim_reads.fastq"
            st.caption(f"Active genome: {genome['accession']} | {genome['length']:,} bp")
            uploaded = st.file_uploader("Upload FASTQ reads", type=["fastq", "fq"], help="Each read must contain four FASTQ lines.")
            with st.form("sm_matching_form"):
                read_limit = st.number_input("Number of reads to match", min_value=1, max_value=15000, value=100, step=100)
                algorithm = st.radio("Matching algorithm", ["Naive", "Boyer-Moore", "Both"], horizontal=True, index=2)
                run_matching = st.form_submit_button("Run sequence matching", type="primary", width="stretch")
            if run_matching:
                try:
                    if uploaded is not None:
                        reads = sm.parse_fastq_text(uploaded.getvalue().decode("utf-8"))
                    elif default_fastq.exists():
                        reads = sm.read_fastq(default_fastq)
                    else:
                        raise ValueError("Upload a FASTQ file. The bundled default dataset is missing.")
                    reads = reads[:int(read_limit)]
                    if not reads:
                        raise ValueError("No reads were found in the FASTQ file.")
                    algorithms = ["Naive", "Boyer-Moore"] if algorithm == "Both" else [algorithm]
                    # map the display label to the internal matcher selector
                    results, timings = {}, {}
                    progress = st.progress(0, text="Preparing read matching...")
                    for index, label in enumerate(algorithms):
                        internal = label
                        frame, seconds = cached_match_reads(reads, genome["sequence"], internal)
                        results[label] = frame
                        timings[label] = seconds
                        progress.progress((index + 1) / len(algorithms), text=f"Completed {label}")
                    st.session_state["sm_results"] = results
                    st.session_state["sm_timings"] = timings
                    st.session_state["sm_algorithm"] = algorithm
                    st.session_state["sm_read_count"] = len(reads)
                    st.session_state["sm_genome_accession"] = genome["accession"]
                    st.success(f"Matched {len(reads):,} reads with {algorithm}.")
                except Exception as exc:
                    st.error(f"Could not complete matching: {exc}")
            results = st.session_state.get("sm_results", {})
            if results:
                st.divider()
                st.subheader("Algorithm comparison")
                cols = st.columns(len(results))
                for col, (label, frame) in zip(cols, results.items()):
                    stats = sm.summarise(frame)
                    with col:
                        st.markdown(f"**{label}**")
                        st.metric("Matched reads", f"{stats['matched']:,}/{stats['total']:,}")
                        st.metric("Execution time", f"{st.session_state['sm_timings'][label]:.4f} s")
                        st.dataframe(frame[["Read", "Strand", "Match count", "Offsets (0-based)", "Forward offsets", "Reverse offsets"]], width="stretch", height=280, hide_index=True)
                st.subheader("Inspect one read on the genome")

                @st.fragment
                def read_inspector():
                    selected_label = st.selectbox("Result set", list(results), key="sm_visual_result")
                    selected_frame = results[selected_label]
                    options = selected_frame["Read"].tolist()
                    selected_name = st.selectbox("Read", options, key="sm_visual_read")
                    context_width = st.slider("Genome context on each side (bp)", 5, 100, 25, step=5, key="sm_context_width")
                    selected_row = selected_frame[selected_frame["Read"] == selected_name].iloc[0]
                    if selected_row["Strand"] == "No match":
                        st.info("This read has no exact match on either strand in the selected genome.")
                    else:
                        offset = int(selected_row["First offset"])
                        sequence = selected_row["Sequence"] if selected_row["Strand"] in ("Forward", "Both") else sm.revcomp(selected_row["Sequence"])
                        lo, hi = max(0, offset - context_width), min(len(genome["sequence"]), offset + len(sequence) + context_width)
                        context = genome["sequence"][lo:hi]
                        st.caption(f"{selected_row['Strand']} strand | 0-based offset {offset:,} | {selected_row['Match count']} occurrence(s)")
                        st.code(f"Genome {lo:,}  {context}\n          {' ' * (offset-lo)}{'^' * len(sequence)}\nRead          {sequence}")

                read_inspector()

    with report_tab:
        st.subheader("Sequence matching report")
        results = st.session_state.get("sm_results", {})
        if not results:
            st.info("Run matching in Tab 2 to generate the report.")
        else:
            st.caption(f"Genome: {st.session_state.get('sm_genome_accession', '-')} | Reads processed: {st.session_state.get('sm_read_count', 0):,} | Algorithm: {st.session_state.get('sm_algorithm', '-')}")
            report_choice = st.selectbox("Report algorithm", list(results), key="sm_report_algorithm")
            report = results[report_choice].copy()
            stats = sm.summarise(report)
            a,b,c,d = st.columns(4)
            a.metric("Matched", f"{stats['matched']:,}", f"{stats['matched_pct']:.1f}%")
            b.metric("Unmatched", f"{stats['unmatched']:,}", f"{stats['unmatched_pct']:.1f}%")
            c.metric("Forward (includes both)", f"{stats['forward']:,}")
            d.metric("Reverse only", f"{stats['reverse'] - stats['both']:,}")
            chart = pd.DataFrame({"Strand": ["Forward only", "Reverse only", "Both", "No match"], "Reads": [stats['forward'] - stats['both'], stats['reverse'] - stats['both'], stats['both'], stats['unmatched']]})
            st.bar_chart(chart.set_index("Strand"), y="Reads", color="#4fd2c2")
            st.markdown("**Read-level results**")
            editable = report[["Read", "Strand", "Match count", "Offsets (0-based)"]].copy()
            st.dataframe(editable, width="stretch", hide_index=True)
            csv = editable.to_csv(index=False).encode("utf-8")
            st.download_button("Download results as CSV", data=csv, file_name="sequence_matching_report.csv", mime="text/csv", type="primary", width="stretch")
            st.markdown("**Execution time**")
            for label, seconds in st.session_state["sm_timings"].items():
                st.write(f"{label}: **{seconds:.4f} seconds**")
            st.caption("Offsets are 0-based. The app caches repeated matching runs for the same reads, genome and algorithm.")
