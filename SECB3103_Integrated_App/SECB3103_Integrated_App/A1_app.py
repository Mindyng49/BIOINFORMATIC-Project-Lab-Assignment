from pathlib import Path
import sys
from html import escape

import pandas as pd
import streamlit as st


st.set_page_config(
    page_title="Bioinformatics Lab",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

LAB1 = "Lab 1 - Protein Retrieval"
LAB2 = "Lab 2 - Pairwise Alignment"
ASSIGNMENT1 = "Assignment 1 - Conservation & Connectivity"
SEQUENCE_MATCHING = "Lab 3 - Sequence Matching"
ROOT = Path(__file__).resolve().parent
ASSIGNMENT_DIR = ROOT / "Assignment 1"
DATA_DIR = ASSIGNMENT_DIR / "data"

st.markdown("""
<style>
.aln-wrap {display:inline-block; max-width:100%; overflow:auto; max-height:620px; border:1px solid #d7dce5; border-radius:10px; background:#fff;}
.block-container {max-width:1500px;padding-top:1.6rem;padding-bottom:3rem}
[data-testid="stSidebar"] {background:#0c1115;border-right:1px solid #202d33}
[data-testid="stSidebar"] > div {padding-top:1.6rem}
[data-testid="stSidebar"] [role="radiogroup"] {gap:.4rem}
[data-testid="stSidebar"] [role="radio"] {padding:.7rem .8rem;border:1px solid transparent;border-radius:8px}
[data-testid="stSidebar"] [role="radio"]:hover {background:#142329;border-color:#24464b}
[data-testid="stSidebar"] [role="radio"]:has(input:checked) {background:#103035;border-color:#1d6870}
.brand {font-size:22px;font-weight:750;letter-spacing:.3px;color:#f2f7f8}
.brand small {display:block;color:#62d6c8;font-size:10px;letter-spacing:2px;margin-top:5px}
.eyebrow {font-size:10px;letter-spacing:2.2px;font-weight:700;color:#69d8ca}
.hero {background:linear-gradient(115deg,#111a1f,#102b31 65%,#102125);border:1px solid #27464a;border-radius:14px;padding:26px 30px;margin:8px 0 22px}
.hero h1 {font-size:30px;margin:7px 0;color:#f4f8f8}
.hero p {color:#a9bdc1;max-width:850px;margin:0;line-height:1.65}
.panel {background:#10171b;border:1px solid #243238;border-radius:10px;padding:16px 18px;margin:10px 0}
[data-testid="stMetric"] {background:#10171b;border:1px solid #243238;padding:14px;border-radius:9px}
[data-testid="stMetricLabel"] {color:#9bb0b5}
[data-testid="stMetricValue"] {color:#f1f7f7}
.stButton>button, .stDownloadButton>button {background:#087e79;color:white;border:1px solid #269d95;border-radius:7px;font-weight:650}
.stButton>button:hover,.stDownloadButton>button:hover {background:#119890;color:white;border-color:#6be0d1}
.stTextInput input,.stTextArea textarea,.stNumberInput input {background:#10171b;color:#eff6f6;border-color:#34484d}
[data-baseweb="select"]>div {background:#10171b;border-color:#34484d}
[data-testid="stDataFrame"] {border:1px solid #27383d;border-radius:8px}

.aln-wrap {
    display: inline-block;
    width: fit-content;
    max-width: 100%;
    overflow: auto;
    max-height: 620px;
    border: 1px solid #d7dce5;
    border-radius: 10px;
    background: #ffffff;
    vertical-align: top;
}

table.aln {
    border-collapse: separate;
    border-spacing: 0;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    font-size: 12px;
    color: #0f172a;
}

table.aln th {
    position: sticky;
    top: 0;
    background: #1f2937;
    color: #ffffff;
    padding: 3px 5px;
    min-width: 34px;
    font-weight: 650;
    z-index: 2;
}

table.aln th.idx {
    font-size: 9px;
    font-weight: 400;
    color: #cbd5e1;
}

table.aln th.rowhead {
    position: sticky;
    left: 0;
    background: #1f2937;
    color: #ffffff;
    min-width: 55px;
    text-align: right;
    z-index: 3;
}

table.aln th.corner {
    left: 0;
    z-index: 4;
    background: #111827;
}

table.aln td {
    padding: 2px 4px;
    text-align: center;
    border-right: 1px solid rgba(15,23,42,.07);
    border-bottom: 1px solid rgba(15,23,42,.07);
    line-height: 1.2;
}

table.aln td .v {display:block;font-weight:650}.alnblock {font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:13px;line-height:1.8;background:#10171b;color:#edf5f4;padding:11px 14px;border:1px solid #2c4146;border-radius:9px;margin-bottom:9px;overflow-x:auto}
.alnblock .row {white-space:pre;margin:0}.alnblock .lbl {display:inline-block;width:50px;margin-right:10px;color:#91aaad;user-select:none}.alnblock .tail {color:#82999d;margin-left:12px;font-size:10px}
.alnblock .mt {color:#67e8a5;background:#143325}.alnblock .mm {color:#ff8585;background:#3c2023}.alnblock .gp {color:#a5b0b8;background:#263036}.alnblock .mk {color:#d6e1e2}
.legend span {display:inline-block;padding:3px 8px;border-radius:999px;font-size:10px;margin:3px 5px 3px 0}
hr {border-color:#27383d!important}
@media(max-width:700px){.block-container{padding:1rem .8rem 2rem}.hero{padding:20px}.hero h1{font-size:24px}}
</style>
""", unsafe_allow_html=True)


def hero(tag, title, description):
    st.markdown(
        f'<div class="hero"><div class="eyebrow">{tag}</div>'
        f'<h1>{title}</h1><p>{description}</p></div>',
        unsafe_allow_html=True,
    )


def remember(key, value):
    st.session_state[key] = value
    st.session_state["nonce_" + key] += 1


def pull(key):
    st.session_state[key] = st.session_state[f"widget_{key}_{st.session_state['nonce_' + key]}"]


def load_alignment_example(a, b, match_score, mismatch_score, gap_score):
    for key, value in (("seq_a", a), ("seq_b", b), ("p_match", match_score), ("p_mismatch", mismatch_score), ("p_gap", gap_score)):
        remember(key, value)


def swap_alignment_sequences():
    a, b = st.session_state["seq_a"], st.session_state["seq_b"]
    remember("seq_a", b)
    remember("seq_b", a)


def send_protein_to_alignment(slot, sequence):
    remember(slot, sequence)
    st.session_state["main_page"] = LAB2


def alignment_line(label, sequence, operations):
    spans = []
    for residue, operation in zip(sequence, operations):
        css_class = "gp" if residue == "-" else "mt" if operation == "match" else "mm" if operation == "mismatch" else "mk"
        spans.append(f'<span class="{css_class}">{escape(residue)}</span>')
    return f'<div class="row"><span class="lbl">{label}</span>{"".join(spans)}</div>'


def alignment_html(result, width=60):
    if not result.alignment_length:
        return ""
    from pairwise_alignment import alignment_blocks
    blocks = []
    for block_index, (seq1, markers, seq2) in enumerate(alignment_blocks(result.aligned1, result.aligned2, width)):
        offset = block_index * width
        operations = result.operations[offset:offset + len(seq1)]
        marker_spans = []
        for marker in markers:
            css_class = "mt" if marker == "|" else "mm" if marker == "." else "mk"
            marker_spans.append(f'<span class="{css_class}">{escape(marker)}</span>')
        blocks.append('<div class="alnblock">')
        blocks.append(alignment_line("Seq 1", seq1, operations))
        blocks.append(f'<div class="row"><span class="lbl"></span>{"".join(marker_spans)}<span class="tail">columns {offset+1}–{offset+len(seq1)}</span></div>')
        blocks.append(alignment_line("Seq 2", seq2, operations))
        blocks.append('</div>')
    return "".join(blocks)


def matrix_html(result, row_lo, row_hi, col_lo, col_hi, show_path=True):
    visible = [result.matrix[i][j] for i in range(row_lo, row_hi + 1) for j in range(col_lo, col_hi + 1)]
    vmin, vmax = (min(visible), max(visible)) if visible else (0, 0)
    path_roles = {}
    if show_path:
        for index, cell in enumerate(result.path):
            path_roles[cell] = "start" if index == 0 else "end" if index == len(result.path) - 1 else "path"
    path_css = {"path": "background:#f3b84b;color:#182024;font-weight:700;box-shadow:inset 0 0 0 2px #ad741b;", "start": "background:#15976e;color:#fff;font-weight:700;", "end": "background:#d64b58;color:#fff;font-weight:700;"}
    html = ['<div class="aln-wrap"><table class="aln"><thead><tr><th class="corner" rowspan="2">i / j</th>']
    for j in range(col_lo, col_hi + 1):
        html.append(f'<th>{escape(result.seq2[j-1]) if j else "·"}</th>')
    html.append('</tr><tr>')
    for j in range(col_lo, col_hi + 1):
        html.append(f'<th class="idx">{j}</th>')
    html.append('</tr></thead><tbody>')
    for i in range(row_lo, row_hi + 1):
        html.append(f'<tr><th class="rowhead">{escape(result.seq1[i-1]) if i else "·"} {i}</th>')
        for j in range(col_lo, col_hi + 1):
            value = result.matrix[i][j]
            ratio = .45 if vmax == vmin else max(0, min(1, (value-vmin)/(vmax-vmin)))

            r = int(248 - ratio * (248 - 30))
            g = int(250 - ratio * (250 - 64))
            b = int(255 - ratio * (255 - 175))

            bg = f"rgb({r}, {g}, {b})"
            arrows = "" if (result.is_local and value == 0) else "".join(pa.ARROW[d] for d in result.traceback[i][j])
            extra = path_css.get(path_roles.get((i, j)), "")
            text_color = "#ffffff" if ratio > 0.55 else "#0f172a"

            html.append(
                f'<td style="background:{bg};color:{text_color};{extra}">'
                f'<span class="v">{value:g}</span>'
                f'<span>{arrows}</span></td>'
            )
        html.append('</tr>')
    html.append('</tbody></table></div>')
    return "".join(html)


def traceback_rows(result):
    rows = []
    for k in range(len(result.path) - 1, 0, -1):
        i, j = result.path[k]
        pi, pj = result.path[k - 1]
        op = result.operations[k - 1]
        if (pi, pj) == (i - 1, j - 1):
            move = "↖ diagonal"
        elif (pi, pj) == (i - 1, j):
            move = "↑ up"
        else:
            move = "← left"
        if op == "match":
            detail = f"{result.seq1[i-1]} = {result.seq2[j-1]} · match"
        elif op == "mismatch":
            detail = f"{result.seq1[i-1]} ≠ {result.seq2[j-1]} · mismatch"
        elif op == "gap_seq2":
            detail = f"{result.seq1[i-1]} vs – · gap in sequence 2"
        else:
            detail = f"– vs {result.seq2[j-1]} · gap in sequence 1"
        rows.append({"Step": len(result.path)-k, "Cell (i, j)": f"({i}, {j})", "Score": result.matrix[i][j], "Move": move, "From": f"({pi}, {pj})", "Aligned column": detail})
    return rows


@st.cache_data(show_spinner=False)
def cached_msa(sequences):
    from msa import build_msa
    return tuple(build_msa(list(sequences)))


@st.cache_data(show_spinner=False)
def cached_mean_conservation(sequences):
    from conservation import conservation_score

    alignment = cached_msa(tuple(sequences))

    if not alignment:
        return None

    return conservation_score(alignment)


@st.cache_data(show_spinner=False)
def cached_protein_record(accession):
    from lab1_core import retrieve_data

    record = retrieve_data(accession)
    return (record.name, record.description, str(record.seq))


@st.cache_data(show_spinner=False)
def cached_protein_analysis(sequence):
    from lab1_core import get_basic_analysis

    return get_basic_analysis(sequence)


@st.cache_data(show_spinner=False)
def cached_pairwise_alignment(seq1, seq2, match, mismatch, gap, mode):
    from pairwise_alignment import align

    return align(seq1, seq2, match=match, mismatch=mismatch, gap=gap, mode=mode)


@st.cache_data(show_spinner=False)
def cached_assignment_tables(data_dir):
    data_path = Path(data_dir)
    return tuple(pd.read_csv(data_path / filename) for filename in (
        "selected_proteins.csv",
        "protein_sequences.csv",
        "ppi_network.csv",
        "centrality_results.csv",
    ))


for _key, _default in {"seq_a": "MKTAYIAKQRQISFVKSHFSRQ", "seq_b": "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", "p_mode": "Global (Needleman–Wunsch)", "p_match": 2, "p_mismatch": -1, "p_gap": -2}.items():
    st.session_state.setdefault(_key, _default)
    st.session_state.setdefault("nonce_" + _key, 0)
st.session_state.setdefault("last_result", None)
st.session_state.setdefault("lab1_records", {})


with st.sidebar:
    st.markdown('<div class="brand">🧬 Bioinformatics Lab<small>RESEARCH & ANALYSIS PLATFORM</small></div>', unsafe_allow_html=True)
    st.divider()
    st.caption("RESEARCH WORKSPACE")
    page = st.radio("Navigate", [LAB1, LAB2, ASSIGNMENT1, SEQUENCE_MATCHING], index=0, label_visibility="collapsed", key="main_page")
    st.divider()
    st.markdown("**UNIVERSITI TEKNOLOGI MALAYSIA**  \nBioinformatics Programme")
    st.caption("● Research workspace")

if page != LAB1:
    st.markdown('<div class="eyebrow">BIOINFORMATICS RESEARCH</div>', unsafe_allow_html=True)
    st.markdown("## Protein Analysis Workspace")
    st.divider()


if page == LAB1:
    st.title("Lab 1 - Mindy Ng")
    try:
        from lab1_core import get_basic_analysis
        lab1_ready, lab1_error = True, ""
    except Exception as exc:
        lab1_ready, lab1_error = False, str(exc)

    if not lab1_ready:
        st.error(f"Protein retrieval is unavailable: {lab1_error}")
    else:
        st.session_state.setdefault("lab1_records", {})
        with st.form("protein_search"):
            protein_id = st.text_input("Enter Uniprot ID", placeholder="e.g. P04637")
            retrieve = st.form_submit_button("Retrieve")
        if retrieve:
            if not protein_id.strip():
                st.warning("Please enter a UniProt ID.")
            else:
                try:
                    with st.spinner("Retrieving protein data..."):
                        name, description, sequence = cached_protein_record(protein_id.strip())
                        length, composition, weight, pi = cached_protein_analysis(sequence)
                    record_data = {"name": name if name != "<unknown name>" else protein_id.strip().upper(), "description": description, "sequence": sequence}
                    st.session_state["lab1_records"][protein_id.strip().upper()] = record_data
                    st.session_state["lab1_current"] = protein_id.strip().upper()
                    st.success("Protein data retrieved successfully!")
                except Exception as exc:
                    st.error(f"Unable to retrieve protein data: {exc}")

        current = st.session_state.get("lab1_current")
        records = st.session_state.setdefault("lab1_records", {})
        if current and current in records:
            record_data = records[current]
            sequence = record_data["sequence"]
            length, composition, weight, pi = cached_protein_analysis(sequence)
            left, right = st.columns([1.2, 1])
            with left:
                st.subheader("📄 Retrieved Protein")
                st.write("**Name:**", record_data["name"])
                st.write("**Description:**", record_data["description"])
                st.write("**Sequence:**")
                st.code("\n".join(sequence[i:i + 60] for i in range(0, len(sequence), 60)))
                st.download_button(
                    "Download protein FASTA",
                    data=f">{record_data['name']} {record_data['description']}\n" + "\n".join(sequence[i:i + 60] for i in range(0, len(sequence), 60)),
                    file_name=f"{current}.fasta",
                    mime="text/plain",
                    key=f"download_fasta_{current}",
                )
                send1, send2, _ = st.columns([1, 1, 1.4])
                send1.button("→ Use as Sequence 1", key="send_lab1_a", on_click=send_protein_to_alignment, args=("seq_a", sequence), width="stretch")
                send2.button("→ Use as Sequence 2", key="send_lab1_b", on_click=send_protein_to_alignment, args=("seq_b", sequence), width="stretch")
            with right:
                st.subheader("Basic Protein Analysis")
                st.write("Sequence Length:", length)
                st.write("Amino Acid Composition:")
                composition_text = ", ".join(f"{amino_acid}: {frequency}" for amino_acid, frequency in composition.items())
                st.write(composition_text)
                st.write("Molecular Weight:", weight)
                st.write("Isoelectric Point:", pi)
                composition_chart = pd.DataFrame.from_dict(composition, orient="index", columns=["Count"])
                composition_chart.index.name = "Amino acid"
                st.bar_chart(composition_chart, horizontal=True, height=360)
        if records:
            with st.expander(f"Retrieved sequences from this session ({len(records)})"):
                for accession, saved_record in records.items():
                    st.write(f"**{accession}** · {saved_record['name']} · {len(saved_record['sequence']):,} aa")
                    use1, use2 = st.columns(2)
                    use1.button("Use as Sequence 1", key=f"cached_lab1_a_{accession}", on_click=send_protein_to_alignment, args=("seq_a", saved_record["sequence"]), width="stretch")
                    use2.button("Use as Sequence 2", key=f"cached_lab1_b_{accession}", on_click=send_protein_to_alignment, args=("seq_b", saved_record["sequence"]), width="stretch")
        else:
            st.info("Retrieve two proteins here, then send each one to Lab 2 to align them. Use the sidebar to open **Lab 2 - Pairwise Alignment**.")


elif page == LAB2:
    hero("MODULE 02 · SEQUENCE ANALYSIS", "Pairwise Alignment", "Explore global Needleman–Wunsch and local Smith–Waterman alignment with interactive scoring, highlighted sequence matches, a colour-coded dynamic-programming matrix, and a step-by-step traceback.")
    import pairwise_alignment as pa

    with st.container():
        quick1, quick2, quick3, quick4, quick5 = st.columns([1, 1, 1, 1, 1.6])
        quick1.button("Protein example", on_click=load_alignment_example, args=("MKTAYIAKQRQISFVKSHFSRQ", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", 2, -1, -2), width="stretch")
        quick2.button("DNA example", on_click=load_alignment_example, args=("GATTACA", "GCATGCU", 1, -1, -1), width="stretch")
        quick3.button("Swap 1 ↔ 2", on_click=swap_alignment_sequences, width="stretch")
        quick4.button("Clear", on_click=load_alignment_example, args=("", "", 2, -1, -2), width="stretch")
        with quick5:
            if st.session_state["lab1_records"]:
                picked_accession = st.selectbox("Retrieved protein", list(st.session_state["lab1_records"]), label_visibility="collapsed", key="lab2_accession_pick")
                use_a, use_b = st.columns(2)
                sequence = st.session_state["lab1_records"][picked_accession]["sequence"]
                use_a.button("Use as Seq 1", key="lab2_pick_a", on_click=send_protein_to_alignment, args=("seq_a", sequence), width="stretch")
                use_b.button("Use as Seq 2", key="lab2_pick_b", on_click=send_protein_to_alignment, args=("seq_b", sequence), width="stretch")
            else:
                st.caption("Retrieve a protein in Lab 1 to load it here.")

    st.subheader("Input sequences")
    in1, in2 = st.columns(2)
    for column, key, label, axis in ((in1, "seq_a", "Sequence 1", "matrix rows (i)"), (in2, "seq_b", "Sequence 2", "matrix columns (j)")):
        with column:
            st.text_area(f"{label} · {axis}", value=st.session_state[key], key=f"widget_{key}_{st.session_state['nonce_' + key]}", on_change=pull, args=(key,), height=145, placeholder="Paste a sequence or FASTA record…")
            st.caption(f"{len(pa.clean_sequence(st.session_state[key])):,} residues · FASTA headers and spaces are ignored")

    st.subheader("Scoring and alignment type")
    scoring1, scoring2, scoring3, scoring4 = st.columns([1.8, 1, 1, 1])
    modes = ["Global (Needleman–Wunsch)", "Local (Smith–Waterman)"]
    with scoring1:
        st.radio("Algorithm", modes, index=modes.index(st.session_state["p_mode"]), key=f"widget_p_mode_{st.session_state['nonce_p_mode']}", on_change=pull, args=("p_mode",), horizontal=True)
    for column, key, label in ((scoring2, "p_match", "Match score"), (scoring3, "p_mismatch", "Mismatch score"), (scoring4, "p_gap", "Gap score")):
        with column:
            st.number_input(label, value=st.session_state[key], key=f"widget_{key}_{st.session_state['nonce_' + key]}", on_change=pull, args=(key,), step=1, format="%d")
    if st.session_state["p_gap"] > 0:
        st.warning("A positive gap score rewards insertions and deletions, which can produce gap-heavy alignments.")

    run = st.button("▶ Run alignment", type="primary", width="stretch")
    if run:
        try:
            result = cached_pairwise_alignment(st.session_state["seq_a"], st.session_state["seq_b"], st.session_state["p_match"], st.session_state["p_mismatch"], st.session_state["p_gap"], "local" if st.session_state["p_mode"].startswith("Local") else "global")
            st.session_state["last_result"] = result
        except ValueError as exc:
            st.session_state["last_result"] = None
            st.error(str(exc))
    result = st.session_state.get("last_result")
    if result:
        current = (pa.clean_sequence(st.session_state["seq_a"]), pa.clean_sequence(st.session_state["seq_b"]), float(st.session_state["p_match"]), float(st.session_state["p_mismatch"]), float(st.session_state["p_gap"]), "local" if st.session_state["p_mode"].startswith("Local") else "global")
        used = (result.seq1, result.seq2, float(result.match_score), float(result.mismatch_score), float(result.gap_score), result.mode)
        if current != used:
            st.warning("Inputs or scoring have changed since this result was computed. Run the alignment again to refresh it.")
        algorithm_name = "Local · Smith–Waterman" if result.is_local else "Global · Needleman–Wunsch"
        st.divider()
        st.subheader(f"Alignment result · {algorithm_name}")
        st.caption(f"Match {result.match_score:+g} · mismatch {result.mismatch_score:+g} · gap {result.gap_score:+g} · sequence lengths {result.n_rows:,} × {result.n_cols:,} · {(result.n_rows+1)*(result.n_cols+1):,} matrix cells")
        m1, m2, m3, m4, m5 = st.columns(5)
        m1.metric("Alignment score", f"{result.score:g}")
        m2.metric("Identity", f"{result.identity:.1f}%")
        m3.metric("Matches / mismatches", f"{result.n_matches} / {result.n_mismatches}")
        m4.metric("Gap columns", result.n_gaps)
        m5.metric("Alignment length", result.alignment_length)
        if result.is_local and result.alignment_length:
            i0, j0 = result.start_cell
            i1, j1 = result.end_cell
            st.info(f"Local match spans sequence 1 positions {i0+1}–{i1} and sequence 2 positions {j0+1}–{j1}; maximum score {result.score:g} at matrix cell ({i1}, {j1}).")

        st.markdown("#### Aligned sequences")
        if result.alignment_length:
            st.markdown(alignment_html(result), unsafe_allow_html=True)
            st.caption("Green = match · red = mismatch · grey = gap · the middle row marks identical residues with |.")
        else:
            st.warning(f"No positive-scoring local alignment was found (best score = {result.score:g}).")

        st.markdown("#### Dynamic-programming matrix")
        n, m = result.n_rows, result.n_cols
        total_cells = (n + 1) * (m + 1)
        show_path = st.toggle("Highlight traceback path", value=True)
        if total_cells <= 6000:
            matrix_view = st.radio("Matrix view", ["Full matrix", "Traceback window"], horizontal=True, key="matrix_view")
        else:
            matrix_view = "Traceback window"
            st.info(f"This matrix contains {total_cells:,} cells. A focused window is shown to keep it readable; download the full matrix as CSV below.")
        if matrix_view == "Full matrix":
            r0, r1, c0, c1 = 0, n, 0, m
        else:
            pi = [point[0] for point in result.path] or [0]
            pj = [point[1] for point in result.path] or [0]
            center_i, center_j = (min(pi)+max(pi))//2, (min(pj)+max(pj))//2
            r0, r1 = max(0, min(center_i-20, n-39)), min(n, max(0, min(center_i-20, n-39))+39)
            c0, c1 = max(0, min(center_j-20, m-39)), min(m, max(0, min(center_j-20, m-39))+39)
            if n <= 150 and m <= 150:
                r0, r1 = st.slider("Rows (i) shown", 0, n, (r0, r1), key="matrix_rows")
                c0, c1 = st.slider("Columns (j) shown", 0, m, (c0, c1), key="matrix_cols")
            r1, c1 = min(r1, r0+59), min(c1, c0+59)
            st.caption(f"Visible window: rows {r0}–{r1} of {n} · columns {c0}–{c1} of {m}.")
        st.markdown(matrix_html(result, r0, r1, c0, c1, show_path), unsafe_allow_html=True)
        st.markdown('<div class="legend"><span style="background:#f3b84b;color:#182024">traceback path</span><span style="background:#15976e;color:#fff">path start</span><span style="background:#d64b58;color:#fff">path end / maximum</span><span style="background:#203b43;color:#fff">↖ diagonal</span><span style="background:#203b43;color:#fff">↑ gap in seq 2</span><span style="background:#203b43;color:#fff">← gap in seq 1</span></div>', unsafe_allow_html=True)
        with st.expander("Step-by-step traceback", expanded=True):
            rows = traceback_rows(result)
            if rows:
                st.dataframe(pd.DataFrame(rows), hide_index=True, width="stretch", height=min(430, 50 + 35*min(len(rows), 11)))
                st.caption(f"{len(rows)} steps · from {result.end_cell} back to {result.start_cell}" + (" · local trace stops at the first zero-score cell." if result.is_local else " · global trace stops at (0, 0)."))
            else:
                st.caption("No traceback steps for this empty local alignment.")
        st.download_button("Download alignment report", pa.as_text(result), file_name="pairwise_alignment.txt", mime="text/plain")
        matrix_csv = pd.DataFrame(result.matrix, index=["-" if i == 0 else f"{result.seq1[i-1]}_{i}" for i in range(n+1)], columns=["-" if j == 0 else f"{result.seq2[j-1]}_{j}" for j in range(m+1)]).to_csv(index=True)
        st.download_button("Download full score matrix · CSV", matrix_csv, file_name="alignment_matrix.csv", mime="text/csv")
    else:
        st.info("Add two sequences, choose scoring and alignment type, then run the alignment.")


elif page == ASSIGNMENT1:
    hero("ASSIGNMENT 01 · NETWORK BIOLOGY", "Conservation & Connectivity", "Explore the protein interaction network, compare five network centralities with sequence conservation, and inspect a selected protein’s cross-species alignment.")
    try:
        if str(ASSIGNMENT_DIR) not in sys.path:
            sys.path.insert(0, str(ASSIGNMENT_DIR))
        import networkx as nx
        import matplotlib.pyplot as plt
        from msa import build_msa

        selected, sequences, interactions, centrality = cached_assignment_tables(str(DATA_DIR))
    except FileNotFoundError as exc:
        st.error(f"Cannot find a required Task 5 data file: {exc}")
        st.info("Check that all four CSV files are in Assignment 1/data.")
        st.stop()
    except Exception as exc:
        st.error(f"Task 5 could not be loaded: {exc}")
        st.stop()

    selected["gene"] = selected["gene"].astype(str).str.strip().str.upper()
    sequences["gene"] = sequences["gene"].astype(str).str.strip().str.upper()
    interactions["preferredName_A"] = interactions["preferredName_A"].astype(str).str.strip().str.upper()
    interactions["preferredName_B"] = interactions["preferredName_B"].astype(str).str.strip().str.upper()
    centrality["gene"] = centrality["gene"].astype(str).str.strip().str.upper()
    genes = set(selected["gene"].dropna())
    edges = interactions[interactions["preferredName_A"].isin(genes) & interactions["preferredName_B"].isin(genes)].copy()
    graph = nx.Graph()
    graph.add_nodes_from(sorted(genes))
    for _, row in edges.iterrows():
        graph.add_edge(row["preferredName_A"], row["preferredName_B"], weight=float(row.get("score", 1)))

    k1, k2, k3 = st.columns(3)
    k1.metric("Protein nodes", graph.number_of_nodes())
    k2.metric("Interaction edges", graph.number_of_edges())
    k3.metric("Sequence records", len(sequences))

    st.subheader("Protein–protein interaction network")
    st.caption("Each circle is a protein; larger, brighter nodes have more direct partners. Lines represent recorded interactions.")
    positions = nx.spring_layout(graph, seed=17, weight="weight", k=0.85, iterations=100)
    degrees = dict(graph.degree())
    fig, ax = plt.subplots(figsize=(12, 8), facecolor="#0e1519")
    ax.set_facecolor("#0e1519")
    nx.draw_networkx_edges(graph, positions, ax=ax, edge_color="#536d75", alpha=.48, width=.9)
    nodes = nx.draw_networkx_nodes(
        graph, positions, ax=ax,
        node_size=[420 + 150 * degrees[n] for n in graph.nodes()],
        node_color=[degrees[n] for n in graph.nodes()], cmap=plt.cm.winter,
        edgecolors="#9aeee0", linewidths=1.2,
    )
    nx.draw_networkx_labels(graph, positions, ax=ax, font_size=9, font_weight="bold", font_color="#f0f7f6")
    colorbar = fig.colorbar(nodes, ax=ax, fraction=.025, pad=.02)
    colorbar.set_label("Direct partners", color="#c4d8d8")
    colorbar.ax.yaxis.set_tick_params(color="#c4d8d8")
    plt.setp(colorbar.ax.get_yticklabels(), color="#c4d8d8")
    ax.margins(.12)
    ax.axis("off")
    fig.tight_layout()
    st.pyplot(fig, width="stretch")
    plt.close(fig)
    
    st.markdown("""
    <div style="
        background:#10171b;
        border:1px solid #27383d;
        border-radius:9px;
        padding:14px 18px;
        margin-top:10px;
    ">
        <strong style="color:#f1f7f7;">Network legend</strong>
        <ul style="color:#b8c9cc; line-height:1.8; margin-bottom:0;">
            <li><strong>Node (circle):</strong> Represents one protein.</li>
            <li><strong>Node size:</strong> Larger circles have more direct interactions.</li>
            <li><strong>Node colour:</strong> Brighter colours indicate more direct interactions.</li>
            <li><strong>Edges (lines):</strong> Represent interactions between proteins.</li>
        </ul>
    </div>
    """, unsafe_allow_html=True)

    with st.expander(f"View interaction table · {len(edges)} records"):
        display_cols = [c for c in ["preferredName_A", "preferredName_B", "score", "nscore", "fscore", "pscore", "ascore", "escore", "dscore", "tscore"] if c in edges.columns]
        st.dataframe(edges[display_cols], hide_index=True, width="stretch", height=380)

    centrality_cols = ["degree_centrality", "betweenness_centrality", "closeness_centrality", "eigenvector_centrality", "pagerank"]
    if not set(["gene", *centrality_cols]).issubset(centrality.columns):
        st.error("The centrality CSV does not contain all five expected measures.")
        st.stop()
    
    st.subheader("Centrality measures")

    st.caption(
        "These measures describe how important or connected each "
        "protein is in the interaction network."
    )

    # Rename technical column names
    centrality_display = centrality[
        ["gene", *centrality_cols]
    ].rename(columns={
        "gene": "Protein",
        "degree_centrality": "Degree",
        "betweenness_centrality": "Betweenness",
        "closeness_centrality": "Closeness",
        "eigenvector_centrality": "Eigenvector",
        "pagerank": "PageRank"
    })

    centrality_display = centrality_display.sort_values(
        "Degree",
        ascending=False
    ).round(4)

    st.dataframe(
        centrality_display,
        hide_index=True,
        width="stretch"
    )
    st.download_button(
        "Download centrality table as CSV",
        data=centrality_display.to_csv(index=False).encode("utf-8"),
        file_name="protein_centrality.csv",
        mime="text/csv",
    )


    st.subheader("Conservation and alignment")
    protein_options = sorted(set(sequences["gene"]) & genes)
    if not protein_options:
        st.warning("No selected proteins have sequence records available.")
        st.stop()
    selected_gene = st.selectbox("Protein to inspect", protein_options)
    chosen = sequences[sequences["gene"] == selected_gene].copy()
    chosen = chosen.dropna(subset=["sequence"]).drop_duplicates(subset=["organism_id"], keep="first")
    chosen = chosen[chosen["sequence"].astype(str).str.len() > 0]
    if len(chosen) < 2:
        st.warning(f"At least two species sequences are needed to align {selected_gene}.")

    else:
        raw_sequences = chosen["sequence"].astype(str).tolist()

        try:
            from conservation import column_entropy
            import math

            alignment = cached_msa(tuple(raw_sequences))
            aligned_length = len(alignment[0])

            # Calculate entropy-based conservation
            column_conservation = []

            for i in range(aligned_length):
                column = [seq[i] for seq in alignment]
                entropy = column_entropy(column)
                conservation = math.log2(20) - entropy
                column_conservation.append(conservation)

            # Convert sequences into individual amino-acid columns
            align_df = pd.DataFrame(
                [list(seq) for seq in alignment],
                index=[
                    f"{org} · {acc}"
                    for org, acc in zip(
                        chosen["organism"].astype(str),
                        chosen["accession"].astype(str)
                    )
                ],
                columns=[str(i + 1) for i in range(aligned_length)]
            )

            st.caption(
                f"Centre-star multiple sequence alignment · "
                f"{len(alignment)} species · {aligned_length} columns. "
                "Conservation uses log2(20) minus column entropy."
            )

            st.dataframe(
                align_df,
                width="stretch",
                height=260
            )


            conservation_df = pd.DataFrame({
                "Position": range(1, aligned_length + 1),
                "Conservation": column_conservation
            })

            # Allow users to select the alignment positions
            max_display = min(aligned_length, 200)

            position_range = st.slider(
                "Select alignment position range",
                min_value=1,
                max_value=aligned_length,
                value=(1, max_display),
                key=f"conservation_range_{selected_gene}"
            )

            # Display only the selected positions
            filtered_conservation = conservation_df[
                (conservation_df["Position"] >= position_range[0]) &
                (conservation_df["Position"] <= position_range[1])
            ]

            st.caption(
                f"Showing positions {position_range[0]}–{position_range[1]} "
                f"out of {aligned_length} alignment columns."
            )

            st.line_chart(
                filtered_conservation.set_index("Position"),
                color="#4fd2c2"
            )
            st.download_button(
                "Download conservation profile as CSV",
                data=filtered_conservation.to_csv(index=False).encode("utf-8"),
                file_name=f"{selected_gene.lower()}_conservation.csv",
                mime="text/csv",
                key=f"download_conservation_{selected_gene}",
            )

        except Exception as exc:
            st.error(f"Could not build the multiple sequence alignment: {exc}")


    st.subheader("Conservation vs. network centrality")
    st.caption("Compare each protein’s mean cross-species conservation with its position in the interaction network. Select a measure to redraw the labelled scatter plot.")
    gene_conservation = []
    for gene in sorted(genes):
        group = sequences[sequences["gene"] == gene].dropna(subset=["sequence"])
        group = group.drop_duplicates(subset=["organism_id"], keep="first")
        seqs = group["sequence"].astype(str).tolist()
        if len(seqs) < 2:
            continue
        try:
            mean_score = cached_mean_conservation(tuple(seqs))
            if mean_score is not None:
                gene_conservation.append({"gene": gene, "mean_conservation": mean_score})
        except Exception:
            continue
    scatter_data = centrality.merge(pd.DataFrame(gene_conservation), on="gene", how="inner")
    if scatter_data.empty:
        st.warning("There are not enough multi-species alignments to compare conservation and centrality.")
    else:
        measure_labels = {
            "degree_centrality": "Degree centrality",
            "betweenness_centrality": "Betweenness centrality",
            "closeness_centrality": "Closeness centrality",
            "eigenvector_centrality": "Eigenvector centrality",
            "pagerank": "PageRank",
        }
        chosen_measure = st.selectbox("Centrality measure for scatter plot", centrality_cols, format_func=lambda x: measure_labels[x])
        chart_data = scatter_data[[chosen_measure, "mean_conservation", "gene"]].rename(columns={chosen_measure: "Centrality", "mean_conservation": "Mean conservation"})
        rows = []
        for measure in centrality_cols:
            valid = scatter_data[[measure, "mean_conservation"]].dropna()
            # Spearman rho is Pearson correlation on average ranks. Ranking
            # first avoids pandas' optional scipy dependency for Spearman.
            rho = (
                valid[measure].rank(method="average").corr(
                    valid["mean_conservation"].rank(method="average")
                )
                if len(valid) >= 3 else float("nan")
            )
            rows.append({"Measure": measure_labels[measure], "Spearman ρ": rho, "Proteins": len(valid)})
        corr_df = pd.DataFrame(rows)
        fig, ax = plt.subplots(figsize=(12, 6.5), facecolor="#0e1519")
        ax.set_facecolor("#0e1519")
        points = ax.scatter(
            chart_data["Centrality"], chart_data["Mean conservation"],
            c=chart_data["Centrality"], cmap="winter", s=135,
            alpha=.92, edgecolors="#c1fff2", linewidths=1,
        )
        for _, point in chart_data.iterrows():
            ax.annotate(point["gene"], (point["Centrality"], point["Mean conservation"]),
                        xytext=(6, 6), textcoords="offset points", fontsize=9, color="#e6f0ef")
        ax.set_xlabel(measure_labels[chosen_measure], color="#c4d8d8", labelpad=10)
        ax.set_ylabel("Mean sequence conservation", color="#c4d8d8", labelpad=10)
        ax.tick_params(colors="#a8bec0")
        ax.grid(color="#34464b", alpha=.5, linewidth=.7)
        for spine in ax.spines.values():
            spine.set_color("#40545a")
        colorbar = fig.colorbar(points, ax=ax, pad=.02)
        colorbar.set_label(measure_labels[chosen_measure], color="#c4d8d8")
        colorbar.ax.yaxis.set_tick_params(color="#c4d8d8")
        plt.setp(colorbar.ax.get_yticklabels(), color="#c4d8d8")
        fig.tight_layout()
        st.pyplot(fig, width="stretch")
        plt.close(fig)
        st.markdown("**Spearman correlation across all five measures**")
        metric_cols = st.columns(5)
        for col, (_, row) in zip(metric_cols, corr_df.iterrows()):
            col.metric(row["Measure"], f"ρ = {row['Spearman ρ']:.2f}", f"n = {int(row['Proteins'])} proteins")
        rho_row = corr_df[corr_df["Measure"] == measure_labels[chosen_measure]].iloc[0]
        rho = rho_row["Spearman ρ"]
        direction = "higher" if rho > 0 else "lower" if rho < 0 else "no monotonic change"
        words = (
            f"In this dataset, proteins with greater {measure_labels[chosen_measure].lower()} tend to have {direction} mean cross-species sequence conservation (Spearman ρ = {rho:.2f}, n = {int(rho_row['Proteins'])}). "
            "This is an association, not evidence that network position causes evolutionary conservation. The result may not generalise because (1) the network contains a selected set of proteins and interaction records, so sampling and database coverage can favour well-studied proteins; and (2) conservation depends on protein family, function, evolutionary distance and alignment quality, while a single mean score hides domain-specific constraint."
        )
        st.markdown("**Interpretation**")
        st.write(words)
        st.caption(f"Interpretation length: {len(words.split())} words (maximum 200).")

        st.markdown("**How to understand Spearman correlation**")

        st.markdown("""
        - **Positive correlation (+):** Proteins with higher centrality tend to have higher conservation.
        - **Negative correlation (-):** Proteins with higher centrality tend to have lower conservation.
        - **Near zero (0):** There is little or no monotonic relationship.

        **Strength of the relationship:**
        - Values closer to 1 or -1 indicate a stronger relationship.
        - Values closer to 0 indicate a weaker relationship.
        """)

        st.info(
            "In this dataset, all five Spearman values are close to zero. "
            "This suggests weak negative relationships between network centrality "
            "and mean sequence conservation."
        )




elif page == SEQUENCE_MATCHING:
    from lab3_sequence_matching import render_sequence_matching

    render_sequence_matching(hero)

st.markdown("---")
st.caption("BIOINFORMATICS LAB · UNIVERSITI TEKNOLOGI MALAYSIA · Protein retrieval · Sequence alignment · Network analysis")
