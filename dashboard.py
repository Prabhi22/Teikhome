"""Interactive dashboard for Parts 2-4. Run with `make dashboard`."""

import subprocess
import sys

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st

import analysis as A

TITLE = "Miraclib clinical trial: immune cell populations"
COLORS = {"yes": "#257de0", "no": "#f47230"}
RESPONSE_LABELS = {"yes": "Responder", "no": "Non-responder"}
POPULATION_LABELS = {
    "b_cell": "B cells",
    "cd4_t_cell": "CD4 T cells",
    "cd8_t_cell": "CD8 T cells",
    "monocyte": "Monocytes",
    "nk_cell": "NK cells",
}
DAY_LABELS = {0: "Baseline (day 0)", 7: "Day 7", 14: "Day 14"}

st.set_page_config(page_title=TITLE, layout="wide")

# Build the database on first launch if the pipeline hasn't run (e.g. a cloud host).
if not A.DB_PATH.exists():
    subprocess.run([sys.executable, str(A.ROOT / "load_data.py")], check=True)


@st.cache_data
def load(db_mtime: float):
    """db_mtime is only a cache key, so a rebuilt database is picked up without a restart."""
    con = A.connect()
    try:
        summary = A.summary_table(con)
        freq = A.responder_frequencies(con)
        stats = A.responder_stats(freq)
        baseline = A.baseline_samples(con)
        breakdowns = A.baseline_breakdowns(con)
        answer, answer_n = A.melanoma_male_responder_baseline_bcell(con)
    finally:
        con.close()
    return summary, freq, stats, baseline, breakdowns, answer, answer_n


summary, freq, stats, baseline, breakdowns, answer, answer_n = load(A.DB_PATH.stat().st_mtime)

st.title(TITLE)
tab2, tab3, tab4 = st.tabs(["Cell Frequencies", "Treatment Response", "Baseline Samples"])

with tab2:
    sample_ids = sorted(summary["sample"].unique())
    selected = st.selectbox("Sample", sample_ids, index=0)
    detail = summary[summary["sample"] == selected]
    st.markdown(f"**{selected} · {int(detail['total_count'].iloc[0]):,} total cells**")
    detail_view = pd.DataFrame({
        "Population": detail["population"].map(POPULATION_LABELS),
        "Cell count": detail["count"],
        "Share of sample": detail["percentage"],
    })
    st.dataframe(
        detail_view.style.format({"Cell count": "{:,}", "Share of sample": "{:.2f}%"}),
        hide_index=True, use_container_width=True,
        column_config={"Share of sample": st.column_config.Column(
            help="Count divided by the sum of the five measured populations in this sample")},
    )

    with st.expander("Browse all samples"):
        f1, f2 = st.columns([2, 1])
        picked = f1.multiselect("Filter samples (blank = all)", sample_ids)
        pops = f2.multiselect("Populations", sorted(summary["population"].unique()))
        view = summary
        if picked:
            view = view[view["sample"].isin(picked)]
        if pops:
            view = view[view["population"].isin(pops)]
        st.dataframe(
            view, hide_index=True, use_container_width=True,
            column_config={"percentage": st.column_config.NumberColumn(format="%.2f%%")},
        )
    st.download_button("Download full CSV", summary.to_csv(index=False), "frequency_summary.csv")

with tab3:
    context = st.empty()  # filled once the selected day's group sizes are known
    day = st.radio("Collection day", list(DAY_LABELS), format_func=DAY_LABELS.get,
                   horizontal=True)

    # Each statistical view uses a single day, so every subject contributes one sample.
    day_df = freq[freq["time_from_treatment_start"] == day]
    result = stats["by_timepoint"]
    result = result[result["time_from_treatment_start"] == day]
    result = result.set_index("population").loc[list(POPULATION_LABELS)].reset_index()

    subjects = day_df.drop_duplicates("subject")["response"].value_counts()
    context.markdown(f"Melanoma · miraclib · PBMC · {subjects.get('yes', 0):,} responders · "
                     f"{subjects.get('no', 0):,} non-responders")

    significant = [POPULATION_LABELS[p] for p in result.loc[result["significant"], "population"]]
    when = "" if day == 0 else f"On day {day}, "
    if significant:
        lead = f"{when or 'At baseline, '}{' and '.join(significant)}"
        st.markdown(f"**{lead} differed significantly between responders and non-responders "
                    "after adjustment for multiple testing.**")
    else:
        lead = f"{when}none" if when else "None"
        st.markdown(f"**{lead} of the five cell populations differed significantly between "
                    "responders and non-responders after adjustment for multiple testing.**")

    fig = make_subplots(rows=1, cols=len(POPULATION_LABELS),
                        subplot_titles=list(POPULATION_LABELS.values()))
    for i, (population, label) in enumerate(POPULATION_LABELS.items(), start=1):
        group = day_df[day_df["population"] == population]
        for response in ("yes", "no"):
            fig.add_trace(go.Box(
                y=group.loc[group["response"] == response, "percentage"],
                name=RESPONSE_LABELS[response], marker_color=COLORS[response], boxpoints=False,
                legendgroup=response, showlegend=(i == 1),
                hovertemplate=f"{label}<br>{RESPONSE_LABELS[response]}<br>%{{y:.2f}}%<extra></extra>",
            ), row=1, col=i)
    fig.update_yaxes(title_text="Relative frequency (%)", row=1, col=1)
    fig.update_xaxes(showticklabels=False)
    fig.update_layout(height=420, margin=dict(t=60, b=10, l=10, r=10),
                      legend=dict(orientation="h", y=1.18, x=0))
    st.plotly_chart(fig, use_container_width=True)

    table = pd.DataFrame({
        "Cell type": result["population"].map(POPULATION_LABELS),
        "Median difference (percentage points)": result["median_diff"],
        "p-value": result["p_value"],
        "Adjusted p-value": result["q_value"],
    })
    st.dataframe(
        table.style.format({"Median difference (percentage points)": "{:+.2f}",
                            "p-value": "{:.3f}", "Adjusted p-value": "{:.3f}"}),
        hide_index=True, use_container_width=True,
    )
    st.caption(
        "For each cell type, a two-sided Mann–Whitney U test compares relative frequencies "
        "between groups using one sample per subject on the selected day. P-values are adjusted "
        "across the five cell types using Benjamini–Hochberg. Significance threshold: adjusted "
        "p < 0.05. Median difference is the responder median minus the non-responder median."
    )
    with st.expander("Full statistics"):
        st.dataframe(result, hide_index=True, use_container_width=True)

with tab4:
    st.markdown(f"**{len(baseline):,} baseline samples** · Melanoma · miraclib · PBMC · day 0")

    projects = breakdowns["samples_per_project"].rename(columns={"project": "Project", "n": "Samples"})
    responses = (breakdowns["subjects_by_response"]
                 .assign(response=lambda d: d["response"].map({"yes": "Responders", "no": "Non-responders"}))
                 .sort_values("response", key=lambda s: s != "Responders")
                 .rename(columns={"response": "Response", "n": "Subjects"}))
    sexes = (breakdowns["subjects_by_sex"]
             .assign(sex=lambda d: d["sex"].map({"M": "Male", "F": "Female"}))
             .sort_values("sex", key=lambda s: s != "Male")
             .rename(columns={"sex": "Sex", "n": "Subjects"}))
    for column, df in zip(st.columns(3), [projects, responses, sexes]):
        column.dataframe(df, hide_index=True, use_container_width=True)

    with st.expander(f"View all {len(baseline):,} baseline samples"):
        st.dataframe(
            baseline.assign(
                response=baseline["response"].map(RESPONSE_LABELS),
                sex=baseline["sex"].map({"M": "Male", "F": "Female"}),
            ).rename(columns={
                "sample_id": "Sample", "subject_id": "Subject", "project_id": "Project",
                "response": "Response", "sex": "Sex", "age": "Age",
                "sample_type": "Sample type", "time_from_treatment_start": "Day",
            }),
            hide_index=True, use_container_width=True,
        )

    with st.container(border=True):
        st.markdown(f"**{answer:,.2f} average raw B-cell count**  \n"
                    f"Male melanoma responders at day 0 · all sample types and treatments · "
                    f"{answer_n:,} samples")
