"""Interactive dashboard for Parts 2-4. Run with `make dashboard`."""

import subprocess
import sys

import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st

import analysis as A

COLORS = {"yes": "#257de0", "no": "#f47230"}  # responder / non-responder
LABELS = {"yes": "Responder", "no": "Non-responder"}

st.set_page_config(page_title="Loblaw Bio - Miraclib Immune Profiling", layout="wide")

# Build the database on first launch if the pipeline hasn't run (e.g. a cloud host).
if not A.DB_PATH.exists():
    subprocess.run([sys.executable, str(A.ROOT / "load_data.py")], check=True)


@st.cache_data
def load():
    con = A.connect()
    try:
        summary = A.summary_table(con)
        freq = A.responder_frequencies(con)
        stats = A.responder_stats(freq)
        baseline = A.baseline_samples(con)
        breakdowns = A.baseline_breakdowns(con)
        answer = A.melanoma_male_responder_baseline_bcell(con)
    finally:
        con.close()
    return summary, freq, stats, baseline, breakdowns, answer


summary, freq, stats, baseline, breakdowns, answer = load()

st.title("Miraclib clinical trial: immune cell populations")
st.caption("Loblaw Bio · data from cell-count.csv, loaded into SQLite by load_data.py")

tab2, tab3, tab4 = st.tabs([
    "Part 2 · Frequency overview",
    "Part 3 · Responders vs non-responders",
    "Part 4 · Baseline subset",
])

# --------------------------------------------------------------------------- #
with tab2:
    st.subheader("Relative frequency of each cell population per sample")
    c1, c2, c3 = st.columns(3)
    c1.metric("Samples", f"{summary['sample'].nunique():,}")
    c2.metric("Populations", summary["population"].nunique())
    c3.metric("Rows", f"{len(summary):,}")

    f1, f2 = st.columns([2, 1])
    picked = f1.multiselect("Filter samples (blank = all)", sorted(summary["sample"].unique()))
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
    st.download_button("Download CSV", view.to_csv(index=False), "frequency_summary.csv")

# --------------------------------------------------------------------------- #
with tab3:
    st.subheader("Melanoma patients on miraclib, PBMC samples")

    mode = st.radio(
        "Unit of analysis",
        ["all_samples", "per_subject", "by_timepoint"],
        format_func={
            "all_samples": "All PBMC samples (primary)",
            "per_subject": "One value per subject (robustness)",
            "by_timepoint": "Each timepoint separately",
        }.get,
        horizontal=True,
    )

    plot_df = freq
    if mode == "per_subject":
        plot_df = freq.groupby(["subject", "response", "population"], as_index=False)["percentage"].mean()
    elif mode == "by_timepoint":
        t = st.select_slider("Time from treatment start (days)",
                             sorted(freq["time_from_treatment_start"].unique()))
        plot_df = freq[freq["time_from_treatment_start"] == t]

    populations = sorted(plot_df["population"].unique())
    fig = make_subplots(rows=1, cols=len(populations), subplot_titles=populations)
    for i, pop in enumerate(populations, start=1):
        g = plot_df[plot_df["population"] == pop]
        for r in ("yes", "no"):
            fig.add_trace(go.Box(
                y=g.loc[g["response"] == r, "percentage"], name=LABELS[r],
                marker_color=COLORS[r], boxpoints=False, legendgroup=r,
                showlegend=(i == 1),
                hovertemplate=f"{pop}<br>{LABELS[r]}<br>%{{y:.2f}}%<extra></extra>",
            ), row=1, col=i)
    fig.update_yaxes(title_text="Relative frequency (%)", row=1, col=1)
    fig.update_xaxes(showticklabels=False)
    fig.update_layout(height=460, margin=dict(t=40, b=20),
                      legend=dict(orientation="h", y=1.12, x=0))
    st.plotly_chart(fig, use_container_width=True)

    res = stats[mode]
    if mode == "by_timepoint":
        res = res[res["time_from_treatment_start"] == t]
    st.markdown(
        "**Test:** two-sided Mann-Whitney U per population (frequencies aren't normally "
        "distributed), Benjamini-Hochberg correction across the 5 populations. "
        f"Significant = q < {A.ALPHA}. Effect size is the rank-biserial correlation "
        "(positive = higher in responders)."
    )
    st.dataframe(
        res, hide_index=True, use_container_width=True,
        column_config={
            c: st.column_config.NumberColumn(format="%.4f")
            for c in ["median_responders", "median_non_responders", "median_diff",
                      "effect_size_rbc", "p_value", "q_value"]
        },
    )

    sig = res[res["significant"]]["population"].tolist()
    nominal = res[res["p_value"] < A.ALPHA]["population"].tolist()
    if sig:
        st.success(f"Significant after FDR correction: {', '.join(sig)}")
    elif nominal:
        st.warning(
            f"No population is significant after FDR correction. Nominally significant "
            f"(p < 0.05, uncorrected): {', '.join(nominal)}. Treat as a lead to confirm, "
            "not a finding."
        )
    else:
        st.info("No population differs significantly between responders and non-responders.")

# --------------------------------------------------------------------------- #
with tab4:
    st.subheader("Melanoma · miraclib · PBMC · baseline (time = 0)")
    st.metric("Baseline samples", len(baseline))

    titles = {
        "samples_per_project": "Samples per project",
        "subjects_by_response": "Subjects by response",
        "subjects_by_sex": "Subjects by sex",
    }
    cols = st.columns(3)
    for col, (key, df) in zip(cols, breakdowns.items()):
        with col:
            st.markdown(f"**{titles[key]}**")
            label = df.columns[0]
            bar = go.Figure(go.Bar(
                x=df[label], y=df["n"], marker_color="#257de0", marker_cornerradius=4, text=df["n"],
                textposition="outside", hovertemplate="%{x}: %{y}<extra></extra>",
            ))
            bar.update_layout(height=260, bargap=0.45, margin=dict(t=10, b=10, l=10, r=10),
                              yaxis=dict(showgrid=False, visible=False))
            st.plotly_chart(bar, use_container_width=True)
            st.dataframe(df, hide_index=True, use_container_width=True)

    with st.expander("All baseline samples"):
        st.dataframe(baseline, hide_index=True, use_container_width=True)

    st.divider()
    st.markdown(
        "**Melanoma males (all sample and treatment types), responders, time = 0: "
        "average B-cell count**"
    )
    st.metric("Average b_cell count", f"{answer:.2f}")
