"""Interactive dashboard for Parts 2-4. Run with `make dashboard`."""

import subprocess
import sys

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import streamlit as st

import analysis as A

COLORS = {"yes": "#257de0", "no": "#f47230"}
LABELS = {"yes": "Responder", "no": "Non-responder"}
POPULATION_LABELS = {
    "b_cell": "B cells",
    "cd4_t_cell": "CD4 T cells",
    "cd8_t_cell": "CD8 T cells",
    "monocyte": "Monocytes",
    "nk_cell": "NK cells",
}

st.set_page_config(page_title="Loblaw Bio - Miraclib Immune Profiling", layout="wide")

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
        answer = A.melanoma_male_responder_baseline_bcell(con)
    finally:
        con.close()
    return summary, freq, stats, baseline, breakdowns, answer


summary, freq, stats, baseline, breakdowns, answer = load(A.DB_PATH.stat().st_mtime)

st.title("Miraclib clinical trial: immune cell populations")

tab2, tab3, tab4 = st.tabs(["Cell Frequencies", "Treatment Response", "Baseline Samples"])

with tab2:
    sample_ids = sorted(summary["sample"].unique())
    selected = st.selectbox("Sample (type to search)", sample_ids, index=0)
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
    )
    st.caption("Share of sample is each population's count divided by the sum of the "
               "five measured populations.")

    with st.expander(f"Browse all samples ({len(sample_ids):,} samples, {len(summary):,} rows)"):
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
        st.caption("Filters change the table only. The download always contains every sample.")
    st.download_button("Download full CSV", summary.to_csv(index=False), "frequency_summary.csv")

with tab3:
    st.caption("Melanoma · miraclib · PBMC")

    baseline_stats = stats["baseline"]
    if baseline_stats["significant"].any():
        hits = ", ".join(baseline_stats.loc[baseline_stats["significant"], "population"])
        st.markdown(f"**At baseline, {hits} differed significantly between responders and "
                    "non-responders after FDR correction.**")
    else:
        st.markdown("**At baseline, none of the five measured immune cell populations differed "
                    "significantly between responders and non-responders after FDR correction.**")

    mode = st.radio(
        "View",
        ["baseline", "by_timepoint", "per_subject", "all_samples"],
        format_func={
            "baseline": "Baseline (day 0)",
            "by_timepoint": "By collection day",
            "per_subject": "Subject average across days 0, 7, and 14",
            "all_samples": "All samples (descriptive)",
        }.get,
        horizontal=True,
    )

    if mode == "baseline":
        plot_df = A.baseline_frequencies(freq)
    elif mode == "by_timepoint":
        timepoint = st.select_slider("Collection day (days from treatment start)",
                                     sorted(freq["time_from_treatment_start"].unique()))
        plot_df = freq[freq["time_from_treatment_start"] == timepoint]
    elif mode == "per_subject":
        plot_df = A.subject_means(freq)
    else:
        plot_df = freq

    plot_col, size_col = st.columns([4, 1])
    with plot_col:
        populations = sorted(plot_df["population"].unique())
        fig = make_subplots(rows=1, cols=len(populations), subplot_titles=populations)
        for i, population in enumerate(populations, start=1):
            group = plot_df[plot_df["population"] == population]
            for response in ("yes", "no"):
                fig.add_trace(go.Box(
                    y=group.loc[group["response"] == response, "percentage"],
                    name=LABELS[response], marker_color=COLORS[response], boxpoints=False,
                    legendgroup=response, showlegend=(i == 1),
                    hovertemplate=f"{population}<br>{LABELS[response]}<br>%{{y:.2f}}%<extra></extra>",
                ), row=1, col=i)
        fig.update_yaxes(title_text="Relative frequency (%)", row=1, col=1)
        fig.update_xaxes(showticklabels=False)
        fig.update_layout(height=440, margin=dict(t=40, b=20),
                          legend=dict(orientation="h", y=1.14, x=0))
        st.plotly_chart(fig, use_container_width=True)

    with size_col:
        st.markdown("**Group sizes**")
        one_population = plot_df[plot_df["population"] == populations[0]]
        sizes = {"Group": [], "Subjects": []}
        has_samples = "sample" in plot_df
        if has_samples:
            sizes["Samples"] = []
        for response in ("yes", "no"):
            rows = one_population[one_population["response"] == response]
            sizes["Group"].append(LABELS[response])
            sizes["Subjects"].append(rows["subject"].nunique())
            if has_samples:
                sizes["Samples"].append(rows["sample"].nunique())
        st.dataframe(sizes, hide_index=True, use_container_width=True)
        if mode == "all_samples":
            st.caption("Each subject contributes samples from days 0, 7 and 14, "
                       "so these samples are not independent.")
        elif mode == "per_subject":
            st.caption("One averaged value per subject, using all three collection days.")

    st.caption(
        "Test: two-sided Mann-Whitney U, a rank-based comparison, for each population, with "
        "Benjamini-Hochberg adjustment across the five populations. Significant means "
        f"q < {A.ALPHA}. median_diff is responders minus non-responders in percentage points; "
        "effect_size_rbc is the rank-biserial correlation (positive = higher in responders)."
    )
    number_format = {
        column: st.column_config.NumberColumn(format="%.4f")
        for column in ["median_responders", "median_non_responders", "median_diff",
                       "effect_size_rbc", "p_value", "q_value"]
    }

    if mode == "all_samples":
        with st.expander("Pooled test across all samples (not independent - not for decisions)"):
            st.caption("Pooling three samples per subject overstates the evidence. "
                       "Shown for reproducibility only; use the baseline view for prediction.")
            st.dataframe(stats["all_samples"], hide_index=True, use_container_width=True,
                         column_config=number_format)
    else:
        result = stats[mode]
        if mode == "by_timepoint":
            result = result[result["time_from_treatment_start"] == timepoint]
        st.dataframe(result, hide_index=True, use_container_width=True, column_config=number_format)
        if mode != "baseline":
            top = result.iloc[0]
            st.caption(
                f"Exploratory: the lowest adjusted p-value in this view is {top['population']} "
                f"(q = {top['q_value']:.3f}, median difference {top['median_diff']:+.2f} points). "
                "These are associations, not an estimate of predictive performance, which "
                "would need a separate modelling and validation step."
            )

with tab4:
    st.caption("Melanoma · miraclib · PBMC · day 0")
    st.metric("Baseline samples", len(baseline))

    titles = {
        "samples_per_project": "Samples per project",
        "subjects_by_response": "Subjects by response",
        "subjects_by_sex": "Subjects by sex",
    }
    for column, (key, df) in zip(st.columns(3), breakdowns.items()):
        with column:
            st.markdown(f"**{titles[key]}**")
            st.dataframe(df, hide_index=True, use_container_width=True)

    with st.expander("All baseline samples"):
        st.dataframe(baseline, hide_index=True, use_container_width=True)

    st.divider()
    st.markdown("**Average raw B-cell count: male melanoma responders at day 0**")
    st.caption("Uses all sample types and treatments, so this is a different cohort from "
               "the miraclib / PBMC tables above.")
    st.metric("Average raw B-cell count", f"{answer:,.2f}")
