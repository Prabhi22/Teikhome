"""Parts 2-4: summary table, responder statistics and subset queries.

Usage: python analysis.py   (after python load_data.py)
Writes all results to outputs/. The dashboard imports the same functions,
so the numbers shown there and in outputs/ always match.
"""

import sqlite3
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent
DB_PATH = ROOT / "cell_counts.db"
OUT_DIR = ROOT / "outputs"
ALPHA = 0.05


def connect(db_path: Path = DB_PATH) -> sqlite3.Connection:
    if not db_path.exists():
        raise FileNotFoundError(f"{db_path} not found - run `python load_data.py` first")
    return sqlite3.connect(db_path)


def summary_table(con: sqlite3.Connection) -> pd.DataFrame:
    return pd.read_sql(
        "SELECT sample, total_count, population, count, percentage "
        "FROM sample_frequencies ORDER BY sample, population",
        con,
    )


def responder_frequencies(con: sqlite3.Connection) -> pd.DataFrame:
    """Per-sample relative frequencies for melanoma / miraclib / PBMC responders and non-responders."""
    return pd.read_sql(
        """
        SELECT f.sample, s.subject_id AS subject, s.time_from_treatment_start,
               sub.response, f.population, f.percentage
        FROM sample_frequencies f
        JOIN samples  s   ON s.sample_id   = f.sample
        JOIN subjects sub ON sub.subject_id = s.subject_id
        WHERE sub.condition = 'melanoma'
          AND sub.treatment = 'miraclib'
          AND s.sample_type = 'PBMC'
          AND sub.response IN ('yes', 'no')
        """,
        con,
    )


def baseline_frequencies(freq: pd.DataFrame) -> pd.DataFrame:
    """Day-0 values. Raises if any subject has more than one baseline value per population."""
    baseline = freq[freq.time_from_treatment_start == 0]
    if baseline.duplicated(["subject", "population"]).any():
        raise ValueError("Expected one baseline sample per subject")
    return baseline


def subject_means(freq: pd.DataFrame) -> pd.DataFrame:
    """Each subject's mean percentage across all collection days (0, 7 and 14)."""
    return freq.groupby(["subject", "response", "population"], as_index=False)["percentage"].mean()


def _compare(df: pd.DataFrame) -> pd.DataFrame:
    """Two-sided Mann-Whitney U (a rank-based comparison) per population, with
    Benjamini-Hochberg adjustment across the populations in this analysis."""
    rows = []
    for population, group in df.groupby("population"):
        yes = group.loc[group.response == "yes", "percentage"]
        no = group.loc[group.response == "no", "percentage"]
        u, p = stats.mannwhitneyu(yes, no, alternative="two-sided")
        rows.append({
            "population": population,
            "n_responders": len(yes),
            "n_non_responders": len(no),
            "median_responders": yes.median(),
            "median_non_responders": no.median(),
            "median_diff": yes.median() - no.median(),
            # rank-biserial correlation: >0 means responders tend to be higher
            "effect_size_rbc": 2 * u / (len(yes) * len(no)) - 1,
            "p_value": p,
        })
    out = pd.DataFrame(rows)
    out["q_value"] = stats.false_discovery_control(out["p_value"], method="bh")
    out["significant"] = out["q_value"] < ALPHA
    return out.sort_values("p_value").reset_index(drop=True)


def responder_stats(freq: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Responder vs non-responder comparisons.

    - baseline: day 0 only, one value per subject. This is the comparison for
      predicting response before treatment.
    - by_timepoint: each collection day separately; days 7 and 14 are exploratory.
    - per_subject: each subject's mean across days 0, 7 and 14.
    - all_samples: pooled across days. Each subject contributes three samples,
      so the samples are not independent and these p-values overstate the
      evidence. Kept for reproducibility, not for decisions.
    """
    by_timepoint = []
    for timepoint, group in freq.groupby("time_from_treatment_start"):
        result = _compare(group)
        result.insert(0, "time_from_treatment_start", timepoint)
        by_timepoint.append(result)
    return {
        "baseline": _compare(baseline_frequencies(freq)),
        "by_timepoint": pd.concat(by_timepoint, ignore_index=True),
        "per_subject": _compare(subject_means(freq)),
        "all_samples": _compare(freq),
    }


def boxplot_figure(freq: pd.DataFrame):
    """Descriptive boxplots of all samples (repeated samples per subject)."""
    populations = sorted(freq.population.unique())
    fig, axes = plt.subplots(1, len(populations), figsize=(3.2 * len(populations), 4.4))
    for ax, population in zip(axes, populations):
        group = freq[freq.population == population]
        data = [group.loc[group.response == response, "percentage"] for response in ("yes", "no")]
        boxes = ax.boxplot(data, tick_labels=["Responder", "Non-responder"],
                           patch_artist=True, widths=0.6, showfliers=False)
        for patch, color in zip(boxes["boxes"], ["#257de0", "#f47230"]):
            patch.set_facecolor(color)
            patch.set_alpha(0.75)
        ax.set_title(population)
        ax.set_ylabel("Relative frequency (%)" if population == populations[0] else "")
    fig.suptitle(
        "All samples (descriptive): melanoma / miraclib / PBMC, "
        f"{freq['sample'].nunique():,} samples from {freq['subject'].nunique():,} subjects "
        "(days 0, 7, 14)"
    )
    fig.tight_layout()
    return fig


BASELINE_FILTER = """
    sub.condition = 'melanoma'
    AND sub.treatment = 'miraclib'
    AND s.sample_type = 'PBMC'
    AND s.time_from_treatment_start = 0
"""


def baseline_samples(con: sqlite3.Connection) -> pd.DataFrame:
    return pd.read_sql(
        f"""
        SELECT s.sample_id, s.subject_id, sub.project_id, sub.response, sub.sex,
               sub.age, s.sample_type, s.time_from_treatment_start
        FROM samples s JOIN subjects sub ON sub.subject_id = s.subject_id
        WHERE {BASELINE_FILTER}
        ORDER BY s.sample_id
        """,
        con,
    )


def baseline_breakdowns(con: sqlite3.Connection) -> dict[str, pd.DataFrame]:
    def count_by(group_col: str, count_expr: str, label: str) -> pd.DataFrame:
        return pd.read_sql(
            f"""
            SELECT {group_col} AS {label}, {count_expr} AS n
            FROM samples s JOIN subjects sub ON sub.subject_id = s.subject_id
            WHERE {BASELINE_FILTER}
            GROUP BY {group_col} ORDER BY {group_col}
            """,
            con,
        )

    return {
        "samples_per_project": count_by("sub.project_id", "COUNT(*)", "project"),
        "subjects_by_response": count_by("sub.response", "COUNT(DISTINCT sub.subject_id)", "response"),
        "subjects_by_sex": count_by("sub.sex", "COUNT(DISTINCT sub.subject_id)", "sex"),
    }


def melanoma_male_responder_baseline_bcell(con: sqlite3.Connection) -> tuple[float, int]:
    """Mean raw B-cell count and sample count: melanoma, male, responders, time 0,
    any sample type or treatment."""
    value, n_samples = con.execute(
        """
        SELECT AVG(c.count), COUNT(*)
        FROM cell_counts c
        JOIN samples  s   ON s.sample_id    = c.sample_id
        JOIN subjects sub ON sub.subject_id = s.subject_id
        WHERE c.population = 'b_cell'
          AND sub.condition = 'melanoma'
          AND sub.sex = 'M'
          AND sub.response = 'yes'
          AND s.time_from_treatment_start = 0
        """
    ).fetchone()
    return value, n_samples


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    con = connect()
    try:
        summary = summary_table(con)
        summary.to_csv(OUT_DIR / "part2_frequency_summary.csv", index=False)
        print(f"Part 2: {len(summary)} rows -> outputs/part2_frequency_summary.csv")

        freq = responder_frequencies(con)
        results = responder_stats(freq)
        for name, df in results.items():
            df.to_csv(OUT_DIR / f"part3_stats_{name}.csv", index=False)
        boxplot_figure(freq).savefig(OUT_DIR / "part3_boxplot.png", dpi=150)
        columns = ["population", "median_diff", "effect_size_rbc", "p_value", "q_value", "significant"]
        print("\nPart 3 (primary): baseline (day 0), Mann-Whitney U, BH-adjusted")
        print(results["baseline"][columns].to_string(index=False))
        print("\nPart 3: subject average across days 0, 7 and 14")
        print(results["per_subject"][columns].to_string(index=False))

        baseline_samples(con).to_csv(OUT_DIR / "part4_baseline_samples.csv", index=False)
        print("\nPart 4: melanoma / miraclib / PBMC / baseline")
        for name, df in baseline_breakdowns(con).items():
            df.to_csv(OUT_DIR / f"part4_{name}.csv", index=False)
            print(f"  {name}: " + ", ".join(f"{value}={n}" for value, n in df.itertuples(index=False)))

        avg, n_samples = melanoma_male_responder_baseline_bcell(con)
        (OUT_DIR / "part4_answer.txt").write_text(f"{avg:.2f}\n")
        print(f"\nAvg B cells, melanoma male responders at time 0: {avg:.2f} ({n_samples} samples)")
    finally:
        con.close()


if __name__ == "__main__":
    main()
