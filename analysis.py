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


# --------------------------------------------------------------------------- #
# Part 2: relative frequency of each population per sample
# --------------------------------------------------------------------------- #
def summary_table(con: sqlite3.Connection) -> pd.DataFrame:
    return pd.read_sql(
        "SELECT sample, total_count, population, count, percentage "
        "FROM sample_frequencies ORDER BY sample, population",
        con,
    )


# --------------------------------------------------------------------------- #
# Part 3: responders vs non-responders (melanoma, miraclib, PBMC)
# --------------------------------------------------------------------------- #
def responder_frequencies(con: sqlite3.Connection) -> pd.DataFrame:
    """Per-sample relative frequencies for the Part 3 cohort."""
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


def _compare(df: pd.DataFrame, value: str = "percentage") -> pd.DataFrame:
    """Two-sided Mann-Whitney U per population, with Benjamini-Hochberg FDR."""
    rows = []
    for pop, g in df.groupby("population"):
        yes = g.loc[g.response == "yes", value]
        no = g.loc[g.response == "no", value]
        u, p = stats.mannwhitneyu(yes, no, alternative="two-sided")
        rows.append({
            "population": pop,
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
    """Primary test plus two robustness checks.

    - all_samples: every PBMC sample (as the brief asks). Each subject
      contributes 3 timepoints, so samples are not fully independent.
    - per_subject: average each subject's timepoints first, so every patient
      counts once. This is the statistically cleaner unit.
    - by_timepoint: the test at each timepoint separately (0 = baseline,
      which is what matters for *predicting* response before treatment).
    """
    per_subject = (
        freq.groupby(["subject", "response", "population"], as_index=False)["percentage"].mean()
    )
    by_time = []
    for t, g in freq.groupby("time_from_treatment_start"):
        res = _compare(g)
        res.insert(0, "time_from_treatment_start", t)
        by_time.append(res)
    return {
        "all_samples": _compare(freq),
        "per_subject": _compare(per_subject),
        "by_timepoint": pd.concat(by_time, ignore_index=True),
    }


def boxplot_figure(freq: pd.DataFrame):
    pops = sorted(freq.population.unique())
    fig, axes = plt.subplots(1, len(pops), figsize=(3.2 * len(pops), 4.2), sharey=False)
    for ax, pop in zip(axes, pops):
        g = freq[freq.population == pop]
        data = [g.loc[g.response == r, "percentage"] for r in ("yes", "no")]
        bp = ax.boxplot(data, tick_labels=["Responder", "Non-responder"],
                        patch_artist=True, widths=0.6, showfliers=False)
        for patch, color in zip(bp["boxes"], ["#257de0", "#f47230"]):
            patch.set_facecolor(color)
            patch.set_alpha(0.75)
        ax.set_title(pop)
        ax.set_ylabel("Relative frequency (%)" if pop == pops[0] else "")
    fig.suptitle("Melanoma / miraclib / PBMC: responders vs non-responders")
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------- #
# Part 4: baseline subset queries
# --------------------------------------------------------------------------- #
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
    def q(group_col: str, count_expr: str, label: str) -> pd.DataFrame:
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
        "samples_per_project": q("sub.project_id", "COUNT(*)", "project"),
        "subjects_by_response": q("sub.response", "COUNT(DISTINCT sub.subject_id)", "response"),
        "subjects_by_sex": q("sub.sex", "COUNT(DISTINCT sub.subject_id)", "sex"),
    }


def melanoma_male_responder_baseline_bcell(con: sqlite3.Connection) -> float:
    """Mean B-cell count: melanoma, male, responders, time 0, any sample type/treatment."""
    (value,) = con.execute(
        """
        SELECT AVG(c.count)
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
    return value


# --------------------------------------------------------------------------- #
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
        print("\nPart 3: Mann-Whitney U, BH-adjusted (all PBMC samples)")
        print(results["all_samples"][["population", "median_diff", "effect_size_rbc",
                                      "p_value", "q_value", "significant"]].to_string(index=False))
        print("\nPart 3 robustness: one value per subject")
        print(results["per_subject"][["population", "p_value", "q_value",
                                      "significant"]].to_string(index=False))

        baseline_samples(con).to_csv(OUT_DIR / "part4_baseline_samples.csv", index=False)
        print("\nPart 4: melanoma / miraclib / PBMC / baseline")
        for name, df in baseline_breakdowns(con).items():
            df.to_csv(OUT_DIR / f"part4_{name}.csv", index=False)
            print(f"  {name}: " + ", ".join(f"{a}={b}" for a, b in df.itertuples(index=False)))

        avg = melanoma_male_responder_baseline_bcell(con)
        (OUT_DIR / "part4_answer.txt").write_text(f"{avg:.2f}\n")
        print(f"\nAvg B cells, melanoma male responders at time 0: {avg:.2f}")
    finally:
        con.close()


if __name__ == "__main__":
    main()
