# Loblaw Bio: Miraclib Immune Cell Analysis

Pipeline and dashboard for analysing immune cell populations in Bob Loblaw's miraclib trial (`cell-count.csv`).

**Dashboard:** https://teikhome-2yqerle8lngqetub6zfuu9.streamlit.app/. Locally it runs at http://localhost:8501 after `make dashboard`.

## Quick start (GitHub Codespaces)

```bash
make setup       # install dependencies from requirements.txt
make pipeline    # build cell_counts.db, then write all results to outputs/
make dashboard   # start the Streamlit dashboard on port 8501
```

Codespaces forwards port 8501 automatically. Open the **Ports** tab and click the globe icon if it doesn't open by itself.

The dashboard has three tabs: **Cell Frequencies** (Part 2), **Treatment Response** (Part 3, with a Baseline / Day 7 / Day 14 selector) and **Baseline Samples** (Part 4).

## Repository layout

| File | Purpose |
|---|---|
| `load_data.py` | **Part 1.** Creates the SQLite schema and loads `cell-count.csv` into `cell_counts.db` |
| `analysis.py` | **Parts 2–4.** Query and statistics functions; run directly, it writes results to `outputs/` |
| `dashboard.py` | Streamlit dashboard. It imports the same functions from `analysis.py`, so its numbers match `outputs/` |
| `outputs/` | Generated tables (CSV), the descriptive boxplot (PNG) and the Part 4 answer |
| `Makefile` | `setup`, `pipeline`, `dashboard` (plus `clean`) |

## Part 1: Database schema

```
projects (project_id PK)
   │ 1..n
subjects (subject_id PK, project_id FK, condition, age, sex, treatment, response)
   │ 1..n
samples  (sample_id PK, subject_id FK, sample_type, time_from_treatment_start)
   │ 1..n
cell_counts (sample_id FK, population FK, count)  PK(sample_id, population)
   │ n..1
populations (population PK)

VIEW sample_frequencies: sample, total_count, population, count, percentage
```

Project, condition, age, sex, treatment and response were consistent across each subject's samples, so I stored those fields once per subject. The loader stops with an error if a subject ever has conflicting values. Sample type and collection day belong to the sample. Each measured population gets its own count row, which the frequency view divides by the sum of the five measured populations. A blank response in the CSV (healthy, untreated subjects) is stored as `NULL`.

Constraints enforce the foreign keys, allowed `sex` and `response` values, non-negative counts and one count per sample and population. `load_data.py` builds the database in a temporary file and replaces `cell_counts.db` only after every insert has committed, so an empty or invalid CSV leaves the previous database intact.

## Part 2: Frequency overview

`outputs/part2_frequency_summary.csv` has one row per sample per population (52,500 rows), with columns `sample, total_count, population, count, percentage`. In the dashboard, Cell Frequencies shows one sample at a time. The full table is under **Browse all samples**, and **Download full CSV** exports every row.

## Part 3: Responders vs non-responders

**Cohort:** melanoma, miraclib, PBMC, response yes or no. That's 1,968 samples from 656 subjects, each sampled on days 0, 7 and 14.

**Method:** for each population, a two-sided Mann-Whitney U test (a rank-based comparison) of responders vs non-responders, with Benjamini-Hochberg adjustment across the five populations within each analysis. A difference counts as significant when q < 0.05. Each result also reports the median difference in percentage points and the rank-biserial correlation (positive means higher in responders).

**Primary comparison: baseline (day 0).** Predicting response means using values from before treatment, so the headline is an exploratory group comparison of each subject's single day-0 sample (331 responders, 325 non-responders).

**Result: at baseline, none of the five populations differs significantly between responders and non-responders after FDR correction.**

| population | median diff (resp − non-resp, points) | rank-biserial | p | q (BH) |
|---|---|---|---|---|
| monocyte | −0.68 | −0.056 | 0.211 | 0.885 |
| cd8_t_cell | −0.21 | −0.029 | 0.514 | 0.885 |
| b_cell | +0.03 | +0.027 | 0.549 | 0.885 |
| cd4_t_cell | +0.10 | +0.012 | 0.796 | 0.885 |
| nk_cell | +0.11 | −0.007 | 0.885 | 0.885 |

**Other comparisons:**
- **Days 7 and 14 (on treatment).** Available in the dashboard's day selector and in `part3_stats_by_timepoint.csv`, each with one sample per subject. Nothing reaches q < 0.05. The smallest is B cells on day 14 (q = 0.072, responders 0.73 points lower).
- **Subject average across days 0, 7 and 14** (`part3_stats_per_subject.csv`). CD4 T cells are higher in responders (mean +0.64 points, Cohen's d = 0.22). That's borderline with Mann-Whitney (q = 0.062) and significant with a Welch's t-test run as a check (q = 0.023). Neither test finds a difference at baseline (q > 0.87), so this looks like an on-treatment effect, not a pre-treatment predictor.

These are exploratory associations. An estimate of predictive performance would need a separate modelling and validation step.

**Output files:**
- `part3_stats_baseline.csv`: primary analysis.
- `part3_stats_per_subject.csv`: subject average across days 0, 7 and 14.
- `part3_stats_by_timepoint.csv`: each collection day separately.
- `part3_stats_all_samples.csv`: pooled across all 1,968 samples, kept for reproducibility only. Each subject contributes three samples, so they aren't independent and these p-values overstate the evidence.
- `part3_boxplot.png`: descriptive boxplots of all samples, labelled with sample and subject counts.

## Part 4: Baseline subset

**Filter:** melanoma, miraclib, PBMC, day 0. That gives 656 samples.

| Breakdown | Result |
|---|---|
| Samples per project | prj1: 384, prj3: 272 |
| Subjects by response | responders: 331, non-responders: 325 |
| Subjects by sex | male: 344, female: 312 |

The project breakdown counts samples, as the brief asks. Response and sex are subject attributes, so those breakdowns count distinct subjects. With one baseline sample per subject, both counts happen to match here.

**Separate B-cell question:** among melanoma males, the average B-cell count for responders at day 0 is **10206.15** (485 samples). This uses the raw B-cell count, not the percentage, and includes all sample types (PBMC and WB) and all treatments. The value is also in `outputs/part4_answer.txt`.
