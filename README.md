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

## Repository layout

| File | Purpose |
|---|---|
| `load_data.py` | **Part 1.** Creates the SQLite schema and loads `cell-count.csv` into `cell_counts.db` |
| `analysis.py` | **Parts 2–4.** Query and statistics functions; run directly, it writes results to `outputs/` |
| `dashboard.py` | Streamlit dashboard. It imports the same functions from `analysis.py`, so its numbers match `outputs/` |
| `outputs/` | Generated tables (CSV), the boxplot (PNG) and the Part 4 answer |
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

**Design rationale**

- **Normalised by grain.** In the CSV, project, condition, age, sex, treatment and response never vary within a subject. The loader checks this. So they're stored once per subject, not repeated on every sample. Sample-level fields (type, timepoint) live on `samples`.
- **Cell counts in long format.** Each (sample, population) pair is one row, not five fixed columns. A new population (say a `treg` panel) is just a new row in `populations` and new count rows, with no schema migration and no query changes. Per-population aggregates are a simple `GROUP BY population`.
- **Integrity in the database.** Foreign keys, `CHECK` constraints on `sex`, `response` and non-negative counts, and a composite primary key that blocks duplicate measurements.
- **Indexes match the access patterns.** The analyses filter on condition, treatment, sample type and timepoint, and join samples to subjects. Those columns are indexed.
- **Derived data as a view.** Part 2's relative frequencies are a SQL view using window functions, so they're always consistent with the raw counts.

**Scaling to hundreds of projects and thousands of samples.** The same design holds:
- `projects` can take more metadata (sponsor, indication, protocol) without touching other tables.
- Long-format counts grow linearly and stay index-friendly. Assay-level metadata (panel, batch, run date) would fit in an `assays` table that `cell_counts` references.
- For much larger volumes or many concurrent users, the schema ports almost unchanged to Postgres, and the frequency view could become a materialised table refreshed at load time.

## Part 2: Frequency overview

`outputs/part2_frequency_summary.csv` has one row per sample per population, with columns `sample, total_count, population, count, percentage`. In the dashboard it's filterable and downloadable.

## Part 3: Responders vs non-responders

**Cohort:** melanoma, miraclib, PBMC samples, response = yes/no.

**Method**
- **Test:** two-sided **Mann-Whitney U** for each population. It's non-parametric because relative frequencies are bounded percentages and not assumed normal.
- **Multiple testing:** five populations are tested, so p-values get a **Benjamini-Hochberg FDR** correction, and significance means q < 0.05.
- **Effect size:** the rank-biserial correlation (positive means higher in responders), alongside the median difference.
- **Repeated measures:** every subject has samples at days 0, 7 and 14, so samples aren't independent. Besides the primary all-samples test, I also run it (a) with one averaged value per subject, and (b) at each timepoint separately.

**Results** (`outputs/part3_stats_*.csv`, boxplot in `outputs/part3_boxplot.png`)

| population | median diff (resp − non-resp, % points) | p | q (BH) |
|---|---|---|---|
| cd4_t_cell | +0.56 | 0.013 | 0.067 |
| b_cell | −0.36 | 0.056 | 0.139 |
| nk_cell | −0.29 | 0.121 | 0.202 |
| monocyte | −0.33 | 0.163 | 0.204 |
| cd8_t_cell | +0.12 | 0.639 | 0.639 |

**Conclusion:**
- **CD4 T cells** are the only population with a nominally significant difference (p = 0.013, slightly higher in responders). The result holds when each subject counts once (p = 0.012).
- **After correcting for five tests, no population reaches significance** (q = 0.067), and the effect is small (rank-biserial ≈ 0.06).
- **At baseline (day 0) no population differs** (all p > 0.2). That matters for *predicting* response before treatment.
- CD4 is a lead worth following up with more subjects or a pre-registered test, not yet strong evidence of a predictive biomarker.

## Part 4: Baseline subset

**Filter:** melanoma, miraclib, PBMC, `time_from_treatment_start = 0`, which gives 656 samples.

| Breakdown | Result |
|---|---|
| Samples per project | prj1: 384, prj3: 272 |
| Subjects by response | responders: 331, non-responders: 325 |
| Subjects by sex | male: 344, female: 312 |

**Question:** among melanoma males of all sample and treatment types, what is the average B-cell count for responders at time 0?
**Answer: 10206.15** (485 samples; also in `outputs/part4_answer.txt`).
