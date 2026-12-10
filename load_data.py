"""Part 1: initialise the SQLite database and load cell-count.csv.

Usage: python load_data.py
Creates (or rebuilds) cell_counts.db in the repository root.
"""

import csv
import sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT / "cell-count.csv"
DB_PATH = ROOT / "cell_counts.db"

POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]

SCHEMA = """
PRAGMA foreign_keys = ON;

-- A project groups subjects (e.g. a trial arm or study site).
CREATE TABLE projects (
    project_id TEXT PRIMARY KEY
);

-- One row per patient. Clinical attributes are fixed per subject, so they
-- live here rather than being repeated on every sample.
CREATE TABLE subjects (
    subject_id TEXT PRIMARY KEY,
    project_id TEXT NOT NULL REFERENCES projects(project_id),
    condition  TEXT NOT NULL,                 -- indication, e.g. melanoma
    age        INTEGER,
    sex        TEXT CHECK (sex IN ('M', 'F')),
    treatment  TEXT NOT NULL,                 -- e.g. miraclib, none
    response   TEXT CHECK (response IN ('yes', 'no'))  -- NULL = not applicable
);

-- One row per biological sample.
CREATE TABLE samples (
    sample_id                 TEXT PRIMARY KEY,
    subject_id                TEXT NOT NULL REFERENCES subjects(subject_id),
    sample_type               TEXT NOT NULL,  -- e.g. PBMC, WB
    time_from_treatment_start INTEGER NOT NULL
);

-- Lookup of measured immune populations. Adding a new population is a new
-- row here, not a schema change.
CREATE TABLE populations (
    population TEXT PRIMARY KEY
);

-- Cell counts in long format: one row per (sample, population).
CREATE TABLE cell_counts (
    sample_id  TEXT NOT NULL REFERENCES samples(sample_id),
    population TEXT NOT NULL REFERENCES populations(population),
    count      INTEGER NOT NULL CHECK (count >= 0),
    PRIMARY KEY (sample_id, population)
);

CREATE INDEX idx_subjects_filter ON subjects(condition, treatment);
CREATE INDEX idx_samples_subject ON samples(subject_id);
CREATE INDEX idx_samples_filter  ON samples(sample_type, time_from_treatment_start);

-- Part 2 summary table, computed in SQL.
CREATE VIEW sample_frequencies AS
SELECT
    c.sample_id                                        AS sample,
    SUM(c.count) OVER (PARTITION BY c.sample_id)       AS total_count,
    c.population                                       AS population,
    c.count                                            AS count,
    100.0 * c.count / SUM(c.count) OVER (PARTITION BY c.sample_id) AS percentage
FROM cell_counts c;
"""


def main() -> None:
    if DB_PATH.exists():
        DB_PATH.unlink()  # rebuild from scratch so the script is idempotent

    with open(CSV_PATH, newline="") as f:
        rows = list(csv.DictReader(f))

    projects, subjects, samples, counts = set(), {}, [], []
    for r in rows:
        projects.add(r["project"])
        subj = (
            r["subject"], r["project"], r["condition"], int(r["age"]),
            r["sex"], r["treatment"], r["response"] or None,
        )
        if subjects.setdefault(r["subject"], subj) != subj:
            raise ValueError(f"Inconsistent subject attributes for {r['subject']}")
        samples.append((
            r["sample"], r["subject"], r["sample_type"],
            int(r["time_from_treatment_start"]),
        ))
        counts.extend((r["sample"], p, int(r[p])) for p in POPULATIONS)

    con = sqlite3.connect(DB_PATH)
    try:
        con.executescript(SCHEMA)
        con.executemany("INSERT INTO projects VALUES (?)", [(p,) for p in sorted(projects)])
        con.executemany("INSERT INTO subjects VALUES (?,?,?,?,?,?,?)", subjects.values())
        con.executemany("INSERT INTO samples VALUES (?,?,?,?)", samples)
        con.executemany("INSERT INTO populations VALUES (?)", [(p,) for p in POPULATIONS])
        con.executemany("INSERT INTO cell_counts VALUES (?,?,?)", counts)
        con.commit()
    finally:
        con.close()

    print(
        f"Loaded {len(projects)} projects, {len(subjects)} subjects, "
        f"{len(samples)} samples, {len(counts)} cell counts into {DB_PATH.name}"
    )


if __name__ == "__main__":
    main()
