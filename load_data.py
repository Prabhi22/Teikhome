"""Part 1: initialise the SQLite database and load cell-count.csv.

Usage: python load_data.py
Creates (or rebuilds) cell_counts.db in the repository root.
"""

import csv
import sqlite3
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT / "cell-count.csv"
DB_PATH = ROOT / "cell_counts.db"

POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]

SCHEMA = """
PRAGMA foreign_keys = ON;

CREATE TABLE projects (
    project_id TEXT PRIMARY KEY
);

-- Project, condition, age, sex, treatment and response are constant across a
-- subject's samples in the CSV, so they are stored once per subject.
CREATE TABLE subjects (
    subject_id TEXT PRIMARY KEY,
    project_id TEXT NOT NULL REFERENCES projects(project_id),
    condition  TEXT NOT NULL,
    age        INTEGER,
    sex        TEXT CHECK (sex IN ('M', 'F')),
    treatment  TEXT NOT NULL,
    response   TEXT CHECK (response IN ('yes', 'no'))  -- NULL = missing in the CSV
);

CREATE TABLE samples (
    sample_id                 TEXT PRIMARY KEY,
    subject_id                TEXT NOT NULL REFERENCES subjects(subject_id),
    sample_type               TEXT NOT NULL,
    time_from_treatment_start INTEGER NOT NULL
);

CREATE TABLE populations (
    population TEXT PRIMARY KEY
);

-- One count row per (sample, population).
CREATE TABLE cell_counts (
    sample_id  TEXT NOT NULL REFERENCES samples(sample_id),
    population TEXT NOT NULL REFERENCES populations(population),
    count      INTEGER NOT NULL CHECK (count >= 0),
    PRIMARY KEY (sample_id, population)
);

CREATE INDEX idx_subjects_filter ON subjects(condition, treatment);
CREATE INDEX idx_samples_subject ON samples(subject_id);
CREATE INDEX idx_samples_filter  ON samples(sample_type, time_from_treatment_start);

-- Percentages are relative to the sum of the five measured populations.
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
    projects, subjects, samples, counts = set(), {}, [], []
    with open(CSV_PATH, newline="") as f:
        for row in csv.DictReader(f):
            projects.add(row["project"])
            # A blank response (healthy, untreated subjects) is missing in the CSV
            # and stored as NULL.
            subject = (
                row["subject"], row["project"], row["condition"], int(row["age"]),
                row["sex"], row["treatment"], row["response"] or None,
            )
            if subjects.setdefault(row["subject"], subject) != subject:
                raise ValueError(f"Inconsistent subject attributes for {row['subject']}")
            samples.append((
                row["sample"], row["subject"], row["sample_type"],
                int(row["time_from_treatment_start"]),
            ))
            counts.extend((row["sample"], population, int(row[population]))
                          for population in POPULATIONS)

    if not samples:
        raise ValueError(f"{CSV_PATH.name} contains no sample rows")

    # Build into a temporary file and only replace the existing database once
    # every insert has committed, so a bad input leaves the previous DB intact.
    with TemporaryDirectory(dir=DB_PATH.parent) as temp_dir:
        temp_db = Path(temp_dir) / DB_PATH.name
        con = sqlite3.connect(temp_db)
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

        temp_db.replace(DB_PATH)

    print(
        f"Loaded {len(projects)} projects, {len(subjects)} subjects, "
        f"{len(samples)} samples, {len(counts)} cell counts into {DB_PATH.name}"
    )


if __name__ == "__main__":
    main()
