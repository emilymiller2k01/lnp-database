"""Reconcile the identity-resolution counts quoted in Section 3.1.

A reviewer read 619,313 - 619,049 = 264 collapsed records against "235 groups
carry experiments under more than one identifier" and "187 of 189 candidate
groups", and could not see how 235 groups fit inside 189. The three numbers
count different populations; this prints each so the text can say which.

    $PY -m analysis.task_1_5_identity_counts
"""

import sqlite3

from lnp_bench import data

Q = {
 "lipid records":                 "SELECT COUNT(*) FROM lipids",
 "resolved entities (chem_id)":   "SELECT COUNT(DISTINCT chem_id) FROM lipids",
 "chem_id groups holding >1 lipid_id":
     "SELECT COUNT(*) FROM (SELECT chem_id FROM lipids GROUP BY chem_id HAVING COUNT(*)>1)",
 "records absorbed by those groups":
     "SELECT SUM(n-1) FROM (SELECT COUNT(*) AS n FROM lipids GROUP BY chem_id HAVING n>1)",
 "largest group size":
     "SELECT MAX(n) FROM (SELECT COUNT(*) AS n FROM lipids GROUP BY chem_id)",
 "groups carrying experiments under >1 lipid_id (ionizable role)": """
     WITH used AS (
       SELECT DISTINCT f.ionizable_lipid_id AS lipid_id
       FROM formulations f JOIN experiments e ON e.formulation_id = f.formulation_id
       WHERE f.ionizable_lipid_id IS NOT NULL)
     SELECT COUNT(*) FROM (
       SELECT l.chem_id FROM lipids l JOIN used u ON u.lipid_id = l.lipid_id
       GROUP BY l.chem_id HAVING COUNT(DISTINCT l.lipid_id) > 1)""",
 "...of those, with a recorded value (the Phase 0 step-01 filter)": """
     WITH used AS (
       SELECT DISTINCT f.ionizable_lipid_id AS lipid_id
       FROM formulations f JOIN experiments e ON e.formulation_id = f.formulation_id
       WHERE e.value IS NOT NULL AND f.ionizable_lipid_id IS NOT NULL)
     SELECT COUNT(*) FROM (
       SELECT l.chem_id FROM lipids l JOIN used u ON u.lipid_id = l.lipid_id
       GROUP BY l.chem_id HAVING COUNT(DISTINCT l.lipid_id) > 1)""",
 "...same, excluding the 24 skeleton-merged groups": """
     WITH used AS (
       SELECT DISTINCT f.ionizable_lipid_id AS lipid_id
       FROM formulations f JOIN experiments e ON e.formulation_id = f.formulation_id
       WHERE e.value IS NOT NULL AND f.ionizable_lipid_id IS NOT NULL)
     SELECT COUNT(*) FROM (
       SELECT l.chem_id FROM lipids l JOIN used u ON u.lipid_id = l.lipid_id
       GROUP BY l.chem_id
       HAVING COUNT(DISTINCT l.lipid_id) > 1
          AND COUNT(DISTINCT l.inchi_key) = 1)""",
 "groups carrying experiments under >1 lipid_id (any lipid role)": """
     WITH used AS (
       SELECT DISTINCT f.ionizable_lipid_id AS lipid_id FROM formulations f
         JOIN experiments e ON e.formulation_id = f.formulation_id
         WHERE f.ionizable_lipid_id IS NOT NULL
       UNION
       SELECT DISTINCT f.helper_lipid_id FROM formulations f
         JOIN experiments e ON e.formulation_id = f.formulation_id
         WHERE f.helper_lipid_id IS NOT NULL)
     SELECT COUNT(*) FROM (
       SELECT l.chem_id FROM lipids l JOIN used u ON u.lipid_id = l.lipid_id
       GROUP BY l.chem_id HAVING COUNT(DISTINCT l.lipid_id) > 1)""",
}

def main() -> int:
    data.verify()
    con = sqlite3.connect(f"file:{data.DEFAULT_DB}?mode=ro", uri=True)
    vals = {}
    for label, q in Q.items():
        try:
            v = con.execute(q).fetchone()[0]
        except sqlite3.Error as e:
            v = f"[{e}]"
        vals[label] = v
        print(f"{label:62s} {v}")
    try:
        print(f"\n{'records - entities':62s} "
              f"{vals['lipid records'] - vals['resolved entities (chem_id)']}")
    except TypeError:
        pass
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
