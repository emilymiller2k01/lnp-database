#!/usr/bin/env python3
"""
define_benchmark_split.py

Defines train/val/test/few-shot splits for the Phase 2 benchmark, and
writes them into a new `benchmark_splits` table in the database.

Two tasks are defined:
  1. organ_target  - classify delivery_target_clean from formulation/lipid
                      features. Primary classes (well-powered, used for
                      train/val/test): lung, liver, immune_cell, muscle,
                      spleen. Low-resource classes (bone_marrow, heart,
                      kidney, ear, injection_site, multiorgan) are held out
                      entirely as a separate few-shot evaluation set - never
                      seen during training/validation.
  2. cargo_type     - classify cargo_type (FLuc/mRNA/siRNA) similarly,
                      stratified train/val/test.

Splitting is GROUPED by ionizable_lipid_id: every experiment/formulation
sharing the same ionizable lipid is kept entirely within one split, so a
lipid never leaks across train/val/test. This matters because your
InChIKey crossref work established that the same real-world lipid appears
under multiple formulations/datasets - a naive row-level random split
would let near-identical entries appear in both train and test.

Usage:
    python define_benchmark_split.py /scratch/em3g20/lnp_data/lnp.db
    python define_benchmark_split.py /scratch/em3g20/lnp_data/lnp.db --dry-run

Requires: scikit-learn, pandas (pip install scikit-learn pandas --user)
"""

import argparse
import sqlite3
import sys
from pathlib import Path

import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold


PRIMARY_ORGAN_CLASSES = ["lung", "liver", "immune_cell", "muscle", "spleen"]
FEW_SHOT_ORGAN_CLASSES = ["bone_marrow", "heart", "kidney", "ear", "injection_site", "multiorgan"]

TRAIN_FRAC, VAL_FRAC, TEST_FRAC = 0.70, 0.15, 0.15


def ensure_splits_table(conn: sqlite3.Connection):
    conn.execute("""
        CREATE TABLE IF NOT EXISTS benchmark_splits (
            experiment_id   INTEGER REFERENCES experiments(experiment_id),
            task            TEXT,   -- 'organ_target' or 'cargo_type'
            label           TEXT,   -- the class value used for stratification
            split           TEXT,   -- 'train', 'val', 'test', 'few_shot'
            group_key       INTEGER, -- ionizable_lipid_id used for grouping
            PRIMARY KEY (experiment_id, task)
        )
    """)
    conn.commit()


def grouped_stratified_split(df: pd.DataFrame, label_col: str, group_col: str,
                              train_frac=TRAIN_FRAC, val_frac=VAL_FRAC, seed=42):
    """
    Splits df into train/val/test such that:
      - no group_col value appears in more than one split
      - class balance in label_col is approximately preserved across splits
    Returns df with an added 'split' column.
    """
    df = df.copy()

    # Drop rows with no group (can't safely place them without leak risk) -
    # keep them as a separate ungrouped pool assigned by simple stratified split.
    has_group = df[group_col].notna()
    grouped_df = df[has_group].copy()
    ungrouped_df = df[~has_group].copy()

    # First split: separate out the test set (~test_frac) via StratifiedGroupKFold
    test_frac = 1 - train_frac - val_frac
    n_splits_test = max(2, round(1 / test_frac))
    sgkf1 = StratifiedGroupKFold(n_splits=n_splits_test, shuffle=True, random_state=seed)
    train_val_idx, test_idx = next(sgkf1.split(grouped_df, grouped_df[label_col], grouped_df[group_col]))
    train_val_df = grouped_df.iloc[train_val_idx]
    test_df = grouped_df.iloc[test_idx]

    # Second split: carve val out of train_val
    val_frac_of_remainder = val_frac / (train_frac + val_frac)
    n_splits_val = max(2, round(1 / val_frac_of_remainder))
    sgkf2 = StratifiedGroupKFold(n_splits=n_splits_val, shuffle=True, random_state=seed)
    train_idx, val_idx = next(sgkf2.split(train_val_df, train_val_df[label_col], train_val_df[group_col]))
    train_df = train_val_df.iloc[train_idx]
    val_df = train_val_df.iloc[val_idx]

    train_df = train_df.assign(split="train")
    val_df = val_df.assign(split="val")
    test_df = test_df.assign(split="test")

    # Ungrouped rows (no ionizable_lipid_id linked): assign via simple
    # stratified random split, since there's no group to protect.
    if len(ungrouped_df) > 0:
        ungrouped_df = ungrouped_df.copy()
        rng = pd.Series(range(len(ungrouped_df)))
        shuffled = ungrouped_df.sample(frac=1, random_state=seed).reset_index(drop=True)
        n = len(shuffled)
        n_train = int(n * train_frac)
        n_val = int(n * val_frac)
        shuffled.loc[:n_train, "split"] = "train"
        shuffled.loc[n_train:n_train + n_val, "split"] = "val"
        shuffled.loc[n_train + n_val:, "split"] = "test"
        ungrouped_df = shuffled

    result = pd.concat([train_df, val_df, test_df, ungrouped_df], ignore_index=True)
    return result


def build_organ_target_split(conn: sqlite3.Connection):
    print("\n=== organ_target task ===")

    query = f"""
        SELECT e.experiment_id, e.delivery_target_clean AS label,
               f.ionizable_lipid_id AS group_key
        FROM experiments e
        JOIN formulations f ON e.formulation_id = f.formulation_id
        WHERE e.delivery_target_clean IN ({",".join("?" * len(PRIMARY_ORGAN_CLASSES))})
    """
    primary_df = pd.read_sql_query(query, conn, params=PRIMARY_ORGAN_CLASSES)
    print("Primary class counts (train/val/test pool):")
    print(primary_df["label"].value_counts().to_string())

    query_fewshot = f"""
        SELECT e.experiment_id, e.delivery_target_clean AS label,
               f.ionizable_lipid_id AS group_key
        FROM experiments e
        JOIN formulations f ON e.formulation_id = f.formulation_id
        WHERE e.delivery_target_clean IN ({",".join("?" * len(FEW_SHOT_ORGAN_CLASSES))})
    """
    fewshot_df = pd.read_sql_query(query_fewshot, conn, params=FEW_SHOT_ORGAN_CLASSES)
    fewshot_df = fewshot_df.assign(split="few_shot")
    print("\nFew-shot holdout class counts (never used in train/val/test):")
    print(fewshot_df["label"].value_counts().to_string())

    split_df = grouped_stratified_split(primary_df, label_col="label", group_col="group_key")
    split_df = pd.concat([split_df, fewshot_df], ignore_index=True)
    split_df["task"] = "organ_target"

    print("\nFinal split sizes:")
    print(split_df.groupby(["split", "label"]).size().unstack(fill_value=0))

    # sanity check: confirm no group_key appears in more than one split
    check = split_df.dropna(subset=["group_key"]).groupby("group_key")["split"].nunique()
    leaked = check[check > 1]
    if len(leaked) > 0:
        print(f"\n WARNING: {len(leaked)} lipid group(s) span multiple splits - this should not happen, please investigate.")
    else:
        print("\nLeakage check passed: no ionizable lipid appears in more than one split.")

    return split_df


def build_cargo_type_split(conn: sqlite3.Connection):
    print("\n=== cargo_type task ===")

    primary_cargo = ["FLuc", "mRNA", "siRNA"]
    query = f"""
        SELECT e.experiment_id, e.cargo_type AS label,
               f.ionizable_lipid_id AS group_key
        FROM experiments e
        JOIN formulations f ON e.formulation_id = f.formulation_id
        WHERE e.cargo_type IN ({",".join("?" * len(primary_cargo))})
    """
    df = pd.read_sql_query(query, conn, params=primary_cargo)
    print("Class counts (train/val/test pool):")
    print(df["label"].value_counts().to_string())

    split_df = grouped_stratified_split(df, label_col="label", group_col="group_key")
    split_df["task"] = "cargo_type"

    print("\nFinal split sizes:")
    print(split_df.groupby(["split", "label"]).size().unstack(fill_value=0))

    check = split_df.dropna(subset=["group_key"]).groupby("group_key")["split"].nunique()
    leaked = check[check > 1]
    if len(leaked) > 0:
        print(f"\n WARNING: {len(leaked)} lipid group(s) span multiple splits - please investigate.")
    else:
        print("\nLeakage check passed: no ionizable lipid appears in more than one split.")

    return split_df


def write_splits(conn: sqlite3.Connection, split_df: pd.DataFrame, dry_run: bool):
    if dry_run:
        print("\n[dry-run] Not writing to benchmark_splits table.")
        return
    rows = list(split_df[["experiment_id", "task", "label", "split", "group_key"]].itertuples(index=False, name=None))
    conn.executemany("""
        INSERT OR REPLACE INTO benchmark_splits (experiment_id, task, label, split, group_key)
        VALUES (?, ?, ?, ?, ?)
    """, rows)
    conn.commit()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("db_path", type=str)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    db_path = Path(args.db_path)
    if not db_path.exists():
        sys.exit(f"Database not found at {db_path}")

    conn = sqlite3.connect(str(db_path))

    if not args.dry_run:
        ensure_splits_table(conn)

    organ_split = build_organ_target_split(conn)
    cargo_split = build_cargo_type_split(conn)

    write_splits(conn, organ_split, args.dry_run)
    write_splits(conn, cargo_split, args.dry_run)

    conn.close()
    print("\nDone.")


if __name__ == "__main__":
    main()