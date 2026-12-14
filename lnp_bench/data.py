"""
data.py -- load the frozen modellable set.

THE HASH GUARD IS THE POINT OF THIS MODULE.

Phase 0 was rebuilt a dozen times while it was being developed, and the database
hash changed on every rebuild. If a model is fitted against a database that has
moved since the splits were frozen, nothing visible goes wrong: the code runs,
the metrics compute, the numbers look plausible, and they are not reproducible
by anyone including you. That is the only failure mode on the hazard list which
produces no symptom, so it is checked on every load rather than trusted.

WHAT COUNTS AS MODELLABLE
    tier A or B          -- a block with at least two lipids, so a contrast exists
    direction known      -- endpoint_ontology.higher_is_better is not NULL,
                            otherwise the response has no orientation
    structure resolved   -- canonical_smiles present (14 of 32,244 rows fail this)

Tier C (18 blocks, too few lipids), tier D (647 single-lipid blocks, no contrast
possible), the 12 ambiguous source labels and the redundant endpoint
re-encodings are all excluded upstream by Phase 0 and never appear here.

RESPONSE VARIABLES
    rank_pct_in_block   0..1, every A+B row. The primary target.
    anchor_relative     tier A only (6,884 rows). Magnitude preserved, but see
                        `anchor_relative_basis`: 'log2_ratio' and
                        'log_difference_native_base' are NOT on the same scale
                        and must not be pooled into one regression without
                        rescaling.

Both are oriented so that higher means better delivery.
"""

from __future__ import annotations

import hashlib
import re
import sqlite3
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

DEFAULT_DB = "/scratch/em3g20/lnp_data/lnp_phase0.db"
DEFAULT_FREEZE = Path(__file__).resolve().parent.parent / "phase0" / "FREEZE.md"

RESPONSES = ("rank_pct_in_block", "anchor_relative")


class DatabaseChangedError(RuntimeError):
    """The database no longer matches the frozen hash."""


@dataclass(frozen=True)
class Freeze:
    db_sha256: str
    seed: int
    path: Path

    @classmethod
    def load(cls, freeze_path: Path | str = DEFAULT_FREEZE) -> "Freeze":
        text = Path(freeze_path).read_text()
        sha = re.search(r"\|\s*SHA-256\s*\|\s*`([a-f0-9]{64})`", text)
        seed = re.search(r"\|\s*Split seed\s*\|\s*`(\d+)`", text)
        if not sha or not seed:
            raise ValueError(f"could not parse hash/seed from {freeze_path}")
        return cls(sha.group(1), int(seed.group(1)), Path(freeze_path))


def sha256_of(path: str | Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while block := fh.read(chunk):
            h.update(block)
    return h.hexdigest()


def verify(db_path: str | Path = DEFAULT_DB,
           freeze_path: Path | str = DEFAULT_FREEZE) -> Freeze:
    """Raise unless the database matches the frozen hash. Call before any fit."""
    frozen = Freeze.load(freeze_path)
    actual = sha256_of(db_path)
    if actual != frozen.db_sha256:
        raise DatabaseChangedError(
            f"\n  database : {db_path}"
            f"\n  expected : {frozen.db_sha256}"
            f"\n  actual   : {actual}"
            f"\n\nThe database has changed since the splits were frozen. Either restore it,"
            f"\nor re-freeze deliberately and re-derive every number that depends on it."
            f"\nDo NOT proceed: results would not be reproducible."
        )
    return frozen


# One row per modellable experiment, with everything the feature blocks need.
_QUERY = """
SELECT
    s.experiment_id,
    s.block_id,
    s.comparability_tier,
    s.endpoint_class,
    s.chem_id,
    s.n_lipids_in_block,
    s.direction_applied,
    s.rank_pct_in_block,
    s.z_in_block,
    s.anchor_relative,
    s.anchor_relative_basis,
    s.anchor_chem_id,
    e.publication_id,
    e.value              AS raw_value,
    e.value_name,
    e.model_type_clean,
    e.delivery_target_clean,
    e.cargo_class,
    e.dose,
    e.route_of_administration,
    f.formulation_id,
    f.source_dataset,
    f.ionizable_mol_pct,
    f.helper_mol_pct,
    f.sterol_mol_pct,
    f.peg_mol_pct,
    f.np_ratio,
    f.mixing_method_clean,
    f.cationic_lipid_to_cargo_wt_ratio,
    l.canonical_smiles,
    l.molecular_weight,
    l.logp,
    l.tpsa,
    l.hbd, l.hba, l.rotatable_bonds, l.n_rings, l.formal_charge
FROM experiment_standardised s
JOIN experiments  e ON e.experiment_id = s.experiment_id
JOIN formulations f ON f.formulation_id = e.formulation_id
JOIN lipids       l ON l.lipid_id = f.ionizable_lipid_id
WHERE s.comparability_tier IN ('A', 'B')
  AND s.direction_applied IS NOT NULL
  AND l.canonical_smiles IS NOT NULL AND l.canonical_smiles != ''
"""


def load(db_path: str | Path = DEFAULT_DB,
         tiers: tuple[str, ...] = ("A", "B"),
         endpoint_classes: tuple[str, ...] | None = None,
         response: str = "rank_pct_in_block",
         min_block_lipids: int = 2,
         freeze_path: Path | str = DEFAULT_FREEZE,
         skip_hash_check: bool = False) -> pd.DataFrame:
    """Return the modellable set as a dataframe, with `y` as the chosen response.

    skip_hash_check exists only for development against a deliberately modified
    copy. Never set it for anything whose number reaches the paper.
    """
    if response not in RESPONSES:
        raise ValueError(f"response must be one of {RESPONSES}, got {response!r}")
    if not skip_hash_check:
        verify(db_path, freeze_path)

    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        df = pd.read_sql(_QUERY, con)
    finally:
        con.close()

    df = df[df.comparability_tier.isin(tiers)]
    if endpoint_classes is not None:
        df = df[df.endpoint_class.isin(endpoint_classes)]
    df = df[df.n_lipids_in_block >= min_block_lipids]

    # anchor_relative is tier A only; dropping NaN here rather than later keeps
    # the row count honest in every downstream report
    df = df[df[response].notna()].copy()
    df["y"] = df[response]

    # a block that lost rows to the filters may no longer hold a contrast
    counts = df.groupby("block_id").chem_id.nunique()
    df = df[df.block_id.map(counts) >= min_block_lipids].copy()

    df.attrs["response"] = response
    df.attrs["db_path"] = str(db_path)
    return df.reset_index(drop=True)


def load_splits(db_path: str | Path = DEFAULT_DB,
                task: str = "loso_publication") -> pd.DataFrame:
    """Frozen fold assignments. `split` is the fold id for loso, or train/val/test."""
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        return pd.read_sql(
            "SELECT experiment_id, task, label, split, group_key "
            "FROM benchmark_splits WHERE task = ?", con, params=(task,))
    finally:
        con.close()


def describe(df: pd.DataFrame) -> str:
    """One-line-per-fact summary, for printing at the top of every experiment log."""
    lines = [
        f"rows              {len(df):,}",
        f"blocks            {df.block_id.nunique()}",
        f"distinct lipids   {df.chem_id.nunique():,}",
        f"publications      {df.publication_id.nunique()}",
        f"response          {df.attrs.get('response', '?')}",
        f"tiers             {dict(df.comparability_tier.value_counts())}",
    ]
    top = df.endpoint_class.value_counts().head(4)
    lines.append("endpoint classes  " + ", ".join(f"{k}={v:,}" for k, v in top.items()))
    return "\n".join(lines)


# --- alternative block definitions ------------------------------------------
# The block is (publication x endpoint x model x cargo). That choice is the one
# genuinely arbitrary construction in the comparability layer, and it is the
# strongest thing a reviewer can attack -- more so than the response transform,
# since rank_pct, z_in_block and anchor_relative are all monotone functions of
# the same value and therefore the SAME ordering (verified: rho = 1.0000 in
# every block). No choice among those answers the objection; varying the
# blocking does.
#
# Re-blocking changes the response as well as the grouping: a rank is defined
# within a block, so a different blocking means different ranks.

BLOCK_DEFINITIONS = {
    "coarsest": ["publication_id"],
    "coarser": ["publication_id", "value_name"],
    "current": ["publication_id", "value_name", "model_type_clean", "cargo_class"],
    "finer": ["publication_id", "value_name", "model_type_clean", "cargo_class",
              "delivery_target_clean"],
    "finest": ["publication_id", "value_name", "model_type_clean", "cargo_class",
               "delivery_target_clean", "dose"],
}


def reblock(df: pd.DataFrame, definition: str = "current",
            min_block_lipids: int = 2) -> pd.DataFrame:
    """Recompute block_id and the rank response under a different blocking.

    `direction_applied` is reused from the frozen layer rather than recomputed,
    so the orientation (higher = better delivery) is identical across
    definitions and only the grouping changes. Ranks are rebuilt from the raw
    value, because a rank from the old blocking would be meaningless under a
    new one.
    """
    if definition not in BLOCK_DEFINITIONS:
        raise KeyError(f"unknown blocking {definition!r}; "
                       f"have {sorted(BLOCK_DEFINITIONS)}")
    keys = BLOCK_DEFINITIONS[definition]
    d = df.copy()
    # fillna BEFORE astype(str): under pandas' string dtype a NaN in a float
    # column survives astype(str) as a float and breaks the join
    parts = d[keys].fillna("__na__").astype("object").astype(str)
    d["block_id"] = (parts.agg("|".join, axis=1)
                     .map(lambda s: hashlib.sha1(s.encode()).hexdigest()[:16]))

    sign = d.direction_applied.fillna(1).astype(float)
    oriented = sign * d.raw_value.astype(float)
    # Rank within the NEW block, 0..1, higher = better. Must match phase0_04's
    # convention exactly -- it uses 0-based ranks over (n-1), whereas pandas'
    # pct=True gives 1/n..1. Both are monotone so Spearman cannot tell them
    # apart, but matching lets `reblock(df, "current")` be checked against the
    # frozen column, which is the only way to know this function is correct.
    grp = oriented.groupby(d.block_id)
    ranks = grp.rank(method="average") - 1.0          # 0-based
    sizes = grp.transform("size") - 1.0
    d["rank_pct_in_block"] = np.where(sizes > 0, ranks / sizes.replace(0, 1), 0.0)
    d["y"] = d["rank_pct_in_block"]
    counts = d.groupby("block_id").chem_id.nunique()
    d["n_lipids_in_block"] = d.block_id.map(counts)
    d = d[d.n_lipids_in_block >= min_block_lipids].copy()
    d.attrs["response"] = "rank_pct_in_block"
    d.attrs["blocking"] = definition
    return d.reset_index(drop=True)
