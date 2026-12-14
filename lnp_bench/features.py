"""
features.py -- three independently switchable feature blocks.

WHY SWITCHABLE
    Task 1.4 asks how much of delivery variance is lipid chemistry, how much is
    formulation ratio, and how much is the study. The ablation that answers it
    is just "fit with each block dropped in turn", which is free if the blocks
    were separable from the start and a rewrite if they were not.

    It also makes Task 1.1's structure-free baseline a one-line change: fit with
    FORMULATION and CONTEXT only. If that matches the full model under
    leave-one-publication-out, cross-study prediction is not learning chemistry,
    which would be the most important finding in the paper.

THE CONTEXT BLOCK IS DANGEROUS, DELIBERATELY
    model_type_clean + delivery_target_clean + cargo_class may jointly identify
    a block almost uniquely. A model given those can learn the block's mean
    response and ignore the lipid entirely -- which scores well and means
    nothing. That is why `context` is off by default, and why the scrambled
    label control in evaluate.py exists. Turn it on knowingly.

LIPID STRUCTURE
    Morgan fingerprints (r=2, 2048 bits) plus the RDKit descriptors already
    stored on `lipids`. Fingerprints are computed per DISTINCT STRUCTURE and
    broadcast, not per row: 31,377 rows share 13,288 structures, so computing
    per row would be ~2.4x wasted work.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import physchem

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator
    RDLogger.DisableLog("rdApp.*")
except ImportError:  # pragma: no cover
    Chem = None

# descriptors Phase 0 already computed and stored, so no recomputation needed
STORED_DESCRIPTORS = [
    "molecular_weight", "logp", "tpsa",
    "hbd", "hba", "rotatable_bonds", "n_rings", "formal_charge",
]

FORMULATION_NUMERIC = [
    "ionizable_mol_pct", "helper_mol_pct", "sterol_mol_pct", "peg_mol_pct",
    "np_ratio", "cationic_lipid_to_cargo_wt_ratio",
]
FORMULATION_CATEGORICAL = ["mixing_method_clean"]

CONTEXT_CATEGORICAL = [
    "model_type_clean", "delivery_target_clean", "cargo_class", "endpoint_class",
]

# Block identity as an explicit feature. ONLY meaningful under a split where
# test blocks also appear in training -- i.e. a random split. Under
# leave-one-study-out a held-out study's blocks are unseen by construction, so
# this contributes nothing and would be misleading to include.
#
# It exists to make the variance decomposition arbitrable. The rank-based
# ablation cannot see a study effect at all: within-block ranks have the
# between-block term normalised away before the model sees it, so predicting a
# block's mean yields a constant and an undefined Spearman. Measuring the block
# term therefore needs a magnitude response (anchor_relative) and a
# magnitude metric (R-squared), with block identity available as a feature.
BLOCK_CATEGORICAL = ["block_id"]


@dataclass
class FeatureConfig:
    """Which blocks to build. Defaults are the honest configuration."""
    structure: bool = True
    formulation: bool = True
    context: bool = False          # off by default: see module docstring
    block: bool = False            # random split only: see BLOCK_CATEGORICAL
    fingerprint_bits: int = 2048
    fingerprint_radius: int = 2
    fingerprint_counts: bool = False   # see REPRESENTATIONS
    use_fingerprints: bool = True
    use_descriptors: bool = True
    use_physchem: bool = False         # see physchem.py
    representation: str = "morgan_r2_bin_2048"
    names: list[str] = field(default_factory=list)

    def label(self) -> str:
        on = [n for n, v in (("struct", self.structure),
                             ("form", self.formulation),
                             ("ctx", self.context),
                             ("block", self.block)) if v]
        return "+".join(on) if on else "none"


# Module-level cache, keyed on (smiles, radius, bits). build() is called once
# per train fold and once per test fold -- 47 folds under leave-one-publication-out
# means ~94 calls over the same ~13k structures, so without this the fingerprint
# work is repeated nearly a hundred times.
_FP_CACHE: dict[tuple[str, int, int, bool], np.ndarray] = {}


def _fingerprints(smiles: pd.Series, radius: int, bits: int,
                  counts: bool = False) -> tuple[np.ndarray, list[str]]:
    """Morgan fingerprints, computed once per distinct structure and cached.

    `counts` switches which environments occur for how many times each occurs.
    That one flag is the whole of Section 3.5's proposed fix: a binary vector
    records that a radius-2 methylene environment is PRESENT, so a C12 and a
    C18 tail on one scaffold set identical bits, while a count vector records
    ten of them against sixteen and separates the homologues.
    """
    if Chem is None:
        raise ImportError("RDKit required for structural features")
    dtype = np.uint16 if counts else np.uint8
    gen = None
    for smi in smiles.drop_duplicates():
        key = (smi, radius, bits, counts)
        if key in _FP_CACHE:
            continue
        if gen is None:
            gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=bits)
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            _FP_CACHE[key] = np.zeros(bits, dtype=dtype)
        elif counts:
            _FP_CACHE[key] = gen.GetCountFingerprintAsNumPy(mol).astype(dtype)
        else:
            _FP_CACHE[key] = gen.GetFingerprintAsNumPy(mol).astype(dtype)
    mat = np.vstack([_FP_CACHE[(s, radius, bits, counts)] for s in smiles])
    return mat, [f"fp_{i}" for i in range(bits)]


def clear_cache() -> None:
    """Drop the fingerprint cache. Only needed if memory is tight."""
    _FP_CACHE.clear()


@dataclass
class Fitted:
    """Everything learned from the TRAINING fold and applied unchanged to test.

    Two kinds of thing live here and they leak differently:

      categories  which values a categorical column can take. Fitting these on
                  the full dataset would be defensible (it is closer to schema
                  than to statistics), but they are fitted on train for
                  consistency, and a category only seen at test time maps to
                  all-zeros -- the right answer for something never observed.

      medians     imputation values for missing numerics. These are STATISTICS
                  and fitting them on anything but train is leakage. In a paper
                  whose subject is leakage, computing them over train+test
                  would be indefensible.

    An earlier version of this module recomputed both inside each build() call,
    so train and test imputed missing descriptors to different numbers and
    one-hot columns did not align. That crashed four of nine benchmark cells and,
    worse, would have silently mis-scored any cell where the widths happened to
    coincide.
    """
    categories: dict[str, list[str]]
    medians: dict[str, float]


def fit(train: pd.DataFrame, cfg: "FeatureConfig | None" = None) -> Fitted:
    """Learn categories and imputation values from the training fold only."""
    cfg = cfg or FeatureConfig()
    cats = fit_vocabulary(train)
    med: dict[str, float] = {}
    for col in STORED_DESCRIPTORS + FORMULATION_NUMERIC:
        if col in train.columns:
            v = pd.to_numeric(train[col], errors="coerce").median()
            med[col] = float(v) if pd.notna(v) else 0.0
    return Fitted(categories=cats, medians=med)


def fit_vocabulary(df: pd.DataFrame) -> dict[str, list[str]]:
    """Freeze the category list for every categorical column.

    THIS IS NOT OPTIONAL AND THE REASON IS SUBTLE.

    pd.get_dummies builds its columns from the categories present in whatever
    frame it is handed. Called separately on a train fold and a test fold, it
    produces different columns whenever a category appears in one and not the
    other -- which happens constantly under leave-one-publication-out, since a
    held-out study often uses a mixing method no other study used.

    The visible symptom is a width mismatch and a crash. The DANGEROUS case is
    when the widths coincide but the columns do not align: column 7 means
    'microfluidic' in train and 'ethanol_injection' in test, the model fits, the
    metrics compute, and the result is silently garbage.

    So the vocabulary is fitted once on the full dataset and passed to every
    build() call. Unseen categories at predict time map to all-zeros, which is
    the correct behaviour for a category the model never saw.
    """
    vocab: dict[str, list[str]] = {}
    for col in FORMULATION_CATEGORICAL + CONTEXT_CATEGORICAL + BLOCK_CATEGORICAL:
        if col in df.columns:
            vals = df[col].fillna("__missing__").astype(str).unique()
            vocab[col] = sorted(vals.tolist())
    return vocab


def _one_hot(df: pd.DataFrame, cols: list[str], prefix: str,
             vocab: dict[str, list[str]] | None) -> tuple[np.ndarray, list[str]]:
    present = [c for c in cols if c in df.columns]
    if not present:
        return np.empty((len(df), 0), dtype=np.float32), []
    mats, names = [], []
    for col in present:
        series = df[col].fillna("__missing__").astype(str)
        cats = (vocab or {}).get(col)
        if cats is None:
            # no frozen vocabulary: fall back to this frame's categories, which
            # is only safe when building a single matrix that is never paired
            # with another
            cats = sorted(series.unique().tolist())
        codes = pd.Categorical(series, categories=cats)
        mat = np.zeros((len(df), len(cats)), dtype=np.float32)
        valid = codes.codes >= 0          # -1 marks a category not in the vocabulary
        mat[np.arange(len(df))[valid], codes.codes[valid]] = 1.0
        mats.append(mat)
        names += [f"{prefix}_{col}={c}" for c in cats]
    return np.hstack(mats), names


def build(df: pd.DataFrame, cfg: FeatureConfig | None = None,
          fitted: Fitted | None = None) -> tuple[np.ndarray, list[str]]:
    """Return (X, feature_names) for the chosen configuration.

    `fitted` must be supplied whenever the result will be paired with another
    build() call (train vs test). Fit it on TRAIN only -- see fit().
    """
    cfg = cfg or FeatureConfig()
    vocab = fitted.categories if fitted else None
    med = fitted.medians if fitted else {}
    blocks: list[np.ndarray] = []
    names: list[str] = []

    if cfg.structure:
        if cfg.use_fingerprints:
            fp, fp_names = _fingerprints(df.canonical_smiles,
                                         cfg.fingerprint_radius, cfg.fingerprint_bits,
                                         cfg.fingerprint_counts)
            blocks.append(fp.astype(np.float32))
            names += fp_names
        if cfg.use_descriptors:
            desc = df[STORED_DESCRIPTORS].astype(float)
            # median-impute: a missing descriptor should not become an implicit zero,
            # which for logp or formal_charge would be a meaningful value
            desc = desc.fillna(pd.Series(
                {c: med.get(c, 0.0) for c in STORED_DESCRIPTORS}))
            blocks.append(desc.to_numpy(dtype=np.float32))
            names += [f"desc_{c}" for c in STORED_DESCRIPTORS]
        if cfg.use_physchem:
            pc, pc_names = physchem.matrix(df.canonical_smiles)
            blocks.append(pc)
            names += pc_names

    if cfg.formulation:
        num = df[[c for c in FORMULATION_NUMERIC if c in df.columns]].astype(float)
        num = num.fillna(pd.Series(
            {c: med.get(c, 0.0) for c in num.columns})).fillna(0.0)
        blocks.append(num.to_numpy(dtype=np.float32))
        names += [f"form_{c}" for c in num.columns]
        oh, oh_names = _one_hot(df, FORMULATION_CATEGORICAL, "form", vocab)
        if oh.shape[1]:
            blocks.append(oh)
            names += oh_names

    if cfg.context:
        oh, oh_names = _one_hot(df, CONTEXT_CATEGORICAL, "ctx", vocab)
        if oh.shape[1]:
            blocks.append(oh)
            names += oh_names

    if cfg.block:
        oh, oh_names = _one_hot(df, BLOCK_CATEGORICAL, "blk", vocab)
        if oh.shape[1]:
            blocks.append(oh)
            names += oh_names

    if not blocks:
        raise ValueError("no feature blocks enabled")
    X = np.hstack(blocks)
    cfg.names = names
    return X, names


# The configurations Paper 1 actually needs, named so experiments read clearly.
PRESETS = {
    "full":            FeatureConfig(structure=True,  formulation=True,  context=False),
    "structure_only":  FeatureConfig(structure=True,  formulation=False, context=False),
    "formulation_only": FeatureConfig(structure=False, formulation=True,  context=False),
    "structure_free":  FeatureConfig(structure=False, formulation=True,  context=True),
    "with_context":    FeatureConfig(structure=True,  formulation=True,  context=True),
    # --- variance-arbitration presets (random split + anchor_relative + R2) ---
    "block_only":      FeatureConfig(structure=False, formulation=False, block=True),
    "block_structure": FeatureConfig(structure=True,  formulation=False, block=True),
    "block_formulation": FeatureConfig(structure=False, formulation=True, block=True),
    "block_full":      FeatureConfig(structure=True,  formulation=True,  block=True),
}


# --- the representation sweep (reviewer request, Section 3.5's untested fix) --
#
# Section 3.5 shows that binary Morgan r=2 collides chain-length homologues and
# concludes that "a count-based or longer-radius fingerprint would separate
# these cases". That sentence is a prediction, and these configurations are
# what tests it. Each differs from `morgan_r2_bin_2048` in the STRUCTURE block
# only: formulation is present in all of them and the model, the splits, the
# response and the aggregation are untouched, so any difference in score is
# attributable to the representation.
#
# Three questions are asked of each, and they are not the same question:
#   1. does it still collide held-out structures with training ones?
#   2. what does the chemistry-grouped split score once it does not?
#   3. does anything cross a library boundary -- the zero-overlap folds?
#
# (1) and (2) move together by construction: removing collisions can only
# lower the grouped-split figure, since the collisions were inflating it. (3)
# is the one that could come out either way, and is the question Section 5
# leaves open.
REPRESENTATIONS = {
    "morgan_r2_bin_2048": FeatureConfig(
        fingerprint_radius=2, fingerprint_bits=2048, fingerprint_counts=False,
        representation="morgan_r2_bin_2048"),
    "morgan_r2_count_2048": FeatureConfig(
        fingerprint_radius=2, fingerprint_bits=2048, fingerprint_counts=True,
        representation="morgan_r2_count_2048"),
    "morgan_r3_count_2048": FeatureConfig(
        fingerprint_radius=3, fingerprint_bits=2048, fingerprint_counts=True,
        representation="morgan_r3_count_2048"),
    "morgan_r4_count_4096": FeatureConfig(
        fingerprint_radius=4, fingerprint_bits=4096, fingerprint_counts=True,
        representation="morgan_r4_count_4096"),
    # no fingerprint at all: the physical parameterisation on its own, so that
    # whatever it achieves cannot be credited to the fingerprint beside it
    "physchem": FeatureConfig(
        use_fingerprints=False, use_descriptors=True, use_physchem=True,
        representation="physchem"),
    # the combination a practitioner would actually reach for
    "morgan_r2_count_physchem": FeatureConfig(
        fingerprint_radius=2, fingerprint_bits=2048, fingerprint_counts=True,
        use_physchem=True, representation="morgan_r2_count_physchem"),
    # graph: no precomputed structure vector at all. The D-MPNN reads the
    # molecule itself and receives these columns as global features, which is
    # how chemprop takes a --features_path.
    "graph": FeatureConfig(
        use_fingerprints=False, use_descriptors=True, use_physchem=False,
        representation="graph"),
}


def representation(name: str) -> FeatureConfig:
    """A fresh config for one representation. Fresh because build() writes
    `names` back onto the config, and a shared instance would then carry
    another fold's column list."""
    if name not in REPRESENTATIONS:
        raise KeyError(f"unknown representation {name!r}; "
                       f"have {sorted(REPRESENTATIONS)}")
    import copy
    return copy.deepcopy(REPRESENTATIONS[name])
