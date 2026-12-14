# Environment and versioning record

## Versioning policy

The database is released as versioned snapshots under semantic versioning
applied to the *schema*, not the content:

- **MAJOR** — a breaking schema change: a table or column removed or renamed,
  a column's type or meaning changed, or a controlled vocabulary term redefined.
  Queries written against the previous major version may stop working.
- **MINOR** — new sources ingested, new rows, new nullable columns, new
  vocabulary terms added. Existing queries keep working and keep meaning the
  same thing; they may return more rows.
- **PATCH** — corrections to existing values (QA fixes, provenance repairs)
  with no schema or vocabulary change.

Every release carries:

- a frozen SQLite file and a per-table CSV export,
- `source_datasets.date_added`, so the set of sources in any release is
  recoverable from the file itself,
- a `CHANGELOG.md` entry naming the sources added and the values corrected,
- an immutable archive DOI (one per release, plus a concept DOI resolving to
  the latest).

The release accompanying this paper is **v1.0.0**. Analyses in the paper pin
that version; re-running them against a later minor version will add records
and may move the estimates.

## Licensing

- **Database content** (the SQLite file and CSV exports): CC BY 4.0.
- **Code** (loaders, schema definition, cheminformatics pipeline, analysis and
  figure scripts): MIT.
- Values transcribed from primary literature are facts, not creative
  expression, and are redistributed as such; each row carries its source
  publication DOI so the original can always be cited directly. Aggregated
  resources re-ingested here (SwissLipids, LNPDB, LNP Atlas, LNP_ML, AGILE,
  iPhos) retain their own upstream licences, which are recorded per source in
  `source_datasets`.

## Environments

The published numbers were produced under two environments:

| Purpose | Python | Key packages |
|---|---|---|
| Loaders, cheminformatics, figures, rank-based tests | 3.10.13 | RDKit 2022.09.5, pandas 1.5.3, numpy 1.26.4, matplotlib 3.10.8, SciPy 1.15.3 |
| Mixed-effects, within-source, LOSO, permutation | 3.11.17 | statsmodels 0.15.0, SciPy 1.17.1, pandas 3.0.6, numpy 2.4.6 |

`repro/environment.yml` and `repro/Dockerfile` replace both with a single
environment (Python 3.11.17, RDKit 2025.09.6, statsmodels 0.15.0) that runs
every analysis. New work should use it.

## Cross-version verification of the cheminformatics layer

Because the original RDKit 2022.09.5 environment no longer exists, the
stability of the cheminformatics layer across the version change was measured
directly rather than assumed. A random sample of 5,000 of the 25,547
LNP-relevant lipids carrying a stored canonical SMILES (seed 20261207) was
re-standardised from its stored input SMILES under RDKit 2025.09.6 (conda-forge build `rdkit-2026.09.1`) using the
same normaliser-then-uncharger pipeline, and compared against the stored
values:

| Quantity | Reproduced exactly | Differing | Failed to parse |
|---|---|---|---|
| Full InChIKey | 4,988 / 5,000 (99.76%) | **0** | 12 (0.24%) |
| Canonical SMILES | 4,951 / 5,000 (99.02%) | 37 (0.74%) | 12 (0.24%) |

The InChIKey — the key that drives lipid deduplication, cross-dataset matching
and benchmark-split leakage control — is reproduced with **zero**
disagreements. Every identity-level conclusion in the paper is therefore
invariant to the RDKit version change.

The 37 canonical-SMILES disagreements are all multi-charge zwitterionic
phosphatidyl lipids from the iPhos library, where the newer uncharger
neutralises protonated amines and phosphate oxygens that the older one left
charged. These are string-level differences in the same molecule: the
corresponding InChIKeys agree in every case. The 12 parse failures are stored
inputs that no version accepts and that carry a `standardization_status` flag.

Re-running this check over all 619,313 lipids rather than a sample is
`repro/verify_cheminformatics.py`; it is a SLURM job, not a login-node script.
