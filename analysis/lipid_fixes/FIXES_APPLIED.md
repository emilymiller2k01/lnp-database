# Lipid merges applied 2026-12-07

Script: `fix_truncated_ionizable_lipids.py --apply` (dry-run output verified first).

One merge stands (MC3). The second (SM-102) was wrong and was reversed the same day --
see below. The original script guarded only on molecular FORMULA, which is not
sufficient to establish identity; it has since been hardened to compare InChIKey against
a reference structure built from the authoritative IUPAC name.

## Merge 1 -- DLin-MC3-DMA

| | dropped | kept |
|---|---|---|
| lipid_id | 619148 | **3130** |
| source | im2024_crispr_cas9_lnp | lnp_ml |
| formula / MW | C42H77NO2 / 628.08 | C43H79NO2 / 642.11 |
| InChIKey | JJYUKEKLTHGXTG-KWXKLSQISA-N | NRLNQCOGCKAESA-KWXKLSQISA-N |
| common_name | 'DLin-MC3-DMA (MC3)' | was NULL, set to 'DLin-MC3-DMA' |

Reference: DLin-MC3-DMA, CAS 1224606-06-7, C43H79NO2, MW 642.11.
82 formulations repointed: bolsoni2023_skin_hitandrun (40),
lu2025_spleen_tropic_lnp (29), im2024_crispr_cas9_lnp (13).
lipid 3130 now carries 2,384 formulations (was 2,302).

Dropped row's stored values, for audit:
```
smiles           CCCCC/C=C\C/C=C\CCCCCCCC(CCCCCCCC/C=C\C/C=C\CCCCC)OC(=O)CCCN(C)C      -> C42, ester at C18 of a 36-C chain
canonical_smiles CCCCC/C=C\C/C=C\CCCCCCCCC(CCCCCCC/C=C\C/C=C\CCCCC)OC(=O)CCCN(C)C      -> C42, ester at C19 of a 36-C chain
```
The two columns were different molecules, so canonical_smiles was never a
canonicalisation of that row's own smiles. Correct structure, for reference:
`CCCCC/C=C\C/C=C\CCCCCCCCC(CCCCCCCC/C=C\C/C=C\CCCCC)OC(=O)CCCN(C)C`

## Merge 2 -- SM-102: ATTEMPTED, WRONG, REVERSED

**This merge was made incorrectly and has been undone.** Recorded in full because the
mistake is instructive.

The im2024 row (619150, C43H85NO5 / 696.15 / PMSUVNGZJZBJGQ) was genuinely truncated.
But it was merged into `lipid_id 87` (lnp_ml) on the strength of a matching molecular
formula and mass alone -- C44H87NO5, MW 710.18. **Formula and mass are not identity.**
Lipid 87 is a different isomer:

```
SM-102 IUPAC (im2024 Methods, and the standard name):
  heptadecan-9-yl 8-((2-hydroxyethyl)(6-oxo-6-(UNDECYLOXY)HEXYL)amino)octanoate

lipid    87  ...CCCCCCCCC-O-C(=O)-CCCCCCC-N...   nonyloxy (9C) + octyl (8C)   WRONG
lipid 20886  ...CCCCCCCCCCC-O-C(=O)-CCCCC-N...   undecyloxy (11C) + hexyl (6C)  SM-102
```

Lipid 87 is an unrelated member of the lnp_ml library that happens to be isomeric with
SM-102. The real SM-102 was already in the database as **lipid_id 20886** (lnpdb),
InChIKey BGNVBNJYBVCBJH-UHFFFAOYSA-N, `lipid_code='SM-102'`, common_name empty.

Reversal applied the same day:
* `Im2024_CrLNP_SM102_pH6.0` repointed 87 -> **20886**
* `common_name` on lipid 87 set back to NULL (its original state)
* `common_name='SM-102'` set on lipid 20886
* lipid 87 verified back at its pre-merge 38 formulations; 20886 now at 35

Identity was re-verified programmatically in both directions before committing: the
target's InChIKey must equal the key computed from the IUPAC-derived reference SMILES,
and lipid 87's must not.

**Rule going forward:** confirm a lipid merge by InChIKey against a structure built from
the authoritative IUPAC name, never by formula or mass. Row 619150's own `smiles` was
also deleted in the first merge, so the truncated structure is preserved only in this
record: `CCCCCCCCCCCOC(=O)CCCCCN(CCO)CCCCCCC(=O)OC(CCCCCCCC)CCCCCCCC` was NOT it; the
stored value computed to C43H85NO5 / PMSUVNGZJZBJGQ-UHFFFAOYSA-N.

## Merge 1 re-verified

The MC3 merge is correct and stands. The SMILES hardcoded in
`populate_scripts/32_load_im2024_crispr_cas9_lnp.py` line 350 computes to
C43H79NO2 / 642.11 / **NRLNQCOGCKAESA-KWXKLSQISA-N**, identical to lipid 3130's key.
The loader's intended molecule and the merge target are the same compound.

## Also removed

Two `lipid_structure_files` rows and their files on disk. Both were ETKDG conformers
embedded from truncated structures, so they described molecules that do not exist:
`structures/lipid_619148.mol` (10,185 B, generated 2026-09-02) and
`structures/lipid_619150.mol` (11,181 B, 2026-09-02). Removing both was correct
regardless of the SM-102 merge being reversed: row 619150's structure was genuinely
wrong, so its conformer was wrong too. Lipids 3130 and 20886 have their own conformers. Files moved to `/home/em3g20/lnp/analysis/lipid_fixes/removed_conformers/` rather than
deleted outright (/scratch is over quota, so they could not be parked beside the originals).

## Verified after

* 0 dangling references in formulations (all five lipid slots), formulation_reagents,
  lipid_descriptors_agile, swisslipids_crossref, lipid_structure_files
* 0 unresolvable lipid foreign keys database-wide, 0 orphaned structure files
* lipid 87 confirmed back at 38 formulations and common_name NULL; lipid 20886 at 35
  formulations and named; `Im2024_CrLNP_SM102_pH6.0` confirmed on 20886
* im2024's four other discrete lipids re-verified exactly against reference formulas:
  Cholesterol (C27H46O/386.65), DSPC (C44H88NO8P/790.15), ALC-0315 (C48H95NO5/766.29)
  and DOTAP (C42H80NO4+/663.10). So 2 of the 6 discrete lipids in that source were
  defective, not the whole loader.
* Its two PEG lipids (ALC-0159, DMG-PEG2000) were NOT verified this way: PEG species have
  no single reference formula, since the stored SMILES fixes an arbitrary repeat count.
  That is a separate, pre-existing representational issue -- DMG-PEG2000 already exists in
  the database at several different masses and InChIKeys across sources, so it will not
  self-match either. It is not the CH2-truncation defect and was left alone.

## Counts changed

| quantity | before | after |
|---|---|---|
| lipid entities | 619,319 | 619,317 |
| LNP-relevant lipids | 25,693 | 25,691 |
| lipids with a 3D conformer | 619,062 | 619,060 |

## Deliberately NOT done: formulation_crossref

All 377 crossref rows touching the repointed formulations have **both** sides inside
the repointed set, so no existing row became wrong -- the table is incomplete, not
corrupt. Recomputing under the existing rule would assert **403,494** cross-source MC3
pairs, more than the entire current table of 299,655, because the rule matches on
ionizable-lipid InChIKey alone and MC3 now spans 2,384 formulations across 10 sources.
That rule is already documented as catching 9 of 34,550 real duplicate pairs, so the
recompute would propagate a known-defective rule at scale. The composition-based default
resolution policy supersedes it. Left as-is on purpose.
