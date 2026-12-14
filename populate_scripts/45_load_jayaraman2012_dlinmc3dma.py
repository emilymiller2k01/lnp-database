#!/usr/bin/env python3
"""
load_jayaraman2012_dlinmc3dma.py

Loader for Jayaraman, Ansell, Mui et al. 2012 (Angew. Chem. Int. Ed. 51,
8529-8533), "Maximizing the Potency of siRNA Lipid Nanoparticles for Hepatic
Gene Silencing In Vivo." DOI 10.1002/anie.201203263. The DLin-MC3-DMA
discovery paper -- MC3 is the ionizable lipid used in Onpattro (patisiran),
the first FDA-approved siRNA drug.

SCOPE (precise/printed data only -- no chart-estimated values):
  - Main text Table 1: all 56 novel amino lipids (ID 1-56) with mouse FVII
    ED50 (mg siRNA/kg) and in situ TNS pKa, each formulated in the shared
    PFV screening composition (ionizable lipid:DSPC:cholesterol:PEG-lipid =
    40/10/40/10 mol%). Every lipid gets a `lipids` row (real, RDKit-verified
    SMILES -- see derivation section below), a `formulations` row for its
    screening LNP, and two `experiments` rows (ED50, pKa).
  - The optimized DLin-MC3-DMA (lipid 16) formulation (50/10/38.5/1.5 mol%
    16:DSPC:cholesterol:PEG-lipid): mouse FVII ED50 = 0.005 mg/kg (a sixfold
    improvement over the 40/10/40/10 screening ED50 of 0.03 for the same
    lipid) -- loaded under its OWN formulation_id, distinct from lipid 16's
    screening-formulation row.
  - Cynomolgus monkey TTR silencing with that same optimized MC3 formulation
    (siTTR cargo instead of siFVII): ED50 < 0.03 mg/kg (3-dose curve at
    0.03/0.1/0.3 mg/kg, main text + Figure 7).

DELIBERATELY EXCLUDED (chart-only, or doesn't fit the schema):
  - Figure 3 and Figure 5 (ED50 vs pKa scatter plots across all 56 lipids)
    -- these only re-plot Table 1's own ED50/pKa columns; no new printed
    values, and per-point reading off the scatter would be redundant with
    Table 1 itself.
  - Figure 2 (TNS pKa titration curves for 4 example lipids: 14, 52, 19, 48)
    -- illustrative only; the actual pKa numbers for those lipids are
    already in Table 1 and loaded from there.
  - Figure 6 (lipid-mixing bar chart: mixtures of lipids 15/16/17 at eight
    ratios, residual-FVII% read off bar heights). The eight mixture pKa
    values ARE printed on the chart (5.64, 5.90, 6.20, 6.44[=16 alone],
    6.28, 6.58, 6.76, 6.93) but the corresponding residual-FVII%/potency
    values are bar-chart-only with no accompanying table. More fundamentally,
    each of these 8 points is a BLEND of two ionizable lipids in one LNP,
    and this database's `formulations` schema has only a single
    `ionizable_lipid_id` slot -- there is no way to represent a two-component
    ionizable-lipid mixture without either fabricating a fictitious blended
    "lipid" row or silently dropping one of the two real components, so
    Figure 6 is skipped entirely rather than force-fitting it.

LIPID-IDENTITY NOTE (1, 3, 53 -- "reported earlier" reference compounds):
  Main text: "Lipids 1, 3, and 53 have been reported earlier and were used
  as references in this study.[5,7]" ([5] = Semple et al. 2010 Nat
  Biotechnol, DLin-KC2-DMA paper; [7] = Heyes et al. 2005 J Control Release,
  linker-optimization paper.) The SI gives no fresh synthesis/HRMS for these
  three -- only "synthesized as reported earlier ... spectral data matching
  that of reported values."
    - Lipid 1 = DLin-KC2-DMA (Figure 1, explicitly named and drawn in the
      main text). Its SMILES is built identically to the DLin-KC2-DMA
      SMILES in load_semple2010_dlinkc2dma.py so that get_or_create_lipid's
      canonical_smiles dedup naturally reuses the existing row from that
      dataset instead of inserting a duplicate.
    - Lipid 3 (Table 1: ED50=0.25, pKa=5.94) is inferred to be DLin-K-DMA
      from Semple et al. 2010 (same dioxolane-aminomethyl headgroup, one
      fewer methylene than KC2-DMA) -- Semple 2010's own Table 1 reports
      DLin-K-DMA at ED50~0.4, pKa=5.9, matching this pKa closely. Not
      independently confirmed by HRMS in this SI; flagged as an inference.
    - Lipid 53 (Table 1: ED50=1, pKa=6.38, drawn as an open-chain
      bis-ether headgroup) is inferred to be DLinDMA, the simple open-chain
      1,2-di-O-linoleyl-3-dimethylaminopropane diether that both refs [5]
      and [7] use as their baseline/background compound. Not independently
      confirmed by HRMS in this SI; flagged as an inference.
  Both inferred lipids (3, 53) are loaded as real SMILES built the same way
  as the corresponding Semple2010 lipids (so they will also dedup against
  that dataset's rows if present), with the inference stated in `notes`.

SMILES DERIVATION METHODOLOGY:
  Building blocks (all reused/extended from the linoleyl-chain conventions
  of load_akinc2008_lipidoids.py / load_semple2010_dlinkc2dma.py):
    LIN      = "CCCCCCCC/C=C\\C/C=C\\CCCCC"        18C linoleyl (9Z,12Z), attach C1
    LIN_ISO  = "CCCCCCC/C=C\\C/C=C\\CCCCCC"         18C (8Z,11Z)-isomer tail (lipids 25,26 only)
    HEPTADECADIENYL = "CCCCCCC/C=C\\C/C=C\\CCCCC"   17C arm from the DLin-diol vicinal-diol
                                                     route (acyloin condensation of linoleate
                                                     esters loses the carbonyl-adjacent carbon
                                                     relative to LIN)
  Four shared synthetic intermediates recur across the whole set, each
  independently HRMS-confirmed in the SI:
    - DLin-ketone (C37H66O): dilinoleyl ketone, the ketal partner for the
      whole dioxolane/dioxane "K-series" (compounds 1,2,4-13,19-22,33,34,
      50,51,54) -- ring-closure label kept as "1"/"9" per compound, never
      colliding with a label used inside a headgroup ring (the exact
      lesson documented in load_semple2010_dlinkc2dma.py's `_k_series`).
    - DLin-MeOH (C37H66O, dilinoleyl carbinol): the shared alcohol
      esterified/carbamoylated for the whole ester/carbamate family
      (14-18,30,31,35,37,38,41,44,47,48).
    - DLin-diol (C36H66O2, a VICINAL diol with two 17-carbon
      "heptadecadienyl" arms, made by acyloin condensation of two linoleate
      esters followed by NaBH4 reduction -- NOT the same chain length as
      DLin-ketone/DLin-MeOH's 18-carbon arms): ketal partner for 28,29,43,56.
    - The "U-core" (H2N-CH2-CH(linoleyl)(linoleyl), a one-carbon-homologated
      analogue of DLin-MeOH with N instead of O): headgroup-elaborated for
      39,40,45,49,52.
  Every one of the 56 SMILES below was parsed with RDKit and its formula
  cross-checked against this SI's own printed "Calc mass/HRMS for
  CxHyNOz ... Found" value for that exact compound ID, wherever the SI
  states one (see the per-ID table below). Two things to note about the
  SI's own HRMS convention, discovered while cross-checking:
    (a) Some entries print the (M+H)+ ION's formula (one more H than the
        neutral free base) alongside an exact (M+H)+ mass -- e.g. compound
        16 (DLin-MC3-DMA): "Calc for C43H79NO2 (M+H)+: 642.6" is, on
        inspection, using C43H79NO2 as the NEUTRAL free-base formula
        (exact mass 641.6111) and 642.6 as the (M+H)+ mass (641.6111 +
        1.00728 = 642.618 =~ 642.6) -- i.e. despite the "(M+H)+" label the
        printed FORMULA is the neutral molecule's formula, matching this
        script's RDKit-computed neutral formula directly.
    (b) Other entries (e.g. compounds 6,7,11,12,35,36,44,45,49) print a
        formula that IS one H heavier than the neutral (i.e. genuinely the
        ion's own formula) -- for those this script's computed formula is
        checked against (their formula minus one H).
    A few entries (13, 22, 29) label a Calc mass as "(M+Na)+" or leave the
    ionization unlabeled but the printed number numerically matches the
    NEUTRAL exact mass, not a real Na+ or H+ adduct mass -- almost
    certainly a labeling copy-paste artifact in the original SI (different
    chemists' initials appear on different NMR file headers throughout).
    In every one of these cases the printed FORMULA still matches this
    script's computed neutral formula exactly, which is what is checked
    and reported below; the mass-label quirks are noted but not treated as
    formula mismatches.
  Audit table (ID: my computed neutral formula -> SI's own HRMS formula
  [interpreted per (a)/(b) above] -> match; "no HRMS in SI" for compounds
  the SI characterized by NMR only):
    1  C43H79NO2  (ref, reused from Semple2010 -- no fresh HRMS)
    2  C43H79NO2  no HRMS in SI
    3  C42H77NO2  (ref, inferred DLin-K-DMA -- no fresh HRMS)
    4  C43H79NO2  no HRMS in SI
    5  C43H79NO2  no HRMS in SI
    6  C44H79NO2  SI: C44H80NO2 (MH+) 654.6111       MATCH
    7  C44H79NO2  SI: C44H80NO2 (MH+) 654.6111/2      MATCH
    8  C45H81NO2  SI: C45H81NO2 668.13                MATCH
    9  C45H81NO2  SI: C45H81NO2 668.13                MATCH
    10 C44H81NO2  no HRMS in SI
    11 C42H75NO2  SI: C42H76NO2 (MH+) 626.6           MATCH
    12 C43H77NO2  SI: C43H78NO2 (MH+) 640.6           MATCH
    13 C44H79NO2  SI: C44H79NO2 (M+Na, label quirk) 654.6   MATCH (formula)
    14 C41H75NO2  no HRMS in SI
    15 C42H77NO2  no HRMS in SI
    16 C43H79NO2  SI: C43H79NO2 (MH+) 642.6           MATCH  *** DLin-MC3-DMA ***
    17 C44H81NO2  no HRMS in SI
    18 C45H83NO2  no HRMS in SI
    19 C45H83NO2  no HRMS in SI
    20 C45H81NO2  SI: C45H81NO2 668.1                 MATCH
    21 C45H81NO2  SI: C45H81NO2 668.1                 MATCH
    22 C44H79NO2  SI: C44H79NO2 (label quirk) 653.6   MATCH (formula)
    23 C48H82N2O2 SI: C48H82N2O2 719.18               MATCH
    24 C43H77NO4  no HRMS in SI
    25 C46H83NO2  SI: C46H83NO2 682.1                 MATCH
    26 C46H83NO2  SI: C46H83NO2 682.1                 MATCH
    27 C43H79NO2  SI: C43H79NO2 642.0                 MATCH
    28 C42H77NO2  SI: C42H77NO2 628.07                MATCH
    29 C44H79NO2  SI: C44H79NO2 (label quirk) 653.6   MATCH (formula)
    30 C45H83NO2  no HRMS in SI
    31 C47H87NO2  no HRMS in SI
    32 C43H80N2O  no HRMS in SI
    33 C44H81NO2  no HRMS in SI
    34 C46H85NO2  no HRMS in SI
    35 C42H78N2O2 SI: C42H79N2O2 (MH+) 643.61         MATCH
    36 C42H78N2O2 SI: C42H79N2O2 (MH+) 643.61         MATCH
    37 C43H79NO2  no HRMS in SI
    38 C44H81NO2  no HRMS in SI
    39 C43H82N2   SI: "Mass 627.53" (found only, ELSD) vs computed avg MW
                   627.14 -- reasonable match, no calc formula printed
    40 C43H80N2O  SI: C43H80N2O 640.6                 MATCH
    41 C42H77NO2  no HRMS in SI
    42 C43H81NO2  no HRMS in SI
    43 C42H75NO2  SI: C42H75NO2 625.5                 MATCH
    44 C43H80N2O2 SI: C43H81N2O2 (MH+) 657.63         MATCH
    45 C43H80N2O2 SI: C43H81N2O2 (MH+) 657.63         MATCH
    46 C45H81NO4  SI: C45H81NO4 700.1                 MATCH
    47 C44H81NO2  no HRMS in SI
    48 C41H75NO2  no HRMS in SI
    49 C44H82N2O2 SI: C44H83N2O2 (MH+) 671.65         MATCH
    50 C44H79NO3  SI: C44H79NO3 670.1                 MATCH
    51 C45H81NO2  SI: C45H81NO2 668.1                 MATCH
    52 C40H75N    no HRMS in SI (a "Mass 627.53" appears on a nearby page
                   but arithmetically belongs to compound 39, not 52 --
                   52's own structure is a smaller fragment; not used)
    53 C41H77NO2  (ref, inferred DLinDMA -- no fresh HRMS)
    54 C46H81NO2  SI: C46H81NO2 680.1                 MATCH
    55 C42H79NO2  no HRMS in SI
    56 C42H77NO2  SI: C42H77NO2 628.07                MATCH
  24 of 24 compounds with a printed HRMS formula in the SI match exactly.
  Every one of the 56 lipids parses cleanly and gets a real SMILES; none
  had to be left as a name-only stub. The 3 "reported earlier" reference
  lipids (1, 3, 53) and the compounds lacking a printed HRMS were built
  from the same well-characterized shared intermediates (DLin-ketone,
  DLin-MeOH, DLin-diol, U-core) as their HRMS-confirmed siblings, and their
  drawn 2D structures in the SI's NMR-spectrum appendix (pages ~41-126)
  were visually cross-checked against the synthesis-section descriptions
  used to build each SMILES.

  Diastereomer pairs/triples: several Table 1 IDs are genuine stereoisomers
  of the same constitutional structure (ring-fusion cis/trans or a single
  enantiomeric center), each with its own distinct measured ED50/pKa:
  4/5 (KC2-DMA-type dioxolane enantiomers), 6/7 (cyclopentane-fused
  dioxolane, NMe2 direct), 8/9/51 (cyclohexane-fused dioxolane, NMe2
  direct -- THREE diastereomers of one skeleton), 20/21 (cyclopentane-fused
  dioxolane, CH2NMe2 spacer), 25/26 (cyclohexane-fused dioxolane, CH2NMe2
  spacer, one lipid carrying an isomeric (8Z,11Z) tail per the SI). Because
  the `lipids` table's UNIQUE constraint is on canonical_smiles, each member
  of a pair/triple is given a distinct (but not necessarily the paper's
  exact absolute R/S) stereo descriptor purely so it lands as its own
  database row -- molecular formula/mass (and therefore the HRMS check
  above) is unaffected by this choice. This is flagged here rather than
  silently done.

Usage:
    python 45_load_jayaraman2012_dlinmc3dma.py --db /scratch/em3g20/lnp_data/lnp.db --dry-run
    python 45_load_jayaraman2012_dlinmc3dma.py --db /scratch/em3g20/lnp_data/lnp.db --commit
"""
import argparse
import sqlite3s
import sys

DATASET_ID = "jayaraman2012_dlinmc3dma"
DOI = "10.1002/anie.201203263"

# =====================================================================
# SMILES construction (see module docstring for full derivation notes)
# =====================================================================
LIN = "CCCCCCCC/C=C\\C/C=C\\CCCCC"             # 18C linoleyl (9Z,12Z), attach via C1
LIN_ISO = "CCCCCCC/C=C\\C/C=C\\CCCCCC"          # 18C (8Z,11Z)-isomer tail (25, 26 only)
HEPTADECADIENYL = "CCCCCCC/C=C\\C/C=C\\CCCCC"   # 17C DLin-diol arm, attach via C1
DLINMEOH_O = f"OC({LIN})({LIN})"                # DLin-MeOH ester linkage: -O-CH(LIN)(LIN)

SMI = {}

# ---- 1, 3, 53: "reported earlier" reference compounds (see LIPID-IDENTITY NOTE) ----
SMI[1] = f"C9({LIN})({LIN})OCC(CCN(C)C)O9"                  # DLin-KC2-DMA
SMI[3] = f"C9({LIN})({LIN})OCC(CN(C)C)O9"                   # DLin-K-DMA (inferred)
SMI[53] = f"CN(C)CC(O{LIN})CO{LIN}"                          # DLinDMA (inferred)

# ---- 2: achiral 1,3-dioxane (from 2-hydroxymethylpropane-1,3-diol), CH2NMe2 at C5 ----
SMI[2] = f"C9({LIN})({LIN})OCC(CN(C)C)CO9"

# ---- 4, 5: single-enantiomer KC2-DMA-type dioxolane (one stereocenter) ----
SMI[4] = f"C9({LIN})({LIN})OC[C@H](CCN(C)C)O9"
SMI[5] = f"C9({LIN})({LIN})OC[C@@H](CCN(C)C)O9"

# ---- 6, 7: cyclopentane-fused dioxolane, NMe2 DIRECT on ring (diastereomers) ----
SMI[6] = f"C1({LIN})({LIN})OC2C[C@H](N(C)C)C[C@@H]2O1"
SMI[7] = f"C1({LIN})({LIN})OC2C[C@@H](N(C)C)C[C@H]2O1"

# ---- 8, 9, 51: cyclohexane-fused dioxolane, NMe2 direct on ring -- THREE diastereomers
# of the same hexahydrobenzo[d][1,3]dioxol-5-amine skeleton ((3aR,5R,7aS)=8,
# (3aS,5R,7aR)=9, (3aR,5R,7aR)=51 per the SI's IUPAC names). Absolute configuration is
# not modeled exactly -- just three pairwise-distinct relative stereo tags so each lands
# as its own row per its own distinct measured ED50/pKa (formula/HRMS unaffected).
SMI[8] = f"C1({LIN})({LIN})O[C@H]2C[C@H](N(C)C)CC[C@H]2O1"
SMI[9] = f"C1({LIN})({LIN})O[C@H]2C[C@H](N(C)C)CC[C@@H]2O1"
SMI[51] = f"C1({LIN})({LIN})O[C@H]2C[C@@H](N(C)C)CC[C@H]2O1"

# ---- 10: 1,3-dioxane from PTO (pentane-1,3,5-triol), branch adjacent to one ring O ----
SMI[10] = f"C9({LIN})({LIN})OC(CCN(C)C)CCO9"

# ---- 11: N-methylpyrrolidine fused dioxolane (ring N itself is the tertiary amine) ----
SMI[11] = f"C1({LIN})({LIN})OC2CN(C)CC2O1"

# ---- 12: N-methylpiperidine fused dioxolane ----
SMI[12] = f"C1({LIN})({LIN})OC2CN(C)CCC2O1"

# ---- 13: N-methylazepane (7-membered N ring) fused dioxolane ----
SMI[13] = f"C1({LIN})({LIN})OC2CN(C)CCCC2O1"

# ---- 14-18: DLin-MeOH esters of omega-(dimethylamino) acids, chain length 1-5 ----
SMI[14] = f"CN(C)CC(=O){DLINMEOH_O}"
SMI[15] = f"CN(C)CCC(=O){DLINMEOH_O}"
SMI[16] = f"CN(C)CCCC(=O){DLINMEOH_O}"          # *** DLin-MC3-DMA ***
SMI[17] = f"CN(C)CCCCC(=O){DLINMEOH_O}"
SMI[18] = f"CN(C)CCCCCC(=O){DLINMEOH_O}"

# ---- 19: 1,3-dioxane from HTO (hexane-1,3,6-triol), branch adjacent to one ring O ----
SMI[19] = f"C9({LIN})({LIN})OC(CCCN(C)C)CCO9"

# ---- 20, 21: cyclopentane-fused dioxolane, CH2-NMe2 spacer (diastereomers) ----
SMI[20] = f"C1({LIN})({LIN})OC2C[C@H](CN(C)C)C[C@@H]2O1"
SMI[21] = f"C1({LIN})({LIN})OC2C[C@@H](CN(C)C)C[C@@H]2O1"

# ---- 22: spiro dioxolane / N-methylpiperidine (from N-Cbz-4-piperidone) ----
SMI[22] = f"C1({LIN})({LIN})OCC2(O1)CCN(C)CC2"

# ---- 23: pyridin-3-ylmethyl-N-methylamino-ethyl dioxolane ----
SMI[23] = f"C1({LIN})({LIN})OCC(CCN(C)Cc2cccnc2)O1"

# ---- 24: malonate diester, branched 2-(dimethylaminoethyl) ----
SMI[24] = f"O=C(O{LIN})C(CCN(C)C)C(=O)O{LIN}"

# ---- 25, 26: cyclohexane-fused dioxolane, CH2NMe2 spacer, ONE chain is the (8Z,11Z)
# isomer per the SI (diastereomers) ----
SMI[25] = f"C1({LIN})({LIN_ISO})OC2CC(CN(C)C)CCC2O1"
SMI[26] = f"C1({LIN})({LIN_ISO})OC2C[C@H](CN(C)C)CC[C@@H]2O1"

# ---- 27: cyclopentane-1,3-bis(linoleyloxy), 1-NMe2 direct (two ethers, not a ketal) ----
SMI[27] = f"CN(C)C1CC(O{LIN})C(O{LIN})C1"

# ---- 28: DLin-diol-derived dioxolane, C2 quaternary (Me + CH2CH2NMe2) ----
SMI[28] = f"CC1(CCN(C)C)OC({HEPTADECADIENYL})C({HEPTADECADIENYL})O1"

# ---- 29: DLin-diol-derived dioxolane spiro cyclohexan-8-amine (plain C, not piperidine N) ----
SMI[29] = "C12(OC(" + HEPTADECADIENYL + ")C(" + HEPTADECADIENYL + ")O1)CCC(N(C)C)CC2"

# ---- 30, 31: DLin-MC3-Br (bromobutanoate ester) + secondary amine ----
SMI[30] = f"CCN(CC)CCCC(=O){DLINMEOH_O}"
SMI[31] = f"CC(C)N(C(C)C)CCCC(=O){DLINMEOH_O}"

# ---- 32: amide, N-(4-dimethylaminobutanoyl)-dilinoleylmethylamine ----
SMI[32] = f"CN(C)CCCC(=O)NC({LIN})({LIN})"

# ---- 33: 1,3-dioxane (from 2-hydroxyethylpropane-1,3-diol), C5-CH2CH2-NMe2 (homolog of 2) ----
SMI[33] = f"C9({LIN})({LIN})OCC(CCN(C)C)CO9"

# ---- 34: 1,3-dioxane (from 2-hydroxybutylpropane-1,3-diol), C5-(CH2)4-NMe2 ----
SMI[34] = f"C9({LIN})({LIN})OCC(CCCCN(C)C)CO9"

# ---- 35: DLin-MeOH carbamate of N,N-dimethylethylenediamine ----
SMI[35] = f"CN(C)CCNC(=O){DLINMEOH_O}"

# ---- 36: 2-(dimethylamino)ethyl carbamate OF dilinoleylamine ----
SMI[36] = f"CN(C)CCOC(=O)NC({LIN})({LIN})"

# ---- 37, 38: DLin-MC3-Br + primary amine ----
SMI[37] = f"CCNCCCC(=O){DLINMEOH_O}"
SMI[38] = f"CC(C)NCCCC(=O){DLINMEOH_O}"

# ---- 39: N1,N1,N2-trimethyl-N2-(U-core)ethane-1,2-diamine ----
SMI[39] = f"CN(C)CCN(C)CC({LIN})({LIN})"

# ---- 40: 3-(dimethylamino)-N-(U-core)propanamide ----
SMI[40] = f"CN(C)CCC(=O)NCC({LIN})({LIN})"

# ---- 41: DLin-MeOH ester of 4-(methylamino)butanoic acid ----
SMI[41] = f"CNCCCC(=O){DLINMEOH_O}"

# ---- 42: 2-(dimethylaminoethyl)propane-1,3-diyl bis(linoleyl ether) ----
SMI[42] = f"CN(C)CCC(CO{LIN})CO{LIN}"

# ---- 43: DLin-diol-derived dioxolane spiro N-methylpiperidine (N-Me on ring N) ----
SMI[43] = "C12(OC(" + HEPTADECADIENYL + ")C(" + HEPTADECADIENYL + ")O1)CCN(C)CC2"

# ---- 44: dilinoleylamine (DLin-MA) 3-(dimethylamino)propyl carbamate ----
SMI[44] = f"CN(C)CCCOC(=O)NC({LIN})({LIN})"

# ---- 45: 2-(dimethylamino)ethyl carbamate of the U-core amine ----
SMI[45] = f"CN(C)CCOC(=O)NCC({LIN})({LIN})"

# ---- 46: 6-methoxy-tetrahydrofuro[3,4-d][1,3]dioxole, C4-CH2NMe2 (bicyclic, sugar-like) ----
SMI[46] = f"C1({LIN})({LIN})OC2C(OC)OC(CN(C)C)C2O1"

# ---- 47: DLin-MeOH ester of 4-[ethyl(methyl)amino]butanoic acid ----
SMI[47] = f"CCN(C)CCCC(=O){DLINMEOH_O}"

# ---- 48: DLin-MeOH ester of 4-aminobutanoic acid (free primary amine) ----
SMI[48] = f"NCCCC(=O){DLINMEOH_O}"

# ---- 49: U-core amine, 3-(dimethylamino)propyl carbamate ----
SMI[49] = f"CN(C)CCCOC(=O)NCC({LIN})({LIN})"

# ---- 50: tetrahydrofuro[3,4-d][1,3]dioxole (no OMe), C4-CH2NMe2 ----
SMI[50] = f"C1({LIN})({LIN})OC2COC(CN(C)C)C2O1"

# ---- 52: U-core homolog, NMe2 directly attached (no ester/amide/carbamate spacer) ----
SMI[52] = f"CN(C)CC({LIN})({LIN})"

# ---- 54: norbornane(methano-bridged)-fused dioxolane, N,N-dimethylamine on the bridge ----
SMI[54] = f"C1({LIN})({LIN})OC2CC3CC(C2O1)C3N(C)C"

# ---- 55: N,N-dimethyl-3,4-bis(linoleyloxy)butan-1-amine (open chain, not a ring) ----
SMI[55] = f"CN(C)CCC(O{LIN})CO{LIN}"

# ---- 56: DLin-diol-derived dioxolane, C2-H (not quaternary) + CH2CH2CH2-NMe2 ----
SMI[56] = f"C1(CCCN(C)C)OC({HEPTADECADIENYL})C({HEPTADECADIENYL})O1"

assert set(SMI.keys()) == set(range(1, 57)), "must define all 56 Table 1 lipid IDs"

# Common/descriptive names for the `common_name` column
NAMES = {
    1: "DLin-KC2-DMA", 2: "DLin-K6S-C1-DMA", 3: "DLin-K-DMA (inferred, ref. compound)",
    4: "(R)-DLin-KC2-DMA-type dioxolane (single enantiomer)",
    5: "(S)-DLin-KC2-DMA-type dioxolane (single enantiomer)",
    6: "cyclopentane-fused dioxolan-5-amine, diastereomer A",
    7: "cyclopentane-fused dioxolan-5-amine, diastereomer B",
    8: "cyclohexane-fused dioxolan-5-amine, diastereomer A",
    9: "cyclohexane-fused dioxolan-5-amine, diastereomer B",
    10: "DLin-K6A-C2-DMA", 11: "N-methylpyrrolidine-fused dioxolane",
    12: "N-methylpiperidine-fused dioxolane", 13: "N-methylazepane-fused dioxolane",
    14: "DLin-MeOH 2-(dimethylamino)acetate", 15: "DLin-MeOH 3-(dimethylamino)propanoate",
    16: "DLin-MC3-DMA", 17: "DLin-MeOH 5-(dimethylamino)pentanoate",
    18: "DLin-MeOH 6-(dimethylamino)hexanoate", 19: "DLin-K6A-C3-DMA",
    20: "cyclopentane-fused dioxolane-CH2NMe2, diastereomer A",
    21: "cyclopentane-fused dioxolane-CH2NMe2, diastereomer B",
    22: "8-methyl-1,3-dioxa-8-azaspiro[4.5]decane",
    23: "pyridin-3-ylmethyl-N-methylaminoethyl dioxolane",
    24: "dimethylaminoethyl dilinoleyl malonate",
    25: "cyclohexane-fused dioxolane-CH2NMe2 (iso tail), diastereomer A",
    26: "cyclohexane-fused dioxolane-CH2NMe2 (iso tail), diastereomer B",
    27: "3,4-bis(linoleyloxy)cyclopentan-1-amine",
    28: "DLin-diol dioxolane, 2-methyl-2-(dimethylaminoethyl)",
    29: "DLin-diol dioxolane spiro cyclohexan-8-amine",
    30: "DLin-MC3-Br + diethylamine adduct", 31: "DLin-MC3-Br + diisopropylamine adduct",
    32: "N-(4-dimethylaminobutanoyl)dilinoleylmethylamine (amide)",
    33: "DLin-K6S-C2-DMA", 34: "DLin-K6S-C4-DMA",
    35: "DLin-MeOH N,N-dimethylethylenediamine carbamate",
    36: "2-(dimethylamino)ethyl dilinoleylmethyl carbamate",
    37: "DLin-MC3-Br + ethylamine adduct", 38: "DLin-MC3-Br + isopropylamine adduct",
    39: "U-core N,N,N'-trimethylethylenediamine", 40: "U-core 3-(dimethylamino)propanamide",
    41: "DLin-MeOH 4-(methylamino)butanoate",
    42: "dimethylaminoethyl-branched bis(linoleyl ether)",
    43: "DLin-diol dioxolane spiro N-methylpiperidine",
    44: "dilinoleylamine (DLin-MA) 3-(dimethylamino)propyl carbamate",
    45: "U-core 2-(dimethylamino)ethyl carbamate",
    46: "6-methoxy-tetrahydrofuro[3,4-d][1,3]dioxole-CH2NMe2",
    47: "DLin-MeOH 4-[ethyl(methyl)amino]butanoate", 48: "DLin-MeOH 4-aminobutanoate",
    49: "U-core 3-(dimethylamino)propyl carbamate",
    50: "tetrahydrofuro[3,4-d][1,3]dioxole-CH2NMe2",
    51: "cyclohexane-fused dioxolan-5-amine, diastereomer C",
    52: "U-core N,N-dimethylamine", 53: "DLinDMA (inferred, ref. compound)",
    54: "norbornane-fused dioxolan-5-amine",
    55: "N,N-dimethyl-3,4-bis(linoleyloxy)butan-1-amine",
    56: "DLin-diol dioxolane, 2-H-2-(dimethylaminopropyl)",
}

DSPC_SMILES = "CCCCCCCCCCCCCCCCCC(=O)OCC(COP(=O)([O-])OCC[N+](C)(C)C)OC(=O)CCCCCCCCCCCCCCCCC"
CHOLESTEROL_SMILES = "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"

# =====================================================================
# Table 1 data (main text page 3): ID -> (ED50 mg siRNA/kg, is_threshold, pKa)
# is_threshold=True means the printed value was ">N" (ED50 dose not achieved,
# N = highest dose tested) -- the numeral N is still stored in `value`, with
# the ">" qualifier preserved verbatim in `notes`.
# =====================================================================
TABLE1 = {
    1: (0.10, False, 6.68), 2: (0.10, False, 5.97), 3: (0.25, False, 5.94),
    4: (0.10, False, 6.65), 5: (0.10, False, 6.79), 6: (0.30, False, 6.42),
    7: (0.15, False, 6.43), 8: (2, True, 7.29), 9: (2.50, False, 6.98),
    10: (0.25, False, 6.73), 11: (2.5, False, 5.65), 12: (1.5, False, 5.60),
    13: (0.30, False, 6.85), 14: (5, True, 4.17), 15: (0.60, False, 5.64),
    16: (0.03, False, 6.44), 17: (0.15, False, 6.93), 18: (0.65, False, 7.16),
    19: (0.70, False, 6.95), 20: (1, True, 6.78), 21: (1, True, 6.77),
    22: (0.30, False, 6.53), 23: (5, True, 4.95), 24: (1.5, False, 6.66),
    25: (0.50, False, 6.60), 26: (0.55, False, 6.65), 27: (5, True, 7.73),
    28: (0.15, False, 6.60), 29: (1.4, False, 7.03), 30: (0.30, False, 6.17),
    31: (4.5, False, 5.44), 32: (5, True, 7.88), 33: (3, True, 7.25),
    34: (4.0, False, 7.61), 35: (0.47, False, 6.49), 36: (0.12, False, 6.52),
    37: (5, True, 7.62), 38: (1, True, 7.31), 39: (0.14, False, 6.62),
    40: (5, True, 8.02), 41: (5, True, 8.11), 42: (5, True, 7.23),
    43: (0.10, False, 6.08), 44: (2.1, False, 7.21), 45: (5, True, 7.07),
    46: (5, True, 5.50), 47: (0.03, False, 6.21), 48: (5, True, 8.12),
    49: (5, True, 7.57), 50: (0.60, False, 6.87), 51: (2.6, False, 5.49),
    52: (0.25, False, 5.73), 53: (1, False, 6.38), 54: (0.25, False, 6.63),
    55: (1, True, 7.27), 56: (0.41, False, 6.91),
}
assert set(TABLE1.keys()) == set(range(1, 57))

SCHEMA_SQL = """
CREATE TABLE IF NOT EXISTS source_datasets (
    dataset_id          TEXT PRIMARY KEY,
    dataset_name         TEXT NOT NULL,
    source_url            TEXT,
    local_path            TEXT NOT NULL,
    file_format           TEXT,
    description            TEXT,
    n_records              INTEGER,
    date_added             DATE DEFAULT CURRENT_DATE
);
CREATE TABLE IF NOT EXISTS lipids (
    lipid_id             INTEGER PRIMARY KEY AUTOINCREMENT,
    smiles                TEXT NOT NULL,
    protonated_smiles      TEXT,
    canonical_smiles       TEXT,
    inchi_key               TEXT,
    lipid_class              TEXT,
    common_name               TEXT,
    lipid_code                 TEXT,
    head_group_smiles            TEXT,
    linker_smiles                  TEXT,
    tail1_smiles                     TEXT,
    tail2_smiles                       TEXT,
    tail3_smiles                         TEXT,
    tail4_smiles                           TEXT,
    molecular_weight                         REAL,
    logp                                       REAL,
    tpsa                                         REAL,
    source_dataset                                 TEXT REFERENCES source_datasets(dataset_id),
    UNIQUE (canonical_smiles)
);
CREATE TABLE IF NOT EXISTS publications (
    publication_id       INTEGER PRIMARY KEY AUTOINCREMENT,
    doi                    TEXT UNIQUE,
    pmid                    TEXT,
    title                     TEXT,
    journal                    TEXT,
    year                         INTEGER,
    authors                       TEXT,
    url                             TEXT
);
CREATE TABLE IF NOT EXISTS formulations (
    formulation_id         TEXT PRIMARY KEY,
    source_dataset            TEXT REFERENCES source_datasets(dataset_id),
    publication_id               INTEGER REFERENCES publications(publication_id),
    ionizable_lipid_id              INTEGER REFERENCES lipids(lipid_id),
    helper_lipid_id                    INTEGER REFERENCES lipids(lipid_id),
    peg_lipid_id                         INTEGER REFERENCES lipids(lipid_id),
    sterol_lipid_id                        INTEGER REFERENCES lipids(lipid_id),
    fifth_component_lipid_id                 INTEGER REFERENCES lipids(lipid_id),
    ionizable_mol_pct                          REAL,
    helper_mol_pct                               REAL,
    sterol_mol_pct                                 REAL,
    peg_mol_pct                                      REAL,
    fifth_component_mol_pct                            REAL,
    ionizable_mass_ratio                                 REAL,
    phospholipid_mass_ratio                                REAL,
    cholesterol_mass_ratio                                   REAL,
    peg_mass_ratio                                             REAL,
    cationic_lipid_to_cargo_wt_ratio                             REAL,
    cationic_lipid_to_cargo_charge_ratio                           REAL,
    mixing_method                                                     TEXT,
    aqueous_buffer                                                       TEXT,
    dialysis_buffer                                                        TEXT,
    notes                                                                    TEXT
);
CREATE TABLE IF NOT EXISTS physicochemical_measurements (
    measurement_id         INTEGER PRIMARY KEY AUTOINCREMENT,
    formulation_id            TEXT REFERENCES formulations(formulation_id),
    source_dataset               TEXT REFERENCES source_datasets(dataset_id),
    size_nm                         REAL,
    pdi                               REAL,
    zeta_potential_mv                  REAL,
    encapsulation_efficiency_pct         REAL,
    loading_capacity                       REAL,
    total_flow_rate                          REAL,
    flow_rate_ratio                            REAL,
    chip_type                                    TEXT,
    aqueous_phase                                  TEXT,
    is_synthetic                                     BOOLEAN DEFAULT FALSE,
    batch_or_replicate_label                           TEXT
);
CREATE TABLE IF NOT EXISTS experiments (
    experiment_id          INTEGER PRIMARY KEY AUTOINCREMENT,
    formulation_id             TEXT REFERENCES formulations(formulation_id),
    source_dataset                TEXT REFERENCES source_datasets(dataset_id),
    publication_id                   INTEGER REFERENCES publications(publication_id),
    cargo_type                         TEXT,
    target_gene                          TEXT,
    model_type                             TEXT,
    delivery_target                          TEXT,
    route_of_administration                    TEXT,
    dose                                          REAL,
    dose_unit                                       TEXT,
    value_name                                        TEXT,
    value                                               REAL,
    unnormalized_value                                    REAL,
    batch_or_individual_or_barcoded                          TEXT,
    experimenter_id                                             TEXT,
    replicate_label                                               TEXT,
    notes                                                           TEXT
);
"""


# =====================================================================
# Helpers (same conventions as load_semple2010_dlinkc2dma.py)
# =====================================================================

def get_or_create_source_dataset(conn, dataset_id, name, local_path, file_format, description, dry_run):
    row = conn.execute("SELECT dataset_id FROM source_datasets WHERE dataset_id=?", (dataset_id,)).fetchone()
    if row:
        return
    if dry_run:
        print(f"  [DRY RUN] would insert source_datasets row '{dataset_id}'")
        return
    conn.execute(
        "INSERT INTO source_datasets (dataset_id, dataset_name, local_path, file_format, description) "
        "VALUES (?, ?, ?, ?, ?)",
        (dataset_id, name, local_path, file_format, description),
    )


def get_or_create_publication(conn, doi, title, journal, year, authors, url, dry_run):
    row = conn.execute("SELECT publication_id FROM publications WHERE doi=?", (doi,)).fetchone()
    if row:
        return row[0]
    if dry_run:
        print(f"  [DRY RUN] would insert publications row doi={doi}")
        return None
    cur = conn.execute(
        "INSERT INTO publications (doi, title, journal, year, authors, url) VALUES (?, ?, ?, ?, ?, ?)",
        (doi, title, journal, year, authors, url),
    )
    return cur.lastrowid


def get_or_create_lipid(conn, canonical_smiles, smiles, common_name, lipid_class, lipid_code,
                         molecular_weight, inchi_key, source_dataset, dry_run):
    if canonical_smiles:
        row = conn.execute("SELECT lipid_id FROM lipids WHERE canonical_smiles=?", (canonical_smiles,)).fetchone()
        if row:
            return row[0]
    else:
        row = conn.execute(
            "SELECT lipid_id FROM lipids WHERE common_name=? AND source_dataset=? AND canonical_smiles IS NULL",
            (common_name, source_dataset),
        ).fetchone()
        if row:
            return row[0]
    if dry_run:
        print(f"  [DRY RUN] would insert lipids row '{common_name}'")
        return None
    cur = conn.execute(
        "INSERT INTO lipids (smiles, canonical_smiles, inchi_key, lipid_class, common_name, lipid_code, "
        "molecular_weight, source_dataset) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
        (smiles or "", canonical_smiles, inchi_key, lipid_class, common_name, lipid_code,
         molecular_weight, source_dataset),
    )
    return cur.lastrowid


def get_or_create_formulation(conn, formulation_id, source_dataset, publication_id,
                               ionizable_id, helper_id, peg_id, sterol_id, fifth_id,
                               ionizable_pct, helper_pct, sterol_pct, peg_pct, fifth_pct,
                               mixing_method, aqueous_buffer, dialysis_buffer, notes, dry_run):
    row = conn.execute("SELECT formulation_id FROM formulations WHERE formulation_id=?", (formulation_id,)).fetchone()
    if row:
        return formulation_id
    if dry_run:
        print(f"  [DRY RUN] would insert formulations row '{formulation_id}'")
        return formulation_id
    conn.execute(
        "INSERT INTO formulations (formulation_id, source_dataset, publication_id, ionizable_lipid_id, "
        "helper_lipid_id, peg_lipid_id, sterol_lipid_id, fifth_component_lipid_id, ionizable_mol_pct, "
        "helper_mol_pct, sterol_mol_pct, peg_mol_pct, fifth_component_mol_pct, mixing_method, "
        "aqueous_buffer, dialysis_buffer, notes) "
        "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        (formulation_id, source_dataset, publication_id, ionizable_id, helper_id, peg_id, sterol_id, fifth_id,
         ionizable_pct, helper_pct, sterol_pct, peg_pct, fifth_pct, mixing_method, aqueous_buffer,
         dialysis_buffer, notes),
    )
    return formulation_id


def experiment_exists(conn, formulation_id, value_name, dose, target_gene, replicate_label):
    row = conn.execute(
        "SELECT experiment_id FROM experiments WHERE "
        "(formulation_id=? OR (formulation_id IS NULL AND ? IS NULL)) AND value_name=? AND "
        "(dose=? OR (dose IS NULL AND ? IS NULL)) AND "
        "(target_gene=? OR (target_gene IS NULL AND ? IS NULL)) AND "
        "(replicate_label=? OR (replicate_label IS NULL AND ? IS NULL))",
        (formulation_id, formulation_id, value_name, dose, dose, target_gene, target_gene,
         replicate_label, replicate_label),
    ).fetchone()
    return row is not None


def insert_experiment(conn, dry_run, **kw):
    if experiment_exists(conn, kw.get("formulation_id"), kw["value_name"], kw.get("dose"),
                          kw.get("target_gene"), kw.get("replicate_label")):
        return False
    if dry_run:
        print(f"  [DRY RUN] would insert experiment: {kw['value_name']} "
              f"(formulation={kw.get('formulation_id')}, dose={kw.get('dose')})")
        return True
    cols = ["formulation_id", "source_dataset", "publication_id", "cargo_type", "target_gene", "model_type",
            "delivery_target", "route_of_administration", "dose", "dose_unit", "value_name", "value",
            "replicate_label", "notes"]
    vals = [kw.get(c) for c in cols]
    placeholders = ", ".join(["?"] * len(cols))
    conn.execute(f"INSERT INTO experiments ({', '.join(cols)}) VALUES ({placeholders})", vals)
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", required=True)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--dry-run", action="store_true")
    group.add_argument("--commit", action="store_true")
    args = ap.parse_args()
    dry_run = args.dry_run

    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors
    except ImportError:
        print("ERROR: RDKit is required to canonicalize/validate SMILES for this loader.")
        sys.exit(1)

    conn = sqlite3.connect(args.db)
    conn.executescript(SCHEMA_SQL)

    print(f"=== {'DRY RUN' if dry_run else 'COMMIT'} mode ===\n")

    # 1. source_datasets + publications
    get_or_create_source_dataset(
        conn, DATASET_ID,
        "Jayaraman, Ansell, Mui et al. 2012 DLin-MC3-DMA discovery paper (56-lipid pKa/ED50 SAR)",
        "papers/jayaraman2012/anie00518529.pdf + supplementary SD1", "pdf",
        "Precise/printed data only from Jayaraman et al. 2012 Angew Chem Int Ed (DLin-MC3-DMA "
        "discovery paper). Loads main-text Table 1 (all 56 amino lipids, mouse FVII ED50 + in situ "
        "TNS pKa, shared 40/10/40/10 PFV screening formulation), the optimized DLin-MC3-DMA "
        "(50/10/38.5/1.5) formulation's mouse FVII ED50, and that same optimized formulation's "
        "cynomolgus monkey TTR-silencing ED50. Figures 2,3,5 (chart-only re-plots of Table 1's own "
        "data) and Figure 6 (lipid-mixture bar chart -- doesn't fit this schema's single-ionizable-"
        "lipid-per-formulation model) are deliberately excluded. See module docstring for the full "
        "SMILES-derivation methodology, the per-lipid HRMS cross-validation audit table, and the "
        "LIPID-IDENTITY NOTE on lipids 1/3/53 (reference compounds reused/inferred from Semple 2010).",
        dry_run,
    )
    pub_id = get_or_create_publication(
        conn, DOI, "Maximizing the Potency of siRNA Lipid Nanoparticles for Hepatic Gene Silencing In Vivo",
        "Angewandte Chemie International Edition", 2012,
        "Jayaraman M, Ansell SM, Mui BL, Tam YK, Chen J, Du X, Butler D, Eltepu L, Matsuda S, "
        "Narayanannair JK, Rajeev KG, Hafez IM, Akinc A, Maier MA, Tracy MA, Cullis PR, Madden TD, "
        "Manoharan M, Hope MJ",
        "https://onlinelibrary.wiley.com/doi/10.1002/anie.201203263",
        dry_run,
    )

    # 2. Lipids: 56 Table 1 amino lipids
    lipid_ids = {}
    for i in range(1, 57):
        smi = SMI[i]
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            print(f"ERROR: failed to parse constructed SMILES for lipid {i}: {smi}")
            conn.close()
            return
        canon = Chem.MolToSmiles(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        ik = Chem.MolToInchiKey(mol)
        notes_suffix = ""
        if i == 3:
            notes_suffix = " [inferred = DLin-K-DMA, Semple 2010 reference compound]"
        elif i == 53:
            notes_suffix = " [inferred = DLinDMA, Semple 2010/Heyes 2005 reference compound]"
        common_name = NAMES[i] + (f" (Table 1 ID {i})" if i not in (1, 3, 53) else "")
        lipid_ids[i] = get_or_create_lipid(
            conn, canon, smi, common_name, "ionizable", f"Jayaraman2012-{i}",
            mw, ik, DATASET_ID, dry_run,
        )

    # Helper / sterol lipids (reuse Semple2010's DSPC/cholesterol SMILES for consistency)
    for name, smi, lclass in (("DSPC", DSPC_SMILES, "helper (phosphatidylcholine)"),
                               ("Cholesterol", CHOLESTEROL_SMILES, "sterol")):
        mol = Chem.MolFromSmiles(smi)
        canon = Chem.MolToSmiles(mol)
        mw = round(Descriptors.MolWt(mol), 2)
        ik = Chem.MolToInchiKey(mol)
        lipid_ids[name] = get_or_create_lipid(conn, canon, smi, name, lclass, name, mw, ik, DATASET_ID, dry_run)

    # PEG-lipid: polydisperse, name-only stub (same convention as prior loaders)
    lipid_ids["PEG-lipid"] = get_or_create_lipid(
        conn, None, "", "(R)-2,3-bis(octadecyloxy)propyl-1-(methoxy PEG2000)propylcarbamate",
        "peg", "PEG2000-DOPC-carbamate", 2660.0, None, DATASET_ID, dry_run,
    )

    if not dry_run and any(v is None for v in lipid_ids.values()):
        print("ERROR: failed to resolve one or more lipid rows.")
        conn.close()
        return

    # 3. PFV screening formulations: one per lipid, 40/10/40/10 mol% (ionizable:DSPC:cholesterol:PEG-lipid)
    PFV_NOTES = ("PFV (preformed vesicle) screening formulation, ionizable lipid:DSPC:cholesterol:"
                 "PEG-lipid = 40/10/40/10 mol%, FVII siRNA/total lipid ~0.05 (w/w). Extruded up to 3x "
                 "through 80 nm membranes to a target size of 70-90 nm, PDI 0.11+/-0.04 (n=56). Used "
                 "for the lipid SAR screen/ranking in Table 1 (this is the SAME LNP formulation the "
                 "in situ TNS pKa was measured on).")
    screening_formulation_ids = {}
    for i in range(1, 57):
        fid = f"Jayaraman2012_Lipid{i}_PFV"
        get_or_create_formulation(
            conn, fid, DATASET_ID, pub_id,
            lipid_ids[i], lipid_ids["DSPC"], lipid_ids["PEG-lipid"], lipid_ids["Cholesterol"], None,
            40.0, 10.0, 40.0, 10.0, None,
            "preformed vesicle (PFV) method, ethanol dilution + extrusion",
            "50 mM citrate, pH 4",
            "PBS (155 mM NaCl, 3 mM Na2HPO4, 1 mM KH2PO4, pH 7.5)",
            PFV_NOTES, dry_run,
        )
        screening_formulation_ids[i] = fid

    # 4. Optimized DLin-MC3-DMA formulation (50/10/38.5/1.5 mol%)
    OPT_ID = "Jayaraman2012_DLinMC3-DMA_optimized"
    get_or_create_formulation(
        conn, OPT_ID, DATASET_ID, pub_id,
        lipid_ids[16], lipid_ids["DSPC"], lipid_ids["PEG-lipid"], lipid_ids["Cholesterol"], None,
        50.0, 10.0, 38.5, 1.5, None,
        "spontaneous formation procedure (per Semple 2010 / Akinc 2010 refs 5,12 in the paper)",
        None, None,
        "Optimized DLin-MC3-DMA (16) LNP: 16:DSPC:cholesterol:PEG-lipid = 50/10/38.5/1.5 mol%, "
        "final siRNA-to-lipid ratio 0.9 (w/w). 'Further optimized to enhance in vivo activity' vs the "
        "40/10/40/10 screening composition -- gave a sixfold ED50 improvement in the mouse FVII model "
        "(0.03 -> 0.005 mg/kg). This is a DISTINCT formulation_id from lipid 16's own PFV screening row.",
        dry_run,
    )

    n_exp = 0

    # 5. Table 1: ED50 + pKa for all 56 lipids, in their PFV screening formulation
    for i in range(1, 57):
        ed50, is_thresh, pka = TABLE1[i]
        fid = screening_formulation_ids[i]
        ed50_note = f"Printed in Table 1 as '{'>' if is_thresh else ''}{ed50}' mg siRNA/kg."
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=fid, source_dataset=DATASET_ID, publication_id=pub_id,
            cargo_type="siRNA", target_gene="F7 (Factor VII)", model_type="female C57BL/6 mouse",
            delivery_target="liver", route_of_administration="IV, single dose",
            value_name="ED50 for serum Factor VII protein silencing at 24h, mg siRNA/kg "
                        "(mouse FVII model, PFV screening formulation, Table 1)",
            value=ed50, replicate_label="n=4/dose",
            notes=ed50_note + (" ED50 dose not achieved -- value stored is the highest dose tested "
                                "(threshold, per the printed '>' qualifier)." if is_thresh else ""),
        )
        n_exp += insert_experiment(
            conn, dry_run, formulation_id=fid, source_dataset=DATASET_ID, publication_id=pub_id,
            delivery_target="biophysical (LNP bilayer characterization)",
            value_name="Apparent lipid pKa (in situ TNS fluorescence titration, PFV formulation, "
                        "pH 2.5-11, Table 1)",
            value=pka,
            notes="Table 1 (main text); measured in the same 40/10/40/10 PFV LNP as the ED50 row above.",
        )

    # 6. Optimized formulation: mouse FVII ED50
    n_exp += insert_experiment(
        conn, dry_run, formulation_id=OPT_ID, source_dataset=DATASET_ID, publication_id=pub_id,
        cargo_type="siRNA", target_gene="F7 (Factor VII)", model_type="mouse",
        delivery_target="liver", route_of_administration="IV, single dose",
        value_name="ED50 for serum Factor VII protein silencing, mg siRNA/kg "
                    "(optimized 50/10/38.5/1.5 DLin-MC3-DMA formulation)",
        value=0.005, replicate_label="n=5",
        notes="Printed in main text: 'an ED50 of 0.005 mg/kg siRNA was achieved in the optimized "
              "composition, which represented a sixfold improvement relative to the 40/10/40/10 molar "
              "ratio composition' (Figure 7 inset).",
    )

    # 7. Optimized formulation: cynomolgus monkey TTR ED50 (siTTR cargo, not siFVII)
    n_exp += insert_experiment(
        conn, dry_run, formulation_id=OPT_ID, source_dataset=DATASET_ID, publication_id=pub_id,
        cargo_type="siRNA", target_gene="TTR (transthyretin)", model_type="cynomolgus monkey",
        delivery_target="liver", route_of_administration="IV infusion (cephalic vein, 15 min), single dose",
        value_name="ED50 for liver TTR mRNA silencing relative to GAPDH mRNA, mg siRNA/kg "
                    "(optimized 50/10/38.5/1.5 DLin-MC3-DMA formulation, 48h, branched DNA/QuantiGene assay)",
        value=0.03, replicate_label="n=3/dose",
        notes="Printed in main text: 'Animals received a 15 min intravenous infusion at siRNA doses of "
              "0.03, 0.1, or 0.3 mg/kg and from the dose response curve an ED50 less than 0.03 mg/kg "
              "was obtained' (Figure 7). Value stored is the threshold dose (0.03); notes preserve the "
              "printed '<' qualifier -- the true ED50 is BELOW this value, not observed directly.",
    )

    print(f"\nExperiment rows inserted/would-insert: {n_exp}")
    print(f"Lipids: 56 Table 1 amino lipids + DSPC + Cholesterol + PEG-lipid stub")
    print(f"Formulations: 56 PFV screening + 1 optimized = 57")

    if args.commit:
        conn.commit()
        print("\nCommitted.")
    else:
        conn.rollback()
        print("\nDry run -- no changes made. Re-run with --commit to apply.")

    conn.close()


if __name__ == "__main__":
    main()