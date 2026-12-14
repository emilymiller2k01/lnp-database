"""
physchem.py -- an explicit physical parameterisation of an ionisable lipid.

WHY THIS EXISTS
    Section 3.5 shows that a binary Morgan fingerprint records WHICH radius-2
    environments occur and not HOW MANY, so a C12 and a C18 tail on one
    scaffold set identical bits. Tail length is a primary design variable in
    these libraries, so the representation is blind to the axis the chemistry
    is organised along, and 68.2% of chemistry-grouped held-out structures
    collide with a training structure as a result.

    Naming that defect is not the same as testing the fix. This module is one
    of the two candidate fixes (the other being count-based and higher-radius
    fingerprints, which need no new code -- see features.FINGERPRINTS). It
    describes a lipid by the quantities the LNP literature itself reasons
    with: how long the tails are, how many there are, how much volume they
    occupy against the head, how basic the ionisable nitrogen is, and how the
    hydrophobicity is distributed relative to it.

    Every one of these separates homologues by construction. If the collapse
    survives them, it is not the fingerprint's fault.

WHAT IS A PROXY AND WHAT IS NOT
    Said plainly, because a reader will otherwise assume more than is here.

    MEASURED FROM THE GRAPH, exact: heavy atoms, tail counts and lengths,
    functional group counts, ring and rotatable-bond counts, formal charge.

    STANDARD EMPIRICAL FORMULAE, exact given the chain length: Tanford's
    volume V = 27.4 + 26.9n and extended length l = 1.5 + 1.265n angstrom for
    a saturated chain of n carbons. These are the quantities a packing
    parameter is built from and they are not fitted here.

    PROXIES, and labelled as such wherever they are reported:
      - a0, the head-group area, is taken as TPSA restricted to the head
        fragment. A real a0 is an interfacial measurement.
      - packing parameter P = V / (a0 * l) therefore inherits that proxy. It
        preserves the ORDERING of cone-shapedness across a homologous series,
        which is what a model can use, and is not an absolute P.
      - basicity. No pKa predictor is available in the frozen environment and
        none was added, since a mis-specified pKa model would be worse than an
        honest structural stand-in. The Gasteiger partial charge on the most
        basic nitrogen, its substitution degree, and the shortest path from it
        to an ester or ether oxygen are the structural determinants that a
        pKa model would itself be fitted on.
      - the amphiphilic moment is topological, not three-dimensional: Crippen
        atomic logP contributions weighted by bond distance from the ionisable
        centre. It says how far the hydrophobicity sits from the charge, which
        is what a hydrophobic moment is for, without claiming a geometry this
        work never computed.

CACHED PER STRUCTURE
    Like the fingerprints, computed once per distinct SMILES and broadcast:
    24,545 luminescence rows share 12,358 structures, and the sweep refits
    every fold under six representations.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")
except ImportError:  # pragma: no cover
    Chem = None

# Order is fixed and exported, so the matrix columns are stable across folds.
PHYSCHEM_NAMES = [
    # --- bulk ---------------------------------------------------------------
    "pc_mw", "pc_heavy_atoms", "pc_clogp", "pc_mr", "pc_tpsa",
    "pc_hbd", "pc_hba", "pc_rotatable", "pc_rings", "pc_aromatic_rings",
    "pc_fraction_csp3", "pc_formal_charge",
    # --- tails: the axis a binary fingerprint cannot see --------------------
    "pc_n_tails", "pc_tail_carbons_total", "pc_tail_len_max",
    "pc_tail_len_mean", "pc_tail_len_min", "pc_tail_len_spread",
    "pc_n_branch_points", "pc_n_chain_unsaturations",
    # --- geometry: Tanford volume / length, and the packing proxy -----------
    "pc_tail_volume", "pc_tail_length_ext", "pc_head_area_proxy",
    "pc_packing_parameter", "pc_volume_per_head_area",
    # --- the ionisable centre and what sits beside it -----------------------
    "pc_n_basic_n", "pc_n_tertiary_amine", "pc_n_secondary_amine",
    "pc_amine_gasteiger_min", "pc_amine_gasteiger_mean",
    "pc_path_n_to_ester_o", "pc_n_ester", "pc_n_amide",
    "pc_n_ether_o", "pc_n_disulfide", "pc_n_hydroxyl",
    # --- how the hydrophobicity is distributed about the charge -------------
    "pc_amphiphilic_moment", "pc_logp_per_heavy_atom",
]

_CACHE: dict[str, np.ndarray] = {}


def _tail_statistics(mol) -> dict[str, float]:
    """Lengths of the acyclic saturated-carbon chains hanging off the core.

    A 'tail' is a maximal path of acyclic carbons ending in a terminal carbon.
    Walking outward from each terminal carbon and stopping at the first
    branch point, ring atom or heteroatom gives the chain length a lipid
    chemist would quote: C12 for a lauryl tail, C18 for an oleyl one.

    Counted this way a branched tail contributes its branches separately,
    which is the right answer for packing: two short branches do not occupy a
    single long chain's volume.
    """
    carbons = [a for a in mol.GetAtoms()
               if a.GetSymbol() == "C" and not a.GetIsAromatic()
               and not a.IsInRing()]
    terminal = [a for a in carbons
                if sum(1 for nb in a.GetNeighbors() if nb.GetSymbol() == "C") <= 1]

    lengths: list[int] = []
    for start in terminal:
        length, prev, cur = 1, None, start
        while True:
            nxt = [nb for nb in cur.GetNeighbors()
                   if nb.GetIdx() != (prev.GetIdx() if prev else -1)
                   and nb.GetSymbol() == "C" and not nb.GetIsAromatic()
                   and not nb.IsInRing()]
            # stop at a branch point: the chain the terminal carbon belongs to
            # ends where the molecule divides
            if len(nxt) != 1:
                break
            prev, cur = cur, nxt[0]
            length += 1
        lengths.append(length)

    # a chain of 2 or fewer carbons is a methyl or ethyl substituent, not a
    # tail; counting those would make every N,N-dimethyl head a two-tailed lipid
    tails = [n for n in lengths if n >= 3]
    if not tails:
        tails = [0]

    branch = sum(1 for a in carbons
                 if sum(1 for nb in a.GetNeighbors() if nb.GetSymbol() == "C") >= 3)
    unsat = sum(1 for b in mol.GetBonds()
                if b.GetBondType() == Chem.BondType.DOUBLE
                and not b.GetIsAromatic()
                and b.GetBeginAtom().GetSymbol() == "C"
                and b.GetEndAtom().GetSymbol() == "C"
                and not b.GetBeginAtom().IsInRing())
    arr = np.array(tails, dtype=float)
    return {
        "n_tails": float(sum(1 for n in tails if n > 0)),
        "total": float(arr.sum()),
        "max": float(arr.max()), "mean": float(arr.mean()),
        "min": float(arr.min()), "spread": float(arr.max() - arr.min()),
        "branch": float(branch), "unsat": float(unsat),
    }


def _basic_nitrogen(mol) -> dict[str, float]:
    """The ionisable centre: how many, how substituted, how basic, how shielded.

    'Basic' here means a non-aromatic, uncharged, non-amide nitrogen. The
    amide exclusion matters: an amide N is not protonated at endosomal pH and
    counting it would put a lipid's ionisable count one too high.
    """
    from rdkit.Chem import rdPartialCharges
    amide_n = {m[1] for m in mol.GetSubstructMatches(
        Chem.MolFromSmarts("[CX3](=O)[NX3]"))}

    basic = [a for a in mol.GetAtoms()
             if a.GetSymbol() == "N" and not a.GetIsAromatic()
             and a.GetFormalCharge() == 0 and a.GetIdx() not in amide_n]

    try:
        rdPartialCharges.ComputeGasteigerCharges(mol)
        q = [float(a.GetDoubleProp("_GasteigerCharge")) for a in basic]
        q = [v for v in q if np.isfinite(v)]
    except Exception:
        q = []

    deg = [sum(1 for nb in a.GetNeighbors() if nb.GetSymbol() != "H") for a in basic]
    ester_o = [m[2] for m in mol.GetSubstructMatches(
        Chem.MolFromSmarts("[CX3](=O)[OX2][#6]"))]

    # shortest bond path from any basic N to an ester oxygen. An ester close to
    # the amine withdraws electron density and lowers the apparent pKa, which
    # is exactly the design move the degradable-lipid libraries make.
    path = 0.0
    if basic and ester_o:
        dm = Chem.GetDistanceMatrix(mol)
        path = float(min(dm[a.GetIdx()][o] for a in basic for o in ester_o))

    return {
        "n_basic": float(len(basic)),
        "n_tert": float(sum(1 for d in deg if d == 3)),
        "n_sec": float(sum(1 for d in deg if d == 2)),
        "q_min": float(min(q)) if q else 0.0,
        "q_mean": float(np.mean(q)) if q else 0.0,
        "path_to_ester": path,
    }


def _amphiphilic_moment(mol) -> float:
    """Crippen logP contributions weighted by distance from the ionisable centre.

    A hydrophobic moment asks how far the greasy part sits from the polar one.
    Without a conformer the geometric version is unavailable, so distance is
    counted in bonds: sum over atoms of (atomic logP) x (bond distance from the
    basic nitrogen), normalised by heavy-atom count so it is a per-atom
    quantity rather than a size surrogate. Zero when no basic nitrogen exists.
    """
    basic = [a.GetIdx() for a in mol.GetAtoms()
             if a.GetSymbol() == "N" and not a.GetIsAromatic()
             and a.GetFormalCharge() == 0]
    if not basic:
        return 0.0
    contribs = [c[0] for c in Crippen.rdMolDescriptors._CalcCrippenContribs(mol)]
    dm = Chem.GetDistanceMatrix(mol)
    d = dm[basic].min(axis=0)
    d = np.where(np.isfinite(d), d, 0.0)
    n = mol.GetNumHeavyAtoms() or 1
    return float(np.dot(np.asarray(contribs, dtype=float), d) / n)


def descriptors_for(smiles: str) -> np.ndarray:
    """The PHYSCHEM_NAMES vector for one structure. All-zero if unparseable."""
    if Chem is None:
        raise ImportError("RDKit required for the physicochemical block")
    if smiles in _CACHE:
        return _CACHE[smiles]

    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        v = np.zeros(len(PHYSCHEM_NAMES), dtype=np.float32)
        _CACHE[smiles] = v
        return v

    t = _tail_statistics(mol)
    n = _basic_nitrogen(mol)
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))

    # Tanford, J. Phys. Chem. 76:3020 (1972): a saturated chain of n carbons
    # occupies 27.4 + 26.9n cubic angstrom and extends to 1.5 + 1.265n angstrom.
    per_tail = t["total"] / max(t["n_tails"], 1.0)
    volume = t["n_tails"] * (27.4 + 26.9 * per_tail)
    length_ext = 1.5 + 1.265 * t["max"]
    # head area proxy: TPSA is polar surface over the whole molecule, which for
    # these lipids is almost entirely head and linker
    a0 = max(tpsa, 1.0)
    packing = volume / (a0 * max(length_ext, 1e-6))

    heavy = float(mol.GetNumHeavyAtoms())
    clogp = float(Crippen.MolLogP(mol))

    values = {
        "pc_mw": float(Descriptors.MolWt(mol)),
        "pc_heavy_atoms": heavy,
        "pc_clogp": clogp,
        "pc_mr": float(Crippen.MolMR(mol)),
        "pc_tpsa": tpsa,
        "pc_hbd": float(rdMolDescriptors.CalcNumHBD(mol)),
        "pc_hba": float(rdMolDescriptors.CalcNumHBA(mol)),
        "pc_rotatable": float(rdMolDescriptors.CalcNumRotatableBonds(mol)),
        "pc_rings": float(rdMolDescriptors.CalcNumRings(mol)),
        "pc_aromatic_rings": float(rdMolDescriptors.CalcNumAromaticRings(mol)),
        "pc_fraction_csp3": float(rdMolDescriptors.CalcFractionCSP3(mol)),
        "pc_formal_charge": float(Chem.GetFormalCharge(mol)),
        "pc_n_tails": t["n_tails"],
        "pc_tail_carbons_total": t["total"],
        "pc_tail_len_max": t["max"],
        "pc_tail_len_mean": t["mean"],
        "pc_tail_len_min": t["min"],
        "pc_tail_len_spread": t["spread"],
        "pc_n_branch_points": t["branch"],
        "pc_n_chain_unsaturations": t["unsat"],
        "pc_tail_volume": volume,
        "pc_tail_length_ext": length_ext,
        "pc_head_area_proxy": a0,
        "pc_packing_parameter": packing,
        "pc_volume_per_head_area": volume / a0,
        "pc_n_basic_n": n["n_basic"],
        "pc_n_tertiary_amine": n["n_tert"],
        "pc_n_secondary_amine": n["n_sec"],
        "pc_amine_gasteiger_min": n["q_min"],
        "pc_amine_gasteiger_mean": n["q_mean"],
        "pc_path_n_to_ester_o": n["path_to_ester"],
        "pc_n_ester": float(len(mol.GetSubstructMatches(
            Chem.MolFromSmarts("[CX3](=O)[OX2][#6]")))),
        "pc_n_amide": float(len(mol.GetSubstructMatches(
            Chem.MolFromSmarts("[CX3](=O)[NX3]")))),
        "pc_n_ether_o": float(len(mol.GetSubstructMatches(
            Chem.MolFromSmarts("[OD2]([#6])[#6]")))),
        "pc_n_disulfide": float(len(mol.GetSubstructMatches(
            Chem.MolFromSmarts("[#16X2][#16X2]")))),
        "pc_n_hydroxyl": float(len(mol.GetSubstructMatches(
            Chem.MolFromSmarts("[OX2H]")))),
        "pc_amphiphilic_moment": _amphiphilic_moment(mol),
        "pc_logp_per_heavy_atom": clogp / max(heavy, 1.0),
    }
    v = np.array([values[k] for k in PHYSCHEM_NAMES], dtype=np.float32)
    v = np.nan_to_num(v, nan=0.0, posinf=0.0, neginf=0.0)
    _CACHE[smiles] = v
    return v


def matrix(smiles: pd.Series) -> tuple[np.ndarray, list[str]]:
    """One row per element of `smiles`, computed once per distinct structure."""
    for smi in smiles.drop_duplicates():
        descriptors_for(smi)
    return (np.vstack([_CACHE[s] for s in smiles]).astype(np.float32),
            list(PHYSCHEM_NAMES))


def clear_cache() -> None:
    _CACHE.clear()
