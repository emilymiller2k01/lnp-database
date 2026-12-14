"""
dmpnn.py -- a directed message-passing network over the molecular graph.

WHY A THIRD ARCHITECTURE, HAVING ARGUED ONE WAS NOT NEEDED

    Section 2.2.2 declined a graph network on the grounds that two model
    classes already agreed and that this benchmark cannot resolve differences
    the size of an architecture gap. That argument is about RANKING
    architectures and it still stands.

    This network is not here to be ranked. It is here because gradient
    boosting and ridge regression both read the same precomputed Morgan
    vector, so an objection survives both of them: that the collapse is a
    property of the fingerprint rather than of the data, and that a learned
    graph representation would not collide homologues and might carry
    information across a library boundary. A model that reads the molecule
    itself is the only thing that answers it.

    The question it is asked is therefore the Section 5 question, on the
    thirteen zero-overlap studies, where Section 3.9 shows a shift of 0.152
    would be detected at 80% power -- not "is it better than LightGBM", which
    this benchmark cannot say and does not claim.

WHAT IT IS
    The Chemprop D-MPNN (Yang et al., J. Chem. Inf. Model. 59:3370, 2019),
    reimplemented in plain PyTorch. Messages live on DIRECTED BONDS rather
    than atoms, and the message into bond (v->w) excludes the reverse bond
    (w->v), which is what stops a feature circulating back and forth down a
    long chain and is the reason this architecture, rather than a plain GCN,
    is the one the chemistry literature standardised on.

    Reimplemented rather than installed because chemprop pulls in Lightning
    and its own CLI, and the frozen environment of Section 2.2.8 is the thing
    every other number in the paper was computed in. Only torch is added, in
    a separate environment recorded beside the first. The forward pass is 60
    lines and is checked against a hand-worked two-atom case in the smoke test.

HYPERPARAMETERS ARE FIXED AND UNTUNED
    Chemprop's published defaults: hidden 300, depth 3, one 300-unit readout
    layer, dropout 0, Adam at 1e-3, batch 64, 30 epochs, MSE. Tuning per split
    would confound the comparison exactly as Section 2.2.2 says it would for
    the other two classes, and tuning on a benchmark whose subject is
    optimistic evaluation would be its own joke.

GLOBAL FEATURES
    The formulation block and stored descriptors are concatenated onto the
    learned molecular vector before the readout, which is what chemprop's
    --features_path does. The model therefore sees everything gradient
    boosting sees except the Morgan bits, and the molecular graph instead.
"""

from __future__ import annotations

import numpy as np

try:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
except ImportError:  # pragma: no cover
    Chem = None

# --- atom and bond featurisation --------------------------------------------
# Chemprop's feature set. The element list covers every atom appearing in an
# ionisable lipid; anything else falls into the trailing "other" slot rather
# than being dropped, so an unexpected element degrades gracefully.
ELEMENTS = [6, 7, 8, 9, 15, 16, 17, 35, 53]
DEGREES = [0, 1, 2, 3, 4, 5]
CHARGES = [-1, -2, 1, 2, 0]
NUM_HS = [0, 1, 2, 3, 4]
HYBRIDS = ["SP", "SP2", "SP3", "SP3D", "SP3D2"]

ATOM_DIM = (len(ELEMENTS) + 1 + len(DEGREES) + 1 + len(CHARGES) + 1
            + len(NUM_HS) + 1 + len(HYBRIDS) + 1 + 2)
BOND_DIM = 7


def _onehot(value, choices) -> list[float]:
    """One-hot with a trailing 'anything else' slot."""
    v = [0.0] * (len(choices) + 1)
    v[choices.index(value) if value in choices else len(choices)] = 1.0
    return v


def _atom_features(a) -> list[float]:
    return (_onehot(a.GetAtomicNum(), ELEMENTS)
            + _onehot(a.GetTotalDegree(), DEGREES)
            + _onehot(a.GetFormalCharge(), CHARGES)
            + _onehot(int(a.GetTotalNumHs()), NUM_HS)
            + _onehot(str(a.GetHybridization()), HYBRIDS)
            + [1.0 if a.GetIsAromatic() else 0.0,
               a.GetMass() * 0.01])


def _bond_features(b) -> list[float]:
    t = b.GetBondType()
    return [
        1.0 if t == Chem.BondType.SINGLE else 0.0,
        1.0 if t == Chem.BondType.DOUBLE else 0.0,
        1.0 if t == Chem.BondType.TRIPLE else 0.0,
        1.0 if t == Chem.BondType.AROMATIC else 0.0,
        1.0 if b.GetIsConjugated() else 0.0,
        1.0 if b.IsInRing() else 0.0,
        float(int(b.GetStereo()) > 0),
    ]


class MolGraph:
    """Arrays for one molecule. Built once per distinct structure and cached.

    `rev` is the index of each directed bond's reverse partner, and it is the
    only slightly awkward piece of bookkeeping here. It exists so the message
    into a bond can exclude what that bond just sent back, which is the
    'directed' in directed message passing.
    """
    __slots__ = ("atoms", "src", "dst", "bonds", "rev", "n_atoms", "n_bonds")

    def __init__(self, smiles: str):
        mol = Chem.MolFromSmiles(smiles) if smiles else None
        if mol is None or mol.GetNumAtoms() == 0:
            # an unparseable SMILES becomes a single featureless atom rather
            # than an exception: the row is still scored, and it scores as the
            # uninformative thing it is
            self.atoms = np.zeros((1, ATOM_DIM), dtype=np.float32)
            self.src = np.zeros(0, dtype=np.int64)
            self.dst = np.zeros(0, dtype=np.int64)
            self.bonds = np.zeros((0, BOND_DIM), dtype=np.float32)
            self.rev = np.zeros(0, dtype=np.int64)
        else:
            self.atoms = np.array([_atom_features(a) for a in mol.GetAtoms()],
                                  dtype=np.float32)
            src, dst, feats, rev = [], [], [], []
            for b in mol.GetBonds():
                i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                f = _bond_features(b)
                k = len(src)
                src += [i, j]
                dst += [j, i]
                feats += [f, f]
                rev += [k + 1, k]
            self.src = np.array(src, dtype=np.int64)
            self.dst = np.array(dst, dtype=np.int64)
            self.bonds = (np.array(feats, dtype=np.float32)
                          if feats else np.zeros((0, BOND_DIM), dtype=np.float32))
            self.rev = np.array(rev, dtype=np.int64)
        self.n_atoms = len(self.atoms)
        self.n_bonds = len(self.src)


_GRAPH_CACHE: dict[str, MolGraph] = {}


def graph_for(smiles: str) -> MolGraph:
    g = _GRAPH_CACHE.get(smiles)
    if g is None:
        g = _GRAPH_CACHE[smiles] = MolGraph(smiles)
    return g


def clear_cache() -> None:
    _GRAPH_CACHE.clear()


def collate(graphs: list[MolGraph]):
    """Concatenate molecules into one disconnected graph, with offsets.

    `mol_index` maps each atom to the molecule it belongs to, which is all the
    readout needs to average atoms within a molecule.
    """
    atoms, src, dst, bonds, rev, mol_index = [], [], [], [], [], []
    a_off = b_off = 0
    for m, g in enumerate(graphs):
        atoms.append(g.atoms)
        src.append(g.src + a_off)
        dst.append(g.dst + a_off)
        bonds.append(g.bonds)
        rev.append(g.rev + b_off)
        mol_index.append(np.full(g.n_atoms, m, dtype=np.int64))
        a_off += g.n_atoms
        b_off += g.n_bonds
    return (np.vstack(atoms),
            np.concatenate(src) if src else np.zeros(0, dtype=np.int64),
            np.concatenate(dst) if dst else np.zeros(0, dtype=np.int64),
            np.vstack(bonds) if bonds else np.zeros((0, BOND_DIM), dtype=np.float32),
            np.concatenate(rev) if rev else np.zeros(0, dtype=np.int64),
            np.concatenate(mol_index), a_off)


def build_network(global_dim: int, hidden: int = 300, depth: int = 3,
                  ffn_hidden: int = 300, dropout: float = 0.0):
    """The module. Imported lazily so the harness runs without torch."""
    import torch
    import torch.nn as nn

    class DMPNN(nn.Module):
        def __init__(self):
            super().__init__()
            self.depth = depth
            self.W_i = nn.Linear(ATOM_DIM + BOND_DIM, hidden, bias=False)
            self.W_h = nn.Linear(hidden, hidden, bias=False)
            self.W_o = nn.Linear(ATOM_DIM + hidden, hidden)
            self.act = nn.ReLU()
            self.drop = nn.Dropout(dropout)
            self.ffn = nn.Sequential(
                nn.Linear(hidden + global_dim, ffn_hidden), nn.ReLU(),
                nn.Dropout(dropout), nn.Linear(ffn_hidden, 1))

        def forward(self, atoms, src, dst, bonds, rev, mol_index, n_mols, glob):
            n_atoms = atoms.shape[0]
            if bonds.shape[0] == 0:
                # a batch of single-atom molecules: no messages to pass
                h_atom = self.act(self.W_o(
                    torch.cat([atoms, atoms.new_zeros(n_atoms, hidden)], dim=1)))
            else:
                h0 = self.act(self.W_i(torch.cat([atoms[src], bonds], dim=1)))
                h = h0
                for _ in range(self.depth - 1):
                    # sum of everything arriving at each atom ...
                    a_in = h.new_zeros(n_atoms, hidden).index_add_(0, dst, h)
                    # ... minus what this bond itself sent back the other way.
                    # Without that subtraction a message walks out along a tail
                    # and straight back, and chain length stops being visible.
                    m = a_in[src] - h[rev]
                    h = self.drop(self.act(h0 + self.W_h(m)))
                a_in = h.new_zeros(n_atoms, hidden).index_add_(0, dst, h)
                h_atom = self.drop(self.act(self.W_o(
                    torch.cat([atoms, a_in], dim=1))))

            # mean over the atoms of each molecule
            summed = h_atom.new_zeros(n_mols, hidden).index_add_(0, mol_index, h_atom)
            counts = h_atom.new_zeros(n_mols).index_add_(
                0, mol_index, torch.ones_like(mol_index, dtype=h_atom.dtype))
            mol_vec = summed / counts.clamp(min=1.0).unsqueeze(1)
            return self.ffn(torch.cat([mol_vec, glob], dim=1)).squeeze(1)

    return DMPNN()
