"""Self-check for the graph network, run before any fold is spent on it.

A graph model fails quietly. A reversed index, a message that leaks back down
the bond it came from, or a readout that averages the wrong atoms all produce
a model that trains, reports a falling loss, and encodes nothing. Under this
paper's own argument that is the dangerous case, because a quietly broken
graph model would score near zero on the zero-overlap folds and look like
evidence for the paper's conclusion.

So four things are checked directly, and the job refuses to run if any fails.

  1. THE GRAPH IS BUILT CORRECTLY. Atom and bond counts against RDKit, and
     rev[rev[e]] == e for every directed bond.

  2. HOMOLOGUES ARE DISTINGUISHABLE. The whole motivation for fitting a graph
     model is that a binary Morgan fingerprint gives C12 and C18 tails
     identical bits (Section 3.5). An untrained D-MPNN must already give them
     different molecular vectors; if it does not, this model inherits the
     defect it was brought in to escape and nothing it reports is informative.

  3. IT CAN LEARN. Fitted on a synthetic target that IS the chain length, it
     must recover it. This separates "learned nothing because the data do not
     support it", which is the paper's claim, from "learned nothing because
     the model is broken", which would not be.

  4. IT IS DETERMINISTIC. Two fits at one seed must agree, since the model is
     compared against a bootstrap interval rather than against itself.

    $PY -m analysis.task_2_4_dmpnn_check
"""

from __future__ import annotations

import numpy as np

from lnp_bench import dmpnn, models

# a homologous series: identical scaffold, tails from C8 to C18. Binary Morgan
# r=2 assigns every one of these the same bits.
SERIES = [f"CCCCCCCC{'C' * k}N(C)CCO" for k in range(0, 11, 2)]


def check_graph() -> bool:
    from rdkit import Chem
    ok = True
    for smi in SERIES[:2]:
        g = dmpnn.graph_for(smi)
        mol = Chem.MolFromSmiles(smi)
        if g.n_atoms != mol.GetNumAtoms():
            print(f"[FAIL] atom count {g.n_atoms} != {mol.GetNumAtoms()}")
            ok = False
        if g.n_bonds != 2 * mol.GetNumBonds():
            print(f"[FAIL] directed bond count {g.n_bonds} "
                  f"!= 2 x {mol.GetNumBonds()}")
            ok = False
        if not np.array_equal(g.rev[g.rev], np.arange(g.n_bonds)):
            print("[FAIL] rev[] is not an involution -- directed message "
                  "passing would subtract the wrong bond")
            ok = False
        if not (np.array_equal(g.src[g.rev], g.dst)
                and np.array_equal(g.dst[g.rev], g.src)):
            print("[FAIL] rev[] does not pair a bond with its reverse")
            ok = False
    if ok:
        print("[ok] graph construction   atoms, directed bonds and rev[] consistent")
    return ok


def check_homologues() -> bool:
    """Untrained molecular vectors must differ across the series."""
    import torch
    torch.manual_seed(20260928)
    net = dmpnn.build_network(global_dim=1)
    graphs = [dmpnn.graph_for(s) for s in SERIES]
    atoms, src, dst, bonds, rev, mol_index, _ = dmpnn.collate(graphs)
    t = lambda a, d=None: torch.as_tensor(a, dtype=d)
    with torch.no_grad():
        out = net(t(atoms, torch.float32), t(src), t(dst), t(bonds, torch.float32),
                  t(rev), t(mol_index), len(graphs),
                  torch.zeros(len(graphs), 1)).numpy()
    spread = float(np.std(out))
    distinct = len(np.unique(np.round(out, 6)))
    if distinct < len(SERIES) or spread < 1e-6:
        print(f"[FAIL] {distinct} distinct outputs over {len(SERIES)} homologues "
              f"(sd={spread:.2e}) -- the graph model cannot see chain length")
        return False
    print(f"[ok] homologues           {distinct}/{len(SERIES)} distinct "
          f"untrained outputs (sd={spread:.3f})")
    return True


def check_learns() -> bool:
    """Fit on a target that is the chain length itself."""
    smiles = SERIES * 8
    y = np.array([s.count("C") for s in smiles], dtype=float)
    y = (y - y.mean()) / y.std()
    X = np.zeros((len(smiles), 1), dtype=np.float32)

    m = models.build("dmpnn", epochs=40, batch_size=16)
    m.set_molecules(smiles)
    m.fit(X, y)
    m.set_molecules(smiles)
    pred = m.predict(X)
    r = float(np.corrcoef(pred, y)[0, 1])
    if not np.isfinite(r) or r < 0.9:
        print(f"[FAIL] recovered chain length at r={r:.3f} -- the model is not "
              f"learning, so a null result from it would mean nothing")
        return False
    print(f"[ok] learnability         recovers chain length at r={r:.3f}")
    return True


def check_deterministic() -> bool:
    smiles = SERIES * 4
    y = np.arange(len(smiles), dtype=float)
    X = np.zeros((len(smiles), 1), dtype=np.float32)
    preds = []
    for _ in range(2):
        m = models.build("dmpnn", epochs=3, batch_size=8)
        m.set_molecules(smiles)
        m.fit(X, y)
        m.set_molecules(smiles)
        preds.append(m.predict(X))
    if not np.allclose(preds[0], preds[1], atol=1e-6):
        print(f"[FAIL] two fits at one seed differ by up to "
              f"{np.max(np.abs(preds[0] - preds[1])):.2e}")
        return False
    print("[ok] determinism          two fits at one seed agree")
    return True


def main() -> int:
    print("=== dmpnn self-check ===")
    ok = all([check_graph(), check_homologues(), check_learns(),
              check_deterministic()])
    print("all checks passed" if ok else "FAILURES -- do not run folds")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
