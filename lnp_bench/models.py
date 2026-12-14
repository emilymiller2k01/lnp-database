"""
models.py -- three model classes behind one interface.

WHY THREE
    The headline claim is that performance collapses when the split changes.
    With one architecture that is dismissible as an artefact of that
    architecture. Three classes spanning quite different inductive biases make
    the claim about the DATA rather than about the model:

        gbm     fingerprint + gradient boosting. The field's workhorse.
        linear  descriptor + ridge. Deliberately weak; if it shows the same
                collapse, the collapse is structural.
        dmpnn   directed message passing over the molecular graph. Added last,
                in revision: the first two both read the same precomputed
                Morgan vector, so neither can answer the objection that the
                collapse belongs to the FINGERPRINT rather than to the data.
                A model that reads the molecule itself can. See dmpnn.py.

    If all of them collapse together, the result is about the benchmark. If only
    one does, it is about that model, and the paper would have to say so.

THE INTERFACE IS DELIBERATELY TINY
    fit(X, y) / predict(X) / name. Nothing model-specific leaks into
    evaluate.py, so adding a fourth class later costs nothing.

A NOTE ON HYPERPARAMETERS
    They are fixed, not tuned per split. Tuning inside a leakage comparison
    would confound the thing being measured: a split that allows more tuning
    gain would look better for the wrong reason. Defaults are sensible and
    identical everywhere; that is the point.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


class Model:
    """Minimal interface every model class implements."""
    name = "base"

    def fit(self, X: np.ndarray, y: np.ndarray) -> "Model":
        raise NotImplementedError

    def predict(self, X: np.ndarray) -> np.ndarray:
        raise NotImplementedError


@dataclass
class MeanBaseline(Model):
    """Predicts the training mean.

    Note this scores NaN, not 0, under a rank metric: a constant prediction has
    zero variance so Spearman is undefined. Useful as an R-squared floor, but
    use RandomBaseline to check the rank metric itself.
    """
    name: str = "mean"
    _mu: float = 0.0

    def fit(self, X, y):
        self._mu = float(np.mean(y))
        return self

    def predict(self, X):
        return np.full(len(X), self._mu)


class RandomBaseline(Model):
    """Predicts noise. Scores ~0 on a rank metric WITHOUT being degenerate.

    This is the honest floor for a rank response, and the one the smoke test
    uses: a constant prediction yields NaN and would let a broken metric pass
    unnoticed, whereas noise exercises the full ranking path and must come out
    near zero. If it does not, the metric is inventing skill.
    """
    name = "random"

    def __init__(self, seed: int = 20260928):
        self.seed = seed

    def fit(self, X, y):
        return self

    def predict(self, X):
        return np.random.default_rng(self.seed).random(len(X))


class RidgeModel(Model):
    """Descriptor + fingerprint ridge regression. Weak on purpose."""
    name = "linear"

    def __init__(self, alpha: float = 10.0):
        self.alpha = alpha
        self._m = None

    def fit(self, X, y):
        from sklearn.linear_model import Ridge
        from sklearn.pipeline import make_pipeline
        from sklearn.preprocessing import StandardScaler
        self._m = make_pipeline(StandardScaler(with_mean=False),
                                Ridge(alpha=self.alpha, random_state=0))
        self._m.fit(X, y)
        return self

    def predict(self, X):
        return self._m.predict(X)


class GBMModel(Model):
    """Gradient boosting over fingerprints and descriptors.

    LightGBM if available, else sklearn's HistGradientBoosting, so the harness
    runs on a machine without LightGBM rather than failing.
    """
    name = "gbm"

    def __init__(self, n_estimators: int = 500, learning_rate: float = 0.05,
                 num_leaves: int = 63, seed: int = 20260928, n_jobs: int = 4):
        # n_jobs defaults to 4, NOT -1. This runs on a shared HPC login node;
        # -1 takes a thread per core and makes the machine unusable for everyone
        # else (it did, once). Raise it only inside a scheduler allocation where
        # the cores are actually yours.
        self.kw = dict(n_estimators=n_estimators, learning_rate=learning_rate,
                       num_leaves=num_leaves, seed=seed, n_jobs=n_jobs)
        self._m = None
        self._backend = None

    def fit(self, X, y):
        try:
            import lightgbm as lgb
            self._backend = "lightgbm"
            self._m = lgb.LGBMRegressor(
                n_estimators=self.kw["n_estimators"],
                learning_rate=self.kw["learning_rate"],
                num_leaves=self.kw["num_leaves"],
                random_state=self.kw["seed"], verbose=-1,
                n_jobs=self.kw["n_jobs"])
        except ImportError:
            from sklearn.ensemble import HistGradientBoostingRegressor
            self._backend = "sklearn-hgb"
            self._m = HistGradientBoostingRegressor(
                max_iter=self.kw["n_estimators"],
                learning_rate=self.kw["learning_rate"],
                max_leaf_nodes=self.kw["num_leaves"],
                random_state=self.kw["seed"])
        self._m.fit(X, y)
        return self

    def predict(self, X):
        return self._m.predict(X)


class DMPNNModel(Model):
    """Directed message passing over the molecular graph (see dmpnn.py).

    IT NEEDS THE MOLECULE, NOT JUST THE MATRIX
        Every other class here treats X as an undifferentiated matrix. This one
        reads the graph, so run.py hands it the fold's SMILES through
        `set_molecules()` immediately before fit() and again before predict().
        X is still used: its columns become the global feature vector
        concatenated at the readout, which is how chemprop consumes a
        --features_path. Use it with the `graph` representation, whose X holds
        descriptors and formulation but no fingerprint, so the structural
        information reaching the model is the graph alone.

    GLOBALS ARE STANDARDISED ON TRAIN ONLY
        Formulation percentages run to 50 and the molecular weight to 900. Fed
        raw alongside a learned vector of unit-ish scale they dominate the
        first layer. The scaler is fitted inside fit(), on the training fold,
        for the same reason features.fit() is.

    DETERMINISTIC
        The seed fixes torch, numpy and the shuffling. Two runs of the same
        fold give the same number, which matters because this model is being
        compared against a bootstrap interval, not against itself.
    """
    name = "dmpnn"

    def __init__(self, hidden: int = 300, depth: int = 3, ffn_hidden: int = 300,
                 dropout: float = 0.0, epochs: int = 30, batch_size: int = 64,
                 lr: float = 1e-3, seed: int = 20260928, device: str | None = None):
        self.kw = dict(hidden=hidden, depth=depth, ffn_hidden=ffn_hidden,
                       dropout=dropout, epochs=epochs, batch_size=batch_size,
                       lr=lr, seed=seed)
        self.device = device
        self._net = None
        self._mu = None
        self._sd = None
        self._smiles = None

    def set_molecules(self, smiles) -> None:
        """The SMILES of the rows about to be fitted or predicted, in row order."""
        self._smiles = list(smiles)

    def _require_molecules(self, n: int) -> list:
        if self._smiles is None or len(self._smiles) != n:
            raise ValueError(
                "dmpnn needs one SMILES per row; call set_molecules() with the "
                "frame's canonical_smiles immediately before fit/predict")
        return self._smiles

    def _batches(self, n: int, rng, shuffle: bool):
        idx = rng.permutation(n) if shuffle else np.arange(n)
        bs = self.kw["batch_size"]
        for s in range(0, n, bs):
            yield idx[s:s + bs]

    def fit(self, X, y):
        import torch
        from . import dmpnn

        smiles = self._require_molecules(len(X))
        torch.manual_seed(self.kw["seed"])
        rng = np.random.default_rng(self.kw["seed"])
        dev = torch.device(self.device or ("cuda" if torch.cuda.is_available()
                                           else "cpu"))

        X = np.asarray(X, dtype=np.float32)
        self._mu = X.mean(axis=0)
        self._sd = X.std(axis=0)
        self._sd[self._sd < 1e-8] = 1.0
        Xs = (X - self._mu) / self._sd

        graphs = [dmpnn.graph_for(s) for s in smiles]
        self._net = dmpnn.build_network(
            global_dim=X.shape[1], hidden=self.kw["hidden"],
            depth=self.kw["depth"], ffn_hidden=self.kw["ffn_hidden"],
            dropout=self.kw["dropout"]).to(dev)
        opt = torch.optim.Adam(self._net.parameters(), lr=self.kw["lr"])
        lossf = torch.nn.MSELoss()
        y = np.asarray(y, dtype=np.float32)

        self._net.train()
        for _ in range(self.kw["epochs"]):
            for sel in self._batches(len(X), rng, shuffle=True):
                opt.zero_grad()
                pred = self._forward([graphs[i] for i in sel], Xs[sel], dev)
                loss = lossf(pred, torch.as_tensor(y[sel], device=dev))
                loss.backward()
                opt.step()
        return self

    def _forward(self, graphs, Xs, dev):
        import torch
        from . import dmpnn
        atoms, src, dst, bonds, rev, mol_index, _ = dmpnn.collate(graphs)
        t = lambda a, d=None: torch.as_tensor(a, device=dev, dtype=d)
        return self._net(
            t(atoms, torch.float32), t(src), t(dst), t(bonds, torch.float32),
            t(rev), t(mol_index), len(graphs), t(Xs, torch.float32))

    def predict(self, X):
        import torch
        from . import dmpnn
        if self._net is None:
            raise RuntimeError("fit() first")
        smiles = self._require_molecules(len(X))
        dev = next(self._net.parameters()).device
        Xs = (np.asarray(X, dtype=np.float32) - self._mu) / self._sd
        graphs = [dmpnn.graph_for(s) for s in smiles]
        out = np.empty(len(X), dtype=float)
        self._net.eval()
        rng = np.random.default_rng(0)
        with torch.no_grad():
            for sel in self._batches(len(X), rng, shuffle=False):
                out[sel] = self._forward([graphs[i] for i in sel],
                                         Xs[sel], dev).cpu().numpy()
        return out


class NN1TanimotoModel(Model):
    """Nearest-neighbour lookup over the same Morgan fingerprints.

    WHY THIS EXISTS
        The paper claims that under a random split the models are doing
        something closer to lookup than to inference. The overlap correlation
        is consistent with that reading, but it is equally consistent with
        similarity-based interpolation, so on its own it does not measure the
        claim. This class does: it CANNOT do anything but look up. It finds the
        most similar training structure and reports what that structure scored.
        If it approaches gbm under the random split and collapses with it under
        leave-one-study-out, the lookup reading is a measurement rather than an
        interpretation.

    IT USES THE FINGERPRINT COLUMNS ONLY
        Tanimoto is defined on binary vectors. Descriptors, formulation ratios
        and one-hot context are continuous or categorical and are dropped, so
        this model sees a strict subset of what gbm sees under the same preset
        -- which is the right direction for the argument: whatever it recovers,
        gbm had at least as much to work with.

    TRAINING ROWS ARE COLLAPSED TO DISTINCT FINGERPRINTS
        One structure usually carries many rows, in several blocks, each with
        its own within-block rank. A lookup table needs one value per key, so
        rows sharing a fingerprint are collapsed to their median rank. Note
        this is deduplication by FINGERPRINT, not by chem_id: stereoisomers
        fold to the same Morgan bits at this radius, and the point is to give
        the baseline exactly the view of chemistry the other models have.

    TIES ARE AVERAGED, NOT BROKEN ARBITRARILY
        Under a random split a test structure's exact duplicate is usually in
        training, often many times over at similarity 1.0. Taking whichever
        happened to be first would make the prediction depend on row order; all
        neighbours at the maximum similarity are averaged instead.

    A TEST ROW WITH NO SIMILARITY TO ANYTHING SCORES THE TRAINING MEAN
        An unparseable SMILES yields an all-zero fingerprint, whose similarity
        to every training structure is zero; the tie rule then averages the
        whole training set. That is the correct degenerate answer -- no
        neighbour is nearer than any other -- and `max_sim_` records the 0 so
        such rows are identifiable afterwards.

    `max_sim_` IS KEPT AFTER predict()
        The per-row similarity to the nearest training structure is the
        diagnostic that says how much of a lookup each split permits: the
        fraction of test rows at similarity 1.0 is the fraction for which the
        exact structure was already scored.
    """
    name = "nn1"

    def __init__(self, tie_tol: float = 1e-6, chunk: int = 512):
        self.tie_tol = tie_tol
        self.chunk = chunk
        self._names: list[str] | None = None
        self._fp_cols: np.ndarray | None = None
        self._train_fp: np.ndarray | None = None
        self._train_y: np.ndarray | None = None
        self._train_pop: np.ndarray | None = None
        self.max_sim_: np.ndarray | None = None

    def set_feature_names(self, names) -> None:
        """Told by run.py which columns are fingerprint bits."""
        self._names = list(names)

    def _fingerprint_columns(self, X: np.ndarray) -> np.ndarray:
        if self._names is None or len(self._names) != X.shape[1]:
            raise ValueError(
                "nn1 needs feature names to locate the fingerprint block; "
                "call set_feature_names() with the list features.build() returned")
        cols = np.array([i for i, n in enumerate(self._names)
                         if n.startswith("fp_")], dtype=int)
        if cols.size == 0:
            raise ValueError(
                "nn1 requires fingerprints; this preset has no fp_* columns")
        return cols

    @staticmethod
    def _unique_rows(B: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Collapse identical bit vectors. Returns (unique_bits, inverse)."""
        packed = np.packbits(B.astype(np.uint8), axis=1)
        _, first, inverse = np.unique(packed, axis=0, return_index=True,
                                      return_inverse=True)
        return B[first], np.asarray(inverse).ravel()

    def fit(self, X, y):
        self._fp_cols = self._fingerprint_columns(X)
        B = (np.asarray(X)[:, self._fp_cols] > 0)
        uniq, inv = self._unique_rows(B)
        y = np.asarray(y, dtype=float)
        # one value per key: the median rank the structure achieved in training
        agg = np.zeros(len(uniq), dtype=float)
        order = np.argsort(inv, kind="mergesort")
        inv_sorted, y_sorted = inv[order], y[order]
        bounds = np.searchsorted(inv_sorted, np.arange(len(uniq) + 1))
        for k in range(len(uniq)):
            agg[k] = np.median(y_sorted[bounds[k]:bounds[k + 1]])
        self._train_fp = uniq.astype(np.float32)
        self._train_pop = self._train_fp.sum(axis=1)
        self._train_y = agg
        return self

    def predict(self, X):
        if self._train_fp is None:
            raise RuntimeError("fit() first")
        B = (np.asarray(X)[:, self._fp_cols] > 0)
        uniq, inv = self._unique_rows(B)
        Q = uniq.astype(np.float32)
        qpop = Q.sum(axis=1)
        pred_u = np.zeros(len(Q), dtype=float)
        sim_u = np.zeros(len(Q), dtype=float)
        for s in range(0, len(Q), self.chunk):
            e = min(s + self.chunk, len(Q))
            inter = Q[s:e] @ self._train_fp.T
            union = qpop[s:e, None] + self._train_pop[None, :] - inter
            # an all-zero fingerprint (unparseable SMILES) gives union 0;
            # call that similarity 0 rather than letting it become NaN
            tan = np.where(union > 0, inter / np.maximum(union, 1e-9), 0.0)
            best = tan.max(axis=1)
            at_best = tan >= (best[:, None] - self.tie_tol)
            pred_u[s:e] = (at_best * self._train_y[None, :]).sum(axis=1) / at_best.sum(axis=1)
            sim_u[s:e] = best
        self.max_sim_ = sim_u[inv]
        return pred_u[inv]


REGISTRY = {
    "mean": MeanBaseline,
    "random": RandomBaseline,
    "linear": RidgeModel,
    "gbm": GBMModel,
    "nn1": NN1TanimotoModel,
    "dmpnn": DMPNNModel,
}


def build(name: str, **kw) -> Model:
    if name not in REGISTRY:
        raise KeyError(f"unknown model {name!r}; have {sorted(REGISTRY)}")
    return REGISTRY[name](**kw)
