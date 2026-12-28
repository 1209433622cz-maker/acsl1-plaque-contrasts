# SPDX-License-Identifier: MIT
# Copyright (c) 2026 ACSL1 plaque contrast analysis contributors
"""Numerical kernels for locally prepared cell matrices. No data access or writes."""
import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree
from sklearn.linear_model import LogisticRegression


def scaled_counts(counts, depth=None):
    """CSR matrix of natural log(1 + 10000 * counts / depth)."""
    z = sparse.csr_matrix(counts, dtype=float, copy=True)
    z.eliminate_zeros()
    if depth is None:
        depth = np.asarray(z.sum(axis=1)).ravel()
    if np.any(np.asarray(depth) <= 0) or np.any(z.data < 0):
        raise ValueError("Check depth and counts")
    z.data *= np.repeat(1e4 / np.asarray(depth), np.diff(z.indptr))
    np.log1p(z.data, out=z.data)
    return z


def transfer(records, held_studies):
    """Each record maps to study, source monocyte mask and allowed CSR counts."""
    train = [k for k in records if records[k][0] not in held_studies]
    test = [k for k in records if k not in train]
    if not train or not test:
        raise ValueError("Both training and target studies are required")
    studies = [records[k][0] for k in train]
    x, weights, labels, detect, difference = {}, [], [], [], []
    for k in train:
        study, y, a = records[k]
        if y.dtype != bool or not 0 < y.sum() < len(y):
            raise ValueError("Each training record must contain both classes")
        w = 1 / studies.count(study)
        x[k] = scaled_counts(a)
        labels.append(y)
        weights.append(.5*w / np.bincount(y.astype(int))[y.astype(int)])
        pos, neg = x[k][y], x[k][~y]
        detect.append(.5*w*((pos > 0).mean(0).A1 + (neg > 0).mean(0).A1))
        difference.append((pos.mean(0).A1 - neg.mean(0).A1) / studies.count(study))
    freq = np.sum(detect, axis=0) / len(set(studies))
    gap = np.sum(difference, axis=0) / len(set(studies))
    order = np.argsort(-np.abs(gap), kind="stable")
    keep = order[freq[order] >= .02][:200]
    if len(keep) != 200:
        raise ValueError("Fewer than 200 eligible training features")
    w = np.concatenate(weights)
    w /= w.mean()
    X = np.vstack([x[k][:, keep].toarray() for k in train])
    center = np.average(X, axis=0, weights=w)
    scale = np.maximum(.25, np.sqrt(np.average((X-center)**2, axis=0, weights=w)))
    model = LogisticRegression(C=.01, solver="lbfgs", max_iter=2000, tol=1e-8)
    model.fit((X-center)/scale, np.concatenate(labels), sample_weight=w)
    if model.n_iter_[0] >= 2000:
        raise RuntimeError("Fit did not converge")
    output = {}
    for k in test:
        X = scaled_counts(records[k][2])[:, keep].toarray()
        output[k] = model.predict_proba((X-center)/scale)[:, 1] >= .5
    return output, keep


def contrast(monocyte, target, depth, shared=None):
    """Monocyte minus macrophage log2(CPM + 1) using all RNA for depth."""
    use = np.ones(len(monocyte), dtype=bool) if shared is None else shared
    groups = [use & monocyte, use & ~monocyte]
    if min(g.sum() for g in groups) < 30:
        return np.nan
    a, b = [np.log2(1 + 1e6*target[g].sum()/depth[g].sum()) for g in groups]
    return a-b


def design(depth, features, covariates):
    a, b = np.log1p(depth), np.log1p(features)
    a -= a.mean()
    b -= b.mean()
    return basis(np.column_stack([np.ones(len(a)), a, b, a*a, b*b, a*b, covariates]))


def basis(x):
    q, s, _ = np.linalg.svd(x, full_matrices=False)
    return q[:, s > s[0]*1e-10]


def residual(x, q):
    return x-q @ (q.T @ x)


def unit(x):
    length = np.linalg.norm(x, axis=0)
    return x/np.where(length > 1e-10, length, np.nan)


def family(genes, inflammation, q):
    target = unit(residual(inflammation.mean(axis=1), q))
    r = target @ unit(residual(genes, q))
    r[(genes > 0).sum(axis=0) < 10] = np.nan
    return r


def lipid(target, genes, inflammation, q, adjust):
    score = np.asarray(genes.mean(axis=1)).ravel()
    if min((target > 0).sum(), (score > 0).sum()) < 10 or len(score) < 30:
        return np.nan
    if adjust:
        q = basis(np.column_stack([q, inflammation.mean(axis=1)]))
    return unit(residual(target, q)) @ unit(residual(score, q))


def contributions(target, inflammation, q):
    """Use the population-specific design and normalization for this function."""
    x = unit(residual(target, q))
    z = residual(inflammation, q)
    if z.shape[1] != 143:
        raise ValueError("Expected 143 columns")
    score = z.sum(axis=1)
    parts = x @ z / np.linalg.norm(score)
    np.testing.assert_allclose(parts.sum(), x @ unit(score), atol=1e-10)
    return parts, x, z


def remove_leaders(x, z, indices):
    if len(set(indices)) != 15:
        raise ValueError("Expected 15 distinct leading genes")
    return x @ unit(np.delete(z, indices, axis=1).sum(axis=1))


def matched_sets(background, targets, seed):
    """Rows give log detection and log mean expression. Return background row indices."""
    _, nearest = cKDTree(background).query(targets, k=160)
    rng = np.random.default_rng(seed)
    chosen = np.full((999, len(targets)), -1)
    for i, neighbors in enumerate(nearest):
        draw = neighbors[rng.integers(0, 50, len(chosen))]
        clash = np.any(draw[:, None] == chosen[:, :i], axis=1)
        while clash.any():
            draw[clash] = neighbors[rng.integers(0, 160, clash.sum())]
            clash = np.any(draw[:, None] == chosen[:, :i], axis=1)
        chosen[:, i] = draw
    return chosen
