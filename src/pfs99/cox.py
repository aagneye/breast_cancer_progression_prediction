"""Ridge Cox regression (Breslow ties) with optional prior means, per-feature penalties and
row weights. Written in numpy because Kaggle's offline image has no survival library."""
import numpy as np


def _neg_loglik(beta, X, d, first):
    eta = X @ beta
    shift = eta.max()
    s0 = np.cumsum(d["w"] * np.exp(eta - shift))[first]
    return -(d["we"] @ (eta - shift - np.log(s0)))


def fit_cox(X, time, event, alpha=1.0, prior=None, weight=None, tol=1e-9, max_iter=100):
    """Minimise -loglik + 0.5 * sum(alpha * (beta - prior)^2). Returns the coefficients."""
    X = np.asarray(X, float)
    t = np.asarray(time, float)
    w = np.ones(len(t)) if weight is None else np.asarray(weight, float)
    p = X.shape[1]
    pen = np.broadcast_to(np.asarray(alpha, float), (p,)).copy()
    b0 = np.zeros(p) if prior is None else np.asarray(prior, float)

    order = np.argsort(-t, kind="stable")
    X, t, w = X[order], t[order], w[order]
    we = w * np.asarray(event, float)[order]
    # with times descending, the risk set of row i ends at the last row sharing its time
    first = np.searchsorted(-t, -t, side="right") - 1
    d = {"w": w, "we": we}

    def objective(b):
        return _neg_loglik(b, X, d, first) + 0.5 * pen @ (b - b0) ** 2

    beta, cur = b0.copy(), objective(b0)
    for _ in range(max_iter):
        eta = X @ beta
        r = w * np.exp(eta - eta.max())
        s0 = np.cumsum(r)[first]
        mean = np.cumsum(r[:, None] * X, axis=0)[first] / s0[:, None]
        grad = -(we @ (X - mean)) + pen * (beta - b0)
        # row j sits in every risk set with event time <= t_j: accumulate from the end
        haz = np.zeros(len(t))
        np.add.at(haz, first, we / s0)
        a = r * np.cumsum(haz[::-1])[::-1]
        hess = (X * a[:, None]).T @ X - (mean * we[:, None]).T @ mean + np.diag(pen)
        step = np.linalg.solve(hess + 1e-10 * np.eye(p), grad)
        scale = 1.0
        while True:
            new = objective(beta - scale * step)
            if new <= cur + 1e-12 or scale < 1e-6:
                break
            scale /= 2
        beta = beta - scale * step
        if abs(cur - new) < tol * (abs(cur) + 1) and np.abs(scale * step).max() < 1e-7:
            break
        cur = new
    return beta
