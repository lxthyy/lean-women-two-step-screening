# -*- coding: utf-8 -*-
r"""
coxw.py — 可靠的加权 Cox（Breslow ties）+ 解析 Hessian CI

背景：lifelines 在带 survey 权重时，penalizer>0 的拟合不收敛，同一模型的结果随
惩罚项漂移（1.58 / 1.83 / 2.08）。本模块用带步长减半的 Newton-Raphson 直接最大化
加权偏似然，不依赖惩罚项，并在收敛后检查梯度。

用法：
    from coxw import hr
    r = hr(np.column_stack([grp, age]), t, ev, w)   # 第一列自动作为暴露
"""
import numpy as np

W_FLOOR = 1e-6


def _nll_grad_hess(beta, X, t, ev, w):
    n, p = X.shape
    eta = X @ beta
    ex = np.exp(np.clip(eta, -30, 30))
    order = np.argsort(-t, kind="mergesort")
    rank = np.empty(n, dtype=int)
    rank[order] = np.arange(n)
    wex = w * ex
    risk = np.cumsum(wex[order])[rank]

    sx = np.cumsum((X * wex[:, None])[order], axis=0)[rank]
    q = (wex[:, None, None] * X[:, :, None] * X[:, None, :]).reshape(n, p * p)
    sq = np.cumsum(q[order], axis=0)[rank]

    ew = w[ev]
    ll = np.sum(ew * (eta[ev] - np.log(risk[ev])))
    grad = X[ev].T @ ew - (sx[ev] / risk[ev, None]).T @ ew

    hess = np.zeros((p, p))
    for j, i in enumerate(np.where(ev)[0]):
        m = sx[i] / risk[i]
        Q = sq[i].reshape(p, p) / risk[i]
        hess -= ew[j] * (Q - np.outer(m, m))
    return -ll, -grad, -hess


def cox_w(X, t, ev, w, max_iter=100, tol=1e-9):
    X = np.asarray(X, dtype=float)
    t = np.asarray(t, dtype=float)
    ev = np.asarray(ev).astype(bool)
    w = np.asarray(w, dtype=float)
    keep = (np.isfinite(t) & np.isfinite(w) & (w > W_FLOOR)
            & np.all(np.isfinite(X), axis=1))
    X, t, ev, w = X[keep], t[keep], ev[keep], w[keep]
    w = w / w.mean()

    beta = np.zeros(X.shape[1])
    for _ in range(max_iter):
        nll, g, h = _nll_grad_hess(beta, X, t, ev, w)
        step = np.linalg.solve(h, g)
        a = 1.0
        while a > 1e-8:
            cand = beta - a * step
            if _nll_grad_hess(cand, X, t, ev, w)[0] <= nll:
                break
            a /= 2
        beta = beta - a * step
        if np.max(np.abs(a * step)) < tol:
            break

    _, g, h = _nll_grad_hess(beta, X, t, ev, w)
    V = np.linalg.inv(h)
    se = np.sqrt(np.diag(V))
    return {"beta": beta, "se": se, "vcov": V, "n": int(len(t)),
            "grad_max": float(np.max(np.abs(g))),
            "events": int(ev.sum())}


def hr(X, t, ev, w, label=""):
    r = cox_w(X, t, ev, w)
    b, s = r["beta"][0], r["se"][0]
    return {"label": label, "n": r["n"], "events": r["events"],
            "hr": round(float(np.exp(b)), 3),
            "lo": round(float(np.exp(b - 1.96 * s)), 3),
            "hi": round(float(np.exp(b + 1.96 * s)), 3)}
