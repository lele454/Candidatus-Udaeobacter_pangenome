#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
asr_core.py - nucleo de reconstrucao ancestral, sem dependencia de R.

Mk de dois estados por poda de Felsenstein, estados ancestrais marginais por
duas passagens, e probabilidades conjuntas por ramo (de onde saem as
transicoes esperadas). Modelo continuo browniano com lambda de Pagel.

Usado por 14_asr.py. Validado contra casos com resposta conhecida em
testes_asr.py.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2


# ---------------------------------------------------------------- arvore
class Arvore:
    """rooted tree as vectors, ready for post-order pruning."""

    def __init__(self, dendro_tree):
        self.no = list(dendro_tree.preorder_node_iter())
        self.idx = {n: i for i, n in enumerate(self.no)}
        self.pai = np.full(len(self.no), -1, dtype=int)
        self.ramo = np.zeros(len(self.no))
        self.filhos = [[] for _ in self.no]
        for n in self.no:
            i = self.idx[n]
            if n.parent_node is not None:
                p = self.idx[n.parent_node]
                self.pai[i] = p
                self.filhos[p].append(i)
                self.ramo[i] = n.edge.length or 0.0
        self.folha = np.array([len(f) == 0 for f in self.filhos])
        self.rotulo = [n.taxon.label if n.taxon is not None else None for n in self.no]
        self.posordem = list(range(len(self.no)))[::-1]
        self.preordem = list(range(len(self.no)))
        self.raiz = 0

    @property
    def n(self):
        return len(self.no)


def _P(t, q01, q10):
    """matriz de transicao de dois estados."""
    s = q01 + q10
    if s <= 0:
        return np.eye(2)
    p1, p0 = q01 / s, q10 / s
    e = np.exp(-s * t)
    return np.array([[p0 + p1 * e, p1 * (1 - e)],
                     [p0 * (1 - e), p1 + p0 * e]])


def _descida(T, tipo, q01, q10):
    """partial likelihoods from the tips upward, with scaling."""
    D = np.ones((T.n, 2))
    logesc = 0.0
    for i in T.posordem:
        if T.folha[i]:
            D[i] = tipo[i]
            continue
        v = np.ones(2)
        for c in T.filhos[i]:
            v *= _P(T.ramo[c], q01, q10) @ D[c]
        m = v.max()
        if m > 0:
            v /= m
            logesc += np.log(m)
        D[i] = v
    return D, logesc


def verossimilhanca(T, tipo, q01, q10):
    D, logesc = _descida(T, tipo, q01, q10)
    s = q01 + q10
    pi = np.array([q10 / s, q01 / s]) if s > 0 else np.array([0.5, 0.5])
    v = float(pi @ D[T.raiz])
    return (-np.inf if v <= 0 else np.log(v) + logesc)


def ajustar_mk(T, tipo, igual=False):
    """ML de q01 e q10; igual=True impoe taxas iguais (ER)."""
    def neg(p):
        if igual:
            q = np.exp(p[0]); a = b = q
        else:
            a, b = np.exp(p[0]), np.exp(p[1])
        if not np.isfinite(a) or not np.isfinite(b) or a <= 0 or b <= 0:
            return 1e9
        ll = verossimilhanca(T, tipo, a, b)
        return 1e9 if not np.isfinite(ll) else -ll
    melhor = None
    for x0 in (-3.0, -1.5, 0.0, 1.5):
        p0 = [x0] if igual else [x0, x0]
        r = minimize(neg, p0, method="Nelder-Mead",
                     options={"maxiter": 2000, "xatol": 1e-6, "fatol": 1e-8})
        if melhor is None or r.fun < melhor.fun:
            melhor = r
    if igual:
        q = float(np.exp(melhor.x[0])); return q, q, -melhor.fun
    return float(np.exp(melhor.x[0])), float(np.exp(melhor.x[1])), -melhor.fun


def marginais(T, tipo, q01, q10):
    """marginal posterior per node and joint probability (parent, child)."""
    D, _ = _descida(T, tipo, q01, q10)
    s = q01 + q10
    pi = np.array([q10 / s, q01 / s]) if s > 0 else np.array([0.5, 0.5])
    U = np.zeros((T.n, 2))
    U[T.raiz] = pi
    conj = np.zeros((T.n, 2, 2))      # conj[filho, estado_pai, estado_filho]
    for i in T.preordem:
        for c in T.filhos[i]:
            irm = np.ones(2)
            for o in T.filhos[i]:
                if o != c:
                    irm *= _P(T.ramo[o], q01, q10) @ D[o]
            P = _P(T.ramo[c], q01, q10)
            base = U[i] * irm                       # [estado do pai]
            m = base[:, None] * P * D[c][None, :]   # pai x filho
            tot = m.sum()
            conj[c] = m / tot if tot > 0 else 0.0
            U[c] = (base @ P)
            mx = U[c].max()
            if mx > 0:
                U[c] /= mx
    M = U * D
    M = M / M.sum(1, keepdims=True)
    return M, conj


def asr_binaria(T, estados):
    """states: dict label -> 0, 1 or None (missing). Returns the fit."""
    tipo = np.ones((T.n, 2))
    n_obs = {0: 0, 1: 0}
    for i in range(T.n):
        if not T.folha[i]:
            continue
        e = estados.get(T.rotulo[i])
        if e in (0, 1):
            tipo[i] = [1.0, 0.0] if e == 0 else [0.0, 1.0]
            n_obs[e] += 1
    er = ajustar_mk(T, tipo, igual=True)
    ard = ajustar_mk(T, tipo, igual=False)
    lr = 2 * (ard[2] - er[2])
    p = float(chi2.sf(lr, 1)) if lr > 0 else 1.0
    usar = ard if p < 0.05 else er
    M, conj = marginais(T, tipo, usar[0], usar[1])
    ganhos = float(sum(conj[i, 0, 1] for i in range(T.n) if i != T.raiz))
    perdas = float(sum(conj[i, 1, 0] for i in range(T.n) if i != T.raiz))
    return {"n0": n_obs[0], "n1": n_obs[1],
            "q01_ER": er[0], "logL_ER": er[2],
            "q01_ARD": ard[0], "q10_ARD": ard[1], "logL_ARD": ard[2],
            "LR": lr, "p_ARD": p, "modelo": "ARD" if p < 0.05 else "ER",
            "q01": usar[0], "q10": usar[1],
            "ganhos_esperados": ganhos, "perdas_esperadas": perdas,
            "marginal": M, "conjunta": conj}


# ------------------------------------------------------------ continuo
def _vcv(T, rotulos):
    """phylogenetic covariance matrix of the requested tips."""
    prof = np.zeros(T.n)
    for i in T.preordem:
        if T.pai[i] >= 0:
            prof[i] = prof[T.pai[i]] + T.ramo[i]
    alvo = {r: i for i, r in enumerate(T.rotulo) if r in set(rotulos)}
    idx = [alvo[r] for r in rotulos]
    cam = []
    for i in idx:
        c, j = set(), i
        while j >= 0:
            c.add(j); j = T.pai[j]
        cam.append(c)
    k = len(idx)
    V = np.zeros((k, k))
    for a in range(k):
        for b in range(a, k):
            com = cam[a] & cam[b]
            V[a, b] = V[b, a] = max(prof[j] for j in com)
    return V


def lambda_pagel(V, y, X=None):
    """ML for lambda, optionally with covariates (PGLS)."""
    n = len(y)
    X = np.ones((n, 1)) if X is None else np.column_stack([np.ones(n), X])
    diag = np.diag(np.diag(V))

    def neg(p):
        lam = 1 / (1 + np.exp(-p[0]))
        C = lam * V + (1 - lam) * diag
        try:
            L = np.linalg.cholesky(C + 1e-12 * np.eye(n))
        except np.linalg.LinAlgError:
            return 1e9
        Li = np.linalg.solve(L, np.eye(n))
        Ci = Li.T @ Li
        b = np.linalg.solve(X.T @ Ci @ X, X.T @ Ci @ y)
        r = y - X @ b
        s2 = float(r.T @ Ci @ r) / n
        if s2 <= 0:
            return 1e9
        ld = 2 * np.sum(np.log(np.diag(L)))
        return 0.5 * (n * np.log(2 * np.pi * s2) + ld + n)

    melhor = None
    for x0 in (-4.0, 0.0, 4.0):
        r = minimize(neg, [x0], method="Nelder-Mead",
                     options={"maxiter": 1000, "fatol": 1e-9})
        if melhor is None or r.fun < melhor.fun:
            melhor = r
    lam = float(1 / (1 + np.exp(-melhor.x[0])))
    ll = -melhor.fun
    ll0 = -neg([-50.0])          # lambda ~ 0
    return lam, ll, ll0, float(chi2.sf(2 * (ll - ll0), 1))


def pgls(V, y, X, lam=1.0):
    """phylogenetic GLS by Cholesky (an explicit inverse is unstable when the
    tree has very short branches, which makes V ill-conditioned)."""
    from scipy.stats import t as tdist
    n = len(y)
    diag = np.diag(np.diag(V))
    C = lam * V + (1 - lam) * diag
    C = C + 1e-9 * np.trace(C) / n * np.eye(n)
    L = np.linalg.cholesky(C)
    Xd = np.column_stack([np.ones(n), np.asarray(X).reshape(n, -1)])
    Xw = np.linalg.solve(L, Xd)
    yw = np.linalg.solve(L, np.asarray(y).reshape(n))
    cov = np.linalg.inv(Xw.T @ Xw)
    b = cov @ (Xw.T @ yw)
    r = yw - Xw @ b
    gl = n - Xd.shape[1]
    s2 = float(r @ r) / gl
    se = np.sqrt(np.diag(cov) * s2)
    tv = b / se
    p = 2 * tdist.sf(np.abs(tv), gl)
    r2 = 1 - float(r @ r) / float(((yw - yw.mean()) ** 2).sum())
    return {"coef": b, "se": se, "t": tv, "p": p, "r2": r2, "gl": gl}


def estado_ancestral_bm(T, rotulos, y, nos):
    """estado ancestral sob movimento browniano (GLS) nos nos pedidos."""
    prof = np.zeros(T.n)
    for i in T.preordem:
        if T.pai[i] >= 0:
            prof[i] = prof[T.pai[i]] + T.ramo[i]
    cam = {}
    for i in range(T.n):
        c, j = set(), i
        while j >= 0:
            c.add(j); j = T.pai[j]
        cam[i] = c
    pos = {r: i for i, r in enumerate(T.rotulo) if r is not None}
    idx = [pos[r] for r in rotulos]
    k = len(idx)
    V = np.zeros((k, k))
    for a in range(k):
        for b in range(a, k):
            V[a, b] = V[b, a] = max(prof[j] for j in cam[idx[a]] & cam[idx[b]])
    V = V + 1e-9 * np.trace(V) / k * np.eye(k)
    L = np.linalg.cholesky(V)
    um = np.ones(k)
    uw = np.linalg.solve(L, um)
    yw = np.linalg.solve(L, np.asarray(y, dtype=float))
    mu = float(uw @ yw / (uw @ uw))
    alpha = np.linalg.solve(L.T, np.linalg.solve(L, np.asarray(y, float) - mu))
    out = {}
    for nome, no in nos.items():
        v = np.array([max(prof[j] for j in cam[no] & cam[i]) for i in idx])
        out[nome] = float(mu + v @ alpha)
    return out, mu
