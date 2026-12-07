#!/usr/bin/env python3
"""Run 57: the count on the development knockouts of Chen 2025, and the gate. DESIGN.md says what is read and why.

  python count57.py --anm ANM_DIAG_DIR --units UNITS.tsv --export EXPORT_DIR --states STATES_DEV.npz --out OUT_DIR

ANM_DIAG_DIR holds the package `anm_diag` (for `account`). `judge`, `ridges`, `shares` and `share` are those of
rna_breadth_20261130/scripts/breadth.py, copied unchanged except that `judge` also takes a sparse matrix and takes the
halves it is given (here the donors). Nothing is trained. The export holds development cells only; that is checked
against UNITS.tsv before anything is read.
"""
import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

FOUR, TWO = 4.0, 2.0                       # a pair changes: four errors on all cells, two with one sign in each donor
MIN_MEAN, DETECT = 0.5, 0.01               # a judged gene (counts per 10,000 among control cells); a gene of the view
SEED, SEED_RIDGE, SEED_SVD = 20261207, 20261127, 20261125
RESAMPLES, FOLDS = 2000, 10
CHECK_PAIRS, TOLERANCE = 60, 0.02
LAMBDAS_RNA = 10.0 ** np.arange(-3, 5.01, 0.5)
ISOTYPES = {"surface-A0090-mIgG1k", "surface-A0091-mIgG2ak", "surface-A0092-mIgG2bk", "surface-A0095-rIgG2bk",
            "surface-A0236-rIgG1k", "surface-A0237-rIgG1l", "surface-A0238-rIgG2ak", "surface-A0240-rIgG2ck",
            "surface-A0241-ArmHamIgG", "intra-B0092-mIgG2b"}
OWN = {"BATF3": ["intra-HM0028-BATF3-E3K5H"], "BCL11B": ["intra-BHM0011-BCL11B"], "CCND3": ["intra-B0036-anti-Cyclin-D3"],
       "CD3E": ["surface-A0034-CD3"], "FOXP1": ["intra-HM0030-FOXP1-D35D10"],
       "FOXP3": ["intra-B1128-FOXP3", "intra-B0041-FOXP3", "intra-BHMIgG1002-FOXP3-236A-E7", "intra-BHMIgG1015-FOXP3-259D-C7"],
       "GATA3": ["intra-HM0023-GATA3-REA174"], "IKZF3": ["intra-B1187-Aiolos", "intra-B1186-mAiolos"], "IRF4": ["intra-B0249-IRF4"],
       "LCP2": ["intra-phospho-SLP-76-Ser376-E3G9U"], "MAPK1": ["intra-B1120-anti-human-ERK2", "intra-HM0025-phospho-p44-42-197G2"],
       "SLC3A2": ["surface-A0374-CD98"], "STAT5A": ["intra-BHMIgG1017-pSTAT5-Y6947"], "STAT5B": ["intra-BHMIgG1017-pSTAT5-Y6947"],
       "ZBTB7B": ["intra-HM0031-ThPOK-D9V5T"]}
SUMMARIES = ("the state", "the first yardstick", "the second yardstick", "the RNA itself")
t0 = time.time()
say = lambda *a: print(f"[{time.time() - t0:7.1f}s]", *a, flush=True)
AC = None


def half(name):
    """The halves of every earlier run (`_ka.half`)."""
    return int(hashlib.sha256(("half|" + str(name)).encode()).hexdigest(), 16) % 2 == 0


def load(a):
    rows = [r.split("\t") for r in (a.export / "cells.tsv").read_text().splitlines()]
    col = {k: j for j, k in enumerate(rows[0])}
    T = {k: np.array([r[j] for r in rows[1:]]) for k, j in col.items()}
    u = [r.split("\t") for r in a.units.read_text().splitlines()[1:]]
    dev_ko = {r[0] for r in u if r[1] == "knockout" and r[5] == "development"}
    dev_ctl = {r[0] for r in u if r[1] == "control guide" and r[5] == "development"}
    n_dev = sum(int(r[2]) for r in u if r[5] == "development")
    ctl = T["unit"] == "control"
    assert len(T["cell"]) == n_dev and set(T["unit"][~ctl]) == dev_ko and set(T["guide"][ctl]) == dev_ctl, "the export is not the development cells"
    n = len(T["cell"])
    i = np.fromfile(a.export / "rna_i.bin", np.int32)
    p = np.fromfile(a.export / "rna_p.bin", np.int32).astype(np.int64)
    x = np.fromfile(a.export / "rna_x.bin", np.int32).astype(np.float32)
    genes = np.array((a.export / "rna_genes.txt").read_text().splitlines())
    X = sp.csc_matrix((x, i, p), shape=(len(genes), n)).T.tocsr()
    E = {}
    for name in ("adt", "intra"):
        f = np.array((a.export / f"{name}_features.txt").read_text().splitlines())
        E[name] = (np.fromfile(a.export / f"{name}.bin", np.int32).reshape(n, len(f)).astype(np.float64), f)
    S = np.load(a.states)
    assert list(S["ids"].astype(str)) == list(T["cell"]), "the states are not of these cells"
    z = S["z_last"].astype(np.float64)
    Z = z / (np.linalg.norm(z, axis=1, keepdims=True) + 1e-12)                    # unit length, as runs 53 to 56
    return T, X, genes, E, Z


def proteins(E):
    """The centred log-ratio of each panel (chapter 1), isotype controls in the mean and left out as readouts."""
    P, names = [], []
    for name in ("adt", "intra"):
        V, f = E[name]
        L = np.log1p(V)
        C = L - L.mean(1, keepdims=True)
        keep = np.array([g not in ISOTYPES for g in f])
        P.append(C[:, keep]); names += list(f[keep])
    return np.concatenate(P, 1), np.array(names)


def judge(L, unit, A, units):
    """For every unit and readout: the change, its errors on all cells, and whether the two halves agree (run 54's rule).
    `breadth.judge`; L may be sparse."""
    pos = {u: 1 + j for j, u in enumerate(units)}
    pos["control"] = 0
    g = np.array([pos.get(u, -1) for u in unit])
    m = g >= 0
    M = sp.csr_matrix((np.ones(int(m.sum()), np.float32), (2 * g[m] + (~A[m]).astype(int), np.where(m)[0])), shape=(2 * (1 + len(units)), len(unit)))
    n = np.asarray(M.sum(1)).ravel().reshape(-1, 2)
    dense = (lambda v: v.toarray()) if sp.issparse(L) else np.asarray
    s1 = np.asarray(dense(M @ L), np.float64).reshape(len(n), 2, -1)
    s2 = np.asarray(dense(M @ (L.multiply(L) if sp.issparse(L) else L * L)), np.float64).reshape(len(n), 2, -1)

    def welch(nT, aT, bT, nC, aC, bC):
        mT, mC = aT / nT, aC / nC
        vT = np.maximum(bT - nT * mT ** 2, 0.0) / np.maximum(nT - 1, 1)
        vC = np.maximum(bC - nC * mC ** 2, 0.0) / np.maximum(nC - 1, 1)
        se = np.sqrt(vT / nT + vC / nC)
        d = mT - mC
        return d, np.divide(d, se, out=np.zeros_like(d), where=se > 0)
    out = []
    for h in (slice(None), 0, 1):
        tot = (lambda a: a.sum(1)) if h == slice(None) else (lambda a: a[:, h])
        out.append(welch(tot(n[1:])[:, None], tot(s1[1:]), tot(s2[1:]), tot(n[:1])[:, None], tot(s1[:1]), tot(s2[:1])))
    (d, z), (_, zA), (_, zB) = out
    four = np.abs(z) >= FOUR
    rep = four & (np.sign(zA) == np.sign(zB)) & (np.abs(zA) >= TWO) & (np.abs(zB) >= TWO)
    return d, z, four, rep, n[1:].sum(1).astype(int)


def ridges(F, T, seed, folds=5, lambdas=None):
    """`account.ridge` for every column of T at once: the same folds, the weight chosen column by column (`breadth.ridges`)."""
    lambdas = AC.LAMBDAS if lambdas is None else lambdas
    n = len(T)
    fold = np.random.default_rng(seed).permutation(n) % folds
    G, b, err = F.T @ F, F.T @ T, np.zeros((len(lambdas), T.shape[1]))
    for k in range(folds):
        m = fold == k
        w, V = np.linalg.eigh((G - F[m].T @ F[m]) / (n - m.sum()))
        c, Fv = V.T @ ((b - F[m].T @ T[m]) / (n - m.sum())), F[m] @ V
        for i, lam in enumerate(lambdas):
            err[i] += ((T[m] - Fv @ (c / (w + lam)[:, None])) ** 2).sum(0)
    w, V = np.linalg.eigh(G / n)
    lam = lambdas[err.argmin(0)]
    return V @ ((V.T @ (b / n)) / (w[:, None] + lam[None, :]))


def ridges_dual(F, T, seed, folds=5, lambdas=LAMBDAS_RNA):
    """The same ridge, folds and choice of weight, solved through the cells (F has more columns than rows).
    -> the readouts, and the weight chosen for each column."""
    n = len(T)
    fold = np.random.default_rng(seed).permutation(n) % folds
    err = np.zeros((len(lambdas), T.shape[1]))
    for k in range(folds):
        m = fold == k
        Ft, Tt, nt = F[~m], T[~m], int((~m).sum())
        w, U = np.linalg.eigh(Ft @ Ft.T / nt)
        c, Fu = U.T @ Tt / nt, (F[m] @ Ft.T) @ U
        for i, lam in enumerate(lambdas):
            err[i] += ((T[m] - Fu @ (c / (w + lam)[:, None])) ** 2).sum(0)
    w, U = np.linalg.eigh(F @ F.T / n)
    lam = lambdas[err.argmin(0)]
    return F.T @ (U @ ((U.T @ T / n) / (w[:, None] + lam[None, :]))), lam


def shares(x, Y, unit, first, events, want, seed):
    """`account.reading`'s `read` and `carried` of every wanted readout of every event, at the stage x (`breadth.shares`)."""
    ref = unit == "control"
    cols = np.unique(np.concatenate([want[u] for u in events]))
    at = {int(c): j for j, c in enumerate(cols)}
    out = {u: {"den": 0.0, "num": 0.0, "sxy": 0.0, "sxx": 0.0, "see": 0.0} for u in events}
    Yc = Y[:, cols].astype(np.float64)
    for fit in (first, ~first):
        Cf, Cs = np.where(fit & ref)[0], np.where(~fit & ref)[0]
        xs = (x - x[Cf].mean(0)) / AC.one_scale(x, Cf)
        TH = ridges(xs[Cf] - xs[Cf].mean(0), Yc[Cf] - Yc[Cf].mean(0), seed)
        xc, yCs = xs[Cs].mean(0), Yc[Cs].mean(0)
        for u in events:
            j = np.array([at[int(c)] for c in want[u]])
            Tf, Ts = np.where(fit & (unit == u))[0], np.where(~fit & (unit == u))[0]
            DS = xs[Ts].mean(0) - xc
            o = out[u]
            o["den"] = o["den"] + (Yc[np.ix_(Ts, j)].mean(0) - yCs[j])
            o["num"] = o["num"] + DS @ TH[:, j]
            F, R = np.r_[Cf, Tf], np.r_[Cs, Ts]
            arm = np.r_[np.zeros(len(Cf)), np.ones(len(Tf))]
            armR = np.r_[np.zeros(len(Cs)), np.ones(len(Ts))]
            mu = xs[F].mean(0)
            YF = Yc[np.ix_(F, j)]
            yF = YF.mean(0)
            th = ridges(xs[F] - mu, np.c_[arm - arm.mean(), YF - yF], seed)
            res = np.c_[armR - arm.mean(), Yc[np.ix_(R, j)] - yF] - (xs[R] - mu) @ th
            e = res[:, 0]
            o["sxy"] = o["sxy"] + e @ res[:, 1:]
            o["sxx"] += float(e @ e)
            o["see"] += float(((armR - armR.mean()) ** 2).sum())
    res = {}
    for u in events:
        o = out[u]
        res[u] = {"den": o["den"], "read": o["num"], "left": 2 * o["sxy"] / o["sxx"], "overlap": o["sxx"] / o["see"]}
    return res


def read_dual(R, Y, unit, first, events, want, seed):
    """`shares`' `read` for a stage with more columns than control cells (the RNA itself, R dense float32): the control
    readouts by `ridges_dual`; the means of the cells read are taken before scaling, which is the same arithmetic."""
    ref = unit == "control"
    cols = np.unique(np.concatenate([want[u] for u in events]))
    at = {int(c): j for j, c in enumerate(cols)}
    out = {u: {"den": 0.0, "read": 0.0} for u in events}
    Yc = Y[:, cols].astype(np.float64)
    lams = []
    for fit in (first, ~first):
        Cf, Cs = np.where(fit & ref)[0], np.where(~fit & ref)[0]
        F = R[Cf].astype(np.float64)
        mu, sd = F.mean(0), AC.one_scale(F, np.arange(len(Cf)))
        TH, lam = ridges_dual((F - mu) / sd, Yc[Cf] - Yc[Cf].mean(0), seed)
        lams.append(lam)
        groups = [Cs] + [np.where(~fit & (unit == u))[0] for u in events]
        M = sp.csr_matrix((np.concatenate([np.full(len(g), 1.0 / len(g)) for g in groups]),
                           (np.repeat(np.arange(len(groups)), [len(g) for g in groups]), np.concatenate(groups))), shape=(len(groups), len(unit)))
        means = np.asarray(M @ R, np.float64)
        yCs = Yc[Cs].mean(0)
        for k, u in enumerate(events):
            j = np.array([at[int(c)] for c in want[u]])
            DS = (means[1 + k] - means[0]) / sd
            out[u]["den"] = out[u]["den"] + (Yc[np.ix_(groups[1 + k], j)].mean(0) - yCs[j])
            out[u]["read"] = out[u]["read"] + DS @ TH[:, j]
    return out, np.concatenate(lams)


def share(change, forecast):
    ss = float((change ** 2).sum())
    return None if ss <= 0 else 1 - float(((change - forecast) ** 2).sum()) / ss


def svd512(R, fit_rows):
    from sklearn.decomposition import TruncatedSVD
    s = TruncatedSVD(n_components=512, algorithm="randomized", n_iter=4, random_state=SEED_SVD).fit(R[fit_rows])
    return s.transform(R).astype(np.float64)


def main():
    global AC
    ap = argparse.ArgumentParser()
    for k in ("anm", "units", "export", "states", "out"):
        ap.add_argument("--" + k, type=Path, required=True)
    a = ap.parse_args()
    sys.path.insert(0, str(a.anm))
    from anm_diag import account
    AC = account
    a.out.mkdir(parents=True, exist_ok=True)
    T, X, genes, E, Z = load(a)
    unit, donor, guide = T["unit"], T["donor"], T["guide"]
    ctl = unit == "control"
    kos = sorted(set(unit[~ctl]))
    A = donor == sorted(set(donor))[0]                                          # the halves of the rule: the donors
    first = np.array([half(c) for c in T["cell"]])                              # the halves of the readouts
    P, pnames = proteins(E)
    say("cells", len(unit), "| knockouts", len(kos), "| control cells", int(ctl.sum()), "| epitopes read", P.shape[1])
    tot = np.maximum(np.asarray(X.sum(1)).ravel(), 1.0)
    Xn = sp.diags((1e4 / tot).astype(np.float32)) @ X
    judged = np.asarray(Xn[np.where(ctl)[0]].mean(0)).ravel() >= MIN_MEAN
    G = Xn[:, np.where(judged)[0]].tocsr()
    G.data = np.log1p(G.data)
    view = np.asarray((X[np.where(ctl)[0]] > 0).mean(0)).ravel() >= DETECT
    R = np.log1p(Xn[:, np.where(view)[0]].toarray()).astype(np.float32)
    gj = genes[judged]
    del Xn
    say("genes judged", int(judged.sum()), "| genes of the view", int(view.sum()))

    # ---- what changes: genes and proteins, by the donors
    dg, zg, fg, rg, ncell = judge(G, unit, A, kos)
    dp, zp, fp, rp, _ = judge(P, unit, A, kos)
    gpos = {g: j for j, g in enumerate(gj)}
    ppos = {g: j for j, g in enumerate(pnames)}
    own_t = {u: gpos.get(u) for u in kos}
    breadth = np.array([int(rg[k].sum()) - (1 if own_t[u] is not None and rg[k, own_t[u]] else 0) for k, u in enumerate(kos)])
    # ---- the null: mock units of control guides
    gl = sorted(set(guide[ctl]))
    ci = np.where(ctl)[0]
    Gc, Pc, Ac = G[ci], P[ci], A[ci]
    mocks = []
    rng = np.random.default_rng(SEED)
    for part in range(5):
        order = list(rng.permutation(len(gl)))
        for q in range(4):
            grp = {gl[i] for i in order[3 * q:3 * q + 3]}
            uu = np.where(np.isin(guide[ci], list(grp)), "mock", "control")
            _, _, _, rgm, nm = judge(Gc, uu, Ac, ["mock"])
            _, _, _, rpm, _ = judge(Pc, uu, Ac, ["mock"])
            mocks.append({"guides": sorted(grp), "cells": int(nm[0]), "genes_moved": int(rgm[0].sum()), "protein_pairs": int(rpm[0].sum())})
    mg = max(m["genes_moved"] for m in mocks)
    broad = {u: bool(breadth[k] > mg) for k, u in enumerate(kos)}
    null_pairs = float(np.mean([m["protein_pairs"] for m in mocks]))
    null_any = float(np.mean([m["protein_pairs"] > 0 for m in mocks]))
    say("null: protein pairs per mock unit, mean", null_pairs, "| largest genes moved", mg)

    # ---- the pairs that change, their kinds
    own = {(u, ppos[e]) for u in kos for e in OWN.get(u, [])}
    want = {u: np.where(rp[k])[0] for k, u in enumerate(kos) if rp[k].any()}
    events = sorted(want)
    kind = {(u, int(c)): ("own" if (u, int(c)) in own else ("broad" if broad[u] else "other")) for u in events for c in want[u]}
    say("protein pairs that change", sum(len(v) for v in want.values()), "in", len(events), "knockouts")

    # ---- the four summaries, read by readouts fitted on control cells
    got = {}
    V1 = svd512(R, np.where(ctl)[0])
    got[SUMMARIES[0]] = shares(Z, P, unit, first, events, want, SEED_RIDGE)
    say("read: the state")
    got[SUMMARIES[1]] = shares(V1, P, unit, first, events, want, SEED_RIDGE)
    say("read: the first yardstick")
    fold = {u: int(f) for u, f in zip(kos, np.random.default_rng(SEED).permutation(len(kos)) % FOLDS)}
    got[SUMMARIES[2]], V2 = {}, {}
    for f in range(FOLDS):
        ev = [u for u in events if fold[u] == f]
        fit_rows = np.where(ctl | np.isin(unit, [u for u in kos if fold[u] != f]))[0]
        V2[f] = svd512(R, fit_rows)
        if ev:
            got[SUMMARIES[2]].update(shares(V2[f], P, unit, first, ev, want, SEED_RIDGE))
        say("read: the second yardstick, fold", f)
    got[SUMMARIES[3]], lams = read_dual(R, P, unit, first, events, want, SEED_RIDGE)
    say("read: the RNA itself")

    # ---- checks
    pick = [(u, int(c), k) for u in events for k, c in enumerate(want[u])]
    pick = [pick[i] for i in np.random.default_rng(SEED).choice(len(pick), min(CHECK_PAIRS, len(pick)), replace=False)]
    worst = {}
    for name, xs in ((SUMMARIES[0], lambda u: Z), (SUMMARIES[1], lambda u: V1), (SUMMARIES[2], lambda u: V2[fold[u]])):
        dr = dc = 0.0
        for u, c, k in pick:
            m = ctl | (unit == u)
            r = AC.reading(xs(u)[m], P[m, c], unit[m], first[m], u, draws=2, seed=SEED_RIDGE)
            g = got[name][u]
            den = float(g["den"][k])
            rd = float(g["read"][k]) / den
            ca = 1.0 if g["overlap"] < AC.MIN_OVERLAP else 1 - float(g["left"][k]) / den
            dr, dc = max(dr, abs(rd - r["shares"]["read"]["share"])), max(dc, abs(ca - r["shares"]["carried"]["share"]))
        worst[name] = {"read": dr, "carried": dc}
    sub = np.random.default_rng(SEED).choice(R.shape[1], 400, replace=False)
    Cf = np.where(first & ctl)[0]
    F = R[np.ix_(Cf, sub)].astype(np.float64)
    F = (F - F.mean(0)) / AC.one_scale(F, np.arange(len(Cf)))
    Tc = P[Cf][:, :40] - P[Cf][:, :40].mean(0)
    t1 = ridges(F, Tc, SEED_RIDGE, lambdas=LAMBDAS_RNA)
    t2, _ = ridges_dual(F, Tc, SEED_RIDGE)
    dual_vs_primal = float(np.abs(t1 - t2).max() / max(np.abs(t1).max(), 1e-12))
    checks = {"against account.reading (largest difference of the shares)": worst, "dual ridge against ridges (relative)": dual_vs_primal,
              "passed": bool(all(v["read"] <= TOLERANCE and v["carried"] <= TOLERANCE for v in worst.values()) and dual_vs_primal <= 1e-6)}
    say("checks", checks)

    # ---- per knockout and per kind
    per = {}
    for k, u in enumerate(kos):
        row = {"cells": int(ncell[k]), "genes_moved": int(breadth[k]), "broad": broad[u],
               "own_transcript": None if own_t[u] is None else {"change": float(dg[k, own_t[u]]), "errors": float(zg[k, own_t[u]])},
               "protein_pairs": [] if u not in want else [{"epitope": str(pnames[c]), "kind": kind[(u, int(c))], "change": float(dp[k, c]), "errors": float(zp[k, c])} for c in want[u]]}
        if u in want:
            den = got[SUMMARIES[0]][u]["den"]
            row["shares_read"] = {s: share(den, got[s][u]["read"]) for s in SUMMARIES}
        per[u] = row

    def pooled(sel_kind=None, units=None):
        units = events if units is None else units
        num = {s: 0.0 for s in SUMMARIES}
        car = {s: 0.0 for s in SUMMARIES[:3]}
        den2, n, ks = 0.0, 0, set()
        for u in units:
            j = np.array([kind[(u, int(c))] == sel_kind or sel_kind is None for c in want[u]])
            if not j.any():
                continue
            d = got[SUMMARIES[0]][u]["den"][j]
            den2 += float((d ** 2).sum()); n += int(j.sum()); ks.add(u)
            for s in SUMMARIES:
                num[s] += float(((got[s][u]["den"][j] - got[s][u]["read"][j]) ** 2).sum())
            for s in SUMMARIES[:3]:
                g = got[s][u]
                fc = g["den"][j] if g["overlap"] < AC.MIN_OVERLAP else g["den"][j] - g["left"][j]
                car[s] += float(((g["den"][j] - fc) ** 2).sum())
        if den2 <= 0:
            return {"pairs": 0, "knockouts": 0}
        return {"pairs": n, "knockouts": len(ks), "squared_change": den2, "read": {s: 1 - num[s] / den2 for s in SUMMARIES},
                "carried": {s: 1 - car[s] / den2 for s in SUMMARIES[:3]}}
    kinds = {k: pooled(k) for k in ("own", "broad", "other")}
    allp = pooled()

    # ---- the gate, with the knockouts resampled
    n_pairs = sum(len(v) for v in want.values())
    ks = np.array(kos)
    A_k = np.array([float((got[SUMMARIES[0]][u]["den"] ** 2).sum()) if u in want else 0.0 for u in kos])
    B_k = {s: np.array([float(((got[s][u]["den"] - got[s][u]["read"]) ** 2).sum()) if u in want else 0.0 for u in kos]) for s in SUMMARIES}
    O_k = np.array([float(sum(got[SUMMARIES[0]][u]["den"][i] ** 2 for i, c in enumerate(want[u]) if kind[(u, int(c))] == "own")) if u in want else 0.0 for u in kos])
    N_k = np.array([len(want.get(u, [])) for u in kos], float)
    rs = np.random.default_rng(SEED)
    D, G1k, G1p, G3s = [], [], [], []
    for b in range(RESAMPLES + 1):
        i = np.arange(len(kos)) if b == 0 else rs.integers(0, len(kos), len(kos))
        sa = A_k[i].sum()
        sa = sa if sa > 0 else np.nan                                           # a resample with no pair that changes
        D.append((B_k[SUMMARIES[0]][i].sum() - B_k[SUMMARIES[3]][i].sum()) / sa)
        G1k.append(((N_k[i] > 0).sum() - null_any * len(kos)) * 98 / len(kos))
        G1p.append((N_k[i].sum() - null_pairs * len(kos)) * 98 / len(kos))
        G3s.append(1 - O_k[i].sum() / sa)
    iv = lambda v: [float(np.nanpercentile(v[1:], 2.5)), float(np.nanpercentile(v[1:], 97.5))]
    gate = {"G1": {"closed_knockouts_expected": float(G1k[0]), "interval": iv(G1k), "closed_pairs_expected": float(G1p[0]), "interval_pairs": iv(G1p),
                   "holds": bool(G1k[0] >= 20 and G1p[0] >= 60)},
            "G2": {"rna_minus_state": float(D[0]), "interval": iv(D), "holds": bool(D[0] >= 0.10 and iv(D)[0] > 0)},
            "G3": {"share_not_own": float(G3s[0]), "interval": iv(G3s), "holds": bool(G3s[0] >= 0.5)}}
    gate["passes"] = bool(all(gate[g]["holds"] for g in ("G1", "G2", "G3")))
    own_tr = [r["own_transcript"] for r in per.values() if r["own_transcript"] is not None]
    out = {"run": 57, "cells": int(len(unit)), "knockouts": len(kos), "control_cells": int(ctl.sum()), "epitopes_read": int(P.shape[1]),
           "genes_judged": int(judged.sum()), "genes_of_the_view": int(view.sum()),
           "own_transcripts": {"judged": len(own_tr), "fall_at_four_errors": int(sum(r["errors"] <= -FOUR for r in own_tr))},
           "null": {"mock_units": mocks, "protein_pairs_mean": null_pairs, "share_with_a_pair": null_any, "largest_genes_moved": mg},
           "changes": {"protein_pairs": n_pairs, "knockouts_with_a_pair": len(events), "broad_knockouts": sorted(u for u in kos if broad[u])},
           "all_pairs": allp, "kinds": kinds, "gate": gate, "checks": checks,
           "rna_weights_chosen": {"at_the_top_of_the_grid": float(np.mean(lams >= LAMBDAS_RNA[-1])), "median": float(np.median(lams))},
           "seconds": round(time.time() - t0, 1)}
    (a.out / "count57.json").write_text(json.dumps(out, indent=1) + "\n")
    (a.out / "per_knockout.json").write_text(json.dumps(per, indent=1) + "\n")
    say("gate", json.dumps(gate))
    if not checks["passed"]:
        say("CHECKS FAILED: the numbers are not used")
        sys.exit(2)


if __name__ == "__main__":
    main()
