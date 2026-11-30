#!/usr/bin/env python3
"""Run 56: what three summaries of a cell hold of a knockout's change of the RNA, by the breadth of the change.
DESIGN.md says what is read, what is measured and what each outcome means.

  python breadth.py --cells CELLS.tsv --library LIBRARY.npz --counts MEL_COUNTS... --counts-ifn COUNTS_IFN.npz
                    --states MEL_STATES... --thp THP1_ENC.npz --counts-thp THP_COUNTS.npz [--only ctl co ifn thp]

-> results/breadth_<stratum>.json for every stratum read; `summary.py` puts them together.

The two shares are those of `anm_diag.account.reading`, by its arithmetic, for all genes of a unit at once
(`shares`). `check` reads pairs drawn by seed with `account.reading` itself; a stratum whose two readings differ by
more than TOLERANCE is not written. Nothing is trained and no cell of a closed unit is in any file given here.
"""
import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp

RUN = Path(__file__).resolve().parents[1]
RUNS = RUN.parent
sys.path.insert(0, str(RUNS / "known_answer_20261127" / "scripts"))
import _ka as K  # noqa: E402  (the halves, the five, the study)
from anm_diag import account as AC  # noqa: E402

FOUR, TWO = 4.0, 2.0                       # a gene a unit moves: on all cells, and in each half (run 54)
MIN_HALF, MIN_MEAN = K.MIN_HALF, K.MIN_MEAN
MIN_BREADTH = 3                            # units that move fewer genes are not read as units
CHECK_PAIRS, TOLERANCE = 60, 0.02
SEED, SEED_SVD = 20261130, 20261125        # the second is the seed of the 512 components of every run before
COND = {"ctl": "Control", "co": "Co-culture", "ifn": "IFNγ", "thp": "THP-1"}
STAGES = ("the state", "the 512 components", "the 512 components of the control cells")


def by_path(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def counts_of(files, ids):
    """The counts of the listed cells, in their order; the first file that holds a cell is used. -> csr, gene names."""
    want = {i: k for k, i in enumerate(ids)}
    seen, parts, where, genes, n = np.zeros(len(ids), bool), [], np.full(len(ids), -1), None, 0
    for f in files:
        d = np.load(f)
        assert genes is None or (genes == d["genes"].astype(str)).all(), "the count files list different genes"
        genes = d["genes"].astype(str)
        k = np.array([want.get(i, -1) for i in d["ids"].astype(str)])
        take = np.where((k >= 0) & ~np.r_[seen, False][k])[0]
        if not len(take):
            continue
        X = sp.csr_matrix((d["vals"].astype(np.float32), (d["rows"].astype(np.int64), d["cols"].astype(np.int64))), shape=tuple(int(v) for v in d["shape"]))[take].tocsr()
        seen[k[take]] = True
        where[k[take]] = n + np.arange(len(take))
        parts.append(X)
        n += len(take)
        del d
    assert seen.all(), "a cell has no RNA counts in the files"
    return sp.vstack(parts).tocsr()[where].tocsr(), genes


def components(R, ctl):
    """The 512 components as every run before made them (of all cells), and those fitted on the control cells alone."""
    from sklearn.decomposition import TruncatedSVD
    svd = lambda: TruncatedSVD(n_components=512, algorithm="randomized", n_iter=4, random_state=SEED_SVD)
    V = svd().fit_transform(R).astype(np.float64)
    V0 = svd().fit(R[np.where(ctl)[0]]).transform(R).astype(np.float64)
    return V, V0


def judge(L, unit, A, units):
    """For every unit and gene: the change, its errors on all cells, and whether the two halves agree (run 54's rule)."""
    pos = {u: 1 + j for j, u in enumerate(units)}
    pos["control"] = 0
    g = np.array([pos.get(u, -1) for u in unit])
    m = g >= 0
    M = sp.csr_matrix((np.ones(int(m.sum()), np.float32), (2 * g[m] + (~A[m]).astype(int), np.where(m)[0])), shape=(2 * (1 + len(units)), len(unit)))
    n = np.asarray(M.sum(1)).ravel().reshape(-1, 2)
    s1 = np.asarray(M @ L, np.float64).reshape(len(n), 2, -1)
    s2 = np.asarray(M @ (L * L), np.float64).reshape(len(n), 2, -1)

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


def ridges(F, T, seed, folds=5):
    """`account.ridge` for every column of T at once: the same folds, the weight chosen column by column."""
    n = len(T)
    fold = np.random.default_rng(seed).permutation(n) % folds
    G, b, err = F.T @ F, F.T @ T, np.zeros((len(AC.LAMBDAS), T.shape[1]))
    for k in range(folds):
        m = fold == k
        w, V = np.linalg.eigh((G - F[m].T @ F[m]) / (n - m.sum()))
        c, Fv = V.T @ ((b - F[m].T @ T[m]) / (n - m.sum())), F[m] @ V
        for i, lam in enumerate(AC.LAMBDAS):
            err[i] += ((T[m] - Fv @ (c / (w + lam)[:, None])) ** 2).sum(0)
    w, V = np.linalg.eigh(G / n)
    lam = AC.LAMBDAS[err.argmin(0)]
    return V @ ((V.T @ (b / n)) / (w[:, None] + lam[None, :]))


def shares(x, Y, unit, first, events, want, seed):
    """`account.reading`'s `read` and `carried` of every wanted gene of every event, at the stage x.

    x: cells by 512; Y: cells by genes (log values); want: event -> columns of Y. Returns event -> {den, read, left,
    overlap}: per gene the change on the cells read (summed over the two halves, as `reading` sums it), what the
    control readout reads of it, and what the event still changes beside the stage; `overlap` as `reading` has it."""
    ref = unit == "control"
    cols = np.unique(np.concatenate([want[u] for u in events]))
    at = {int(c): j for j, c in enumerate(cols)}
    out = {u: {"den": 0.0, "num": 0.0, "sxy": 0.0, "sxx": 0.0, "see": 0.0} for u in events}
    Yc = Y[:, cols].astype(np.float64)
    for fit in (first, ~first):
        Cf, Cs = np.where(fit & ref)[0], np.where(~fit & ref)[0]
        xs = (x - x[Cf].mean(0)) / AC.one_scale(x, Cf)
        TH = ridges(xs[Cf] - xs[Cf].mean(0), Yc[Cf] - Yc[Cf].mean(0), seed)               # the control readouts (`_control_fit_`)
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


def share(change, forecast):
    ss = float((change ** 2).sum())
    return None if ss <= 0 else 1 - float(((change - forecast) ** 2).sum()) / ss


def check(xs, Y, unit, first, pairs, got):
    """The same pairs by `account.reading` itself. -> the largest differences of the two shares, by stage."""
    worst = {}
    for name, x in xs.items():
        dr = dc = 0.0
        for u, c, k in pairs:
            m = (unit == "control") | (unit == u)
            r = AC.reading(x[m], Y[m, c].astype(np.float64), unit[m], first[m], u, draws=2, seed=K.SEED)
            g = got[name][u]
            den = float(g["den"][k])
            read = float(g["read"][k]) / den
            carried = 1.0 if g["overlap"] < AC.MIN_OVERLAP else 1 - float(g["left"][k]) / den
            assert abs(r["change"] * 2 - den) < 0.25 * abs(den) + 0.05, "the change on the cells read is not the same"
            dr, dc = max(dr, abs(read - r["shares"]["read"]["share"])), max(dc, abs(carried - r["shares"]["carried"]["share"]))
        worst[name] = {"read": dr, "carried": dc}
    return worst


def stratum(k, a):
    """The cells of one stratum: ids, unit, half, the judged genes (log values), the three summaries."""
    if k == "thp":
        d = np.load(a.thp, allow_pickle=True)
        ids, unit = d["ids"].astype(str), d["unit"].astype(str)
        Z, V_before = d["Z"].astype(np.float64), d["V"].astype(np.float64)
        files, role = a.counts_thp, {u: "development" for u in set(unit.tolist())}
    else:
        C54 = by_path("count54", RUNS / "count_20261129" / "scripts" / "count.py")
        c = C54.conditions(a.cells, a.library, a.counts, a.counts_ifn)[k]
        ids, unit, role = c["ids"], c["unit"], c["role"]
        if k == "ifn":
            L = np.load(a.library)
            pos = {i: j for j, i in enumerate(L["ids"].astype(str))}
            raw = L["Z"][np.array([pos[i] for i in ids])].astype(np.float64)
        else:
            raw = K.B3.States(a.states).rows(ids)
        Z, V_before, files = K.B3.V.unit_length(raw), None, (a.counts_ifn if k == "ifn" else a.counts)
    A = np.array([K.half(i) for i in ids])
    ctl = unit == "control"
    X, genes = counts_of(files, ids.tolist())
    tot = np.maximum(np.asarray(X.sum(1)).ravel(), 1.0)
    keep_view = np.asarray((X[np.where(ctl)[0]] > 0).mean(0)).ravel() >= 0.01
    R = X[:, np.where(keep_view)[0]].tocsr().astype(np.float32)
    R.data = np.log1p(R.data / np.repeat(tot, np.diff(R.indptr)) * 1e4).astype(np.float32)
    V, V0 = components(R, ctl)
    n_view = int(R.shape[1])
    del R
    Xn = sp.diags((1e4 / tot).astype(np.float32)) @ X
    keep = np.asarray(Xn[np.where(ctl)[0]].mean(0)).ravel() >= MIN_MEAN
    L = np.log1p(np.asarray(Xn[:, np.where(keep)[0]].todense(), np.float32))
    del X, Xn
    if V_before is not None:                                   # THP-1: the components as part T of run 53 read them
        V = V_before
    return {"ids": ids, "unit": unit, "A": A, "role": role, "L": L, "genes": genes[keep], "genes_of_the_view": n_view,
            "x": {STAGES[0]: Z, STAGES[1]: V, STAGES[2]: V0}}


def read_stratum(k, a):
    t0 = time.time()
    s = stratum(k, a)
    unit, A, L, names = s["unit"], s["A"], s["L"], s["genes"]
    n = lambda g, h: int(((unit == g) & (A == h)).sum())
    units = sorted(g for g in set(unit.tolist()) - {"control"} if min(n(g, True), n(g, False)) >= MIN_HALF)
    d, z, four, rep, cells = judge(L, unit, A, units)
    col = {g: j for j, g in enumerate(names.tolist())}
    own = np.array([col.get(u, -1) for u in units])
    beyond = rep.copy()
    beyond[np.where(own >= 0)[0], own[own >= 0]] = False
    breadth = beyond.sum(1)
    print(COND[k], "| cells", len(unit), "control", int((unit == "control").sum()), "| units", len(units), "| genes judged", len(names), "| view genes", s["genes_of_the_view"],
          "| units by breadth: 0:", int((breadth == 0).sum()), "1-2:", int(((breadth > 0) & (breadth < 3)).sum()), "3-9:", int(((breadth >= 3) & (breadth < 10)).sum()),
          "10-99:", int(((breadth >= 10) & (breadth < 100)).sum()), ">=100:", int((breadth >= 100).sum()), f"| {time.time() - t0:.0f}s", flush=True)
    # what is read: the genes a unit of three or more moves, and every own transcript of at least four errors
    want, events = {}, []
    for j, u in enumerate(units):
        cols = list(np.where(beyond[j])[0]) if breadth[j] >= MIN_BREADTH else []
        if own[j] >= 0 and four[j, own[j]]:
            cols = [int(own[j])] + cols
        if cols:
            want[u] = np.array(cols, int)
            events.append(u)
    got = {}
    for name, x in s["x"].items():
        got[name] = shares(x, L, unit, A, events, want, K.SEED)
        print("  ", name, f"read for {len(events)} units | {time.time() - t0:.0f}s", flush=True)
    # the check against account.reading itself: pairs drawn by seed
    rng = np.random.default_rng([SEED, list(COND).index(k)])
    every = [(u, int(c), i) for u in events for i, c in enumerate(want[u])]
    pick = [every[i] for i in rng.choice(len(every), size=min(CHECK_PAIRS // 3, len(every)), replace=False)]
    worst = check(s["x"], L, unit, A, pick, got)
    print("   against account.reading on", len(pick), "pairs:", {n_: {q: round(v, 4) for q, v in w.items()} for n_, w in worst.items()}, f"| {time.time() - t0:.0f}s", flush=True)
    assert all(v <= TOLERANCE for w in worst.values() for v in w.values()), "the two readings differ by more than the tolerance: nothing is written"
    rows, own_rows = [], []
    for j, u in enumerate(units):
        row = {"condition": COND[k], "event": u, "role": s["role"].get(u), "cells": int(cells[j]), "genes_four_errors": int(four[j].sum()), "genes_moved": int(rep[j].sum()), "breadth": int(breadth[j])}
        if u in want:
            has_own = own[j] >= 0 and four[j, own[j]]
            for name in STAGES:
                g = got[name][u]
                by = "cells" if g["overlap"] >= AC.MIN_OVERLAP else "identity"
                left = g["left"] if by == "cells" else np.zeros_like(g["left"])
                if has_own:
                    den = float(g["den"][0])
                    own_rows.append({"condition": COND[k], "event": u, "stage": name, "errors": float(abs(z[j, own[j]])), "replicated": bool(rep[j, own[j]]), "change": den / 2,
                                     "read": float(g["read"][0]) / den, "carried": 1 - float(left[0]) / den, "carried_by": by, "overlap": float(g["overlap"])})
                if breadth[j] >= MIN_BREADTH:
                    q = slice(1, None) if has_own else slice(None)
                    den = g["den"][q]
                    row.setdefault("stages", {})[name] = {"read": share(den, g["read"][q]), "carried": share(den, den - left[q]), "carried_by": by, "overlap": float(g["overlap"]),
                                                          "squared_change": float((den ** 2).sum() / 4)}
        rows.append(row)
    out = {"stratum": COND[k], "cells": int(len(unit)), "control_cells": int((unit == "control").sum()), "units": len(units), "genes_judged": int(len(names)), "genes_of_the_view": s["genes_of_the_view"],
           "rule": {"errors": FOUR, "each_half": TWO, "cells_per_half": MIN_HALF, "gene_mean_per_10000": MIN_MEAN, "least_breadth_read": MIN_BREADTH},
           "check_against_account_reading": {"pairs": len(pick), "tolerance": TOLERANCE, "largest_difference": worst}, "rows": rows, "own_transcripts": own_rows}
    (RUN / "results" / f"breadth_{k}.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    print("   written |", f"{time.time() - t0:.0f}s", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", type=Path, required=True)
    ap.add_argument("--library", type=Path, required=True)
    ap.add_argument("--counts", type=Path, nargs="+", required=True)
    ap.add_argument("--counts-ifn", type=Path, nargs="+", required=True)
    ap.add_argument("--states", type=Path, nargs="+", required=True)
    ap.add_argument("--thp", type=Path)
    ap.add_argument("--counts-thp", type=Path, nargs="+")
    ap.add_argument("--only", nargs="+", default=["ifn", "ctl", "co", "thp"], choices=list(COND))
    a = ap.parse_args()
    for k in a.only:
        read_stratum(k, a)


if __name__ == "__main__":
    main()
