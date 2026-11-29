#!/usr/bin/env python3
"""Run 54: how many (event, readout) pairs can be judged, and of which kind. DESIGN.md says what is counted and why.

  python count.py --cells CELLS.tsv --library LIBRARY.npz --counts MEL_COUNTS... --counts-ifn COUNTS_IFN.npz
                  --packs PACK... [--out results/count.json]

CELLS.tsv is the list of run 52 (every melanoma cell read so far, with its role). Nothing is trained and no cell of a
closed unit is in any file this script is given: the closed units enter by their number alone.
"""
import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

RUN = Path(__file__).resolve().parents[1]
RUNS = RUN.parent
sys.path.insert(0, str(RUNS / "known_answer_20261127" / "scripts"))
import _ka as K  # noqa: E402  (the conditions, the halves, the five, the declared pairs)

FOUR, TWO = 4.0, 2.0                      # a pair that can be judged; what each half has to show for "replicated"
MIN_HALF = K.MIN_HALF                     # cells of a unit in each half
MIN_MEAN = K.MIN_MEAN                     # a gene: mean counts per 10,000 among the control cells of the condition
PARTITIONS = 5                            # of the control cells into mock units
SEED, DRAWS = 20261129, 2000
COND = {"ctl": "Control", "co": "Co-culture", "ifn": "IFNγ"}
SIZES = {"1.5": float(np.log(1.5)), "2": float(np.log(2.0))}


def by_path(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def conditions(cells_file, library, files, files_ifn):
    """Per condition, the cells whose RNA is at hand: ids, unit, half, and the role of every unit."""
    t = K.B3.table(cells_file)
    have = set()
    for f in files:
        have |= set(np.load(f)["ids"].astype(str).tolist())
    out = {}
    for k in ("ctl", "co"):
        m = (t["study"] == K.STUDY) & (t["condition"] == COND[k])
        m &= np.array([i in have for i in t["cell"]])
        role = {}
        for u, r in zip(t["target"][m], t["role"][m]):
            role.setdefault(str(u), set()).add(str(r))
        out[k] = {"ids": t["cell"][m].astype(str), "unit": t["target"][m].astype(str), "role": {u: "+".join(sorted(r)) for u, r in role.items()}}
    L = np.load(library)
    have = set()
    for f in files_ifn:
        have |= set(np.load(f)["ids"].astype(str).tolist())
    ids = L["ids"].astype(str)
    m = np.array([i in have for i in ids])
    unit = np.where(L["A"] == 0, "control", L["target"].astype(str)).astype(object).astype(str)
    out["ifn"] = {"ids": ids[m], "unit": unit[m], "role": {u: "library" for u in set(unit[m].tolist())}}
    for c in out.values():
        assert len(set(c["ids"].tolist())) == len(c["ids"])
        c["A"] = np.array([K.half(i) for i in c["ids"]])
    return out


def layout(c, rng):
    """The rows of one condition: the control cells, the units, and the mock units. -> units, mock sizes, memberships (row, cell)."""
    A, unit = c["A"], c["unit"]
    n = lambda g, h: int(((unit == g) & (A == h)).sum())
    units = sorted(g for g in set(unit.tolist()) - {"control"} if min(n(g, True), n(g, False)) >= MIN_HALF)
    pos = {u: 1 + j for j, u in enumerate(units)}
    pos["control"] = 0
    g = np.array([pos.get(u, -1) for u in unit])
    rows, cols = [2 * g[g >= 0] + (~A[g >= 0]).astype(int)], [np.where(g >= 0)[0]]
    size = int(np.median([int((unit == u).sum()) for u in units]))
    ctl = np.where(unit == "control")[0]
    per = len(ctl) // size
    n_real = 1 + len(units)
    for r in range(PARTITIONS):
        p = rng.permutation(ctl)[:per * size]
        j = n_real + r * per + np.arange(per * size) // size
        rows.append(2 * j + (~A[p]).astype(int))
        cols.append(p)
    return units, per, size, np.concatenate(rows), np.concatenate(cols), 2 * (n_real + PARTITIONS * per)


def rna_sums(files, ids, rows, cols, n_rows, ctl):
    """By row: the number of cells and the sums and sums of squares of log(1 + counts per 10,000) of every gene; and the
    sum of the counts per 10,000 themselves over the control cells `ctl`. The first file that holds a cell is used."""
    want = {i: k for k, i in enumerate(ids)}
    seen = np.zeros(len(ids), bool)
    M = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_rows, len(ids)))
    C = sp.csr_matrix((np.ones(len(ctl)), (np.zeros(len(ctl), int), ctl)), shape=(1, len(ids)))
    s1 = s2 = raw = genes = None
    for f in files:
        d = np.load(f)
        assert genes is None or (genes == d["genes"].astype(str)).all(), "the count files list different genes"
        genes = d["genes"].astype(str)
        fid = d["ids"].astype(str)
        k = np.array([want.get(i, -1) for i in fid])
        take = np.where((k >= 0) & ~np.r_[seen, False][k])[0]
        if not len(take):
            continue
        X = sp.csr_matrix((d["vals"], (d["rows"], d["cols"])), shape=tuple(int(v) for v in d["shape"]), dtype=np.float32)
        del d
        tot = np.maximum(np.asarray(X.sum(1)).ravel(), 1.0)
        X = (sp.diags((1e4 / tot).astype(np.float32)) @ X)[take].tocsr()
        seen[k[take]] = True
        Mf, Cf = M[:, k[take]], C[:, k[take]]
        r = np.asarray((Cf @ X).todense(), np.float64).ravel()
        X.data = np.log1p(X.data)
        a = np.asarray((Mf @ X).todense(), np.float64)
        X.data = X.data ** 2
        b = np.asarray((Mf @ X).todense(), np.float64)
        s1, s2, raw = (a, b, r) if s1 is None else (s1 + a, s2 + b, raw + r)
        del X, Mf, Cf
        print("   ", Path(f).name, len(take), "cells", flush=True)
    assert seen[np.unique(cols)].all(), "a cell of a row has no RNA counts in the files"
    n = np.asarray(M.sum(1)).ravel()
    return n, s1, s2, raw, genes


def welch(nT, s1T, s2T, nC, s1C, s2C):
    """The change of the mean and the change in its errors, as `account.reading` takes them (variances with n - 1)."""
    mT, mC = s1T / nT, s1C / nC
    vT = np.maximum(s2T - nT * mT ** 2, 0.0) / np.maximum(nT - 1, 1)
    vC = np.maximum(s2C - nC * mC ** 2, 0.0) / np.maximum(nC - 1, 1)
    se = np.sqrt(vT / nT + vC / nC)
    d = mT - mC
    return d, np.divide(d, se, out=np.zeros_like(d), where=se > 0)


def judge(n, s1, s2, n_real, per):
    """For the units and the mock units of a condition: change, errors over all cells, and whether the halves agree.
    n: (rows, 2); s1, s2: (rows, 2, readouts). A unit is read against the control cells; a mock unit against the
    control cells that are not in it. Halves are read against the control cells of the same half."""
    def one(j, minus):
        out = []
        for h in (slice(None), 0, 1):
            tot = lambda a: a.sum(1) if h == slice(None) else a[:, h]
            nT, aT, bT = tot(n[j])[:, None], tot(s1[j]), tot(s2[j])
            nC, aC, bC = tot(n[:1])[:, None], tot(s1[:1]), tot(s2[:1])
            if minus:
                nC, aC, bC = nC - nT, aC - aT, bC - bT
            out.append(welch(nT, aT, bT, nC, aC, bC))
        (d, z), (_, zA), (_, zB) = out
        four = np.abs(z) >= FOUR
        rep = four & (np.sign(zA) == np.sign(zB)) & (np.abs(zA) >= TWO) & (np.abs(zB) >= TWO)
        return d, z, four, rep
    real = one(slice(1, n_real), False)
    mock = one(slice(n_real, n_real + PARTITIONS * per), True)
    return real, mock


def boot(x, k, rng):
    """k units like those of x: the expected sum, and the middle 95% of the sums of k units drawn from x."""
    x = np.asarray(x, float)
    s = rng.choice(x, size=(DRAWS, k), replace=True).sum(1)
    return {"expected": float(k * x.mean()), "interval": [float(np.quantile(s, 0.025)), float(np.quantile(s, 0.975))]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", type=Path, required=True)
    ap.add_argument("--library", type=Path, required=True)
    ap.add_argument("--counts", type=Path, nargs="+", required=True)
    ap.add_argument("--counts-ifn", type=Path, nargs="+", required=True)
    ap.add_argument("--packs", type=Path, nargs="+", required=True)
    ap.add_argument("--out", type=Path, default=RUN / "results" / "count.json")
    a = ap.parse_args()
    C = conditions(a.cells, a.library, a.counts, a.counts_ifn)
    packs = K.B3.Packs(a.packs)
    panel = list(K.B3.PANEL[K.STUDY])
    declared = K.declared()
    closed = json.loads((RUNS / "head_correction_20261128" / "results" / "units.json").read_text())["kept_closed"]["units"]
    n_closed = {k: sum(1 for u in closed if u.endswith("| " + COND[k])) for k in ("ctl", "co")}
    seen53 = {(p["condition"], p["event"]): p["quick_errors"] for p in json.loads((RUNS / "reaudit_20261129" / "results" / "own_transcript.json").read_text())["pairs"]}
    out = {"rule": {"errors": FOUR, "each_half": TWO, "cells_per_half": MIN_HALF, "gene_mean_per_10000": MIN_MEAN, "partitions": PARTITIONS, "seed": SEED},
           "conditions": {}, "units": [], "closed_units": n_closed}
    check = []
    for k, c in C.items():
        rng = np.random.default_rng([SEED, list(COND).index(k)])
        units, per, size, rows, cols, n_rows = layout(c, rng)
        n_real = 1 + len(units)
        print(COND[k], len(units), "units,", len(c["ids"]), "cells, control", int((c["unit"] == "control").sum()), "| mock units", PARTITIONS * per, "of", size, "cells", flush=True)
        n, s1, s2, raw, genes = rna_sums(a.counts_ifn if k == "ifn" else a.counts, c["ids"].tolist(), rows, cols, n_rows, np.where(c["unit"] == "control")[0])
        keep = raw / (c["unit"] == "control").sum() >= MIN_MEAN
        names = genes[keep]
        col = {g: j for j, g in enumerate(names.tolist())}
        sh = (n_rows // 2, 2)
        (d, z, four, rep), (_dm, _zm, four_m, rep_m) = judge(n.reshape(sh), s1[:, keep].reshape(*sh, -1), s2[:, keep].reshape(*sh, -1), n_real, per)
        # the proteins of the same cells, by the same rows
        clr, _log, _bg = packs.readouts(K.STUDY, c["ids"], panel)
        P = np.array([clr[r] for r in panel]).T
        M = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_rows, len(c["ids"])))
        (dp, zp, four_p, rep_p), (_d, _z, four_pm, rep_pm) = judge(n.reshape(sh), np.asarray(M @ P).reshape(*sh, -1), np.asarray(M @ (P * P)).reshape(*sh, -1), n_real, per)
        own = np.array([col.get(u, -1) for u in units])
        is_own = np.zeros(z.shape, bool)
        is_own[np.where(own >= 0)[0], own[own >= 0]] = True
        five = np.array([u in K.FIVE for u in units])
        kind = {"own": is_own, "pathway": five[:, None] & ~is_own, "other": ~five[:, None] & ~is_own}
        own_p = np.array([[r in declared.get(u, ()) for r in panel] for u in units])
        kind_p = {"own": own_p, "pathway": five[:, None] & ~own_p, "other": ~five[:, None] & ~own_p}
        big = {s: np.abs(d) >= v for s, v in SIZES.items()}
        tab = lambda kd, f4, rp, sz=None: {q: {"pairs": int(m.sum()), "four_errors": int((f4 & m).sum()), "replicated": int((rp & m).sum()),
                                               **({f"replicated_and_by_{s}": int((rp & m & b).sum()) for s, b in sz.items()} if sz else {})} for q, m in kd.items()}
        beyond = (rep & ~is_own).sum(1)
        null = {"mock_units": int(PARTITIONS * per), "cells_per_mock_unit": size,
                "genes": {"four_errors_per_unit": float(four_m.sum(1).mean()), "replicated_per_unit": float(rep_m.sum(1).mean()), "replicated_largest": int(rep_m.sum(1).max()),
                          "replicated_95th": float(np.quantile(rep_m.sum(1), 0.95)), "four_errors_largest": int(four_m.sum(1).max())},
                "proteins": {"four_errors_per_unit": float(four_pm.sum(1).mean()), "replicated_per_unit": float(rep_pm.sum(1).mean()), "replicated_largest": int(rep_pm.sum(1).max())}}
        broad = beyond > null["genes"]["replicated_largest"]
        out["conditions"][COND[k]] = {"units": len(units), "cells": int(len(c["ids"])), "control_cells": int((c["unit"] == "control").sum()), "genes": int(keep.sum()),
                                      "genes_by_kind": tab(kind, four, rep, big), "proteins_by_kind": tab(kind_p, four_p, rep_p), "null": null,
                                      "broad_events": [units[j] for j in np.where(broad)[0]], "replicated_pairs_beyond_own_in_the_ten_largest_units": int(np.sort(beyond)[-10:].sum()),
                                      "replicated_pairs_beyond_own": int(beyond.sum())}
        for j, u in enumerate(units):
            top = np.argsort(-np.abs(z[j]) * (rep[j] & ~is_own[j]))[:8]
            out["units"].append({"condition": COND[k], "event": u, "role": c["role"][u], "cells": int(n.reshape(sh)[1 + j].sum()),
                                 "genes_four_errors": int(four[j].sum()), "genes_replicated": int(rep[j].sum()), "genes_replicated_beyond_own": int(beyond[j]),
                                 "own_transcript": None if own[j] < 0 else {"change": float(d[j, own[j]]), "errors": float(abs(z[j, own[j]])), "replicated": bool(rep[j, own[j]])},
                                 "proteins_four_errors": [panel[q] for q in np.where(four_p[j])[0]], "proteins_replicated": [panel[q] for q in np.where(rep_p[j])[0]],
                                 "broad": bool(broad[j]), "strongest_genes_beyond_own": [names[q] for q in top if rep[j, q] and not is_own[j, q]]})
            if (COND[k], u) in seen53 and own[j] >= 0:
                check.append((seen53[(COND[k], u)], float(abs(z[j, own[j]]))))
        del s1, s2
    # the script against run 53: the errors of the own transcripts it read
    x, y = np.array(check).T
    out["check_against_run_53"] = {"own_transcripts_of_run_53_found_here": int(len(x)), "of_at_least_four_errors_there": int((x >= FOUR).sum()), "of_at_least_four_errors_here": int((y >= FOUR).sum()),
                                   "largest_difference_of_the_errors": float(np.abs(x - y).max()), "agree_on_four_errors": int(((x >= FOUR) == (y >= FOUR)).sum())}
    # what the closed units are expected to hold, from units drawn by lot from the same pool; no closed unit is read
    rng = np.random.default_rng(SEED)
    exp = {}
    for k in ("ctl", "co"):
        nm = out["conditions"][COND[k]]["null"]["genes"]["replicated_per_unit"]
        for sample, role in (("the 93 units of run 52 (the other half of the same lot)", "drawn"), ("the units of the final audit (drawn by lot on 22 November)", "event")):
            U = [u for u in out["units"] if u["condition"] == COND[k] and u["role"] == role]
            if not U:
                continue
            exp.setdefault(COND[k], {})[sample] = {
                "units": len(U), "closed_units": n_closed[k],
                "own_transcripts_replicated": boot([bool(u["own_transcript"] and u["own_transcript"]["replicated"]) for u in U], n_closed[k], rng),
                "gene_pairs_beyond_own_replicated": boot([u["genes_replicated_beyond_own"] for u in U], n_closed[k], rng),
                "gene_pairs_beyond_own_replicated_above_the_null": boot([u["genes_replicated_beyond_own"] - nm for u in U], n_closed[k], rng),
                "broad_events": boot([u["broad"] for u in U], n_closed[k], rng),
                "protein_pairs_replicated": boot([len(u["proteins_replicated"]) for u in U], n_closed[k], rng)}
    out["expected_in_the_closed_units"] = exp
    a.out.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    for kc, v in out["conditions"].items():
        print("\n" + kc, "| units", v["units"], "| genes", v["genes"], "| null per unit: four", round(v["null"]["genes"]["four_errors_per_unit"], 2), "replicated", round(v["null"]["genes"]["replicated_per_unit"], 2), "largest", v["null"]["genes"]["replicated_largest"])
        for q, r in v["genes_by_kind"].items():
            print("   genes", q.ljust(8), r)
        for q, r in v["proteins_by_kind"].items():
            print("   proteins", q.ljust(8), r)
        print("   broad events:", v["broad_events"])
    print("\ncheck against run 53:", out["check_against_run_53"])
    print(json.dumps(exp, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
