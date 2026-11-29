#!/usr/bin/env python3
"""A check added to run 54 after its count was reported: the cells that carry one guide descend from a few transduced
cells, so two random halves of a unit share clones and can agree where the knockout does nothing. Under IFN-γ the
guide of every cell is at hand. Here the null is made of non-targeting guides (a mock unit is the cells of three of
them, as a knockout has three guides), and "replicated" is also read across guides: the largest guide of a unit
against its other guides.

  python clones.py --library LIBRARY.npz --counts-ifn COUNTS_IFN.npz [--out results/clones_check.json]
"""
import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

RUN = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("count54", RUN / "scripts" / "count.py")
CN = importlib.util.module_from_spec(spec)
spec.loader.exec_module(CN)
K = CN.K

MIN_GUIDE = 40          # cells of a non-targeting guide that enters a mock unit
PER_MOCK = (3, 4)       # guides in a mock unit: three as a knockout has; four to match its number of cells
PARTITIONS = 5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--library", type=Path, required=True)
    ap.add_argument("--counts-ifn", type=Path, nargs="+", required=True)
    ap.add_argument("--out", type=Path, default=RUN / "results" / "clones_check.json")
    a = ap.parse_args()
    L = np.load(a.library)
    have = set()
    for f in a.counts_ifn:
        have |= set(np.load(f)["ids"].astype(str).tolist())
    ids = L["ids"].astype(str)
    m = np.array([i in have for i in ids])
    ids, ctl = ids[m], (L["A"][m] == 0)
    unit = np.where(ctl, "control", L["target"].astype(str)[m]).astype(object).astype(str)
    guide = np.array([g.split(";")[0] if not c else g for g, c in zip(L["guide"].astype(str)[m], ctl)])     # a control cell keeps its whole label: two guides are their own group
    A = np.array([K.half(i) for i in ids])
    n_of = lambda g, h: int(((unit == g) & (A == h)).sum())
    units = sorted(g for g in set(unit.tolist()) - {"control"} if min(n_of(g, True), n_of(g, False)) >= CN.MIN_HALF)
    rng = np.random.default_rng([CN.SEED, 54])
    nt = sorted(g for g in set(guide[ctl].tolist()) if int((guide[ctl] == g).sum()) >= MIN_GUIDE)
    mocks = []                                                   # (guides of the mock, per)
    for per in PER_MOCK:
        for _ in range(PARTITIONS):
            p = rng.permutation(nt)
            mocks += [(tuple(p[j:j + per]), per) for j in range(0, len(p) - per + 1, per)]
    # rows: control (2, random halves); per unit and per mock: 2 rows by random half, 2 rows by guide (largest guide, the others)
    rows, cols = [(~A[ctl]).astype(int)], [np.where(ctl)[0]]
    groups = [("unit", u, None) for u in units] + [("mock", g, per) for g, per in mocks]
    big = {}
    for j, (kind, name, _per) in enumerate(groups):
        c = np.where(unit == name)[0] if kind == "unit" else np.where(ctl & np.isin(guide, name))[0]
        gs, cnt = np.unique(guide[c], return_counts=True)
        top = gs[int(cnt.argmax())]
        big[j] = float(cnt.max() / cnt.sum())
        base = 2 + 4 * j
        rows += [base + (~A[c]).astype(int), base + 2 + (guide[c] != top).astype(int)]
        cols += [c, c]
    n_rows = 2 + 4 * len(groups)
    n, s1, s2, raw, genes = CN.rna_sums(a.counts_ifn, ids.tolist(), np.concatenate(rows), np.concatenate(cols), n_rows, np.where(ctl)[0])
    keep = raw / ctl.sum() >= CN.MIN_MEAN
    s1, s2 = s1[:, keep], s2[:, keep]
    names = genes[keep].tolist()
    col = {g: j for j, g in enumerate(names)}
    W = lambda t, c: CN.welch(n[t][:, None] if np.ndim(t) else n[t], s1[t], s2[t], n[c][:, None] if np.ndim(c) else n[c], s1[c], s2[c])[1]
    rec = []
    for j, (kind, name, per) in enumerate(groups):
        b = 2 + 4 * j
        tot = lambda r: (n[r].sum(), s1[r].sum(0), s2[r].sum(0))
        nT, aT, bT = tot([b, b + 1])
        nC, aC, bC = tot([0, 1])
        ref = [(n[h], s1[h], s2[h]) for h in (0, 1)]
        if kind == "mock":                                      # a mock unit is read against the control cells outside it
            nC, aC, bC = nC - nT, aC - aT, bC - bT
            ref = [(n[h] - n[b + h], s1[h] - s1[b + h], s2[h] - s2[b + h]) for h in (0, 1)]
        d, z = CN.welch(nT, aT, bT, nC, aC, bC)
        zr = [CN.welch(n[b + h], s1[b + h], s2[b + h], *ref[h])[1] for h in (0, 1)]
        zg = [CN.welch(n[b + 2 + h], s1[b + 2 + h], s2[b + 2 + h], *ref[h])[1] for h in (0, 1)] if min(n[b + 2], n[b + 3]) >= CN.MIN_HALF else None
        four = np.abs(z) >= CN.FOUR
        agree = lambda q: four & (np.sign(q[0]) == np.sign(q[1])) & (np.abs(q[0]) >= CN.TWO) & (np.abs(q[1]) >= CN.TWO)
        own = np.zeros(len(names), bool)
        if kind == "unit" and name in col:
            own[col[name]] = True
        rr, rg = agree(zr) & ~own, (agree(zg) & ~own) if zg is not None else None
        rec.append({"kind": kind, "name": name if kind == "unit" else "+".join(name), "guides": per, "cells": int(nT), "share_of_the_largest_guide": big[j],
                    "four_errors": int((four & ~own).sum()), "replicated_in_random_halves": int(rr.sum()), "replicated_across_guides": None if rg is None else int(rg.sum()),
                    "strongest_across_guides": [] if rg is None else [names[q] for q in np.argsort(-np.abs(z) * rg)[:8] if rg[q]]})
    stat = lambda R, k: {"units": len(R), "per_unit": float(np.mean([r[k] for r in R])), "median": float(np.median([r[k] for r in R])), "95th": float(np.quantile([r[k] for r in R], 0.95)), "largest": int(max(r[k] for r in R)), "total": int(sum(r[k] for r in R))}
    out = {"condition": "IFNγ", "genes": int(keep.sum()), "non_targeting_guides_of_at_least_%d_cells" % MIN_GUIDE: len(nt), "null": {}, "units": {}}
    for per in PER_MOCK:
        R = [r for r in rec if r["kind"] == "mock" and r["guides"] == per and r["replicated_across_guides"] is not None]
        out["null"][f"mock units of {per} non-targeting guides"] = {"cells_median": float(np.median([r["cells"] for r in R])), **{k: stat(R, k) for k in ("four_errors", "replicated_in_random_halves", "replicated_across_guides")}}
    five = [r for r in rec if r["kind"] == "unit" and r["name"] in K.FIVE]
    other = [r for r in rec if r["kind"] == "unit" and r["name"] not in K.FIVE and r["replicated_across_guides"] is not None]
    for nm, R in (("the five", five), ("every other knockout", other)):
        out["units"][nm] = {"cells_median": float(np.median([r["cells"] for r in R])), **{k: stat(R, k) for k in ("four_errors", "replicated_in_random_halves", "replicated_across_guides")}}
    out["every_unit"] = [r for r in rec if r["kind"] == "unit"]
    out["every_mock_unit"] = [{k: v for k, v in r.items() if k != "strongest_across_guides"} for r in rec if r["kind"] == "mock"]
    a.out.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps({k: out[k] for k in ("genes", "null", "units")}, indent=1, ensure_ascii=False))
    for r in sorted(other, key=lambda r: -r["replicated_across_guides"])[:16]:
        print(r["name"].ljust(10), "cells", r["cells"], "| four", r["four_errors"], "| random halves", r["replicated_in_random_halves"], "| across guides", r["replicated_across_guides"], "|", r["strongest_across_guides"][:6])


if __name__ == "__main__":
    main()
