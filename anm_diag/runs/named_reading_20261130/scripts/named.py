#!/usr/bin/env python3
"""The reading of what a pair names, on units read before (DESIGN.md says what is asked and what was expected).

  python named.py --cells CELLS.tsv --library LIBRARY.npz --packs PACK... --states STATES... --counts COUNTS...
                  --counts-ifn COUNTS_IFN.npz

-> results/named.json (the four things measured), results/pairs.tsv (every pair)

For every unit of at least 50 cells whose RNA is at hand and every one of the 20 readouts, in the three conditions:
the measured change of the readout against the isotypes; what the named reading forecasts of it with no record
(`events.group_ratio`, `events.named`, `events.follows`); and what a readout fitted on the control cells of the other
half reads of it at the state. Nothing is fitted to an event.
"""
import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

RUN = Path(__file__).resolve().parents[1]
RUNS = RUN.parent
sys.path.insert(0, str(RUNS / "known_answer_20261127" / "scripts"))
import _ka as K  # noqa: E402  (the conditions, the halves, the declared pairs)
from anm_diag import account as AC  # noqa: E402
from anm_diag import events as EV  # noqa: E402

V = K.B3.V
COND = {"ifn": "IFNγ", "ctl": "Control", "co": "Co-culture"}
MIN_CELLS, FOUR, TWO, SEED, DRAWS = 50, 4.0, 2.0, 20261130, 2000
KINDS = ("own", "pathway", "beside an own or pathway pair", "other")


def by_path(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def cells_of(k, a, P):
    """The cells of one condition that have RNA counts and antibody counts at hand: ids, unit, raw states, count files."""
    if k == "ifn":
        L = np.load(a.library)
        ids, unit, Z = L["ids"].astype(str), np.where(L["A"] == 0, "control", L["target"].astype(str)).astype(str), L["Z"]
        files = a.counts_ifn
    else:
        t = K.B3.table(a.cells)
        m = (t["study"] == K.STUDY) & (t["condition"] == COND[k])
        ids, unit, Z, files = t["cell"][m], t["target"][m], None, a.counts
    have = set()
    for f in files:
        have.update(np.load(f)["ids"].astype(str).tolist())
    keep = np.array([i in have for i in ids]) & P.has(K.STUDY, ids)
    ids, unit = ids[keep], unit[keep]
    raw = Z[keep].astype(np.float64) if Z is not None else K.B3.States(a.states).rows(ids)
    return ids, unit, V.unit_length(raw), files


def state_reading(Z, y, ctl, first):
    """For every cell, what a readout of the state fitted on the control cells of the other half reads of y."""
    out = np.zeros(len(y))
    for h in (True, False):
        fit = np.where(ctl & (first == h))[0]
        mu = Z[fit].mean(0)
        X = (Z - mu) / AC.one_scale(Z, fit)
        th = AC.ridge(X[fit], y[fit] - y[fit].mean(), seed=SEED)
        out[first != h] = X[first != h] @ th
    return out


def change(v, m, c):
    return float(v[m].mean() - v[c].mean()), float(np.sqrt(v[m].var(ddof=1) / m.sum() + v[c].var(ddof=1) / c.sum()))


def share(rows, key):
    den = sum(r["y"] ** 2 for r in rows)
    return float(1 - sum((r["y"] - r[key]) ** 2 for r in rows) / den) if den > 0 else None


def main():
    ap = argparse.ArgumentParser()
    for name in ("cells", "library"):
        ap.add_argument("--" + name, required=True)
    for name in ("packs", "states", "counts", "counts-ifn"):
        ap.add_argument("--" + name, nargs="+", required=True)
    ap.add_argument("--reading", choices=("declared", "amended"), default="declared", help="declared: the error of the logarithm of the ratio, as the design had it. amended: the error if the event changed nothing (after the result; not a test)")
    a = ap.parse_args()
    ratio = lambda x, m, c: EV.group_ratio(float(x[m].mean()), float(x[m].var(ddof=1)), int(m.sum()), float(x[c].mean()), float(x[c].var(ddof=1)), int(c.sum()), under_no_change=a.reading == "amended")
    tag = "" if a.reading == "declared" else "_amended"
    TD = by_path("ka_teddy", RUNS / "known_answer_20261127" / "scripts" / "teddy.py")
    P = K.B3.Packs(a.packs)
    panel = V.MELANOMA
    readouts = list(panel)
    dec = K.declared()
    partners = V.PARTNERS
    rows, conditions = [], {}
    for k in ("ifn", "ctl", "co"):
        ids, unit, Z, files = cells_of(k, a, P)
        names = np.load(files[0])["genes"].astype(str).tolist()
        genes = sorted({g for _ab, gs in panel.values() for g in gs} | {g for gs in partners.values() for g in gs})
        lin = {g: np.expm1(v) for g, v in TD.gene_values(files, ids.tolist(), [g for g in genes if g in names]).items()}
        clr, log, bg = P.readouts(K.STUDY, ids, readouts)
        ctl = unit == "control"
        first = np.array([K.half(i) for i in ids])
        units = [u for u in sorted(set(unit.tolist()) - {"control"}) if (unit == u).sum() >= MIN_CELLS]
        conditions[COND[k]] = {"cells": int(len(ids)), "control_cells": int(ctl.sum()), "units": len(units), "named_genes_with_counts": sorted(lin)}
        print(COND[k], conditions[COND[k]]["cells"], "cells,", int(ctl.sum()), "control,", len(units), "units", flush=True)
        for r in readouts:
            against = log[r] - bg
            level = float(against[ctl].mean())
            sc = V.scale(log[r][ctl], bg[ctl], clr[r][ctl])
            read = state_reading(Z, against, ctl, first)
            own = [g for g in panel[r][1] if g in lin]
            x_own = sum(lin[g] for g in own) if own else None
            for u in units:
                m = unit == u
                y, se = change(against, m, ctl)
                rd = []
                if own:
                    rd.append({"what": "+".join(own), "role": "own", **ratio(x_own, m, ctl)})
                if u in partners.get(r, []) and u in lin:
                    rd.append({"what": u, "role": "partner", **ratio(lin[u], m, ctl)})
                nm = EV.named(rd)
                f_named = EV.follows(level, nm["ratio"])
                f_state = float(np.mean([read[m & (first == h)].mean() - read[ctl & (first == h)].mean() for h in (True, False) if (m & (first == h)).sum() > 1]))
                kind = "own" if r in dec.get(u, []) else ("pathway" if u in K.FIVE else ("beside an own or pathway pair" if u in dec else "other"))
                rows.append({"condition": COND[k], "event": u, "readout": r, "kind": kind, "cells": int(m.sum()), "y": y, "se": se, "errors": abs(y) / se, "level": level, "scale": sc,
                             "named": nm, "readings": rd, "f_named": f_named, "f_state": f_state, "f_both": f_named if nm["used"] is not None else f_state, "f_none": 0.0})
    # 1 and 4: the pairs that change, by kind
    changed = [r for r in rows if r["errors"] >= FOUR]
    by_kind = {}
    for kd in KINDS + ("all",):
        v = [r for r in changed if kd == "all" or r["kind"] == kd]
        by_kind[kd] = {"pairs": len(v), "events": len({(r["condition"], r["event"]) for r in v}), "the_named_reading_is_used": sum(r["named"]["used"] is not None for r in v),
                       "share_of_the_squared_change": {"named": share(v, "f_named"), "state": share(v, "f_state"), "named_where_used_else_state": share(v, "f_both")},
                       "its_part_of_the_squared_change_of_all": float(sum(r["y"] ** 2 for r in v) / sum(r["y"] ** 2 for r in changed))}
    # 2: where nothing changes
    quiet = [r for r in rows if r["errors"] < TWO]
    used = [r for r in rows if r["named"]["used"] is not None]
    nothing = {"pairs": len(rows), "the_named_reading_is_used": len(used), "used_by_kind": {kd: sum(r["kind"] == kd for r in used) for kd in KINDS},
               "pairs_under_two_errors": len(quiet), "of_those_the_named_reading_is_used": sum(r["named"]["used"] is not None for r in quiet),
               "of_those_it_forecasts_more_than_four_errors": sum(abs(r["f_named"]) > FOUR * r["se"] for r in quiet),
               "used_pairs_same_sign_as_measured": sum(np.sign(r["f_named"]) == np.sign(r["y"]) for r in used if r["f_named"] != 0),
               "used_pairs_with_a_forecast": sum(r["f_named"] != 0 for r in used),
               "squared_error_over_all_pairs": {"no_change": float(sum(r["y"] ** 2 for r in rows)), "named": float(sum((r["y"] - r["f_named"]) ** 2 for r in rows)),
                                                "state": float(sum((r["y"] - r["f_state"]) ** 2 for r in rows)), "named_where_used_else_state": float(sum((r["y"] - r["f_both"]) ** 2 for r in rows))}}
    # 3: own pairs against the class, every gene left out in turn
    own = [r for r in rows if r["kind"] == "own"]
    for r in own:
        r["above_the_background"] = bool(r["scale"] >= EV.MIN_SCALE)
        r["share_of_its_level"] = r["y"] / r["level"] if r["level"] > 0 else None
    for r in own:
        others = [q for q in own if q["event"] != r["event"] and q["above_the_background"] == r["above_the_background"]]
        if r["above_the_background"]:
            v = [q["share_of_its_level"] for q in others if q["share_of_its_level"] is not None]
            r["f_class"] = float(np.mean(v) * r["level"]) if len(v) >= 2 else None
        else:
            r["f_class"] = float(np.mean([q["y"] for q in others])) if len(others) >= 2 else None
        r["class_pairs"] = len(others)
    judged = [r for r in own if r["f_class"] is not None]
    genes = sorted({r["event"] for r in judged})
    d = {g: sum((r["y"] - r["f_class"]) ** 2 - (r["y"] - r["f_named"]) ** 2 for r in judged if r["event"] == g) for g in genes}
    rng = np.random.default_rng(SEED)
    boot = [float(np.sum([d[genes[i]] for i in rng.integers(0, len(genes), len(genes))])) for _ in range(DRAWS)]
    tot = sum(r["y"] ** 2 for r in judged)
    against_class = {"own_pairs": len(own), "judged": len(judged), "genes": len(genes), "above_the_background": sum(r["above_the_background"] for r in judged),
                     "the_named_reading_is_used": sum(r["named"]["used"] is not None for r in judged), "changed_by_four_errors": sum(r["errors"] >= FOUR for r in judged),
                     "share_of_the_squared_change": {"class": float(1 - sum((r["y"] - r["f_class"]) ** 2 for r in judged) / tot), "named": share(judged, "f_named"), "state": share(judged, "f_state")},
                     "squared_error_class_minus_named": {"value": float(sum(d.values())), "ci": [float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))], "resampled": "genes", "as_a_share_of_the_squared_change": float(sum(d.values()) / tot)},
                     "by_gene": {g: float(v) for g, v in sorted(d.items(), key=lambda kv: -kv[1])}}
    # the three names of the first part, for the own pairs that run 53 read cell by cell
    cell = {(p["condition"], p["event"], p["readout"]): max(v["carried"] for v in p["cell"].values()) for p in json.loads((RUNS / "reaudit_20261129" / "results" / "own_pairs.json").read_text())["pairs"]}
    tok = {q["knockout"]: q for q in json.loads((RUNS / "reaudit_20261129" / "results" / "context.json").read_text())["knockouts"]}
    for r in own:
        key = (r["condition"], r["event"], r["readout"])
        r["first_part"] = {"readable_from_one_cell_at_the_best_view": cell.get(key),
                           "forecast_by_the_named_reading_in_the_group": (r["f_named"] / r["y"]) if r["errors"] >= FOUR else None,
                           "token_of_the_site_given_to_the_encoder": {w: tok[r["event"]][w].get("of_those_the_token_is_among_the_positions") for w in ("its cells", "control cells")} if r["event"] in tok else None}
    out = {"rule": {"reading": a.reading, "used_at_errors": EV.NAMED_ERRORS, "units_of_at_least_cells": MIN_CELLS, "changed_at_errors": FOUR, "quiet_under_errors": TWO, "law": "log(1 + ratio * (e^level - 1)) - level; nothing fitted"},
           "conditions": conditions, "pairs": len(rows), "changed": by_kind, "where_nothing_changes": nothing, "own_pairs_against_the_class": against_class,
           "own_pairs": sorted(own, key=lambda r: -abs(r["y"])), "changed_pairs": sorted(changed, key=lambda r: -abs(r["y"]))}
    (RUN / "results" / f"named{tag}.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=float) + "\n")
    with open(RUN / "results" / f"pairs{tag}.tsv", "w") as fh:
        fh.write("condition\tevent\treadout\tkind\tcells\ty\tse\tlevel\tratio\tused\tf_named\tf_state\n")
        for r in rows:
            fh.write(f"{r['condition']}\t{r['event']}\t{r['readout']}\t{r['kind']}\t{r['cells']}\t{r['y']:.4f}\t{r['se']:.4f}\t{r['level']:.4f}\t{r['named']['ratio']:.4f}\t{r['named']['used'] or ''}\t{r['f_named']:.4f}\t{r['f_state']:.4f}\n")
    print(json.dumps({"pairs": len(rows), "changed": by_kind, "where_nothing_changes": nothing, "own_pairs_against_the_class": {k: v for k, v in against_class.items() if k != "by_gene"}}, indent=1, ensure_ascii=False, default=float))


if __name__ == "__main__":
    main()
