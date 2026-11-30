#!/usr/bin/env python3
"""Run 56: the strata of `breadth.py` put together, the checks against runs 53 and 54, and the outcome by DESIGN.md.

  python summary.py   ->  results/summary.json
"""
import json
from pathlib import Path

import numpy as np

RUN = Path(__file__).resolve().parents[1]
RUNS = RUN.parent
SEED, DRAWS = 20261130, 2000
Z, V, V0 = "the state", "the 512 components", "the 512 components of the control cells"
STAGES = (Z, V, V0)
CLASSES = (("3 to 9 genes", 3, 9), ("10 to 99 genes", 10, 99), ("100 genes or more", 100, 10 ** 9))
DECIDES, HALF = "10 to 99 genes", 0.5


def quart(x):
    x = np.asarray(x, float)
    return {"median": float(np.median(x)), "quartiles": [float(np.quantile(x, 0.25)), float(np.quantile(x, 0.75))], "least": float(x.min()), "most": float(x.max())}


def by_knockout(rows, stat, rng):
    """An interval for `stat(rows)` from resamples of the knockouts: a knockout with units in several conditions is drawn whole."""
    names = sorted({r["event"] for r in rows})
    groups = {n: [r for r in rows if r["event"] == n] for n in names}
    draws = []
    for _ in range(DRAWS):
        pick = rng.choice(len(names), size=len(names), replace=True)
        draws.append(stat([r for i in pick for r in groups[names[i]]]))
    return [float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))]


def spearman(a, b):
    ra, rb = np.argsort(np.argsort(a)).astype(float), np.argsort(np.argsort(b)).astype(float)
    return float(np.corrcoef(ra, rb)[0, 1])


def main():
    S = {f.stem.split("_", 1)[1]: json.loads(f.read_text()) for f in sorted((RUN / "results").glob("breadth_*.json"))}
    mel = [r for k in ("ifn", "ctl", "co") for r in S[k]["rows"]]
    thp = S["thp"]["rows"] if "thp" in S else []
    rng = np.random.default_rng(SEED)
    out = {"strata": {v["stratum"]: {q: v[q] for q in ("cells", "control_cells", "units", "genes_judged", "genes_of_the_view", "check_against_account_reading")} for v in S.values()}}

    # check: the genes each melanoma unit moves, against run 54
    c54 = {(u["condition"], u["event"]): u for u in json.loads((RUNS / "count_20261129" / "results" / "count.json").read_text())["units"]}
    same = [(r["genes_moved"] == c54[(r["condition"], r["event"])]["genes_replicated"]) and (r["breadth"] == c54[(r["condition"], r["event"])]["genes_replicated_beyond_own"]) for r in mel]
    out["check_against_run_54"] = {"units": len(mel), "units_of_run_54": len(c54), "with_the_same_numbers_of_genes": int(sum(same))}

    # check: the own transcripts, against run 53
    own = [p for k in ("ifn", "ctl", "co") for p in S[k]["own_transcripts"]]
    r53 = {(p["condition"], p["event"]): p for p in json.loads((RUNS / "reaudit_20261129" / "results" / "own_transcript.json").read_text())["pairs"] if "Z" in p}
    chk = {}
    for name, key in ((Z, "Z"), (V, "V")):
        both = [(p, r53[(p["condition"], p["event"])]) for p in own if p["stage"] == name and (p["condition"], p["event"]) in r53]
        chk[name] = {"pairs_in_both": len(both), "median_carried_here": float(np.median([a["carried"] for a, _ in both])), "median_carried_in_run_53": float(np.median([b[key]["carried"] for _, b in both])),
                     "largest_difference_carried": float(max(abs(a["carried"] - b[key]["carried"]) for a, b in both)), "largest_difference_read": float(max(abs(a["read"] - b[key]["read"]) for a, b in both))}
    out["check_against_run_53"] = {"pairs_of_run_53": len(r53), **chk}

    # the single gene: every own transcript of at least four errors
    out["single_gene"] = {"pairs": len({(p["condition"], p["event"]) for p in own}), "knockouts": len({p["event"] for p in own}),
                          "by_summary": {name: {"read": quart([p["read"] for p in own if p["stage"] == name]), "carried": quart([p["carried"] for p in own if p["stage"] == name]),
                                                "held_as_identity": int(sum(p["carried_by"] == "identity" for p in own if p["stage"] == name))} for name in STAGES}}

    # the classes of breadth
    def table(rows):
        t = {"units": len(rows), "knockouts": len({r["event"] for r in rows}), "breadth": quart([r["breadth"] for r in rows]) if rows else None, "by_summary": {}}
        for name in STAGES:
            rd, ca = [r["stages"][name]["read"] for r in rows], [r["stages"][name]["carried"] for r in rows]
            t["by_summary"][name] = {"read": quart(rd), "read_interval_of_the_median": by_knockout(rows, lambda q: float(np.median([r["stages"][name]["read"] for r in q])), rng),
                                     "carried": quart(ca), "held_as_identity": int(sum(r["stages"][name]["carried_by"] == "identity" for r in rows))}
        for a, b, label in ((V0, Z, "components_of_the_control_cells_minus_state"), (V, Z, "components_minus_state")):
            for key in ("read", "carried"):
                diff = lambda q: [r["stages"][a][key] - r["stages"][b][key] for r in q]
                t.setdefault(label, {})[key] = {"median": float(np.median(diff(rows))), "interval_of_the_median": by_knockout(rows, lambda q: float(np.median(diff(q))), rng),
                                                "mean": float(np.mean(diff(rows))), "interval_of_the_mean": by_knockout(rows, lambda q: float(np.mean(diff(q))), rng),
                                                "units_where_the_first_is_ahead": int(sum(d > 0 for d in diff(rows)))}
        return t
    read = [r for r in mel if "stages" in r]
    out["melanoma_by_breadth"] = {name: table([r for r in read if lo <= r["breadth"] <= hi]) for name, lo, hi in CLASSES}
    out["melanoma_units_not_read"] = {"that_move_no_gene": int(sum(r["breadth"] == 0 for r in mel)), "that_move_one_or_two": int(sum(0 < r["breadth"] < 3 for r in mel))}
    if thp:
        out["thp1"] = {"units": [{"event": r["event"], "cells": r["cells"], "breadth": r["breadth"], **{name: {k: r["stages"][name][k] for k in ("read", "carried", "carried_by")} for name in STAGES}} for r in thp],
                       **{k: v for k, v in table(thp).items() if k != "units"}}

    # breadth against what the state reads, over the melanoma units read
    b, y = np.array([r["breadth"] for r in read], float), np.array([r["stages"][Z]["read"] for r in read])
    out["breadth_against_read_by_the_state"] = {"units": len(read), "rank_correlation": spearman(b, y),
                                                "interval": by_knockout(read, lambda q: spearman(np.array([r["breadth"] for r in q], float), np.array([r["stages"][Z]["read"] for r in q])), rng)}

    # the outcome, by the design
    t = out["melanoma_by_breadth"][DECIDES]
    med = t["by_summary"][Z]["read"]["median"]
    d = t["components_of_the_control_cells_minus_state"]["read"]
    if med >= HALF:
        outcome = "C. Not lost: the state reads a median of 0.5 or more"
    elif d["interval_of_the_median"][0] > 0:
        outcome = "A. Lost by the state, kept by the yardstick"
    else:
        outcome = "B. Lost by both (the difference is not resolved, or the state is ahead)"
    out["outcome"] = {"class_that_decides": DECIDES, "median_read_by_the_state": med, "difference_to_the_components_of_the_control_cells": d, "by_the_design": outcome}
    (RUN / "results" / "summary.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")

    f = lambda v: "  n/a" if v is None else f"{v:+.2f}"
    print("check against run 54:", out["check_against_run_54"])
    print("check against run 53:", json.dumps(out["check_against_run_53"], ensure_ascii=False))
    print("against account.reading:", {k: v["check_against_account_reading"]["largest_difference"] for k, v in out["strata"].items()})
    print("\nthe single gene:", out["single_gene"]["pairs"], "pairs")
    for name in STAGES:
        g = out["single_gene"]["by_summary"][name]
        print(f"   {name:42s} read {f(g['read']['median'])}  carried {f(g['carried']['median'])}  identity {g['held_as_identity']}")
    for cname, t in list(out["melanoma_by_breadth"].items()) + ([("THP-1", out["thp1"])] if thp else []):
        print(f"\n{cname}: {t['units'] if isinstance(t['units'], int) else len(t['units'])} units, {t['knockouts']} knockouts, breadth median {t['breadth']['median']:.0f}")
        for name in STAGES:
            g = t["by_summary"][name]
            print(f"   {name:42s} read {f(g['read']['median'])} [{f(g['read']['quartiles'][0])}, {f(g['read']['quartiles'][1])}] interval {[round(v, 2) for v in g['read_interval_of_the_median']]}  carried {f(g['carried']['median'])}  identity {g['held_as_identity']}")
        for label in ("components_of_the_control_cells_minus_state", "components_minus_state"):
            g = t[label]["read"]
            print(f"   {label:44s} read: median {f(g['median'])} {[round(v, 2) for v in g['interval_of_the_median']]}  mean {f(g['mean'])} {[round(v, 2) for v in g['interval_of_the_mean']]}  ahead in {g['units_where_the_first_is_ahead']}")
    print("\nbreadth against read by the state:", out["breadth_against_read_by_the_state"])
    print("OUTCOME:", out["outcome"]["by_the_design"])


if __name__ == "__main__":
    main()
