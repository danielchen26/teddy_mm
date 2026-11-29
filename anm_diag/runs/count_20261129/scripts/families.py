"""Which of the broad knockouts of the count look alike — a tally on results/count.json, no data read.

Asked on 29 November, when the three steps proposed after the count were audited again: could a rule that finds
types among events be tried on the broad knockouts of this library? This tally says how many events there are to
type, and how many groups of events moving the same genes exist to be found.

Two units of the same condition are *alike* when they share at least SHARE of their strongest replicated genes
(count.json keeps up to ten per unit). A *family* is a set of units connected by alike pairs, of at least two
different knockouts. The five knockouts of the IFN-γ pathway are left out: they are one family by construction.
"""
import argparse, collections, itertools, json, pathlib

FIVE = {"IFNGR1", "IFNGR2", "JAK1", "JAK2", "STAT1"}
AT_LEAST = 4   # replicated genes beyond the unit's own transcript
SHARE = 3      # strongest genes two units must share to be alike


def families(units):
    keep = [u for u in units if u["event"] not in FIVE and u["genes_replicated_beyond_own"] >= AT_LEAST]
    parent = list(range(len(keep)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    pairs = []
    for i, j in itertools.combinations(range(len(keep)), 2):
        a, b = keep[i], keep[j]
        if a["condition"] != b["condition"] or a["event"] == b["event"]:
            continue
        shared = sorted(set(a["strongest_genes_beyond_own"]) & set(b["strongest_genes_beyond_own"]))
        if len(shared) >= SHARE:
            pairs.append({"condition": a["condition"], "events": [a["event"], b["event"]], "shared": shared})
            parent[find(i)] = find(j)
    groups = collections.defaultdict(list)
    for i in range(len(keep)):
        groups[find(i)].append(i)
    fams = []
    for members in groups.values():
        events = sorted({keep[i]["event"] for i in members})
        if len(events) < 2:
            continue
        genes = collections.Counter(g for i in members for g in keep[i]["strongest_genes_beyond_own"])
        common = [g for g, n in genes.most_common() if n >= 2]
        fams.append({"condition": keep[members[0]]["condition"], "events": events,
                     "genes_in_at_least_two": common,
                     "mitochondrial_among_them": sum(g.startswith("MT-") for g in common)})
    by_cond = collections.Counter(u["condition"] for u in keep)
    return {"rule": {"replicated_genes_beyond_own_at_least": AT_LEAST, "strongest_genes_shared_at_least": SHARE,
                     "the_five_left_out": sorted(FIVE)},
            "units_to_type": len(keep), "knockouts_to_type": len({u["event"] for u in keep}),
            "units_by_condition": dict(by_cond),
            "units": [{"condition": u["condition"], "event": u["event"], "cells": u["cells"],
                       "replicated_genes_beyond_own": u["genes_replicated_beyond_own"],
                       "strongest": u["strongest_genes_beyond_own"]}
                      for u in sorted(keep, key=lambda u: -u["genes_replicated_beyond_own"])],
            "alike_pairs": pairs, "families": sorted(fams, key=lambda f: -len(f["events"]))}


if __name__ == "__main__":
    here = pathlib.Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser()
    ap.add_argument("--count", default=str(here / "results" / "count.json"))
    ap.add_argument("--out", default=str(here / "results" / "families.json"))
    a = ap.parse_args()
    out = families(json.load(open(a.count))["units"])
    json.dump(out, open(a.out, "w"), indent=1, ensure_ascii=False)
    print(out["units_to_type"], "units,", out["knockouts_to_type"], "knockouts;", out["units_by_condition"])
    for f in out["families"]:
        print("  family", f["condition"], f["events"], f["genes_in_at_least_two"][:12], "MT:", f["mitochondrial_among_them"])
    print("  alike pairs:", len(out["alike_pairs"]))
