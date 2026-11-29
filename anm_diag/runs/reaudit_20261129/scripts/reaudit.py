#!/usr/bin/env python3
"""A re-audit of the loop's own account, on cells read before. DESIGN.md says what is asked and what each answer means.

  python reaudit.py --part A --cells CELLS.tsv --library LIBRARY.npz --packs PACK...
  python reaudit.py --part BC --cells CELLS.tsv --library LIBRARY.npz --packs PACK... --states MEL_STATES...
                    --counts MEL_COUNTS... --counts-ifn COUNTS_IFN.npz [--only ifn ctl co]

  python reaudit.py --part E --cells CELLS.tsv --library LIBRARY.npz --packs PACK... --counts MEL_COUNTS... --counts-ifn COUNTS_IFN.npz
  python reaudit.py --part T --thp THP1_ENC.npz --counts-thp THP_COUNTS.npz

-> results/inventory.json (A), results/own_pairs.json (B), results/own_transcript.json (C),
   results/transcript_of_the_readout.json (E), results/thp1.json (T)

A  every melanoma unit read so far, 20 proteins: the pairs that change by at least four errors, by kind.
B  the own pairs: the transcript of the knocked-out gene against the protein it makes (the group), and `carried` by
   `account.reading`, unchanged, at four views of one cell (the cell).
C  the knocked-out gene's own transcript as the readout: what the 512 components and the state carry of its change.

E  every pair of the inventory whose RNA is at hand: does the transcript of the protein's own gene move with the
   protein, and how much of the protein's change would it give if protein followed transcript in proportion.
T  THP-1, the five knockouts of the development cells: what the state carries of PD-L1's change, against how many
   genes each knockout moves (does the state keep a broad change and lose a narrow one).

CELLS.tsv is the list of run 52 (every cell read so far; role `drawn` marks the 93 units of run 52, whose RNA counts
are not at hand: they enter A and not B or C).
"""
import argparse
import hashlib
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

FOUR = 4.0
COND = {"ifn": "IFNγ", "ctl": "Control", "co": "Co-culture"}


def by_path(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def conditions(cells_file, library):
    """Per condition: ids, unit ("control" or the knockout), whether the cell's RNA counts are at hand."""
    t = K.B3.table(cells_file)
    out = {}
    for k in ("ctl", "co"):
        m = (t["study"] == K.STUDY) & (t["condition"] == COND[k])
        out[k] = {"ids": t["cell"][m], "unit": t["target"][m], "rna": t["role"][m] != "drawn"}
    L = np.load(library)
    out["ifn"] = {"ids": L["ids"].astype(str), "unit": np.where(L["A"] == 0, "control", L["target"].astype(str)).astype(object).astype(str), "rna": None, "Z": L["Z"]}
    return out


def two_sample(y, m, c):
    d = float(y[m].mean() - y[c].mean())
    se = float(np.sqrt(y[m].var(ddof=1) / m.sum() + y[c].var(ddof=1) / c.sum()))
    return d, se


def part_a(a):
    C = conditions(a.cells, a.library)
    P = K.B3.Packs(a.packs)
    dec = K.declared()
    readouts = list(K.B3.PANEL[K.STUDY])
    pairs, units = [], {}
    for k, c in C.items():
        clr, _log, _bg = P.readouts(K.STUDY, c["ids"], readouts)
        ctl = c["unit"] == "control"
        names = sorted(set(c["unit"].tolist()) - {"control"})
        units[COND[k]] = {"units": len(names), "control_cells": int(ctl.sum()), "pairs": len(names) * len(readouts)}
        for u in names:
            m = c["unit"] == u
            for r in readouts:
                d, se = two_sample(clr[r], m, ctl)
                if abs(d) / se >= FOUR:
                    pairs.append({"condition": COND[k], "event": u, "readout": r, "change": d, "errors": abs(d) / se, "spreads": d / float(clr[r][ctl].std()), "cells": int(m.sum())})
    strong = {(p["condition"], p["event"]) for p in pairs if p["readout"] in dec.get(p["event"], []) or p["event"] in K.FIVE}
    for p in pairs:
        own = p["readout"] in dec.get(p["event"], [])
        p["kind"] = "own" if own else ("pathway" if p["event"] in K.FIVE else ("beside an own or pathway pair" if (p["condition"], p["event"]) in strong else "other"))
    kinds = ("own", "pathway", "beside an own or pathway pair", "other")
    tot = sum(p["spreads"] ** 2 for p in pairs)
    summary = {kd: {"pairs": sum(p["kind"] == kd for p in pairs), "events": len({(p["condition"], p["event"]) for p in pairs if p["kind"] == kd}),
                    "share_of_the_squared_change": sum(p["spreads"] ** 2 for p in pairs if p["kind"] == kd) / tot} for kd in kinds}
    by_cond = {c: {kd: sum(p["kind"] == kd and p["condition"] == c for p in pairs) for kd in kinds} for c in units}
    out = {"four_errors": FOUR, "units": units, "pairs_of_at_least_four_errors": len(pairs), "of_all_pairs": sum(v["pairs"] for v in units.values()), "by_kind": summary, "by_condition": by_cond,
           "pairs": sorted(pairs, key=lambda p: -abs(p["spreads"]))}
    (RUN / "results" / "inventory.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n")
    print(json.dumps({k: out[k] for k in ("units", "pairs_of_at_least_four_errors", "of_all_pairs", "by_kind", "by_condition")}, indent=1, ensure_ascii=False))
    print("other:", [(p["condition"][:3], p["event"], p["readout"], round(p["spreads"], 2), round(p["errors"], 1)) for p in out["pairs"] if p["kind"] == "other"])


def stratum(k, C, a, genes):
    """The cells of one condition whose RNA is at hand: V (512 components), Z, the proteins, the named genes."""
    FA = by_path("final_audit_read", RUNS / "final_audit_20261127" / "scripts" / "read.py")
    TD = by_path("ka_teddy", RUNS / "known_answer_20261127" / "scripts" / "teddy.py")
    c = C[k]
    if k == "ifn":
        have = set(np.load(a.counts_ifn[0])["ids"].astype(str).tolist())
        m = np.array([i in have for i in c["ids"]])
        raw = c["Z"][m].astype(np.float64)
        files = a.counts_ifn
    else:
        m = c["rna"]
        raw = K.B3.States(a.states).rows(c["ids"][m])
        files = a.counts
    ids, unit = c["ids"][m], c["unit"][m]
    V, n_genes = FA.input_view(files, ids, unit == "control")
    names = np.load(files[0])["genes"].astype(str).tolist()
    genes = [g for g in genes if g in names]
    G = TD.gene_values(files, ids.tolist(), genes)
    clr, log, bg = K.B3.Packs(a.packs).readouts(K.STUDY, ids, list(K.B3.PANEL[K.STUDY]))
    return {"ids": ids, "unit": unit, "first": np.array([K.half(i) for i in ids]), "V": V, "Z": K.B3.V.unit_length(raw), "G": G, "clr": clr, "log": log, "bg": bg, "genes_of_the_view": n_genes}


def read(x, y, s, u):
    m = (s["unit"] == "control") | (s["unit"] == u)
    r = AC.reading(x[m], y[m], s["unit"][m], s["first"][m], u, seed=K.SEED)
    sh = r["shares"]
    return {"change": r["change"], "errors": r["snr"], "carried": sh["carried"]["share"], "carried_ci": sh["carried"]["ci"], "read": sh["read"]["share"], "read_ci": sh["read"]["ci"], "carried_by": r["carried_by"], "cells": r["cells"]}


def part_bc(a):
    C = conditions(a.cells, a.library)
    dec = K.declared()
    B = json.loads((RUN / "results" / "own_pairs.json").read_text()) if (RUN / "results" / "own_pairs.json").exists() else {"pairs": []}
    Cc = json.loads((RUN / "results" / "own_transcript.json").read_text()) if (RUN / "results" / "own_transcript.json").exists() else {"pairs": [], "conditions": {}}
    for k in a.only:
        if COND[k] in Cc["conditions"]:
            print(COND[k], "is done"); continue
        kos = sorted(set(C[k]["unit"].tolist()) - {"control"})
        s = stratum(k, C, a, kos)
        ctl = s["unit"] == "control"
        kos = [u for u in kos if (s["unit"] == u).sum() >= 50]
        print(COND[k], "cells", len(s["ids"]), "control", int(ctl.sum()), "knockouts with RNA", len(kos), "own genes among the counted genes", len(s["G"]), flush=True)
        # C: the knocked-out gene's own transcript
        n_c = 0
        for u in kos:
            if u not in s["G"]:
                continue
            y = s["G"][u]
            m = s["unit"] == u
            d, se = two_sample(y, m, ctl)
            if se == 0:                                                  # a gene with no count in either group
                continue
            row = {"condition": COND[k], "event": u, "quick_errors": abs(d) / se}
            if abs(d) / se >= FOUR:
                rv, rz = read(s["V"], y, s, u), read(s["Z"], y, s, u)
                if rz["errors"] >= AC.MIN_SNR:
                    row.update({"change": rz["change"], "errors": rz["errors"], "cells": rz["cells"], "V": {x: rv[x] for x in ("carried", "carried_ci", "read", "read_ci", "carried_by")}, "Z": {x: rz[x] for x in ("carried", "carried_ci", "read", "read_ci", "carried_by")}})
                    n_c += 1
                    print(f"  C {COND[k]:10s} {u:9s} own transcript {rz['change']:+.3f} ({rz['errors']:4.1f}) | V carried {rv['carried']:+.2f} read {rv['read']:+.2f} | Z carried {rz['carried']:+.2f} read {rz['read']:+.2f}", flush=True)
            Cc["pairs"].append(row)
        # B: the own pairs
        for u in kos:
            for r in dec.get(u, []):
                y = s["clr"][r]
                m = s["unit"] == u
                d, se = two_sample(y, m, ctl)
                if abs(d) / se < FOUR:
                    continue
                against = s["log"][r] - s["bg"]
                row = {"condition": COND[k], "event": u, "readout": r, "change": d, "errors": abs(d) / se, "spreads": d / float(y[ctl].std()),
                       "protein_against_the_isotypes": {"control": float(against[ctl].mean()), "knockout": float(against[m].mean()), "change": float(against[m].mean() - against[ctl].mean())}}
                if u in s["G"]:
                    cp = lambda mm: float(np.expm1(s["G"][u][mm]).mean())
                    ratio = cp(m) / max(cp(ctl), 1e-12)
                    row["own_transcript"] = {"per_10000_control": cp(ctl), "per_10000_knockout": cp(m), "ratio": ratio, "log_ratio": float(np.log(max(ratio, 1e-12))),
                                             "share_of_the_protein_change_if_protein_followed_transcript": float(np.log(max(ratio, 1e-12)) / row["protein_against_the_isotypes"]["change"])}
                    g = s["G"][u][:, None]
                    views = {"the 512 components": s["V"], "the 512 components and the gene's own count": np.c_[s["V"], (g - g[ctl].mean()) / (g[ctl].std() + 1e-12) * s["V"].std()], "the gene's own count alone": g, "the state": s["Z"]}
                else:
                    views = {"the 512 components": s["V"], "the state": s["Z"]}
                row["cell"] = {name: read(x, y, s, u) for name, x in views.items()}
                B["pairs"].append(row)
                print(f"  B {COND[k]:10s} {u:7s}->{r:6s} {d:+.2f} ({row['errors']:4.1f}) | transcript ratio {row.get('own_transcript', {}).get('ratio', float('nan')):.2f} | carried: " + ", ".join(f"{n[:22]} {v['carried']:+.2f}" for n, v in row["cell"].items()), flush=True)
        Cc["conditions"][COND[k]] = {"cells": int(len(s["ids"])), "control_cells": int(ctl.sum()), "knockouts": len(kos), "pairs_read": n_c, "genes_of_the_view": s["genes_of_the_view"]}
        (RUN / "results" / "own_pairs.json").write_text(json.dumps(B, indent=1, ensure_ascii=False, default=float) + "\n")
        (RUN / "results" / "own_transcript.json").write_text(json.dumps(Cc, indent=1, ensure_ascii=False, default=float) + "\n")
        del s


def part_e(a):
    TD = by_path("ka_teddy", RUNS / "known_answer_20261127" / "scripts" / "teddy.py")
    C = conditions(a.cells, a.library)
    inv = json.loads((RUN / "results" / "inventory.json").read_text())["pairs"]
    panel = K.B3.PANEL[K.STUDY]
    genes = sorted({g for _ab, gs in panel.values() for g in gs})
    P = K.B3.Packs(a.packs)
    rows = []
    for k in ("ifn", "ctl", "co"):
        c = C[k]
        if k == "ifn":
            have = set(np.load(a.counts_ifn[0])["ids"].astype(str).tolist())
            m, files = np.array([i in have for i in c["ids"]]), a.counts_ifn
        else:
            m, files = c["rna"], a.counts
        ids, unit = c["ids"][m], c["unit"][m]
        names = np.load(files[0])["genes"].astype(str).tolist()
        G = TD.gene_values(files, ids.tolist(), [g for g in genes if g in names])
        _clr, log, bg = P.readouts(K.STUDY, ids, list(panel))
        ctl = unit == "control"
        for p in inv:
            if p["condition"] != COND[k] or (unit == p["event"]).sum() < 50:
                continue
            gs = [g for g in panel[p["readout"]][1] if g in G]
            if not gs:
                continue
            x = sum(np.expm1(G[g]) for g in gs)                          # counts per 10,000 of the protein's own gene(s)
            mm = unit == p["event"]
            d, se = two_sample(x, mm, ctl)
            ratio = float(x[mm].mean() / max(x[ctl].mean(), 1e-12))
            against = log[p["readout"]] - bg
            dp = float(against[mm].mean() - against[ctl].mean())
            rows.append({**{q: p[q] for q in ("condition", "event", "readout", "kind", "spreads", "errors")}, "genes": gs, "transcript_per_10000": {"control": float(x[ctl].mean()), "event": float(x[mm].mean())},
                         "transcript_ratio": ratio, "transcript_errors": float(d / se) if se > 0 else 0.0, "protein_change_against_the_isotypes": dp,
                         "share_if_protein_followed_transcript": float(np.log(max(ratio, 1e-12)) / dp) if dp else None})
    kinds = sorted({r["kind"] for r in rows})
    summary = {}
    for kd in kinds:
        v = [r for r in rows if r["kind"] == kd]
        num = sum(np.sign(r["protein_change_against_the_isotypes"]) * np.log(max(r["transcript_ratio"], 1e-12)) for r in v)
        den = sum(abs(r["protein_change_against_the_isotypes"]) for r in v)
        same = sum(1 for r in v if abs(r["transcript_errors"]) >= FOUR and np.sign(r["transcript_errors"]) == np.sign(r["protein_change_against_the_isotypes"]))
        summary[kd] = {"pairs": len(v), "its_own_transcript_moves_the_same_way_by_four_errors": same, "median_transcript_ratio": float(np.median([r["transcript_ratio"] for r in v])),
                       "pooled_share_if_protein_followed_transcript": float(num / den) if den else None}
    out = {"pairs_of_the_inventory_with_RNA_at_hand": len(rows), "by_kind": summary, "pairs": sorted(rows, key=lambda r: -abs(r["spreads"]))}
    (RUN / "results" / "transcript_of_the_readout.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=float) + "\n")
    print(json.dumps(summary, indent=1, ensure_ascii=False))
    for r in out["pairs"]:
        if r["kind"] in ("other", "own"):
            print(f"  {r['kind']:5s} {r['condition'][:3]} {r['event']:8s}->{r['readout']:6s} protein {r['protein_change_against_the_isotypes']:+.2f} | own transcript x{r['transcript_ratio']:.2f} ({r['transcript_errors']:+.1f} errors) | if followed: {r['share_if_protein_followed_transcript']:+.2f}")


def part_t(a):
    d = np.load(a.thp, allow_pickle=True)
    ids, unit, y = d["ids"].astype(str), d["unit"].astype(str), d["y_PDL1"].astype(float)
    c = np.load(a.counts_thp[0])
    names = c["genes"].astype(str)
    import scipy.sparse as sp
    X = sp.csr_matrix((c["vals"], (c["rows"], c["cols"])), shape=tuple(int(v) for v in c["shape"]), dtype=np.float32)
    pos = {i: j for j, i in enumerate(c["ids"].astype(str))}
    X = X[np.array([pos[i] for i in ids])]
    X = sp.diags((1e4 / np.maximum(np.asarray(X.sum(1)).ravel(), 1.0)).astype(np.float32)) @ X
    ctl = unit == "control"
    mean_ctl = np.asarray(X[ctl].mean(0)).ravel()
    keep = (mean_ctl >= K.MIN_MEAN) | (names == "CD274")
    L = np.log1p(np.asarray(X[:, keep].todense(), np.float64))
    gn = names[keep]
    first = np.array([K.half(i) for i in ids])
    out = {"cells": int(len(ids)), "control_cells": int(ctl.sum()), "genes": int(keep.sum()), "knockouts": []}
    for u in sorted(set(unit.tolist()) - {"control"}):
        m = unit == u
        z = (L[m].mean(0) - L[ctl].mean(0)) / np.sqrt(L[m].var(0, ddof=1) / m.sum() + L[ctl].var(0, ddof=1) / ctl.sum() + 1e-300)
        j = int(np.where(gn == "CD274")[0][0])
        cd = np.expm1(L[:, j])
        mm = ctl | m
        row = {"knockout": u, "cells": int(m.sum()), "genes_it_moves_by_four_errors": int((np.abs(z) >= FOUR).sum()), "genes_it_moves_by_eight_errors": int((np.abs(z) >= 8).sum()),
               "CD274_transcript_ratio": float(cd[m].mean() / cd[ctl].mean()), "CD274_transcript_errors": float(z[j])}
        for name in ("V", "Z"):
            r = AC.reading(d[name][mm].astype(np.float64), y[mm], unit[mm], first[mm], u, seed=K.SEED)
            row[name] = {"carried": r["shares"]["carried"]["share"], "carried_ci": r["shares"]["carried"]["ci"], "read": r["shares"]["read"]["share"], "carried_by": r["carried_by"]}
            row["change"], row["errors"] = r["change"], r["snr"]
        r = AC.reading(np.log1p(cd)[mm][:, None], y[mm], unit[mm], first[mm], u, seed=K.SEED)
        row["CD274_count_alone"] = {"carried": r["shares"]["carried"]["share"], "carried_ci": r["shares"]["carried"]["ci"]}
        out["knockouts"].append(row)
        print(f"  THP-1 {u:7s} PD-L1 {row['change']:+.2f} ({row['errors']:.0f} errors) | moves {row['genes_it_moves_by_four_errors']} genes (>=8: {row['genes_it_moves_by_eight_errors']}) | CD274 transcript x{row['CD274_transcript_ratio']:.2f} | carried: V {row['V']['carried']:.2f}, Z {row['Z']['carried']:.2f}, CD274 count alone {row['CD274_count_alone']['carried']:.2f}", flush=True)
    (RUN / "results" / "thp1.json").write_text(json.dumps(out, indent=1, default=float) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("A", "BC", "E", "T"), required=True)
    ap.add_argument("--cells", type=Path)
    ap.add_argument("--library", type=Path)
    ap.add_argument("--packs", type=Path, nargs="+")
    ap.add_argument("--thp", type=Path)
    ap.add_argument("--counts-thp", type=Path, nargs="+")
    ap.add_argument("--states", type=Path, nargs="+")
    ap.add_argument("--counts", type=Path, nargs="+")
    ap.add_argument("--counts-ifn", type=Path, nargs="+")
    ap.add_argument("--only", nargs="+", default=["ifn", "ctl", "co"])
    a = ap.parse_args()
    {"A": part_a, "BC": part_bc, "E": part_e, "T": part_t}[a.part](a)


if __name__ == "__main__":
    main()
