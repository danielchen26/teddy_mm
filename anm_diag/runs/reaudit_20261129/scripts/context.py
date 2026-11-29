#!/usr/bin/env python3
"""On the owner's machine: is the knocked-out gene's token inside the 2,048 positions the encoder is given?
RNA and tokens only; names, counts and fractions are written, no protein is opened.

  python context.py --repo TEDDY_MM --ckpt TEDDY_G_70M --dir STATES_DIR --cells STATES_CELLS.tsv --states-script STATES.py --out context.json

STATES_DIR holds tokens.npz and counts_frangieh2021.npz as runs/batch2_forecast_20261125/scripts/states.py wrote them
for the cells of STATES_CELLS.tsv. For every cell: how many of its detected genes the checkpoint knows, and how many
positions it fills. For every knockout of the list: in the cells where its own gene has a count, how often that
gene's token is among the positions, and at which position.
"""
import argparse
import csv
import importlib.util
import json
from pathlib import Path

import numpy as np
import scipy.sparse as sp

STUDY = "frangieh2021"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", type=Path, required=True)
    ap.add_argument("--ckpt", type=Path, required=True)
    ap.add_argument("--dir", type=Path, required=True)
    ap.add_argument("--cells", type=Path, required=True)
    ap.add_argument("--states-script", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    spec = importlib.util.spec_from_file_location("b2_states", a.states_script)
    st = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(st)
    voc = {line.rstrip("\n"): i for i, line in enumerate(open(a.ckpt / "vocab.txt"))}
    with open(a.repo / "data" / "reference" / st.FILES[STUDY][2]) as f:
        ens_of = {r["symbol"]: r["ensembl"] for r in csv.DictReader(f)}
    c = np.load(a.dir / f"counts_{STUDY}.npz")
    genes = c["genes"].astype(str)
    X = sp.csr_matrix((c["vals"], (c["rows"].astype(np.int64), c["cols"].astype(np.int64))), shape=tuple(int(v) for v in c["shape"]), dtype=np.float32).tocsc()
    tk = np.array([voc.get(ens_of.get(s, ""), -1) for s in genes])
    T = np.load(a.dir / "tokens.npz")
    m = T["study"].astype(str) == STUDY
    tok, L, ids = T["tok"][m], T["L"][m].astype(int), T["ids"][m].astype(str)
    assert list(ids) == list(c["ids"].astype(str)), "tokens and counts are for different cells"
    rows = [l.rstrip("\n").split("\t") for l in a.cells.read_text().splitlines()[1:] if l.strip()]
    unit = {r[3]: r[2] for r in rows if r[0] == STUDY}
    u = np.array([unit[i] for i in ids])
    det = np.asarray((X[:, tk >= 0] > 0).sum(1)).ravel()
    out = {"cells": int(len(ids)), "positions": int(tok.shape[1]), "genes_the_checkpoint_knows": int((tk >= 0).sum()), "genes": int(len(genes)),
           "detected_genes_the_checkpoint_knows_per_cell": {"median": float(np.median(det)), "quartiles": [float(x) for x in np.percentile(det, [25, 75])]},
           "cells_that_fill_every_position": float((L >= tok.shape[1]).mean()), "share_of_a_cell's_detected_genes_given_to_the_encoder": {"median": float(np.median(L / np.maximum(det, 1))), "quartiles": [float(x) for x in np.percentile(L / np.maximum(det, 1), [25, 75])]},
           "knockouts": []}
    ctl = u == "control"
    for g in sorted(set(u.tolist()) - {"control"}):
        j = np.where(genes == g)[0]
        if not len(j) or tk[j[0]] < 0:
            out["knockouts"].append({"knockout": g, "its_gene_is_known_to_the_checkpoint": False})
            continue
        col = np.asarray(X[:, j[0]].todense()).ravel()
        here = tok == tk[j[0]]
        present, where = here.any(1), here.argmax(1)
        row = {"knockout": g, "its_gene_is_known_to_the_checkpoint": True}
        for name, mm in (("its cells", u == g), ("control cells", ctl)):
            d = mm & (col > 0)
            row[name] = {"cells": int(mm.sum()), "with_a_count": int(d.sum()), "of_those_the_token_is_among_the_positions": float(present[d].mean()) if d.any() else None,
                         "median_position": float(np.median(where[d & present])) if (d & present).any() else None, "one_count_cells_token_present": float(present[mm & (col == 1)].mean()) if (mm & (col == 1)).any() else None}
        out["knockouts"].append(row)
    k = [r for r in out["knockouts"] if r.get("its cells") and r["its cells"]["of_those_the_token_is_among_the_positions"] is not None]
    v = np.array([r["its cells"]["of_those_the_token_is_among_the_positions"] for r in k])
    out["summary"] = {"knockouts": len(out["knockouts"]), "whose_gene_the_checkpoint_does_not_know": sum(1 for r in out["knockouts"] if not r["its_gene_is_known_to_the_checkpoint"]),
                      "token_present_where_the_gene_has_a_count": {"median": float(np.median(v)), "quartiles": [float(x) for x in np.percentile(v, [25, 75])], "below_one_half": int((v < 0.5).sum()), "of": int(len(v))}}
    a.out.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k2: out[k2] for k2 in out if k2 != "knockouts"}, indent=1))


if __name__ == "__main__":
    main()
