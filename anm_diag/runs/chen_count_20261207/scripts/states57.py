#!/usr/bin/env python3
"""Run 57: TEDDY-G 70M's states (the gene-mean of the last layer) for the development cells of Chen 2025, on the
owner's machine. Reads RNA counts only; no epitope value is opened here.

  python states57.py --repo TEDDY_MM --ckpt TEDDY_G_70M --export EXPORT_DIR --features10x FEATURES_3.0.0.tsv.gz
                     --check-counts COUNTS.npz --check-map GENE_MAP.csv --check-states STATES.npz --out OUT_DIR
                     [--budget SECONDS]

The steps are those of batch1_round_20261123/scripts/states.py, unchanged where they can be:
  tokens   genes named by symbol are mapped to TEDDY's vocabulary through the 10x GRCh38-3.0.0 feature table, by the
           rule of tools/symbol_map_10x.py; counts per 10,000 divided by the gene medians; the 2,048 largest in order
  states   the encoder's forward pass, batches of 16 sorted by length; resumable (with --budget it stops after that
           many seconds with status 3, and the same command continues it)
  check    96 cells of chapter 1 whose states are stored are made again by the same code; above 1e-4 the script exits
           with status 2 and no state is written.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
import sys
import time
from collections import Counter
from pathlib import Path

os.environ.setdefault("PYTORCH_ENABLE_MPS_FALLBACK", "1")
import numpy as np
import scipy.sparse as sp

PAD, CHECK = 43810, 96
t0 = time.time()
say = lambda *a: print(f"[{time.time() - t0:7.1f}s]", *a, flush=True)


def symbol_map(features):
    """tools/symbol_map_10x.py: a repeated symbol keeps its first id; the k-th repeat is SYMBOL.k and SYMBOL-k."""
    seen, mp = Counter(), {}
    with gzip.open(features, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 2 or (len(p) > 2 and p[2] != "Gene Expression"):
                continue
            k = seen[p[1]]
            seen[p[1]] += 1
            for s in ([p[1]] if k == 0 else [f"{p[1]}.{k}", f"{p[1]}-{k}"]):
                mp[s] = p[0]
    return mp


def export_counts(d):
    """The exported RNA counts as cells x genes (CSR), the cell names and the gene names."""
    i = np.fromfile(d / "rna_i.bin", np.int32)
    p = np.fromfile(d / "rna_p.bin", np.int32).astype(np.int64)
    x = np.fromfile(d / "rna_x.bin", np.int32).astype(np.float32)
    genes = np.array((d / "rna_genes.txt").read_text().splitlines())
    cells = [r.split("\t")[0] for r in (d / "cells.tsv").read_text().splitlines()[1:]]
    X = sp.csc_matrix((x, i, p), shape=(len(genes), len(cells))).T.tocsr()
    return X, np.array(cells), genes


def tokens(te, X, genes, mp, voc, meds):
    ens = np.array([mp.get(s, "") for s in genes])
    tk = np.array([voc.get(e, -1) for e in ens])
    mapped = np.where(tk >= 0)[0]
    fac = np.array([1.0 / meds[e] if e in meds else 1.0 for e in ens[mapped]])
    T, L = [], []
    for s in range(0, X.shape[0], 256):
        Xm = np.ascontiguousarray(X[s:s + 256][:, mapped].toarray(), dtype=np.float32)
        t, att = te.rank_encode_official(te.official_values(Xm, fac), tk[mapped].astype(np.int64), pad_id=PAD)
        T.append(t.astype(np.int32)); L.append(att.sum(1).astype(np.int32))
    tot = float(X.sum())
    share = float(X[:, mapped].sum()) / tot if tot > 0 else None
    return np.concatenate(T), np.concatenate(L), {"genes": int(len(genes)), "genes_mapped": int(len(mapped)), "share_of_counts_mapped": share}


def forward(m, tok, lens, dev, torch, te, partial=None, deadline=None):
    n = len(lens)
    Z, done = np.zeros((n, m.d_model), np.float32), np.zeros(n, bool)
    if partial is not None and partial.exists():
        q = np.load(partial); Z, done = q["Z"], q["done"]

    def keep():
        if partial is not None:
            np.savez(partial.with_name("tmp_" + partial.name), Z=Z, done=done)
            partial.with_name("tmp_" + partial.name).rename(partial)
    order = np.argsort(-lens, kind="stable")
    with torch.inference_mode():
        for s in range(0, n, 16):
            idx = order[s:s + 16]
            if done[idx].all():
                continue
            if deadline is not None and time.time() > deadline:
                keep(); say(f"states: stopped for time, {int(done.sum())}/{n} done"); sys.exit(3)
            Lb = int(lens[idx].max())
            t = torch.from_numpy(tok[idx, :Lb].astype(np.int64)).to(dev)
            am = (torch.arange(Lb)[None, :] < torch.from_numpy(lens[idx].astype(np.int64))[:, None]).long().to(dev)
            t = torch.where(am.bool(), t, torch.full_like(t, PAD))
            h, _ = m.hidden_states(t, am, return_layer_means=True)
            Z[idx] = te.pool_hidden(h.float(), am, "gene-mean").cpu().numpy()
            done[idx] = True
            if (s // 16) % 200 == 0:
                say(f"states {s + len(idx)}/{n} on {dev}")
                if (s // 16) % 1000 == 0:
                    keep()
    keep()
    return Z


def main():
    ap = argparse.ArgumentParser()
    for k in ("repo", "ckpt", "export", "features10x", "check-counts", "check-map", "check-states", "out"):
        ap.add_argument("--" + k, type=Path, required=True)
    ap.add_argument("--budget", type=float, default=1e9)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    import importlib.util
    import torch
    spec = importlib.util.spec_from_file_location("teddy_encoder", a.repo / "teddy_mm" / "teddy_encoder.py")
    te = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(te)
    voc = {line.rstrip("\n"): i for i, line in enumerate(open(a.ckpt / "vocab.txt"))}
    meds = te.load_gene_medians(a.repo / "data" / "reference" / "teddy_gene_medians.json")
    dev = torch.device("mps" if torch.backends.mps.is_available() else "cpu")
    m = te.load_teddy(a.ckpt, dev)
    man = {"device": str(dev), "torch": torch.__version__, "numpy": np.__version__, "python": sys.version.split()[0]}
    # --- the check first: the same code on 96 cells whose states are stored
    c = np.load(a.check_counts)
    z = np.load(a.check_states)
    have = set(z["ids"].astype(str))
    ids = c["ids"].astype(str)
    pick = [k for k, i in enumerate(ids) if i in have][:CHECK]
    Xc = sp.csr_matrix((c["vals"], (c["rows"].astype(np.int64), c["cols"].astype(np.int64))), shape=tuple(int(v) for v in c["shape"]), dtype=np.float32)[pick]
    with open(a.check_map) as f:
        cmap = {r["symbol"]: r["ensembl"] for r in csv.DictReader(f)}
    tk, ln, _ = tokens(te, Xc, c["genes"].astype(str), cmap, voc, meds)
    Zc = forward(m, tk, ln, dev, torch, te)
    pos = {i: k for k, i in enumerate(z["ids"].astype(str))}
    worst = float(max(np.abs(Zc[j] - z["z_last"][pos[ids[k]]]).max() for j, k in enumerate(pick)))
    man.update(check_cells=len(pick), check_largest_difference=worst, check_passed=bool(worst <= 1e-4))
    say("check:", len(pick), "cells, largest difference", worst)
    if worst > 1e-4:
        (a.out / "states_manifest.json").write_text(json.dumps(man, indent=1) + "\n")
        sys.exit(2)
    # --- tokens of the development cells
    tf = a.out / "tokens_dev.npz"
    if not tf.exists():
        X, cells, genes = export_counts(a.export)
        tok, lens, info = tokens(te, X, genes, symbol_map(a.features10x), voc, meds)
        np.savez(a.out / "tmp_tokens_dev.npz", tok=tok, L=lens, ids=cells, info=json.dumps(info))
        (a.out / "tmp_tokens_dev.npz").rename(tf)
        say("tokens:", len(cells), "cells;", info)
    T = np.load(tf)
    tok, lens, cells = T["tok"], T["L"], T["ids"].astype(str)
    man.update(json.loads(str(T["info"])))
    # --- states
    Z = forward(m, tok, lens, dev, torch, te, a.out / "states_partial.npz", t0 + a.budget)
    np.savez_compressed(a.out / "states_dev.npz", ids=cells, z_last=Z, L=lens)
    man.update(cells=int(len(cells)), seconds=round(time.time() - t0, 1),
               cells_file_sha256=hashlib.sha256((a.export / "cells.tsv").read_bytes()).hexdigest())
    (a.out / "states_manifest.json").write_text(json.dumps(man, indent=1) + "\n")
    say("done:", len(cells), "cells")


if __name__ == "__main__":
    main()
