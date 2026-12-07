#!/usr/bin/env python3
"""Chapter 2, step 1: the lot, drawn from the table of cells alone, before any count matrix is read.

  python3 -I seal.py CELLS.csv.gz OBJECT_SHA256 > seal.json

CELLS.csv.gz is the table of cells written by tools/inspect_rds.R. A third of the knockouts (98 of 295) and a third of
the non-targeting guides (7 of 20) are closed, drawn with Python's random.Random(20261204): the knockouts first, from
their names sorted, then the guides, from theirs. Standard library only.
"""
import collections
import csv
import gzip
import hashlib
import json
import platform
import random
import sys

SEED = 20261204
CONTROL = "NTC"


def main():
    table, object_sha = sys.argv[1], sys.argv[2]
    rows = list(csv.DictReader(gzip.open(table, "rt")))
    by_gene = collections.Counter(r["PerturbedGene"] for r in rows)
    guides = collections.defaultdict(set)
    for r in rows:
        guides[r["PerturbedGene"]].add(r["gRNA"])
    knockouts = sorted(g for g in by_gene if g != CONTROL)
    controls = sorted(guides[CONTROL])
    rng = random.Random(SEED)
    closed = sorted(rng.sample(knockouts, round(len(knockouts) / 3)))
    closed_controls = sorted(rng.sample(controls, round(len(controls) / 3)))
    cells = lambda names: sum(by_gene[g] for g in names)
    ctl_cells = collections.Counter(r["gRNA"] for r in rows if r["PerturbedGene"] == CONTROL)
    out = {
        "what": "chapter 2, step 1: the lot, sealed before any count matrix is read",
        "object_sha256": object_sha,
        "table_of_cells_sha256": hashlib.sha256(open(table, "rb").read()).hexdigest(),
        "seed": SEED, "python": platform.python_version(),
        "cells": len(rows), "knockouts": len(knockouts), "control_guides": len(controls),
        "closed_knockouts": closed, "closed_control_guides": closed_controls,
        "closed_cells": cells(closed) + sum(ctl_cells[g] for g in closed_controls),
        "development_cells": cells([g for g in knockouts if g not in closed]) + sum(ctl_cells[g] for g in controls if g not in closed_controls),
    }
    json.dump(out, sys.stdout, indent=1)
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
