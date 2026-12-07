"""Exploratory, after run 57: how much of `carried` comes from the identity convention (overlap < 0.10), per summary.
Development cells only; nothing trained. Reuses count57's functions unchanged."""
import importlib.util, sys, json
from pathlib import Path
import numpy as np
here = Path(__file__).parent
spec = importlib.util.spec_from_file_location("c57", here / "code/anm_diag/runs/chen_count_20261207/scripts/count57.py")
c = importlib.util.module_from_spec(spec); spec.loader.exec_module(c)
sys.path.insert(0, str(here / "code/anm_diag"))
from anm_diag import account
c.AC = account
class A: pass
a = A(); a.units = here / "units.tsv"; a.export = here / "export"; a.states = here / "states/states_dev.npz"
T, X, genes, E, Z = c.load(a)
unit, donor = T["unit"], T["donor"]; ctl = unit == "control"; kos = sorted(set(unit[~ctl]))
A_ = donor == sorted(set(donor))[0]; first = np.array([c.half(x) for x in T["cell"]])
P, pn = c.proteins(E)
import scipy.sparse as sp
tot = np.maximum(np.asarray(X.sum(1)).ravel(), 1.0); Xn = sp.diags((1e4 / tot).astype(np.float32)) @ X
view = np.asarray((X[np.where(ctl)[0]] > 0).mean(0)).ravel() >= c.DETECT
R = np.log1p(Xn[:, np.where(view)[0]].toarray()).astype(np.float32)
_, _, _, rp, _ = c.judge(P, unit, A_, kos)
want = {u: np.where(rp[k])[0] for k, u in enumerate(kos) if rp[k].any()}; events = sorted(want)
out = {}
def summ(name, got):
    den2 = num_read = car_conv = car_raw = id_den2 = 0.0; nid = 0
    for u in events:
        g = got[u]; d = g["den"]; den2 += float((d ** 2).sum())
        num_read += float(((d - g["read"]) ** 2).sum())
        raw = d - g["left"]
        car_raw += float(((d - raw) ** 2).sum())
        if g["overlap"] < account.MIN_OVERLAP:
            nid += 1; id_den2 += float((d ** 2).sum())
        else:
            car_conv += float(((d - raw) ** 2).sum())
    out[name] = {"read": 1 - num_read / den2, "carried_as_run57": 1 - car_conv / den2, "carried_without_identity": 1 - car_raw / den2,
                 "events_identity": nid, "events": len(events), "share_of_change_in_identity_events": id_den2 / den2}
    print(name, json.dumps(out[name]), flush=True)
summ("the state", c.shares(Z, P, unit, first, events, want, c.SEED_RIDGE))
V1 = c.svd512(R, np.where(ctl)[0]); summ("the first yardstick", c.shares(V1, P, unit, first, events, want, c.SEED_RIDGE))
fold = {u: int(f) for u, f in zip(kos, np.random.default_rng(c.SEED).permutation(len(kos)) % c.FOLDS)}
g2 = {}
for f in range(c.FOLDS):
    ev = [u for u in events if fold[u] == f]
    V2 = c.svd512(R, np.where(ctl | np.isin(unit, [u for u in kos if fold[u] != f]))[0])
    if ev: g2.update(c.shares(V2, P, unit, first, ev, want, c.SEED_RIDGE))
summ("the second yardstick", g2)
(here / "results" / "probe57.json").write_text(json.dumps(out, indent=1) + "\n")
