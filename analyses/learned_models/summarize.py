"""Summarize the learned-model losses into the tables behind Fig. 7 and Additional file 1: Table S8.

Usage: python analyses/learned_models/summarize.py
Reads results/learned_models/{u2os,sc}_model_losses.csv (from run.py) and the interpolation losses in the
processed data (DOSE_ANCHOR_DATA, default data/). Writes the tables to results/learned_models/; the copies in
figures/source_data/learned_models/ are the same tables.
Resampling: 10,000 resamples, NumPy default_rng(20261201), restarted for each row; percentile 95% intervals.
"""
import json, os
import numpy as np, pandas as pd

DATA = os.environ.get("DOSE_ANCHOR_DATA", "data")
OUT = os.environ.get("LEARNED_MODELS_OUT", os.path.join("results", "learned_models"))
SEED, B = 20261201, 10000
MODELS, RULES = ["model1", "model2"], ["concentration_linear", "anchor_mean", "log_linear"]
PM = {"nearer": "nearest", "endpoint": "endpoints"}


def boot(S):
    """Ratio of column sums, resampling rows (drugs) with replacement."""
    n = len(S); ix = np.random.default_rng(SEED).integers(0, n, size=(B, n))
    bs = S[ix, 0].sum(1) / S[ix, 1].sum(1)
    return S[:, 0].sum() / S[:, 1].sum(), *np.percentile(bs, [2.5, 97.5])


def twoway(N, E, ci, di, nc, nd):
    """Ratio of means, resampling cell lines and drugs together."""
    r = np.random.default_rng(SEED); out = []
    for _ in range(B):
        cs = np.bincount(r.integers(0, nc, nc), minlength=nc); ds = np.bincount(r.integers(0, nd, nd), minlength=nd)
        w = cs[ci] * ds[di]
        if w.sum() == 0: continue
        out.append((w * N).sum() / (w * E).sum())
    return np.percentile(out, [2.5, 97.5])


# ---------------- U2OS: three preparations, 14 drugs x 6 interior queries each
m = pd.read_csv(os.path.join(OUT, "u2os_model_losses.csv"))
ref = pd.read_csv(os.path.join(DATA, "u2os", "LOSSES.csv")); ref = ref[ref.reference == "drug_matched"]


def u2os_drug_sums(b, pred, pol):
    if pred in MODELS:
        return m[(m.unit == b) & (m.policy == pol)].groupby("drug")[pred].sum()
    return ref[(ref.batch == b) & (ref.method == pred) & (ref.policy == PM[pol])].groupby("treatment").loss.sum()


acc, rank, means = [], [], []
for b in (1, 2, 3):
    for pred in MODELS + RULES:
        n_, e_ = u2os_drug_sums(b, pred, "nearer"), u2os_drug_sums(b, pred, "endpoint").reindex(u2os_drug_sums(b, pred, "nearer").index)
        est, lo, hi = boot(np.c_[n_.values, e_.values]); k = 6 * len(n_)
        acc.append(dict(screen="U2OS", unit=f"prep{b}", model=pred, quantity="nearer/endpoint", est=est, lo=lo, hi=hi,
                        nearer_mean=n_.sum() / k, endpoint_mean=e_.sum() / k, drugs_lower=int((n_ < e_).sum())))
        if pred in MODELS + ["concentration_linear"]:
            for pol in ("nearer", "endpoint"):
                means.append(dict(prep=b, policy=pol, predictor=pred, mse=(n_ if pol == "nearer" else e_).sum() / k))
    for pol in ("nearer", "endpoint"):
        for mod in MODELS:
            a = u2os_drug_sums(b, mod, pol)
            for r_ in RULES:
                c = u2os_drug_sums(b, r_, pol).reindex(a.index)
                est, lo, hi = boot(np.c_[a.values, c.values])
                rank.append(dict(unit=f"prep{b}", policy=pol, model=mod, reference=r_, est=est, lo=lo, hi=hi))
acc, rank, means = pd.DataFrame(acc), pd.DataFrame(rank), pd.DataFrame(means)
means = means.sort_values(["prep", "policy"], key=lambda c: c.map({"nearer": 0, "endpoint": 1}) if c.name == "policy" else c, kind="stable").reset_index(drop=True)
red = means.pivot_table(index=["predictor", "prep"], columns="policy", values="mse").reset_index()
red = red[["predictor", "prep", "endpoint", "nearer"]]; red["pct"] = 100 * (1 - red.nearer / red.endpoint)
lower = int((acc[acc.model == "model1"].est < 1).sum())
test = {"model1_preps_lower": lower, "sign_test_p": 0.5 ** lower if lower == 3 else None}

# ---------------- single-cell: labels (cell line x replicate label x drug) at 0.1 and 1 uM
s = pd.read_csv(os.path.join(OUT, "sc_model_losses.csv"))
s[["context", "rep"]] = s.unit.str.extract(r"\('(\w+)', '(\w+)'\)")
sl = pd.read_csv(os.path.join(DATA, "single_cell", "losses.csv"))
K, CL = ["context", "rep", "drug"], ["A172", "T98G", "U87MG"]
sacc, srank = [], []
for q in (0.1, 1.0):
    lab = s[s["query"] == q].groupby(K).size().reset_index()[K]
    tab = {}
    for mod in MODELS:
        g = s[s["query"] == q].pivot_table(index=K, columns="policy", values=mod).reset_index()
        tab[mod] = lab.merge(g, on=K)[K + ["nearer", "endpoint"]]
    for r_ in RULES:
        x = sl[(sl.query_uM == q) & (sl.method == r_) & (sl.status == "supported")].pivot_table(index=K, columns="policy", values="loss").reset_index()
        tab[r_] = lab.merge(x, on=K).rename(columns={"nearest": "nearer", "endpoints": "endpoint"})[K + ["nearer", "endpoint"]]
    for pred in MODELS + RULES:
        G = tab[pred]; N, E = G.nearer.values, G.endpoint.values
        drugs = sorted(G.drug.unique()); di = np.array([drugs.index(d) for d in G.drug]); ci = np.array([CL.index(c) for c in G.context])
        est, lo, hi = boot(np.c_[np.bincount(di, N), np.bincount(di, E)])
        tlo, thi = twoway(N, E, ci, di, len(CL), len(drugs))
        sacc.append(dict(query=q, model=pred, labels=len(G), est=N.mean() / E.mean(), drug_lo=lo, drug_hi=hi,
                         twoway_lo=tlo, twoway_hi=thi, labels_lower=int((N < E).sum())))
    for pol in ("nearer", "endpoint"):
        for mod in MODELS:
            for r_ in RULES:
                srank.append(dict(query=q, policy=pol, model=mod, reference=r_, ratio=tab[mod][pol].mean() / tab[r_][pol].mean()))

os.makedirs(OUT, exist_ok=True)
acc.to_csv(os.path.join(OUT, "u2os_access_ratios.csv"), index=False)
rank.to_csv(os.path.join(OUT, "u2os_ranking_ratios.csv"), index=False)
means.to_csv(os.path.join(OUT, "panelA_u2os_means.csv"), index=False)
red.to_csv(os.path.join(OUT, "panelA_reductions.csv"), index=False)
pd.DataFrame(sacc).to_csv(os.path.join(OUT, "sc_access_ratios.csv"), index=False)
pd.DataFrame(srank).to_csv(os.path.join(OUT, "sc_ranking_ratios.csv"), index=False)
json.dump(test, open(os.path.join(OUT, "u2os_primary_test.json"), "w"))
print("wrote", OUT)
