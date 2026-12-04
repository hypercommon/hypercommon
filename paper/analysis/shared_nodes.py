"""
Shared-node identification on the ring benchmarks: does a method's chosen cover put the
nodes that belong to two planted rings (the merged nodes) in two communities?

A node is TRULY shared if it lies in >= 2 planted rings, PREDICTED shared if the method's
cover puts it in >= 2 communities (identical communities counted once). Per graph:
    precision = |pred & true| / |pred|   (NaN when the cover shares no node)
    recall    = |pred & true| / |true|
    f1        = 2 P R / (P + R)          (0 when pred or tp is empty)

Covers are not stored, so each cover is recomputed: for every (experiment, family, p, seed,
method) the parameter chosen by the paper's label-free protocol (largest overlapping
modularity) and by the oracle (largest Omega) is read from bench/results2/<exp>_selected2.csv
and only that parameter is rerun (methods2.run_method2 with its grid cut to it; DEMON and ANGEL
draw from one random stream across their grid, so their grid is run up to the chosen value).
The rerun's Omega is checked against the stored one (omega_stored, omega_rerun columns).

Scope: the 20 ring settings with overlap (rings_uniform, rings_hetero, rings_hetero_overlap,
rings_pref; families with o_n = 0 skipped), p in P_LEVELS, test seeds 0-9, HyperCommon and
the ten overlap-capable rivals. Partitions predict no shared node by construction.

    python shared_nodes.py run [--methods a,b] [--workers N] [--tag win]   # covers -> data/shared_nodes_raw_<tag>.csv
    python shared_nodes.py summarize                                       # -> data/shared_nodes.csv, _summary.csv

OSLOM needs the Linux binary: run it under WSL with --methods oslom --tag wsl
(run here at p = 0, 0.2, 0.4 only: --p 0,0.2,0.4, for time).
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import time
import traceback
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(HERE, "..", "bench")
sys.path.insert(0, BENCH)
DATA = os.path.join(HERE, "data")
RES = os.path.join(BENCH, "results2")

EXPS = ["rings_uniform", "rings_hetero", "rings_hetero_overlap", "rings_pref"]
P_LEVELS = [0.0, 0.2, 0.4, 0.6]
SEEDS = list(range(10))
METHODS = ["hc", "linkcomm", "cpm", "slpa", "oslom", "demon", "angel", "scan", "scan_j",
           "bigclam", "egosplit"]
PROTOCOLS = ["label_free", "oracle"]
OSLOM_P = [0.0, 0.2, 0.4]                     # OSLOM run at these p only (time); its other rows dropped
PREFIX_METHODS = ("demon", "angel")          # one random stream over the whole grid
FIELDS = ["experiment", "family", "p", "seed", "method", "protocol", "param",
          "n_true", "n_pred", "tp", "precision", "recall", "f1",
          "omega_stored", "omega_rerun", "omega_match", "n_comms", "n_dup_comms", "seconds", "error"]


def has_overlap(exp, fam):
    from experiments import EXPERIMENTS
    return EXPERIMENTS[exp]["families"][fam]["overlap"] > 0


def load_tasks(methods, p_levels=None):
    import pandas as pd
    p_levels = P_LEVELS if p_levels is None else p_levels
    tasks = []
    for exp in EXPS:
        s = pd.read_csv(os.path.join(RES, f"{exp}_selected2.csv"), dtype={"param": str})
        s = s[s.method.isin(methods) & s.protocol.isin(PROTOCOLS) & s.seed.isin(SEEDS)
              & s.p.round(4).isin([round(p, 4) for p in p_levels])]
        s = s[[has_overlap(exp, f) for f in s.family]]
        for (fam, p, seed, m), g in s.groupby(["family", "p", "seed", "method"], sort=True):
            want = {r.protocol: (r.param, float(r.omega)) for r in g.itertuples()}
            tasks.append((exp, fam, float(p), int(seed), m, want))
    return tasks


def _grid(method, n):
    """(param object, its string as stored in the results) over the method's grid, in order."""
    import methods2
    if method == "oslom":
        from run_oslom import T_OSLOM
        g = list(T_OSLOM)
    elif method == "bigclam":
        g = methods2.bigclam_grid(n)
    else:
        g = list(methods2.GRIDS2[method])
    if method == "egosplit":
        return [(x, f"{x[0]}:{x[1]}") for x in g]
    return [(x, str(x)) for x in g]


def covers_for(method, G, ts, seed, wanted):
    """{param string: cover} for the wanted param strings."""
    import methods2
    grid = _grid(method, G.number_of_nodes())
    strs = [s for _, s in grid]
    for w in wanted:
        if w not in strs:
            raise KeyError(f"{method}: param {w!r} not in grid")
    if method in PREFIX_METHODS:
        last = max(strs.index(w) for w in wanted)
        sub = [x for x, _ in grid[:last + 1]]
    else:
        sub = [x for x, s in grid if s in wanted]
    out = {}
    if method == "oslom":
        import shutil
        import tempfile
        from run_oslom import oslom_cover
        workdir = tempfile.mkdtemp(prefix="oslom_sn_")
        try:
            for t in sub:
                out[str(t)] = oslom_cover(G, t, seed, workdir)[0]
        finally:
            shutil.rmtree(workdir, ignore_errors=True)
        return out
    if method == "bigclam":
        from bigclam import bigclam_covers
        for K, cover in bigclam_covers(G, sub, seed):
            out[str(K)] = cover
        return out
    if method == "egosplit":
        from egosplit import egosplit_covers
        for lab, cover in egosplit_covers(G, sub, seed):
            out[lab] = cover
        return out
    saved = methods2.GRIDS2[method]
    methods2.GRIDS2[method] = sub
    try:
        for param, cover in methods2.run_method2(method, G, ts, seed):
            out[str(param)] = cover
    finally:
        methods2.GRIDS2[method] = saved
    return out


def shared_stats(cover, truth_shared):
    from collections import Counter
    uniq = {frozenset(c) for c in cover if len(c) > 0}
    cnt = Counter(u for c in uniq for u in c)
    pred = {u for u, k in cnt.items() if k >= 2}
    tp = len(pred & truth_shared)
    n_true, n_pred = len(truth_shared), len(pred)
    prec = tp / n_pred if n_pred else float("nan")
    rec = tp / n_true if n_true else float("nan")
    f1 = 2 * prec * rec / (prec + rec) if n_pred and tp else 0.0
    return dict(n_true=n_true, n_pred=n_pred, tp=tp, precision=prec, recall=rec, f1=f1,
                n_comms=len(cover), n_dup_comms=len([c for c in cover if len(c) > 0]) - len(uniq))


def run_task(task):
    exp, fam, p, seed, method, want = task
    from collections import Counter
    import cover_metrics as M
    from experiments import EXPERIMENTS
    from methods2 import HC_LIKE
    t0 = time.time()
    base = dict(experiment=exp, family=fam, p=p, seed=seed, method=method)
    try:
        G, truth = EXPERIMENTS[exp]["build"](EXPERIMENTS[exp]["families"][fam], p, seed)
        cnt = Counter(u for c in truth for u in c)
        truth_shared = {u for u, k in cnt.items() if k >= 2}
        ts = None
        if method in HC_LIKE:
            from hc_fast import TripleScores
            ts = TripleScores(G)
        covers = covers_for(method, G, ts, seed, {par for par, _ in want.values()})
        secs = round(time.time() - t0, 2)
        rows = []
        for prot, (par, om_stored) in want.items():
            cover = covers[par]
            om = M.omega(cover, truth, G.nodes())
            rows.append(dict(base, protocol=prot, param=par, omega_stored=om_stored, omega_rerun=om,
                             omega_match=abs(om - om_stored) < 1e-9, seconds=secs, error="",
                             **shared_stats(cover, truth_shared)))
        return rows
    except Exception as e:
        return [dict(base, protocol=prot, param=par, seconds=round(time.time() - t0, 2),
                     error=f"{type(e).__name__}: {e} | {traceback.format_exc(limit=3)!r}"[:500])
                for prot, (par, _) in want.items()]


def cmd_run(a):
    methods = a.methods.split(",") if a.methods else [m for m in METHODS if m != "oslom"]
    os.makedirs(DATA, exist_ok=True)
    path = os.path.join(DATA, f"shared_nodes_raw_{a.tag}.csv")
    done = set()
    if os.path.exists(path):
        with open(path, newline="") as fh:
            done = {(r["experiment"], r["family"], f"{float(r['p']):.4f}", r["seed"], r["method"])
                    for r in csv.DictReader(fh) if not r["error"]}
    p_levels = [float(x) for x in a.p.split(",")] if a.p else None
    tasks = [t for t in load_tasks(methods, p_levels)
             if (t[0], t[1], f"{t[2]:.4f}", str(t[3]), t[4]) not in done]
    if a.limit:
        tasks = tasks[:a.limit]
    slow = ["egosplit", "bigclam", "demon", "angel", "slpa", "oslom"]
    tasks.sort(key=lambda t: slow.index(t[4]) if t[4] in slow else 99)
    print(f"{len(tasks)} tasks ({len(done)} done) -> {path}", flush=True)
    new = not os.path.exists(path)
    with open(path, "a", newline="") as fh, Pool(a.workers, maxtasksperchild=200) as pool:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction="ignore")
        if new:
            w.writeheader()
        t0 = time.time()
        for i, rows in enumerate(pool.imap_unordered(run_task, tasks), 1):
            w.writerows(rows)
            fh.flush()
            if i % 100 == 0 or i == len(tasks):
                el = time.time() - t0
                print(f"  {i}/{len(tasks)}  {el / 60:.1f} min  eta {el / i * (len(tasks) - i) / 60:.1f} min",
                      flush=True)


def _boot_ci(x, rng, B=2000):
    import numpy as np
    x = np.asarray(x, float)
    x = x[~np.isnan(x)]
    if len(x) == 0:
        return float("nan"), float("nan"), float("nan")
    if len(x) == 1:
        return float(x[0]), float("nan"), float("nan")
    means = x[rng.integers(0, len(x), (B, len(x)))].mean(axis=1)
    return float(x.mean()), float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def cmd_summarize(a):
    import glob

    import numpy as np
    import pandas as pd
    raw = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(DATA, "shared_nodes_raw_*.csv")))],
                    ignore_index=True)
    err = raw[raw.error.notna() & (raw.error.astype(str) != "")]
    if len(err):
        print(f"{len(err)} rows with errors:")
        print(err.groupby("method").error.first().to_string())
    raw = raw[raw.error.isna() | (raw.error.astype(str) == "")].drop(columns=["error"])
    raw = raw[(raw.method != "oslom") | raw.p.round(4).isin([round(p, 4) for p in OSLOM_P])]
    raw = raw.drop_duplicates(["experiment", "family", "p", "seed", "method", "protocol"], keep="last")
    raw = raw.sort_values(["experiment", "family", "p", "seed", "method", "protocol"])
    # completeness against the intended design: every (setting, p, seed, protocol) for every
    # method, OSLOM only at OSLOM_P; a partial run must not produce a paper table silently
    from experiments import EXPERIMENTS
    want = {(e, f, round(p, 4), s, m, pr)
            for e in EXPS for f in EXPERIMENTS[e]["families"] if has_overlap(e, f)
            for m in METHODS for p in (OSLOM_P if m == "oslom" else P_LEVELS)
            for s in SEEDS for pr in PROTOCOLS}
    have = set(zip(raw.experiment, raw.family, raw.p.round(4), raw.seed, raw.method, raw.protocol))
    missing, extra = sorted(want - have), sorted(have - want)
    if missing or extra:
        print(f"S7 design: {len(missing)} missing, {len(extra)} unexpected (experiment, family, p, seed, "
              f"method, protocol) keys; e.g. missing {missing[:3]}, unexpected {extra[:3]}")
        if not getattr(a, "allow_partial", False):
            sys.exit("shared_nodes: incomplete run; rerun the missing covers or pass --allow-partial")
    raw.to_csv(os.path.join(DATA, "shared_nodes.csv"), index=False)
    print(f"{len(raw)} rows -> shared_nodes.csv")
    mm = raw[~raw.omega_match]
    print(f"Omega reproduction: {raw.omega_match.sum()}/{len(raw)} rows match the stored Omega (|diff| < 1e-9)")
    if len(mm):
        d = (mm.omega_rerun - mm.omega_stored).abs()
        print(mm.assign(absdiff=d).groupby("method")["absdiff"].agg(["count", "max", "median"]).to_string())

    rng = np.random.default_rng(12345)
    out = []
    for key, g in raw.groupby(["experiment", "family", "p", "method", "protocol"], sort=True):
        r = dict(zip(["experiment", "family", "p", "method", "protocol"], key), n_seeds=len(g),
                 n_true_mean=g.n_true.mean(), n_pred_mean=g.n_pred.mean(),
                 frac_no_shared=float((g.n_pred == 0).mean()),
                 omega_mean=g.omega_rerun.mean(), omega_mismatch=int((~g.omega_match).sum()))
        for c in ("precision", "recall", "f1"):
            m, lo, hi = _boot_ci(g[c], rng)
            r[c] = m
            r[c + "_lo"], r[c + "_hi"] = lo, hi
        r["n_precision"] = int(g.precision.notna().sum())
        out.append(r)
    S = pd.DataFrame(out)
    S.to_csv(os.path.join(DATA, "shared_nodes_summary.csv"), index=False)
    print(f"{len(S)} rows -> shared_nodes_summary.csv")
    report(S)
    latex_table(S)


NAMES = {"cpm": "CPM", "egosplit": "ego-splitting", "oslom": "OSLOM", "bigclam": "BigClam",
         "angel": "ANGEL", "linkcomm": "link comm.", "demon": "DEMON", "slpa": "SLPA",
         "scan": "SCAN", "scan_j": "SCAN-J"}


def latex_table(S):
    """sections/table_shared_nodes.tex: per protocol and p, HyperCommon's median (over the 20
    settings) shared-node precision, recall and F1, the median F1 of the best rival per
    setting, the settings where HyperCommon has the highest F1, and the most frequent best rival."""
    lines = [r"\begin{table}[t]", r"\centering",
             r"\caption{Finding the shared nodes on the 20 ring settings with overlap. A node is "
             r"predicted shared when the selected cover puts it in two or more distinct communities. "
             r"Medians over the settings of the mean over ten test seeds: HyperCommon's precision $P$, "
             r"recall $R$ and $F_1$, and the $F_1$ of the best of the ten overlap-capable rivals in "
             r"each setting; \emph{first}: settings in which HyperCommon has the highest $F_1$; "
             r"\emph{most often best}: the rival most often best (a tie credited to the first in "
             r"alphabetical order). At $p=0.6$ OSLOM was not run.}",
             r"\label{tab:S-shared}", r"\small",
             r"\begin{tabular}{llcccccl}", r"\hline",
             r"protocol & $p$ & $P$ & $R$ & $F_1$ & best rival $F_1$ & first & most often best \\", r"\hline"]
    S = S.assign(setting=S.experiment + "/" + S.family)
    for prot, label in (("label_free", "label-free"), ("oracle", "oracle")):
        for i, p in enumerate(sorted(S.p.unique())):
            T = S[(S.protocol == prot) & (S.p == p)]
            hc = T[T.method == "hc"].set_index("setting")
            riv = T[T.method != "hc"]
            best = riv.loc[riv.groupby("setting").f1.idxmax()].set_index("setting")
            j = hc[["precision", "recall", "f1"]].join(best[["method", "f1"]], rsuffix="_riv")
            win = int((j.f1 > j.f1_riv + 1e-12).sum())
            top = j.method.value_counts()
            top_s = ", ".join(f"{NAMES.get(m, m)} ({c})" for m, c in top.head(2).items())
            lines.append(f"{label if i == 0 else ''} & {p:g} & {j.precision.median():.2f} & "
                         f"{j.recall.median():.2f} & {j.f1.median():.2f} & {j.f1_riv.median():.2f} & "
                         f"{win}/{len(j)} & {top_s} \\\\")
        lines.append(r"\hline")
    lines += [r"\end{tabular}", r"\end{table}", ""]
    path = os.path.join(HERE, "..", "sections", "table_shared_nodes.tex")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines))
    print(f"-> {os.path.normpath(path)}")


def report(S):
    import pandas as pd
    pd.set_option("display.width", 220)
    S = S.assign(setting=S.experiment + "/" + S.family)
    for prot in PROTOCOLS:
        for p in sorted(S.p.unique()):
            T = S[(S.protocol == prot) & (S.p == p)]
            hc = T[T.method == "hc"].set_index("setting")
            riv = T[T.method != "hc"]
            best = riv.loc[riv.groupby("setting").f1.idxmax()].set_index("setting")
            j = hc[["precision", "recall", "f1"]].join(best[["method", "precision", "recall", "f1"]],
                                                      rsuffix="_riv")
            win = (j.f1 > j.f1_riv + 1e-12).sum()
            tie = ((j.f1 - j.f1_riv).abs() <= 1e-12).sum()
            print(f"\n[{prot} p={p}] settings={len(j)}  HC best F1: {win}  tie: {tie}  lose: {len(j) - win - tie}"
                  f"  (rivals present: {sorted(riv.method.unique())})")
            print(f"   HC   median P={j.precision.median():.3f} R={j.recall.median():.3f} F1={j.f1.median():.3f}")
            print(f"   best rival median P={j.precision_riv.median():.3f} R={j.recall_riv.median():.3f} "
                  f"F1={j.f1_riv.median():.3f}; best rival counts {j.method.value_counts().to_dict()}")
            per = T.groupby("method")[["precision", "recall", "f1"]].median().sort_values("f1", ascending=False)
            print(per.round(3).to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "summarize"])
    ap.add_argument("--methods", default="")
    ap.add_argument("--workers", type=int, default=20)
    ap.add_argument("--tag", default="win")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--p", default="", help="comma-separated p levels (default: P_LEVELS)")
    ap.add_argument("--allow-partial", action="store_true", help="summarize: write tables from an incomplete run")
    a = ap.parse_args()
    (cmd_run if a.cmd == "run" else cmd_summarize)(a)


if __name__ == "__main__":
    main()
