"""
Every distinct triple score as a threshold: why HyperCommon finds no layers on a brain slice,
and the contrast with rings that have isolated merges.

Graphs
  brain  analysis/data_spatial/dlpfc_151507_k8 (slice 151507 of Maynard et al. 2021, k = 8;
         4221 spots, seven layers L1-L6 and WM of 305 to 1215 spots), loaded with
         bench/real_lattice_detection.load_folder, as in the detection runs.
  ring   bench/graphs.rings with isolated merges, the family k8_s50_o01_iso of
         bench/experiments.py (rings_isolated): 40 rings of 50 nodes, k = 8, overlap 0.01,
         p = 0, seed 0 (the first test graph).

Thresholds: every wedge (triple) is enumerated once (bench/hc_fast.TripleScores) and scored
s(T) = min of the closed-neighbourhood Jaccard of its three pairs; EVERY distinct value of
s(T) is a threshold t, and the cover at t is that of the triples with s(T) >= t (between two
consecutive distinct values the cover does not change, so this is every nonempty cover HC can
give; above the largest score the cover is empty, Omega = 0).

At each t, with "admitted" meaning s(T) >= t and the groups being the layers (or rings):
  omega, n_comms, largest_frac   Omega of the HC cover against the groups
                                 (bench/cover_metrics.omega), number of communities, and the
                                 largest community's share of the nodes
  int_min, int_median, int_<g>   internal connectivity: for group g, the nodes of the largest
                                 component of the admitted triples lying entirely inside g
                                 (joined when they share a pair), as a fraction of |g|
  n_int50                        groups with internal connectivity >= 0.5
  fused_core                     group pairs whose largest internal components lie in the same
                                 component of ALL admitted triples (joined through mixed
                                 triples, i.e. a bridge between the groups)
  fused_any                      group pairs with ANY admitted internal triples of both in one
                                 component of all admitted triples
  n_mixed                        admitted triples not inside any one group
  good                           every group has int >= 0.5 and fused_core = 0

    python brain_slice_sweep.py
Writes analysis/data/brain_slice_sweep.csv and figures/fig_brain_sweep.(pdf|png).
"""
import os
import sys
import time
from itertools import combinations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

HERE = os.path.dirname(os.path.abspath(__file__))
BENCH = os.path.join(HERE, "..", "bench")
sys.path.insert(0, BENCH)

from hc_fast import TripleScores                    # noqa: E402
from cover_metrics import omega                     # noqa: E402
from real_lattice_detection import load_folder      # noqa: E402
import graphs                                       # noqa: E402

BRAIN = os.path.join(HERE, "data_spatial", "dlpfc_151507_k8")
OUT = os.path.join(HERE, "data", "brain_slice_sweep.csv")
CORE = 0.5


def brain():
    if not os.path.exists(os.path.join(BRAIN, "nodes.tsv")):
        sys.exit(f"missing {BRAIN}: build the slice first with analysis/spatial_build.py "
                 "(see analysis/data_spatial/README.md); the data are not redistributed")
    G, truth = load_folder(BRAIN)
    lay = pd.read_csv(os.path.join(BRAIN, "nodes.tsv"), sep="\t").set_index("id")["layer"]
    names = [lay[sorted(g)].mode().iloc[0] for g in truth]
    assert len(set(names)) == len(truth)
    return G, truth, names


def ring():
    G, truth = graphs.rings([50] * 40, [8] * 40, 0.01, 0.0, 0, isolated=True)
    return G, truth, [f"R{i}" for i in range(len(truth))]


def _components(ts, sel):
    """Components of the triples in sel (bool mask), joined through shared pairs.
    Returns (triple label per selected triple, number of components)."""
    pid = ts.pair_of[sel]
    if len(pid) == 0:
        return np.zeros(0, np.int64), 0
    used, inv = np.unique(pid.ravel(), return_inverse=True)
    inv = inv.reshape(-1, 3)
    r = np.concatenate([inv[:, 0], inv[:, 0]])
    c = np.concatenate([inv[:, 1], inv[:, 2]])
    A = sp.coo_matrix((np.ones(len(r), np.int8), (r, c)), shape=(len(used), len(used))).tocsr()
    k, lab = connected_components(A, directed=False)
    return lab[inv[:, 0]], k


def _node_counts(ts, sel, tlab, k):
    """Nodes per component (components given by triple labels tlab of the triples in sel)."""
    tri = ts.triples[sel]
    key = np.unique(np.repeat(tlab, 3) * ts.n + tri.ravel())
    return np.bincount(key // ts.n, minlength=k)


def sweep(name, G, truth, names):
    t0 = time.time()
    ts = TripleScores(G)
    idx = ts.index
    member = np.zeros((len(truth), ts.n), bool)
    for g, grp in enumerate(truth):
        member[g, [idx[u] for u in grp]] = True
    size = member.sum(1)
    tri = ts.triples
    inside = np.stack([member[g, tri[:, 0]] & member[g, tri[:, 1]] & member[g, tri[:, 2]]
                       for g in range(len(truth))])          # (groups, triples)
    mixed = ~inside.any(0)
    thr = np.unique(ts.s3)
    print(f"{name}: n={ts.n} m={ts.m_edges} triples={len(tri)} distinct scores={len(thr)} "
          f"(prep {time.time() - t0:.1f}s)", flush=True)
    rows = []
    for i, t in enumerate(thr):
        adm = ts.s3 >= t
        flab, k = _components(ts, adm)                        # components of all admitted
        full = np.full(len(tri), -1, np.int64)
        full[adm] = flab
        nodes_per = _node_counts(ts, adm, flab, k)
        cover = ts.communities("hc", t)
        assert len(cover) == k
        frac, core, anyset = [], [], []
        for g in range(len(truth)):
            sel = adm & inside[g]
            if not sel.any():
                frac.append(0.0); core.append(None); anyset.append(set())
                continue
            glab, gk = _components(ts, sel)
            cnt = _node_counts(ts, sel, glab, gk)
            best = int(cnt.argmax())
            frac.append(cnt[best] / size[g])
            core.append(int(full[np.flatnonzero(sel)[np.flatnonzero(glab == best)[0]]]))
            anyset.append(set(np.unique(full[sel]).tolist()))
        pairs = list(combinations(range(len(truth)), 2))
        fused_core = sum(core[a] is not None and core[a] == core[b] for a, b in pairs)
        fused_any = sum(bool(anyset[a] & anyset[b]) for a, b in pairs)
        frac = np.array(frac)
        shared = {c for a, b in pairs for c in (core[a],) if c is not None and c == core[b]}
        n_clean = sum(f >= CORE and c not in shared for f, c in zip(frac, core))
        row = dict(graph=name, t=t, n_admitted=int(adm.sum()), n_mixed=int((adm & mixed).sum()),
                   omega=omega(cover, truth, G.nodes()), n_comms=k,
                   largest_frac=nodes_per.max() / ts.n if k else 0.0,
                   int_min=frac.min(), int_median=float(np.median(frac)),
                   n_int50=int((frac >= CORE).sum()), n_clean=int(n_clean), n_groups=len(truth),
                   fused_core=fused_core, fused_any=fused_any, n_group_pairs=len(pairs),
                   good=bool((frac >= CORE).all() and fused_core == 0))
        if name == "brain":
            row.update({f"int_{nm}": f for nm, f in zip(names, frac)})
        rows.append(row)
        if i % 100 == 0:
            print(f"  {i}/{len(thr)} t={t:.4f} omega={row['omega']:.3f} "
                  f"({time.time() - t0:.0f}s)", flush=True)
    print(f"{name}: done in {time.time() - t0:.0f}s", flush=True)
    return pd.DataFrame(rows)


def summary(d):
    name = d.graph.iloc[0]
    b = d.loc[d.omega.idxmax()]
    print(f"\n== {name}: {len(d)} distinct thresholds, t in [{d.t.min():.4f}, {d.t.max():.4f}]")
    print(f"max Omega {b.omega:.4f} at t={b.t:.4f} (n_comms {b.n_comms}, largest "
          f"{b.largest_frac:.3f}, int_min {b.int_min:.3f}, fused_core {b.fused_core})")
    fz = d[d.fused_core > 0]
    if len(fz):
        print(f"some groups fused (core) for t <= {fz.t.max():.4f}; "
              f"every group pair fused for t <= {d[d.fused_core == d.n_group_pairs].t.max() if (d.fused_core == d.n_group_pairs).any() else float('nan'):.4f}")
    ok = d[d.n_int50 == d.n_groups]
    if len(ok):
        print(f"all groups >= {CORE} internally connected for t <= {ok.t.max():.4f}")
    else:
        print(f"no threshold has all groups >= {CORE} internally connected")
    u = d[d.fused_core == 0]
    if len(u):
        print(f"no group pair fused (core) for t >= {u.t.min():.4f}; there int_min <= "
              f"{u.int_min.max():.3f}, int_median <= {u.int_median.max():.3f}")
    c = d.loc[d.n_clean.idxmax()]
    print(f"most groups both connected (>= {CORE}) and unfused at one t: {c.n_clean} of "
          f"{c.n_groups} (first at t={c.t:.4f})")
    print(f"good thresholds (all connected, no core fused): {int(d.good.sum())}"
          + (f", t in [{d[d.good].t.min():.4f}, {d[d.good].t.max():.4f}]" if d.good.any() else ""))
    g2 = d[(d.n_int50 == d.n_groups) & (d.fused_any == 0)]
    print(f"strict good (also no internal triples of two groups in one component): {len(g2)}")


def figure(D):
    import matplotlib.pyplot as plt
    from fig_real_networks import INK, GRID, FIG, panel_label
    titles = {"brain": "brain slice 151507, $k=8$ (seven layers)",
              "ring": "rings, isolated merges, $k=8$, $p=0$ (40 rings)"}
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6), sharey=True)
    for ax, (name, d), letter in zip(axes, D.groupby("graph", sort=False), "ab"):
        d = d.sort_values("t")
        good = d.t[d.good].to_numpy()
        if len(good):          # the cover at t holds on (previous distinct score, t]
            prev = d.t[d.t < good.min()].max() if (d.t < good.min()).any() else 0.0
            ax.axvspan(prev, good.max(), color="#eda100", alpha=0.18, lw=0)
        kw = dict(drawstyle="steps-pre")
        ax.plot(d.t, d.int_min, color="#0072B2", lw=1.3, label="internal conn., min", **kw)
        ax.plot(d.t, d.int_median, color="#56B4E9", lw=1.0, ls="--", label="internal conn., median", **kw)
        ax.plot(d.t, d.fused_core / d.n_group_pairs, color="#D55E00", lw=1.3, label="group pairs fused", **kw)
        ax.plot(d.t, d.largest_frac, color="#7a7f87", lw=0.9, ls=":", label="largest community", **kw)
        ax.plot(d.t, d.omega, color=INK, lw=1.6, label=r"$\Omega$", **kw)
        ax.set_xlim(0, min(0.8, d.t.max() + 0.02))
        ax.set_ylim(-0.02, 1.05)
        ax.set_xlabel("threshold $t$")
        ax.set_title(titles[name])
        ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True); panel_label(ax, letter)
    axes[0].set_ylabel("fraction")
    axes[1].legend(frameon=False, fontsize=6.5, loc="center left", bbox_to_anchor=(1.01, 0.5))
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig_brain_sweep.pdf"))
    fig.savefig(os.path.join(FIG, "fig_brain_sweep.png"), dpi=200)


def main():
    t0 = time.time()
    D = pd.concat([sweep("brain", *brain()), sweep("ring", *ring())], ignore_index=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    D.to_csv(OUT, index=False, float_format="%.10g")
    for _, d in D.groupby("graph", sort=False):
        summary(d)
    figure(D)
    print(f"\ntotal {time.time() - t0:.0f}s; wrote {OUT}")


if __name__ == "__main__":
    main()
