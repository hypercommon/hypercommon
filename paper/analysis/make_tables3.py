"""
Benchmark tables of the manuscript, generated from the result files so that
no number is typed by hand.

  sections/table_benchmarks.tex   label-free Omega, every ring setting (three overlap levels
                                  for every unequal family) and LFR family, all fourteen other
                                  methods and the three ablations (tab:labelfree)
  sections/table_scorecard.tex    HC minus the best other method under the four protocols,
                                  with the paired-interval mark, and the counts (tab:scorecard)
  sections/supp_benchmarks.tex    Supplemental tables: oracle, frozen and native Omega; ONMI and
                                  all-community recovery of the oracle and label-free covers;
                                  small/large-community recovery; coverage and number of
                                  communities; the paired intervals behind the counts; the
                                  selected parameters; the grid-edge audit
  figures/data/scorecard3.csv     the counts and margins, for the text
Sources: bench/results2/<exp>_summary2.csv, _paired2.csv and _selected2.csv (analysis2.py).

    python make_tables3.py
"""
import os
import zlib

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
R2 = os.path.join(HERE, "..", "bench", "results2")
SEC = os.path.join(HERE, "..", "sections")
DATA = os.path.join(HERE, "..", "figures", "data")

UNEQ = [("sizes_only_k8", r"equal $k$, unequal $s$, $k{=}8$"),
        ("dense_even", r"equal $k$, unequal $s$, $k{=}16$"),
        ("k_only_s100", r"equal $s$, unequal $k$"),
        ("two_worlds", "two worlds"),
        ("three_big_many_small", "three big, many small"),
        ("gradient10", "gradient")]
# (experiment, family, label, o_n, group)
ROWS = []
for k, s in ((8, 50), (16, 100)):
    for i, o in enumerate(("00", "05", "10")):
        ROWS.append(("rings_uniform", f"k{k}_s{s}_o{o}", rf"uniform, $k{{=}}{k}$" if i == 0 else "", o, f"u{k}"))
for fam, lab in UNEQ:
    for i, o in enumerate(("00", "05", "10")):
        exp, f = ("rings_hetero", fam) if o == "05" else ("rings_hetero_overlap", f"{fam}_o{o}")
        ROWS.append((exp, f, lab if i == 0 else "", o, fam))
for fam, lab in (("k8_s50_o05_preferential", r"uniform $k{=}8$, $\alpha{=}1$"),
                 ("k8_s50_o05_preferential2", r"uniform $k{=}8$, $\alpha{=}2$"),
                 ("two_worlds_preferential", r"two worlds, $\alpha{=}1$"),
                 ("two_worlds_preferential2", r"two worlds, $\alpha{=}2$")):
    ROWS.append(("rings_pref", fam, lab, "05", "pref"))
RING_ROWS = list(ROWS)
for exp, fam, lab in (("lfr", "on00", r"LFR, $o_n{=}0$"), ("lfr", "on10", r"LFR, $o_n{=}0.1$"),
                      ("lfr", "on30", r"LFR, $o_n{=}0.3$"), ("lfr_slices", "k10", r"LFR, $\langle k\rangle{=}10$"),
                      ("lfr_slices", "om4", r"LFR, $o_m{=}4$"), ("lfr_slices", "big", r"LFR, sizes 50--250"),
                      ("lfr_clustered", "on10_C03", r"LFR, $C_{\rm LFR}{=}0.3$"),
                      ("lfr_clustered", "on10_C05", r"LFR, $C_{\rm LFR}{=}0.5$")):
    ROWS.append((exp, fam, lab, "", "lfr"))

ABL = [("hc", "HC"), ("hc_econn", "e-c."), ("hc_tri", "tri."), ("hc_2test", "2-test")]
OTHERS = [("linkcomm", "Link"), ("cpm", "CPM"), ("leiden", "Leiden"), ("leiden_cpm", "L-CPM"),
          ("infomap", "Info."), ("walktrap", "Walk."), ("lpa", "LPA"), ("sbm", "SBM"), ("slpa", "SLPA"), ("oslom", "OSLOM"),
          ("demon", "DEMON"), ("angel", "ANGEL"), ("scan", "SCAN"), ("scan_j", "SCAN-J"),
          ("bigclam", "BigClam"), ("egosplit", "Ego")]
METHODS = ABL + OTHERS
OTHER_IDS = [m for m, _ in OTHERS]
# the rivals whose covers can place a node in more than one community (SCAN and SCAN-J keep a
# border node in every cluster it qualifies for, bench/methods.py); the other six return partitions
OVERLAP_IDS = ["linkcomm", "cpm", "slpa", "oslom", "demon", "angel", "scan", "scan_j", "bigclam", "egosplit"]
NAME = dict(METHODS)
PROTS = [("oracle", "oracle"), ("label_free", "label-free"), ("frozen", "frozen"), ("native", "native")]
HEAD2 = (r" & & \multicolumn{4}{c}{HC and ablations} & \multicolumn{2}{c}{relatives} &"
         r"\multicolumn{6}{c}{partitions} & \multicolumn{8}{c}{overlapping methods} \\")
LEGEND = (r"HC: HyperCommon; e-c.: its triples joined only through shared edges; tri.: triangles only "
          r"(J-thresholded 3-clique percolation~\cite{palla2005uncovering,kumpula2008sequential}); 2-test: "
          r"third pair not tested; Link: link communities with the same similarity; CPM: clique percolation; "
          r"Leiden: Leiden with the Reichardt--Bornholdt modularity; L-CPM: Leiden with the Constant Potts "
          r"Model; Info.: Infomap; Walk.: Walktrap, walks of length 4, dendrogram cut at maximum modularity; LPA: label propagation; "
          r"SBM: nested degree-corrected stochastic block model, each level of its hierarchy a parameter value; "
          r"OSLOM: order statistics local optimisation, significance threshold $t$ as its parameter; "
          r"SCAN: SCAN with cosine similarity; SCAN-J: SCAN with Jaccard similarity; BigClam: cluster affiliation "
          r"model, number of communities as its parameter; Ego: ego-splitting, its local and global clusterings "
          r"as its parameter; $\alpha$: exponent of the "
          r"preferential (degree-biased) noise.")
# the SBM's frozen level can be missing on a test graph whose fitted hierarchy is shallower
FROZEN_DASH = (r" The stochastic block model's hierarchy has fewer levels on some graphs than on others; "
               r"its level $j$ is read on every graph, calibration and test alike, as the coarsest level it "
               r"has up to $j$, so the frozen level has a cover on every test graph.")
NOISE = (r"mean over the noise range ($p\in[0,0.8]$ for rings, $\mu\in[0.1,0.6]$ for LFR), ten test graphs "
         r"per noise level")
MARK = {"+": "^{+}", "=": "^{=}", "-": "^{-}"}


def load():
    exps = sorted({r[0] for r in ROWS})
    S = pd.concat([pd.read_csv(os.path.join(R2, f"{e}_summary2.csv")).assign(experiment=e) for e in exps],
                  ignore_index=True)
    P = pd.concat([pd.read_csv(os.path.join(R2, f"{e}_paired2.csv")).assign(experiment=e) for e in exps],
                  ignore_index=True)
    return S, P


def get(S, exp, fam, prot, metric):
    g = S[(S.experiment == exp) & (S.family == fam) & (S.protocol == prot) & (S.metric == metric)]
    return g.set_index("method")["mean"]


_SEL = {}
NBOOT = 2000


def _seed_areas(exp, fam, prot, metric):
    """Per test seed and method, the metric of the chosen cover averaged over the noise range
    (trapezoid over p divided by its span), as in bench/analysis2.py."""
    if exp not in _SEL:
        _SEL[exp] = pd.read_csv(os.path.join(R2, f"{exp}_selected2.csv"), low_memory=False)
    g = _SEL[exp]
    g = g[(g.family == fam) & (g.protocol == prot)]
    out = {}
    for m, gm in g.groupby("method"):
        piv = gm.pivot_table(index="seed", columns="p", values=metric).dropna(axis=1, how="all")
        ps = piv.columns.to_numpy(dtype=float)
        y = piv.to_numpy()
        out[m] = pd.Series(y[:, 0] if len(ps) == 1 else np.trapezoid(y, ps, axis=1) / (ps[-1] - ps[0]),
                           index=piv.index)
    return out


def reselect_interval(exp, fam, prot, others, metric="omega"):
    """95% bootstrap interval of HC minus the BEST other method, the best re-chosen in every
    resample of the test seeds (paired: the same seeds for every method), as for the area and
    p_0.6 in robust_table.py."""
    A = _seed_areas(exp, fam, prot, metric)
    if "hc" not in A:
        return None
    ms = [m for m in others if m in A]
    seeds = A["hc"].index
    for m in ms:
        seeds = seeds.intersection(A[m].index)
    X = np.array([A["hc"].loc[seeds].to_numpy()] + [A[m].loc[seeds].to_numpy() for m in ms])
    r = np.random.default_rng(zlib.crc32(f"{exp}|{fam}|{prot}|{len(ms)}".encode()))
    idx = r.integers(0, len(seeds), (NBOOT, len(seeds)))
    means = X[:, idx].mean(2)                      # (methods, resamples)
    d = means[0] - means[1:].max(0)
    return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))


def verdict(S, P, exp, fam, prot, metric="omega", others=None):
    """HC against the best and second-best other method (ablations excluded): margins with
    paired 95% intervals (HC minus other) and the mark +, = or -. The mark uses the interval of
    HC minus the best other method re-chosen in every bootstrap resample (first line of
    Table S-intervals); the second line is the plain paired interval against the second-best."""
    g = get(S, exp, fam, prot, metric)
    if g.empty or "hc" not in g:
        return None
    others = others or OTHER_IDS
    o = g.reindex(others).dropna().sort_values(ascending=False)
    out = dict(experiment=exp, family=fam, protocol=prot, hc=g["hc"])
    for rank, m in enumerate(o.index[:2], 1):
        pr = P[(P.experiment == exp) & (P.family == fam) & (P.protocol == prot) & (P.metric == metric)
               & (P.method == m)]
        if pr.empty:
            continue
        pr = pr.iloc[0]
        out[f"m{rank}"], out[f"v{rank}"] = m, o[m]
        out[f"d{rank}"], out[f"lo{rank}"], out[f"hi{rank}"] = -pr["diff"], -pr.hi, -pr.lo
    ri = reselect_interval(exp, fam, prot, list(o.index), metric)
    if ri is not None:
        out["lo1_fixed"], out["hi1_fixed"] = out["lo1"], out["hi1"]
        out["lo1"], out["hi1"] = ri
    out["mark"] = "+" if out["lo1"] > 0 else "-" if out["hi1"] < 0 else "="
    return out


def write(name, lines):
    open(os.path.join(SEC, name), "w", encoding="utf-8").write("\n".join(lines) + "\n")


def full_table(S, P, prot, metric, label, caption, rows=ROWS, marks=True, fmt="%.2f", star=True, bold=True):
    cols = "llcccc|cc|cccccc|" + "c" * 8        # overlapping: SLPA, OSLOM, DEMON, ANGEL, SCAN, SCAN-J, BigClam, Ego
    if bold and "Bold:" not in caption:
        caption += r" Bold: best in row, within 0.005."
    out = [r"\begin{table*}" + ("[p]" if not star else "[t]"), r"\caption{" + caption + "}", r"\label{" + label + "}",
           r"\scriptsize\setlength{\tabcolsep}{1.35pt}",
           # twenty-two columns, scaled to the text width (the one-column Supplemental pages are narrower)
           r"\resizebox{\textwidth}{!}{%", r"\begin{tabular}{" + cols + "}", r"\hline\hline",
           HEAD2, r"Family & $o_n$ & " + " & ".join(n for _, n in METHODS) + r" \\", r"\hline"]
    last = None
    for exp, fam, lab, o, grp in rows:
        g = get(S, exp, fam, prot, metric)
        if g.empty:
            continue
        if last is not None and grp != last:
            out.append(r"\hline")
        last = grp
        vals = {m: g.get(m, np.nan) for m, _ in METHODS}
        best = np.nanmax(list(vals.values()))
        v = verdict(S, P, exp, fam, prot, metric) if marks else None
        cells = []
        for m, _ in METHODS:
            x = vals[m]
            if np.isnan(x):
                cells.append("--")
                continue
            s = fmt % x
            if m == "hc" and v is not None:
                s += "$" + MARK[v["mark"]] + "$"
            cells.append(r"\textbf{" + s + "}" if bold and abs(x - best) < 0.005 else s)
        on = f"{int(o) / 100:.2f}" if o else ""
        out.append(lab + " & " + on + " & " + " & ".join(cells) + r" \\")
    out += [r"\hline\hline", r"\end{tabular}}", r"\end{table*}"]
    return out


def counts(V, prot, rows):
    sub = [v for v in V if v and v["protocol"] == prot and (v["experiment"], v["family"]) in rows]
    c = {k: sum(v["mark"] == k for v in sub) for k in "+=-"}
    return c, len(sub)


def scorecard(S, P):
    V = [verdict(S, P, exp, fam, prot) for exp, fam, *_ in ROWS for prot, _ in PROTS]
    pd.DataFrame([v for v in V if v]).to_csv(os.path.join(DATA, "scorecard3.csv"), index=False)
    out = [r"\begin{table*}[t]",
           r"\caption{Scorecard of the benchmarks under the four protocols: $\Omega$ of HyperCommon minus that "
           r"of the best other method (ablations excluded), " + NOISE + r", with the best other method in "
           r"brackets when HyperCommon is not significantly ahead of it and its difference rounds to 0.00 or "
           r"below. Mark: the 95\% bootstrap interval over the ten test seeds of HyperCommon minus the best "
           r"other method, the best re-chosen in every resample, lies above zero ($+$), contains zero ($=$, "
           r"unresolved) or lies below zero ($-$); intervals and the second-best "
           r"method in Table~\ref{tab:S-intervals}. Oracle: best parameter per graph; label-free: largest "
           r"overlapping modularity, Eq.~\eqref{eq:qov}; frozen: one parameter per family from calibration "
           r"graphs; native: each method's own default or selection rule where it has one "
           r"(Sec.~\ref{sec:protocol}), the label-free choice otherwise. Counts are not corrected for "
           r"multiplicity. The last three rows count against the ten rivals that can place a node in more than one "
           r"community (link communities, CPM, SLPA, OSLOM, DEMON, ANGEL, SCAN, SCAN-J, BigClam, ego-splitting), "
           r"the best of them chosen in the same way, over all ring settings, over the 20 with shared nodes "
           r"($o_n>0$) and over LFR; this split was made after the first results. Method abbreviations as in Table~\ref{tab:labelfree}; the full tables are "
           r"Tables~\ref{tab:labelfree} and~\ref{tab:oracle} (frozen and native in the repository).}",
           r"\label{tab:scorecard}", r"\scriptsize\setlength{\tabcolsep}{3pt}", r"\begin{ruledtabular}",
           r"\begin{tabular}{llcccc}",
           r"Family & $o_n$ & " + " & ".join(n for _, n in PROTS) + r" \\", r"\hline"]
    idx = {(v["experiment"], v["family"], v["protocol"]): v for v in V if v}
    last = None
    for exp, fam, lab, o, grp in ROWS:
        if last is not None and grp != last:
            out.append(r"\hline")
        last = grp
        cells = []
        for prot, _ in PROTS:
            v = idx.get((exp, fam, prot))
            if v is None:
                cells.append("--")
                continue
            s = f"${v['d1']:+.2f}^{{{v['mark'] if v['mark'] != '-' else '-'}}}$"
            s = s.replace("^{+}", "^{+}").replace("^{=}", "^{=}")
            if v["d1"] < 0.005 and v["mark"] != "+":
                s += f" ({NAME[v['m1']]})"
            cells.append(s)
        on = f"{int(o) / 100:.2f}" if o else ""
        out.append(lab + " & " + on + " & " + " & ".join(cells) + r" \\")
    ring = {(e, f) for e, f, *_ in RING_ROWS}
    lfr = {(e, f) for e, f, *_ in ROWS if (e, f) not in ring}
    out.append(r"\hline")
    for nm, rs in (("rings", ring), ("LFR", lfr)):
        cells = []
        for prot, _ in PROTS:
            c, n = counts(V, prot, rs)
            cells.append(f"{c['+']}/{c['=']}/{c['-']} of {n}")
        out.append(rf"$+/{{=}}/-$, {nm} & & " + " & ".join(cells) + r" \\")
    VO = [verdict(S, P, exp, fam, prot, others=OVERLAP_IDS) for exp, fam, *_ in ROWS for prot, _ in PROTS]
    ring_ov = {(e, f) for e, f, _, o, _ in RING_ROWS if o != "00"}
    for nm, rs in (("rings", ring), ("rings with shared nodes", ring_ov), ("LFR", lfr)):
        cells = []
        for prot, _ in PROTS:
            c, n = counts(VO, prot, rs)
            cells.append(f"{c['+']}/{c['=']}/{c['-']} of {n}")
        out.append(rf"$+/{{=}}/-$, {nm}, overlapping rivals & & " + " & ".join(cells) + r" \\")
    out += [r"\end{tabular}", r"\end{ruledtabular}", r"\end{table*}"]
    write("table_scorecard.tex", out)
    summ = []
    for nm, rs in (("rings", ring), ("rings_shared", ring_ov), ("lfr", lfr)):
        for prot, _ in PROTS:
            c, n = counts(V, prot, rs)
            summ.append(dict(set=nm, protocol=prot, ahead=c["+"], level=c["="], behind=c["-"], n=n))
            c, n = counts(VO, prot, rs)
            summ.append(dict(set=nm + "_overlapping_rivals", protocol=prot, ahead=c["+"], level=c["="], behind=c["-"], n=n))
    pd.DataFrame(summ).to_csv(os.path.join(DATA, "scorecard3_counts.csv"), index=False)
    print(pd.DataFrame(summ).to_string())
    return V


def intervals_table(V, prots=None, part=""):
    prots = prots or PROTS
    label = "tab:S-intervals" + part
    more = (r" Oracle and label-free protocols; frozen and native in Table~\ref{tab:S-intervals-b}."
            if part == "" else r" Frozen and native protocols, as Table~\ref{tab:S-intervals}.")
    head = [r"\scriptsize\setlength{\tabcolsep}{3pt}", r"\begin{ruledtabular}",
            r"\begin{tabular}{ll" + "c" * len(prots) + "}",
            r"Family & $o_n$ & " + " & ".join(n for _, n in prots) + r" \\", r"\hline"]
    out = [r"\begin{table*}[p]",
           r"\caption{The paired intervals behind Table~\ref{tab:scorecard}: $\Omega$ of HyperCommon minus that "
           r"of the best (first line of each cell) and second-best other method, with 95\% bootstrap intervals "
           r"over the ten test seeds, ablations excluded. First line: the interval of HyperCommon minus the best "
           r"other method re-chosen in every resample, which sets the mark; second line: the paired interval "
           r"against the second-best method." + more + r" The LFR rows continue on the next page.}",
           r"\label{" + label + "}"] + head
    idx = {(v["experiment"], v["family"], v["protocol"]): v for v in V if v}
    n_first = sum(1 for r in ROWS if r[4] != "lfr")  # ring rows on the first page, LFR rows on the second
    for i, (exp, fam, lab, o, grp) in enumerate(ROWS):
        if i == n_first:
            out += [r"\end{tabular}", r"\end{ruledtabular}", r"\end{table*}", "",
                    r"\begin{table*}[p]", r"\centering\small TABLE~\ref{" + label + r"} (continued).\par\medskip"] + head
        cells = []
        for prot, _ in prots:
            v = idx.get((exp, fam, prot))
            if v is None or "m2" not in v:
                cells.append("--")
                continue
            # top-aligned, so the best line sits on the row's own baseline
            cells.append(r"\begin{tabular}[t]{@{}c@{}}" + f"{NAME[v['m1']]} ${v['d1']:+.3f}$ [${v['lo1']:+.3f}$, ${v['hi1']:+.3f}$]"
                         + r"\\" + f"{NAME[v['m2']]} ${v['d2']:+.3f}$ [${v['lo2']:+.3f}$, ${v['hi2']:+.3f}$]" + r"\end{tabular}")
        lab2 = lab if lab else r"\phantom{x}"
        on = f"{int(o) / 100:.2f}" if o else ""
        out.append(lab2 + " & " + on + " & " + " & ".join(cells) + r" \\")
    out += [r"\end{tabular}", r"\end{ruledtabular}", r"\end{table*}"]
    return out


SEL_METHODS = [("hc", "HC"), ("linkcomm", "Link"), ("cpm", "CPM"), ("leiden", "Leiden"),
               ("leiden_cpm", "L-CPM"), ("infomap", "Infomap"), ("slpa", "SLPA")]


def selected():
    exps = sorted({r[0] for r in ROWS})
    return pd.concat([pd.read_csv(os.path.join(R2, f"{e}_selected2.csv"), dtype={"param": str}).assign(experiment=e)
                      for e in exps if os.path.exists(os.path.join(R2, f"{e}_selected2.csv"))], ignore_index=True)


def selector_table(S, D):
    out = [r"\begin{table*}[p]",
           r"\caption{The label-free selector against the oracle on the ring settings, for HyperCommon, link "
           r"communities, clique percolation, the two Leiden objectives, Infomap and SLPA: the ratio of "
           r"label-free to oracle $\Omega$ (both mean over $p\in[0,0.8]$) and the "
           r"median number of communities of the selected covers over the test graphs, label-free/oracle "
           r"(number of planted rings in the first column). For a partition the selector is the "
           r"Newman--Girvan modularity.}",
           r"\label{tab:S-selector}", r"\tiny\setlength{\tabcolsep}{2pt}", r"\begin{ruledtabular}",
           r"\begin{tabular}{llc" + "cc" * len(SEL_METHODS) + "}",
           r" & & & " + " & ".join(r"\multicolumn{2}{c}{" + n + "}" for _, n in SEL_METHODS) + r" \\",
           r"Family & $o_n$ & rings & " + " & ".join(r"ratio & comm." for _ in SEL_METHODS) + r" \\", r"\hline"]
    import experiments as E
    for exp, fam, lab, o, grp in RING_ROWS:
        fdef = E.EXPERIMENTS[exp]["families"].get(fam)
        if fdef is None:
            continue
        cells = [str(len(fdef["sizes"]))]
        orc, lf = get(S, exp, fam, "oracle", "omega"), get(S, exp, fam, "label_free", "omega")
        if orc.empty:
            continue
        d = D[(D.experiment == exp) & (D.family == fam)]
        for m, _ in SEL_METHODS:
            if m not in orc or m not in lf:
                cells += ["--", "--"]
                continue
            nf = d[(d.method == m) & (d.protocol == "label_free")].n_comms.median()
            no = d[(d.method == m) & (d.protocol == "oracle")].n_comms.median()
            cells += [f"{lf[m] / orc[m]:.2f}", f"{nf:.0f}/{no:.0f}"]
        on = f"{int(o) / 100:.2f}" if o else ""
        out.append(lab + " & " + on + " & " + " & ".join(cells) + r" \\")
    out += [r"\end{tabular}", r"\end{ruledtabular}", r"\end{table*}"]
    return out


def gridedge_table(D):
    import methods2
    rows = []
    for m, n in METHODS:
        grid = methods2.GRIDS2.get(m)
        if not grid or len(grid) < 2 or grid[0] is None:
            continue
        if isinstance(grid[0], tuple):
            es = sorted({g[0] for g in grid})
            first = lambda p: float(str(p).strip("()").split(",")[0])
            low = lambda p, es=es: first(p) == es[0]
            high = lambda p, es=es: first(p) == es[-1]
        else:
            lo, hi = min(grid), max(grid)
            low = lambda p, lo=lo: float(p) == lo
            high = lambda p, hi=hi: float(p) == hi
        cells = []
        for prot, _ in PROTS[:3]:
            d = D[(D.method == m) & (D.protocol == prot)]
            if not len(d):
                cells.append("--")
                continue
            a, b = d.param.map(low).mean(), d.param.map(high).mean()
            cells.append(f"{100 * (a + b):.0f}\\% ({100 * a:.0f}/{100 * b:.0f})")
        rows.append(n + " & " + " & ".join(cells) + r" \\")
    return [r"\begin{table}[p]",
            r"\caption{Grid-edge audit: share of the test graphs (all ring and LFR families) whose selected "
            r"parameter lies at an end of the method's grid (Table~\ref{tab:grids}); for SCAN the end points of "
            r"$\varepsilon$; in brackets the shares at the low and the high end. HyperCommon's lowest "
            r"threshold, $0.02$, is an end of its grid, and selecting it means the covers coalesce. The low end "
            r"of clique percolation, clique size 3, is the smallest possible.}",
            r"\label{tab:S-gridedge}", r"\footnotesize", r"\begin{ruledtabular}", r"\begin{tabular}{lccc}",
            r"Method & oracle & label-free & frozen \\", r"\hline"] + rows + \
           [r"\end{tabular}", r"\end{ruledtabular}", r"\end{table}"]


def main():
    import sys
    sys.path.insert(0, os.path.join(HERE, "..", "bench"))
    S, P = load()
    V = scorecard(S, P)

    def ci(prot):
        om = S[(S.metric == "omega") & (S.protocol == prot)]
        hw = ((om.hi - om.lo) / 2).dropna()
        return (rf"95\% bootstrap half-widths of these means over the ten test seeds have median "
                rf"{hw.median():.3f} and maximum {hw.max():.3f}.")

    lf = full_table(S, P, "label_free", "omega", "tab:labelfree",
                    r"Accuracy on the benchmarks as a user would run the methods, every parameter chosen without "
                    r"labels by one rule: on each test graph, the parameter whose cover has the largest overlapping "
                    r"modularity, Eq.~\eqref{eq:qov}, which for a partition is the Newman--Girvan modularity "
                    r"(label-free protocol). $\Omega$, " + NOISE + ". " + LEGEND + r" Parameter-free methods "
                    r"(Walktrap, LPA) are as under every protocol. Superscripts on HC: the 95\% bootstrap "
                    r"interval over test seeds of its difference from the best other method (ablations excluded), "
                    r"the best re-chosen in every resample, lies above zero "
                    r"($+$), contains zero ($=$, unresolved) or lies below zero ($-$). Bold: best in row, within 0.005. "
                    + ci("label_free"))
    write("table_benchmarks.tex", lf)
    sup, extra = [], []  # extra: written to extra_benchmarks.tex, kept in the repository only
    for prot, label, txt in (
            ("oracle", "tab:oracle", r"every method at its best parameter on each test graph (oracle protocol)"),
            ("frozen", "tab:frozen", r"each method's parameter frozen on three calibration graphs per noise level "
                                     r"of the same family, all noise levels pooled (frozen protocol)"),
            ("native", "tab:native", r"each method at its own default or selection rule: Leiden at "
                                     r"$\gamma=1$, L-CPM at $\gamma$ equal to the edge density, link communities "
                                     r"at maximum partition density, Infomap at Markov time 1, SLPA at $r=0.1$, OSLOM at $t=0.1$, "
                                     r"SBM at the finest level of its hierarchy, and the label-free choice for the methods without one (native protocol)")):
        (sup if prot == "oracle" else extra).__iadd__(full_table(S, P, prot, "omega", label, r"As Table~\ref{tab:labelfree}, with " + txt + ". " + ci(prot)
                          + (FROZEN_DASH if prot == "frozen" else ""),
                          star=False) + [""])
    for prot, nm in (("oracle", "oracle"), ("label_free", "label-free")):
        sup += full_table(S, P, prot, "onmi", f"tab:onmi-{nm}",
                          rf"ONMI (McDaid \emph{{et al.}}, max normalisation) of the {nm} covers of "
                          rf"Table~\ref{{{'tab:oracle' if prot == 'oracle' else 'tab:labelfree'}}}"
                          + (r" (the parameters that maximise $\Omega$, not ONMI)" if prot == "oracle" else "")
                          + r"; superscripts on "
                          r"HC as in Table~\ref{tab:labelfree}, for ONMI.", star=False) + [""]
        extra += full_table(S, P, prot, "rec_mean", f"tab:S-allcomm-{nm}",
                          rf"Per-community recovery over all true communities (mean over true communities of the "
                          rf"Jaccard similarity with the best-matching detected community) of the {nm} covers; "
                          r"superscripts as in Table~\ref{tab:labelfree}, for this score.", star=False) + [""]
    uneq = [r for r in RING_ROWS if r[4] in dict(UNEQ)]
    for metric, label, txt in (("rec_small", "tab:recsmall", "no larger than"),
                               ("rec_large", "tab:reclarge", "larger than")):
        sup += full_table(S, P, "oracle", metric, label,
                          rf"Per-community recovery of the true communities {txt} the median size, oracle covers, "
                          r"on the unequal-ring families (equal $s$ with unequal $k$ has no community larger than "
                          r"the median). " + (r"Numbers of rings no larger than the median size: $20$, $20$, $20$, "
                          r"$20$, $16$, $5$ (families in order)." if metric == "rec_small" else
                          r"Numbers of rings larger than the median size: $10$, $10$, $5$, $3$, $5$ (families "
                          r"in order)."), rows=uneq, marks=False,
                          star=False) + [""]
    for prot, nm in (("label_free", "label-free"),):
        sup += full_table(S, P, prot, "coverage", f"tab:S-coverage-{nm}",
                          rf"Coverage (fraction of nodes in at least one community) of the {nm} covers.",
                          marks=False, star=False, bold=False) + [""]
        extra += full_table(S, P, prot, "n_comms", f"tab:S-ncomms-{nm}",
                          rf"Number of communities of the {nm} covers (planted: Table~\ref{{tab:shapes}}).",
                          marks=False, fmt="%.0f", star=False, bold=False) + [""]
    sup += intervals_table(V, PROTS[:2]) + [""] + intervals_table(V, PROTS[2:], "-b")
    write("supp_benchmarks.tex", sup)
    write("extra_benchmarks.tex", extra)


if __name__ == "__main__":
    main()
