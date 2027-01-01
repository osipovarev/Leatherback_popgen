#!/usr/bin/env python3
"""
summarise_sims.py (v2) -- genetic-load statistics from the SLiM runs, in the same form as
the manuscript figure (fraction of SNPs by impact, Rx/y, fraction of homozygous SNPs by impact).

Reads   <results>/*_inds.csv, *_sites.csv, *_timecourse.csv
Writes  <out>/per_individual.csv      per sampled individual, per impact:
                                      n_snps, n_hom, frac_snps, frac_hom
        <out>/per_replicate.csv       medians per population and replicate
        <out>/rxy.csv                 Rx/y (X = small_stable, Y = large_declining) per replicate
        <out>/model_comparison.csv    per model: small/large ratios and Rx/y (median, 95% range)
                                      and, if --observed is given, the observed values
        <out>/fig1_frac_hom_by_impact.png   like panel C, one row per model
        <out>/fig2_model_test.png           small/large ratio of frac_hom and Rx/y vs observed
        <out>/fig3_n_hom_by_impact.png      number of homozygous SNPs by impact
        <out>/fig4_timecourse.png           frac_hom HIGH through time

Usage
  python summarise_sims.py results --out summary --observed observed_values.csv

Definitions (per individual; impacts LOW / MODERATE / HIGH):
  n_snps[i]    = het + hom genotypes of impact i (variant sites carried by the individual)
  n_hom[i]     = homozygous-derived genotypes of impact i
  frac_snps[i] = n_snps[i] / sum over impacts      (panel A analogue)
  frac_hom[i]  = n_hom[i]  / sum over impacts      (panel C: "fraction of homozygous SNPs
                                                    of this impact")
  Rx/y[i]      = sum_sites fX (1 - fY) / sum_sites fY (1 - fX)   (Do et al. 2015; panel B)
                 X = small_stable, Y = large_declining, f = derived allele frequency in sample
"""
import argparse
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

IMPACTS = ["HIGH", "MODERATE", "LOW"]
TYPE_IMPACT = {1: "LOW", 2: "MODERATE", 3: "MODERATE", 4: "MODERATE", 5: "MODERATE",
               6: "HIGH", 7: "HIGH", 8: "HIGH", 9: "HIGH", 10: "HIGH", 11: "HIGH"}
MODEL_ORDER = ["neutral", "additive", "hsalt", "recessive"]
POPS = ["large_declining", "small_stable"]          # same order as the manuscript figure
COL = {"small_stable": "#3b6fb6", "large_declining": "#c0392b"}


def load(pattern):
    files = sorted(glob.glob(pattern))
    return pd.concat((pd.read_csv(f) for f in files), ignore_index=True) if files else None


def per_individual(raw):
    out = raw[["model", "rep", "pop", "ind"]].copy()
    for imp in IMPACTS:
        het = raw[[c for c in raw.columns if c.startswith(imp + "_") and c.endswith("_het")]].sum(axis=1)
        hom = raw[[c for c in raw.columns if c.startswith(imp + "_") and c.endswith("_hom")]].sum(axis=1)
        out[f"n_snps_{imp}"] = het + hom
        out[f"n_hom_{imp}"] = hom
    tot_snps = out[[f"n_snps_{i}" for i in IMPACTS]].sum(axis=1)
    tot_hom = out[[f"n_hom_{i}" for i in IMPACTS]].sum(axis=1)
    for imp in IMPACTS:
        out[f"frac_snps_{imp}"] = out[f"n_snps_{imp}"] / tot_snps
        out[f"frac_hom_{imp}"] = out[f"n_hom_{imp}"] / tot_hom.replace(0, np.nan)
    return out


def rxy(sites):
    s = sites.copy()
    s["impact"] = s["type"].map(TYPE_IMPACT)
    s["fX"] = s.ac_small / s.n_small
    s["fY"] = s.ac_large / s.n_large
    s["lxy"] = s.fX * (1 - s.fY)
    s["lyx"] = s.fY * (1 - s.fX)
    g = s.groupby(["model", "rep", "impact"])[["lxy", "lyx"]].sum()
    r = (g.lxy / g.lyx).rename("Rxy").reset_index()
    r = r.pivot_table(index=["model", "rep"], columns="impact", values="Rxy")
    r.columns = [f"Rxy_{c}" for c in r.columns]
    r = r.reset_index()
    for imp in ["HIGH", "MODERATE"]:
        if f"Rxy_{imp}" in r:
            r[f"Rxy_{imp}_norm_LOW"] = r[f"Rxy_{imp}"] / r["Rxy_LOW"]
    return r


def read_observed(path):
    """CSV with columns metric,pop,value (pop empty for Rxy and ratio_* metrics)."""
    if not path:
        return {}
    o = pd.read_csv(path, comment="#").fillna("")
    return {(r.metric, r["pop"]): float(r.value) for _, r in o.iterrows()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("results")
    ap.add_argument("--out", default="summary")
    ap.add_argument("--observed", default=None, help="observed_values.csv")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    obs = read_observed(a.observed)

    raw = load(os.path.join(a.results, "*_inds.csv"))
    if raw is None:
        raise SystemExit(f"no *_inds.csv in {a.results}")
    ind = per_individual(raw)
    ind.to_csv(os.path.join(a.out, "per_individual.csv"), index=False)
    models = [m for m in MODEL_ORDER if m in ind.model.unique()]

    metrics = [f"{k}_{i}" for k in ["n_snps", "n_hom", "frac_snps", "frac_hom"] for i in IMPACTS]
    # means, not medians: HIGH homozygotes are sparse, so most individuals carry 0
    rep = ind.groupby(["model", "rep", "pop"])[metrics].mean().reset_index()
    rep.to_csv(os.path.join(a.out, "per_replicate.csv"), index=False)

    # small / large ratios per replicate
    w = rep.pivot_table(index=["model", "rep"], columns="pop", values=metrics)
    ratio = pd.DataFrame({f"ratio_{m}": w[(m, "small_stable")] / w[(m, "large_declining")]
                          for m in metrics}).replace([np.inf, -np.inf], np.nan).reset_index()

    # sites files have no model/rep columns: add them from the file name
    site_frames = []
    for f in sorted(glob.glob(os.path.join(a.results, "*_sites.csv"))):
        base = os.path.basename(f)[:-len("_sites.csv")]
        model, rep_s = base.rsplit("_rep", 1)
        d = pd.read_csv(f)
        d["model"], d["rep"] = model, int(rep_s)
        site_frames.append(d)
    if site_frames:
        r = rxy(pd.concat(site_frames, ignore_index=True))
        r.to_csv(os.path.join(a.out, "rxy.csv"), index=False)
        ratio = ratio.merge(r, on=["model", "rep"], how="left")

    test_cols = [c for c in ratio.columns if c.startswith("ratio_frac_hom_") or
                 (c.startswith("Rxy_") and "norm" not in c)]
    rows = []
    for m in models:
        sub = ratio[ratio.model == m]
        for c in [c for c in ratio.columns if c not in ("model", "rep")]:
            x = sub[c].dropna()
            rows.append({"model": m, "statistic": c, "n_reps": len(x),
                         "median": x.median() if len(x) else np.nan,
                         "q2.5": x.quantile(0.025) if len(x) else np.nan,
                         "q97.5": x.quantile(0.975) if len(x) else np.nan,
                         "observed": obs.get((c, ""), np.nan)})
    comp = pd.DataFrame(rows)
    comp.to_csv(os.path.join(a.out, "model_comparison.csv"), index=False)
    pd.set_option("display.width", 200)
    print("small_stable / large_declining and Rx/y, median [95% range] across replicates:")
    show = comp[comp.statistic.isin(test_cols)].copy()
    show["value"] = show.apply(lambda r: f"{r['median']:.3f} [{r['q2.5']:.3f}-{r['q97.5']:.3f}]", axis=1)
    print(show.pivot(index="statistic", columns="model", values="value")[models].to_string())

    rng = np.random.default_rng(1)

    def boxes(ax, values_by_pop, obs_by_pop=None):
        for x, pop in enumerate(POPS):
            v = values_by_pop[pop].dropna()
            if len(v):
                bp = ax.boxplot([v], positions=[x], widths=0.55, showfliers=False, patch_artist=True)
                bp["boxes"][0].set(facecolor="#e6e6e6", edgecolor="#888")
                ax.scatter(x + rng.uniform(-0.12, 0.12, len(v)), v, s=9, color=COL[pop], alpha=0.8, zorder=3)
            if obs_by_pop and pop in obs_by_pop:
                ax.hlines(obs_by_pop[pop], x - 0.35, x + 0.35, color="black", lw=2, zorder=4)
        ax.set_xticks([0, 1], ["larger-\ndeclining", "small-\nstable"], fontsize=8)
        ax.tick_params(axis="y", labelsize=7)

    # ---- fig 1 and fig 3: per-population values, rows = models, cols = impacts
    for fname, prefix, ylab in [("fig1_frac_hom_by_impact.png", "frac_hom", "fraction of homozygous SNPs"),
                                ("fig3_n_hom_by_impact.png", "n_hom", "number of homozygous SNPs")]:
        fig, axes = plt.subplots(len(models), 3, figsize=(8, 2.3 * len(models) + 0.6), squeeze=False)
        for r_, m in enumerate(models):
            for c_, imp in enumerate(IMPACTS):
                col = f"{prefix}_{imp}"
                vals = {p: rep.loc[(rep.model == m) & (rep["pop"] == p), col] for p in POPS}
                o = {p: obs[(col, p)] for p in POPS if (col, p) in obs}
                boxes(axes[r_, c_], vals, o)
                if r_ == 0:
                    axes[r_, c_].set_title(imp, fontsize=10)
                if c_ == 0:
                    axes[r_, c_].set_ylabel(f"{m}\n{ylab}", fontsize=8)
        fig.suptitle("Simulated (points = replicate means); black bar = observed", fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(a.out, fname), dpi=200)
        plt.close(fig)

    # ---- fig 2: the model test
    stats = [f"ratio_frac_hom_{i}" for i in IMPACTS] + [f"Rxy_{i}" for i in IMPACTS if f"Rxy_{i}" in ratio]
    fig, axes = plt.subplots(1, len(stats), figsize=(2.3 * len(stats), 3.4), squeeze=False)
    for ax, st in zip(axes[0], stats):
        data = [ratio.loc[ratio.model == m, st].dropna() for m in models]
        bp = ax.boxplot(data, positions=range(len(models)), widths=0.55, showfliers=False, patch_artist=True)
        for b in bp["boxes"]:
            b.set(facecolor="#e6e6e6", edgecolor="#888")
        for x, d in enumerate(data):
            ax.scatter(x + rng.uniform(-0.12, 0.12, len(d)), d, s=8, color="#555", alpha=0.7, zorder=3)
        ax.axhline(1, color="grey", ls=":", lw=0.8)
        if st.endswith("HIGH"):
            ax.set_yscale("log")   # sparse HIGH homozygotes give a long right tail
        if (st, "") in obs:
            ax.axhline(obs[(st, "")], color="#c0392b", lw=1.5, label="observed")
        ax.set_xticks(range(len(models)), models, rotation=45, fontsize=8)
        ax.set_title(st.replace("ratio_frac_hom_", "frac_hom small/large\n").replace("Rxy_", "Rx/y\n"),
                     fontsize=9)
        ax.tick_params(axis="y", labelsize=7)
    axes[0][0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "fig2_model_test.png"), dpi=200)
    plt.close(fig)

    # ---- fig 4: time course of frac_hom HIGH
    tc = load(os.path.join(a.results, "*_timecourse.csv"))
    if tc is not None:
        tc["impact"] = tc["type"].str.split("_").str[0]
        tc["mean_hom"] = pd.to_numeric(tc["mean_hom"], errors="coerce")
        g = tc.groupby(["model", "rep", "gen_ago", "pop", "impact"])["mean_hom"].sum().unstack("impact")
        g = g.astype(float)
        g["frac_hom_HIGH"] = g["HIGH"] / g[IMPACTS].sum(axis=1)
        g = g.reset_index()
        fig, axes = plt.subplots(1, len(models), figsize=(3.6 * len(models), 3.2), squeeze=False)
        for ax, m in zip(axes[0], models):
            for pop in POPS:
                s = g[(g.model == m) & (g["pop"] == pop)].groupby("gen_ago")["frac_hom_HIGH"]
                med = s.median()
                ax.plot(med.index, med.values, color=COL[pop], label=pop)
                ax.fill_between(med.index, s.quantile(0.1).values, s.quantile(0.9).values,
                                color=COL[pop], alpha=0.15, lw=0)
            ax.invert_xaxis()
            ax.set_title(m, fontsize=10)
            ax.set_xlabel("generations before sampling", fontsize=8)
            ax.tick_params(labelsize=7)
        axes[0][0].set_ylabel("frac_hom HIGH (population mean)", fontsize=8)
        axes[0][0].legend(frameon=False, fontsize=7)
        fig.tight_layout()
        fig.savefig(os.path.join(a.out, "fig4_timecourse.png"), dpi=200)
        plt.close(fig)

    print(f"\nWrote tables and figures to {a.out}/")


if __name__ == "__main__":
    main()
