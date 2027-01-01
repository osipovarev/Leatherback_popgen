import pandas as pd
from scipy.stats import mannwhitneyu

dir_path = ""                                    # folder with load_per_individual.csv
file_name = "load_per_individual.csv"
df = pd.read_csv(dir_path + file_name)           # output of minimal_load.py

# observed small-stable minus large-declining fraction of homozygous SNPs (replace with exact values)
OBSERVED_DIFF = {
    "HIGH":     0.0205 - 0.0216,     # small lower
    "MODERATE": 0.4365 - 0.4435,     # small lower
    "LOW":      0.543  - 0.535,      # small higher
}
IMPACTS = ["HIGH", "MODERATE", "LOW"]

# 1. treat every model x replicate as one "virtual dataset" and analyse it like the real one,
#    once for each impact class
rows = []
for (model, rep), d in df.groupby(["model", "rep"]):
    for impact in IMPACTS:
        col = f"frac_hom_{impact}"
        small = d.loc[d["pop"] == "small_stable", col]
        large = d.loc[d["pop"] == "large_declining", col]
        diff = small.mean() - large.mean()
        p = mannwhitneyu(small, large).pvalue        # the same test as in the manuscript figure
        obs = OBSERVED_DIFF[impact]
        rows.append({
            "model": model, "rep": rep, "impact": impact,
            "mean_small": small.mean(), "mean_large": large.mean(),
            "diff": diff,
            "p": p,
            # same direction as the real data AND significant: "reproduces the figure"
            "same_dir_and_signif": (diff * obs > 0) and (p < 0.05),
            # at least as extreme as the real data, in the real data's direction
            "as_extreme_as_obs": (diff <= obs) if obs < 0 else (diff >= obs),
        })
reps = pd.DataFrame(rows)
reps.to_csv("per_replicate_tests.csv", index=False)

# 2. summarise each model x impact across replicates
summary = reps.groupby(["impact", "model"]).agg(
    n_reps=("diff", "size"),
    diff_mean=("diff", "mean"),                   # compare with the median: a gap means skew
    diff_median=("diff", "median"),
    diff_lo=("diff", lambda x: x.quantile(0.025)),
    diff_hi=("diff", lambda x: x.quantile(0.975)),
    share_as_extreme_as_obs=("as_extreme_as_obs", "mean"),
    share_same_dir_and_signif=("same_dir_and_signif", "mean"))
summary["observed"] = [OBSERVED_DIFF[i] for i in summary.index.get_level_values("impact")]
summary = summary.reindex(IMPACTS, level="impact")
print(summary.round(4).to_string())

# 3. the joint pattern: in how many replicates do ALL three classes reproduce the figure at once?
joint = (reps.groupby(["model", "rep"])["same_dir_and_signif"].all()
             .groupby("model").agg(["size", "mean"])
             .rename(columns={"size": "n_reps", "mean": "share_all_three_reproduced"}))
print("\nAll three impact classes in the observed direction and significant in the same replicate:")
print(joint.round(4).to_string())
