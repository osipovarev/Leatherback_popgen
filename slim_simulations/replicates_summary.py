import glob
import pandas as pd

# 1. read all _inds.csv files into one table (one row = one simulated individual)
files = glob.glob("results/*_inds.csv")
df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)

# 2. sum the het and hom columns of each impact class
for impact in ["HIGH", "MODERATE", "LOW"]:
    for gt in ["het", "hom"]:
        cols = [c for c in df.columns if c.startswith(impact + "_") and c.endswith("_" + gt)]
        df[f"{impact}_{gt}"] = df[cols].sum(axis=1)

# 3. fraction of each individual's homozygous SNPs that are HIGH / MODERATE / LOW
df["total_hom"] = df[["HIGH_hom", "MODERATE_hom", "LOW_hom"]].sum(axis=1)
for impact in ["HIGH", "MODERATE", "LOW"]:
    df[f"frac_hom_{impact}"] = df[f"{impact}_hom"] / df["total_hom"]

keep = ["model", "rep", "pop", "ind",
        "HIGH_het", "HIGH_hom", "MODERATE_het", "MODERATE_hom", "LOW_het", "LOW_hom",
        "frac_hom_HIGH", "frac_hom_MODERATE", "frac_hom_LOW"]
df[keep].to_csv("load_per_individual.csv", index=False)

# 4. one value per population per replicate (mean over the sampled individuals)
per_rep = df.groupby(["model", "rep", "pop"])[keep[4:]].mean().reset_index()
per_rep.to_csv("load_per_replicate.csv", index=False)

# 5. small-stable / large-declining ratio per replicate, then summarise per model
wide = per_rep.pivot_table(index=["model", "rep"], columns="pop",
                           values=["frac_hom_HIGH", "frac_hom_MODERATE", "frac_hom_LOW"])
for impact in ["HIGH", "MODERATE", "LOW"]:
    col = f"frac_hom_{impact}"
    wide[("ratio", impact)] = wide[(col, "small_stable")] / wide[(col, "large_declining")]
print(wide["ratio"].groupby("model").median().round(3))
