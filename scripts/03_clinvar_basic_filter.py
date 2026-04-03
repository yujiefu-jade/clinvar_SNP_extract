import pandas as pd

infile = "/home/yujie/260324-biomodel/clinvar_project/data/interim/clinvar_label_filtered.tsv"
outfile = "/home/yujie/260324-biomodel/clinvar_project/data/interim/clinvar_basic_filtered.tsv"

df = pd.read_csv(infile, sep="\t", dtype={"chrom": str}, low_memory=False)

# 1. 去掉影响长度 > 64 bp 的变异
df = df[df["affected_len"] <= 64].copy()

# 2. 只保留核基因组标准染色体
valid_chroms = {str(i) for i in range(1, 23)} | {"X", "Y"} | {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
df = df[df["chrom"].isin(valid_chroms)].copy()

# 3. review status 映射到星级
def review_status_to_stars(x):
    if pd.isna(x):
        return 0

    s = str(x).strip()

    if s == "practice_guideline":
        return 4
    elif s == "reviewed_by_expert_panel":
        return 3
    elif s == "criteria_provided,_multiple_submitters,_no_conflicts":
        return 2
    elif s == "criteria_provided,_single_submitter":
        return 1
    else:
        return 0

df["stars"] = df["clnrevstat"].apply(review_status_to_stars)

# 只保留 >= 2 stars
df2 = df[df["stars"] >= 2].copy()

df2.to_csv(outfile, sep="\t", index=False)

print("After length + chromosome filter:", len(df))
print("After stars >= 2 filter:", len(df2))
print("\nStars distribution:")
print(df2["stars"].value_counts(dropna=False))

print("\nTop review status values after filter:")
print(df2["clnrevstat"].value_counts(dropna=False).head(20))

print("\nPathogenicity label distribution after filter:")
print(df2["clnsig_simple"].value_counts(dropna=False))

print("\nSaved to", outfile)