import pandas as pd
import os

infile = "/home/yujie/260324-biomodel/clinvar_project/data/processed/clinvar_with_region_group_v2.tsv"
outdir = "/home/yujie/260324-biomodel/clinvar_project/data/processed/subsets/"
os.makedirs(outdir, exist_ok=True)

df = pd.read_csv(infile, sep="\t", dtype={"chrom": str}, low_memory=False)

subsets = {
    "coding_SNV": df[(df["region_group"] == "coding") & (df["variant_group"] == "SNV")],
    "coding_nonSNV": df[(df["region_group"] == "coding") & (df["variant_group"] == "nonSNV")],
    "noncoding_SNV": df[(df["region_group"] == "noncoding") & (df["variant_group"] == "SNV")],
    "noncoding_nonSNV": df[(df["region_group"] == "noncoding") & (df["variant_group"] == "nonSNV")],
}

for name, subdf in subsets.items():
    path = os.path.join(outdir, f"{name}.tsv")
    subdf.to_csv(path, sep="\t", index=False)
    print(name, len(subdf), path)