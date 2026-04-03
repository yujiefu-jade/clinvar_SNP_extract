import pandas as pd
import os

infile = "/home/yujie/260324-biomodel/clinvar_project/data/processed/clinvar_with_region_group_v2.tsv"
outfile = "/home/yujie/260324-biomodel/clinvar_project/data/processed/clinvar_with_region_group_v2_clean.tsv"

os.makedirs(os.path.dirname(outfile), exist_ok=True)

df = pd.read_csv(infile, sep="\t", dtype={"chrom": str}, low_memory=False)

keep_cols = [
    "chrom",
    "pos",
    "ref",
    "alt",
    "id",
    "clnsig",
    "clnsig_simple",
    "label",
    "clnrevstat",
    "stars",
    "geneinfo",
    "variant_group",
    "region_group",
    "noncoding_subtype"
]

# 如果 transcript_id 存在，也保留
if "transcript_id" in df.columns:
    keep_cols.append("transcript_id")

# 只保留实际存在的列
keep_cols = [c for c in keep_cols if c in df.columns]

df_clean = df[keep_cols].copy()

df_clean.to_csv(outfile, sep="\t", index=False)

print("Original columns:", len(df.columns))
print("Clean columns:", len(df_clean.columns))
print("Rows:", len(df_clean))
print("Saved to", outfile)
print("\nColumns kept:")
print(df_clean.columns.tolist())