import pandas as pd
import os

# ========= input / output =========
all_variants_file = "/home/yujie/260324-biomodel/clinvar_project/data/interim/clinvar_with_variant_group.tsv"
matched_file = "/home/yujie/260324-biomodel/clinvar_project/data/processed/clinvar_with_region_group.tsv"
outfile = "/home/yujie/260324-biomodel/clinvar_project/data/processed/clinvar_with_region_group_v2.tsv"

os.makedirs(os.path.dirname(outfile), exist_ok=True)

# 读入 Step 4 的全部高置信变异
df_all = pd.read_csv(all_variants_file, sep="\t", dtype={"chrom": str}, low_memory=False)

# 读入 Step 5 的 transcript-matched 结果
df_matched = pd.read_csv(matched_file, sep="\t", dtype={"chrom": str}, low_memory=False)

# 无论文件里有没有 variant_key，都重新构建，避免类型不一致
df_all["variant_key"] = list(zip(
    df_all["chrom"].astype(str),
    df_all["pos"].astype(int),
    df_all["ref"].astype(str),
    df_all["alt"].astype(str)
))

df_matched["variant_key"] = list(zip(
    df_matched["chrom"].astype(str),
    df_matched["pos"].astype(int),
    df_matched["ref"].astype(str),
    df_matched["alt"].astype(str)
))

# 已匹配到 transcript 的 noncoding 标注为 transcript_associated
df_matched["noncoding_subtype"] = df_matched["region_group"].map(
    lambda x: "transcript_associated" if x == "noncoding" else pd.NA
)

matched_keys = set(df_matched["variant_key"])

# 找出真正未匹配 transcript 的变异
df_unmatched = df_all[~df_all["variant_key"].isin(matched_keys)].copy()

# 这些补回为 intergenic noncoding
df_unmatched["region_group"] = "noncoding"
df_unmatched["noncoding_subtype"] = "intergenic"

# 补齐列
for col in df_matched.columns:
    if col not in df_unmatched.columns:
        df_unmatched[col] = pd.NA

for col in df_unmatched.columns:
    if col not in df_matched.columns:
        df_matched[col] = pd.NA

# 统一列顺序
df_unmatched = df_unmatched[df_matched.columns]

# 合并
df_final = pd.concat([df_matched, df_unmatched], ignore_index=True)

# 保存
df_final.to_csv(outfile, sep="\t", index=False)

print("Original all variants:", len(df_all))
print("Transcript-matched variants:", len(df_matched))
print("Added back as intergenic noncoding:", len(df_unmatched))
print("Final total variants:", len(df_final))

print("\nRegion group distribution:")
print(df_final["region_group"].value_counts(dropna=False))

print("\nNoncoding subtype distribution:")
print(df_final["noncoding_subtype"].value_counts(dropna=False))

print("\nCross-tab: region_group x variant_group")
print(pd.crosstab(df_final["region_group"], df_final["variant_group"]))

print("\nCross-tab: noncoding_subtype x variant_group")
print(pd.crosstab(df_final["noncoding_subtype"], df_final["variant_group"]))

print("\nSaved to", outfile)