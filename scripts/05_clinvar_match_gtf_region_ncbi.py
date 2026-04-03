import pandas as pd
import pyranges as pr
import os

# ========= input / output =========
clinvar_file = "/home/yujie/260324-biomodel/clinvar_project/data/interim/clinvar_with_variant_group.tsv"
gtf_file = "/home/yujie/260324-biomodel/clinvar_project/data/raw/GCF_000001405.40_GRCh38.p14_genomic.gtf"
outfile = "/home/yujie/260324-biomodel/clinvar_project/data/processed/clinvar_with_region_group.tsv"

os.makedirs(os.path.dirname(outfile), exist_ok=True)

chrom_map = {
    "1": "NC_000001.11", "2": "NC_000002.12", "3": "NC_000003.12", "4": "NC_000004.12",
    "5": "NC_000005.10", "6": "NC_000006.12", "7": "NC_000007.14", "8": "NC_000008.11",
    "9": "NC_000009.12", "10": "NC_000010.11", "11": "NC_000011.10", "12": "NC_000012.12",
    "13": "NC_000013.11", "14": "NC_000014.9", "15": "NC_000015.10", "16": "NC_000016.10",
    "17": "NC_000017.11", "18": "NC_000018.10", "19": "NC_000019.10", "20": "NC_000020.11",
    "21": "NC_000021.9", "22": "NC_000022.11", "X": "NC_000023.11", "Y": "NC_000024.10",
    "chr1": "NC_000001.11", "chr2": "NC_000002.12", "chr3": "NC_000003.12", "chr4": "NC_000004.12",
    "chr5": "NC_000005.10", "chr6": "NC_000006.12", "chr7": "NC_000007.14", "chr8": "NC_000008.11",
    "chr9": "NC_000009.12", "chr10": "NC_000010.11", "chr11": "NC_000011.10", "chr12": "NC_000012.12",
    "chr13": "NC_000013.11", "chr14": "NC_000014.9", "chr15": "NC_000015.10", "chr16": "NC_000016.10",
    "chr17": "NC_000017.11", "chr18": "NC_000018.10", "chr19": "NC_000019.10", "chr20": "NC_000020.11",
    "chr21": "NC_000021.9", "chr22": "NC_000022.11", "chrX": "NC_000023.11", "chrY": "NC_000024.10",
}

def get_variant_keys(overlap_df):
    """稳健提取 overlap 结果中的 variant_key。"""
    if overlap_df is None or overlap_df.empty:
        return set()
    if "variant_key" in overlap_df.columns:
        return set(overlap_df["variant_key"])
    return set()

# ========= read ClinVar =========
df = pd.read_csv(clinvar_file, sep="\t", dtype={"chrom": str}, low_memory=False)
df = df[df["chrom"].isin(chrom_map.keys())].copy()

df["variant_key"] = list(zip(
    df["chrom"].astype(str),
    df["pos"].astype(int),
    df["ref"].astype(str),
    df["alt"].astype(str)
))

df["Chromosome"] = df["chrom"].map(chrom_map)
df["Start"] = df["pos"] - 1
df["End"] = df["Start"] + df["ref"].astype(str).str.len()

clinvar_gr = pr.PyRanges(df)

# ========= read GTF =========
gtf = pr.read_gtf(gtf_file, rename_attr=True)

main_chroms = set(chrom_map.values())
gtf = gtf[gtf.Chromosome.isin(main_chroms)]

gtf_cds = gtf[gtf.Feature == "CDS"]
gtf_utr = gtf[gtf.Feature == "UTR"]
gtf_exon = gtf[gtf.Feature == "exon"]
gtf_transcript = gtf[gtf.Feature == "transcript"]

# ========= coding: CDS =========
cds_overlap = clinvar_gr.join(gtf_cds, apply_strand_suffix=False).as_df()
cds_overlap["region_group"] = "coding"
coding_keys = get_variant_keys(cds_overlap)

# ========= remaining =========
remaining = df[~df["variant_key"].isin(coding_keys)].copy()
remaining_gr = pr.PyRanges(remaining)

# ========= noncoding: UTR =========
utr_overlap = remaining_gr.join(gtf_utr, apply_strand_suffix=False).as_df()
utr_overlap["region_group"] = "noncoding"
utr_keys = get_variant_keys(utr_overlap)

remaining2 = remaining[~remaining["variant_key"].isin(utr_keys)].copy()
remaining2_gr = pr.PyRanges(remaining2)

# ========= noncoding: exon =========
exon_overlap = remaining2_gr.join(gtf_exon, apply_strand_suffix=False).as_df()
exon_overlap["region_group"] = "noncoding"
exon_keys = get_variant_keys(exon_overlap)

remaining3 = remaining2[~remaining2["variant_key"].isin(exon_keys)].copy()
remaining3_gr = pr.PyRanges(remaining3)

# ========= noncoding: transcript =========
transcript_overlap = remaining3_gr.join(gtf_transcript, apply_strand_suffix=False).as_df()
transcript_overlap["region_group"] = "noncoding"

# ========= merge =========
out_df = pd.concat(
    [cds_overlap, utr_overlap, exon_overlap, transcript_overlap],
    axis=0,
    ignore_index=True
)

# 只保留匹配到 transcript_id 的记录
if "transcript_id" in out_df.columns:
    out_df = out_df[~out_df["transcript_id"].isna()].copy()

# 优先级：coding > noncoding
priority_map = {"coding": 0, "noncoding": 1}
out_df["priority"] = out_df["region_group"].map(priority_map)

# 每个变异只保留一条记录
out_df = out_df.sort_values(by=["variant_key", "priority"])
out_df_unique = out_df.drop_duplicates(subset=["variant_key"], keep="first").copy()

out_df_unique.to_csv(outfile, sep="\t", index=False)

print("Total input variants:", len(df))
print("Matched unique variants:", len(out_df_unique))

print("\nRegion group distribution:")
print(out_df_unique["region_group"].value_counts(dropna=False))

print("\nCross-tab: region_group x variant_group")
print(pd.crosstab(out_df_unique["region_group"], out_df_unique["variant_group"]))

print("\nCross-tab: region_group x clnsig_simple")
print(pd.crosstab(out_df_unique["region_group"], out_df_unique["clnsig_simple"]))

print("\nSaved to", outfile)