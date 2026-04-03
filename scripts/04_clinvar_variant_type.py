import pandas as pd

infile = "/home/yujie/260324-biomodel/clinvar_project/data/interim/clinvar_basic_filtered.tsv"
outfile = "/home/yujie/260324-biomodel/clinvar_project/data/interim/clinvar_with_variant_group.tsv"

df = pd.read_csv(infile, sep="\t", dtype={"chrom": str}, low_memory=False)

def classify_variant(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    else:
        return "nonSNV"

df["variant_group"] = df.apply(lambda row: classify_variant(str(row["ref"]), str(row["alt"])), axis=1)

df.to_csv(outfile, sep="\t", index=False)

print("Total variants:", len(df))
print("\nVariant group distribution:")
print(df["variant_group"].value_counts())

print("\nCross-tab with pathogenicity label:")
print(pd.crosstab(df["variant_group"], df["clnsig_simple"]))

print("\nSaved to", outfile)