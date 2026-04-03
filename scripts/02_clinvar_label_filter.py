import pandas as pd

infile = "/home/yujie/260324-biomodel/clinvar_project/data/interim/clinvar_parsed.tsv"
outfile = "/home/yujie/260324-biomodel/clinvar_project/data/interim/clinvar_label_filtered.tsv"

df = pd.read_csv(infile, sep="\t")

def simplify_clnsig(x):
    if pd.isna(x):
        return None

    x = str(x).strip()

    if x == "Pathogenic":
        return "pathogenic"
    elif x == "Likely_pathogenic":
        return "likely_pathogenic"
    elif x == "Pathogenic/Likely_pathogenic":
        return "likely_pathogenic"

    elif x == "Benign":
        return "benign"
    elif x == "Likely_benign":
        return "likely_benign"
    elif x == "Benign/Likely_benign":
        return "likely_benign"

    elif x == "Uncertain_significance":
        return "vus"
    else:
        return "other"

df["clnsig_simple"] = df["clnsig"].apply(simplify_clnsig)

keep = {"pathogenic", "likely_pathogenic", "benign", "likely_benign"}
df2 = df[df["clnsig_simple"].isin(keep)].copy()

def to_binary_label(x):
    if x in {"pathogenic", "likely_pathogenic"}:
        return 1
    elif x in {"benign", "likely_benign"}:
        return 0
    return None

df2["label"] = df2["clnsig_simple"].apply(to_binary_label)

df2.to_csv(outfile, sep="\t", index=False)

print("Original size:", len(df))
print("Filtered size:", len(df2))
print(df2["clnsig_simple"].value_counts())
print("Saved to", outfile)