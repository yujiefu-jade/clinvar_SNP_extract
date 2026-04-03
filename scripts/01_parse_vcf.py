from cyvcf2 import VCF
import pandas as pd
from tqdm import tqdm

vcf_path = "/home/yujie/260324-biomodel/clinvar_project/data/raw/clinvar_20241001.vcf"
out_path = "/home/yujie/260324-biomodel/clinvar_project/data/interim/clinvar_parsed.tsv"

vcf = VCF(vcf_path)

records = []

for variant in tqdm(vcf):
    chrom = variant.CHROM
    pos = variant.POS
    ref = variant.REF
    alts = variant.ALT

    clnsig = variant.INFO.get("CLNSIG")
    review_status = variant.INFO.get("CLNREVSTAT")
    geneinfo = variant.INFO.get("GENEINFO")
    clnvc = variant.INFO.get("CLNVC")   # variant type
    clnvi = variant.INFO.get("CLNVI")

    for alt in alts:
        records.append({
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "id": variant.ID,
            "qual": variant.QUAL,
            "filter": variant.FILTER,
            "clnsig": clnsig,
            "clnrevstat": review_status,
            "geneinfo": geneinfo,
            "clnvc": clnvc,
            "clnvi": clnvi,
            "ref_len": len(ref),
            "alt_len": len(alt),
            "affected_len": max(len(ref), len(alt))
        })

df = pd.DataFrame(records)
df.to_csv(out_path, sep="\t", index=False)
print(f"Saved to {out_path}")
print(df.head())