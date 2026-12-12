"""Write SuSiE-coloc inputs (discovery GWAS, or with argument MG_Chia2022 the secondary GWAS) (summary stats + 1000G EUR genotypes) for the gene-cell pairs in the paper.

Usage: MG_DATA=data MG_CACHE=.cache/mg python scripts/prep_susie.py
Writes $MG_CACHE/susie/<pair>.csv (snp, b1, v1, b2, v2), <pair>_geno.csv (dosage, SNP x 503) and index.csv,
read by susie_mg.R. Variants: +-500 kb around the window lead, allele-matched to 1000G, EUR MAF >= 0.01.
"""
import os, numpy as np, pandas as pd
import sys
exec(open(os.path.join(os.path.dirname(__file__), "mg_core.py")).read())
GW = sys.argv[1] if len(sys.argv) > 1 else "MG"
NG["MG_Chia2022"] = (1873, 36370)

PAIRS = [  # (window lead, gene symbol, eQTL dataset)
    ("rs4409785", "SESN3", "OneK1K_CD4_TCM"), ("rs12946510", "ORMDL3", "OneK1K_CD8_TEM"),
    ("rs12946510", "IKZF3", "GTEx_blood"), ("rs12946510", "GSDMB", "GTEx_blood"),
    ("rs2301436", "RNASET2", "GTEx_blood"), ("rs2301436", "RNASET2", "OneK1K_cDC2"),
    ("CHRNB1", "CHRNB1", "GTEx_muscle"), ("rs4766578", "MAPKAPK5-AS1", "Schmiedel_Th17_memory"),
    ("rs231779", "NBEAL1", "OneK1K_NK"), ("rs6433501", "CHRNA1", "GTEx_muscle"),
    ("rs2476601", "MAGI3", "OneK1K_CD4_TCM"), ("rs6861227", "TNIP1", "GTEx_blood")]
if GW == "MG_Chia2022":  # pairs carried into the secondary GWAS (revision)
    PAIRS = [("rs4409785", "SESN3", "OneK1K_CD4_TCM"), ("CHRNB1", "CHRNB1", "GTEx_muscle"), ("rs12946510", "IKZF3", "GTEx_blood"),
             ("rs12946510", "IKZF3", "Schmiedel_Treg_naive"), ("rs12946510", "ORMDL3", "OneK1K_B_naive"), ("rs6433501", "CHRNA1", "GTEx_muscle")]
LDKEY = {"rs2301436": "RNASET2", "rs4766578": "ATXN2", "rs231779": "CTLA4", "rs6433501": "CHRNA1"}  # LD file names; others use the lead
N_EQTL = {"GTEx_muscle": 706, "GTEx_blood": 670, "OneK1K_CD4_TCM": 954, "OneK1K_CD8_TEM": 946,
          "OneK1K_cDC2": 869, "OneK1K_NK": 951, "Schmiedel_Th17_memory": 89,
          "Schmiedel_Treg_naive": 89, "OneK1K_B_naive": 876}
ncase, nctrl = NG[GW]
N1 = 4 / (1 / ncase + 1 / nctrl); S1 = ncase / (ncase + nctrl)      # effective N, case fraction
sym = pd.read_csv(U + "gene_symbols.tsv", sep="\t").set_index("gene")["gene_id"]
win = {w["lead"]: w for w in WIN}
out = os.path.join(C, "susie" if GW == "MG" else f"susie_{GW}"); os.makedirs(out, exist_ok=True)
g = load_gwas(GW); idx = []
for lead, gene, ds in PAIRS:
    w = win[lead]; c = w["pos"]
    E = load_eqtl(ds); E = E[(E.locus == lead) & (E.molecular_trait_id == sym[gene])]
    E = E[~E.duplicated(["chrom", "pos38"], keep=False)]
    M = pair(g, E)
    M = M[(M.pos38 >= c - 500_000) & (M.pos38 <= c + 500_000)]
    L = pd.read_csv(U + f"slim/LD_1000G_EUR_{LDKEY.get(lead, lead)}.tsv.gz", sep="\t", dtype=str)
    L.columns = ["pos38", "ld_ref", "ld_alt", "geno"]; L["pos38"] = L.pos38.astype(int)
    L = L[~L.duplicated("pos38", keep=False)]
    M = M.merge(L, on="pos38")
    M = M[(M.ref == M.ld_ref) & (M.alt == M.ld_alt)]
    G = np.array([np.frombuffer(s.encode(), dtype=np.uint8) - 48 for s in M.geno])
    af = G.mean(1) / 2
    keep = (np.minimum(af, 1 - af) >= 0.01) & (G.std(1) > 0)
    M, G = M[keep].sort_values("pos38"), G[keep][np.argsort(M[keep].pos38.values)]
    name = f"{LDKEY.get(lead, lead)}_{gene}_{ds}"
    pd.DataFrame({"snp": "p" + M.pos38.astype(str), "b1": M.b_g, "v1": M.se ** 2, "b2": M.b_q, "v2": M.se_q ** 2}) \
        .to_csv(f"{out}/{name}.csv", index=False)
    np.savetxt(f"{out}/{name}_geno.csv", G, fmt="%d", delimiter=",")
    idx.append(dict(pair=name, file=f"{name}.csv", geno=f"{name}_geno.csv", N1=round(N1), s1=S1, N2=N_EQTL[ds], type2="quant", n=len(M)))
    print(name, len(M))
pd.DataFrame(idx).to_csv(f"{out}/index.csv", index=False)
