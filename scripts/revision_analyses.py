"""Revision analyses (v1.1.0): prior and window sensitivity, dataset power,
EOMG/LOMG heterogeneity, CHRNA1 promoter LD and cross-GWAS consistency.

Inputs: results of run_coloc.py for the discovery GWAS (MG, EOMG, LOMG) and for
Chia 2022 (MG_Chia2022), the slim GWAS/eQTL files made by MG_fetch.py, and the
genotype matrices written by prep_susie.py (1000 Genomes EUR, n = 503).

Usage:
  python scripts/revision_analyses.py --disc results/MG_all_datasets_coloc_SMR.csv \
      --chia results/MG_Chia2022_replication_coloc_SMR.csv --susie susie_MG --out results_r1
"""
import argparse, json, os
import numpy as np, pandas as pd
from scipy import stats

exec(open(os.path.join(os.path.dirname(__file__), "mg_core.py")).read())

ap = argparse.ArgumentParser()
ap.add_argument("--disc", required=True); ap.add_argument("--chia", required=True)
ap.add_argument("--susie", default="susie_MG"); ap.add_argument("--out", default="results_r1")
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
P12 = [1e-6, 5e-6, 1e-5, 5e-5]

def reweight(df):
    """Exact prior sensitivity: only the H4 prior changes, so rescale PP.H4 and renormalise."""
    for p in P12:
        h = df[["PP_H0", "PP_H1", "PP_H2", "PP_H3", "PP_H4"]].values.copy()
        h[:, 4] *= p / 1e-5
        df[f"H4_{p:g}"] = h[:, 4] / h.sum(1)
    return df

D = reweight(pd.read_csv(a.disc)); C = reweight(pd.read_csv(a.chia))
M = D[D.gwas == "MG"]

# 1. prior sensitivity
rows = []
for p in P12:
    for nm, df in [("MG (Braun)", M), ("AChR+ MG (Chia)", C)]:
        s = df[df[f"H4_{p:g}"] > 0.8]
        rows.append([nm, p, len(s), s.locus.nunique(), ", ".join(sorted(s.locus.unique()))])
pd.DataFrame(rows, columns=["gwas", "p12", "pairs", "loci", "loci_list"]).to_csv(f"{a.out}/prior_sensitivity.csv", index=False)

# 2. window sensitivity for prioritized pairs (+-250 kb, +-500 kb, +-1 Mb around the lead)
LEADPOS = {LOCUS.get(w["lead"], w["lead"]): (str(w["chrom"]), int(w["pos"])) for w in WIN}
PAIRS = M[M.PP_H4 > 0.8].sort_values("PP_H4").drop_duplicates(["locus", "gene_id"], keep="last")
PAIRS = pd.concat([PAIRS, M[M.locus == "CHRNA1"].sort_values("PP_H4").tail(1)])
g = load_gwas("MG"); out = []
for ds, sub in PAIRS.groupby("dataset"):
    E = load_eqtl(ds)
    for _, r in sub.iterrows():
        Dd = E[(E.molecular_trait_id == r.gene_id)]; Dd = Dd[~Dd.duplicated(["chrom", "pos38"], keep=False)]
        Mx = pair(g, Dd); ch, lp = LEADPOS[r.locus]
        for w in [250_000, 500_000, 1_000_000]:
            m = Mx[(Mx.pos38 - lp).abs() <= w]
            pp = coloc(labf(m.b_g.values, m.se.values, 0.04), labf(m.b_q.values, m.se_q.values, 0.0225)) if len(m) >= 50 else [np.nan] * 5
            out.append(dict(locus=r.locus, gene=r.gene_id, dataset=ds, window_kb=w // 1000, n_snps=len(m), PP_H3=pp[3], PP_H4=pp[4]))
pd.DataFrame(out).to_csv(f"{a.out}/window_sensitivity.csv", index=False)

# 3. dataset power: loci with both signals (PP.H3 + PP.H4 > 0.8) and colocalizing loci
M = M.assign(both=M.PP_H3 + M.PP_H4 > 0.8, col=M.PP_H4 > 0.8)
pw = M.groupby(["dataset", "locus"])[["both", "col"]].max().groupby("dataset").sum()
pw.to_csv(f"{a.out}/dataset_power.csv")
imm = pw[pw.index.str.startswith(("OneK1K", "Schmiedel"))].sum(); mus = pw.loc["GTEx_muscle"]
odds, pf = stats.fisher_exact([[mus.col, mus.both - mus.col], [imm.col, imm.both - imm.col]])
print(f"muscle {mus.col}/{mus.both} vs immune {imm.col}/{imm.both}: Fisher P = {pf:.2g}")

# 4. EOMG vs LOMG heterogeneity at lead variants
gE, gL = load_gwas("EOMG"), load_gwas("LOMG"); het = []
for w in WIN:
    e = gE[gE.rsid == w["lead"]]; l = gL[gL.rsid == w["lead"]]
    if len(e) and len(l):
        e, l = e.iloc[0], l.iloc[0]; bl = l.b if l.ea == e.ea else -l.b
        z = (e.b - bl) / np.hypot(e.se, l.se)
        het.append(dict(lead=w["lead"], ea=e.ea, b_EOMG=e.b, se_EOMG=e.se, p_EOMG=e.p, b_LOMG=bl, se_LOMG=l.se, p_LOMG=l.p, z=z, p_het=2 * stats.norm.sf(abs(z))))
pd.DataFrame(het).to_csv(f"{a.out}/EOMG_LOMG_heterogeneity.csv", index=False)

# 5. CHRNA1 promoter LD (rs6433501 lead, rs16862847 promoter, rs35274388)
pfx = f"{a.susie}/CHRNA1_CHRNA1_GTEx_muscle"
if os.path.exists(pfx + "_geno.csv"):
    snp = pd.read_csv(pfx + ".csv").snp.str[1:].astype(int).values
    G = pd.read_csv(pfx + "_geno.csv", header=None).values.astype(float)
    pos = {"rs6433501": 174751939, "rs16862847": 174764872, "rs35274388": 174764492}
    idx = {k: np.where(snp == v)[0] for k, v in pos.items()}
    ks = [k for k in pos if len(idx[k])]
    r2 = pd.DataFrame([[np.corrcoef(G[idx[x][0]], G[idx[y][0]])[0, 1] ** 2 for y in ks] for x in ks], index=ks, columns=ks)
    r2.to_csv(f"{a.out}/CHRNA1_promoter_LD.csv")

# 6. cross-GWAS consistency of discovery pairs with PP.H4 > 0.8
d = D[(D.gwas == "MG") & (D.PP_H4 > 0.8)]
m = d.merge(C, on=["dataset", "locus", "gene_id"], how="left", suffixes=("", "_c"))
same = np.sign(m.b_smr) == np.sign(m.b_smr_c)
m["cls"] = np.where((m.PP_H4_c > 0.8) & same, "Consistent", np.where((m.PP_H4_c > 0.5) & same, "Suggestive", "Not supported"))
m.to_csv(f"{a.out}/cross_GWAS_consistency.csv", index=False)
print(m.cls.value_counts().to_dict())
