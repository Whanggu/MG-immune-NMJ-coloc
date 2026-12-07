# Shared functions for the MG colocalization analysis (exec at the top of each cell).
import os, json, glob, numpy as np, pandas as pd
from scipy import stats
from scipy.special import logsumexp
U = os.environ.get("MG_DATA", "data/").rstrip("/") + "/"
C = os.environ.get("MG_CACHE", ".cache/mg/")
PAL = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
WIN = json.load(open(U + "windows_v2.json"))
LOCUS = {w["lead"]: (w["gwas"].split("(")[-1].rstrip(")") if w["p"] is None else w["lead"]) for w in WIN}
NG = {"MG": (5708, 432028), "EOMG": (1391, 22407), "LOMG": (2404, 64103)}

def labf(b, se, W):
    V = se ** 2; z = b / se; r = W / (W + V)
    return 0.5 * (np.log(1 - r) + r * z ** 2)

def coloc(l1, l2, p1=1e-4, p2=1e-4, p12=1e-5):
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    h3 = np.log(p1) + np.log(p2) + s1 + s2 + np.log1p(-np.exp(min(s12 - (s1 + s2), -1e-12)))
    h = np.array([0, np.log(p1) + s1, np.log(p2) + s2, h3, np.log(p12) + s12])
    return np.exp(h - logsumexp(h))

def smr(bx, sx, by, sy):
    zx, zy = bx / sx, by / sy
    T = zx ** 2 * zy ** 2 / (zx ** 2 + zy ** 2)
    b = by / bx
    return b, abs(b) / np.sqrt(T), stats.chi2.sf(T, 1), zx ** 2

def load_gwas(name):
    g = pd.read_csv(U + f"slim/GWAS_{name}_windows.tsv.gz", sep="\t", dtype={"chrom": str})
    g["b"] = np.where(g.beta.notna(), g.beta, np.log(g.odds_ratio))
    g = g[np.isfinite(g.b) & (g.se > 0)]
    g = g[~g.duplicated(["chrom", "pos38"], keep=False)]
    return g[["rsid", "chrom", "pos38", "ea", "oa", "b", "se", "p", "eaf"]]

def load_eqtl(label):
    e = pd.read_csv(U + f"slim/eQTL_{label}.tsv.gz", sep="\t", dtype={"chromosome": str})
    e = e[(e.se > 0) & e.beta.notna()]
    return e.rename(columns={"chromosome": "chrom", "position": "pos38", "beta": "b_q", "se": "se_q", "pvalue": "p_q"})

def pair(g, E):
    M = E.merge(g, on=["chrom", "pos38"])
    s = np.where((M.ea == M.alt) & (M.oa == M.ref), 1, np.where((M.ea == M.ref) & (M.oa == M.alt), -1, 0))
    pal = np.array([(a, c) in PAL for a, c in zip(M.ref, M.alt)])
    M = M.assign(sgn=s)[(s != 0) & (~pal)]
    return M.assign(b_g=M.sgn * M.b)   # GWAS effect per eQTL ALT allele

def run(gname, label, min_snps=50):
    g = load_gwas(gname); E = load_eqtl(label); rows = []
    for (loc, gene), D in E.groupby(["locus", "molecular_trait_id"]):
        D = D[~D.duplicated(["chrom", "pos38"], keep=False)]
        M = pair(g, D)
        if len(M) < min_snps: continue
        pp = coloc(labf(M.b_g.values, M.se.values, 0.2 ** 2), labf(M.b_q.values, M.se_q.values, 0.15 ** 2))
        top = M.loc[M.p_q.idxmin()]
        b, se, p, z2 = smr(top.b_q, top.se_q, top.b_g, top.se)
        rows.append(dict(gwas=gname, dataset=label, locus=LOCUS.get(loc, loc), gene_id=gene, n_snps=len(M),
                         PP_H0=pp[0], PP_H1=pp[1], PP_H2=pp[2], PP_H3=pp[3], PP_H4=pp[4],
                         top_eqtl_pos=int(top.pos38), top_eqtl_p=top.p_q, gwas_p_at_top=top.p, min_gwas_p=M.p.min(),
                         b_smr=b, se_smr=se, p_smr=p, z2_eqtl=z2))
    return pd.DataFrame(rows)
