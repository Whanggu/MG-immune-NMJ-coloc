"""Run coloc ABF + SMR for every GWAS x eQTL dataset pair.

Usage:
  MG_DATA=data python scripts/run_coloc.py --gwas MG EOMG LOMG --out results/MG_all_datasets_coloc_SMR.csv
  MG_DATA=data python scripts/run_coloc.py --gwas MG_Chia2022 --min-eaf 0.01 --out results/MG_Chia2022_replication_coloc_SMR.csv

Inputs (made by MG_fetch.py): $MG_DATA/windows_v2.json, $MG_DATA/slim/GWAS_<name>_windows.tsv.gz,
$MG_DATA/slim/eQTL_<label>.tsv.gz; gene symbols from $MG_DATA/gene_symbols.tsv.
"""
import argparse, glob, os, sys, pandas as pd, numpy as np
sys.path.insert(0, os.path.dirname(__file__))
exec(open(os.path.join(os.path.dirname(__file__), "mg_core.py")).read())

ap = argparse.ArgumentParser()
ap.add_argument("--gwas", nargs="+", default=["MG", "EOMG", "LOMG"])
ap.add_argument("--datasets", nargs="*", help="eQTL labels; default: all eQTL_*.tsv.gz in $MG_DATA/slim")
ap.add_argument("--min-eaf", type=float, default=None, help="drop GWAS variants with EAF outside [x, 1-x]")
ap.add_argument("--out", required=True)
a = ap.parse_args()

if a.min_eaf is not None:
    _load = load_gwas
    def load_gwas(name):
        g = _load(name)
        return g[(g.eaf >= a.min_eaf) & (g.eaf <= 1 - a.min_eaf)]

labels = a.datasets or sorted(os.path.basename(f)[5:-7] for f in glob.glob(U + "slim/eQTL_*.tsv.gz"))
res = pd.concat([run(g, l) for g in a.gwas for l in labels], ignore_index=True)
sym = pd.read_csv(U + "gene_symbols.tsv", sep="\t")
res = res.merge(sym, on="gene_id", how="left")
res["gene"] = res.gene.fillna(res.gene_id)
res["p_smr_bonf"] = (res.p_smr * res.groupby("gwas").p_smr.transform("size")).clip(upper=1)
cols = ["gwas", "dataset", "locus", "gene_id", "gene"] + [c for c in res.columns if c not in ("gwas", "dataset", "locus", "gene_id", "gene")]
os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
res[cols].to_csv(a.out, index=False)
print(len(res), "tests ->", a.out)
