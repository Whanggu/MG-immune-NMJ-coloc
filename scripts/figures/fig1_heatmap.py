apply_figure_style(font="Arial", sizes=(8, 7, 7))
fig, ax = plt.subplots(figsize=(6.7, 4.0))
im = ax.imshow(H4.values, cmap="viridis", vmin=0, vmax=1, aspect="auto")
yy, xx = np.where(H4.values > 0.8); ax.scatter(xx, yy, s=8, c="black", marker="o", linewidths=0)
ax.set_xticks(range(len(cols))); ax.set_xticklabels([lab(c) for c in cols], rotation=60, ha="right")
ax.set_yticks(range(len(rows))); ax.set_yticklabels([NAME[r] for r in rows])
for t, r in zip(ax.get_yticklabels(), rows):
    if r in ACH or r in ("RNASET2", "ATXN2", "CTLA4", "TNIP1", "TNFRSF11A", "PTPN22", "TBX18"): t.set_fontstyle("italic")
ax.axhline(len(rows) - 2.5, color="white", lw=1.5)
for x in (2.5, 14.5): ax.axvline(x, color="white", lw=1.5)
for x0, x1, t in [(0, 2, "GTEx tissue"), (3, 14, "OneK1K single-cell PBMC"), (15, 22, "Schmiedel sorted cells")]:
    ax.annotate(t, xy=((x0 + x1) / 2, -0.75), xycoords="data", ha="center", va="bottom", fontsize=7, annotation_clip=False)
ax2 = ax.twinx(); ax2.set_ylim(ax.get_ylim()); ax2.set_yticks(range(len(rows)))
ax2.set_yticklabels([bestgene(r) for r in rows], fontsize=7)
for s in ax2.spines.values(): s.set_visible(False)
ax2.tick_params(length=0); ax.tick_params(length=0); set_frame(ax, "none")
fig.subplots_adjust(right=0.74)
cax = fig.add_axes([0.955, 0.35, 0.015, 0.45])
cb = fig.colorbar(im, cax=cax); cb.set_ticks([0, 0.5, 0.8, 1]); cb.ax.tick_params(labelsize=7)
cb.set_label("Highest PP.H4 in window (● > 0.8)", fontsize=7)
ax.set_title("MG risk loci colocalize mainly with lymphocyte eQTLs; CHRNB1 only with muscle", loc="left", pad=16)
# Methods: Fig1_MG_coloc_heatmap.png
# 1. MG GWAS (Braun et al. 2024; harmonised GRCh38) restricted to 14 lead-locus windows (±1 Mb; MHC excluded; CHRNA1, CTLA4, ATXN2, RNASET2 and CHRNB1 added a priori).
# 2. coloc ABF (p1 = p2 = 1e-4, p12 = 1e-5; prior SD 0.2 GWAS, 0.15 eQTL) for every gene with ≥50 harmonised variants; alleles matched by position and allele, palindromic SNPs removed.
# 3. eQTL: GTEx v8 skeletal muscle, tibial nerve and whole blood; OneK1K single-cell PBMC (12 cell types) and Schmiedel 2018 sorted immune cells (8), from the eQTL Catalogue.
# 4. Colour: highest PP.H4 among genes in the window for that dataset; dot, PP.H4 > 0.8; right column, protein-coding gene with the highest PP.H4 > 0.8 (any gene where none).
fig.savefig("mg/Fig1_MG_coloc_heatmap.png")
found = render_check(fig, final_width_in=7.2, min_pt=7)
print({k: v for k, v in found.items() if v}, round(Image.open("mg/Fig1_MG_coloc_heatmap.png").size[0] / 400, 2))
im2 = Image.open("mg/Fig1_MG_coloc_heatmap.png"); im2.resize((720, round(im2.height * 720 / im2.width))).save(pathlib.Path(os.environ["CS_WORKDIR"]) / ".cache/whole.png")
plt.close(fig)