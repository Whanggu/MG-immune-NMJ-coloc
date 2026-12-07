SHORT = ["CD4 TCM eQTL (OneK1K)", "Muscle eQTL (GTEx)", "Muscle eQTL (GTEx)"]
apply_figure_style(font="Arial", sizes=(8, 7, 7))
fig, axs = plt.subplots(2, 3, figsize=(7.2, 4.0), sharex="col")
for j, (pr, loc, gene, qlab, note) in enumerate(PANELS):
    d = pd.read_csv(S + pr + ".csv"); G = pd.read_csv(S + pr + "_geno.csv", header=None).values.astype(float)
    pos = d.snp.str[1:].astype(int).values / 1e6
    z1 = (d.b1 / np.sqrt(d.v1)).values; z2 = (d.b2 / np.sqrt(d.v2)).values
    p1 = -np.log10(2 * stats.norm.sf(np.abs(z1))); p2 = -np.log10(2 * stats.norm.sf(np.abs(z2)))
    li = int(np.argmax(np.abs(z1)))
    Gc = G - G.mean(1, keepdims=True); x = Gc[li]
    r2 = ((Gc @ x) / (np.sqrt((Gc ** 2).sum(1) * (x ** 2).sum()) + 1e-12)) ** 2
    o = np.argsort(r2)
    for i, yv in enumerate([p1, p2]):
        ax = axs[i, j]
        ax.scatter(pos[o], yv[o], c=r2[o], cmap=cmap, norm=norm, s=6, linewidths=0)
        ax.scatter(pos[li], yv[li], marker="D", s=22, c="#7b3294", edgecolors="black", linewidths=0.5, zorder=3)
        ax.margins(x=0.02); ax.set_ylim(0, yv.max() * 1.55)
        if i == 0 and p1.max() > 7: ax.axhline(-np.log10(5e-8), color="0.5", lw=0.6, ls="--")
        ax.text(0.03, 0.97, "MG GWAS" if i == 0 else SHORT[j] + "\n" + note, transform=ax.transAxes, va="top", fontsize=7)
        if j == 0: ax.set_ylabel(r"$-\log_{10}P$")
    axs[1, j].set_xlabel(f"Chr {chrom[loc]} position (Mb, GRCh38)")
    axs[0, j].set_title(gene, loc="left", fontstyle="italic")
    panel_letter(axs[0, j], "abc"[j])
fig.subplots_adjust(right=0.87, wspace=0.32, hspace=0.14)
cax = fig.add_axes([0.915, 0.3, 0.012, 0.4]); cb = fig.colorbar(sm, cax=cax, ticks=[0, .2, .4, .6, .8, 1]); cb.ax.tick_params(labelsize=7)
cb.set_label("$r^2$ with GWAS lead (1000G EUR)", fontsize=7)
# Methods: Fig2_MG_regional.png
# 1. MG GWAS (Braun et al. 2024) and eQTL statistics within ±500 kb of the GWAS lead, restricted to variants present in 1000 Genomes phase 3 EUR (GRCh38 lift; MAF ≥ 0.01) with matching alleles.
# 2. eQTL: SESN3 in OneK1K CD4+ central-memory T cells (n = 954); CHRNB1 and CHRNA1 in GTEx v8 skeletal muscle (n = 706), via the eQTL Catalogue.
# 3. Colour: LD r² with the strongest GWAS variant in the window (purple diamond), from 503 EUR genotypes; dashed line, P = 5e-8.
# 4. Colocalization posteriors from coloc ABF and SuSiE-coloc (coloc 5.2.3) as annotated.
fig.savefig("mg/Fig2_MG_regional.png")
found = render_check(fig, final_width_in=7.2, min_pt=7)
print({k: v for k, v in found.items() if v}, round(Image.open("mg/Fig2_MG_regional.png").size[0] / 400, 2))
plt.close(fig)