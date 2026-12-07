"""Downloads for the myasthenia gravis (MG) colocalization study (run on the Mac).

  1. GWAS Catalog full summary statistics (harmonised, GRCh38) for MG overall, early-onset and late-onset MG
     (Braun et al. 2024 Nat Commun; GCST90432156/7/8) and AChR+ MG (Chia et al. 2022 PNAS; GCST90093061).
  2. Lead-locus windows (+/-1 Mb) are defined from the data (P < 5e-8 in any MG GWAS, 1-Mb clumping; MHC kept but flagged).
  3. eQTL Catalogue regional statistics for those windows only (HTTP range requests on tabix files):
     GTEx v8 skeletal muscle, tibial nerve, whole blood; OneK1K single-cell PBMC (all cell types);
     Schmiedel 2018 immune cell types.
Slim gzipped copies go to ../data/slim/ (these are the files to share). Each step leaves a .done
marker, so the script can be re-run after an interruption and continues where it stopped.
Usage:  cd "<project>/scripts" && python3 MG_fetch.py            (all steps)
        python3 MG_fetch.py gwas windows eqtl                     (chosen steps)
"""
import struct, zlib, gzip, os, ssl, sys, time, json, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "data"); RAW = os.path.join(OUT, "raw"); SLIM = os.path.join(OUT, "slim")
for _d in (OUT, RAW, SLIM): os.makedirs(_d, exist_ok=True)
CA = os.path.expanduser("~/macos_ca.pem")
ctx = ssl.create_default_context(cafile=CA) if os.path.exists(CA) else ssl.create_default_context()
OP = urllib.request.build_opener(urllib.request.ProxyHandler({}), urllib.request.HTTPSHandler(context=ctx))

def get(url, a=None, b=None, tries=10):
    for i in range(tries):
        try:
            h = {"Range": f"bytes={a}-{b-1}"} if a is not None else {}
            r = OP.open(urllib.request.Request(url, headers=h), timeout=180)
            if a is not None and r.status != 206:
                r.close(); raise RuntimeError(f"server ignored the byte range (HTTP {r.status}) for {url}")
            d = r.read(); time.sleep(0.5); return d
        except Exception as e:
            w = min(20 * (i + 1), 120)
            print(f"   retry {i+1} {type(e).__name__} {str(e)[:60]} (wait {w}s)", flush=True); time.sleep(w)
    raise RuntimeError("download failed: " + url)

def read_tbi(data):
    d = gzip.decompress(data); p = 4
    n_ref, fmt, cs, cb, ce, meta, skip, l_nm = struct.unpack_from("<8i", d, p); p += 32
    names = d[p:p+l_nm].split(b"\0")[:-1]; p += l_nm; refs = {}
    for name in names:
        (n_bin,) = struct.unpack_from("<i", d, p); p += 4
        for _ in range(n_bin):
            b, n_chunk = struct.unpack_from("<Ii", d, p); p += 8 + 16*n_chunk
        (n_intv,) = struct.unpack_from("<i", d, p); p += 4
        refs[name.decode()] = list(struct.unpack_from("<%dQ" % n_intv, d, p)); p += 8*n_intv
    return refs, cs, cb

def inflate(buf):
    out = []; p = 0
    while p + 18 <= len(buf) and buf[p:p+2] == b"\x1f\x8b":
        bsize = struct.unpack_from("<H", buf, p+16)[0] + 1
        if p + bsize > len(buf): break
        out.append(zlib.decompress(buf[p+18:p+bsize-8], -15)); p += bsize
    return b"".join(out)

STEP = 8_000_000

def region_lines(url, refs, cs, cb, c, beg, end):
    """yield raw lines of a tabix-indexed bgzip file overlapping chrom c, beg..end"""
    key = c if c in refs else ("chr" + c if "chr" + c in refs else c.replace("chr", ""))
    ioff = refs[key]; w0, w1 = beg >> 14, (end >> 14) + 1
    voff = ioff[min(w0, len(ioff)-1)]; start, uoff = voff >> 16, voff & 0xFFFF
    stop = (ioff[w1] >> 16) + 70000 if w1 < len(ioff) else start + 60_000_000
    step = STEP; pos = start; tail = b""; first = True
    while pos < stop:
        buf = get(url, pos, min(pos + step + 70000, stop))
        # consume only whole BGZF blocks that start before pos+step
        p = 0; chunks = []
        while p + 18 <= len(buf) and buf[p:p+2] == b"\x1f\x8b" and p < step:
            bs = struct.unpack_from("<H", buf, p+16)[0] + 1
            if p + bs > len(buf): break
            chunks.append(zlib.decompress(buf[p+18:p+bs-8], -15)); p += bs
        if p == 0:
            print("   WARNING: no BGZF block at offset", pos, "- first bytes:", buf[:120], flush=True); break
        text = tail + b"".join(chunks)
        if first: text = text[uoff:]; first = False
        lines = text.split(b"\n"); tail = lines.pop()
        last_pos = None
        for ln in lines:
            if not ln or ln.startswith(b"#"): continue
            f = ln.split(b"\t", max(cs, cb))
            try: q = int(f[cb-1])
            except (ValueError, IndexError): continue
            if f[cs-1].decode().replace("chr", "") != c.replace("chr", ""): continue
            last_pos = q
            if beg <= q <= end: yield ln
        pos += p
        if last_pos is not None and last_pos > end: break

def header_line(url, prefix=None):
    txt = inflate(get(url, 0, 600000))
    for ln in txt.split(b"\n"):
        if prefix is None: return ln.decode()
        if ln.startswith(prefix): return ln.decode()
    raise RuntimeError("header not found in first 600 kB: " + url)

GCST = {"MG": "GCST90432156", "EOMG": "GCST90432157", "LOMG": "GCST90432158", "MG_Chia2022": "GCST90093061"}
GWAS_FTP = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
EQTL = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats"
API = "https://www.ebi.ac.uk/eqtl/api/v2/datasets/"

def gcst_dir(acc):
    n = int(acc[4:]); lo = (n - 1) // 1000 * 1000 + 1
    return f"{GWAS_FTP}/GCST{lo:08d}-GCST{lo + 999:08d}/{acc}/"

def listing(url):
    import re
    html = get(url).decode("utf-8", "replace")
    return [h for h in re.findall(r'href="([^"?/][^"]*)"', html)]

def download(url, path):
    """whole-file download with resume"""
    if os.path.exists(path + ".done"): print(" ", os.path.basename(path), "already done"); return
    have = os.path.getsize(path) if os.path.exists(path) else 0
    for i in range(20):
        try:
            h = {"Range": f"bytes={have}-"} if have else {}
            r = OP.open(urllib.request.Request(url, headers=h), timeout=300)
            total = r.headers.get("Content-Range", "").split("/")[-1] or r.headers.get("Content-Length")
            with open(path, "ab" if have and r.status == 206 else "wb") as f:
                if not (have and r.status == 206): have = 0
                while True:
                    b = r.read(1 << 20)
                    if not b: break
                    f.write(b); have += len(b)
                    if have % (50 << 20) < (1 << 20): print(f"    {os.path.basename(path)} {have/1e6:.0f} MB / {int(total)/1e6 if total and total.isdigit() else 0:.0f} MB", flush=True)
            open(path + ".done", "w").close(); print("  done", os.path.basename(path), f"{have/1e6:.0f} MB", flush=True); return
        except Exception as e:
            w = min(20 * (i + 1), 180); print(f"   retry {i+1} {type(e).__name__} {str(e)[:60]} (wait {w}s)", flush=True); time.sleep(w)
            have = os.path.getsize(path) if os.path.exists(path) else 0
    raise RuntimeError("download failed: " + url)

def step_gwas():
    for name, acc in GCST.items():
        d = gcst_dir(acc); files = listing(d)
        print(name, acc, "files:", files, flush=True)
        url = None
        if "harmonised/" in files:
            h = [f for f in listing(d + "harmonised/") if f.endswith(".h.tsv.gz")]
            if h: url = d + "harmonised/" + h[0]
        if url is None:
            t = [f for f in files if f.endswith((".tsv.gz", ".txt.gz", ".gz")) and "yaml" not in f]
            url = d + t[0]
        print("  ->", url, flush=True)
        download(url, os.path.join(RAW, f"{name}_{acc}.tsv.gz"))

COLS = {"chrom": ["hm_chrom", "chromosome", "chr", "CHR"], "pos": ["hm_pos", "base_pair_location", "pos", "BP"],
        "ea": ["hm_effect_allele", "effect_allele", "A1"], "oa": ["hm_other_allele", "other_allele", "A2"],
        "beta": ["hm_beta", "beta", "BETA"], "or": ["hm_odds_ratio", "odds_ratio", "OR"], "se": ["standard_error", "se", "SE"],
        "p": ["p_value", "pvalue", "P"], "eaf": ["hm_effect_allele_frequency", "effect_allele_frequency", "eaf"],
        "rsid": ["hm_rsid", "rsid", "variant_id", "SNP"]}

def gwas_rows(path):
    with gzip.open(path, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {k: next((hdr.index(c) for c in v if c in hdr), None) for k, v in COLS.items()}
        if ix["chrom"] is None or ix["pos"] is None or ix["p"] is None: raise RuntimeError(f"columns not recognised in {path}: {hdr}")
        for ln in f:
            x = ln.rstrip("\n").split("\t")
            try:
                c = x[ix["chrom"]].replace("chr", ""); q = int(float(x[ix["pos"]])); p = float(x[ix["p"]])
            except (ValueError, IndexError): continue
            g = lambda k: x[ix[k]] if ix[k] is not None and x[ix[k]] not in ("", "NA", "nan") else ""
            yield c, q, p, g("ea").upper(), g("oa").upper(), g("beta"), g("or"), g("se"), g("eaf"), g("rsid")

# loci reported genome-wide significant in Braun 2024 (discovery + replication) or Chia 2022 but below 5e-8 in the
# deposited discovery statistics; added a priori. GRCh38. CHRNB1: muscle TWAS signal in Chia 2022 (gene start).
EXTRA = [("rs6433501", "2", 174751939, "CHRNA1"), ("rs231779", "2", 203869764, "CTLA4"), ("rs4766578", "12", 111466567, "ATXN2"),
         ("rs2301436", "6", 167024500, "RNASET2"), ("CHRNB1", "17", 7445061, "CHRNB1")]

def step_windows():
    wpath = os.path.join(OUT, "windows_v2.json")
    if os.path.exists(wpath): print("windows already defined"); return
    sig = []
    for name, acc in GCST.items():
        if name == "MG_Chia2022": continue
        n = 0
        for c, q, p, *_ , rs in gwas_rows(os.path.join(RAW, f"{name}_{acc}.tsv.gz")):
            n += 1
            if p < 5e-8: sig.append((p, c, q, rs, name))
        print(name, "rows", n, flush=True)
    sig.sort(); leads = []
    for p, c, q, rs, name in sig:
        if all(not (c == L["chrom"] and abs(q - L["pos"]) < 1_000_000) for L in leads):
            leads.append(dict(lead=rs, chrom=c, pos=q, p=p, gwas=name, mhc=(c == "6" and 25_000_000 <= q <= 34_000_000)))
    mhc = [L for L in leads if L["mhc"]]
    print(len(mhc), "MHC leads (chr6 25-34 Mb) set aside: not analysed by eQTL colocalization")
    leads = [L for L in leads if not L["mhc"]]
    for rs, c, q, gene in EXTRA:
        if all(not (c == L["chrom"] and abs(q - L["pos"]) < 1_000_000) for L in leads):
            leads.append(dict(lead=rs, chrom=c, pos=q, p=None, gwas="a priori (" + gene + ")", mhc=False))
    for L in leads: L["beg"], L["end"] = max(1, L["pos"] - 1_000_000), L["pos"] + 1_000_000
    json.dump(leads, open(wpath, "w"), indent=1)
    print(len(leads), "lead loci:"); [print("  ", L) for L in leads]
    for name, acc in GCST.items():
        if not os.path.exists(os.path.join(RAW, f"{name}_{acc}.tsv.gz.done")): print("  skip", name, "(not downloaded)"); continue
        out = os.path.join(SLIM, f"GWAS_{name}_windows.tsv.gz"); k = 0
        with gzip.open(out, "wt") as o:
            o.write("rsid\tchrom\tpos38\tea\toa\tbeta\todds_ratio\tse\teaf\tp\n")
            for c, q, p, ea, oa, b, orr, se, eaf, rs in gwas_rows(os.path.join(RAW, f"{name}_{acc}.tsv.gz")):
                if any(c == L["chrom"] and L["beg"] <= q <= L["end"] for L in leads):
                    o.write(f"{rs}\t{c}\t{q}\t{ea}\t{oa}\t{b}\t{orr}\t{se}\t{eaf}\t{p}\n"); k += 1
        print("  ", os.path.basename(out), k, "rows", flush=True)

KEEP = ["molecular_trait_id", "gene_id", "chromosome", "position", "ref", "alt", "maf", "an", "pvalue", "beta", "se", "rsid"]

# eQTL Catalogue r7 dataset IDs (dataset_metadata_r7.tsv), gene expression, in priority order:
# the script can be stopped at any point and the finished datasets are usable.
PRIORITY = [("QTS000015", "QTD000281", "GTEx_muscle"), ("QTS000015", "QTD000286", "GTEx_nerve_tibial"), ("QTS000015", "QTD000356", "GTEx_blood"),
    ("QTS000038", "QTD000612", "OneK1K_CD4_Naive"), ("QTS000038", "QTD000613", "OneK1K_CD4_TCM"), ("QTS000038", "QTD000625", "OneK1K_Treg"),
    ("QTS000038", "QTD000608", "OneK1K_B_naive"), ("QTS000038", "QTD000607", "OneK1K_B_memory"), ("QTS000038", "QTD000609", "OneK1K_CD14_Mono"),
    ("QTS000038", "QTD000617", "OneK1K_CD8_TEM"), ("QTS000038", "QTD000620", "OneK1K_NK"), ("QTS000038", "QTD000614", "OneK1K_CD4_TEM"),
    ("QTS000038", "QTD000623", "OneK1K_Plasmablast"), ("QTS000038", "QTD000615", "OneK1K_CD8_Naive"), ("QTS000038", "QTD000626", "OneK1K_cDC2"),
    ("QTS000026", "QTD000464", "Schmiedel_Treg_memory"), ("QTS000026", "QTD000439", "Schmiedel_Tfh_memory"), ("QTS000026", "QTD000474", "Schmiedel_B-cell_naive"),
    ("QTS000026", "QTD000484", "Schmiedel_CD4_T-cell_anti-CD3-CD28"), ("QTS000026", "QTD000469", "Schmiedel_Treg_naive"),
    ("QTS000026", "QTD000444", "Schmiedel_Th17_memory"), ("QTS000026", "QTD000504", "Schmiedel_monocyte_naive"), ("QTS000026", "QTD000509", "Schmiedel_NK-cell_naive")]

def eqtl_datasets():
    return PRIORITY

def step_eqtl():
    leads = json.load(open(os.path.join(OUT, "windows_v2.json")))
    ds = eqtl_datasets(); json.dump(ds, open(os.path.join(OUT, "eqtl_datasets.json"), "w"), indent=1)
    for study, qtd, label in ds:
        print("--", label, flush=True)
        out = os.path.join(SLIM, f"eQTL_{label}.tsv.gz")
        if os.path.exists(out + ".done"): print(label, "already done"); continue
        url = f"{EQTL}/{study}/{qtd}/{qtd}.all.tsv.gz"
        try:
            refs, cs, cb = read_tbi(get(url + ".tbi")); hdr = header_line(url).split("\t")
        except Exception as e:
            print("SKIP", label, str(e)[:120], flush=True); continue
        ix = [hdr.index(k) for k in KEEP if k in hdr]; n = 0
        with gzip.open(out, "wt") as o:
            o.write("\t".join(hdr[i] for i in ix) + "\tlocus\n")
            for L in leads:
                k = 0
                for ln in region_lines(url, refs, cs, cb, L["chrom"], L["beg"], L["end"]):
                    x = ln.decode().split("\t"); o.write("\t".join(x[i] for i in ix) + "\t" + L["lead"] + "\n"); k += 1
                n += k
        open(out + ".done", "w").close(); print(f"== {label}: {n} rows", flush=True)


KG38 = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL"
LD_LOCI = ["rs4409785", "rs12946510", "RNASET2", "CHRNB1", "ATXN2", "CTLA4", "CHRNA1", "rs2476601", "rs6861227"]

def step_ld():
    """1000 Genomes phase 3 (GRCh38 lift, biallelic) EUR genotypes, +/-500 kb of the lead, GWAS SNPs only -> SuSiE LD"""
    pan = os.path.join(OUT, "1000G_panel.txt")
    if not os.path.exists(pan): open(pan, "wb").write(get("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"))
    eur = {l.split("\t")[0] for l in open(pan) if "\tEUR\t" in l}
    leads = json.load(open(os.path.join(OUT, "windows_v2.json")))
    name = {L["lead"]: (L["gwas"].split("(")[-1].rstrip(")") if L["p"] is None else L["lead"]) for L in leads}
    gw = {}
    with gzip.open(os.path.join(SLIM, "GWAS_MG_windows.tsv.gz"), "rt") as f:
        next(f)
        for l in f:
            x = l.split("\t"); gw[(x[1], x[2])] = {x[3], x[4]}
    print("EUR samples:", len(eur), "GWAS positions:", len(gw), flush=True)
    for L in leads:
        nm = name[L["lead"]]
        if nm not in LD_LOCI: continue
        out = os.path.join(SLIM, f"LD_1000G_EUR_{nm}.tsv.gz")
        if os.path.exists(out + ".done"): print(nm, "already done"); continue
        c = L["chrom"]
        url = f"{KG38}/ALL.chr{c}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"
        refs, cs, cb = read_tbi(get(url + ".tbi"))
        cols = header_line(url, b"#CHROM").split("\t"); idx = [i for i, s in enumerate(cols) if s in eur]
        k = n = 0
        with gzip.open(out, "wt") as o:
            o.write("pos38\tref\talt\tgenotypes_EUR(" + str(len(idx)) + ")\n")
            for ln in region_lines(url, refs, cs, cb, c, L["pos"] - 500_000, L["pos"] + 500_000):
                n += 1; f = ln.decode().split("\t")
                if len(f[3]) != 1 or len(f[4]) != 1: continue
                if gw.get((c, f[1])) != {f[3], f[4]}: continue
                try: g = "".join(str(int(f[i][0]) + int(f[i][2])) for i in idx)
                except (ValueError, IndexError): continue
                o.write(f"{f[1]}\t{f[3]}\t{f[4]}\t{g}\n"); k += 1
        print(f"== LD {nm}: VCF lines {n}, kept {k}", flush=True)
        if k > 0: open(out + ".done", "w").close()

def step_slim():
    """window extracts for any downloaded GWAS that has none yet (e.g. Chia 2022 after a resumed download)"""
    leads = json.load(open(os.path.join(OUT, "windows_v2.json")))
    for name, acc in GCST.items():
        out = os.path.join(SLIM, f"GWAS_{name}_windows.tsv.gz")
        if os.path.exists(out + ".done") or (os.path.exists(out) and name != "MG_Chia2022"): print(name, "slim exists"); continue
        if not os.path.exists(os.path.join(RAW, f"{name}_{acc}.tsv.gz.done")): print(name, "not downloaded"); continue
        k = 0
        with gzip.open(out, "wt") as o:
            o.write("rsid\tchrom\tpos38\tea\toa\tbeta\todds_ratio\tse\teaf\tp\n")
            for c, q, p, ea, oa, b, orr, se, eaf, rs in gwas_rows(os.path.join(RAW, f"{name}_{acc}.tsv.gz")):
                if any(c == L["chrom"] and L["beg"] <= q <= L["end"] for L in leads):
                    o.write(f"{rs}\t{c}\t{q}\t{ea}\t{oa}\t{b}\t{orr}\t{se}\t{eaf}\t{p}\n"); k += 1
        open(out + ".done", "w").close(); print("  ", os.path.basename(out), k, "rows", flush=True)

if __name__ == "__main__":
    steps = sys.argv[1:] or ["gwas", "windows", "eqtl"]
    for s in steps:
        print("#### step", s, flush=True)
        {"gwas": step_gwas, "windows": step_windows, "eqtl": step_eqtl, "ld": step_ld, "slim": step_slim}[s]()
    print("#### ALL DONE", flush=True)
