"""Downloads for the carpal tunnel syndrome (CTS) colocalization study (run on the Mac).

  1. leads   : FinnGen R12 G6_CARPTU lead variants (PheWeb manhattan API; falls back to the full summary file).
               Leads = P < 5e-8, clumped in 1 Mb; MHC (chr6 25-34 Mb) flagged and set aside.
  2. gwas    : +/-500 kb windows around each lead from FinnGen R12 (discovery) and the UK Biobank CTS GWAS
               (Wiberg et al. 2019; GWAS Catalog GCST007581, harmonised GRCh38; replication) by HTTP range
               requests on tabix-indexed files (full download only if no index exists).
  4. ld      : 1000 Genomes EUR genotypes for SuSiE (selected loci, +/-500 kb).
  3. eqtl    : eQTL Catalogue r7 gene-expression statistics for the same windows, in priority order
               (nerve and connective tissue first), range requests only.
Slim gzipped copies go to ../data/slim/. Each step leaves .done markers; re-run to resume.
Usage:  cd "<project>/scripts" && python3 CTS_fetch.py          (all steps)
        python3 CTS_fetch.py eqtl                              (one step)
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

def gcst_dir(acc):
    """GWAS Catalog FTP folder; older accessions (6 digits) use 6-digit ranges, newer ones 8 digits"""
    digits = len(acc) - 4; n = int(acc[4:]); lo = (n - 1) // 1000 * 1000 + 1
    for w in (digits, 8, 6):
        d = f"{GWAS_FTP}/GCST{lo:0{w}d}-GCST{lo + 999:0{w}d}/{acc}/"
        try: get(d, tries=2); return d
        except Exception: print("   not found:", d, flush=True)
    raise RuntimeError("GWAS Catalog folder not found for " + acc)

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


PHENO = "G6_CARPTU"
FG_FILE = f"https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_{PHENO}.gz"
FG_API = f"https://r12.finngen.fi/api/manhattan/pheno/{PHENO}.json"
UKB = ("UKB_Wiberg2019", "GCST007581")
GWAS_FTP = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
EQTL = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats"
HALF = 500_000

def step_leads():
    wpath = os.path.join(OUT, "windows.json")
    if os.path.exists(wpath): print("windows already defined"); return
    sig = []
    try:
        j = json.loads(get(FG_API, tries=3))
        for v in j.get("unbinned_variants", []):
            p = float(v["pval"])
            if p < 5e-8: sig.append((p, str(v["chrom"]).replace("23", "X"), int(v["pos"]), v.get("rsids") or f'{v["chrom"]}:{v["pos"]}', v.get("nearest_genes", "")))
        print("PheWeb API:", len(sig), "variants with P < 5e-8", flush=True)
    except Exception as e:
        print("PheWeb API failed (", str(e)[:80], ") -> full FinnGen file", flush=True)
    if not sig:
        raw = os.path.join(RAW, f"finngen_R12_{PHENO}.gz"); download(FG_FILE, raw)
        with gzip.open(raw, "rt") as f:
            next(f)
            for ln in f:
                x = ln.rstrip("\n").split("\t")
                p = float(x[6])
                if p < 5e-8: sig.append((p, x[0].replace("23", "X"), int(x[1]), x[4] or f"{x[0]}:{x[1]}", x[5]))
    sig.sort(); leads = []
    for p, c, q, rs, near in sig:
        if all(not (c == L["chrom"] and abs(q - L["pos"]) < 1_000_000) for L in leads):
            leads.append(dict(lead=rs.split(",")[0], chrom=c, pos=q, p=p, nearest=near, mhc=(c == "6" and 25_000_000 <= q <= 34_000_000)))
    for L in leads: L["beg"], L["end"] = max(1, L["pos"] - HALF), L["pos"] + HALF
    json.dump(leads, open(wpath, "w"), indent=1)
    print(len(leads), "lead loci (", sum(L["mhc"] for L in leads), "in MHC )", flush=True)
    for L in leads: print("  ", L["lead"], L["chrom"], L["pos"], f'{L["p"]:.1e}', L["nearest"], flush=True)

def windows():
    return [L for L in json.load(open(os.path.join(OUT, "windows.json"))) if not L["mhc"]]

COLS = {"chrom": ["hm_chrom", "chromosome", "chr", "CHR"], "pos": ["hm_pos", "base_pair_location", "pos", "BP"],
        "ea": ["hm_effect_allele", "effect_allele", "A1"], "oa": ["hm_other_allele", "other_allele", "A2"],
        "beta": ["hm_beta", "beta", "BETA"], "or": ["hm_odds_ratio", "odds_ratio", "OR"], "se": ["standard_error", "se", "SE"],
        "p": ["p_value", "pvalue", "P"], "eaf": ["hm_effect_allele_frequency", "effect_allele_frequency", "eaf"],
        "rsid": ["hm_rsid", "rsid", "variant_id", "SNP"]}
SLIM_HDR = "rsid\tchrom\tpos38\tea\toa\tbeta\todds_ratio\tse\teaf\tp\n"

def rows_from(lines, hdr):
    ix = {k: next((hdr.index(c) for c in v if c in hdr), None) for k, v in COLS.items()}
    for ln in lines:
        x = (ln.decode() if isinstance(ln, bytes) else ln).rstrip("\n").split("\t")
        g = lambda k: x[ix[k]] if ix[k] is not None and ix[k] < len(x) and x[ix[k]] not in ("", "NA", "nan") else ""
        try: c = g("chrom").replace("chr", ""); q = int(float(g("pos")))
        except ValueError: continue
        yield c, q, g("ea").upper(), g("oa").upper(), g("beta"), g("or"), g("se"), g("eaf"), g("p"), g("rsid")

def step_gwas():
    leads = windows()
    # FinnGen R12 (alt = effect allele)
    out = os.path.join(SLIM, "GWAS_FinnGen_CTS_windows.tsv.gz")
    if os.path.exists(out + ".done"): print("FinnGen windows already done")
    else:
        refs, cs, cb = read_tbi(get(FG_FILE + ".tbi")); n = 0
        with gzip.open(out, "wt") as o:
            o.write(SLIM_HDR)
            for L in leads:
                c = "23" if L["chrom"] == "X" else L["chrom"]
                for ln in region_lines(FG_FILE, refs, cs, cb, c, L["beg"], L["end"]):
                    x = ln.decode().split("\t")
                    o.write(f"{x[4]}\t{L['chrom']}\t{x[1]}\t{x[3]}\t{x[2]}\t{x[8]}\t\t{x[9]}\t{x[10]}\t{x[6]}\n"); n += 1
                print("   FinnGen", L["lead"], "cumulative rows", n, flush=True)
        open(out + ".done", "w").close(); print("== FinnGen windows:", n, "rows", flush=True)
    # UK Biobank (GWAS Catalog harmonised)
    name, acc = UKB; out = os.path.join(SLIM, f"GWAS_{name}_windows.tsv.gz")
    if os.path.exists(out + ".done"): print(name, "windows already done"); return
    d = gcst_dir(acc); files = listing(d); print(name, acc, "files:", files, flush=True)
    url = None; tbi = False
    if "harmonised/" in files:
        h = listing(d + "harmonised/"); print("  harmonised:", h, flush=True)
        g = [f for f in h if f.endswith(".h.tsv.gz")]
        if g: url = d + "harmonised/" + g[0]; tbi = (g[0] + ".tbi") in h
    if url is None:
        t = [f for f in files if f.endswith((".tsv.gz", ".txt.gz", ".gz", ".txt", ".tsv")) and "yaml" not in f and "md5" not in f.lower()]
        if not t: raise RuntimeError(f"no summary-statistics file in {d}: {files}")
        url = d + t[0]
    print("  ->", url, "tabix" if tbi else "(full download; variants matched to FinnGen windows by rsID)", flush=True)
    if tbi:
        hdr = header_line(url).split("\t"); n = 0
        with gzip.open(out, "wt") as o:
            o.write(SLIM_HDR); refs, cs, cb = read_tbi(get(url + ".tbi"))
            for L in leads:
                for c, q, ea, oa, b, orr, se, eaf, p, rs in rows_from(region_lines(url, refs, cs, cb, L["chrom"], L["beg"], L["end"]), hdr):
                    if c == L["chrom"] and L["beg"] <= q <= L["end"]:
                        o.write(f"{rs}\t{c}\t{q}\t{ea}\t{oa}\t{b}\t{orr}\t{se}\t{eaf}\t{p}\n"); n += 1
        open(out + ".done", "w").close(); print(f"== {name} windows: {n} rows", flush=True); return
    raw = os.path.join(RAW, f"{name}_{acc}_" + os.path.basename(url)); download(url, raw)
    # positions (GRCh38) from the FinnGen window file, keyed by rsID: the UKB file is GRCh37
    pos = {}
    with gzip.open(os.path.join(SLIM, "GWAS_FinnGen_CTS_windows.tsv.gz"), "rt") as f:
        next(f)
        for l in f:
            x = l.split("\t")
            for r in x[0].split(","):
                if r.startswith("rs"): pos[r] = (x[1], x[2])
    print("  FinnGen window rsIDs:", len(pos), flush=True)
    op = gzip.open if raw.endswith(".gz") else open
    n = 0
    with op(raw, "rt") as f, gzip.open(out, "wt") as o:
        first = f.readline(); sep = "\t" if "\t" in first else None
        hdr = first.rstrip("\n").split(sep); print("  columns:", hdr, flush=True)
        C = {k: next((hdr.index(c) for c in v if c in hdr), None) for k, v in {
            "rsid": ["SNP", "rsid", "variant_id", "MarkerName"], "ea": ["ALLELE1", "A1", "effect_allele", "EA"],
            "oa": ["ALLELE0", "A2", "A0", "other_allele", "NEA"], "eaf": ["A1FREQ", "EAF", "effect_allele_frequency", "FRQ"],
            "beta": ["BETA", "beta", "Effect"], "or": ["OR", "odds_ratio"], "se": ["SE", "se", "standard_error", "StdErr"],
            "p": ["P_BOLT_LMM", "P_BOLT_LMM_INF", "PVAL", "P", "p_value", "pval"]}.items()}
        print("  mapped:", C, flush=True)
        if C["rsid"] is None or C["p"] is None or C["se"] is None: raise RuntimeError("columns not recognised: " + str(hdr))
        o.write(SLIM_HDR)
        for ln in f:
            x = ln.rstrip("\n").split(sep); rs = x[C["rsid"]]
            if rs not in pos: continue
            g = lambda k: x[C[k]] if C[k] is not None else ""
            c, q = pos[rs]
            o.write(f"{rs}\t{c}\t{q}\t{g('ea').upper()}\t{g('oa').upper()}\t{g('beta')}\t{g('or')}\t{g('se')}\t{g('eaf')}\t{g('p')}\n"); n += 1
    open(out + ".done", "w").close(); print(f"== {name} windows: {n} rows (beta as in the source file)", flush=True)

KEEP = ["molecular_trait_id", "gene_id", "chromosome", "position", "ref", "alt", "maf", "an", "pvalue", "beta", "se", "rsid"]
# eQTL Catalogue r7 (dataset_metadata_r7.tsv), gene expression; nerve and connective tissue first.
PRIORITY = [("QTS000015", "QTD000286", "GTEx_nerve_tibial"), ("QTS000015", "QTD000216", "GTEx_fibroblast"),
    ("QTS000028", "QTD000519", "Steinberg_synovium"), ("QTS000027", "QTD000514", "Schwartzentruber_sensory_neuron"),
    ("QTS000015", "QTD000316", "GTEx_skin_sun_exposed"), ("QTS000015", "QTD000116", "GTEx_adipose_subcutaneous"),
    ("QTS000015", "QTD000141", "GTEx_artery_tibial"), ("QTS000015", "QTD000281", "GTEx_muscle"),
    ("QTS000015", "QTD000356", "GTEx_blood"), ("QTS000028", "QTD000524", "Steinberg_cartilage_low_grade"),
    ("QTS000012", "QTD000100", "GENCORD_fibroblast"), ("QTS000015", "QTD000311", "GTEx_skin_not_sun_exposed"),
    ("QTS000015", "QTD000341", "GTEx_thyroid")]

def step_eqtl():
    leads = windows(); json.dump(PRIORITY, open(os.path.join(OUT, "eqtl_datasets.json"), "w"), indent=1)
    for study, qtd, label in PRIORITY:
        out = os.path.join(SLIM, f"eQTL_{label}.tsv.gz")
        if os.path.exists(out + ".done"): print(label, "already done"); continue
        print("--", label, flush=True)
        url = f"{EQTL}/{study}/{qtd}/{qtd}.all.tsv.gz"
        try: refs, cs, cb = read_tbi(get(url + ".tbi")); hdr = header_line(url).split("\t")
        except Exception as e: print("SKIP", label, str(e)[:120], flush=True); continue
        ix = [hdr.index(k) for k in KEEP if k in hdr]; n = 0
        with gzip.open(out, "wt") as o:
            o.write("\t".join(hdr[i] for i in ix) + "\tlocus\n")
            for i, L in enumerate(leads):
                for ln in region_lines(url, refs, cs, cb, L["chrom"], L["beg"], L["end"]):
                    x = ln.decode().split("\t"); o.write("\t".join(x[i] for i in ix) + "\t" + L["lead"] + "\n"); n += 1
                print(f"   {label} locus {i+1}/{len(leads)} rows {n}", flush=True)
        open(out + ".done", "w").close(); print(f"== {label}: {n} rows", flush=True)

KG38 = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL"
# loci for SuSiE-coloc: colocalizing in >= 1 tissue with a gene of interest
LD_LOCI = ["rs11039297", "rs5011018", "rs550881955", "rs258341", "rs3791679", "rs4886776", "rs371683123",
           "rs11601767", "rs11272058", "rs28381986", "rs847158", "rs143062905", "rs9790523", "rs2061708", "rs72755233",
           "rs13077048", "rs11205277", "rs73165545"]  # added in revision: ZBTB38, MTMR11, AOC1

def step_ld():
    """1000 Genomes phase 3 (GRCh38, biallelic) EUR genotypes, +/-500 kb of the lead, FinnGen-matched SNPs -> SuSiE LD"""
    pan = os.path.join(OUT, "1000G_panel.txt")
    if not os.path.exists(pan): open(pan, "wb").write(get("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"))
    eur = {l.split("\t")[0] for l in open(pan) if "\tEUR\t" in l}
    gw = {}
    with gzip.open(os.path.join(SLIM, "GWAS_FinnGen_CTS_windows.tsv.gz"), "rt") as f:
        next(f)
        for l in f:
            x = l.split("\t"); gw[(x[1], x[2])] = {x[3], x[4]}
    print("EUR samples:", len(eur), "GWAS positions:", len(gw), flush=True)
    for L in windows():
        if L["lead"] not in LD_LOCI: continue
        out = os.path.join(SLIM, f"LD_1000G_EUR_{L['lead']}.tsv.gz")
        if os.path.exists(out + ".done"): print(L["lead"], "already done"); continue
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
        print(f"== LD {L['lead']} ({L['nearest']}): VCF lines {n}, kept {k}", flush=True)
        if k > 0: open(out + ".done", "w").close()

if __name__ == "__main__":
    steps = sys.argv[1:] or ["leads", "gwas", "eqtl"]
    for s in steps:
        print("#### step", s, flush=True)
        {"leads": step_leads, "gwas": step_gwas, "eqtl": step_eqtl, "ld": step_ld}[s]()
    print("#### ALL DONE", flush=True)
