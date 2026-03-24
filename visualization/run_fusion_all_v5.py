"""Generate V5 two-panel fusion diagrams for all 38 fusions.
Top panel: Gene1 (blue tumor left, gray normal right of breakpoint)
Bottom panel: Gene2 (gray normal left, red tumor right of breakpoint)
"""
import modal, os, sys

if sys.platform == "win32":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

ref_volume = modal.Volume.from_name("reference-genome", create_if_missing=True)
results_volume = modal.Volume.from_name("output-result", create_if_missing=True)

REF_DIR = "/ref"
RESULTS = "/results"
GTF = f"{REF_DIR}/hg38/gencode.v44.annotation.gtf"
RNASEQ_BASE = f"{RESULTS}/WES_BulKrna Intergrate/_rnaseq"

IMM_SAMPLES = {
    "Patient_1": "COHP_68595", "Patient_2": "COHP_68565",
    "Patient_3": "COHP_68568", "Patient_4": "COHP_68571",
    "Patient_8": "COHP_68598", "Patient_9": "COHP_68574",
}

FUSIONS = [
    {"gene1":"FOSB","gene2":"PPM1N","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:45468712","bp2":"chr19:45499949","filename":"FOSB-PPM1N"},
    {"gene1":"RNU6-556P","gene2":"SGCD","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr5:156819833","bp2":"chr5:156761410","filename":"RNU6-556P-SGCD"},
    {"gene1":"PRKCI","gene2":"IGKJ4","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr3:170282230","bp2":"chr2:88860923","filename":"PRKCI-IGKJ4"},
    {"gene1":"WDR26","gene2":"WDR26","cohp_id":"COHP_68572","patient":"Patient_9","bp1":"chr1:224434205","bp2":"chr1:224434213","filename":"WDR26-WDR26"},
    {"gene1":"RNU6-1006P","gene2":"MYO3B","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr2:170142274","bp2":"chr2:170199208","filename":"RNU6-1006P-MYO3B"},
    {"gene1":"FOSB","gene2":"RTN2","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:45468712","bp2":"chr19:45488777","filename":"FOSB-RTN2"},
    {"gene1":"RND1","gene2":"DDX23","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr12:48864783","bp2":"chr12:48845782","filename":"RND1-DDX23"},
    {"gene1":"OAZ1","gene2":"UBB","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:2269744","bp2":"chr17:16381902","filename":"OAZ1-UBB"},
    {"gene1":"ENSG00000273734","gene2":"UBB","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:2269744","bp2":"chr17:16381902","filename":"ENSG00000273734-UBB"},
    {"gene1":"FOSB","gene2":"UBB","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:45468712","bp2":"chr17:16381902","filename":"FOSB-UBB"},
    {"gene1":"CPED1","gene2":"CPED1","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr7:121265247","bp2":"chr7:121280173","filename":"CPED1-CPED1"},
    {"gene1":"ENSG00000290928","gene2":"CRLF3","cohp_id":"COHP_68566","patient":"Patient_3","bp1":"chr17:30769965","bp2":"chr17:30773497","filename":"ENSG00000290928-CRLF3"},
    {"gene1":"SUZ12P1","gene2":"CRLF3","cohp_id":"COHP_68566","patient":"Patient_3","bp1":"chr17:30769965","bp2":"chr17:30773497","filename":"SUZ12P1-CRLF3"},
    {"gene1":"SUPT6H","gene2":"SLC4A4","cohp_id":"COHP_68573","patient":"Patient_9","bp1":"chr17:28662342","bp2":"chr4:71339370","filename":"SUPT6H-SLC4A4"},
    {"gene1":"CIITA","gene2":"SNN","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr16:10941307","bp2":"chr16:11675975","filename":"CIITA-SNN"},
    {"gene1":"UTRN","gene2":"PDSS2","cohp_id":"COHP_68573","patient":"Patient_9","bp1":"chr6:144577288","bp2":"chr6:107274128","filename":"UTRN-PDSS2"},
    {"gene1":"LINC01507","gene2":"NPAP1P4","cohp_id":"COHP_68566","patient":"Patient_3","bp1":"chr9:80034398","bp2":"chr9:80448047","filename":"LINC01507-NPAP1P4"},
    {"gene1":"BCL2L11","gene2":"PTMA","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr2:111121188","bp2":"chr2:231711348","filename":"BCL2L11-PTMA"},
    {"gene1":"NCOR2","gene2":"UBC","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr12:124326191","bp2":"chr12:124913774","filename":"NCOR2-UBC"},
    {"gene1":"TNRC6B","gene2":"EP300","cohp_id":"COHP_68573","patient":"Patient_9","bp1":"chr22:40044998","bp2":"chr22:41170417","filename":"TNRC6B-EP300"},
    {"gene1":"OAZ1","gene2":"REXO1","cohp_id":"COHP_68593","patient":"Patient_1","bp1":"chr19:2269744","bp2":"chr19:1828631","filename":"OAZ1-REXO1"},
    {"gene1":"DEXI","gene2":"SNN","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr16:10941307","bp2":"chr16:11675975","filename":"DEXI-SNN"},
    {"gene1":"ANO9","gene2":"CLK2","cohp_id":"COHP_68564","patient":"Patient_2","bp1":"chr11:428015","bp2":"chr1:155274718","filename":"ANO9-CLK2"},
    {"gene1":"RBFOX2","gene2":"KRR1","cohp_id":"COHP_68563","patient":"Patient_2","bp1":"chr22:35805004","bp2":"chr12:75495834","filename":"RBFOX2-KRR1"},
    {"gene1":"GUSBP1","gene2":"NAIP","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr5:21502203","bp2":"chr5:71003857","filename":"GUSBP1-NAIP"},
    {"gene1":"ENSG00000289707","gene2":"ENSG00000254488","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chrY:21228459","bp2":"chrY:21122657","filename":"ENSG00000289707-ENSG00000254488"},
    {"gene1":"TARS3","gene2":"TM2D3","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr15:101684075","bp2":"chr15:101624771","filename":"TARS3-TM2D3"},
    {"gene1":"PLEKHG1","gene2":"PNRC1","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr6:150600017","bp2":"chr6:89083753","filename":"PLEKHG1-PNRC1"},
    {"gene1":"SF1","gene2":"SF3B1","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr11:64776498","bp2":"chr2:197418588","filename":"SF1-SF3B1"},
    {"gene1":"OAZ1","gene2":"SF1","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr19:2269744","bp2":"chr11:64776626","filename":"OAZ1-SF1"},
    {"gene1":"LINC-PINT","gene2":"UBB","cohp_id":"COHP_68572","patient":"Patient_9","bp1":"chr7:131107720","bp2":"chr17:16381902","filename":"LINC-PINT-UBB"},
    {"gene1":"NSF","gene2":"LRRC37A2","cohp_id":"COHP_68573","patient":"Patient_9","bp1":"chr17:46704854","bp2":"chr17:46517362","filename":"NSF-LRRC37A2"},
    {"gene1":"ODF2L","gene2":"CANX","cohp_id":"COHP_68594","patient":"Patient_1","bp1":"chr1:86376595","bp2":"chr5:179723663","filename":"ODF2L-CANX"},
    {"gene1":"LSR","gene2":"C15orf39","cohp_id":"COHP_68594","patient":"Patient_1","bp1":"chr19:35250659","bp2":"chr15:75205999","filename":"LSR-C15orf39"},
    {"gene1":"SELENON","gene2":"ENSG00000290823","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr1:25815723","bp2":"chr15:101966068","filename":"SELENON-ENSG00000290823"},
    {"gene1":"ENSG00000274265","gene2":"ENSG00000290790","cohp_id":"COHP_68567","patient":"Patient_3","bp1":"chr1:149176250","bp2":"chr1:149706350","filename":"ENSG00000274265-ENSG00000290790"},
    {"gene1":"C11orf58","gene2":"VAMP1","cohp_id":"COHP_68570","patient":"Patient_4","bp1":"chr11:16748158","bp2":"chr12:6470041","filename":"C11orf58-VAMP1"},
    {"gene1":"NAPG","gene2":"FEZ2","cohp_id":"COHP_68596","patient":"Patient_8","bp1":"chr18:10526158","bp2":"chr2:36581431","filename":"NAPG-FEZ2"},
]

app = modal.App("fusion-all-v5")

img = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("wget","build-essential","zlib1g-dev","libbz2-dev","liblzma-dev","libcurl4-openssl-dev","libncurses-dev")
    .run_commands(
        "wget -q https://github.com/samtools/samtools/releases/download/1.21/samtools-1.21.tar.bz2",
        "tar xjf samtools-1.21.tar.bz2",
        "cd samtools-1.21 && ./configure --without-curses --prefix=/usr/local && make -j$(nproc) && make install",
        "rm -rf samtools-1.21*",
    )
    .pip_install("numpy","matplotlib","pysam","scipy")
)


@app.function(image=img, volumes={REF_DIR: ref_volume, RESULTS: results_volume},
              timeout=3600*3, memory=32768, cpu=8)
def generate_all_v5():
    import numpy as np
    import pysam
    from scipy.interpolate import make_interp_spline
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_dir = f"{RESULTS}/WES_BulKrna Intergrate/fusion_diagrams"
    os.makedirs(out_dir, exist_ok=True)

    # Parse GTF
    target_genes = set()
    for f in FUSIONS:
        target_genes.add(f["gene1"]); target_genes.add(f["gene2"])

    print("Parsing GTF...")
    gene_exons = {}
    with open(GTF) as gtf:
        for line in gtf:
            if line.startswith("#"): continue
            fields = line.strip().split("\t")
            if len(fields) < 9 or fields[2] != "exon": continue
            attrs = fields[8]
            if 'gene_type "protein_coding"' not in attrs and 'gene_type "lncRNA"' not in attrs: continue
            gn, en = "", ""
            for a in attrs.split(";"):
                a = a.strip()
                if a.startswith("gene_name"): gn = a.split('"')[1]
                elif a.startswith("exon_number"): en = a.split('"')[1] if '"' in a else a.split()[-1]
            if gn not in target_genes: continue
            chrom = fields[0]
            s, e = int(fields[3]), int(fields[4])
            if gn not in gene_exons:
                gene_exons[gn] = {"chrom": chrom, "exons": []}
            try: en = int(en)
            except: en = 0
            gene_exons[gn]["exons"].append((s, e, en))

    for g in gene_exons:
        unique = {}
        for s, e, n in gene_exons[g]["exons"]:
            if (s,e) not in unique or n > 0: unique[(s,e)] = (s,e,n)
        gene_exons[g]["exons"] = [(s,e,i+1) for i,(s,e,_) in enumerate(sorted(unique.values()))]
    print(f"  {len(gene_exons)} genes parsed")

    def get_cov(bam, chrom, start, end):
        try:
            c = bam.count_coverage(chrom, start-1, end, quality_threshold=10)
            return float(np.mean(np.sum(c, axis=0)))
        except: return 0.0

    def get_gene_covs(bam, gene, bp_chrom, bp_pos):
        if gene in gene_exons:
            covs = [get_cov(bam, gene_exons[gene]["chrom"], s, e) for s,e,_ in gene_exons[gene]["exons"]]
            labels = [str(n) for _,_,n in gene_exons[gene]["exons"]]
            chrom = gene_exons[gene]["chrom"]
            return covs, labels, chrom
        else:
            covs, labels = [], []
            for i in range(10):
                s = bp_pos - 5000 + i * 1000
                covs.append(get_cov(bam, bp_chrom, max(1, s), s + 1000))
                labels.append(f"r{i+1}")
            return covs, labels, bp_chrom

    def find_bp_index(gene, bp_pos):
        if gene not in gene_exons:
            return 5  # middle for region-based
        exons = gene_exons[gene]["exons"]
        for i, (s, e, _) in enumerate(exons):
            if s <= bp_pos <= e:
                return i
            if s > bp_pos:
                return i
        return len(exons)

    def smooth(x, y, n=300):
        if len(x) < 4: return np.array(x, dtype=float), np.array(y, dtype=float)
        try:
            xa, ya = np.array(x, dtype=float), np.array(y, dtype=float)
            xs = np.linspace(xa.min(), xa.max(), n)
            spl = make_interp_spline(xa, ya, k=min(3, len(x)-1))
            ys = np.maximum(spl(xs), 0)
            return xs, ys
        except:
            return np.array(x, dtype=float), np.array(y, dtype=float)

    # Cache open BAM files
    bam_cache = {}

    def get_bam(path):
        if path not in bam_cache:
            if os.path.exists(path):
                bam_cache[path] = pysam.AlignmentFile(path, "rb")
            else:
                return None
        return bam_cache[path]

    total = len(FUSIONS)
    for idx, fusion in enumerate(FUSIONS):
        g1, g2 = fusion["gene1"], fusion["gene2"]
        cohp_id = fusion["cohp_id"]
        patient = fusion["patient"]
        filename = fusion["filename"]
        bp1_chrom, bp1_pos = fusion["bp1"].split(":"); bp1_pos = int(bp1_pos)
        bp2_chrom, bp2_pos = fusion["bp2"].split(":"); bp2_pos = int(bp2_pos)

        tumor_bam = get_bam(f"{RNASEQ_BASE}/{cohp_id}/rna.sorted.bam")
        imm_cohp = IMM_SAMPLES.get(patient, "")
        imm_bam = get_bam(f"{RNASEQ_BASE}/{imm_cohp}/rna.sorted.bam") if imm_cohp else None

        print(f"[{idx+1}/{total}] {g1}--{g2} ({filename}_V7)")

        if not tumor_bam:
            print("  Tumor BAM not found, skipping"); continue

        # Coverage
        g1_tumor, g1_labels, g1_chrom = get_gene_covs(tumor_bam, g1, bp1_chrom, bp1_pos)
        g2_tumor, g2_labels, g2_chrom = get_gene_covs(tumor_bam, g2, bp2_chrom, bp2_pos)

        g1_normal = [0]*len(g1_tumor)
        g2_normal = [0]*len(g2_tumor)
        if imm_bam:
            g1_normal, _, _ = get_gene_covs(imm_bam, g1, bp1_chrom, bp1_pos)
            g2_normal, _, _ = get_gene_covs(imm_bam, g2, bp2_chrom, bp2_pos)

        n1, n2 = len(g1_tumor), len(g2_tumor)
        if n1 == 0 and n2 == 0:
            print("  No data, skipping"); continue

        # Breakpoint indices
        bp1_idx = find_bp_index(g1, bp1_pos)
        bp2_idx = find_bp_index(g2, bp2_pos)

        chr1_num = g1_chrom.replace("chr", "")
        chr2_num = g2_chrom.replace("chr", "")

        # ── Two-panel plot (joined, V7 style) ──
        fig_w = max(8, max(n1, n2) * 0.2 + 3)
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(fig_w, 6), sharex=False,
                                        gridspec_kw={"hspace": 0})

        # === TOP PANEL: Gene1 ===
        x1 = np.arange(n1)
        if n1 > 0:
            x1_sm, g1_tum_sm = smooth(x1, g1_tumor)
            _, g1_norm_sm = smooth(x1, g1_normal)
            bp_x1 = bp1_idx + 0.5

            # Left: blue tumor
            mask_l = x1_sm <= bp_x1
            ax1.fill_between(x1_sm[mask_l], 0, g1_tum_sm[mask_l], color="#93C5FD", alpha=0.6, linewidth=0)
            ax1.plot(x1_sm[mask_l], g1_tum_sm[mask_l], color="#2563EB", linewidth=2.5, alpha=0.9)

            # Right: gray normal
            mask_r = x1_sm >= bp_x1
            ax1.fill_between(x1_sm[mask_r], 0, g1_norm_sm[mask_r], color="#D1D5DB", alpha=0.6, linewidth=0)
            ax1.plot(x1_sm[mask_r], g1_norm_sm[mask_r], color="#9CA3AF", linewidth=2, alpha=0.8)

            ax1.axvline(bp_x1, color="#333", linewidth=2, linestyle="--", alpha=0.7)

            max1 = max(max(g1_tumor), max(g1_normal)) if max(g1_normal) > 0 else max(g1_tumor)
            if max1 == 0: max1 = 1
            ax1.text(bp_x1 / 2, max1 * 1.05, g1, ha="center", va="bottom",
                     fontsize=14, fontweight="bold", color="#2563EB", fontstyle="italic")
            ax1.text(bp_x1 - 0.3, max1 * 0.9, chr1_num, ha="right", va="center",
                     fontsize=10, fontweight="bold", color="#2563EB")

            ax1.set_xticks([])
            ax1.set_xticklabels([])
            ax1.set_xlim(-0.5, n1 - 0.5)
            ax1.set_ylim(0, max1 * 1.2)

        ax1.set_ylabel("Coverage", fontsize=12, fontweight="bold")
        ax1.set_title(f"{g1}\u2013{g2} gene fusion coverage", fontsize=14, fontweight="bold", pad=12)
        ax1.spines["top"].set_visible(True); ax1.spines["top"].set_linewidth(1.2)
        ax1.spines["left"].set_visible(True); ax1.spines["left"].set_linewidth(1.2)
        ax1.spines["right"].set_visible(True); ax1.spines["right"].set_linewidth(1.2)
        ax1.spines["bottom"].set_visible(True); ax1.spines["bottom"].set_linewidth(1.2)
        ax1.tick_params(axis="y", labelsize=9)
        ax1.tick_params(axis="x", length=0)

        # === BOTTOM PANEL: Gene2 ===
        x2 = np.arange(n2)
        if n2 > 0:
            x2_sm, g2_tum_sm = smooth(x2, g2_tumor)
            _, g2_norm_sm = smooth(x2, g2_normal)
            bp_x2 = bp2_idx + 0.5

            # Left: gray normal
            mask_l2 = x2_sm <= bp_x2
            ax2.fill_between(x2_sm[mask_l2], 0, g2_norm_sm[mask_l2], color="#D1D5DB", alpha=0.6, linewidth=0)
            ax2.plot(x2_sm[mask_l2], g2_norm_sm[mask_l2], color="#9CA3AF", linewidth=2, alpha=0.8)

            # Right: red tumor
            mask_r2 = x2_sm >= bp_x2
            ax2.fill_between(x2_sm[mask_r2], 0, g2_tum_sm[mask_r2], color="#FCA5A5", alpha=0.6, linewidth=0)
            ax2.plot(x2_sm[mask_r2], g2_tum_sm[mask_r2], color="#DC2626", linewidth=2.5, alpha=0.9)

            ax2.axvline(bp_x2, color="#333", linewidth=2, linestyle="--", alpha=0.7)

            max2 = max(max(g2_tumor), max(g2_normal)) if max(g2_normal) > 0 else max(g2_tumor)
            if max2 == 0: max2 = 1
            ax2.text((bp_x2 + n2) / 2, max2 * 1.05, g2, ha="center", va="bottom",
                     fontsize=14, fontweight="bold", color="#DC2626", fontstyle="italic")
            ax2.text(bp_x2 + 0.3, max2 * 0.9, chr2_num, ha="left", va="center",
                     fontsize=10, fontweight="bold", color="#DC2626")

            ax2.set_xticks([])
            ax2.set_xticklabels([])
            ax2.set_xlim(-0.5, n2 - 0.5)
            ax2.set_ylim(0, max2 * 1.2)

        ax2.set_xlabel("Exons", fontsize=12, fontweight="bold")
        ax2.set_ylabel("Coverage", fontsize=12, fontweight="bold")
        ax2.spines["bottom"].set_visible(True); ax2.spines["bottom"].set_linewidth(1.2)
        ax2.spines["left"].set_visible(True); ax2.spines["left"].set_linewidth(1.2)
        ax2.spines["right"].set_visible(True); ax2.spines["right"].set_linewidth(1.2)
        ax2.spines["top"].set_visible(True); ax2.spines["top"].set_linewidth(1.2)
        ax2.tick_params(axis="y", labelsize=9)
        ax2.tick_params(axis="x", length=0)

        fig.subplots_adjust(hspace=0)
        fig.savefig(f"{out_dir}/{filename}_V7.png", dpi=300, bbox_inches="tight", facecolor="white")
        fig.savefig(f"{out_dir}/{filename}_V7.pdf", bbox_inches="tight", facecolor="white")
        plt.close(fig)

    # Close cached BAMs
    for b in bam_cache.values():
        b.close()

    results_volume.commit()
    print(f"\nALL {total} V5 DIAGRAMS COMPLETE")
    return {"status": "success", "total": total}


@app.local_entrypoint()
def main():
    result = generate_all_v5.remote()
    print(f"Result: {result}")
