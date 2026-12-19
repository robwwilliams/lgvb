#
# 2o_annotate_bxd_strs.py - Step 2o of the Locus & Genome Variant Browser (LGVB): database version 5.12, with each BXD short tandem repeat
# (step 2n) placed on the Ensembl 102 gene models (coding, splice region, UTR, promoter, intron) and, where it is coding, a measure of how
# well supported the coding exon is
#
# Written by Claude (Opus 5.5) for Rob Williams, 13 December 2026. Rob: "Of the 2155 added founder ... STRs ... how many will impact coding
# sequence or splice sites or promoter sequence? Those are the ones to highlight in some different color. Of course, there can be some bogus
# gene models so we should probably have some quality metric for Is this Really a Coding Exon?"
#   - The model. Each repeat (bxd_str: start to end, mm10) is compared with every transcript of Ensembl 102 (GTF of GRCm38) that it touches or
#     lies within PROMOTER bp upstream of. Its region is the first that holds, over all those transcripts:
#       Coding        it overlaps the coding sequence (CDS) of a protein-coding transcript
#       Splice site   it overlaps the SPLICE bp of intron on either side of an internal exon boundary (canonical sites are the first 2)
#       5' UTR, 3' UTR   it overlaps an exon of a protein-coding transcript outside its CDS
#       Noncoding exon   it overlaps an exon of another transcript (lncRNA and the like)
#       Promoter      it lies within PROMOTER bp upstream of the start of a basic transcript
#       Intron        it lies within a transcript
#       Intergenic    none of these
#     Among transcripts giving the same region, the best supported one names the gene and transcript.
#   - The effect, for a coding repeat with both founders called: DBA/2J's length minus C57BL/6J's (the reference) is a number of bases; a
#     multiple of 3 is an in-frame insertion or deletion, otherwise a frameshift.
#   - "Is this really a coding exon?" Each coding repeat gets exon_support, from the best of the transcripts whose CDS it overlaps:
#       CCDS          the protein is in the Consensus CDS set (agreed by NCBI, Ensembl, UCSC and the Sanger Institute): the strongest support
#       TSL1, TSL2    Ensembl's transcript support level 1 or 2 (a full-length mRNA supports the whole transcript, or a less certain one)
#       weak          only TSL 3 to 5 or none, or only transcripts whose coding sequence is incomplete (cds_start_NF, cds_end_NF)
#     with coding_transcripts: how many of the gene's protein-coding transcripts include the exon, of how many ("3 of 4"). A CCDS exon shared by
#     most transcripts is real; a weak exon of one transcript in many deserves a look at the reads before it is believed.
#   - Writes the columns symbol, transcript, region, effect, exon_support and coding_transcripts of table bxd_str into a copy of v5.11 named v5.12
#     (both assemblies; the positions are mm10's in both).
#
# Inputs (not in git): data/local/ensembl_102/Mus_musculus.GRCm38.102.gtf.gz; data/local/founder_db/UMHET3_founder_variants_v5.11_{mm10,mm39}.sqlite
# Writes (not in git): data/local/founder_db/UMHET3_founder_variants_v5.12_{mm10,mm39}.sqlite
# Writes (in git):     bxd_str_annotation_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 2o_annotate_bxd_strs.py      (about a minute)
#
import collections, datetime, gzip, platform, re, shutil, sqlite3, time

GENE_MODELS = "data/local/ensembl_102/Mus_musculus.GRCm38.102.gtf.gz"
FROM = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.11_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.11_mm39.sqlite"}
TO = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.12_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.12_mm39.sqlite"}
RECORD = "bxd_str_annotation_run_info.txt"
PROMOTER = 1000                                                                        # bp upstream of a transcript's start
SPLICE = 8                                                                             # bp of intron beside an internal exon boundary
BIN = 1000000                                                                          # bp: the index of transcripts by place
REGIONS = ["Coding", "Splice site", "5' UTR", "3' UTR", "Noncoding exon", "Promoter", "Intron", "Intergenic"]   # first wins
SUPPORT = ["CCDS", "TSL1", "TSL2", "weak"]                                             # best first


# ---- Step 1: the transcripts of Ensembl 102
started, clock = datetime.datetime.now(), time.time()
transcripts = {}
attribute = re.compile(r'(\S+) "([^"]*)"')
with gzip.open(GENE_MODELS, "rt") as handle:
    for line in handle:
        if line[0] == "#": continue
        chrom, _, feature, first, last, _, strand, _, info = line.rstrip("\n").split("\t")
        if feature not in ("transcript", "exon", "CDS"): continue
        pairs = attribute.findall(info); a = dict(pairs)
        t = transcripts.setdefault(a["transcript_id"], {"chrom": chrom, "strand": strand, "exons": [], "cds": [], "tags": set()})
        if feature == "transcript":
            t.update(start=int(first), end=int(last), gene=a.get("gene_name", a.get("gene_id")), gene_id=a["gene_id"], biotype=a.get("transcript_biotype", ""),
                     tsl=a.get("transcript_support_level", "NA").split(" ")[0])
            t["tags"] = {v for k, v in pairs if k == "tag"}
        elif feature == "exon": t["exons"].append((int(first), int(last)))
        else: t["cds"].append((int(first), int(last)))
coding_of_gene = collections.Counter(t["gene_id"] for t in transcripts.values() if t["biotype"] == "protein_coding")


def support(t):                                                                        # the support of a coding transcript, as an index of SUPPORT
    if "CCDS" in t["tags"]: return 0
    if t["tags"] & {"cds_start_NF", "cds_end_NF"}: return 3
    return 1 if t["tsl"] == "1" else 2 if t["tsl"] == "2" else 3


index = collections.defaultdict(list)                                                  # (chromosome, bin) -> transcripts, with the promoter
for tid, t in transcripts.items():
    if "start" not in t: continue
    t["exons"].sort(); t["cds"].sort()
    lo, hi = (t["start"] - PROMOTER, t["end"]) if t["strand"] == "+" else (t["start"], t["end"] + PROMOTER)
    for b in range(lo // BIN, hi // BIN + 1): index[(t["chrom"], b)].append(tid)


def overlaps(a, b, c, d): return a <= d and c <= b


def regionIn(t, s, e):                                                                 # the region of a repeat (s to e) in one transcript, or None
    coding = t["biotype"] == "protein_coding" and t["cds"]
    if coding and any(overlaps(s, e, c1, c2) for c1, c2 in t["cds"]): return "Coding"
    exons = t["exons"]
    for i in range(len(exons) - 1):                                                    # internal boundaries: the end of exon i and the start of exon i+1
        if overlaps(s, e, exons[i][1] + 1, exons[i][1] + SPLICE) or overlaps(s, e, exons[i + 1][0] - SPLICE, exons[i + 1][0] - 1): return "Splice site"
    if any(overlaps(s, e, x1, x2) for x1, x2 in exons):
        if not coding: return "Noncoding exon"
        cds_lo, cds_hi = t["cds"][0][0], t["cds"][-1][1]
        before = e < cds_lo                                                            # left of the CDS on the chromosome
        return ("5' UTR" if before else "3' UTR") if t["strand"] == "+" else ("3' UTR" if before else "5' UTR")
    if t["strand"] == "+" and overlaps(s, e, t["start"] - PROMOTER, t["start"] - 1) and "basic" in t["tags"]: return "Promoter"
    if t["strand"] == "-" and overlaps(s, e, t["end"] + 1, t["end"] + PROMOTER) and "basic" in t["tags"]: return "Promoter"
    if overlaps(s, e, t["start"], t["end"]): return "Intron"
    return None


# ---- Step 2: each repeat on the gene models. A function, so that step 2q can annotate again after it corrects the repeats' ends.
def annotate(repeats):                                                                 # rows of (id, chromosome, start, end, period, C57BL/6J copies, DBA/2J copies)
    updates, counts = [], collections.Counter()
    for sid, chrom, s, e, period, b6, d2 in repeats:
        found = []                                                                         # (region index, support index, transcript id)
        for b in range(s // BIN, e // BIN + 1):
            for tid in index.get((chrom, b), []):
                t = transcripts[tid]; region = regionIn(t, s, e)
                if region: found.append((REGIONS.index(region), support(t) if t["biotype"] == "protein_coding" else 3, tid))
        if not found:
            updates.append((None, None, "Intergenic", None, None, None, sid)); counts["Intergenic"] += 1; continue
        best = min(found); region = REGIONS[best[0]]; t = transcripts[best[2]]
        effect = exon_support = shared = None
        if region == "Coding":
            coding_hits = {tid for r, _, tid in found if r == 0}
            exon_support = SUPPORT[min(sp for r, sp, _ in found if r == 0)]
            same_gene = [tid for tid in coding_hits if transcripts[tid]["gene_id"] == t["gene_id"]]
            shared = "%d of %d" % (len(same_gene), coding_of_gene[t["gene_id"]])
            if b6 is not None and d2 is not None:
                change = (d2 - b6) * period
                effect = "Frameshift" if change % 3 else ("In-frame insertion" if change > 0 else "In-frame deletion")
        updates.append((t["gene"], best[2], region, effect, exon_support, shared, sid)); counts[region] += 1
    return updates, counts


def build():
    database = sqlite3.connect("file:" + FROM["mm10"] + "?mode=ro", uri=True)
    repeats = database.execute("SELECT id, chromosome, start, end, period, c57bl6j_copies, dba2j_copies FROM bxd_str").fetchall()
    database.close()
    updates, counts = annotate(repeats)

    # ---- Step 3: the database, version 5.12
    for assembly in ("mm10", "mm39"):
        shutil.copyfile(FROM[assembly], TO[assembly])
        database = sqlite3.connect(TO[assembly])
        assert dict(database.execute("SELECT item, value FROM source"))["database version"] == "5.11", FROM[assembly]
        for column in ("symbol", "transcript", "region", "effect", "exon_support", "coding_transcripts"):
            database.execute("ALTER TABLE bxd_str ADD COLUMN %s TEXT" % column)
        database.executemany("UPDATE bxd_str SET symbol = ?, transcript = ?, region = ?, effect = ?, exon_support = ?, coding_transcripts = ? WHERE id = ?", updates)
        database.execute("UPDATE source SET value = '5.12' WHERE item = 'database version'")
        database.execute("UPDATE source SET value = ? WHERE item = 'database name'", ("v5.12_" + assembly,))
        database.execute("INSERT OR REPLACE INTO source (item, value) VALUES (?, ?)", ("BXD STR annotation (step 2o)",
                         "bxd_str.symbol, transcript, region (Ensembl 102; promoter %d bp upstream of a basic transcript; splice %d bp of intron), effect, "
                         "exon_support (CCDS, TSL1, TSL2, weak), coding_transcripts; built %s" % (PROMOTER, SPLICE, started.strftime("%d %B %Y"))))
        database.commit()
        if assembly == "mm10": summary = database.execute(
            "SELECT region, COUNT(*), SUM(c57bl6j_copies <> dba2j_copies), "
            "SUM(c57bl6j_copies <> dba2j_copies AND id NOT IN (SELECT bxd_str_id FROM variant WHERE bxd_str_id IS NOT NULL)) FROM bxd_str GROUP BY region").fetchall()
        if assembly == "mm10": coding = database.execute(
            "SELECT exon_support, effect, COUNT(*) FROM bxd_str WHERE region = 'Coding' AND c57bl6j_copies <> dba2j_copies "
            "AND id NOT IN (SELECT bxd_str_id FROM variant WHERE bxd_str_id IS NOT NULL) GROUP BY exon_support, effect").fetchall()
        database.close()

    # ---- Step 4: the run record
    lines = ["Step 2o of the LGVB: BXD STRs on the Ensembl 102 gene models, database 5.12. " + started.strftime("%d %B %Y %H:%M") + ", Python " + platform.python_version(),
             "gene models: " + GENE_MODELS + "; promoter: %d bp upstream of a basic transcript; splice region: %d bp of intron beside an internal exon boundary" % (PROMOTER, SPLICE), "",
             "%-16s %10s %16s %38s" % ("region", "repeats", "founders differ", "founders differ, new to the database")]
    for region in REGIONS:
        row = [r for r in summary if r[0] == region]
        if row: lines.append("%-16s %10d %16d %38d" % (region, row[0][1], row[0][2] or 0, row[0][3] or 0))
    lines += ["", "coding repeats where the founders differ, new to the database, by exon support and effect:"]
    lines += ["  %-6s %-20s %5d" % (support_, effect or "founder not called", n) for support_, effect, n in coding]
    lines += ["", "seconds: %d" % round(time.time() - clock)]
    open(RECORD, "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__": build()                                                     # so that step 2q can borrow annotate() without running the build
