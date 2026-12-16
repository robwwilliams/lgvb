#
# 2b_add_structural_variants.py - Step 2b of the UM-HET3 & BXD variant browser: structural variants of the founders, from long reads
#
# Written by Claude (Opus 5.5) for Rob Williams, 7 December 2026. Rob: "do download the two files (123 MB and 51 kB) and build
# the structural-variant layer."
#   - Source: Ferraj et al. 2023, Cell Genomics 3:100291 (doi 10.1016/j.xgen.2023.100291), Christine Beck's lab. PacBio long-read
#     assemblies of 20 inbred strains, among them BALB/cByJ, C3H/HeJ, DBA/2J and C57BL/6NJ, aligned to GRCm39; structural
#     variants (50 bp or more) called with PAV. Callset: Zenodo record 7644286 (doi 10.5281/zenodo.7644286), CC BY 4.0,
#     merged_SV_VCF.zip: insertions and deletions (genotypes, and sequences) and inversions.
#   - Kept: every variant carried by BALB/cByJ (C), C3H/HeJ (H) or DBA/2J (D). B, C57BL/6J, is the reference, so it never carries one.
#     C57BL/6NJ's genotype is kept as a check, as for the short-read variants.
#   - Genotypes come from one assembled haplotype per strain ("1|."): 1 carries the variant, 0 does not, "." no assembly there.
#   - Positions are moved from GRCm39 to mm10 (GRCm38) with UCSC's chain file mm39ToMm10.over.chain.gz, by this script's own
#     reader of chain files. A deletion or inversion is kept if both its ends fall in aligned blocks of the same chain, on the
#     same chromosome and strand, and its length in mm10 is within 5% (or 20 bp) of its length in GRCm39. An insertion is kept
#     if the bases on both sides of it fall in one chain and stay next to each other. The rest are counted and left out.
#   - Effect on genes: from Ensembl release 102 (mm10), as for the short-read variants, by overlap with each transcript:
#     whole transcript deleted; coding sequence deleted, or an insertion inside it; exons inverted; splice site (2 intron
#     bases at an exon's edge) disrupted; 5' or 3' UTR; exon of a noncoding transcript; intron; intergenic. The most severe
#     transcript is kept, then a CCDS one, a basic one, a protein-coding one, the longest.
#   - Tandem repeats: an inserted or deleted sequence of 100 bp or more whose 20-mers mostly recur at one spacing is called a
#     tandem repeat of a unit of that length. PAV's flag REF_TRF (the variant meets a tandem repeat of the reference) is kept too.
#   - Added by hand (8 December 2026, Rob: "we should add the variant in or near Gal3st2b to our sqlite db"): the structural
#     variants of curated_structural_variants.tsv, published elsewhere but absent from the callset. Each is moved to mm10 and
#     annotated as the callset's are; its id stands in the column pav_id, and a founder not studied has the call ".".
#
# Inputs (not in git):  data/local/beck_2023/merged_SV_VCF.zip; data/local/ucsc_liftover/mm39ToMm10.over.chain.gz;
#                       data/local/ensembl_102/Mus_musculus.GRCm38.102.gtf.gz; the database of step 2
# Inputs (in git):      curated_structural_variants.tsv
# Writes:               the table structural_variant of the database (database version 5; step 2c adds the scores after it), and
#                       structural_variants_run_info.txt (in git)
# Run from the top of the repository:   python3 2b_add_structural_variants.py
#

import bisect, collections, datetime, gzip, io, platform, sqlite3, time, zipfile

SV_ARCHIVE = "data/local/beck_2023/merged_SV_VCF.zip"
SV_FILES = {"genotypes": "merged_SV_VCF/variants_freeze5_sv_insdel_sym.vcf.gz", "sequences": "merged_SV_VCF/variants_freeze5_sv_insdel_alt.vcf.gz",
            "inversions": "merged_SV_VCF/variants_freeze5_sv_inv_sym.vcf.gz"}
CHAIN = "data/local/ucsc_liftover/mm39ToMm10.over.chain.gz"
GENE_MODELS = "data/local/ensembl_102/Mus_musculus.GRCm38.102.gtf.gz"
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.2_mm10.sqlite"
RUN_RECORD = "structural_variants_run_info.txt"
CURATED = "curated_structural_variants.tsv"
DATABASE_VERSION = 5
SAMPLES = {"C": "BALBcByJ", "H": "C3HHeJ", "D": "DBA", "6NJ": "6NJ"}                          # our founders, as the callset names them
CHROMOSOMES = [str(number) for number in range(1, 20)] + ["X"]
LENGTH_TOLERANCE = (0.05, 20)                                                           # a deletion's length in mm10 may differ by 5%, or 20 bp
SPLICE_BASES = 2
TANDEM_MIN_LENGTH, TANDEM_K, TANDEM_MIN_SHARE = 100, 20, 0.5
SEVERITY = ["Transcript deleted", "Coding deletion", "Coding insertion", "Exons inverted", "Splice site disrupted",
            "5' UTR", "3' UTR", "Noncoding exon", "Intron", "Intergenic"]               # most severe first
DOMAIN_OF = {"Transcript deleted": "Coding", "Coding deletion": "Coding", "Coding insertion": "Coding", "Exons inverted": "Coding",
             "Splice site disrupted": "Splice site", "5' UTR": "5' UTR", "3' UTR": "3' UTR", "Noncoding exon": "Noncoding exon",
             "Intron": "Intron", "Intergenic": "Intergenic"}
SV_FUNCTIONS = ["Transcript deleted", "Coding deletion", "Coding insertion", "Exons inverted", "Splice site disrupted"]
counts = collections.Counter()


# ---- Step 1. GRCm39 to mm10: UCSC's chain file, read here ------------------------------------------------------------------------------------
def readChains():                                                                      # per GRCm39 chromosome: sorted aligned blocks
    blocks = collections.defaultdict(list)
    with gzip.open(CHAIN, "rt") as handle:
        for line in handle:
            if line.startswith("chain"):
                _, _, t_name, _, t_strand, t_start, _, q_name, q_size, q_strand, q_start, _, chain_id = line.split()
                assert t_strand == "+"
                t, q, header = int(t_start), int(q_start), (q_name, int(q_size), q_strand, int(chain_id))
            elif line.strip():
                numbers = [int(value) for value in line.split()]
                blocks[t_name].append((t, t + numbers[0], q, header))
                if len(numbers) == 3: t += numbers[0] + numbers[1]; q += numbers[0] + numbers[2]
    for name in blocks: blocks[name].sort()
    starts = {name: [block[0] for block in blocks[name]] for name in blocks}
    return blocks, starts


def liftPoint(chains, chromosome, position):                                          # 1-based GRCm39 position: (chromosome, 1-based mm10 position, chain, strand) or None
    blocks, starts = chains
    name = "chr" + chromosome
    if name not in blocks: return None
    at = bisect.bisect_right(starts[name], position - 1) - 1
    if at < 0: return None
    t_start, t_end, q_start, (q_name, q_size, q_strand, chain_id) = blocks[name][at]
    if not t_start <= position - 1 < t_end: return None
    q = q_start + (position - 1 - t_start)
    if q_strand == "-": q = q_size - q - 1
    return q_name.replace("chr", ""), q + 1, chain_id, q_strand


def liftInterval(chains, chromosome, first, last):                                     # an interval of GRCm39 bases to mm10, or None
    one, two = liftPoint(chains, chromosome, first), liftPoint(chains, chromosome, last)
    if one is None or two is None: return None
    if one[0] != two[0] or one[2] != two[2] or one[3] != "+" or two[3] != "+": return None
    start, end = min(one[1], two[1]), max(one[1], two[1])
    length, mapped = last - first + 1, end - start + 1
    if abs(mapped - length) > max(LENGTH_TOLERANCE[0] * length, LENGTH_TOLERANCE[1]): return None
    return one[0], start, end


# ---- Step 2. The callset: the founders' variants, with their sequences -----------------------------------------------------------------------
def info(text):
    fields = {}
    for part in text.split(";"):
        key, _, value = part.partition("=")
        fields[key] = value if value else True
    return fields


def readCallset():
    archive = zipfile.ZipFile(SV_ARCHIVE)
    kept = {}
    for name in ("genotypes", "inversions"):
        with gzip.open(archive.open(SV_FILES[name])) as raw:
            column = None
            for line in io.TextIOWrapper(raw, encoding="utf-8"):
                if line.startswith("##"): continue
                fields = line.rstrip("\n").split("\t")
                if line.startswith("#CHROM"): column = {sample: fields.index(sample) for sample in SAMPLES.values()}; continue
                counts["callset records"] += 1
                calls = {founder: fields[column[sample]].split("|")[0] for founder, sample in SAMPLES.items()}
                if "1" not in (calls["C"], calls["H"], calls["D"]): continue
                details = info(fields[7])
                kept[fields[2]] = {"chromosome": fields[0].replace("chr", ""), "pos": int(fields[1]), "kind": details["SVTYPE"], "length": abs(int(details["SVLEN"])),
                                   "calls": calls, "ref_trf": int("REF_TRF" in details), "lead": details.get("SAMPLE", ""), "sequence": ""}
                counts["kept: carried by BALB/cByJ, C3H/HeJ or DBA/2J"] += 1
    with gzip.open(archive.open(SV_FILES["sequences"])) as raw:                           # the inserted or deleted bases
        for line in io.TextIOWrapper(raw, encoding="utf-8"):
            if line[0] == "#": continue
            fields = line.split("\t", 6)
            sv = kept.get(fields[2])
            if sv is None: continue
            sv["sequence"] = (fields[4] if sv["kind"] == "INS" else fields[3])[1:]           # the first base is VCF's anchor
    return kept


def readCurated():                                                                     # the variants added by hand, in the callset's form
    with open(CURATED, encoding="utf-8") as handle:
        lines = [line.rstrip("\n").split("\t") for line in handle if not line.startswith("#") and line.strip()]
    curated = {}
    for values in lines[1:]:
        row = dict(zip(lines[0], values))
        first, last = int(row["grcm39_start"]), int(row["grcm39_end"])
        assert row["kind"] in ("DEL", "INV") and last > first, row["id"]                  # an insertion would need its sequence
        calls = {founder: row["call_" + founder] for founder in SAMPLES}
        assert all(call in ("0", "1", ".") for call in calls.values()) and "1" in (calls["C"], calls["H"], calls["D"]), row["id"]
        curated[row["id"]] = {"chromosome": row["grcm39_chromosome"], "pos": first - 1 if row["kind"] == "DEL" else first, "kind": row["kind"],
                              "length": last - first + 1, "calls": calls, "ref_trf": 0, "lead": "added by hand: " + row["source"], "sequence": ""}
        counts["added by hand (curated_structural_variants.tsv)"] += 1
    return curated


# ---- Step 3. Tandem repeats --------------------------------------------------------------------------------------------------------------------
def tandemRepeat(sequence):                                                            # (unit length, copies) or (None, None)
    if len(sequence) < TANDEM_MIN_LENGTH: return None, None
    sequence = sequence.upper()
    last, spacing, recurring = {}, collections.Counter(), 0
    for i in range(len(sequence) - TANDEM_K + 1):
        word = sequence[i:i + TANDEM_K]
        if word in last: spacing[i - last[word]] += 1; recurring += 1
        last[word] = i
    if not spacing or recurring < TANDEM_MIN_SHARE * (len(sequence) - TANDEM_K + 1): return None, None
    unit = spacing.most_common(1)[0][0]
    return unit, round(len(sequence) / unit)


# ---- Step 4. Effect on genes (Ensembl 102) ----------------------------------------------------------------------------------------------------
class Transcript: pass


def readTranscripts():
    transcripts = {}
    with gzip.open(GENE_MODELS, "rt") as handle:
        for line in handle:
            if line[0] == "#": continue
            chromosome, _, feature, start, end, _, strand, _, attributes = line.rstrip("\n").split("\t")
            if chromosome not in CHROMOSOMES or feature not in ("transcript", "exon", "CDS", "stop_codon"): continue
            get = lambda key: attributes.split(key + ' "', 1)[1].split('"', 1)[0] if key + ' "' in attributes else ""
            if feature == "transcript":
                t = Transcript(); t.id, t.gene, t.symbol, t.biotype = get("transcript_id"), get("gene_id"), get("gene_name") or get("gene_id"), get("transcript_biotype")
                t.chromosome, t.strand, t.start, t.end = chromosome, strand, int(start), int(end)
                t.ccds, t.basic = 'tag "CCDS"' in attributes, 'tag "basic"' in attributes
                t.exons, t.coding = [], []
                transcripts[t.id] = t
            elif feature == "exon": transcripts[get("transcript_id")].exons.append((int(start), int(end), int(get("exon_number"))))
            else: transcripts[get("transcript_id")].coding.append((int(start), int(end)))
    by_chromosome = collections.defaultdict(list)
    for t in transcripts.values():
        t.exons.sort(); t.cds = (min(s for s, _ in t.coding), max(e for _, e in t.coding)) if t.coding else None
        t.cds_length = sum(e - s + 1 for s, e in t.coding)
        by_chromosome[t.chromosome].append(t)
    index = {}
    for chromosome, items in by_chromosome.items():
        items.sort(key=lambda t: t.start)
        index[chromosome] = (items, [t.start for t in items], max(t.end - t.start for t in items))
    return index


def effectOnTranscript(t, kind, start, end):                                          # one SV against one transcript: (function, exon, intron)
    exons = t.exons
    count = len(exons)
    numbered = sorted(exons, key=lambda e: e[2])
    if kind == "DEL" and start <= t.start and end >= t.end: return ("Transcript deleted" if t.coding else "Noncoding exon"), None, None   # a whole noncoding transcript counts as its exons
    touched = [e for e in exons if e[0] <= end and e[1] >= start] if kind != "INS" else [e for e in exons if e[0] <= start <= e[1] and start - 1 >= e[0]]
    def inCoding(first, last): return any(s <= last and e >= first for s, e in t.coding)
    if touched:
        number = min(e[2] for e in touched)
        if kind == "INV": return "Exons inverted", number, None
        if t.coding and inCoding(start - (1 if kind == "INS" else 0), start if kind == "INS" else end):
            return ("Coding insertion" if kind == "INS" else "Coding deletion"), number, None
        if not t.coding: return "Noncoding exon", number, None
        before = (start < t.cds[0]) if t.strand == "+" else (start > t.cds[1])
        return ("5' UTR" if before else "3' UTR"), number, None
    for (s1, e1, n1), (s2, e2, n2) in zip(exons, exons[1:]):                           # introns, in genome order
        intron_start, intron_end = e1 + 1, s2 - 1
        near = [(intron_start, intron_start + SPLICE_BASES - 1), (intron_end - SPLICE_BASES + 1, intron_end)]
        if kind == "INS":                                                              # the insertion lies between bases start - 1 and start
            if intron_start <= start <= intron_end + 1:
                at_donor_end = start <= intron_start + SPLICE_BASES - 1                     # at the exon's edge, or within the 2 splice bases
                at_acceptor_end = start >= intron_end - SPLICE_BASES + 2
                return ("Splice site disrupted" if at_donor_end or at_acceptor_end else "Intron"), None, min(n1, n2)
        elif start <= intron_end and end >= intron_start:
            if any(start <= b and end >= a for a, b in near): return "Splice site disrupted", None, min(n1, n2)
            return "Intron", None, min(n1, n2)
    return None, None, None


def effectOfSv(index, chromosome, kind, start, end):
    if chromosome not in index: return None
    items, starts, longest = index[chromosome]
    found = []
    for t in items[max(0, bisect.bisect_left(starts, start - longest)): bisect.bisect_right(starts, end)]:
        if t.end < start or t.start > end: continue
        function, exon, intron = effectOnTranscript(t, kind, start, end)
        if function: found.append((function, exon, intron, t))
    if not found: return None
    function, exon, intron, t = min(found, key=lambda f: (SEVERITY.index(f[0]), not f[3].ccds, not f[3].basic, f[3].biotype != "protein_coding", -f[3].cds_length))
    return function, exon, intron, t, len(found)


# ---- Step 5. The table ---------------------------------------------------------------------------------------------------------------------------
def pattern(calls):                                                                    # alleles of C, B, H, D numbered from C's, as for the short-read variants
    alleles = [calls["C"], "0", calls["H"], calls["D"]]
    if "." in alleles: return None
    seen = []
    for allele in alleles:
        if allele not in seen: seen.append(allele)
    return "".join(str(seen.index(allele)) for allele in alleles)


def build():
    started = time.time()
    chains = readChains()
    for chromosome, position, expected in (("1", 5182608, 5112385), ("1", 5179654, 5109431), ("1", 5184599, 5114376), ("1", 5172972, 5102749), ("1", 5206270, 5136047)):
        lifted = liftPoint(chains, chromosome, position)                                 # agreed with Ensembl's assembly map on 7 December 2026
        assert lifted and lifted[1] == expected, (position, lifted, expected)
    callset = readCallset()
    curated = readCurated()
    assert not set(curated) & set(callset)
    callset.update(curated)
    index = readTranscripts()
    rows = []
    for pav_id, sv in callset.items():
        kind, length, pos = sv["kind"], sv["length"], sv["pos"]
        if sv["chromosome"] not in CHROMOSOMES: counts["left out: chromosome not 1-19 or X"] += 1; continue
        if kind == "INS":
            one, two = liftPoint(chains, sv["chromosome"], pos), liftPoint(chains, sv["chromosome"], pos + 1)
            if not one or not two or one[0] != two[0] or one[2] != two[2] or one[3] != "+" or two[1] != one[1] + 1:
                counts["left out: could not be moved to mm10 (insertion)"] += 1; continue
            chromosome, start, end = two[0], two[1], two[1]                               # the insertion lies just before this base
        else:
            lifted = liftInterval(chains, sv["chromosome"], pos + 1, pos + length) if kind == "DEL" else liftInterval(chains, sv["chromosome"], pos, pos + length - 1)
            if not lifted: counts["left out: could not be moved to mm10 (%s)" % ("deletion" if kind == "DEL" else "inversion")] += 1; continue
            chromosome, start, end = lifted
        if chromosome != sv["chromosome"]: counts["left out: moved to another chromosome"] += 1; continue
        unit, copies = tandemRepeat(sv["sequence"])
        effect = effectOfSv(index, chromosome, kind, start, end)
        if effect:
            function, exon, intron, t, touched = effect
            symbol, gene_id, transcript, biotype = t.symbol, t.gene, t.id, t.biotype
            intron_of = "intron %d of %d" % (intron, len(t.exons) - 1) if intron else ""
        else:
            function, exon, intron_of, symbol, gene_id, transcript, touched = "Intergenic", None, "", None, None, None, 0
        words = {"INS": "insertion", "DEL": "deletion", "INV": "inversion"}[kind]
        detail = "%s bp %s" % (format(length, ","), words) + (", " + intron_of if intron_of else "") + (", tandem repeat of a %d bp unit, about %d copies" % (unit, copies) if unit else "")
        calls = sv["calls"]
        confident = int("." not in (calls["C"], calls["H"], calls["D"]))
        rows.append((chromosome, start, end, kind, length, pav_id, sv["chromosome"], pos, calls["C"], calls["H"], calls["D"], calls["6NJ"], confident, pattern(calls),
                     sv["ref_trf"], unit, copies, sv["sequence"], sv["lead"], symbol, gene_id, transcript, exon, intron_of, DOMAIN_OF[function], function, detail, touched))
        counts["in the table: " + words] += 1
        counts["domain " + DOMAIN_OF[function]] += 1
        counts["function " + function] += 1
        if unit: counts["tandem repeats (unit found in the sequence)"] += 1
    rows.sort(key=lambda row: (CHROMOSOMES.index(row[0]), row[1], row[2]))

    database = sqlite3.connect(DATABASE)
    database.executescript("DROP TABLE IF EXISTS structural_variant;"
        "CREATE TABLE structural_variant (id INTEGER PRIMARY KEY, chromosome TEXT, start INTEGER, end INTEGER, kind TEXT, length INTEGER, pav_id TEXT,"
        " grcm39_chromosome TEXT, grcm39_position INTEGER, call_C TEXT, call_H TEXT, call_D TEXT, call_6NJ TEXT, confident INTEGER, pattern TEXT,"
        " reference_tandem_repeat INTEGER, repeat_unit INTEGER, repeat_copies INTEGER, sequence TEXT, lead_sample TEXT, symbol TEXT, gene_id TEXT, transcript TEXT,"
        " exon INTEGER, intron TEXT, domain TEXT, function TEXT, detail TEXT, transcripts_touched INTEGER);")
    database.executemany("INSERT INTO structural_variant VALUES (NULL" + ",?" * 28 + ")", rows)
    database.executescript("CREATE INDEX sv_by_start ON structural_variant (chromosome, start); CREATE INDEX sv_by_end ON structural_variant (chromosome, end);"
                           "CREATE INDEX sv_by_gene ON structural_variant (symbol);")
    facts = [("structural variants from", "Ferraj et al. 2023, Cell Genomics 3:100291 (Christine Beck's lab; PacBio assemblies; PAV); Zenodo 10.5281/zenodo.7644286, CC BY 4.0"),
             ("structural variants added by hand", "%d, from curated_structural_variants.tsv" % len(curated)),
             ("structural variants moved to mm10 with", "UCSC mm39ToMm10.over.chain.gz"), ("database version", str(DATABASE_VERSION)),
             ("structural variants added", datetime.datetime.now().strftime("%Y-%m-%d %H:%M"))]
    database.executemany("DELETE FROM source WHERE item = ?", [(item,) for item, _ in facts])
    database.executemany("INSERT INTO source VALUES (?, ?)", facts)
    database.commit()
    counts["genotypes: C57BL/6NJ carries it too"] = sum(1 for row in rows if row[11] == "1")
    with open(RUN_RECORD, "w", encoding="utf-8") as handle:
        handle.write("Run record of 2b_add_structural_variants.py\n")
        for item, value in facts: handle.write("%s: %s\n" % (item, value))
        handle.write("built by: 2b_add_structural_variants.py\npython: %s on %s\nminutes: %.1f\n\n" % (platform.python_version(), platform.platform(), (time.time() - started) / 60))
        for key in sorted(counts): handle.write("%-70s %d\n" % (key, counts[key]))
    print(open(RUN_RECORD, encoding="utf-8").read())


if __name__ == "__main__": build()                                                     # so that another script can borrow a function without rebuilding the table
