#
# 2_build_database.py - Step 2 of the UM-HET3 founder variant database: every variant, the allele of each founder, and its effect on the gene
#
# Written by Claude (Fable 5.2) for Rob Williams, 7 December 2026. Rob: "take the big variant file (Supplementary table 17 of Arends et al.
# 620 Mb ZIP) and put it into SQLite or equivalent and then build a simple GUI for display and export similar to our Variant Browser in
# GeneNetwork." And: "Use Danny's file as reference UNLESS is disagrees with ENSEMBL."
#
#   - The founders:  C = BALB/cByJ (mother's mother), B = C57BL/6J (mother's father), H = C3H/HeJ (father's mother), D = DBA/2J (father's
#     father). A UM-HET3 mouse gets C or B from its mother and H or D from its father.
#   - B is the reference. Rob: "The founder is C57BL/6J, not the NJ substrain." The reference genome is C57BL/6J, so B's allele is the
#     reference allele at every site. The VCF's second sample, C57BL/6NJ, is kept as a check (call_6NJ): where it carries another allele
#     than the reference, the site is marked. If C, H and D carry that allele too, the site is private to C57BL/6J or an error in the reference.
#   - A confident call: homozygous, with at least MIN_DEPTH reads. A confident site: C, H and D confident, and C57BL/6NJ not heterozygous.
#     Heterozygous calls in inbred strains are artifacts; such sites are kept, marked as not confident, and left out of every count of patterns.
#   - The pattern of a confident site: the alleles of C, B, H and D, numbered from C's allele, e.g. "0010" = private to C3H/HeJ,
#     "0001" = private to DBA/2J, "0011" = C3H/HeJ and DBA/2J against BALB/cByJ and B6.
#       mother_differs = C and B carry different alleles (the mother's contrast can see the site)
#       father_differs = H and D carry different alleles (the father's contrast can see the site)
#   - The effect on the gene: gene models of Ensembl release 102 (the last for GRCm38). Each variant is judged against every transcript
#     it touches; the most severe effect is stored with the variant, and every exon or splice-site effect goes to the table consequence.
#       Coding SNP: the codon is read from Ensembl's own coding sequence, so the reference base of the VCF is checked against Ensembl at
#       every coding SNP (agrees_with_ensembl). Amino-acid changes are written from the reference (C57BL/6J) to the other allele.
#       Splice site: the SPLICE_BASES intron bases on each side of an intron.
#   - One database per assembly. Alleles are stored as sequence, so calls from another assembly or from long reads fit the same tables.
#
# Inputs (not in git):  data/local/founder_db/chr<N>.tsv (step 1); data/local/ensembl_102/ (two files from ftp.ensembl.org, release 102)
# Writes (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.2_mm10.sqlite          and the run record build_run_info.txt (in git)
# Run from the top of the repository:   .venv/bin/python -I UMHET3/variant_browser/2_build_database.py        (about 10 minutes, one core)
#

import bisect, datetime, gzip, os, platform, sqlite3, time

FILTERED_FOLDER = "data/local/founder_db"                                              # chr<N>.tsv from 1_filter_vcf.sh
GENE_MODELS = "data/local/ensembl_102/Mus_musculus.GRCm38.102.gtf.gz"
CODING_SEQUENCES = "data/local/ensembl_102/Mus_musculus.GRCm38.cds.all.fa.gz"
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.2_mm10.sqlite"
RUN_RECORD = "UMHET3/variant_browser/build_run_info.txt"
ASSEMBLY = "mm10 (GRCm38)"
CHROMOSOMES = [str(number) for number in range(1, 20)] + ["X"]
FOUNDERS = [("C", "BALB/cByJ", "mother's mother", "sequenced for Arends et al. 2026"),
            ("B", "C57BL/6J", "mother's father", "the reference genome (GRCm38); C57BL/6NJ of the Mouse Genomes Project REL-1604 is kept as a check"),
            ("H", "C3H/HeJ", "father's mother", "Mouse Genomes Project REL-1604"),
            ("D", "DBA/2J", "father's father", "Mouse Genomes Project REL-1604")]
MIN_DEPTH = 5                                                                          # reads needed for a confident homozygous call
SPLICE_BASES = 2                                                                       # intron bases next to an exon that count as the splice site
TRANSCRIPT_BUCKET = 20000                                                              # bp; index of transcripts by position
GENE_BUCKET = 100000                                                                   # bp; index of genes by position

AMINO_ACIDS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AMINO_ACIDS[16 * i + 4 * j + k] for i, a in enumerate("TCAG") for j, b in enumerate("TCAG") for k, c in enumerate("TCAG")}
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
INTRON, INTERGENIC = 13, 14                                                            # severity ranks of the two effects that are not stored per transcript
counts = {}                                                                            # the run record


def count(what, by=1):
    counts[what] = counts.get(what, 0) + by


class Transcript:
    __slots__ = ("id", "gene", "symbol", "biotype", "strand", "start", "end", "ccds", "basic", "exons", "coding", "phase", "exon_starts", "exon_ends",
                 "exon_numbers", "coding_starts", "coding_ends", "coding_offsets", "coding_length", "sequence", "sequence_ok")


def attribute(text, key):                                                              # the value of one key of a GTF attribute column
    at = text.find(key + ' "')
    if at < 0: return ""
    at += len(key) + 2
    return text[at:text.index('"', at)]


# ---- Step 1. Gene models and coding sequences of Ensembl -----------------------------------------------------------------------------------
def readGeneModels():
    genes, transcripts = {}, {}
    wanted = set(CHROMOSOMES)
    with gzip.open(GENE_MODELS, "rt") as handle:
        for line in handle:
            if line[0] == "#": continue
            chromosome, _, feature, start, end, _, strand, frame, attributes = line.rstrip("\n").split("\t")
            if chromosome not in wanted: continue
            if feature == "gene":
                gene = attribute(attributes, "gene_id")
                genes[gene] = (attribute(attributes, "gene_name") or gene, attribute(attributes, "gene_biotype"), chromosome, int(start), int(end), strand)
            elif feature == "transcript":
                t = Transcript()
                t.id = attribute(attributes, "transcript_id"); t.gene = attribute(attributes, "gene_id")
                t.symbol = attribute(attributes, "gene_name") or t.gene; t.biotype = attribute(attributes, "transcript_biotype")
                t.strand = strand; t.start = int(start); t.end = int(end)
                t.ccds = 'tag "CCDS"' in attributes; t.basic = 'tag "basic"' in attributes
                t.exons = []; t.coding = []; t.sequence = None; t.sequence_ok = False
                transcripts[t.id] = (chromosome, t)
            elif feature == "exon":
                transcripts[attribute(attributes, "transcript_id")][1].exons.append((int(start), int(end), int(attribute(attributes, "exon_number"))))
            elif feature == "CDS" or feature == "stop_codon":
                transcripts[attribute(attributes, "transcript_id")][1].coding.append((int(start), int(end), frame, feature))
    return genes, transcripts


def readCodingSequences():
    sequences, name, parts = {}, None, []
    with gzip.open(CODING_SEQUENCES, "rt") as handle:
        for line in handle:
            if line[0] == ">":
                if name: sequences[name] = "".join(parts)
                name = line[1:].split(" ", 1)[0].split(".")[0]; parts = []
            else:
                parts.append(line.strip().upper())
    if name: sequences[name] = "".join(parts)
    return sequences


def finishTranscript(t, sequences):                                                    # sorted exons; coding segments with their offsets in the coding sequence
    t.exons.sort()
    t.exon_starts = [exon[0] for exon in t.exons]; t.exon_ends = [exon[1] for exon in t.exons]; t.exon_numbers = [exon[2] for exon in t.exons]
    t.coding_starts, t.coding_ends, t.coding_offsets, t.coding_length, t.phase = [], [], [], 0, 0
    if not t.coding: return
    pieces = sorted(t.coding)
    proper = [piece for piece in pieces if piece[3] == "CDS"]
    if not proper: return
    t.phase = int((proper[0] if t.strand == "+" else proper[-1])[2])                    # bases before the first whole codon (not 0 if the 5' end is incomplete)
    segments = []
    for start, end, _, _ in pieces:                                                    # the stop codon joins the last coding segment
        if segments and start <= segments[-1][1] + 1: segments[-1][1] = max(segments[-1][1], end)
        else: segments.append([start, end])
    lengths = [end - start + 1 for start, end in segments]
    t.coding_starts = [segment[0] for segment in segments]; t.coding_ends = [segment[1] for segment in segments]
    t.coding_length = sum(lengths)
    before = 0
    offsets = [0] * len(segments)
    for index in (range(len(segments)) if t.strand == "+" else range(len(segments) - 1, -1, -1)):
        offsets[index] = before; before += lengths[index]
    t.coding_offsets = offsets
    t.sequence = sequences.get(t.id)
    padding = (3 - t.phase) % 3                                                        # Ensembl writes an incomplete first codon with N in place of its missing bases
    if t.sequence is not None and padding and len(t.sequence) == t.coding_length + padding and t.sequence.startswith("N" * padding): t.sequence = t.sequence[padding:]
    t.sequence_ok = t.sequence is not None and len(t.sequence) == t.coding_length
    count("coding transcripts"); count("coding transcripts whose Ensembl sequence fits the model" if t.sequence_ok else "coding transcripts whose Ensembl sequence does not fit")


def buildIndexes(genes, transcripts):
    exon_union, transcript_index, gene_index = {}, {}, {}
    spans = {chromosome: [] for chromosome in CHROMOSOMES}
    for chromosome, t in transcripts.values():
        index = transcript_index.setdefault(chromosome, {})
        for bucket in range(t.start // TRANSCRIPT_BUCKET, t.end // TRANSCRIPT_BUCKET + 1): index.setdefault(bucket, []).append(t)
        for start, end in zip(t.exon_starts, t.exon_ends): spans[chromosome].append((start - SPLICE_BASES, end + SPLICE_BASES))
    for chromosome in CHROMOSOMES:                                                     # every exon, widened by the splice bases, merged
        starts, ends = [], []
        for start, end in sorted(spans[chromosome]):
            if ends and start <= ends[-1] + 1: ends[-1] = max(ends[-1], end)
            else: starts.append(start); ends.append(end)
        exon_union[chromosome] = (starts, ends)
    for gene, (symbol, biotype, chromosome, start, end, strand) in genes.items():
        index = gene_index.setdefault(chromosome, {})
        for bucket in range(start // GENE_BUCKET, end // GENE_BUCKET + 1): index.setdefault(bucket, []).append((biotype != "protein_coding", end - start, start, end, symbol, gene))
    for index in gene_index.values():
        for bucket in index.values(): bucket.sort()                                    # protein-coding genes first, then the shorter gene
    return exon_union, transcript_index, gene_index


# ---- Step 2. The effect of one allele on one transcript ------------------------------------------------------------------------------------
def codingSnp(t, position, segment, ref, alt, exon):
    offset = t.coding_offsets[segment] + (position - t.coding_starts[segment] if t.strand == "+" else t.coding_ends[segment] - position)
    if not t.sequence_ok: return (9, "Coding", "Coding, effect not worked out", "", exon, None, None)
    if t.strand == "-": ref = ref.translate(COMPLEMENT); alt = alt.translate(COMPLEMENT)
    if t.sequence[offset] != ref: return (9, "Coding", "Coding, effect not worked out", "reference base differs from Ensembl", exon, None, False)
    in_frame = offset - t.phase
    codon_at = t.phase + 3 * (in_frame // 3)
    codon = t.sequence[codon_at:codon_at + 3]
    if in_frame < 0 or len(codon) < 3 or codon not in CODON: return (9, "Coding", "Coding, effect not worked out", "incomplete codon", exon, None, True)
    within = in_frame % 3
    changed = codon[:within] + alt + codon[within + 1:]
    if changed not in CODON: return (9, "Coding", "Coding, effect not worked out", "", exon, None, True)
    was, becomes, residue = CODON[codon], CODON[changed], in_frame // 3 + 1
    shown = lambda triplet: triplet[:within].lower() + triplet[within] + triplet[within + 1:].lower()
    detail = "%s → %s, %s → %s, %d" % (was, becomes, shown(codon), shown(changed), residue)
    if was == becomes: return (8, "Coding", "Synonymous", detail, exon, residue, True)
    if becomes == "*": return (1, "Coding", "Stop gained", detail, exon, residue, True)
    if was == "*": return (3, "Coding", "Stop lost", detail, exon, residue, True)
    if residue == 1 and was == "M" and t.phase == 0: return (4, "Coding", "Start lost", detail, exon, residue, True)
    return (7, "Coding", "Nonsynonymous", detail, exon, residue, True)


def effectOnTranscript(t, first, last, snp, ref, alt, length_change):                   # first..last: the bases the allele changes (1-based, inclusive)
    exons = len(t.exon_starts)
    near = bisect.bisect_right(t.exon_starts, last + SPLICE_BASES) - 1                 # the last exon that starts at or before the changed bases
    for index in (near - 1, near):
        if index < 0: continue
        if index < exons - 1 and first <= t.exon_ends[index] + SPLICE_BASES and last >= t.exon_ends[index] + 1:
            return (5, "Splice site", "Splice donor" if t.strand == "+" else "Splice acceptor", "", t.exon_numbers[index], None, None)
        if index > 0 and first <= t.exon_starts[index] - 1 and last >= t.exon_starts[index] - SPLICE_BASES:
            return (5, "Splice site", "Splice acceptor" if t.strand == "+" else "Splice donor", "", t.exon_numbers[index], None, None)
    at = bisect.bisect_right(t.exon_starts, last) - 1
    if at < 0 or t.exon_ends[at] < first: return (INTRON, "Intron", "", "", None, None, None)
    exon = t.exon_numbers[at]
    if not t.coding_starts: return (12, "Noncoding exon", "", "", exon, None, None)
    segment = bisect.bisect_right(t.coding_starts, last) - 1
    if segment >= 0 and t.coding_ends[segment] >= first:
        if snp: return codingSnp(t, first, segment, ref, alt, exon)
        if length_change % 3: return (2, "Coding", "Frameshift", "%+d bp" % length_change, exon, None, None)
        if length_change == 0: return (9, "Coding", "Coding, effect not worked out", "several bases replaced", exon, None, None)
        return (6, "Coding", "In-frame insertion" if length_change > 0 else "In-frame deletion", "%+d bp" % length_change, exon, None, None)
    before_coding = last < t.coding_starts[0]
    after_coding = first > t.coding_ends[-1]
    if before_coding or after_coding: return ((10, "5' UTR") if before_coding == (t.strand == "+") else (11, "3' UTR")) + ("", "", exon, None, None)
    return (12, "Noncoding exon", "", "", exon, None, None)


def changedBases(position, ref, alt):                                                  # the smallest description of an allele: (first, last, snp, ref, alt, length change)
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]: ref = ref[:-1]; alt = alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]: ref = ref[1:]; alt = alt[1:]; position += 1
    if len(ref) == 1 and len(alt) == 1: return position, position, True, ref, alt, 0
    if len(alt) == 1 and ref[0] == alt[0]: return position + 1, position + len(ref) - 1, False, ref, alt, 1 - len(ref)      # deletion
    if len(ref) == 1 and ref[0] == alt[0]: return position, position + 1, False, ref, alt, len(alt) - 1                     # insertion between two bases
    return position, position + len(ref) - 1, False, ref, alt, len(alt) - len(ref)


def effectsOfAllele(chromosome, position, ref, alt, exon_union, transcript_index, gene_index):
    first, last, snp, ref, alt, length_change = changedBases(position, ref, alt)
    starts, ends = exon_union[chromosome]
    at = bisect.bisect_right(starts, last) - 1
    found = []
    if at >= 0 and ends[at] >= first:                                                  # in or beside an exon of some transcript
        index = transcript_index.get(chromosome, {})
        seen = set()
        for bucket in {first // TRANSCRIPT_BUCKET, last // TRANSCRIPT_BUCKET}:
            for t in index.get(bucket, ()):
                if t.id in seen or t.end < first or t.start > last: continue
                seen.add(t.id)
                effect = effectOnTranscript(t, first, last, snp, ref, alt, length_change)
                if effect[0] < INTRON: found.append((effect[0], not t.ccds, not t.basic, t.biotype != "protein_coding", -t.coding_length, t.id, effect, t))
    if found:
        found.sort(key=lambda entry: entry[:6])
        return found
    for _, _, start, end, symbol, gene in gene_index.get(chromosome, {}).get(position // GENE_BUCKET, ()):
        if start <= last and end >= first: return [(INTRON, symbol, gene)]
    return [(INTERGENIC, "", "")]


# ---- Step 3. One row per variant -----------------------------------------------------------------------------------------------------------
def buildDatabase():
    began = time.time()
    genes, transcripts = readGeneModels()
    sequences = readCodingSequences()
    for _, t in transcripts.values(): finishTranscript(t, sequences)
    exon_union, transcript_index, gene_index = buildIndexes(genes, transcripts)
    count("genes", len(genes)); count("transcripts", len(transcripts))
    print("gene models read: %d genes, %d transcripts (%.0f s)" % (len(genes), len(transcripts), time.time() - began), flush=True)

    if os.path.exists(DATABASE): os.remove(DATABASE)
    database = sqlite3.connect(DATABASE)
    database.executescript("""
        PRAGMA journal_mode = OFF; PRAGMA synchronous = OFF;
        CREATE TABLE source (item TEXT PRIMARY KEY, value TEXT);
        CREATE TABLE founder (code TEXT PRIMARY KEY, strain TEXT, place_in_cross TEXT, sequence_from TEXT);
        CREATE TABLE gene (gene_id TEXT PRIMARY KEY, symbol TEXT, biotype TEXT, chromosome TEXT, start INTEGER, end INTEGER, strand TEXT);
        CREATE TABLE variant (
            id INTEGER PRIMARY KEY, chromosome TEXT, position INTEGER, ref TEXT, alt TEXT, kind TEXT, quality REAL,
            call_C TEXT, call_B TEXT, call_H TEXT, call_D TEXT, call_6NJ TEXT, depth_C INTEGER, depth_H INTEGER, depth_D INTEGER, depth_6NJ INTEGER,
            confident INTEGER, pattern TEXT, alleles INTEGER, mother_differs INTEGER, father_differs INTEGER, b6nj_differs_from_reference INTEGER,
            symbol TEXT, gene_id TEXT, transcript TEXT, exon INTEGER, domain TEXT, function TEXT, detail TEXT, residue INTEGER,
            transcripts_touched INTEGER, agrees_with_ensembl INTEGER);
        CREATE TABLE consequence (variant_id INTEGER, allele TEXT, symbol TEXT, gene_id TEXT, transcript TEXT, transcript_biotype TEXT, exon INTEGER,
            domain TEXT, function TEXT, detail TEXT, residue INTEGER);
    """)
    database.executemany("INSERT INTO founder VALUES (?, ?, ?, ?)", FOUNDERS)
    database.executemany("INSERT INTO gene VALUES (?, ?, ?, ?, ?, ?, ?)", [(gene,) + record for gene, record in genes.items()])

    variant_id = 0
    for chromosome in CHROMOSOMES:
        variant_rows, consequence_rows = [], []
        with open(os.path.join(FILTERED_FOLDER, "chr%s.tsv" % chromosome)) as handle:
            for line in handle:
                field = line.rstrip("\n").split("\t")
                position, ref, alt, indel = int(field[1]), field[2], field[3], field[5] == "1"
                alleles = [ref] + alt.split(",")
                calls, sure, carried = [], [], set()
                for genotype, depth in zip(field[6:10], field[10:14]):
                    one, _, two = genotype.partition("/")
                    if one == "." or two == ".": calls.append(""); sure.append(None); continue
                    one, two = int(one), int(two)
                    if len(calls) != 1: carried.add(one); carried.add(two)                 # the second sample is C57BL/6NJ, not a founder
                    if one != two: calls.append(alleles[one] + "/" + alleles[two]); sure.append(None)
                    elif int(depth) < MIN_DEPTH: calls.append(alleles[one] + "?"); sure.append(None)
                    else: calls.append(alleles[one]); sure.append(one)
                carried.discard(0)
                carried = [index for index in sorted(carried) if alleles[index] not in ("*", "<*>")]
                if not carried: count("records in which no founder carries another allele (skipped)"); continue
                call_6NJ, sure_6NJ = calls[1], sure[1]
                calls[1], sure[1] = ref, 0                                             # B is C57BL/6J, the reference
                confident = None not in sure and "/" not in call_6NJ
                if sure_6NJ: count("sites where C57BL/6NJ carries another allele than the reference")
                if confident:
                    numbered = {}
                    pattern = "".join(str(numbered.setdefault(index, len(numbered))) for index in sure)
                    different, mother, father = len(numbered), int(sure[0] != sure[1]), int(sure[2] != sure[3])
                    count("confident sites"); count("pattern " + (pattern if different == 2 else "three or four alleles"))
                else:
                    pattern, different, mother, father = None, None, None, None
                variant_id += 1
                best, touched, agrees = None, set(), None
                for index in carried:
                    effects = effectsOfAllele(chromosome, position, ref, alleles[index], exon_union, transcript_index, gene_index)
                    if effects[0][0] >= INTRON:
                        candidate = (effects[0][0], effects[0][1], effects[0][2], None, None, "Intron" if effects[0][0] == INTRON else "Intergenic", "", "", None)
                    else:
                        for _, _, _, _, _, _, effect, t in effects:
                            touched.add(t.id)
                            consequence_rows.append((variant_id, alleles[index], t.symbol, t.gene, t.id, t.biotype, effect[4], effect[1], effect[2], effect[3], effect[5]))
                            if effect[6] is not None: agrees = effect[6] if agrees is None else (agrees and effect[6])
                        effect, t = effects[0][6], effects[0][7]
                        candidate = (effect[0], t.symbol, t.gene, t.id, effect[4], effect[1], effect[2], effect[3], effect[5])
                    if best is None or candidate[0] < best[0]: best = candidate
                    elif candidate[0] == best[0] and candidate[7] and candidate[7] not in best[7]: best = best[:7] + (best[7] + " | " + candidate[7],) + best[8:]
                if agrees is False: count("coding SNPs whose reference base differs from Ensembl")
                elif agrees: count("coding SNPs whose reference base agrees with Ensembl")
                count("domain " + best[5]); count("function " + best[6]) if best[6] else None
                variant_rows.append((variant_id, chromosome, position, ref, alt, "indel" if indel else "SNP", float(field[4]), calls[0], calls[1], calls[2], calls[3], call_6NJ,
                                     int(field[10]), int(field[12]), int(field[13]), int(field[11]), int(confident), pattern, different, mother, father, int(bool(sure_6NJ)),
                                     best[1], best[2], best[3], best[4], best[5], best[6], best[7], best[8], len(touched), None if agrees is None else int(agrees)))
                if len(variant_rows) >= 50000:
                    database.executemany("INSERT INTO variant VALUES (" + ",".join("?" * 32) + ")", variant_rows); variant_rows = []
                    database.executemany("INSERT INTO consequence VALUES (" + ",".join("?" * 11) + ")", consequence_rows); consequence_rows = []
        database.executemany("INSERT INTO variant VALUES (" + ",".join("?" * 32) + ")", variant_rows)
        database.executemany("INSERT INTO consequence VALUES (" + ",".join("?" * 11) + ")", consequence_rows)
        database.commit()
        print("chromosome %s done: %d variants so far (%.0f s)" % (chromosome, variant_id, time.time() - began), flush=True)

    database.executescript("""
        CREATE INDEX variant_by_position ON variant (chromosome, position);
        CREATE INDEX variant_by_gene ON variant (symbol);
        CREATE INDEX consequence_by_variant ON consequence (variant_id);
        CREATE INDEX consequence_by_gene ON consequence (symbol);
    """)
    count("variants", variant_id)
    made = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    facts = [("assembly", ASSEMBLY), ("variants from", "Arends et al. 2026, Nature 654:437, Supplementary Table 17 (bcftools mpileup and call; QUAL >= 30)"),
             ("gene models from", "Ensembl release 102: " + os.path.basename(GENE_MODELS) + " and " + os.path.basename(CODING_SEQUENCES)),
             ("confident call", "homozygous with at least %d reads" % MIN_DEPTH), ("B6", "C57BL/6J, the reference genome; C57BL/6NJ was sequenced and is kept as a check"), ("splice site", "%d intron bases on each side of an intron" % SPLICE_BASES),
             ("built", made), ("built by", "UMHET3/variant_browser/2_build_database.py")]
    database.executemany("INSERT INTO source VALUES (?, ?)", facts)
    database.commit(); database.close()

    with open(RUN_RECORD, "w", encoding="utf-8") as record:
        record.write("Run record of 2_build_database.py\n")
        for item, value in facts: record.write("%s: %s\n" % (item, value))
        record.write("python: %s on %s\nminutes: %.1f\ndatabase: %s (%.0f MB)\n\n" % (platform.python_version(), platform.platform(), (time.time() - began) / 60, DATABASE, os.path.getsize(DATABASE) / 1e6))
        for what in sorted(counts): record.write("%-70s %d\n" % (what, counts[what]))
    print(open(RUN_RECORD, encoding="utf-8").read())


if __name__ == "__main__": buildDatabase()                                           # so that later steps (2w) can use the functions above without building
