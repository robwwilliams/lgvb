#
# 2q_correct_bxd_str_units.py - Step 2q of the Locus & Genome Variant Browser (LGVB): database version 5.14, in which each BXD tandem repeat
# has its true unit length, motif and end, and its place on GRCm39
#
# Written by Claude (Fable 5.2) for Rob Williams, 19 December 2026, after Andrea Guarracino measured the 26,161 founder-different repeats in
# the two founder assemblies and found agreement falling with repeat length. That decline was an error in our table, not in the short reads.
#
#   The defect (step 2n, 13 December 2026). Maksimov's VCF has an empty INFO column, so step 2n took each repeat's unit length ("period") as
#   the greatest common divisor of the length differences between its alleles. Where every allele seen differs by two or more units, that is
#   a multiple of the true unit. Example, mm10 chr1:3,162,872: REF G, ALT GTGCTGC (6 bp more); GangSTR gives C57BL/6J 4 copies and DBA/2J 6;
#   so one copy is 3 bp (TGC), and step 2n stored motif TGCTGC, period 6, and an end 12 bp too far. The copy numbers themselves were right.
#
#   The model. Each call of the VCF gives a genotype (which alleles) and REPCN (how many copies of the unit each allele has). Two alleles of
#   one repeat therefore give the unit length without any assumption:
#       unit = (length of allele i - length of allele j) / (copies of allele i - copies of allele j)
#   - Every call with a genotype and a REPCN is used, whatever its filter: the allele's sequence and its REPCN are two views of one GangSTR
#     estimate. In a heterozygous call the shorter allele has the fewer copies.
#   - A repeat is "corrected" only if every pair of its alleles gives the same whole number. unit_basis says how each row was settled:
#       two or more alleles        the unit comes from the rule above (the usual case)
#       one allele: motif's unit   only one allele has copies, so the rule cannot run; the motif as first built was a whole number of copies
#                                  of a shorter unit, and that shorter unit is taken
#       one allele: as built       only one allele has copies, and the motif is not a multiple of a shorter unit; left as it was
#       alleles disagree: as built the pairs of alleles give different or fractional units; left as it was, and counted in the run record
#   - Then, as in step 2n: the motif is the first unit of the longest allele after VCF's anchor base, and the end is the start plus the longer
#     of the reference allele (less its anchor) and C57BL/6J's copies times the unit. Starts are 0-based and ends BED-style: end - start bases.
#   - What follows from a corrected end is redone: each repeat's place on the gene models (step 2o's own function, borrowed), and the link from
#     a founder indel to the repeat it lies in (variant.bxd_str_id, mm10 database; step 2n's rule).
#   - New in 5.14, promised to Andrea: each repeat's place on GRCm39 (grcm39_chromosome, grcm39_start, grcm39_end, grcm39_strand), by step 7's
#     rule: first and last base moved with UCSC's chain file, kept only if both land on one chromosome and strand and the first base maps
#     back. The mm10 columns keep their names and values in both databases; grcm39_lift says why a repeat has no GRCm39 place.
#   - The check that does not depend on the VCF: at the GRCm39 place, is the sequence an unbroken run of the motif? Counted as first built
#     and as corrected, in the run record.
#
# Inputs (not in git): data/local/maksimov_2023/BXD_variants_MM_strs_highQ_calls_reformat.vcf.gz; data/local/founder_db/UMHET3_founder_variants_v5.13_{mm10,mm39}.sqlite;
#                      Ensembl 102 gene models (step 2o); UCSC's chain files and mm39.2bit (step 6)
# Writes (not in git): data/local/founder_db/UMHET3_founder_variants_v5.14_{mm10,mm39}.sqlite
#                      data/local/share/BXD_STRs_Maksimov2023_19Dec2026_v3.zip: the corrected repeats on their own (SQLite, table, README)
# Writes (in git):     bxd_str_units_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 2q_correct_bxd_str_units.py      (about 20 minutes: one pass over 4.2 GB)
#
import collections, datetime, hashlib, importlib.util, os, platform, shutil, sqlite3, subprocess, time, zipfile

CALLS = "data/local/maksimov_2023/BXD_variants_MM_strs_highQ_calls_reformat.vcf.gz"
FROM = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.13_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.13_mm39.sqlite"}
TO = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.14_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.14_mm39.sqlite"}
STEP_2O = "2o_annotate_bxd_strs.py"                             # its annotate() is borrowed, not copied
STEP_6 = "6_lift_to_grcm39.py"                                  # its chain reader and 2bit reader are borrowed, not copied
RECORD = "bxd_str_units_run_info.txt"
STANDALONE = "BXD_STRs_Maksimov2023_19Dec2026_v3"
SHARE = "data/local/share/"
NEW_COLUMNS = [("period_5_13", "INTEGER"), ("unit_basis", "TEXT"), ("grcm39_chromosome", "TEXT"), ("grcm39_start", "INTEGER"),
               ("grcm39_end", "INTEGER"), ("grcm39_strand", "TEXT"), ("grcm39_lift", "TEXT")]


def borrow(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def shortestUnit(motif):                                                               # "TGCTGC" gives 3: the shortest unit the motif is whole copies of
    for length in range(1, len(motif) + 1):
        if len(motif) % length == 0 and motif[:length] * (len(motif) // length) == motif: return length


def rotations(motif):
    return {motif[i:] + motif[:i] for i in range(len(motif))}


def complement(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def cleanRun(piece, motif, period):                                                    # is the sequence an unbroken run of the motif (in any phase)?
    return bool(piece) and len(piece) >= period and piece[:period] in rotations(motif) and piece == (piece[:period] * (len(piece) // period + 1))[:len(piece)]


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""): digest.update(block)
    return digest.hexdigest()


started, clock = datetime.datetime.now(), time.time()
lines = []
def say(text=""):
    print(text, flush=True); lines.append(text)

# ---- Step 1: the repeats as first built (database 5.13)
database = sqlite3.connect("file:" + FROM["mm10"] + "?mode=ro", uri=True)
assert dict(database.execute("SELECT item, value FROM source"))["database version"] == "5.13", FROM["mm10"]
built = {(chromosome, start): (id, end, motif, period, b6, d2) for id, chromosome, start, end, motif, period, b6, d2 in database.execute(
    "SELECT id, chromosome, start, end, motif, period, c57bl6j_copies, dba2j_copies FROM bxd_str")}
annotation_built = {row[0]: row[1:] for row in database.execute("SELECT id, symbol, transcript, region, effect, exon_support, coding_transcripts FROM bxd_str")}
links_built = database.execute("SELECT COUNT(*) FROM variant WHERE bxd_str_id IS NOT NULL").fetchone()[0]
database.close()

# ---- Step 2: one pass over the calls: the unit of each repeat from its alleles' lengths and copies
corrected = {}                                                                         # id -> (chromosome, start, end, motif, period, period as built, unit_basis, C57BL/6J copies, DBA/2J copies)
basis_counts, factor_counts = collections.Counter(), collections.Counter()
reader = subprocess.Popen(["gzip", "-dc", CALLS], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
for line in reader.stdout:
    if line[0] == "#": continue
    head = line.split("\t", 2)
    key = (head[0][3:], int(head[1]))
    if key not in built: continue
    id, end_built, motif_built, period_built, b6, d2 = built[key]
    fields = line.rstrip("\n").split("\t")
    reference = fields[3].upper()
    alleles = [reference] + [allele.upper() for allele in fields[4].split(",") if allele not in (".", "*")]
    keys = fields[8].split(":"); at_genotype, at_copies = keys.index("GT"), keys.index("REPCN")
    copies_of, clash = {}, False                                                       # allele number -> its copies
    for value in fields[9:]:
        parts = value.split(":")
        if len(parts) <= at_copies or "." in parts[at_genotype] or "." in parts[at_copies]: continue
        one, two = (int(number) for number in parts[at_genotype].replace("|", "/").split("/"))
        fewer, more = sorted(int(number) for number in parts[at_copies].split(","))
        if len(alleles[one]) > len(alleles[two]): one, two = two, one                  # the shorter allele has the fewer copies
        for allele, copies in ((one, fewer), (two, more)):
            if copies_of.setdefault(allele, copies) != copies: clash = True
    pairs = [(i, j) for i in copies_of for j in copies_of if i < j]
    units = {(len(alleles[i]) - len(alleles[j])) / (copies_of[i] - copies_of[j]) for i, j in pairs if copies_of[i] != copies_of[j]}
    same_copies = any(copies_of[i] == copies_of[j] and len(alleles[i]) != len(alleles[j]) for i, j in pairs)
    unit = next(iter(units)) if len(units) == 1 else None
    if len(copies_of) < 2:
        period = shortestUnit(motif_built)
        basis = "one allele: motif's unit" if period < period_built else "one allele: as built"
    elif clash or same_copies or unit is None or unit <= 0 or unit != int(unit):
        period, basis = period_built, "alleles disagree: as built"
    else:
        period, basis = int(unit), "two or more alleles"
    longest = max(alleles, key=len)
    motif = longest[1:1 + period] if period != period_built else motif_built
    end = key[1] + max(len(reference) - 1, period * (b6 or 0))
    corrected[id] = (key[0], key[1], end, motif, period, period_built, basis, b6, d2)
    basis_counts[basis] += 1
    if period != period_built: factor_counts[round(period_built / period, 2)] += 1
reader.wait()
assert reader.returncode == 0, "gzip failed"
assert len(corrected) == len(built), "repeats of the database not found in the calls: %d" % (len(built) - len(corrected))
say("Step 2q of the LGVB: the true unit of each BXD tandem repeat, database 5.14. %s, Python %s" % (started.strftime("%d %B %Y %H:%M"), platform.python_version()))
say("calls: %s" % CALLS)
say()
say("repeats: %d" % len(corrected))
say("how each repeat's unit was settled (unit_basis):")
for basis, count in sorted(basis_counts.items(), key=lambda item: -item[1]): say("  %-28s %7d" % (basis, count))
changed = [row for row in corrected.values() if row[4] != row[5]]
say("unit length changed: %d repeats (%.1f%%); of them the founders differ at %d" % (len(changed), 100.0 * len(changed) / len(corrected), sum(1 for row in changed if row[7] is not None and row[8] is not None and row[7] != row[8])))
say("  the period as first built was this many times the true unit:")
for factor, count in sorted(factor_counts.items()): say("  %6s times  %7d" % (("%g" % factor), count))
say("  end moved: %d repeats; bases removed from their tracts: %d" % (sum(1 for id, row in corrected.items() if row[2] != built[(row[0], row[1])][1]),
    sum(built[(row[0], row[1])][1] - row[2] for row in corrected.values())))
say("motif a whole number of copies of a shorter unit: %d as first built, %d now" % (
    sum(1 for _, _, motif, period, _, _ in built.values() if shortestUnit(motif) < period), sum(1 for row in corrected.values() if shortestUnit(row[3]) < row[4])))

# ---- Step 3: the gene models again (step 2o's function), with the corrected ends and units
annotate = borrow(STEP_2O, "step_2o").annotate
updates, _ = annotate([(id, row[0], row[1], row[2], row[4], row[7], row[8]) for id, row in sorted(corrected.items())])
annotation = {update[-1]: tuple(update[:-1]) for update in updates}
say()
say("gene models (step 2o's rule) with the corrected ends: region changed at %d repeats, effect at %d, gene or transcript at %d" % (
    sum(1 for id in annotation if annotation[id][2] != annotation_built[id][2]), sum(1 for id in annotation if annotation[id][3] != annotation_built[id][3]),
    sum(1 for id in annotation if annotation[id][:2] != annotation_built[id][:2])))

# ---- Step 4: each repeat on GRCm39 (step 7's rule), and whether the sequence there is a clean run of the motif, as built and as corrected
lift = borrow(STEP_6, "step_6")
forward, backward = lift.readChains(lift.FORWARD_CHAIN), lift.readChains(lift.BACKWARD_CHAIN)
index = lift.readTwoBitIndex(lift.GENOME)
sequence_of = {}
def place(chromosome, start, end):                                                     # ((chromosome, 0-based start, end, strand), "lifted") or (None, why not)
    if end <= start: return None, "no tract: C57BL/6J not called"
    placed, reason = lift.liftInterval(forward, chromosome, start + 1, end)
    if placed is None: return None, "not lifted: " + reason
    back = lift.liftPoint(backward, placed[0], placed[1] if placed[3] == "+" else placed[2])
    if back is None or (back[0], back[1]) != (chromosome, start + 1): return None, "not lifted: does not map back to its mm10 place"
    return (placed[0], placed[1] - 1, placed[2], placed[3]), "lifted"
def sequenceAt(placed):
    chromosome, start, end, strand = placed
    if chromosome not in sequence_of: sequence_of[chromosome] = lift.chromosomeSequence(lift.GENOME, index["chr" + chromosome]).decode("ascii").upper()
    piece = sequence_of[chromosome][start:end]
    return complement(piece) if strand == "-" else piece
grcm39, lift_counts, clean = {}, collections.Counter(), collections.Counter()
for id, (chromosome, start, end, motif, period, period_built, basis, b6, d2) in corrected.items():
    placed, note = place(chromosome, start, end)
    grcm39[id] = (placed or (None, None, None, None)) + (note,)
    lift_counts[note] += 1
    if placed:
        group = "unit corrected" if period != period_built else "unit unchanged"
        clean[(group, "repeats lifted")] += 1
        clean[(group, "clean run of the motif, corrected")] += cleanRun(sequenceAt(placed), motif, period)
        end_built, motif_built = built[(chromosome, start)][1], built[(chromosome, start)][2]
        placed_built, _ = place(chromosome, start, end_built)
        if placed_built: clean[(group, "clean run of the motif, as first built")] += cleanRun(sequenceAt(placed_built), motif_built, period_built)
say()
say("on GRCm39 (grcm39_lift):")
for note, count in sorted(lift_counts.items(), key=lambda item: -item[1]): say("  %-60s %7d" % (note, count))
say("the check from the genome sequence: is the GRCm39 sequence at the repeat an unbroken run of its motif?")
for group in ("unit corrected", "unit unchanged"):
    n = clean[(group, "repeats lifted")]
    say("  %-15s %6d repeats lifted: clean run as first built %6d (%.1f%%), as corrected %6d (%.1f%%)" % (group, n,
        clean[(group, "clean run of the motif, as first built")], 100.0 * clean[(group, "clean run of the motif, as first built")] / max(1, n),
        clean[(group, "clean run of the motif, corrected")], 100.0 * clean[(group, "clean run of the motif, corrected")] / max(1, n)))

# ---- Step 5: the databases, version 5.14
say()
for assembly in ("mm10", "mm39"):
    shutil.copyfile(FROM[assembly], TO[assembly])
    database = sqlite3.connect(TO[assembly])
    assert dict(database.execute("SELECT item, value FROM source"))["database version"] == "5.13", FROM[assembly]
    for column, kind in NEW_COLUMNS: database.execute("ALTER TABLE bxd_str ADD COLUMN %s %s" % (column, kind))
    database.executemany("UPDATE bxd_str SET end = ?, motif = ?, period = ?, period_5_13 = ?, unit_basis = ?, grcm39_chromosome = ?, grcm39_start = ?, grcm39_end = ?, "
                         "grcm39_strand = ?, grcm39_lift = ?, symbol = ?, transcript = ?, region = ?, effect = ?, exon_support = ?, coding_transcripts = ? WHERE id = ?",
                         [(row[2], row[3], row[4], row[5], row[6]) + grcm39[id] + annotation[id] + (id,) for id, row in corrected.items()])
    if assembly == "mm10":                                                             # the founder indels that lie in a BXD repeat: step 2n's rule, with the corrected ends
        database.execute("UPDATE variant SET bxd_str_id = NULL WHERE bxd_str_id IS NOT NULL")
        linked = 0
        for chromosome in sorted({row[0] for row in corrected.values()}):
            spans = database.execute("SELECT id, start, end FROM bxd_str WHERE chromosome = ? ORDER BY start", (chromosome,)).fetchall()
            link = []
            for variant, position in database.execute("SELECT id, position FROM variant WHERE chromosome = ? AND kind = 'indel'", (chromosome,)):
                low, high = 0, len(spans)                                              # the last repeat starting at or before the indel's first base
                while low < high:
                    middle = (low + high) // 2
                    if spans[middle][1] <= position + 1: low = middle + 1
                    else: high = middle
                if low and spans[low - 1][2] >= position: link.append((spans[low - 1][0], variant))
            database.executemany("UPDATE variant SET bxd_str_id = ? WHERE id = ?", link); linked += len(link)
        say("founder indels (mm10) inside a BXD repeat: %d as first built, %d with the corrected ends" % (links_built, linked))
    database.execute("UPDATE source SET value = '5.14' WHERE item = 'database version'")
    database.execute("UPDATE source SET value = ? WHERE item = 'database name'", ("v5.14_" + assembly,))
    database.execute("INSERT OR REPLACE INTO source (item, value) VALUES (?, ?)", ("BXD STR units (step 2q)",
        "bxd_str.period, motif and end corrected at %d of %d repeats: step 2n had taken the unit as the greatest common divisor of the alleles' length differences, which is a "
        "multiple of the true unit where all alleles differ by two or more units. The unit is now (difference in allele length) / (difference in GangSTR copies). The copy "
        "numbers were always right. period_5_13 keeps the old value; unit_basis says how each row was settled. New: grcm39_chromosome, grcm39_start (0-based), grcm39_end, "
        "grcm39_strand, grcm39_lift; chromosome, start and end stay mm10 in both databases. Found with Andrea Guarracino's assembly lengths; built %s" % (
            len(changed), len(corrected), started.strftime("%d %B %Y"))))
    database.commit(); database.execute("VACUUM"); database.close()

# ---- Step 6: the corrected repeats on their own, version 3 of the package for the BXD pangenome
folder = os.path.join(SHARE, STANDALONE); os.makedirs(folder, exist_ok=True)
small = os.path.join(folder, STANDALONE + ".sqlite")
if os.path.exists(small): os.remove(small)
source = sqlite3.connect("file:" + TO["mm10"] + "?mode=ro", uri=True)
kept = ["id", "chromosome", "start", "end", "motif", "period", "reference_copies", "eva_ss", "c57bl6j_copies", "dba2j_copies", "called", "lengths", "bxd_specific",
        "period_5_13", "unit_basis", "grcm39_chromosome", "grcm39_start", "grcm39_end", "grcm39_strand", "grcm39_lift", "calls"]
rows = source.execute("SELECT %s FROM bxd_str ORDER BY id" % ", ".join(kept)).fetchall()
samples = source.execute("SELECT position, sample, strain, note FROM bxd_str_sample ORDER BY position").fetchall()
source.close()
facts = [("title", "STR genotypes of the BXD family at the repeats that vary (Maksimov et al. 2023)"),
         ("version", "3, " + started.strftime("%d %B %Y") + "; v3 corrects the unit length, motif and end at %d repeats and adds GRCm39 positions" % len(changed)),
         ("paper", "Maksimov MO, Wu C, Ashbrook DG, ... Williams RW, Palmer AA, Gymrek M (2023) Genome Research 33:689-702, doi:10.1101/gr.277576.122 (CC BY 4.0)"),
         ("data", "EVA PRJEB61080: BXD_variants_MM_strs_highQ_calls_reformat.vcf.gz and its .accessioned.vcf.gz"),
         ("assembly", "mm10 (GRCm38) in chromosome, start and end; GRCm39 in the grcm39 columns. Starts are 0-based and ends BED-style: end - start bases"),
         ("caller", "GangSTR 2.4, filtered by dumpSTR (call depth 20 to 1,000, call quality 0.9 or more, at least 2 supporting reads)"),
         ("calls", "per sample, in the order of bxd_str_sample: copy number (12), or two (12/14) when heterozygous, or . when not called or filtered"),
         ("unit", "period = (difference in allele length) / (difference in GangSTR copies), from the calls themselves; unit_basis says how each row was settled; "
                  "period_5_13 is the value of versions 1 and 2, which was a multiple of the true unit at %d repeats" % len(changed)),
         ("warning", "the sample labeled BXD77 is BXD75 by genotype, and the one labeled BXD68 is BXD34 (note of 10 December 2026)"),
         ("built by", "2q_correct_bxd_str_units.py (after 2n), Claude (Fable 5.2) for Rob Williams")]
database = sqlite3.connect(small)
database.execute("CREATE TABLE source (item TEXT PRIMARY KEY, value TEXT)")
database.executemany("INSERT INTO source VALUES (?,?)", facts)
database.execute("CREATE TABLE bxd_str (id INTEGER PRIMARY KEY, chromosome TEXT, start INTEGER, end INTEGER, motif TEXT, period INTEGER, reference_copies REAL, eva_ss TEXT, "
                 "c57bl6j_copies INTEGER, dba2j_copies INTEGER, called INTEGER, lengths INTEGER, bxd_specific INTEGER, period_5_13 INTEGER, unit_basis TEXT, "
                 "grcm39_chromosome TEXT, grcm39_start INTEGER, grcm39_end INTEGER, grcm39_strand TEXT, grcm39_lift TEXT, calls TEXT)")
database.executemany("INSERT INTO bxd_str VALUES (%s)" % ",".join("?" * len(kept)), rows)
database.execute("CREATE INDEX bxd_str_place ON bxd_str (chromosome, start)")
database.execute("CREATE TABLE bxd_str_sample (position INTEGER PRIMARY KEY, sample TEXT, strain TEXT, note TEXT)")
database.executemany("INSERT INTO bxd_str_sample VALUES (?,?,?,?)", samples)
database.commit(); database.execute("VACUUM"); database.close()
table = os.path.join(folder, STANDALONE + ".tsv")
with open(table, "w", encoding="utf-8") as out:
    for key, value in facts: out.write("#%s\t%s\n" % (key.replace(" ", "_").capitalize(), value))
    out.write("#Columns\tchromosome, start, end (mm10), motif, period (bp), reference copies, EVA ss ID, the founders' (C57BL/6J, DBA/2J) copies, samples called, "
              "different homozygous lengths, BXD strains with a BXD-specific allele (a homozygous length neither founder carries), the period of versions 1 and 2, how the "
              "unit was settled, the place on GRCm39 (chromosome, 0-based start, end, strand, and whether it lifted), then one column per sample (its strain name)\n")
    out.write("\t".join(kept[1:-1] + [strain for _, _, strain, _ in samples]) + "\n")
    for row in rows: out.write("\t".join("" if value is None else str(value) for value in row[1:-1]) + "\t" + row[-1].replace(",", "\t") + "\n")
with open(os.path.join(folder, "README.txt"), "w", encoding="utf-8") as out:
    out.write(
        "BXD STRs of Maksimov et al. 2023, version 3 (" + started.strftime("%d %B %Y") + ")\n\n"
        "The short tandem repeats (STRs, units of 2 to 6 bp) and VNTRs (7 bp or more) that vary among C57BL/6J, DBA/2J and 152 BXD samples, with each sample's\n"
        "copy number: %d repeats. They are BXD-specific variation, for the BXD pangenome graph and other uses.\n\n" % len(rows) +
        "CORRECTION IN VERSION 3. In versions 1 and 2 the unit length (period), the motif and the end were wrong at %d repeats (%.1f%%): the period was a\n"
        "multiple, 2 to %g times, of the true unit, the motif was that many units run together, and the end was too far by the same factor. The copy numbers\n"
        "were right. The cause was ours: the unit had been inferred from the length differences between alleles. It is now taken from the calls themselves,\n"
        "(difference in allele length) / (difference in GangSTR copies). period_5_13 keeps the old value, so the corrected rows are those where it differs\n"
        "from period. Andrea Guarracino's measurement of these repeats in the two founder assemblies is what exposed the error.\n\n" % (
            len(changed), 100.0 * len(changed) / len(rows), max(factor_counts)) +
        STANDALONE + ".sqlite: table bxd_str (one row per repeat; calls in the order of bxd_str_sample), bxd_str_sample, and source.\n" +
        STANDALONE + ".tsv: the same, one row per repeat and one column per sample, with #Key lines of metadata at the top.\n\n"
        "Positions: chromosome, start and end are mm10; the grcm39 columns give the same repeat on GRCm39 (%d of them lifted). Starts are 0-based and ends\n"
        "BED-style, so a repeat is end - start bases long in C57BL/6J. A call is a copy number, two copy numbers when heterozygous, or . when missing.\n"
        "bxd_specific counts BXD strains with a BXD-specific allele, a homozygous length that neither founder (C57BL/6J, DBA/2J) carries: candidate new\n"
        "mutations, a simpler flag than the paper's haplotype-aware count.\n"
        "Warning: the sample labeled BXD77 is BXD75 by genotype, and the one labeled BXD68 is BXD34.\n\n"
        "Source: Maksimov et al. 2023, Genome Research 33:689 (CC BY 4.0); EVA PRJEB61080. Built by 2n_add_bxd_strs.py and\n"
        "2q_correct_bxd_str_units.py.\n" % lift_counts["lifted"])
archive = os.path.join(SHARE, STANDALONE + ".zip")
with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as package:
    for name in (STANDALONE + ".sqlite", STANDALONE + ".tsv", "README.txt"): package.write(os.path.join(folder, name), STANDALONE + "/" + name)
with zipfile.ZipFile(archive) as package: assert package.testzip() is None

# ---- Step 7: the run record
say()
for assembly in ("mm10", "mm39"): say("sha256 %s  %s" % (sha256(TO[assembly]), os.path.basename(TO[assembly])))
say("sha256 %s  %s" % (sha256(archive), os.path.basename(archive)))
say()
say("minutes: %.1f" % ((time.time() - clock) / 60))
open(RECORD, "w", encoding="utf-8").write("\n".join(lines) + "\n")
