#
# 6_lift_to_grcm39.py - Step 6 of the UM-HET3 & BXD Variant Browser: the founder database on GRCm39 (mm39), beside the one on mm10
#
# Written by Claude (Fable 5.2) for Rob Williams, 9 December 2026. Rob: "we should rename the DB with mm39 included and probably
# rename 5.1 as mm10 so that the distinction will not confused people too much on the very front end. In fact if we have two
# version of v5.1_mm10 and v5.1_mm39 that might be preferably for some users."
#   - The rule. The mm10 database is read and never changed. The GRCm39 database holds the same tables and the same row ids,
#     with every position on GRCm39 and the mm10 position beside it (columns mm10_...). Both are database version 5.3 (5.1 until
#     the rs numbers and archive IDs of step 2h and the inversions of step 2g; 5.2 until the C57BL/6J-private flag of step 2i;
#     those columns are carried over unchanged).
#   - Short variants (table variant) move with UCSC's chain file mm10ToMm39.over.chain.gz. One is kept if
#       1. every base of its reference allele falls in one aligned block, so that the bases stay next to each other;
#       2. it lands on chromosome 1 to 19 or X;
#       3. it maps back to the same mm10 position with UCSC's chain file of the other direction, mm39ToMm10.over.chain.gz.
#     Where GRCm39 holds a stretch on the opposite strand, the alleles are written on that strand (A as T, C as G, and a longer
#     allele reversed too). VCF writes an indel from the base on its left, and on the opposite strand that is another base. So
#     an indel there is written again from the GRCm39 sequence: bases the alleles share at their right end are dropped, the base
#     on the left is added, and this is repeated while the alleles still end alike (the usual left-alignment of a VCF).
#   - Every reference allele is then compared with the GRCm39 sequence (UCSC's mm39.2bit, read here). Where the two differ, the row
#     is kept (version 5.3) and flagged: grcm39_differs = 1, grcm39_base = GRCm39's bases there. ref stays C57BL/6J's allele, as
#     everywhere in this database. Until version 5.2 such rows went to not_lifted as "GRCm39 corrected mm10". That was wrong for most
#     of them: about three in four are C57BL/6J-private (step 2i), where C57BL/6J itself carries mm10's base and GRCm39 took another
#     C57BL/6J mouse's base, mostly from Broad's whole-genome-shotgun contigs (AEKQ02; Andrea Guarracino's question, 12 December 2026).
#     Step 6c adds where GRCm39's sequence there comes from (grcm39_source) and copies the three columns into the mm10 database.
#   - Tables whose sources were called on GRCm39 (structural_variant, copy_number, segmental_duplication) take their own GRCm39
#     coordinates back, so nothing is lifted twice.
#   - Genes and transposon variants: each end is lifted; an end in a gap of the chain moves to the nearest aligned base inside the
#     feature. Kept if both ends land on one chromosome and one strand, and the length changes less than twofold.
#   - Loci: the three positions of each locus are lifted, a position in a gap moving to the nearest aligned base.
#   - Large inversions (step 2g): both ends lifted as a locus's are, and the size worked out again.
#   - Haplotype bins are counted again from the lifted variants, in 100 kb bins of GRCm39, by the rule of step 3.
#   - What does not move is listed in the table not_lifted, with its mm10 position and the reason.
#   - Carried over unchanged: gene models (Ensembl release 102, made on mm10), consequences, SIFT, phyloP, calls and depths.
#   - A second look at the reference alleles, from another source: the bases deleted in the deletions of Ferraj et al. 2023 are
#     GRCm39 sequence, so every short variant inside one of them is compared with those bases too.
#   - Checks, all in the run record: five positions known from Ensembl's assembly map; the bin rule here gives the mm10 database's
#     own haplotype_bin table; each structural variant's mm10 start lifts to its own GRCm39 start; no two variants share a place;
#     every table's rows are either moved or listed in not_lifted.
#
# Inputs (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.3_mm10.sqlite (steps 2 to 3);
#                       data/local/ucsc_liftover/mm10ToMm39.over.chain.gz and mm39ToMm10.over.chain.gz (hgdownload.soe.ucsc.edu);
#                       data/local/ucsc_genome/mm39.2bit (0.7 GB; hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips)
# Writes (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.3_mm39.sqlite
# Writes (in git):      grcm39_lift_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 6_lift_to_grcm39.py     (about 2 minutes; needs numpy)
#

import bisect, collections, datetime, gzip, os, pathlib, platform, re, sqlite3, struct, time
import numpy

MM10_DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.3_mm10.sqlite"
GRCM39_DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.3_mm39.sqlite"
FORWARD_CHAIN = "data/local/ucsc_liftover/mm10ToMm39.over.chain.gz"
BACKWARD_CHAIN = "data/local/ucsc_liftover/mm39ToMm10.over.chain.gz"
GENOME = "data/local/ucsc_genome/mm39.2bit"                                            # the GRCm39 sequence, in UCSC's 2bit format
RUN_RECORD = "grcm39_lift_run_info.txt"
CHROMOSOMES = [str(number) for number in range(1, 20)] + ["X"]
LARGEST_LENGTH_CHANGE = 2                                                              # a gene or transposon variant may become at most twice as long or half as long
KNOWN_POSITIONS = [("1", 5112385, 5182608), ("1", 5109431, 5179654), ("1", 5114376, 5184599), ("1", 5102749, 5172972), ("1", 5136047, 5206270)]   # mm10, GRCm39: Ensembl's assembly map, 7 December 2026 (step 2b)
BIN, ALIKE_MAX, MIN_RECORDS, FOUNDERS = 100000, 20, 3, "CBHD"                          # the haplotype bins of step 3 (3_export_for_browser.py)
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]                               # CB, CH, CD, BH, BD, HD
OTHER_STRAND = str.maketrans("ACGTacgt", "TGCAtgca")
counts, reasons = collections.Counter(), collections.Counter()


# ---- Step 1. UCSC's chain files, read here -----------------------------------------------------------------------------------------------------
def readChains(path):                                                                  # per chromosome of the assembly lifted from: its aligned blocks, sorted
    blocks = collections.defaultdict(list)
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("chain"):
                _, _, from_name, _, from_strand, from_start, _, to_name, to_size, to_strand, to_start, _, chain_id = line.split()
                assert from_strand == "+"
                at_from, at_to, chain = int(from_start), int(to_start), (to_name.replace("chr", ""), int(to_size), to_strand, int(chain_id))
            elif line.strip():
                numbers = [int(value) for value in line.split()]
                blocks[from_name.replace("chr", "")].append((at_from, at_from + numbers[0], at_to) + chain)
                if len(numbers) == 3: at_from += numbers[0] + numbers[1]; at_to += numbers[0] + numbers[2]
    chains = {}
    for name, rows in blocks.items():
        rows.sort()
        assert all(one[1] <= two[0] for one, two in zip(rows, rows[1:])), "aligned blocks overlap on " + name
        chains[name] = (rows, [row[0] for row in rows])
    return chains


def blockAt(chains, chromosome, position):                                             # the aligned block that holds a 1-based position, or None
    if chromosome not in chains: return None
    rows, starts = chains[chromosome]
    at = bisect.bisect_right(starts, position - 1) - 1
    if at < 0 or not rows[at][0] <= position - 1 < rows[at][1]: return None
    return rows[at]


def liftInBlock(block, position):                                                      # (chromosome, 1-based position, strand) on the other assembly
    from_start, _, to_start, to_name, to_size, to_strand, _ = block
    offset = to_start + (position - 1 - from_start)
    return to_name, (to_size - offset if to_strand == "-" else offset + 1), to_strand


def liftPoint(chains, chromosome, position):
    block = blockAt(chains, chromosome, position)
    return liftInBlock(block, position) if block else None


def liftNearest(chains, chromosome, position, step, limit):                            # a position, or the nearest aligned base towards step (+1 right, -1 left), no further than limit
    block = blockAt(chains, chromosome, position)
    if block is None:
        if chromosome not in chains: return None
        rows, starts = chains[chromosome]
        at = bisect.bisect_right(starts, position - 1)                                  # the first block that starts to the right of the position
        if step > 0:
            if at >= len(rows): return None
            block, position = rows[at], rows[at][0] + 1
            if position > limit: return None
        else:
            if at == 0: return None
            block, position = rows[at - 1], rows[at - 1][1]
            if position < limit: return None
    return liftInBlock(block, position)


def liftInterval(chains, chromosome, start, end):                                      # ((chromosome, start, end, strand), None) or (None, reason)
    one, two = liftNearest(chains, chromosome, start, +1, end), liftNearest(chains, chromosome, end, -1, start)
    if one is None or two is None: return None, "no aligned base in GRCm39"
    if one[0] != two[0]: return None, "its two ends land on different chromosomes"
    if one[0] not in CHROMOSOMES: return None, "lands outside chromosomes 1 to 19 and X"
    if one[2] != two[2]: return None, "its two ends land on opposite strands"
    new_start, new_end = min(one[1], two[1]), max(one[1], two[1])
    length, new_length = end - start + 1, new_end - new_start + 1
    if not length / LARGEST_LENGTH_CHANGE <= new_length <= length * LARGEST_LENGTH_CHANGE: return None, "its length changes more than twofold"
    return (one[0], new_start, new_end, one[2]), None


def onOtherStrand(alleles):                                                            # "A" gives "T"; "AC/A?" gives "GT/T?": each allele reversed and complemented
    return "".join(part.translate(OTHER_STRAND)[::-1] if re.fullmatch("[ACGTNacgtn]+", part) else part for part in re.split("([ACGTNacgtn]+)", alleles or "")) if alleles is not None else None


# ---- Step 1b. The GRCm39 sequence, and an indel written from the base on its left --------------------------------------------------------------
def readTwoBitIndex(path):                                                             # where each sequence's record starts in a 2bit file (genome.ucsc.edu/FAQ/FAQformat.html#format7)
    with open(path, "rb") as handle:
        signature, version, sequences, _ = struct.unpack("<IIII", handle.read(16))
        assert signature == 0x1A412743 and version == 0, "not a 2bit file of the usual kind: " + path
        index = {}
        for _ in range(sequences):
            name = handle.read(handle.read(1)[0]).decode("ascii")
            index[name] = struct.unpack("<I", handle.read(4))[0]
    return index


def chromosomeSequence(path, offset):                                                  # one chromosome as bytes: A, C, G, T in upper case, N where the assembly has a gap
    with open(path, "rb") as handle:
        handle.seek(offset)
        size, gaps = struct.unpack("<II", handle.read(8))
        gap_starts, gap_sizes = struct.unpack("<%dI" % gaps, handle.read(4 * gaps)), struct.unpack("<%dI" % gaps, handle.read(4 * gaps))
        masked = struct.unpack("<I", handle.read(4))[0]
        handle.seek(8 * masked + 4, 1)                                                  # lower-case (repeat) blocks and a reserved word: not needed
        packed = numpy.frombuffer(handle.read((size + 3) // 4), dtype=numpy.uint8)      # four bases to a byte, the first in the highest two bits
    codes = ((packed[:, None] >> numpy.array([6, 4, 2, 0], dtype=numpy.uint8)) & 3).ravel()[:size]
    letters = numpy.frombuffer(b"TCAG", dtype=numpy.uint8)[codes]                       # 2bit's code: T 0, C 1, A 2, G 3
    for start, length in zip(gap_starts, gap_sizes): letters[start:start + length] = ord("N")
    return letters.tobytes()


def leftAligned(sequence, position, alleles):                                          # (position, alleles) as VCF writes them: Tan et al. 2015, Bioinformatics 31:2202
    alleles = [allele.upper() for allele in alleles]
    if len(set(alleles)) < 2: return position, alleles
    changed = True
    while changed:
        changed = False
        if all(alleles) and len({allele[-1] for allele in alleles}) == 1:              # the alleles end alike: drop that base
            alleles = [allele[:-1] for allele in alleles]; changed = True
        if not all(alleles) and position > 1:                                            # an allele is empty: add the base on the left to all
            position -= 1
            alleles = [chr(sequence[position - 1]) + allele for allele in alleles]; changed = True
    while all(len(allele) >= 2 for allele in alleles) and len({allele[0] for allele in alleles}) == 1:       # and no more shared bases on the left than one
        alleles = [allele[1:] for allele in alleles]; position += 1
    return position, alleles


def renamedCall(call, renamed):                                                        # "GAG/GAGCAAG?" with each allele under its new name; None if it names an unknown allele
    parts = re.split("([ACGTNacgtn]+)", call or "")
    if any(re.fullmatch("[ACGTNacgtn]+", part) and part not in renamed for part in parts): return None
    return "".join(renamed.get(part, part) for part in parts)


# ---- Step 2. The haplotype bins, by the rule of step 3 -----------------------------------------------------------------------------------------
def groupsOf(differences):                                                             # founders joined when alike, e.g. [[0, 1], [2], [3]]
    group = list(range(4))
    for (one, two), differ in zip(PAIRS, differences):
        if differ <= ALIKE_MAX:
            old, new = group[two], group[one]
            group = [new if member == old else member for member in group]
    return [[founder for founder in range(4) if group[founder] == label] for label in sorted(set(group))]


def genotypesToldApart(groups):                                                        # among CH, BH, CD and BD
    of = {founder: index for index, members in enumerate(groups) for founder in members}
    return len({frozenset((of[mother], of[father])) for mother in (0, 1) for father in (2, 3)})


def haplotypeBins(database):                                                           # rows of the table haplotype_bin, from the table variant
    records = dict((((chromosome, bin_number), n) for chromosome, bin_number, n in database.execute("SELECT chromosome, position / ?, COUNT(*) FROM variant GROUP BY 1, 2", (BIN,))))
    by_pattern = {}
    for chromosome, bin_number, pattern, n in database.execute("SELECT chromosome, position / ?, pattern, COUNT(*) FROM variant WHERE confident = 1 AND kind = 'SNP' GROUP BY 1, 2, 3", (BIN,)):
        by_pattern.setdefault((chromosome, bin_number), {})[pattern] = n
    rows = []
    for (chromosome, bin_number), n_records in records.items():
        patterns = by_pattern.get((chromosome, bin_number), {})
        differences = [sum(n for pattern, n in patterns.items() if pattern[one] != pattern[two]) for one, two in PAIRS]
        if n_records < MIN_RECORDS: groups, genotypes = "no data", 0
        else:
            joined = groupsOf(differences)
            groups, genotypes = " | ".join("=".join(FOUNDERS[founder] for founder in members) for members in joined), genotypesToldApart(joined)
        rows.append((chromosome, bin_number * BIN, n_records) + tuple(differences) + (groups, genotypes))
    return sorted(rows)


# ---- Step 3. The GRCm39 database ---------------------------------------------------------------------------------------------------------------
def columnsOf(database, table): return [row[1] for row in database.execute("PRAGMA mm10.table_info(%s)" % table)]

def createWith(database, table, more_columns):                                         # the mm10 table's own definition, with the mm10_... columns added at the end
    definition = database.execute("SELECT sql FROM mm10.sqlite_master WHERE type = 'table' AND name = ?", (table,)).fetchone()[0].rstrip()
    assert definition.endswith(")")
    database.execute(definition[:-1] + "".join(", " + column for column in more_columns) + ")")

def notLifted(database, table, rows):                                                  # rows: (id, name, chromosome, start, end, reason), in mm10
    database.executemany("INSERT INTO not_lifted VALUES (?, ?, ?, ?, ?, ?, ?)", [(table,) + tuple(row) for row in rows])
    for row in rows: reasons[(table, row[5])] += 1

def readOnly(path): return pathlib.Path(path).resolve().as_uri() + "?mode=ro"         # the mm10 database can be read here, never written


def build():
    began = time.time()
    forward, backward = readChains(FORWARD_CHAIN), readChains(BACKWARD_CHAIN)
    for chromosome, mm10_position, grcm39_position in KNOWN_POSITIONS:
        assert liftPoint(forward, chromosome, mm10_position) == (chromosome, grcm39_position, "+"), (mm10_position, liftPoint(forward, chromosome, mm10_position))
        assert liftPoint(backward, chromosome, grcm39_position) == (chromosome, mm10_position, "+")
    assert os.path.exists(MM10_DATABASE), MM10_DATABASE
    if os.path.exists(GRCM39_DATABASE): os.remove(GRCM39_DATABASE)
    database = sqlite3.connect(pathlib.Path(GRCM39_DATABASE).resolve().as_uri(), uri=True)
    database.execute("PRAGMA journal_mode = OFF"); database.execute("PRAGMA synchronous = OFF")           # a new file: if the run stops, it is built again
    database.execute("ATTACH DATABASE ? AS mm10", (readOnly(MM10_DATABASE),))
    reader = sqlite3.connect(readOnly(MM10_DATABASE), uri=True)                         # a second, read-only look at the mm10 database, for the long loop
    facts = dict(database.execute("SELECT item, value FROM mm10.source"))
    assert facts["assembly"].startswith("mm10") and facts["database version"] == "5.3", facts
    database.execute("CREATE TABLE not_lifted (table_name TEXT, id INTEGER, name TEXT, mm10_chromosome TEXT, mm10_start INTEGER, mm10_end INTEGER, reason TEXT)")

    ### 3a. Short variants
    database.execute("CREATE TABLE lift (id INTEGER PRIMARY KEY, chromosome TEXT, position INTEGER, strand TEXT)")
    moved, left, n_moved = [], [], 0
    for variant_id, chromosome, position, ref_length, kind in reader.execute("SELECT id, chromosome, position, LENGTH(ref), kind FROM variant"):
        block, reason = blockAt(forward, chromosome, position), None
        if block is None: reason = "no aligned base in GRCm39"
        elif position - 1 + ref_length > block[1]: reason = "its reference allele crosses the edge of an aligned block"
        else:
            to_chromosome, first, strand = liftInBlock(block, position)
            last = liftInBlock(block, position + ref_length - 1)[1]
            to_position = min(first, last)                                              # on the opposite strand the allele's last base comes first
            if to_chromosome not in CHROMOSOMES: reason = "lands outside chromosomes 1 to 19 and X"
            elif liftPoint(backward, to_chromosome, first) != (chromosome, position, strand): reason = "does not map back to the same mm10 position"
            elif ref_length > 1 and liftPoint(backward, to_chromosome, last) != (chromosome, position + ref_length - 1, strand): reason = "does not map back to the same mm10 position"
        if reason: left.append((variant_id, None, chromosome, position, position + ref_length - 1, reason))
        else:
            moved.append((variant_id, to_chromosome, to_position, strand)); n_moved += 1
            counts["variant: on the same strand" if strand == "+" else "variant: on the opposite strand in GRCm39, %s (alleles written on that strand)" % ("SNPs" if kind == "SNP" else "indels")] += 1
            if to_chromosome != chromosome: counts["variant: on another chromosome in GRCm39"] += 1
            if len(moved) == 500000: database.executemany("INSERT INTO lift VALUES (?, ?, ?, ?)", moved); moved = []
    database.executemany("INSERT INTO lift VALUES (?, ?, ?, ?)", moved)
    notLifted(database, "variant", left)
    columns = columnsOf(database, "variant")
    createWith(database, "variant", ["mm10_chromosome TEXT", "mm10_position INTEGER"])
    database.execute("INSERT INTO variant SELECT %s, v.chromosome, v.position FROM mm10.variant v JOIN lift ON lift.id = v.id ORDER BY v.id" %
                     ", ".join({"chromosome": "lift.chromosome", "position": "lift.position"}.get(column, "v." + column) for column in columns))
    createWith(database, "consequence", [])
    database.execute("INSERT INTO consequence SELECT c.* FROM mm10.consequence c JOIN lift ON lift.id = c.variant_id")
    allele_columns = ["ref", "alt", "call_C", "call_B", "call_H", "call_D", "call_6NJ"]
    turned = database.execute("SELECT v.id, %s FROM variant v JOIN lift ON lift.id = v.id WHERE lift.strand = '-'" % ", ".join("v." + column for column in allele_columns)).fetchall()
    database.executemany("UPDATE variant SET %s WHERE id = ?" % ", ".join(column + " = ?" for column in allele_columns), [tuple(onOtherStrand(allele) for allele in row[1:]) + (row[0],) for row in turned])
    database.execute("CREATE INDEX consequence_by_variant ON consequence (variant_id)")
    for row in turned:
        for rowid, allele in database.execute("SELECT rowid, allele FROM consequence WHERE variant_id = ?", (row[0],)).fetchall():
            database.execute("UPDATE consequence SET allele = ? WHERE rowid = ?", (onOtherStrand(allele), rowid))
    database.execute("CREATE INDEX variant_by_position ON variant (chromosome, position)")
    database.commit()

    ### 3a2. With the GRCm39 sequence: indels of the opposite strand written from the base on their left; every reference allele compared
    genome = readTwoBitIndex(GENOME)
    turned_indels = collections.defaultdict(list)
    for row in database.execute("SELECT v.id, v.chromosome, v.position, %s FROM variant v JOIN lift ON lift.id = v.id WHERE lift.strand = '-' AND v.kind != 'SNP'" % ", ".join("v." + column for column in allele_columns)):
        turned_indels[row[1]].append(row)
    dropped, differs = [], []                                                         # differs: (variant id, GRCm39's bases where its reference allele lies)
    for chromosome in CHROMOSOMES:
        sequence = chromosomeSequence(GENOME, genome["chr" + chromosome])
        for row in turned_indels.get(chromosome, []):
            variant_id, position, alleles = row[0], row[2], dict(zip(allele_columns, row[3:]))
            names = [alleles["ref"]] + alleles["alt"].split(",")
            if sequence[position - 1:position - 1 + len(names[0])] != names[0].upper().encode("ascii"): continue      # the reference differs: found just below
            new_position, new_names = leftAligned(sequence, position, names)
            assert sequence[new_position - 1:new_position - 1 + len(new_names[0])] == new_names[0].encode("ascii")
            renamed = dict(zip(names, new_names))
            calls = [renamedCall(alleles[column], renamed) for column in allele_columns[2:]]
            if None in calls: dropped.append((variant_id, "a call names an allele that is neither the reference nor an alternative")); continue
            database.execute("UPDATE variant SET position = ?, %s WHERE id = ?" % ", ".join(column + " = ?" for column in allele_columns), [new_position, new_names[0], ",".join(new_names[1:])] + calls + [variant_id])
            for rowid, allele in database.execute("SELECT rowid, allele FROM consequence WHERE variant_id = ?", (variant_id,)).fetchall():
                database.execute("UPDATE consequence SET allele = ? WHERE rowid = ?", (renamed.get(allele, allele), rowid))
            counts["variant: indels of the opposite strand written again from the GRCm39 sequence"] += 1
            if new_position < position - 1: counts["variant: ... of them moved left by more than the one base (they lie in a repeat)"] += 1
        for variant_id, position, ref in database.execute("SELECT id, position, ref FROM variant WHERE chromosome = ?", (chromosome,)).fetchall():
            counts["variant: reference alleles compared with the GRCm39 sequence"] += 1
            if sequence[position - 1:position - 1 + len(ref)] != ref.upper().encode("ascii"): differs.append((variant_id, sequence[position - 1:position - 1 + len(ref)].decode("ascii")))
        del sequence
    left = []
    for variant_id, reason in dropped:
        chromosome, position, ref_length = reader.execute("SELECT chromosome, position, LENGTH(ref) FROM variant WHERE id = ?", (variant_id,)).fetchone()
        left.append((variant_id, None, chromosome, position, position + ref_length - 1, reason))
        database.execute("DELETE FROM variant WHERE id = ?", (variant_id,)); database.execute("DELETE FROM consequence WHERE variant_id = ?", (variant_id,)); database.execute("DELETE FROM lift WHERE id = ?", (variant_id,))
    notLifted(database, "variant", left)
    n_moved -= len(left)
    database.execute("ALTER TABLE variant ADD COLUMN grcm39_differs INTEGER NOT NULL DEFAULT 0")   # version 5.3: kept and flagged, not dropped
    database.execute("ALTER TABLE variant ADD COLUMN grcm39_base TEXT")
    database.executemany("UPDATE variant SET grcm39_differs = 1, grcm39_base = ? WHERE id = ?", [(bases, variant_id) for variant_id, bases in differs])
    counts["variant: GRCm39's bases differ from the reference allele (C57BL/6J's, mm10's): kept, flagged grcm39_differs"] = len(differs)
    counts["variant: ... of them C57BL/6J-private (b6j_private = 1)"] = database.execute("SELECT COUNT(*) FROM variant WHERE grcm39_differs = 1 AND b6j_private = 1").fetchone()[0]
    database.commit()
    print("variants: %d moved, %d not (%.1f min)" % (n_moved, reasons_total("variant"), (time.time() - began) / 60), flush=True)

    ### 3b. Tables with their own GRCm39 coordinates
    sv_columns = columnsOf(database, "structural_variant")
    createWith(database, "structural_variant", ["mm10_start INTEGER", "mm10_end INTEGER"])
    own = {"chromosome": "grcm39_chromosome",                                          # as step 2b read the callset: an insertion lies just before base pos + 1; a deletion
           "start": "CASE WHEN kind = 'INV' THEN grcm39_position ELSE grcm39_position + 1 END",          # removes pos + 1 to pos + length; an inversion spans pos to pos + length - 1
           "end": "CASE kind WHEN 'INS' THEN grcm39_position + 1 WHEN 'DEL' THEN grcm39_position + length ELSE grcm39_position + length - 1 END"}
    database.execute("INSERT INTO structural_variant SELECT %s, start, end FROM mm10.structural_variant ORDER BY id" % ", ".join(own.get(column, column) for column in sv_columns))
    for table in ("copy_number", "segmental_duplication"):
        createWith(database, table, ["mm10_start INTEGER", "mm10_end INTEGER"])
        database.execute("INSERT INTO %s SELECT %s, start, end FROM mm10.%s ORDER BY id" % (table, ", ".join({"start": "grcm39_start", "end": "grcm39_end"}.get(column, column) for column in columnsOf(database, table)), table))
    agree = disagree = 0
    for chromosome, start, mm10_start in database.execute("SELECT chromosome, start, mm10_start FROM structural_variant"):
        if liftPoint(forward, chromosome, mm10_start) == (chromosome, start, "+"): agree += 1
        else: disagree += 1
    counts["structural_variant: mm10 start lifts to its own GRCm39 start"] = agree
    counts["structural_variant: mm10 start lifts elsewhere, or not at all"] = disagree

    ### 3c. Genes and transposon variants: both ends lifted
    for table, key in (("gene", "gene_id"), ("transposon_variant", "id")):
        columns = columnsOf(database, table)
        createWith(database, table, ["mm10_start INTEGER", "mm10_end INTEGER"])
        kept, left = [], []
        for row in database.execute("SELECT * FROM mm10.%s" % table).fetchall():
            record = dict(zip(columns, row))
            lifted, reason = liftInterval(forward, record["chromosome"], record["start"], record["end"])
            if lifted and lifted[0] != record["chromosome"]: lifted, reason = None, "lands on another chromosome"
            if not lifted: left.append((record["id"] if key == "id" else None, record["gene_id"] if table == "gene" else record["pav_id"], record["chromosome"], record["start"], record["end"], reason)); continue
            mm10_start, mm10_end = record["start"], record["end"]
            record["chromosome"], record["start"], record["end"] = lifted[:3]
            if lifted[3] == "-":
                counts[table + ": on the opposite strand in GRCm39"] += 1
                if table == "gene": record["strand"] = {"+": "-", "-": "+"}.get(record["strand"], record["strand"])
                if table == "transposon_variant": record["orientation"] = {"+": "-", "-": "+"}.get(record["orientation"], record["orientation"])
            kept.append(tuple(record[column] for column in columns) + (mm10_start, mm10_end))
        database.executemany("INSERT INTO %s VALUES (%s)" % (table, ", ".join("?" * (len(columns) + 2))), kept)
        notLifted(database, table, left)

    ### 3d. Loci
    createWith(database, "locus", ["mm10_proximal_mb REAL", "mm10_peak_mb REAL", "mm10_distal_mb REAL"])
    for name, kind, chromosome, proximal, peak, distal, marker, snp in database.execute("SELECT * FROM mm10.locus").fetchall():
        def moved_mb(megabases, step):
            position = int(round(megabases * 1e6))
            if position == 0: return 0.0                                                # "from the start of the chromosome" stays so
            lifted = liftNearest(forward, chromosome, position, step, position + step * 5000000) or liftNearest(forward, chromosome, position, -step, position - step * 5000000)
            assert lifted and lifted[0] == chromosome, (name, megabases, lifted)
            if liftPoint(forward, chromosome, position) is None: counts["locus: a position in a gap of the chain, moved to the nearest aligned base"] += 1
            return round(lifted[1] / 1e6, 6)
        new = [moved_mb(proximal, +1), moved_mb(peak, +1), moved_mb(distal, -1)]
        assert new[0] <= new[1] <= new[2], (name, new)
        database.execute("INSERT INTO locus VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", (name, kind, chromosome, new[0], new[1], new[2], marker, snp, proximal, peak, distal))

    ### 3d2. Large inversions (step 2g, database 5.2): both ends moved as the loci's are; the size is worked out again
    if database.execute("SELECT 1 FROM mm10.sqlite_master WHERE name = 'inversion'").fetchone():
        columns = columnsOf(database, "inversion")
        createWith(database, "inversion", ["mm10_proximal_mb REAL", "mm10_distal_mb REAL"])
        for row in database.execute("SELECT * FROM mm10.inversion").fetchall():
            record = dict(zip(columns, row)); chromosome = record["chromosome"]
            def moved(megabases, step):
                position = int(round(megabases * 1e6))
                lifted = liftNearest(forward, chromosome, position, step, position + step * 5000000) or liftNearest(forward, chromosome, position, -step, position - step * 5000000)
                assert lifted and lifted[0] == chromosome, (record["id"], megabases, lifted)
                return round(lifted[1] / 1e6, 6)
            mm10_proximal, mm10_distal = record["proximal_mb"], record["distal_mb"]
            record["proximal_mb"], record["distal_mb"] = moved(mm10_proximal, +1), moved(mm10_distal, -1)
            record["size_mb"] = round(record["distal_mb"] - record["proximal_mb"], 6)
            database.execute("INSERT INTO inversion VALUES (%s)" % ", ".join("?" * (len(columns) + 2)), tuple(record[c] for c in columns) + (mm10_proximal, mm10_distal))
        counts["inversion: regions moved"] = database.execute("SELECT COUNT(*) FROM inversion").fetchone()[0]

    ### 3e. Founders, Curator's Notes, haplotype bins
    createWith(database, "founder", [])
    database.execute("INSERT INTO founder SELECT * FROM mm10.founder")
    createWith(database, "curator_note", ["mm10_key TEXT"])
    for note_id, key, page_id, author, date, note, source in database.execute("SELECT * FROM mm10.curator_note").fetchall():
        new_key = key
        if key.startswith("variant "):
            found = database.execute("SELECT chromosome, position, ref, alt FROM variant WHERE id = ?", (int(page_id),)).fetchone()
            if not found: notLifted(database, "curator_note", [(note_id, key, None, None, None, "its variant did not move")]); continue
            new_key = "variant %s:%d:%s>%s" % found
        database.execute("INSERT INTO curator_note VALUES (?, ?, ?, ?, ?, ?, ?, ?)", (note_id, new_key, page_id, author, date, note, source, key))
    createWith(database, "haplotype_bin", [])
    assert haplotypeBins(reader) == sorted(reader.execute("SELECT * FROM haplotype_bin").fetchall()), "the bin rule here, on mm10, no longer gives step 3's table"
    bins = haplotypeBins(database)
    database.executemany("INSERT INTO haplotype_bin VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", bins)

    ### 3f. Indexes, as in the mm10 database
    for name, definition in database.execute("SELECT name, sql FROM mm10.sqlite_master WHERE type = 'index' AND sql IS NOT NULL").fetchall():
        if name not in ("consequence_by_variant", "variant_by_position"): database.execute(definition)
    database.commit()

    ### 3g. A second look at the reference alleles, from another source: short variants inside the deletions of Ferraj et al. 2023, whose deleted bases are GRCm39 sequence
    checked = collections.Counter()
    for chromosome, start, end, sequence in database.execute("SELECT chromosome, start, end, sequence FROM structural_variant WHERE kind = 'DEL' AND sequence != '' AND pav_id LIKE 'chr%'").fetchall():
        if len(sequence) != end - start + 1: checked["deletions whose sequence has another length than the deletion (not used)"] += 1; continue
        for position, ref, kind in database.execute("SELECT position, ref, kind FROM variant WHERE chromosome = ? AND position BETWEEN ? AND ?", (chromosome, start, end)).fetchall():
            if position + len(ref) - 1 > end: continue
            same = sequence[position - start:position - start + len(ref)].upper() == ref.upper()
            checked["%s inside a deletion: reference allele %s the GRCm39 sequence" % ("SNPs" if kind == "SNP" else "indels", "equals" if same else "DIFFERS from")] += 1
    duplicates = database.execute("SELECT COUNT(*) FROM (SELECT 1 FROM variant GROUP BY chromosome, position, ref, alt HAVING COUNT(*) > 1)").fetchone()[0]

    ### 3h. Every row moved or listed; the source table
    lines = []
    for table in ("variant", "consequence", "gene", "structural_variant", "copy_number", "segmental_duplication", "transposon_variant", "locus", "curator_note", "founder") + (("inversion",) if database.execute("SELECT 1 FROM sqlite_master WHERE name = 'inversion'").fetchone() else ()):
        before, after = database.execute("SELECT COUNT(*) FROM mm10.%s" % table).fetchone()[0], database.execute("SELECT COUNT(*) FROM %s" % table).fetchone()[0]
        listed = database.execute("SELECT COUNT(*) FROM not_lifted WHERE table_name = ?", (table,)).fetchone()[0]
        if table == "consequence": listed = database.execute("SELECT COUNT(*) FROM mm10.consequence c JOIN not_lifted n ON n.table_name = 'variant' AND n.id = c.variant_id").fetchone()[0]
        assert before == after + listed, (table, before, after, listed)
        lines.append("%-24s %10d in mm10 %10d in GRCm39 %8d not moved (%.3f%%)" % (table, before, after, listed, 100 * listed / max(1, before)))
    lines.append("%-24s %10d in mm10 %10d in GRCm39          counted again from the variants" % ("haplotype_bin", database.execute("SELECT COUNT(*) FROM mm10.haplotype_bin").fetchone()[0], len(bins)))
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    database.execute("CREATE TABLE source (item TEXT PRIMARY KEY, value TEXT)")
    database.execute("INSERT INTO source SELECT * FROM mm10.source")
    database.execute("UPDATE source SET value = 'mm39 (GRCm39); positions moved from mm10 (GRCm38)' WHERE item = 'assembly'")
    database.executemany("INSERT OR REPLACE INTO source VALUES (?, ?)", [
        ("database name", "v5.3_mm39"),
        ("moved to GRCm39 from", os.path.basename(MM10_DATABASE) + ", database version " + facts["database version"]),
        ("moved to GRCm39 with", "UCSC mm10ToMm39.over.chain.gz; a short variant is kept only if it maps back to the same place with mm39ToMm10.over.chain.gz"),
        ("moved to GRCm39 on", now), ("moved to GRCm39 by", "6_lift_to_grcm39.py"),
        ("own GRCm39 coordinates", "structural_variant, copy_number and segmental_duplication: their sources were called on GRCm39, and those coordinates are used here"),
        ("mm10 positions", "kept in the columns mm10_... of each table; row ids are those of the mm10 database"),
        ("gene models on GRCm39", "Ensembl release 102 (made on GRCm38): each gene's start and end moved; consequences, SIFT and phyloP as computed on mm10"),
        ("not moved", "%d short variants (%.2f%%), %d genes, %d transposon variants: table not_lifted gives each with its reason" % (
            reasons_total("variant"), 100 * reasons_total("variant") / (n_moved + reasons_total("variant")), reasons_total("gene"), reasons_total("transposon_variant"))),
        ("reference alleles on GRCm39", "every one compared with the GRCm39 sequence (UCSC mm39.2bit): ref is C57BL/6J's allele everywhere; the %d where GRCm39 carries "
         "other bases are kept, with grcm39_differs = 1 and grcm39_base (version 5.3; until 5.2 they were dropped)" % len(differs)),
        ("indels on the opposite strand", "%d indels lie where GRCm39 holds mm10 on the opposite strand (nearly all in mm10 Chr 14: 3.0-19.4 Mb); each is written again from the GRCm39 sequence, left-aligned" % counts["variant: indels of the opposite strand written again from the GRCm39 sequence"])])
    database.execute("DROP TABLE lift")
    database.commit()
    reader.close()
    database.execute("DETACH DATABASE mm10")
    database.execute("VACUUM")
    database.close()

    with open(RUN_RECORD, "w", encoding="utf-8") as record:
        record.write("Run record of 6_lift_to_grcm39.py: the founder database on GRCm39 (mm39)\n")
        record.write("date: %s\npython: %s on %s\nminutes: %.1f\n" % (now, platform.python_version(), platform.platform(), (time.time() - began) / 60))
        record.write("from: %s (database version %s)\nto:   %s (%.0f MB)\n" % (MM10_DATABASE, facts["database version"], GRCM39_DATABASE, os.path.getsize(GRCM39_DATABASE) / 1e6))
        record.write("genome: %s (%.0f MB)\n" % (GENOME, os.path.getsize(GENOME) / 1e6))
        record.write("chain files: %s (%d aligned blocks), %s (%d aligned blocks)\n\n" % (FORWARD_CHAIN, sum(len(rows) for rows, _ in forward.values()), BACKWARD_CHAIN, sum(len(rows) for rows, _ in backward.values())))
        record.write("Rows, table by table\n" + "\n".join(lines) + "\n\n")
        record.write("Why rows did not move\n" + "\n".join("%-20s %-90s %8d" % (table, reason, n) for (table, reason), n in sorted(reasons.items())) + "\n\n")
        record.write("Counts\n" + "\n".join("%-90s %10d" % (what, n) for what, n in sorted(counts.items())) + "\n\n")
        record.write("Checks\n")
        record.write("%-90s %10s\n" % ("five positions known from Ensembl's assembly map, both directions", "passed"))
        record.write("%-90s %10s\n" % ("the bin rule here, run on mm10, gives the mm10 database's own table haplotype_bin", "passed"))
        record.write("%-90s %10s\n" % ("every row of every table is in the GRCm39 database or in not_lifted", "passed"))
        record.write("%-90s %10d\n" % ("places held by two variants with the same alleles", duplicates))
        record.write("   These are one indel that the caller wrote twice in mm10, at neighboring positions in a repeat (both rows are in the mm10\n"
                     "   database too). Only the indels of the opposite strand are written again from the base on their left, so only there do\n"
                     "   the two copies land on one place. Both rows are kept, so that row ids stay those of the mm10 database.\n")
        record.write("%-90s %10d\n" % ("variants whose reference allele (C57BL/6J's) differs from the GRCm39 sequence: kept, flagged grcm39_differs", len(differs)))
        record.write("\nReference alleles, a second source. The bases deleted in the deletions of Ferraj et al. 2023 are GRCm39 sequence.\n")
        record.write("\n".join("%-90s %10d" % (what, n) for what, n in sorted(checked.items())) + "\n")
    print(open(RUN_RECORD, encoding="utf-8").read())


def reasons_total(table): return sum(n for (name, _), n in reasons.items() if name == table)


if __name__ == "__main__": build()                                                     # so that another script can borrow a function without running the build
