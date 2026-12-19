#
# 7_bxd_strs_on_grcm39.py - The BXD tandem repeats at which C57BL/6J and DBA/2J differ, placed on GRCm39, for the BXD pangenome
#
# Written by Claude (Fable 5.2) for Rob Williams, 18 December 2026. Andrea Guarracino: "could you send us the Maksimov STR
# catalog, the 26,161 founder-different loci with their GRCm39 coordinates? We would then measure each repeat length directly
# in both assemblies."
#
#   The model. The table bxd_str holds the repeats of Maksimov et al. 2023 on mm10, also in the GRCm39 database (step 2n says
#   so in the table source). Its start is 0-based and its end is the last base, as in a BED file: the repeat is end - start
#   bases long. This was checked against the genome sequence, not assumed (see the run record).
#   - A repeat is "founder-different" when GangSTR called both founders and their copy numbers differ.
#   - Each repeat moves to GRCm39 with UCSC's chain file, by its first and last base. It is kept as "lifted" only if both
#     ends land on the same chromosome and strand and the first base maps back to where it started.
#   - Version 3 (19 December 2026) is built on database 5.14. Versions 1 and 2 carried a period that was a multiple of the true unit at
#     3,931 of these repeats, with the motif and end to match (step 2n's error, corrected by step 2q). The copy numbers were right.
#     period_v1_v2 keeps the old value so that the corrected rows can be found.
#   - The GRCm39 sequence at the new place is then read. Where it is a clean run of the motif, its copy number on GRCm39 is
#     given. mm10 and GRCm39 are both C57BL/6J, so a repeat whose length changed in the move marks a place the reference
#     assembly itself was corrected.
#
# Inputs (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.14_mm10.sqlite (table bxd_str, steps 2n, 2o and 2q);
#                       UCSC's chain files and mm39.2bit, as in step 6
# Writes (not in git):  data/local/share/<PACKAGE>/<PACKAGE>.tsv and README.txt, and <PACKAGE>.zip beside the folder
# Writes (in git):      bxd_strs_grcm39_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 7_bxd_strs_on_grcm39.py     (under a minute)
#
import collections, datetime, hashlib, importlib.util, os, sqlite3, sys, zipfile

DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.14_mm10.sqlite"
STEP_6 = "6_lift_to_grcm39.py"                 # its chain reader and 2bit reader are borrowed, not copied
SHARE = "data/local/share"
PACKAGE = "BXD_STRs_founder_different_GRCm39_19Dec2026_v3"
RUN_RECORD = "bxd_strs_grcm39_run_info.txt"
COLUMNS = ["str_id", "eva_ss", "chrom", "grcm39_start", "grcm39_end", "grcm39_strand", "mm10_start", "mm10_end", "motif", "period", "period_v1_v2",
           "mm10_reference_copies", "grcm39_reference_copies", "grcm39_clean_repeat", "length_changed_mm10_to_grcm39",
           "c57bl6j_copies", "dba2j_copies", "dba2j_minus_c57bl6j", "samples_called", "lengths_seen", "bxd_specific",
           "gene", "region", "lift"]

spec = importlib.util.spec_from_file_location("step_6", STEP_6)
lift = importlib.util.module_from_spec(spec); spec.loader.exec_module(lift)


def rotations(motif):
    return {motif[i:] + motif[:i] for i in range(len(motif))}


def complement(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


# Step 1. The repeats at which the two founders differ.
database = sqlite3.connect("file:%s?mode=ro" % DATABASE, uri=True)
repeats = database.execute(
    "SELECT id, eva_ss, chromosome, start, end, motif, period, period_5_13, reference_copies, c57bl6j_copies, dba2j_copies, called, lengths,"
    " bxd_specific, symbol, region FROM bxd_str WHERE c57bl6j_copies <> dba2j_copies ORDER BY id").fetchall()
total = database.execute("SELECT COUNT(*) FROM bxd_str").fetchone()[0]

# Step 2. Move each one to GRCm39 and read the sequence there.
forward, backward = lift.readChains(lift.FORWARD_CHAIN), lift.readChains(lift.BACKWARD_CHAIN)
index = lift.readTwoBitIndex(lift.GENOME)
sequence_of = {}
counts = collections.Counter()
rows = []
for (id, eva, chromosome, start, end, motif, period, period_before, reference_copies, b_copies, d_copies, called, lengths, bxd_specific,
     symbol, region) in repeats:
    placed, reason = lift.liftInterval(forward, chromosome, start + 1, end)          # first and last base, 1-based
    if placed:
        back = lift.liftPoint(backward, placed[0], placed[1] if placed[3] == "+" else placed[2])
        if back is None or (back[0], back[1]) != (chromosome, start + 1):
            placed, reason = None, "does not map back to its mm10 place"
    if placed is None:
        counts["not lifted: " + reason] += 1
        rows.append([id, eva, "chr" + chromosome, "", "", "", start, end, motif, period, period_before, reference_copies, "", "", "",
                     b_copies, d_copies, d_copies - b_copies, called, lengths, bxd_specific, symbol or "", region or "",
                     "not lifted: " + reason])
        continue
    new_chromosome, new_start, new_end, strand = placed
    if new_chromosome not in sequence_of:
        sequence_of[new_chromosome] = lift.chromosomeSequence(lift.GENOME, index["chr" + new_chromosome]).decode("ascii")
    piece = sequence_of[new_chromosome][new_start - 1:new_end]
    if strand == "-": piece = complement(piece)
    clean = piece[:period] in rotations(motif) and piece == (piece[:period] * (len(piece) // period + 1))[:len(piece)]
    grcm39_copies = round(len(piece) / period, 2)
    changed = (new_end - new_start + 1) != (end - start)
    counts["lifted"] += 1
    counts["lifted, a clean run of the motif on GRCm39"] += clean
    counts["lifted, length changed between mm10 and GRCm39"] += changed
    counts["lifted to the opposite strand"] += strand == "-"
    counts["unit length corrected since versions 1 and 2"] += period != period_before
    rows.append([id, eva, "chr" + new_chromosome, new_start - 1, new_end, strand, start, end, motif, period, period_before, reference_copies,
                 grcm39_copies, "yes" if clean else "no", "yes" if changed else "no", b_copies, d_copies, d_copies - b_copies,
                 called, lengths, bxd_specific, symbol or "", region or "", "lifted"])

# Step 3. Write the table, a note for the reader, the ZIP and the run record.
folder = os.path.join(SHARE, PACKAGE)
os.makedirs(folder, exist_ok=True)
table = os.path.join(folder, PACKAGE + ".tsv")
with open(table, "w", encoding="utf-8") as out:
    out.write("#Title\tBXD tandem repeats at which C57BL/6J and DBA/2J differ, on GRCm39\n")
    out.write("#Version\t3, 19 December 2026: period, motif and ends corrected at the rows where period differs from period_v1_v2\n")
    out.write("#Source\tMaksimov et al. 2023, Genome Research 33:689 (CC BY 4.0); EVA PRJEB61080; GangSTR calls on mm10\n")
    out.write("#Rows\t%d repeats of the %d in the catalog: both founders called, and their copy numbers differ\n" % (len(rows), total))
    out.write("#Coordinates\tgrcm39_start and mm10_start are 0-based and the ends are the last base, as in a BED file: length = end - start\n")
    out.write("#Lift\tUCSC mm10ToMm39.over.chain.gz, first and last base; kept only if the first base maps back with mm39ToMm10\n")
    out.write("#Copies\tc57bl6j_copies and dba2j_copies are GangSTR's calls from short reads; grcm39_reference_copies is read from the GRCm39 sequence\n")
    out.write("\t".join(COLUMNS) + "\n")
    for row in rows: out.write("\t".join(str(value) for value in row) + "\n")

note = """BXD tandem repeats at which C57BL/6J and DBA/2J differ, on GRCm39. Version 3, 19 December 2026.
From Rob Williams, made with Claude (Fable 5.2), for Andrea Guarracino and the BXD pangenome.

CORRECTION IN VERSION 3. In versions 1 and 2 the period was a multiple, 2 to %(largest)d times, of the true unit at %(corrected)d of these
repeats. The motif was that many units run together, and mm10_end and grcm39_end were too far by the same factor. The copy
numbers were right: they are GangSTR's REPCN, counted in the true unit. The cause was ours. Maksimov's file gives no unit
length, and we had inferred it from the length differences between alleles; it is now taken from the calls themselves,
(difference in allele length) / (difference in copies). The corrected rows are those where period differs from
period_v1_v2; str_id is unchanged, so this table joins to anything made from version 1 or 2. Andrea's measurement of these
repeats in the two founder assemblies is what exposed the error: with the true unit, 84.0 percent of the founder
differences agree exactly with the assemblies, and the agreement does not fall with repeat length.

%(package)s.tsv: %(n)d repeats, one per row. These are the repeats of Maksimov et al. 2023 (Genome Research
33:689; EVA PRJEB61080) at which GangSTR called both founders and gave them different copy numbers. The whole catalog has
%(total)d repeats; ask if you want the rest.

COORDINATES. Starts are 0-based and ends are the last base, as in a BED file, so a repeat is end - start bases long. We
checked this against the genome and did not assume it. Columns 3 to 5 (chrom, grcm39_start, grcm39_end) can be cut
straight into a BED file.

THE LIFT. Each repeat was moved from mm10 with UCSC's chain file by its first and last base, and kept only if both ends
land on one chromosome and strand and the first base maps back to where it started.
%(counts)s

WHAT TO BE CAREFUL ABOUT.
- c57bl6j_copies and dba2j_copies are short-read calls (GangSTR). That is what you would be testing against the
  assemblies. dba2j_minus_c57bl6j is their difference in copies.
- grcm39_reference_copies is read from the GRCm39 sequence at the lifted place: its length divided by the period.
  grcm39_clean_repeat says whether that sequence is an unbroken run of the motif.
- length_changed_mm10_to_grcm39 marks repeats whose reference length differs between the two assemblies of C57BL/6J.
- The Maksimov sample labeled BXD77 is BXD75 by genotype, and the one labeled BXD68 is BXD34. This table has no
  per-strain calls, so it is not affected; the full catalog is.

Please treat this as claims to validate. Built by 7_bxd_strs_on_grcm39.py.
""" % dict(package=PACKAGE, n=len(rows), total=total, corrected=counts["unit length corrected since versions 1 and 2"],
           largest=max(row[10] // row[9] for row in rows),
           counts="\n".join("  %6d  %s" % (count, name) for name, count in sorted(counts.items(), key=lambda item: -item[1])))
with open(os.path.join(folder, "README.txt"), "w", encoding="utf-8") as out: out.write(note)

archive = os.path.join(SHARE, PACKAGE + ".zip")
with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as package:
    for name in (PACKAGE + ".tsv", "README.txt"): package.write(os.path.join(folder, name), os.path.join(PACKAGE, name))
with zipfile.ZipFile(archive) as package: assert package.testzip() is None

with open(RUN_RECORD, "w", encoding="utf-8") as out:
    out.write("Run record of 7_bxd_strs_on_grcm39.py\nwritten: %s\npython: %s on %s\n" % (
        datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), sys.version.split()[0], sys.platform))
    out.write("database: %s\nrepeats in the catalog: %d\nfounder-different repeats: %d\n\n" % (os.path.basename(DATABASE), total, len(rows)))
    for name, count in sorted(counts.items(), key=lambda item: -item[1]): out.write("%6d  %s\n" % (count, name))
    out.write("\n%s  %s\n" % (hashlib.sha256(open(table, "rb").read()).hexdigest(), os.path.basename(table)))
print(note)
print("wrote", archive, "(%.1f MB)" % (os.path.getsize(archive) / 1e6))
