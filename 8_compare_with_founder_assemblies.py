#
# 8_compare_with_founder_assemblies.py - The founder database (short reads) against the two founder assemblies (long reads), on GRCm39
#
# Exploratory. Written by Claude (Fable 5.2) for Rob Williams, 18 December 2026, on the day Andrea Guarracino sent the
# differences between Keane's C57BL/6J T2T assembly and his DBA/2J assembly, with the regions where both are called.
#
#   The model. Two independent witnesses of where C57BL/6J (B) and DBA/2J (D) differ:
#     the database   short reads of DBA/2J against the reference; a difference is a row where D has one allele, not the
#                    reference's, at depth 5 or more. It cannot say "the same" where nothing was called.
#     the assemblies both_called.bed is where both assemblies align once to GRCm39; inside it, no row in the VCF means the
#                    same sequence. This is positive evidence of identity, which the short reads do not give.
#   Three questions:
#     1. Andrea's check again, on database 5.13 instead of 5.2: do our confident SNPs have the same two alleles in his VCF?
#     2. Where are the SNVs he has and we do not?
#     3. Step 2p called each 100 kb bin readable, sparse or unreadable. For the bins where B and D look alike in the
#        database, do the assemblies say they are the same sequence?
#   A bin is "the same in the assemblies" when SAME_CALLED or more of it is called in both and it holds ALIKE_MAX or fewer
#   SNVs there (step 3's own rule for alike); "different" when it holds more; "not called" under UNCALLED of it called.
#   What the assemblies cover (added 19 December 2026, after Rob asked "What about Chr Y?"): his VCF and both_called.bed
#   are the autosomes only. Chr X has one called stretch of 15 kb, Chr Y one of 10 kb, the mitochondrion none. So question 3
#   is reported for the autosomes and for Chr X apart: on Chr X "not called" means not attempted, and says nothing.
#
# Inputs (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.13_mm39.sqlite;
#                       data/local/guarracino_2026-12-18/ (his VCF and both_called.bed, as received)
# Writes (not in git):  data/local/guarracino_2026-12-18/derived/bins_against_assemblies.tsv
# Writes (in git):      assemblies_comparison_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 8_compare_with_founder_assemblies.py   (about 3 minutes)
#
import bisect, collections, datetime, gzip, os, sqlite3, sys, time

DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.13_mm39.sqlite"
FOLDER = "data/local/guarracino_2026-12-18"
VCF = FOLDER + "/C57BL_6J_vs_DBA_2J.grcm39.vcf.gz"
CALLED = FOLDER + "/both_called.bed"
BIN_TABLE = FOLDER + "/derived/bins_against_assemblies.tsv"
RUN_RECORD = "assemblies_comparison_run_info.txt"
BIN = 100000
ALIKE_MAX = 20                      # step 3: two founders are alike in a bin if they differ at no more than this many SNPs
SAME_CALLED = 0.90                  # share of a bin called in both assemblies before "no SNVs" is read as "the same"
UNCALLED = 0.50                     # under this share, the assemblies say nothing about the bin
REGIONS = [("the Chr 5 marker gap (Sandy Via)", "5", 93740000, 96310000),          # mm10
           ("the megabase at the BXD Vita9b peak", "9", 106600000, 107600000),
           ("the marker gap that holds Tyrp1", "4", 79052000, 81304000)]

started = time.time()
lines = []
def say(text=""):
    print(text); lines.append(text)

# Step 1. Where both assemblies are called: intervals per chromosome, and the called base pairs of each bin.
intervals = collections.defaultdict(list)
called_in_bin = collections.Counter()
for line in open(CALLED):
    chromosome, start, end = line.split()[:3]
    chromosome, start, end = chromosome.replace("chr", ""), int(start), int(end)
    intervals[chromosome].append((start, end))
    for bin_start in range(start // BIN * BIN, end, BIN):
        called_in_bin[(chromosome, bin_start)] += min(end, bin_start + BIN) - max(start, bin_start)
starts = {chromosome: [a for a, _ in spans] for chromosome, spans in intervals.items()}
def is_called(chromosome, position):                                      # a 1-based position
    spans = intervals.get(chromosome)
    if not spans: return False
    at = bisect.bisect_right(starts[chromosome], position - 1) - 1
    return at >= 0 and spans[at][0] < position <= spans[at][1]

# Step 2. His variants: the SNVs by place, and counts per bin.
snv = collections.defaultdict(dict)                                       # chromosome -> position -> the two alleles
other_at = collections.defaultdict(set)                                   # places covered by an indel or structural variant of his
snvs_in_bin, variants_in_bin = collections.Counter(), collections.Counter()
length_of = {}
with gzip.open(VCF, "rt") as handle:
    for line in handle:
        if line.startswith("##contig=<ID="):                             # the length of each GRCm39 sequence, from his header
            name, length = line[len("##contig=<ID="):].rstrip(">\n").split(",length=")
            length_of[name.replace("chr", "")] = int(length)
        if line.startswith("#"): continue
        chromosome, position, _, ref, alt = line.split("\t", 5)[:5]
        chromosome, position = chromosome.replace("chr", ""), int(position)
        variants_in_bin[(chromosome, position // BIN * BIN)] += 1
        if len(ref) == 1 and len(alt) == 1:
            snv[chromosome][position] = frozenset((ref, alt)); snvs_in_bin[(chromosome, position // BIN * BIN)] += 1
        else:
            other_at[chromosome].add(position)
say("his file: %s SNVs, %s other variants; both assemblies called over %s bp" % (
    format(sum(len(v) for v in snv.values()), ","), format(sum(len(v) for v in other_at.values()), ","),
    format(sum(end - start for spans in intervals.values() for start, end in spans), ",")))

say()
say("WHAT THE ASSEMBLIES COVER (both_called.bed against the length of each GRCm39 sequence)")
AUTOSOMES = [str(number) for number in range(1, 20)]
def coverage(names):
    called = sum(end - start for name in names for start, end in intervals.get(name, []))
    rows = sum(len(snv.get(name, {})) + len(other_at.get(name, set())) for name in names)
    return called, sum(length_of.get(name, 0) for name in names), rows
for label, names in (("autosomes 1 to 19", AUTOSOMES), ("Chr X", ["X"]), ("Chr Y", ["Y"]), ("mitochondrion", ["M"]),
                     ("unplaced and other sequences", [name for name in length_of if name not in AUTOSOMES + ["X", "Y", "M"]])):
    called, length, rows = coverage(names)
    say("     %-30s %14s of %14s bp called  %6.2f%%   %10s variant rows" % (label, format(called, ","), format(length, ","), 100.0 * called / length, format(rows, ",")))
least = min(AUTOSOMES, key=lambda name: coverage([name])[0] / length_of[name]); most = max(AUTOSOMES, key=lambda name: coverage([name])[0] / length_of[name])
say("     among the autosomes: least Chr %s %.1f%%, most Chr %s %.1f%%" % (least, 100.0 * coverage([least])[0] / length_of[least], most, 100.0 * coverage([most])[0] / length_of[most]))
say("     the database itself holds chromosomes: %s" % ", ".join(sorted((row[0] for row in sqlite3.connect("file:%s?mode=ro" % DATABASE, uri=True).execute("SELECT DISTINCT chromosome FROM variant")), key=lambda name: (not name.isdigit(), int(name) if name.isdigit() else 0, name))))

# Step 3. Question 1: our SNPs in his file. Two definitions of ours, since "confident" also asks for good calls in C and H.
database = sqlite3.connect("file:%s?mode=ro" % DATABASE, uri=True)
tally = {"confident in all three founders (the column confident)": collections.Counter(),
         "DBA/2J alone called, depth 5 or more (the BXD rule)": collections.Counter()}
ours = collections.defaultdict(set)                                       # every place we hold a SNP row, whatever its calls
readability_of = {(c, s): r for c, s, r in database.execute("SELECT chromosome, start, readability FROM haplotype_bin")}
for chromosome, position, ref, call_D, confident, depth_D, duplicated in database.execute(
        "SELECT chromosome, position, ref, call_D, confident, depth_D, in_duplication FROM variant WHERE kind = 'SNP'"):
    ours[chromosome].add(position)
    if not call_D or "/" in call_D or call_D == ref or (depth_D or 0) < 5: continue
    his = snv[chromosome].get(position)
    if not is_called(chromosome, position): outcome = "outside the called regions"
    elif his is None: outcome = "called there, and no SNV: the assemblies say the same base"
    elif his == frozenset((ref, call_D)): outcome = "called there, the same two alleles"
    else: outcome = "called there, other alleles"
    tally["DBA/2J alone called, depth 5 or more (the BXD rule)"][outcome] += 1
    if confident: tally["confident in all three founders (the column confident)"][outcome] += 1
say()
say("QUESTION 1. Our B6-against-D2 SNPs, looked up in the assemblies (database 5.13)")
for name, counts in tally.items():
    total = sum(counts.values()); inside = total - counts["outside the called regions"]
    say("  %s: %s SNPs, %s inside the called regions" % (name, format(total, ","), format(inside, ",")))
    for outcome in ("called there, the same two alleles", "called there, and no SNV: the assemblies say the same base", "called there, other alleles"):
        say("     %-62s %10s  %6.2f%%" % (outcome, format(counts[outcome], ","), 100.0 * counts[outcome] / inside))

# Step 4. Question 2: his SNVs that we do not hold, by how readable their bin is for short reads.
missing = collections.Counter(); held = 0
for chromosome, places in snv.items():
    mine = ours.get(chromosome, set())
    for position in places:
        if position in mine: held += 1
        else: missing[readability_of.get((chromosome, position // BIN * BIN), "no bin in the database")] += 1
say()
say("QUESTION 2. His SNVs: %s are at a place where we hold a SNP row; %s are not" % (format(held, ","), format(sum(missing.values()), ",")))
for name, count in sorted(missing.items(), key=lambda item: -item[1]):
    say("     in a bin we call %-24s %10s  %5.1f%%" % (name, format(count, ","), 100.0 * count / sum(missing.values())))

# Step 5. Question 3: the bins, short reads against assemblies.
def verdict(key):
    share = called_in_bin.get(key, 0) / BIN
    if share < UNCALLED: return "not called"
    if snvs_in_bin.get(key, 0) > ALIKE_MAX: return "different"
    return "the same" if share >= SAME_CALLED else "partly called, no difference seen"
os.makedirs(os.path.dirname(BIN_TABLE), exist_ok=True)
cross = collections.Counter(); differing = collections.Counter()
with open(BIN_TABLE, "w", encoding="utf-8") as out:
    out.write("chromosome\tstart_grcm39\trecords\tdiffer_BD\treadability\tcalled_fraction\tassembly_snvs\tassembly_variants\tassemblies_say\n")
    for chromosome, start, records, differ_BD, readability in database.execute(
            "SELECT chromosome, start, records, differ_BD, readability FROM haplotype_bin ORDER BY chromosome + 0, chromosome, start"):
        key = (chromosome, start); says = verdict(key)
        out.write("%s\t%d\t%d\t%d\t%s\t%.3f\t%d\t%d\t%s\n" % (chromosome, start, records, differ_BD, readability,
                  called_in_bin.get(key, 0) / BIN, snvs_in_bin.get(key, 0), variants_in_bin.get(key, 0), says))
        group = "Chr X" if chromosome == "X" else "autosomes"
        (cross if differ_BD <= ALIKE_MAX else differing)[(group, readability, says)] += 1
order = ["the same", "partly called, no difference seen", "different", "not called"]
say()
say("QUESTION 3. Bins where B6 and D2 look alike in the database (%d or fewer SNPs differ), by what the assemblies say" % ALIKE_MAX)
say("   Chr X is apart because the assemblies' files do not cover it: there, 'not called' means not attempted.")
for group in ("autosomes", "Chr X"):
    say("   %s" % group)
    say("     %-12s %9s %28s %10s %11s %8s" % ("readability", "the same", "partly called, none seen", "different", "not called", "bins"))
    for readability in ("readable", "sparse", "unreadable"):
        row = [cross[(group, readability, says)] for says in order]
        say("     %-12s %9d %28d %10d %11d %8d" % (readability, row[0], row[1], row[2], row[3], sum(row)))
    row = [sum(cross[(group, readability, says)] for readability in ("readable", "sparse", "unreadable")) for says in order]
    say("     %-12s %9d %28d %10d %11d %8d" % ("all", row[0], row[1], row[2], row[3], sum(row)))
say("   and the bins where the database says they differ (more than %d SNPs):" % ALIKE_MAX)
for group in ("autosomes", "Chr X"):
    say("   %s" % group)
    for readability in ("readable", "sparse", "unreadable"):
        row = [differing[(group, readability, says)] for says in order]
        if sum(row): say("     %-12s %9d %28d %10d %11d %8d" % (readability, row[0], row[1], row[2], row[3], sum(row)))

# Step 6. Three regions from this week, located on GRCm39 by the variants they hold.
say()
say("THREE REGIONS (given on mm10; found on GRCm39 by their variants)")
for name, chromosome, low, high in REGIONS:
    first, last = database.execute("SELECT MIN(position), MAX(position) FROM variant WHERE mm10_chromosome = ? AND mm10_position BETWEEN ? AND ? AND chromosome = ?",
                                   (chromosome, low, high, chromosome)).fetchone()
    bins = [(chromosome, start) for start in range(first // BIN * BIN, last, BIN)]
    called = sum(called_in_bin.get(key, 0) for key in bins) / (BIN * len(bins))
    says = collections.Counter(verdict(key) for key in bins)
    say("  %s: mm10 %.2f-%.2f Mb = GRCm39 %.2f-%.2f Mb; %.0f%% called in both assemblies; %s SNVs there; bins: %s" % (
        name, low / 1e6, high / 1e6, first / 1e6, last / 1e6, 100 * called, format(sum(snvs_in_bin.get(key, 0) for key in bins), ","),
        ", ".join("%d %s" % (count, word) for word, count in says.most_common())))

with open(RUN_RECORD, "w", encoding="utf-8") as out:
    out.write("Run record of 8_compare_with_founder_assemblies.py (exploratory)\nwritten: %s\npython: %s on %s\n" % (
        datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), sys.version.split()[0], sys.platform))
    out.write("database: %s\nassemblies: Andrea Guarracino, C57BL_6J_vs_DBA_2J_GRCm39_20261218 (Keane C57BL/6J T2T; his DBA/2J hifiasm 0.24.0), as received 18 December 2026\n\n" % os.path.basename(DATABASE))
    out.write("\n".join(lines) + "\n\nminutes: %.1f\n" % ((time.time() - started) / 60))
