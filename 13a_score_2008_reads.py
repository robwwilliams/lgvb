#
# 13a_score_2008_reads.py - What do the reads of Rob Williams's own DBA/2J mouse show where database 5.18 leans on the BXD strains, or is in doubt?
#
# Plan written by Claude (Fable 5.2) for Rob Williams on 29 December 2026 and committed BEFORE any read of the 2008 mouse was
# scored. The sets, the rule and the predictions are Claude's. A trial (TRIAL = True) on 20 places a set tests that the code
# runs; its numbers are not results.
#
#   The question. Step 12a found that the SNP calls of 2011 carry 14% of the SNPs that the BXD strains added to the database,
#   and step 12b that the programs of 2011 could not see most of the places where those SNPs lie. So the calls of 2011 left
#   the question open. The reads do not: step 13 places them with a program that allows gaps, and this step asks of each
#   read which of two sequences it fits, as step 10b did with the Sanger reads. The animals are not the Sanger mouse and not
#   BXD strains: two F224 females of the DBA/2J foundation stock, born in 2008 (Wang et al. 2016).
#   Rob Williams, 29 December 2026: "we can use the 100x coverage in Wang et al. 2016 to independently validate and perhaps
#   extend our DBA/2J sequence".
#
#   The model, as in step 10b. For each place two sequences are written out: the reference, and the reference with the
#   allele put in, each PAD bases longer than the place on both sides. Every read over the place, whole (clipped bases too),
#   is compared with both; the score is the edit distance to the stretch it fits best.
#       "fits the variant"     fewer edits against the sequence with the allele
#       "fits the reference"   fewer edits against the reference
#       "fits both equally"    this read cannot tell them apart, and counts for neither
#   Other variants of DBA/2J beside the place cost a read the same against both sequences, so they do not sway it.
#   Reads counted: primary alignments with mapping quality MIN_MAPQ or more; of reads with the same start, strand and mate
#   start (copies made in the library) one is kept. For an indel, "the place" is the stretch within which it can be written
#   without changing the sequence (step 10's window).
#   The genotype rule, as in step 10b: with v reads for the variant and r for the reference and ERROR the chance that a read
#   is wrong, the most likely of homozygous variant, heterozygous and homozygous reference. A place with fewer than
#   MIN_READS reads that fit one sequence better is "too few reads" and is left out of the shares.
#
#   The sets, sampled at random (seed fixed) from database 5.18 on Chr 1 to 19 and X, for SNPs and for short indels apart:
#     A   sure in the Sanger sample itself (the yardstick)           F   the control: DBA/2J surely carries the reference
#     B   made sure by the BXD strains                               G   kept apart: differs from a sure call (bxd_variant)
#     C   added from the BXD strains (not in the founders' callset)
#     E1  still in doubt: two alleles      E2  still in doubt: few reads      E3  still in doubt: no call
#   Only rows with one alternate allele, which is the allele in question for DBA/2J; indels must be a plain insertion or
#   deletion. The numbers left out by these two conditions are in the run record.
#
#   Predictions (Claude, before any read was scored), as shares of the places with enough reads:
#     P1  A: 97% or more homozygous variant, SNPs and indels.
#     P2  F: 2% or less anything but homozygous reference.
#     P3  B: 95% or more homozygous variant, SNPs and indels.
#     P4  C: 85% or more homozygous variant for SNPs, 80% or more for indels. This is the test of the merge of 5.18. Under
#         50% would say that many of the variants taken from the strains are not DBA/2J's.
#     P5  E1: indels 60% to 95% homozygous variant (step 10b found 798 of 800 in the Sanger reads, but the strains have since
#         settled the clearest ones); SNPs 20% to 70%.
#     P6  G: no prediction. The share homozygous variant says how often the strains' allele is right, the share homozygous
#         reference how often the callset's sure call is.
#   What would speak against the method itself: the yardstick or the control failing (P1, P2).
#
#   The trial (29 December 2026, 13 of the 16 runs, 20 places a set): the code ran in one minute. At that depth, about 23
#   times the genome, half of the 20 places of sets B and C had fewer than MIN_READS reads that fit one sequence better.
#   So the count waits for all 16 runs, as planned; nothing in the plan, the sets, the rule or the predictions was changed.
#
#   Not done here: every place of each set (this is a sample; a full pass over the doubtful calls, to change them in the
#   database, is a later step); the SOLiD reads; variants that no source lists.
#
# Reads:   <ALIGNED>/<run>.bam (step 13); data/local/founder_db/UMHET3_founder_variants_v5.18_mm10.sqlite; data/local/grcm38_ncbi/chr<N>.txt
# Writes:  UMHET3/variant_browser/dba2j_2008_reads_site_calls.tsv.gz, dba2j_2008_reads_summary.tsv and dba2j_2008_reads_run_info.txt
# Run from the top of the repository:   nice -n 10 .venv/bin/python -I UMHET3/variant_browser/13a_score_2008_reads.py
#
import collections, datetime, glob, gzip, importlib.util, math, multiprocessing, os, platform, random, sqlite3, time
import numpy, pysam

# ---- Settings ----------------------------------------------------------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.18_mm10.sqlite"
GENOME = "data/local/grcm38_ncbi/chr%s.txt"
ALIGNED = "/Volumes/SANDISK SSD/DBA2J_2008_reads_SRA009489/aligned_GRCm38"
RUNS_EXPECTED = 16
CHROMOSOMES = [str(n) for n in range(1, 20)] + ["X"]
SAMPLE = {"A": 4000, "B": 4000, "C": 8000, "E1": 4000, "E2": 2000, "E3": 2000, "F": 4000, "G": 4000}   # places a set, for SNPs and again for indels
WHAT = {"A": "sure in the Sanger sample itself", "B": "made sure by the BXD strains", "C": "added from the BXD strains", "E1": "still in doubt: two alleles",
        "E2": "still in doubt: few reads", "E3": "still in doubt: no call", "F": "control: DBA/2J surely reference", "G": "kept apart: differs from a sure call"}
SEED = 20261229
PAD = 130                                                                              # bases of sequence on each side of the place: more than a read
MIN_MAPQ = 30
MIN_READS = 8                                                                          # reads that fit one sequence better, for a place to be called
ERROR = 0.01
PROCESSES = 8                                                                          # 10 in the plan; 8 on 30 December 2026 beside another session's job and the download (speed only: each chromosome is scored on its own)
TRIAL = False                                                                          # True: 20 places a set, whatever runs are placed, files named "_trial"; its numbers are not results
PREDICTED = {("A", "SNP"): ("homozygous variant", 0.97, 1.0), ("A", "indel"): ("homozygous variant", 0.97, 1.0), ("B", "SNP"): ("homozygous variant", 0.95, 1.0), ("B", "indel"): ("homozygous variant", 0.95, 1.0),
             ("C", "SNP"): ("homozygous variant", 0.85, 1.0), ("C", "indel"): ("homozygous variant", 0.80, 1.0), ("E1", "indel"): ("homozygous variant", 0.60, 0.95), ("E1", "SNP"): ("homozygous variant", 0.20, 0.70),
             ("F", "SNP"): ("homozygous reference", 0.98, 1.0), ("F", "indel"): ("homozygous reference", 0.98, 1.0)}
GENOTYPES = ["homozygous variant", "heterozygous", "homozygous reference"]
CALLS, SUMMARY, RUN_RECORD = "UMHET3/variant_browser/dba2j_2008_reads_site_calls.tsv.gz", "UMHET3/variant_browser/dba2j_2008_reads_summary.tsv", "UMHET3/variant_browser/dba2j_2008_reads_run_info.txt"


def load(name):                                                                        # another step of this folder, as a module
    spec = importlib.util.spec_from_file_location(name.split(".")[0].replace("-", "_"), os.path.join(HERE, name))
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def setOf(row):
    """The set of a row of table variant (SNP or indel), by what 5.18 says of DBA/2J, if its one alternate allele is the allele in question. Else None."""
    call_B, call_D, alt = row["call_B"], row["call_D"], row["alt"]
    if "," in alt or alt == row["ref"]: return None
    if call_D == "": return "E3"
    if "/" in call_D: return "E1" if alt in call_D.replace("?", "").split("/") else None
    if "?" in call_D: return "E2" if call_D.replace("?", "") == alt else None
    if call_D == call_B: return "F" if row["confident"] == 1 and call_B == row["ref"] else None
    if call_D != alt: return None
    if row["in_callset"] == 0: return "C"
    if row["call_d_source"] == "BXD strains": return "B"
    if "D" in (row["filled_founders"] or ""): return None                              # filled another way: a small set, not sampled
    return "A"


def distance(read_codes, sequence_codes, places):                                      # as in step 10b: edits that turn the read into some stretch of the sequence
    previous = numpy.zeros(len(sequence_codes) + 1, dtype=numpy.int32)
    for code in read_codes:
        current = numpy.empty_like(previous)
        current[0] = previous[0] + 1
        current[1:] = numpy.minimum(previous[:-1] + (sequence_codes != code), previous[1:] + 1)
        previous = numpy.minimum.accumulate(current - places) + places
    return int(previous.min())


def genotype(variant_reads, reference_reads):
    if variant_reads + reference_reads < MIN_READS: return "too few reads"
    likelihoods = [variant_reads * math.log10(1 - ERROR) + reference_reads * math.log10(ERROR), (variant_reads + reference_reads) * math.log10(0.5),
                   variant_reads * math.log10(ERROR) + reference_reads * math.log10(1 - ERROR)]
    return GENOTYPES[likelihoods.index(max(likelihoods))]


def scoreChromosome(job):
    """Scores the places of one chromosome. Returns one tuple a place."""
    chromosome, places, bams = job
    with open(GENOME % chromosome, "rb") as handle: reference = handle.read().decode("ascii")
    files = [pysam.AlignmentFile(path, "rb") for path in bams]
    out = []
    for name, kind, identifier, position, ref, alt, first, last in places:
        low, high = max(0, first - 1 - PAD), min(len(reference), last + PAD)           # 0-based stretch of the reference
        if kind == "SNP": with_variant = reference[low:position - 1] + alt + reference[position:high]
        elif len(ref) > len(alt): with_variant = reference[low:position] + reference[position + len(ref) - 1:high]
        else: with_variant = reference[low:position] + alt[1:] + reference[position:high]
        codes = [numpy.frombuffer(text.encode("ascii"), dtype=numpy.uint8) for text in (reference[low:high], with_variant)]
        ranges = [numpy.arange(len(value) + 1, dtype=numpy.int32) for value in codes]
        tally, seen = collections.Counter(), set()
        for handle in files:
            for read in handle.fetch(chromosome, first - 1, last):
                if read.is_secondary or read.is_supplementary or read.is_unmapped or read.query_sequence is None: continue
                if read.mapping_quality < MIN_MAPQ: tally["low mapping quality"] += 1; continue
                key = (read.reference_start, read.is_reverse, read.next_reference_start, read.is_read1)
                if key in seen: tally["copies"] += 1; continue
                seen.add(key)
                read_codes = numpy.frombuffer(read.query_sequence.encode("ascii"), dtype=numpy.uint8)
                to_reference, to_variant = distance(read_codes, codes[0], ranges[0]), distance(read_codes, codes[1], ranges[1])
                tally["variant" if to_variant < to_reference else "reference" if to_reference < to_variant else "both"] += 1
        out.append((name, kind, identifier, chromosome, position, ref, alt, last - first + 1, tally["variant"], tally["reference"], tally["both"], tally["low mapping quality"], tally["copies"], genotype(tally["variant"], tally["reference"])))
    for handle in files: handle.close()
    return out


def main():
    started = time.time()
    suffix = "_trial" if TRIAL else ""
    bams = sorted(path[:-5] for path in glob.glob(ALIGNED + "/*.bam.done"))
    assert bams and (TRIAL or len(bams) == RUNS_EXPECTED), "%d of %d runs are placed; the count waits for all of them" % (len(bams), RUNS_EXPECTED)
    step10 = load("10_reads_at_doubtful_indels.py")
    database = sqlite3.connect("file:%s?mode=ro" % DATABASE, uri=True); database.row_factory = sqlite3.Row
    draw = random.Random(SEED)

    # ---- Step 1: the places of each set, and the sample ----
    pools, left_out = collections.defaultdict(list), collections.Counter()
    for row in database.execute("SELECT id, chromosome, position, ref, alt, kind, call_B, call_D, confident, in_callset, call_d_source, filled_founders FROM variant WHERE kind IN ('SNP', 'indel')"):
        if row["chromosome"] not in CHROMOSOMES: continue
        name = setOf(row)
        if name is None: left_out[row["kind"]] += 1; continue
        pools[(name, row["kind"])].append((str(row["id"]), row["chromosome"], row["position"], row["ref"], row["alt"]))
    for row in database.execute("SELECT id, chromosome, position, ref, alt, kind FROM bxd_variant WHERE class = 'differs from a sure call'"):
        if row["chromosome"] in CHROMOSOMES and "," not in row["alt"]: pools[("G", row["kind"])].append(("BXD%s" % row["id"], row["chromosome"], row["position"], row["ref"], row["alt"]))
    genome = {}
    by_chromosome, sampled, not_plain = collections.defaultdict(list), collections.Counter(), collections.Counter()
    for (name, kind), pool in sorted(pools.items()):
        pool.sort(); draw.shuffle(pool)
        wanted = 20 if TRIAL else SAMPLE[name]
        for identifier, chromosome, position, ref, alt in pool:
            if sampled[(name, kind)] >= wanted: break
            if kind == "SNP":
                if len(ref) != 1 or len(alt) != 1: not_plain[(name, kind)] += 1; continue
                first = last = position
            else:
                if chromosome not in genome:
                    with open(GENOME % chromosome, "rb") as handle: genome[chromosome] = handle.read().decode("ascii")
                position, ref, alt = step10.step2v.standard(position, ref, alt)       # the anchor base and nothing more, as step 10 writes an indel
                shape = step10.window(genome[chromosome], position, ref, alt)
                if shape is None: not_plain[(name, kind)] += 1; continue
                first, last = shape[2], shape[3]
            by_chromosome[chromosome].append((name, kind, identifier, position, ref, alt, first, last)); sampled[(name, kind)] += 1
    genome.clear()

    # ---- Step 2: the reads over each place, scored ----
    jobs = [(chromosome, sorted(places, key=lambda place: place[3]), bams) for chromosome, places in by_chromosome.items()]
    with multiprocessing.Pool(PROCESSES) as pool: results = [row for rows in pool.imap_unordered(scoreChromosome, jobs) for row in rows]

    # ---- Step 3: the tables ----
    count = collections.defaultdict(collections.Counter)
    with gzip.open(CALLS.replace(".tsv.gz", suffix + ".tsv.gz"), "wt", encoding="utf-8") as out:
        out.write("set\tkind\tid\tchromosome\tposition\tref\talt\tplace_bp\treads_fit_variant\treads_fit_reference\treads_fit_both\treads_low_mapping_quality\tcopies_dropped\tgenotype\n")
        for row in sorted(results, key=lambda r: (r[0], r[1], CHROMOSOMES.index(r[3]), r[4])):
            out.write("\t".join(str(value) for value in row) + "\n")
            count[(row[0], row[1])][row[13]] += 1; count[(row[0], row[1])]["reads"] += row[8] + row[9]
    lines = ["13a_score_2008_reads.py, run %s on %s (%s, Python %s, numpy %s, pysam %s)%s" % (datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.platform(), platform.python_version(), numpy.__version__, pysam.__version__, "; TRIAL: THESE NUMBERS ARE NOT RESULTS" if TRIAL else ""),
             "The reads of the 2008 DBA/2J mouse (step 13, %d of %d runs) scored against the reference and against the reference with the allele, at places sampled from database 5.18." % (len(bams), RUNS_EXPECTED),
             "The plan, the sets, the rule and the predictions are in the header of the step and were committed before any read was scored. Seed %d; MIN_MAPQ %d; MIN_READS %d; ERROR %s." % (SEED, MIN_MAPQ, MIN_READS, ERROR), "",
             "%-4s %-38s %-6s %9s %7s %9s | %11s %13s %11s | %9s %9s" % ("set", "what 5.18 says of DBA/2J", "kind", "in 5.18", "scored", "too few", "hom variant", "heterozygous", "hom ref", "reads", "a place")]
    with open(SUMMARY.replace(".tsv", suffix + ".tsv"), "w", encoding="utf-8") as table:
        table.write("# Written by 13a_score_2008_reads.py%s. Shares are of the places with %d or more reads that fit one sequence better.\n" % (" (TRIAL: not results)" if TRIAL else "", MIN_READS))
        table.write("set\twhat\tkind\tplaces_in_5.18\tsampled\ttoo_few_reads\thomozygous_variant\theterozygous\thomozygous_reference\tshare_homozygous_variant\tshare_heterozygous\tshare_homozygous_reference\n")
        for kind in ("SNP", "indel"):
            for name in sorted(WHAT):
                c = count[(name, kind)]; called = sum(c[g] for g in GENOTYPES); n = sum(c[g] for g in GENOTYPES) + c["too few reads"]
                shares = [c[g] / called if called else float("nan") for g in GENOTYPES]
                lines.append("%-4s %-38s %-6s %9s %7d %9d | %10.2f%% %12.2f%% %10.2f%% | %9s %9.1f" % (name, WHAT[name], kind, format(len(pools[(name, kind)]), ","), n, c["too few reads"], 100 * shares[0], 100 * shares[1], 100 * shares[2], format(c["reads"], ","), c["reads"] / max(n, 1)))
                table.write("%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.5f\t%.5f\t%.5f\n" % (name, WHAT[name], kind, len(pools[(name, kind)]), n, c["too few reads"], c[GENOTYPES[0]], c[GENOTYPES[1]], c[GENOTYPES[2]], shares[0], shares[1], shares[2]))
            lines.append("")
    lines.append("The predictions (Claude, before any read was scored):")
    for (name, kind), (which, low, high) in sorted(PREDICTED.items()):
        c = count[(name, kind)]; called = sum(c[g] for g in GENOTYPES); share = c[which] / called if called else float("nan")
        lines.append("  %-2s %-5s  %s predicted %.0f%% to %.0f%%; found %.2f%%: %s" % (name, kind, which, 100 * low, 100 * high, 100 * share, "held" if low <= share <= high else "DID NOT HOLD"))
    lines += ["", "Left out of the sets: %s SNP rows and %s indel rows of table variant (more than one alternate allele, the allele is not the one in question, or in no set);" % (format(left_out["SNP"], ","), format(left_out["indel"], ",")),
              "passed over while sampling because not a plain insertion or deletion: %s." % (", ".join("%s %s %d" % (name, kind, n) for (name, kind), n in sorted(not_plain.items())) or "none"),
              "", "Time: %.0f minutes on %d processes." % ((time.time() - started) / 60, PROCESSES)]
    with open(RUN_RECORD.replace(".txt", suffix + ".txt"), "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
