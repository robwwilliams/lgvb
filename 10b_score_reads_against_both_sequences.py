#
# 10b_score_reads_against_both_sequences.py - The same Sanger DBA/2J reads counted two ways: as they were placed, and scored against both sequences
#
# Written by Claude (Fable 5.2) for Rob Williams, 29 December 2026. Descriptive and exploratory. The model, the rule and what I
# expect were written and committed before this step was run on any read.
#
#   Why. Step 10 fetched the Sanger DBA/2J reads over indels at which the founders' callset (bcftools 1.9) gave the inbred
#   DBA/2J mouse two alleles, and over indels it was sure of. Its trial showed that the reads without the gap are the ones
#   that end at the indel. This step asks what those reads are worth as evidence, which is where a pileup caller (bcftools
#   mpileup) and a haplotype caller (GATK HaplotypeCaller) part ways.
#
#   The model.
#     Counting reads as placed (the pileup's view). Each read was put on the reference by the aligner, alone. A read placed
#     with the gap is a read of the variant. A read placed without it is a read of the reference.
#     Scoring reads against both sequences (the haplotype caller's view, in its simplest form). Two sequences are written out
#     for the place: the reference, and the reference with the indel put in. Every read, whole (its clipped bases too), is
#     compared with each, placed wherever along it the read fits best. The score is the edit distance: the fewest bases
#     that must be substituted, inserted or deleted to turn the read into a stretch of that sequence.
#         "fits the variant"      fewer edits against the sequence with the indel
#         "fits the reference"    fewer edits against the reference
#         "fits both equally"     the same number: this read cannot tell the two apart, and counts for neither
#     GATK does this with a probability model (a pair hidden Markov model) and with sequences it assembles from the reads
#     itself; here the two sequences are given, and the score is a plain count of edits.
#     The genotype rule, the same for both ways of counting. With v reads for the variant and r for the reference, and a chance
#     ERROR that any one read is wrong, the likelihood of each genotype of a diploid animal is
#         homozygous variant    (1 - ERROR)^v x ERROR^r
#         heterozygous          0.5^(v + r)
#         homozygous reference  ERROR^v x (1 - ERROR)^r
#     and the call is the most likely one. Nothing in it knows that the mouse is inbred, as nothing in bcftools or GATK does.
#     This is not bcftools's own code. How well it stands in for bcftools is checked: counted as placed, it should give
#     "heterozygous" where the callset has two alleles and "homozygous variant" where the callset is sure.
#
#   What I expect (written before the run):
#     1. Reads placed without the gap, at indels the BXD strains show to be homozygous, mostly "fit both equally" (they end
#        inside the stretch where the indel can sit) or "fit the variant" (the aligner preferred a few mismatches or a clipped
#        end to a gap). Few "fit the reference".
#     2. The rule on reads as placed reproduces the callset at most places (heterozygous at the two-allele indels, homozygous
#        at the sure ones). The same rule on scored reads calls most of the two-allele indels homozygous for the variant.
#     3. GATK's own calls for the two DBA/2J libraries of Sasani et al. 2022, at the same places, are homozygous for the variant.
#   What would speak against it: many reads that fit the reference better at the two-allele indels. Then the DBA/2J reads
#   hold real reference sequence there (a second copy of the place, a mixed sample), and scoring would not rescue the calls.
#
#   Changed after the trial on 15 indels (Claude, 29 December 2026): the reads now come from step 10's checkpoint file, which
#   holds every read with its sequence and its class, and no longer from BAM files (step 10 stopped writing them: the BAM of
#   an interrupted run is cut short). The model, the rule and the settings are unchanged.
#
#   The steps:
#     1. The indels of step 10's site table (the four indel sets from the callset, and "indel, not in the callset") and, from
#        its checkpoint file, the reads over each.
#     2. For each read that covers the base before an indel (any mapping quality; the quality is kept): what it shows as placed
#        (step 10's classes), and its edit distance to each of the two sequences, each PAD bp longer than the window on both sides.
#     3. For each indel, from the reads with mapping quality MIN_MAPQ or more: the counts both ways, and the genotype by the rule.
#
# Inputs:   UMHET3/variant_browser/doubtful_indels_sites.tsv (step 10); data/local/mgp_dba2j_reads_2026-12-29/checkpoint.jsonl and ref_cache (step 10)
# Writes:   UMHET3/variant_browser/doubtful_indels_read_scores.tsv.gz    one row per read over a sampled indel
#           UMHET3/variant_browser/doubtful_indels_site_calls.tsv        one row per sampled indel: counts and genotypes, both ways
#           UMHET3/variant_browser/doubtful_indels_scores_run_info.txt
# Run from the top of the repository:   nice -n 10 .venv/bin/python -I UMHET3/variant_browser/10b_score_reads_against_both_sequences.py
#
import collections, csv, datetime, glob, gzip, importlib.util, json, math, os, platform, time
import numpy

# ---- Settings (fixed before the first run) ---------------------------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
LOCAL = "data/local/mgp_dba2j_reads_2026-12-29"
SITES = "UMHET3/variant_browser/doubtful_indels_sites.tsv"
SCORES = "UMHET3/variant_browser/doubtful_indels_read_scores.tsv.gz"
CALLS = "UMHET3/variant_browser/doubtful_indels_site_calls.tsv"
RUN_RECORD = "UMHET3/variant_browser/doubtful_indels_scores_run_info.txt"
CHROMOSOME = "19"
MIN_MAPQ = 30                                                                          # as bcftools mpileup -q 30 in the callset
PAD = 170                                                                              # bp of sequence on each side of the window: more than the longest read
ERROR = 0.01                                                                           # the chance that one read is wrong, in the genotype rule
TRIAL = False                                                                          # True: reads the trial files of step 10 ("_trial" in their names) and writes its own with "_trial"
INDEL_SETS = ["two alleles, not in a repeat", "two alleles, in a repeat", "sure, not in a repeat", "sure, in a repeat", "indel, not in the callset"]
GENOTYPES = ["homozygous variant", "heterozygous", "homozygous reference", "no reads"]


def load(name):                                                                        # another step of this folder, as a module
    spec = importlib.util.spec_from_file_location(name.split(".")[0].replace("-", "_"), os.path.join(HERE, name))
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


step10 = load("10_reads_at_doubtful_indels.py")


# ---- The score: edit distance of a whole read to the stretch of a sequence it fits best ------------------------------------------------
def distance(read_codes, sequence_codes, places):
    """Fewest substitutions, insertions and deletions that turn the read into some stretch of the sequence (the stretch is free)."""
    previous = numpy.zeros(len(sequence_codes) + 1, dtype=numpy.int32)                  # the read may start anywhere along the sequence
    for code in read_codes:
        current = numpy.empty_like(previous)
        current[0] = previous[0] + 1
        current[1:] = numpy.minimum(previous[:-1] + (sequence_codes != code), previous[1:] + 1)
        previous = numpy.minimum.accumulate(current - places) + places                 # a base of the sequence skipped costs 1
    return int(previous.min())                                                         # and it may end anywhere


def genotype(variant_reads, reference_reads):
    if variant_reads + reference_reads == 0: return "no reads"
    likelihoods = [variant_reads * math.log10(1 - ERROR) + reference_reads * math.log10(ERROR), (variant_reads + reference_reads) * math.log10(0.5),
                   variant_reads * math.log10(ERROR) + reference_reads * math.log10(1 - ERROR)]
    return GENOTYPES[likelihoods.index(max(likelihoods))]


def main():
    started = time.time()
    suffix = "_trial" if TRIAL else ""
    with open(SITES.replace(".tsv", suffix + ".tsv"), encoding="utf-8") as handle: sites = [row for row in csv.DictReader(handle, delimiter="\t") if row["set"] in INDEL_SETS]
    checksum_path = glob.glob(os.path.join(LOCAL, "ref_cache", "*", "*", "*"))
    assert len(checksum_path) == 1, "expected the one cached chromosome of step 10, found %d files" % len(checksum_path)
    reference = step10.referenceOf(checksum_path[0])

    # Step 1: the reads over each indel, as step 10 fetched and classed them
    reads_of = {}
    with open(os.path.join(LOCAL, "checkpoint%s.jsonl" % suffix), encoding="utf-8") as handle:
        for line in handle:
            if not line.endswith("\n"): continue
            item = json.loads(line); reads_of[str(item["site"]["id"])] = item["rows"]
    n_reads = sum(len(reads_of[site["id"]]) for site in sites)

    # Steps 2 and 3
    tally, by_set, agree = collections.Counter(), collections.defaultdict(collections.Counter), collections.Counter()
    with gzip.open(SCORES.replace(".tsv.gz", suffix + ".tsv.gz"), "wt", compresslevel=6) as scores_out, open(CALLS.replace(".tsv", suffix + ".tsv"), "w", encoding="utf-8") as calls_out:
        scores_out.write("id\tset\tread_start\tread_end\tread_length\tmapping_quality\treverse\tleft_clip\tright_clip\tbases_left_of_window\tbases_right_of_window\tshows\tedits_to_reference\tedits_to_variant\tfits\tmismatches_at\tgaps\n")
        calls_out.write("set\tid\tposition\tkind\tlength_bp\twindow_bp\treads\tplaced_show_indel\tplaced_no_gap\tplaced_another_gap\tscored_fit_variant\tscored_fit_reference\tscored_fit_both\t"
                        "genotype_as_placed\tgenotype_scored\tgatk_library_1_call\tgatk_library_2_call\n")
        for site in sites:
            position, first, last, length, kind = int(site["position"]), int(site["window_first"]), int(site["window_last"]), int(site["length_bp"]), site["kind"]
            low, high = max(0, first - 1 - PAD), min(len(reference), last + PAD)        # 0-based stretch of the reference
            with_reference = reference[low:high]
            if kind == "deletion": with_variant = reference[low:position] + reference[position + length:high]
            else: with_variant = reference[low:position] + site["alt"][1:] + reference[position:high]
            assert kind == "deletion" or len(site["alt"]) - 1 == length, "an insertion whose allele was cut short: %s" % site["id"]
            codes = {name: numpy.frombuffer(text.encode("ascii"), dtype=numpy.uint8) for name, text in (("reference", with_reference), ("variant", with_variant))}
            places = {name: numpy.arange(len(value) + 1, dtype=numpy.int32) for name, value in codes.items()}
            placed, scored = collections.Counter(), collections.Counter()
            for row in reads_of[site["id"]]:
                read_codes = numpy.frombuffer(row["sequence"].encode("ascii"), dtype=numpy.uint8)
                edits = {name: distance(read_codes, codes[name], places[name]) for name in codes}
                fits = "fits the variant" if edits["variant"] < edits["reference"] else "fits the reference" if edits["reference"] < edits["variant"] else "fits both equally"
                scores_out.write("%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%d\t%d\t%s\t%s\t%s\n" % (site["id"], site["set"], row["start"], row["end"], row["length"], row["mapq"], row["reverse"], row["left_clip"],
                                 row["right_clip"], row["left_of_window"], row["right_of_window"], row["shows"], edits["reference"], edits["variant"], fits, ";".join(map(str, row["mismatches"])), row["gaps"]))
                if row["mapq"] < MIN_MAPQ: continue
                placed[row["shows"]] += 1; scored[fits] += 1
                tally[(site["set"], row["shows"], fits)] += 1
            as_placed, as_scored = genotype(placed["shows the indel"], placed["no gap"]), genotype(scored["fits the variant"], scored["fits the reference"])
            by_set[site["set"]][("placed", as_placed)] += 1; by_set[site["set"]][("scored", as_scored)] += 1; by_set[site["set"]]["indels"] += 1
            for library in ("gatk_library_1_call", "gatk_library_2_call"): by_set[site["set"]][(library, site[library] or "not in the BXD file")] += 1
            calls_out.write("%s\t%s\t%d\t%s\t%d\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%s\n" % (site["set"], site["id"], position, kind, length, site["window_bp"], sum(placed.values()), placed["shows the indel"], placed["no gap"],
                            placed["another gap here"], scored["fits the variant"], scored["fits the reference"], scored["fits both equally"], as_placed, as_scored, site["gatk_library_1_call"], site["gatk_library_2_call"]))

    lines = ["10b_score_reads_against_both_sequences.py, run %s on %s (%s, Python %s, numpy %s), %.0f seconds%s" % (
        datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.platform(), platform.python_version(), numpy.__version__, time.time() - started, "; TRIAL" if TRIAL else ""),
        "Descriptive and exploratory. The model, the genotype rule (ERROR = %s) and what was expected are in the header of the code, written before the run." % ERROR, "",
        "%d indels of step 10's site table, with %s reads over them (every mapping quality)." % (len(sites), format(n_reads, ",")), "",
        "Table 1. Reads with mapping quality %d or more over the sampled indels: what each shows as placed, by what it fits when scored against both sequences" % MIN_MAPQ]
    for name in INDEL_SETS:
        lines.append("  %s" % name)
        lines.append("    %-20s %10s %22s %22s %22s" % ("as placed", "reads", "fits the variant", "fits both equally", "fits the reference"))
        for shows in ("shows the indel", "no gap", "another gap here"):
            row = [tally[(name, shows, fits)] for fits in ("fits the variant", "fits both equally", "fits the reference")]
            total = max(sum(row), 1)
            lines.append("    %-20s %10s " % (shows, format(sum(row), ",")) + " ".join("%13s (%5.1f%%)" % (format(n, ","), 100.0 * n / total) for n in row))
    lines += ["", "Table 2. The genotype of each indel by the same rule, with reads counted as placed and with reads scored; and GATK's calls for the two DBA/2J libraries of Sasani et al. 2022"]
    for name in INDEL_SETS:
        c = by_set[name]; n = max(c["indels"], 1)
        lines.append("  %s: %d indels" % (name, c["indels"]))
        for way, label in (("placed", "reads as placed"), ("scored", "reads scored")):
            lines.append("    %-18s " % label + "; ".join("%s %d (%.1f%%)" % (g, c[(way, g)], 100.0 * c[(way, g)] / n) for g in GENOTYPES if c[(way, g)]))
        for library, label in (("gatk_library_1_call", "GATK, library 1"), ("gatk_library_2_call", "GATK, library 2")):
            lines.append("    %-18s " % label + "; ".join("%s %d (%.1f%%)" % (key[1], value, 100.0 * value / n) for key, value in sorted(c.items(), key=lambda item: -item[1] if isinstance(item[0], tuple) else 0) if isinstance(key, tuple) and key[0] == library))
    with open(RUN_RECORD.replace(".txt", suffix + ".txt"), "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
