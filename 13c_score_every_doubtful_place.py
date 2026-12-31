#
# 13c_score_every_doubtful_place.py - The reads of Rob Williams's 2008 DBA/2J mouse at every place where database 5.19 is in doubt about DBA/2J or leans on the BXD strains
#
# Plan written by Claude (Fable 5.2) for Rob Williams on 30 December 2026, AFTER the sample of step 13a and the exploratory checks of
# step 13b were seen, and committed BEFORE the full pass was run. Asked "Score every doubtful place with the 2008 reads and build
# database 5.20 from the result?", Rob Williams answered on 30 December 2026: "Yes, build 5.20". The model, the sets, the rule and
# the predictions below are Claude's. A trial (TRIAL = True) tests that the code runs; its numbers are not results.
#
#   Why a new comparison. Step 13a asked of each read which of TWO sequences it fits: the reference, or the reference with the
#   row's allele. Step 13b found where that fails. It cannot tell the row's allele from another allele of DBA/2J's at the same
#   place (86 of the 94 control indels called "variant" sat beside one), and a variant close beside the place can make half
#   the reads fit both sequences equally. A database call should not be changed on such a comparison.
#
#   The model. Each read over a place is compared with EVERY sequence that the database could mean there:
#     three backgrounds    the reference; the reference with the alleles that 5.19 is sure DBA/2J carries within PAD bases of
#                          the place; and the same with DBA/2J's doubtful alleles (two alleles, few reads) put in as well
#     each background      without and with the allele in question
#     each rival           an allele listed at the same place (in the same row, another row of table variant, or table
#                          bxd_variant) that cannot be there together with the allele in question: their changes overlap, or
#                          both are insertions or deletions and the rival starts inside the stretch within which the allele
#                          can be written (step 10's window). Each rival is put into each background in place of the allele.
#   The score of a read against a sequence is the edit distance to the stretch it fits best, as in steps 10b and 13a (here
#   computed by the edlib library, which Step 0 checks against step 13a's own numbers). A read counts
#       "with the allele"       if every sequence it fits best holds the allele
#       "without the allele"    if none of them does: "not carried" if none of them holds a rival (the place reads as the
#                               reference, or as the neighbors' alleles write it), "another allele" if all of them hold one
#       "cannot tell"           otherwise; it counts for neither side
#   A read "with the allele" that fits no sequence holding DBA/2J's sure neighbors is counted apart: the allele is then at
#   odds with a sure call beside it.
#   Reads counted as in step 13a: primary alignments with mapping quality MIN_MAPQ or more, one of each set of copies.
#   The verdict, by step 13a's genotype rule (ERROR the chance that a read is wrong; fewer than MIN_READS reads with or
#   without is "too few reads"):
#       "homozygous for the allele"   "two alleles"   and, where the reads are homozygous without the allele, by the same rule
#       among those reads: "not carried", "another allele", "not carried or another allele", or "without the allele" if
#       they do not say which. A place with more than MAX_RIVALS rivals is "not compared".
#   An allele is "alone" if no other allele that DBA/2J may carry (a sure or doubtful call, or an allele of table
#   bxd_variant) lies within NEAR bases of its place. Every table is given for all alleles and for those alone.
#
#   The sets: every row of database 5.19 on Chr 1 to 19 and X, SNPs and short indels, also rows with several alternate alleles.
#     B    made sure by the BXD strains            E1   still in doubt: two alleles
#     C    added from the BXD strains              E2   still in doubt: few reads, an alternate allele
#     G    kept apart (table bxd_variant,          E2r  still in doubt: few reads, the reference (each alternate allele is scored)
#          class "differs from a sure call")       E3   still in doubt: no call (each alternate allele is scored)
#     S    a sure call of the founders' callset that cannot be there together with an allele of the sets above
#     A, F the yardstick and the control: the places step 13a sampled (sure in the Sanger sample; DBA/2J surely reference)
#
#   Predictions (Claude, before the full pass), as shares of the places with enough reads:
#     P1  A: 97% or more "homozygous for the allele", for SNPs, and for indels that are alone (the yardstick; see the trial).
#     P2  F: 98% or more without the allele (any of the four verdicts without it), SNPs and indels. Step 13a missed this for
#         indels (96.3%); the rivals should repair it.
#     P3  B, SNPs: 95% or more "homozygous for the allele". Step 13a missed this (92.5%); the backgrounds should repair it.
#   Expected from the sample of step 13a, not predictions: C about 96% of SNPs and 94% of indels homozygous for the allele;
#   E1 about 10% of SNPs and 55% to 70% of indels; G fewer than in 13a (93% and 84%), since some will prove to be another allele.
#   If P1 or P2 fails, the method is in doubt and no call is changed.
#
#   The trial (30 December 2026, Chr 19, the first 300 alleles of each set; its numbers are not results) changed the plan in
#   two ways before the full pass. (1) P1 first read "A: 97% or more, SNPs and indels". At 14 of 98 sure indels of step
#   13a's sample the reads did not fit the allele once the neighbors' alleles were put in. Looked at one by one (four
#   places), these are changes that the founders' callset lists twice or three times in different words, each "sure": an
#   insertion and the same insertion with one base different, two bases apart; one extra A written as an insertion, as a SNP
#   and as a second insertion. Put in together they describe more than the reads show, so each alone looks unneeded. That
#   is a fault of the callset, not of the comparison, and a yardstick cannot be asked of such places: P1 for indels is now
#   asked of the alleles that are alone. (2) For the same reason the verdict once called "reference" is called "not
#   carried", and reads that fit the allele only if a sure neighbor is left out are counted (see line 5 of the rule).
#
#   What step 2zd will do with the verdicts in database 5.20. Claude's rule, fixed here before the full pass; Rob Williams can
#   overrule any line of it.
#     1. Every scored allele gets the verdict of the 2008 mouse and its read counts in new columns. Most rows change no further.
#     2. A doubtful call (E1, E2, E3) becomes a sure call of an allele whose verdict is "homozygous for the allele", unless
#        the BXD strains tested the allele and did not find it on the D haplotype (their verdict "neither" or "B"): then the
#        two sources disagree and the call stays in doubt.
#     3. A doubtful reference call (E2r) becomes a sure reference call where the verdict of every alternate allele is "not carried".
#     4. An allele kept apart (G) becomes a row of the main table where its verdict is "homozygous for the allele".
#     5. Lines 2 and 4 hold only if no allele that cannot be there together with it stays a sure call. Such an allele from the
#        founders' callset (S) loses DBA/2J's call if its own verdict is "another allele": the strains or the callset's own
#        doubtful call, and now the 2008 mouse, show the other allele (the old call is kept in call_before_fill). If its
#        verdict is anything else, or if it is a call from the BXD strains, nothing at that place changes. And they hold only
#        if at most MAX_AT_ODDS of the reads with the allele fit it only when a sure neighbor is left out: otherwise the
#        allele would be listed beside a sure call that the same reads deny.
#     6. Nothing else changes. Calls from the BXD strains (B, C) stay whatever one mouse shows: 153 strains outweigh it. A
#        two-allele call that the 2008 reads show as "not carried" stays in doubt, marked: making DBA/2J surely the reference
#        there is Rob Williams's decision (on 28 December 2026 he approved only calls that put an allele on D).
#
#   Not done here: the 5.5 million calls the Sanger sample is sure of (only S and the sample A), and so the indels that the
#   callset lists more than once; the SOLiD reads; variants that no source lists; combinations of an allele with a rival;
#   two doubtful alleles that write exactly the same sequence (neither can be told from the other, and both stay in doubt);
#   BALB/cByJ and C3H/HeJ.
#
# Reads:   <ALIGNED>/<run>.bam (step 13); data/local/founder_db/UMHET3_founder_variants_v5.19_mm10.sqlite; data/local/grcm38_ncbi/chr<N>.txt;
#          UMHET3/variant_browser/dba2j_2008_reads_site_calls.tsv.gz (step 13a: the places of A and F, and the numbers of Step 0)
# Writes (not in git):  data/local/dba2j_2008_reads/every_doubtful_place_chr<N>.tsv.gz    one row per allele scored
# Writes (in git):      UMHET3/variant_browser/dba2j_2008_every_doubtful_place_summary.tsv and dba2j_2008_every_doubtful_place_run_info.txt
# Run from the top of the repository:   nice -n 10 .venv/bin/python -I UMHET3/variant_browser/13c_score_every_doubtful_place.py
#
import bisect, collections, datetime, glob, gzip, importlib.metadata, importlib.util, math, multiprocessing, os, platform, sqlite3, sys, time
import edlib, pysam

# ---- Settings (fixed before the full pass) ---------------------------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.19_mm10.sqlite"
GENOME = "data/local/grcm38_ncbi/chr%s.txt"
ALIGNED = "/Volumes/SANDISK SSD/DBA2J_2008_reads_SRA009489/aligned_GRCm38"
RUNS_EXPECTED = 16
CHROMOSOMES = [str(n) for n in range(1, 20)] + ["X"]
STEP_13A = "UMHET3/variant_browser/dba2j_2008_reads_site_calls.tsv.gz"
PAD = 130                                                                              # bases of sequence on each side of the place: more than a read
MIN_MAPQ = 30
MIN_READS = 8                                                                          # reads with or without the allele, for a place to be called
ERROR = 0.01
MAX_RIVALS = 8
NEAR = 30                                                                              # bases: an allele with no other allele of DBA/2J this near is "alone"
MAX_AT_ODDS = 0.10                                                                     # of the reads with an allele, the share that may fit it only if a sure neighbor is left out (used by step 2zd)
LETTERS = set("ACGTN")                                                                 # an allele written with anything else (a "*", a symbol) is not scored
PROCESSES = 8                                                                          # beside another session's job and the download of the SOLiD reads
TRIAL = False                                                                          # True: Chr 19 only, the first TRIAL_PLACES of each set, files named "_trial"; its numbers are not results
TRIAL_PLACES = 300
WHAT = {"A": "yardstick: sure in the Sanger sample (13a's places)", "F": "control: DBA/2J surely reference (13a's places)", "B": "made sure by the BXD strains", "C": "added from the BXD strains",
        "E1": "still in doubt: two alleles", "E2": "still in doubt: few reads, an alternate allele", "E2r": "still in doubt: few reads, the reference", "E3": "still in doubt: no call",
        "G": "kept apart: differs from a sure call", "S": "sure in the callset, cannot be there with an allele above"}
WITHOUT = ["not carried", "another allele", "not carried or another allele", "without the allele"]
VERDICTS = ["homozygous for the allele", "two alleles"] + WITHOUT
PREDICTED = [("P1", "A", "SNP", "all", ["homozygous for the allele"], 0.97), ("P1", "A", "indel", "alone", ["homozygous for the allele"], 0.97), ("P2", "F", "SNP", "all", WITHOUT, 0.98), ("P2", "F", "indel", "all", WITHOUT, 0.98),
             ("P3", "B", "SNP", "all", ["homozygous for the allele"], 0.95)]
OUT = "data/local/dba2j_2008_reads/every_doubtful_place%s_chr%s.tsv.gz"
SUMMARY, RUN_RECORD = "UMHET3/variant_browser/dba2j_2008_every_doubtful_place_summary.tsv", "UMHET3/variant_browser/dba2j_2008_every_doubtful_place_run_info.txt"
NEAR_COLUMN = 16
COLUMNS = ["set", "table", "id", "allele_number", "kind", "chromosome", "position", "ref", "alt", "place_first", "place_last", "sequences", "rivals", "sure_rivals", "neighbors_sure", "neighbors_doubtful", "near",
           "reads_with", "reads_with_at_odds_with_a_sure_neighbor", "reads_without", "reads_not_carried", "reads_another_allele", "reads_cannot_tell", "reads_low_mapping_quality", "copies_dropped", "top_rival", "top_rival_reads", "verdict"]


def load(name):                                                                        # another step of this folder, as a module
    spec = importlib.util.spec_from_file_location(name.split(".")[0].replace("-", "_"), os.path.join(HERE, name))
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


# ---- An allele as a change to the reference ------------------------------------------------------------------------------------------
def standard(position, ref, alt):                                                      # as step 2v writes an allele: shared bases trimmed from the right, then from the left
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]: ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]: ref, alt, position = ref[1:], alt[1:], position + 1
    return position, ref, alt


def changeOf(position, ref, alt):
    """An allele in standard form as (start, end, letters): the reference's 0-based stretch [start, end) is replaced by the letters.
    Also says whether it is a plain insertion or deletion (the first base is shared and only one side is longer)."""
    if ref[0] == alt[0] and len(ref) != len(alt) and min(len(ref), len(alt)) == 1: return (position, position + len(ref) - 1, alt[1:]), True
    return (position - 1, position - 1 + len(ref), alt), False


def clash(a, b):                                                                       # can the two changes not be made together?
    if a[0] == a[1] and b[0] == b[1]: return a[0] == b[0]                              # two insertions at one point
    if a[0] == a[1]: return b[0] < a[0] < b[1]                                         # an insertion strictly inside the other change
    if b[0] == b[1]: return a[0] < b[0] < a[1]
    return a[0] < b[1] and b[0] < a[1]


def written(reference, low, high, changes):                                            # the reference's stretch [low, high) with the changes made
    parts, cursor = [], low
    for start, end, letters in sorted(changes):
        parts.append(reference[cursor:start]); parts.append(letters); cursor = end
    parts.append(reference[cursor:high])
    return "".join(parts)


def genotype(variant_reads, reference_reads, least=MIN_READS):                         # step 13a's rule
    if variant_reads + reference_reads < least or variant_reads + reference_reads == 0: return "too few reads"
    likelihoods = [variant_reads * math.log10(1 - ERROR) + reference_reads * math.log10(ERROR), (variant_reads + reference_reads) * math.log10(0.5),
                   variant_reads * math.log10(ERROR) + reference_reads * math.log10(1 - ERROR)]
    return ["homozygous variant", "heterozygous", "homozygous reference"][likelihoods.index(max(likelihoods))]


def verdictOf(reads_with, reads_without, reads_reference, reads_another):
    first = genotype(reads_with, reads_without)
    if first == "too few reads": return first
    if first == "homozygous variant": return "homozygous for the allele"
    if first == "heterozygous": return "two alleles"
    second = genotype(reads_another, reads_reference, least=0)
    return {"too few reads": "without the allele", "homozygous variant": "another allele", "heterozygous": "not carried or another allele", "homozygous reference": "not carried"}[second]


def statesOfD(ref, alts, call_D):
    """What 5.19 says of DBA/2J at a row: (state of the row, {alternate allele: "sure" or "doubtful"})."""
    if call_D == "": return "no call", {}
    if "/" in call_D: return "two alleles", {allele: "doubtful" for allele in call_D.replace("?", "").split("/") if allele in alts}
    if "?" in call_D:
        allele = call_D.replace("?", "")
        return ("few reads, reference", {}) if allele == ref else ("few reads", {allele: "doubtful"} if allele in alts else {})
    return ("sure reference", {}) if call_D == ref else ("sure", {call_D: "sure"} if call_D in alts else {})


# ---- One read against the sequences of a place ----------------------------------------------------------------------------------------
def readsOver(files, chromosome, first, last):
    """The reads over a place, as step 13a counts them: yields each read's sequence; the tally gets the reads left out."""
    tally, seen, sequences = collections.Counter(), set(), []
    for handle in files:
        for read in handle.fetch(chromosome, first - 1, last):
            if read.is_secondary or read.is_supplementary or read.is_unmapped or read.query_sequence is None: continue
            if read.mapping_quality < MIN_MAPQ: tally["low mapping quality"] += 1; continue
            key = (read.reference_start, read.is_reverse, read.next_reference_start, read.is_read1)
            if key in seen: tally["copies"] += 1; continue
            seen.add(key); sequences.append(read.query_sequence)
    return sequences, tally


def distance(read, sequence): return edlib.align(read, sequence, mode="HW", task="distance")["editDistance"]


def scorePlace(files, reference, chromosome, target, others):
    """One allele in question. target: (change, plain, first, last). others: (change, plain, position, state, key) of every other allele
    listed within the stretch. Returns the counts and the verdict."""
    change, plain, first, last = target
    low, high = max(0, first - 1 - PAD), min(len(reference), last + PAD)
    rivals, sure, doubtful, near = [], [], [], 0
    for other_change, other_plain, other_position, state, key in others:
        if other_change[0] < low or other_change[1] > high: continue
        if state != "listed" and other_change[1] >= first - 1 - NEAR and other_change[0] <= last + NEAR: near += 1
        if clash(other_change, change) or (plain and other_plain and first <= other_position <= last): rivals.append((other_change, key, state))
        elif state == "sure": sure.append(other_change)
        elif state == "doubtful": doubtful.append(other_change)
    sure_rivals = ";".join(key for _change, key, state in rivals if state == "sure")
    if len(rivals) > MAX_RIVALS: return [0, len(rivals), sure_rivals, len(sure), len(doubtful), near, 0, 0, 0, 0, 0, 0, 0, 0, "", 0, "not compared"]
    backgrounds = [[]]
    for extra in (sure, sorted(sure + doubtful)):                                       # the alleles of a background must not clash with each other: the first of two that do is kept
        taken = []
        for other_change in extra:
            if not any(clash(other_change, already) for already in taken): taken.append(other_change)
        if taken and taken not in backgrounds: backgrounds.append(taken)
    kinds = {}                                                                         # sequence -> [holds the allele, holds no rival, the rivals it may hold, holds the allele together with the sure neighbors]
    def add(sequence, holds, rival=None, beside_sure=False):
        entry = kinds.setdefault(sequence, [False, False, set(), False])
        if holds: entry[0] = True; entry[3] = entry[3] or beside_sure
        elif rival is None: entry[1] = True
        else: entry[2].add(rival)
    for background in backgrounds:
        add(written(reference, low, high, background + [change]), True, beside_sure=bool(background) or not sure)
        add(written(reference, low, high, background), False)
        for rival_change, key, _state in rivals: add(written(reference, low, high, [c for c in background if not clash(c, rival_change)] + [rival_change]), False, key)
    sequences = list(kinds)
    reads, tally = readsOver(files, chromosome, first, last)
    by_rival = collections.Counter()
    for read in reads:
        distances = [distance(read, sequence) for sequence in sequences]
        least = min(distances)
        best = [kinds[sequence] for sequence, d in zip(sequences, distances) if d == least]
        if all(entry[0] and not entry[1] for entry in best):                               # a sequence that a rival writes too is the same DNA: it holds the allele
            tally["with"] += 1
            if not any(entry[3] for entry in best): tally["at odds"] += 1
        elif any(entry[0] for entry in best): tally["cannot tell"] += 1                    # also a sequence that is the same with the allele and without it
        else:
            tally["without"] += 1
            if all(entry[1] for entry in best): tally["not carried"] += 1
            elif not any(entry[1] for entry in best):
                tally["another"] += 1
                shared = set.intersection(*(entry[2] for entry in best))
                if len(shared) == 1: by_rival[next(iter(shared))] += 1
    top = by_rival.most_common(1)
    return [len(sequences), len(rivals), sure_rivals, len(sure), len(doubtful), near, tally["with"], tally["at odds"], tally["without"], tally["not carried"], tally["another"], tally["cannot tell"], tally["low mapping quality"], tally["copies"],
            top[0][0] if top else "", top[0][1] if top else 0, verdictOf(tally["with"], tally["without"], tally["not carried"], tally["another"])]


# ---- One chromosome -------------------------------------------------------------------------------------------------------------------
def allelesOf(chromosome):
    """Every allele that 5.19 lists on a chromosome, in standard form, sorted by position: (position, change, plain, state, key, row facts)."""
    database = sqlite3.connect("file:%s?mode=ro" % DATABASE, uri=True)
    alleles = []
    for row_id, position, ref, alt, kind, call_B, call_D, confident, in_callset, source, filled in database.execute(
            "SELECT id, position, ref, alt, kind, call_B, call_D, confident, in_callset, call_d_source, filled_founders FROM variant WHERE chromosome = ? AND kind IN ('SNP', 'indel')", (chromosome,)):
        alts = alt.split(",")
        row_state, of_D = statesOfD(ref, alts, call_D)
        for number, allele in enumerate(alts, 1):
            if allele == ref or not allele or not ref or set(allele + ref) - LETTERS: continue
            p, r, a = standard(position, ref, allele)
            change, plain = changeOf(p, r, a)
            alleles.append((p, change, plain, of_D.get(allele, "listed"), "variant:%d:%d" % (row_id, number), (kind, r, a, row_state, len(alts), call_B == ref and confident == 1, in_callset, source or "", filled or "")))
    for row_id, position, ref, alt, kind, name in database.execute("SELECT id, position, ref, alt, kind, class FROM bxd_variant WHERE chromosome = ?", (chromosome,)):
        if "," in alt or alt == ref or set(alt + ref) - LETTERS: continue
        p, r, a = standard(position, ref, alt)
        change, plain = changeOf(p, r, a)
        alleles.append((p, change, plain, "strains", "bxd_variant:%d:1" % row_id, (kind, r, a, name, 1, False, 0, "", "")))
    database.close()
    alleles.sort(key=lambda allele: (allele[0], allele[4]))
    return alleles


def setOf(allele, controls):
    """The set of an allele, or None. Generalizes step 13a's sets to rows with several alternate alleles."""
    _position, _change, _plain, state, key, (kind, _r, _a, row_state, _n_alts, _b_sure, in_callset, source, filled) = allele
    if key in controls: return controls[key]
    if key.startswith("bxd_variant"): return "G" if row_state == "differs from a sure call" else None
    if row_state == "no call": return "E3"
    if row_state == "two alleles": return "E1" if state == "doubtful" else None
    if row_state == "few reads": return "E2" if state == "doubtful" else None
    if row_state == "few reads, reference": return "E2r"
    if row_state == "sure" and state == "sure":
        if in_callset == 0: return "C"
        if source == "BXD strains": return "B"
    return None


def scoreChromosome(job):
    """Scores every allele in question on one chromosome and writes its table. Returns the counts for the summary."""
    chromosome, bams, controls, suffix = job
    started = time.time()
    out_path = OUT % (suffix, chromosome)
    count = collections.defaultdict(collections.Counter)
    if os.path.exists(out_path + ".done"):                                              # a chromosome already scored is read back, not scored again
        with gzip.open(out_path, "rt") as handle:
            assert next(handle).rstrip("\n").split("\t") == COLUMNS
            for line in handle:
                f = line.rstrip("\n").split("\t"); count[(f[0], f[4], "all")][f[-1]] += 1
                if f[NEAR_COLUMN] == "0": count[(f[0], f[4], "alone")][f[-1]] += 1
        return chromosome, dict(count), 0.0
    with open(GENOME % chromosome, "rb") as handle: reference = handle.read().decode("ascii")
    step10 = load("10_reads_at_doubtful_indels.py")
    alleles = allelesOf(chromosome)
    positions = [allele[0] for allele in alleles]
    longest = max(allele[1][1] - allele[1][0] for allele in alleles)

    shapes = {}
    def shapeOf(index):                                                                # (change, plain, first, last) of an allele in question
        if index not in shapes:
            position, change, plain, _state, _key, (kind, r, a, *_rest) = alleles[index]
            shape = step10.window(reference, position, r, a) if plain else None
            shapes[index] = (change, True, shape[2], shape[3]) if shape else (change, False, change[0] + 1, max(change[1], change[0] + 1))
        return shapes[index]

    def othersOf(index, first, last):                                                  # every other allele listed within the stretch of a place
        low, high = first - 1 - PAD, last + PAD
        found = []
        for other in range(bisect.bisect_left(positions, low - longest), bisect.bisect_right(positions, high + 1)):
            if other != index: found.append((alleles[other][1], alleles[other][2], alleles[other][0], alleles[other][3], alleles[other][4]))
        return found

    # Step 1: the alleles in question, and the sure calls of the callset that cannot be there together with one of them (S)
    targets, taken = {}, collections.Counter()
    for index, allele in enumerate(alleles):
        name = setOf(allele, controls)
        if name is None or (TRIAL and taken[(name, allele[5][0])] >= TRIAL_PLACES): continue
        targets[index] = name; taken[(name, allele[5][0])] += 1
    key_index = {allele[4]: index for index, allele in enumerate(alleles)}
    for index, name in list(targets.items()):
        if name in ("A", "F"): continue
        change, plain, first, last = shapeOf(index)
        for other_change, other_plain, other_position, state, key in othersOf(index, first, last):
            if state == "sure" and key_index[key] not in targets and alleles[key_index[key]][5][6] == 1 and alleles[key_index[key]][5][7] != "BXD strains":
                if clash(other_change, change) or (plain and other_plain and first <= other_position <= last): targets[key_index[key]] = "S"

    # Step 2: the reads over each place, scored
    files = [pysam.AlignmentFile(path, "rb") for path in bams]
    with gzip.open(out_path, "wt", encoding="utf-8") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for done, index in enumerate(sorted(targets), 1):
            position, change, plain, _state, key, (kind, r, a, *_rest) = alleles[index]
            shape = shapeOf(index)
            result = scorePlace(files, reference, chromosome, shape, othersOf(index, shape[2], shape[3]))
            table, row_id, number = key.split(":")
            out.write("\t".join(str(value) for value in [targets[index], table, row_id, number, kind, chromosome, position, r, a, shape[2], shape[3]] + result) + "\n")
            count[(targets[index], kind, "all")][result[-1]] += 1
            if result[5] == 0: count[(targets[index], kind, "alone")][result[-1]] += 1
            if done % 25000 == 0: print("  Chr %-2s %9s of %9s alleles, %.0f minutes" % (chromosome, format(done, ","), format(len(targets), ","), (time.time() - started) / 60), flush=True)
    for handle in files: handle.close()
    with open(out_path + ".done", "w") as mark: mark.write("%d alleles\n" % len(targets))
    print("  Chr %-2s done: %s alleles in %.0f minutes" % (chromosome, format(len(targets), ","), (time.time() - started) / 60), flush=True)
    return chromosome, dict(count), (time.time() - started) / 60


# ---- Step 0: the check against step 13a -------------------------------------------------------------------------------------------------
def checkChromosome(job):
    """Step 13a's two-sequence comparison with this step's code, at step 13a's places of one chromosome. Returns how many places differ."""
    chromosome, places, bams = job
    with open(GENOME % chromosome, "rb") as handle: reference = handle.read().decode("ascii")
    step10 = load("10_reads_at_doubtful_indels.py")
    files = [pysam.AlignmentFile(path, "rb") for path in bams]
    differ = 0
    for kind, position, ref, alt, expected in places:
        change, plain = changeOf(position, ref, alt)
        first, last = (step10.window(reference, position, ref, alt)[2:4]) if kind == "indel" else (position, position)
        low, high = max(0, first - 1 - PAD), min(len(reference), last + PAD)
        sequences = [reference[low:high], written(reference, low, high, [change])]
        reads, tally = readsOver(files, chromosome, first, last)
        for read in reads:
            to_reference, to_variant = distance(read, sequences[0]), distance(read, sequences[1])
            tally["variant" if to_variant < to_reference else "reference" if to_reference < to_variant else "both"] += 1
        if (tally["variant"], tally["reference"], tally["both"], tally["low mapping quality"], tally["copies"]) != expected: differ += 1
    for handle in files: handle.close()
    return len(places), differ


def main():
    started = time.time()
    suffix = "_trial" if TRIAL else ""
    lines = []
    def say(text=""): lines.append(text); print(text, flush=True)
    bams = sorted(path[:-5] for path in glob.glob(ALIGNED + "/*.bam.done"))
    assert len(bams) == RUNS_EXPECTED, "%d of %d runs are placed" % (len(bams), RUNS_EXPECTED)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    say("13c_score_every_doubtful_place.py, run %s on %s (%s, Python %s, edlib %s, pysam %s)%s" % (datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.platform(), platform.python_version(),
        importlib.metadata.version("edlib"), pysam.__version__, "; TRIAL: THESE NUMBERS ARE NOT RESULTS" if TRIAL else ""))
    say("The reads of the 2008 DBA/2J mouse (step 13, %d runs) compared with every sequence that database 5.19 could mean at a place. The plan, the sets, the rule and the predictions are in the header of the step and were committed before the full pass." % len(bams))
    say("MIN_MAPQ %d; MIN_READS %d; ERROR %s; PAD %d; MAX_RIVALS %d." % (MIN_MAPQ, MIN_READS, ERROR, PAD, MAX_RIVALS))

    # ---- Step 0: this step's code must give step 13a's numbers at step 13a's places ----
    by_chromosome, controls = collections.defaultdict(list), {}
    with gzip.open(STEP_13A, "rt") as handle:
        header = next(handle).rstrip("\n").split("\t")
        for f in (dict(zip(header, line.rstrip("\n").split("\t"))) for line in handle):
            by_chromosome[f["chromosome"]].append((f["kind"], int(f["position"]), f["ref"], f["alt"], (int(f["reads_fit_variant"]), int(f["reads_fit_reference"]), int(f["reads_fit_both"]), int(f["reads_low_mapping_quality"]), int(f["copies_dropped"]))))
            if f["set"] in ("A", "F"): controls["variant:%s:1" % f["id"]] = f["set"]
    jobs = [(chromosome, places[:200] if TRIAL else places, bams) for chromosome, places in by_chromosome.items() if not TRIAL or chromosome == "19"]
    with multiprocessing.Pool(PROCESSES) as pool: checked = pool.map(checkChromosome, jobs)
    places, differ = sum(n for n, _d in checked), sum(d for _n, d in checked)
    say(); say("Step 0, the check: step 13a's two-sequence comparison done with this step's code at %s of step 13a's places: %d places differ in a count." % (format(places, ","), differ))
    assert differ == 0, "this step's code does not give step 13a's numbers"

    # ---- Steps 1 and 2, one chromosome a process ----
    chromosomes = ["19"] if TRIAL else sorted(CHROMOSOMES, key=lambda c: -os.path.getsize(GENOME % c))
    count, minutes = collections.defaultdict(collections.Counter), {}
    with multiprocessing.Pool(PROCESSES, maxtasksperchild=1) as pool:
        for chromosome, counts, took in pool.imap_unordered(scoreChromosome, [(chromosome, bams, controls, suffix) for chromosome in chromosomes]):
            minutes[chromosome] = took
            for key, verdicts in counts.items(): count[key].update(verdicts)

    # ---- Step 3: the tables ----
    assert COLUMNS[NEAR_COLUMN] == "near"
    with open(SUMMARY.replace(".tsv", suffix + ".tsv"), "w", encoding="utf-8") as table:
        table.write("# Written by 13c_score_every_doubtful_place.py%s. Shares are of the alleles with %d or more reads with or without the allele. 'alone': no other allele that DBA/2J may carry within %d bases.\n" % (" (TRIAL: not results)" if TRIAL else "", MIN_READS, NEAR))
        table.write("which\tset\twhat\tkind\talleles\ttoo_few_reads\tnot_compared\t" + "\t".join(v.replace(" ", "_") for v in VERDICTS) + "\t" + "\t".join("share_" + v.replace(" ", "_") for v in VERDICTS) + "\n")
        for which in ("all", "alone"):
            say(); say("%s:" % ("Every allele scored" if which == "all" else "The alleles that are alone (no other allele that DBA/2J may carry within %d bases)" % NEAR))
            say("%-4s %-58s %-6s %10s %9s %9s | %10s %9s %11s %9s %12s %9s" % ("set", "what 5.19 says of DBA/2J", "kind", "alleles", "too few", "not comp.", "hom allele", "two all.", "not carried", "another", "not c./other", "without"))
            for kind in ("SNP", "indel"):
                for name in WHAT:
                    c = count[(name, kind, which)]; called = sum(c[v] for v in VERDICTS); total = sum(c.values())
                    shares = [c[v] / called if called else float("nan") for v in VERDICTS]
                    say("%-4s %-58s %-6s %10s %9s %9s | %9.2f%% %8.2f%% %10.2f%% %8.2f%% %11.2f%% %8.2f%%" % ((name, WHAT[name], kind, format(total, ","), format(c["too few reads"], ","), format(c["not compared"], ",")) + tuple(100 * s for s in shares)))
                    table.write("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\n" % (which, name, WHAT[name], kind, total, c["too few reads"], c["not compared"], "\t".join(str(c[v]) for v in VERDICTS), "\t".join("%.5f" % s for s in shares)))
                say()
    say("The predictions (Claude, before the full pass):")
    for label, name, kind, which, verdicts, least in PREDICTED:
        c = count[(name, kind, which)]; called = sum(c[v] for v in VERDICTS); share = sum(c[v] for v in verdicts) / called if called else float("nan")
        say("  %s  %-2s %-5s %-6s %s: predicted %.0f%% or more; found %.2f%% of %s: %s" % (label, name, kind, "" if which == "all" else which, "homozygous for the allele" if len(verdicts) == 1 else "without the allele (four verdicts)", 100 * least, 100 * share, format(called, ","), "held" if share >= least else "DID NOT HOLD"))

    # ---- Step 4: step 13a's genotype against this step's verdict, at step 13a's places ----
    then = {}
    with gzip.open(STEP_13A, "rt") as handle:
        header = next(handle).rstrip("\n").split("\t")
        for f in (dict(zip(header, line.rstrip("\n").split("\t"))) for line in handle): then[("bxd_variant", f["id"][3:]) if f["id"].startswith("BXD") else ("variant", f["id"])] = (f["set"], f["kind"], f["genotype"])
    cross = collections.Counter()
    for chromosome in chromosomes:
        with gzip.open(OUT % (suffix, chromosome), "rt") as handle:
            next(handle)
            for f in (line.rstrip("\n").split("\t") for line in handle):
                if (f[1], f[2]) in then and f[3] == "1": cross[then[(f[1], f[2])] + (f[-1],)] += 1
    say(); say("Step 13a's genotype (two sequences) against this step's verdict, at the places of step 13a's sample that this step scored:")
    for (name, kind, genotype_then, verdict_now), n in sorted(cross.items()): say("  %-3s %-6s %-22s -> %-32s %7s" % (name, kind, genotype_then, verdict_now, format(n, ",")))
    say(); say("Minutes a chromosome (0 = read back from an earlier run): %s" % ", ".join("%s %.0f" % (chromosome, minutes[chromosome]) for chromosome in sorted(minutes, key=lambda c: CHROMOSOMES.index(c))))
    say("Time: %.0f minutes on %d processes." % ((time.time() - started) / 60, PROCESSES))
    with open(RUN_RECORD.replace(".txt", suffix + ".txt"), "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
