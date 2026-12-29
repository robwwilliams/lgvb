#
# 2w_add_bxd_strain_evidence.py - Step 2w of the founder variant database: version 5.17, with what the sequenced BXD strains say about DBA/2J
#
# Written by Claude (Fable 5.2) for Rob Williams, 28 December 2026. Rob, on the tables of step 2v and the question whether to build
# version 5.17 "with the strict 'on D' calls made sure and the new variants added": "Yes. Great work. This is a more robust analysis."
# The plan below was fixed and committed before this step ran.
#
#   The model is step 2v's. A variant that DBA/2J (D) carried when the BXD family was founded is homozygous in the strains that have the
#   D haplotype at that place and absent from the strains that have the B haplotype. Step 2v gave every allele of the BXD calls of
#   Sasani et al. 2022 a verdict by that rule. The verdict "D" is the strict one: homozygous in at least 90% of 20 or more samples with
#   the D haplotype there, and reference in at least 90% of 20 or more with B.
#
#   What this step writes, in both databases (mm10 and GRCm39), which are copies of version 5.16:
#   1. For every SNP and short indel of the table variant, the strains' verdict (column bxd_strains, in the words of step 2v) and the counts
#      it rests on: bxd_d_samples, bxd_d_homozygous, bxd_d_heterozygous (samples with the D haplotype there: called, homozygous for the
#      allele, heterozygous) and bxd_b_samples, bxd_b_reference (samples with the B haplotype: called, reference).
#   2. DBA/2J's call made sure, where an allele of the row has the verdict "D":
#        - D was called with two alleles, on fewer than 5 reads, or not at all: its call becomes that allele.
#        - D was called as the reference, surely: its call changes only if the two DBA/2J libraries of the BXD calls are homozygous for the
#          allele too (or one is and the other has no call). Otherwise the row is left as it is, and counted.
#        - D was called, surely, with another allele of the row: left as it is, and counted.
#      Each changed row says so: filled_founders gains D, call_before_fill keeps the old call, call_d_source is "BXD strains". The columns
#      that follow from the calls (confident, pattern, alleles, mother_differs, father_differs) are worked out again by step 2's rule.
#      Added after the trial on Chr 19: a row whose call is set also takes the verdict and the counts of the allele it was set to. Step 2v
#      judged only the alleles D was called with, so where the strains place another allele of the row on D, the row had the verdict of
#      the wrong allele, or none.
#      No other verdict changes a call. "D, with heterozygous calls", "another allele here is on D" and the rest are there to read.
#      A sure call that the strains do not bear out is left too.
#   3. A new table, bxd_variant: every allele with the verdict "D" that no row of variant holds, if it is a SNP or an indel under 50 bp.
#      The founders' callset has nothing there, so only C57BL/6J (the reference) and DBA/2J are known; BALB/cByJ and C3H/HeJ are not.
#      The two callers often write one change in a repeat as two different indels a few bases apart. So a new indel within NEARBY_BP of
#      an indel of variant at which D is called with another allele than the reference is kept, but marked with that row's id
#      (near_variant_id) and not counted as new.
#      Each row is annotated as the rows of variant are, by the code of the steps that annotated them: the effect on the gene (step 2),
#      phyloP and SIFT (step 2c), segmental duplication (step 2d), rs numbers (step 2h), tandem repeat (step 2m), the BXD repeat it lies in
#      (step 2n), and its place on GRCm39 (step 6: both chain files, the allele written on GRCm39's strand, the reference allele compared
#      with GRCm39's sequence). In the GRCm39 database a row that cannot be moved goes to not_lifted.
#   The check, read before the result: the same annotation code is run on CHECK_ROWS rows that are already in the database, chosen by a
#   fixed seed (among them missense changes, repeat indels, and rows where GRCm39 holds mm10 on the opposite strand). It must give back
#   what the database holds for them.
#   Not done here: the haplotype bins and blocks are counted again by steps 3, 2s, 2p and 2e, which follow this one.
#
# Inputs (not in git):  the two databases of version 5.16; data/local/sasani2022/derived/ (step 2v); the reference files of steps 2, 2c,
#                       2h and 6 (Ensembl 102 gene models, the VEP cache, UCSC's phyloP, EVA release 9, the chain files, mm39.2bit)
# Writes (not in git):  the two databases of version 5.17
# Writes (in git):      UMHET3/variant_browser/bxd_strain_evidence_run_info.txt
# Run from the top of the repository:   nice -n 10 .venv/bin/python -I UMHET3/variant_browser/2w_add_bxd_strain_evidence.py   (about 40 minutes)
#
import bisect, collections, datetime, gzip, importlib.util, os, platform, random, shutil, sqlite3, sys, time
import numpy

# ---- Settings (fixed before the first run) ---------------------------------------------------------------------------------------------
HERE = "UMHET3/variant_browser"
FROM = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.16_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.16_mm39.sqlite"}
TO = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.17_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.17_mm39.sqlite"}
DERIVED = "data/local/sasani2022/derived"                                              # step 2v's files, one pair per chromosome
RUN_INFO = HERE + "/bxd_strain_evidence_run_info.txt"
VERSION = "5.17"
CHROMOSOMES = [str(number) for number in range(1, 20)] + ["X"]
ONLY = None                                                                            # for a trial, e.g. ["19"]: only these chromosomes, and the databases get "_trial" in their names
STRICT = "D"                                                                           # the verdict that makes a call sure and a new row
LONGEST_ALLELE = 59                                                                    # step 2v's files cut alleles at 60 letters; one that long may be cut short, so it is left out
LARGEST_INDEL = 49                                                                     # bp gained or lost; the database's short indels are under 50 bp
NEARBY_BP = 10                                                                         # as in step 2v: a new indel this near an indel of the database is probably the same change
CHECK_ROWS = {"any row": 1500, "missense": 500, "indel in a tandem repeat": 500, "where GRCm39 holds the opposite strand": 300}
SEED = 20261228
LIBRARY_WORDS = ["reference", "heterozygous", "homozygous", "another allele", "no call"]


def load(name):                                                                        # another step of this folder, as a module
    spec = importlib.util.spec_from_file_location(name.split(".")[0].replace("-", "_"), os.path.join(HERE, name))
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


step2, step2c, step2h, step6, step2v = (load(name) for name in ("2_build_database.py", "2c_add_impact_scores.py", "2h_add_variant_ids.py", "6_lift_to_grcm39.py", "2v_bxd_strains_judge_d_calls.py"))
notes = []


def say(text=""):
    print(text, flush=True); notes.append(text)


# ---- Step 2m's four functions, copied (step 2m runs when it is read, so it cannot be loaded) ----------------------------------------------
MIN_COPIES = {1: 6, 2: 4, 3: 3, 4: 3, 5: 3, 6: 3}
LONGEST_STR_UNIT = 6
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def shortestPeriod(sequence):
    for period in range(1, len(sequence) + 1):
        if len(sequence) % period == 0 and sequence[:period] * (len(sequence) // period) == sequence: return sequence[:period]


def motifOf(unit):
    other = unit.translate(COMPLEMENT)[::-1]
    return min(s[i:] + s[:i] for s in (unit, other) for i in range(len(s)))


def changedStretch(ref, alt):
    if alt in ("*", "") or alt.startswith("<"): return None
    start = 0
    while start < min(len(ref), len(alt)) and ref[start] == alt[start]: start += 1
    end = 0
    while end < min(len(ref), len(alt)) - start and ref[-1 - end] == alt[-1 - end]: end += 1
    gained, lost = alt[start:len(alt) - end], ref[start:len(ref) - end]
    if gained and lost: return None
    return start, gained or lost


def copiesAround(genome, at, unit):
    period, after, before = len(unit), 0, 0
    while genome[at + after * period: at + (after + 1) * period] == unit: after += 1
    while at - (before + 1) * period >= 0 and genome[at - (before + 1) * period: at - before * period] == unit: before += 1
    return before + after


def repeatOf(genome, position, ref, alt):
    best = None
    for one in alt.split(","):
        changed = changedStretch(ref, one)
        if not changed: continue
        offset, stretch = changed
        unit = shortestPeriod(stretch)
        copies = copiesAround(genome, position - 1 + offset, unit.encode())
        kind = "STR" if len(unit) <= LONGEST_STR_UNIT and copies >= MIN_COPIES[len(unit)] else "VNTR" if len(unit) > LONGEST_STR_UNIT and copies >= 2 else None
        if kind and (best is None or copies > best[1]): best = (unit, copies, kind)
    return best


# ---- Step 1. What the strains say, chromosome by chromosome -------------------------------------------------------------------------------
def sure(call): return bool(call) and "?" not in call and "/" not in call


def derived(c, b, h, d, call_6nj):                                                     # step 2's rule: (confident, pattern, alleles, mother_differs, father_differs)
    if not (sure(c) and sure(h) and sure(d)) or "/" in (call_6nj or ""): return 0, None, None, None, None
    numbered = {}
    pattern = "".join(str(numbered.setdefault(allele, len(numbered))) for allele in (c, b, h, d))
    return 1, pattern, len(numbered), int(c != b), int(h != d)


def oneChromosome(chromosome, mm10, counts):
    """(promotions, new alleles) of one chromosome. A promotion: (variant id, which of the row's other alleles, counted from 0, that allele's counts)."""
    strict, cut = {}, 0
    with gzip.open(os.path.join(DERIVED, "bxd_alleles_chr%s.tsv.gz" % chromosome), "rt") as handle:
        assert next(handle).startswith("position\tref\talt\tverdict\tanchor\thom_D\thet_D\tref_D\tother_D\thom_B\thet_B\tref_B\tother_B\tC57BL6J_library_1\tC57BL6J_library_2\tDBA2J_library_1\tDBA2J_library_2")
        for line in handle:
            field = line.rstrip("\n").split("\t")
            if field[3] != STRICT: continue
            if len(field[1]) > LONGEST_ALLELE or len(field[2]) > LONGEST_ALLELE: cut += 1; continue
            strict[(int(field[0]), field[1], field[2])] = tuple(int(value) for value in field[5:17])
    counts["alleles with the verdict D"] += len(strict)
    counts["alleles with the verdict D left out because step 2v's file may have cut them short"] += cut
    in_database, promotions, d_indels = set(), [], []                                 # d_indels: (place, id) of the database's indels at which D is called with another allele
    for variant, position, ref, alt, kind, call_c, call_b, call_h, call_d, call_6nj in mm10.execute(
            "SELECT id, position, ref, alt, kind, call_C, call_B, call_H, call_D, call_6NJ FROM variant WHERE chromosome = ? AND kind IN ('SNP', 'indel')", (chromosome,)):
        alleles = alt.split(",")
        keys = [step2v.standard(position, ref, allele) for allele in alleles]
        in_database.update(keys)
        if kind == "indel" and call_d and call_d.replace("?", "") != call_b: d_indels += [(key[0], variant) for key in keys]
        on_d = [index for index, key in enumerate(keys) if key in strict]
        if not on_d: continue
        if len(on_d) > 1: counts["rows with two alleles on D: left as they are"] += 1; continue
        allele, state = alleles[on_d[0]], step2v.D_STATES[step2v.stateOfD(call_d, call_b)]
        if call_d == allele: counts["%s rows whose sure call the strains bear out" % kind] += 1; continue
        if state == "sure, differs from B": counts["%s rows where D is surely called with another allele: left as they are" % kind] += 1; continue
        if state == "sure, same as B":
            libraries = sorted(strict[keys[on_d[0]]][10:12])
            if libraries not in ([2, 2], [2, 4]): counts["%s rows where D is surely the reference and the DBA/2J libraries of the BXD calls do not both carry the allele: left as they are" % kind] += 1; continue
        promotions.append((variant, on_d[0], strict[keys[on_d[0]]][:8]))
        counts["%s rows made sure for D, where D was: %s" % (kind, state)] += 1
    d_indels.sort()
    def near(key):                                                                     # the id of the nearest such indel within NEARBY_BP, for a new indel
        if len(key[1]) == 1 and len(key[2]) == 1: return None
        at = bisect.bisect_left(d_indels, (key[0], 0))
        close = [(abs(place - key[0]), variant) for place, variant in d_indels[max(0, at - 1):at + 1] if abs(place - key[0]) <= NEARBY_BP]
        return min(close)[1] if close else None
    new = [(chromosome,) + key + strict[key] + (near(key),) for key in sorted(strict) if key not in in_database and abs(len(key[2]) - len(key[1])) <= LARGEST_INDEL]
    counts["alleles on D in no row of the database, 50 bp or more: left out (the database keeps large variants in another table)"] += sum(
        1 for key in strict if key not in in_database and abs(len(key[2]) - len(key[1])) > LARGEST_INDEL)
    return promotions, new


# ---- Step 2. The annotation of rows, by the code of the steps that annotated the database ---------------------------------------------------
class Annotator:
    def __init__(self, mm10):
        began = time.time()
        genes, transcripts = step2.readGeneModels()
        sequences = step2.readCodingSequences()
        for _, transcript in transcripts.values(): step2.finishTranscript(transcript, sequences)
        self.exon_union, self.transcript_index, self.gene_index = step2.buildIndexes(genes, transcripts)
        self.forward, self.backward = step6.readChains(step6.FORWARD_CHAIN), step6.readChains(step6.BACKWARD_CHAIN)
        self.genome_index = step6.readTwoBitIndex(step6.GENOME)
        self.duplications, self.repeats = collections.defaultdict(list), collections.defaultdict(list)
        for chromosome, start, end in mm10.execute("SELECT chromosome, start, end FROM segmental_duplication ORDER BY chromosome, start"): self.duplications[chromosome].append((start, end))
        for chromosome, repeat, start, end in mm10.execute("SELECT chromosome, id, start, end FROM bxd_str ORDER BY chromosome, start"): self.repeats[chromosome].append((repeat, start, end))
        say("Gene models, chain files and tables read (%.0f s)" % (time.time() - began))

    def geneEffect(self, chromosome, position, ref, alt):                              # step 2, for a row with one other allele
        effects = step2.effectsOfAllele(chromosome, position, ref, alt, self.exon_union, self.transcript_index, self.gene_index)
        if effects[0][0] >= step2.INTRON:
            return {"symbol": effects[0][1], "gene_id": effects[0][2], "transcript": None, "exon": None, "domain": "Intron" if effects[0][0] == step2.INTRON else "Intergenic",
                    "function": "", "detail": "", "residue": None, "transcripts_touched": 0, "agrees_with_ensembl": None}
        touched, agrees = set(), None
        for _, _, _, _, _, _, effect, transcript in effects:
            touched.add(transcript.id)
            if effect[6] is not None: agrees = effect[6] if agrees is None else (agrees and effect[6])
        effect, transcript = effects[0][6], effects[0][7]
        return {"symbol": transcript.symbol, "gene_id": transcript.gene, "transcript": transcript.id, "exon": effect[4], "domain": effect[1], "function": effect[2], "detail": effect[3],
                "residue": effect[5], "transcripts_touched": len(touched), "agrees_with_ensembl": None if agrees is None else int(agrees)}

    def lift(self, chromosome, position, ref_length):                                  # step 6, 3a: (chromosome, position, strand) on GRCm39, or the reason there is none
        block = step6.blockAt(self.forward, chromosome, position)
        if block is None: return None, "no aligned base in GRCm39"
        if position - 1 + ref_length > block[1]: return None, "its reference allele crosses the edge of an aligned block"
        to_chromosome, first, strand = step6.liftInBlock(block, position)
        last = step6.liftInBlock(block, position + ref_length - 1)[1]
        if to_chromosome not in CHROMOSOMES: return None, "lands outside chromosomes 1 to 19 and X"
        if step6.liftPoint(self.backward, to_chromosome, first) != (chromosome, position, strand): return None, "does not map back to the same mm10 position"
        if ref_length > 1 and step6.liftPoint(self.backward, to_chromosome, last) != (chromosome, position + ref_length - 1, strand): return None, "does not map back to the same mm10 position"
        return (to_chromosome, min(first, last), strand), None

    def annotate(self, rows):
        """rows: dicts with id, chromosome, position, ref, alt, kind (mm10). Adds every annotation to each dict."""
        began = time.time()
        scratch = sqlite3.connect(":memory:")                                          # steps 2c and 2h read their rows from a table named variant
        scratch.executescript("CREATE TABLE variant (id INTEGER PRIMARY KEY, chromosome TEXT, position INTEGER, ref TEXT, alt TEXT, kind TEXT, transcript TEXT, residue INTEGER, detail TEXT, function TEXT);"
                              "CREATE TABLE structural_variant (id INTEGER PRIMARY KEY, chromosome TEXT, kind TEXT, start INTEGER, end INTEGER);"
                              "CREATE INDEX by_chromosome ON variant (chromosome);")
        for row in rows:
            row.update(self.geneEffect(row["chromosome"], row["position"], row["ref"], row["alt"]))
            regions = self.duplications[row["chromosome"]]                               # step 2d: inside a duplicated region
            at = bisect.bisect_right(regions, (row["position"], float("inf"))) - 1
            row["in_duplication"] = int(any(start <= row["position"] <= end for start, end in regions[max(0, at - 2):at + 1]))
            row["bxd_str_id"] = None
            if row["kind"] == "indel":                                                  # step 2n: the last repeat that starts at or before the indel's first base
                spans = self.repeats[row["chromosome"]]
                low, high = 0, len(spans)
                while low < high:
                    middle = (low + high) // 2
                    if spans[middle][1] <= row["position"] + 1: low = middle + 1
                    else: high = middle
                if low and spans[low - 1][2] >= row["position"]: row["bxd_str_id"] = spans[low - 1][0]
            scratch.execute("INSERT INTO variant VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", (row["id"], row["chromosome"], row["position"], row["ref"], row["alt"], row["kind"],
                                                                                         row["transcript"], row["residue"], row["detail"], row["function"]))
        say("  effect on the gene, duplications and BXD repeats: %d rows (%.0f s)" % (len(rows), time.time() - began))
        by_id = {row["id"]: row for row in rows}
        for row in rows: row.update({"phylop": None, "sift_score": None, "sift": None, "rsid": None})
        for variant, (score, prediction) in step2c.siftScores(scratch).items(): by_id[variant].update({"sift_score": score, "sift": "%.2f %s" % (score, prediction)})
        say("  SIFT (%.0f s)" % (time.time() - began))
        for value, variant in step2c.phylopScores(scratch)[0]: by_id[variant]["phylop"] = value
        say("  phyloP (%.0f s)" % (time.time() - began))
        found, _, _ = step2h.matchRsNumbers(scratch, collections.Counter())
        for variant, numbers in found.items(): by_id[variant]["rsid"] = ",".join(sorted(numbers, key=lambda name: int(name[2:])))
        say("  rs numbers (%.0f s)" % (time.time() - began))
        on_grcm39 = collections.defaultdict(list)                                       # step 6: the place on GRCm39, then the allele on its strand and the reference compared
        for row in rows:
            place, reason = self.lift(row["chromosome"], row["position"], len(row["ref"]))
            row.update({"grcm39_chromosome": None, "grcm39_position": None, "grcm39_strand": None, "grcm39_ref": None, "grcm39_alt": None, "grcm39_differs": None, "grcm39_base": None,
                        "not_lifted": reason, "repeat_unit": None, "repeat_copies": None, "repeat_motif": None, "repeat_class": None})
            if place: row.update({"grcm39_chromosome": place[0], "grcm39_position": place[1], "grcm39_strand": place[2]}); on_grcm39[place[0]].append(row)
        for chromosome in sorted(on_grcm39):
            sequence = step6.chromosomeSequence(step6.GENOME, self.genome_index["chr" + chromosome])
            for row in on_grcm39[chromosome]:
                position, names = row["grcm39_position"], [row["ref"], row["alt"]]
                if row["grcm39_strand"] == "-":
                    names = [step6.onOtherStrand(name) for name in names]
                    if row["kind"] != "SNP" and sequence[position - 1:position - 1 + len(names[0])] == names[0].upper().encode("ascii"):
                        position, names = step6.leftAligned(sequence, position, names)
                here = sequence[position - 1:position - 1 + len(names[0])]
                differs = here != names[0].upper().encode("ascii")
                row.update({"grcm39_position": position, "grcm39_ref": names[0], "grcm39_alt": names[1], "grcm39_differs": int(differs), "grcm39_base": here.decode("ascii") if differs else None})
                if row["kind"] == "indel" and not differs:                               # step 2m: the tandem repeat the indel changes, counted on GRCm39
                    repeat = repeatOf(sequence, position, names[0].upper(), names[1].upper())
                    if repeat: row.update({"repeat_unit": repeat[0], "repeat_copies": repeat[1], "repeat_motif": motifOf(repeat[0]), "repeat_class": repeat[2]})
            del sequence
        say("  GRCm39 and tandem repeats (%.0f s)" % (time.time() - began))
        return rows


def checkRows(mm10, grcm39):                                                           # rows already in the database, by a fixed seed: (id, chromosome, position, ref, alt, kind)
    chosen, picker = {}, random.Random(SEED)
    wanted = {"any row": "1", "missense": "function = 'Nonsynonymous'", "indel in a tandem repeat": "repeat_class IS NOT NULL", "where GRCm39 holds the opposite strand": "chromosome = '14' AND position < 19400000"}
    for what, condition in wanted.items():
        lowest, highest = mm10.execute("SELECT MIN(id), MAX(id) FROM variant WHERE " + condition).fetchone()
        found = 0
        while found < CHECK_ROWS[what]:
            row = mm10.execute("SELECT id, chromosome, position, ref, alt, kind FROM variant WHERE id >= ? AND alt NOT LIKE '%%,%%' AND kind IN ('SNP', 'indel') AND %s ORDER BY id LIMIT 1" % condition,
                               (picker.randrange(lowest, highest + 1),)).fetchone()
            if row and row[0] not in chosen: chosen[row[0]] = row; found += 1
    return list(chosen.values())


# ---- Step 3. Everything, in order -------------------------------------------------------------------------------------------------------
def main():
    started = time.time()
    to = {assembly: path.replace(".sqlite", "_trial.sqlite") if ONLY else path for assembly, path in TO.items()}
    chromosomes = ONLY or CHROMOSOMES
    say("2w_add_bxd_strain_evidence.py: database version %s%s" % (VERSION, " (TRIAL on %s)" % ", ".join(ONLY) if ONLY else ""))
    say("Run on %s on %s, Python %s, SQLite %s, numpy %s" % (datetime.datetime.now().strftime("%d %B %Y %H:%M"), platform.node().split(".")[0], platform.python_version(), sqlite3.sqlite_version, numpy.__version__))
    say()
    for assembly in ("mm10", "mm39"): shutil.copyfile(FROM[assembly], to[assembly])
    mm10, grcm39 = sqlite3.connect(to["mm10"]), sqlite3.connect(to["mm39"])
    for database in (mm10, grcm39): database.execute("PRAGMA journal_mode = OFF"); database.execute("PRAGMA synchronous = OFF")   # copies: if the run stops, they are made again
    assert mm10.execute("SELECT value FROM source WHERE item = 'database version'").fetchone()[0] == "5.16"
    census = "SELECT kind, SUM(call_D <> '' AND replace(call_D, '?', '') <> call_B), SUM(call_D <> '' AND call_D NOT LIKE '%?%' AND call_D NOT LIKE '%/%' AND call_D <> call_B), SUM(confident) FROM variant WHERE kind IN ('SNP', 'indel') GROUP BY kind"
    before = {kind: rest for kind, *rest in mm10.execute(census)}

    # ---- 3a. The strains' verdicts, the calls to make sure, and the new alleles
    counts, promotions, new = collections.Counter(), [], []
    for chromosome in chromosomes:
        promoted, fresh = oneChromosome(chromosome, mm10, counts)
        promotions += promoted; new += fresh
        say("Chr %-2s: %7d calls to make sure, %7d new alleles (%.0f s)" % (chromosome, len(promoted), len(fresh), time.time() - started))

    # ---- 3b. The annotation: the check rows first, then the new alleles
    annotator = Annotator(mm10)
    check = [dict(zip(("id", "chromosome", "position", "ref", "alt", "kind"), row)) for row in checkRows(mm10, grcm39)]
    new_rows = [{"id": -(number + 1), "chromosome": row[0], "position": row[1], "ref": row[2], "alt": row[3], "kind": "SNP" if len(row[2]) == 1 and len(row[3]) == 1 else "indel", "counts": row[4:16], "near_variant_id": row[16]}
                for number, row in enumerate(new)]                                     # negative ids here, so that the two sets cannot be confused
    say("Annotating %d rows already in the database (the check) and %d new alleles" % (len(check), len(new_rows)))
    annotator.annotate(check + new_rows)
    say()
    say("THE CHECK: the annotation code against what the database holds for %d rows already in it" % len(check))
    columns = ["symbol", "gene_id", "transcript", "exon", "domain", "function", "detail", "residue", "transcripts_touched", "agrees_with_ensembl", "phylop", "sift_score", "sift", "in_duplication",
               "rsid", "bxd_str_id", "repeat_unit", "repeat_copies", "repeat_motif", "repeat_class"]
    wrong = collections.Counter()
    for row in check:
        held = mm10.execute("SELECT %s FROM variant WHERE id = ?" % ", ".join(columns), (row["id"],)).fetchone()
        for column, value in zip(columns, held):
            if column in ("repeat_unit", "repeat_copies", "repeat_motif", "repeat_class") and row["not_lifted"]: continue    # counted on GRCm39, so none for a row that is not there
            if (value or None if column in ("function", "detail", "symbol", "gene_id") else value) != (row[column] or None if column in ("function", "detail", "symbol", "gene_id") else row[column]): wrong[column] += 1
        there = grcm39.execute("SELECT chromosome, position, ref, alt, grcm39_differs, grcm39_base FROM variant WHERE id = ?", (row["id"],)).fetchone()
        ours = None if row["not_lifted"] else (row["grcm39_chromosome"], row["grcm39_position"], row["grcm39_ref"], row["grcm39_alt"], row["grcm39_differs"], row["grcm39_base"])
        if there != ours: wrong["place and alleles on GRCm39"] += 1
    for column in columns + ["place and alleles on GRCm39"]: say("  %-28s %s" % (column, "the same in all" if not wrong[column] else "DIFFERS in %d rows" % wrong[column]))
    say("  rows of the check on GRCm39's opposite strand: %d; not moved to GRCm39: %d; with SIFT: %d; with an rs number: %d; in a tandem repeat: %d" % (
        sum(1 for row in check if row["grcm39_strand"] == "-"), sum(1 for row in check if row["not_lifted"]), sum(1 for row in check if row["sift"]), sum(1 for row in check if row["rsid"]),
        sum(1 for row in check if row["repeat_class"])))
    if any(wrong.values()): sys.exit("STOPPED: the annotation code does not give back what the database holds. Nothing useful was written.")

    # ---- 3c. Write: the verdict of every row, the calls made sure, the new table
    for assembly, database in (("mm10", mm10), ("mm39", grcm39)):
        for column, kind in (("bxd_strains", "TEXT"), ("bxd_d_samples", "INTEGER"), ("bxd_d_homozygous", "INTEGER"), ("bxd_d_heterozygous", "INTEGER"), ("bxd_b_samples", "INTEGER"),
                             ("bxd_b_reference", "INTEGER"), ("call_d_source", "TEXT")):
            database.execute("ALTER TABLE variant ADD COLUMN %s %s" % (column, kind))
        for chromosome in chromosomes:
            with gzip.open(os.path.join(DERIVED, "database_rows_chr%s.tsv.gz" % chromosome), "rt") as handle:
                assert next(handle) == "id\tposition\tkind\td_state\tverdict\ttested\tn_D\thom_D\thet_D\tref_D\tn_B\thom_B\thet_B\tref_B\n"
                number = lambda text: int(text) if text else None
                database.executemany("UPDATE variant SET bxd_strains = ?, bxd_d_samples = ?, bxd_d_homozygous = ?, bxd_d_heterozygous = ?, bxd_b_samples = ?, bxd_b_reference = ? WHERE id = ?",
                                     ((f[4], number(f[6]), number(f[7]), number(f[8]), number(f[10]), number(f[13]), int(f[0])) for f in (line.rstrip("\n").split("\t") for line in handle)))
        made, absent = 0, 0
        for variant, which, (hom_d, het_d, ref_d, other_d, hom_b, het_b, ref_b, other_b) in promotions:
            row = database.execute("SELECT alt, call_C, call_B, call_H, call_D, call_6NJ, filled_founders, call_before_fill FROM variant WHERE id = ?", (variant,)).fetchone()
            if row is None: absent += 1; continue                                       # the GRCm39 database lacks the rows that could not be moved
            alt, c, b, h, d, call_6nj, filled, kept = row
            allele = alt.split(",")[which]
            confident, pattern, alleles, mother, father = derived(c, b, h, allele, call_6nj)
            database.execute("UPDATE variant SET call_D = ?, confident = ?, pattern = ?, alleles = ?, mother_differs = ?, father_differs = ?, filled_founders = ?, call_before_fill = ?, call_d_source = 'BXD strains', "
                             "bxd_strains = ?, bxd_d_samples = ?, bxd_d_homozygous = ?, bxd_d_heterozygous = ?, bxd_b_samples = ?, bxd_b_reference = ? WHERE id = ?",
                             (allele, confident, pattern, alleles, mother, father, "+".join(filter(None, [filled, "D"])), "; ".join(filter(None, [kept, "D:%s" % (d or "no call")])),
                              STRICT, hom_d + het_d + ref_d + other_d, hom_d, het_d, hom_b + het_b + ref_b + other_b, ref_b, variant))
            made += 1
        say("%s: DBA/2J's call made sure in %d rows%s" % (assembly, made, "; %d more are rows this database does not hold" % absent if absent else ""))

        database.execute("CREATE TABLE bxd_variant (id INTEGER PRIMARY KEY, chromosome TEXT, position INTEGER, ref TEXT, alt TEXT, kind TEXT, call_B TEXT, call_D TEXT, "
                         "d_samples INTEGER, d_homozygous INTEGER, d_heterozygous INTEGER, b_samples INTEGER, b_reference INTEGER, "
                         "dba2j_library_1 TEXT, dba2j_library_2 TEXT, c57bl6j_library_1 TEXT, c57bl6j_library_2 TEXT, "
                         "symbol TEXT, gene_id TEXT, transcript TEXT, exon INTEGER, domain TEXT, function TEXT, detail TEXT, residue INTEGER, transcripts_touched INTEGER, agrees_with_ensembl INTEGER, "
                         "phylop REAL, sift_score REAL, sift TEXT, in_duplication INTEGER, rsid TEXT, repeat_unit TEXT, repeat_copies INTEGER, repeat_motif TEXT, repeat_class TEXT, bxd_str_id INTEGER, near_variant_id INTEGER, "
                         + ("grcm39_chromosome TEXT, grcm39_position INTEGER, grcm39_strand TEXT, grcm39_differs INTEGER, grcm39_base TEXT)" if assembly == "mm10" else
                            "grcm39_differs INTEGER, grcm39_base TEXT, mm10_chromosome TEXT, mm10_position INTEGER)"))
        written, left = [], []
        for number, row in enumerate(new_rows, 1):
            hom_d, het_d, ref_d, other_d, hom_b, het_b, ref_b, other_b, b6_1, b6_2, d2_1, d2_2 = row["counts"]
            shared = (hom_d + het_d + ref_d + other_d, hom_d, het_d, hom_b + het_b + ref_b + other_b, ref_b, LIBRARY_WORDS[d2_1], LIBRARY_WORDS[d2_2], LIBRARY_WORDS[b6_1], LIBRARY_WORDS[b6_2],
                      row["symbol"], row["gene_id"], row["transcript"], row["exon"], row["domain"], row["function"], row["detail"], row["residue"], row["transcripts_touched"], row["agrees_with_ensembl"],
                      row["phylop"], row["sift_score"], row["sift"], row["in_duplication"], row["rsid"], row["repeat_unit"], row["repeat_copies"], row["repeat_motif"], row["repeat_class"], row["bxd_str_id"], row["near_variant_id"])
            if assembly == "mm10":
                written.append((number, row["chromosome"], row["position"], row["ref"], row["alt"], row["kind"], row["ref"], row["alt"]) + shared +
                               (row["grcm39_chromosome"], row["grcm39_position"], row["grcm39_strand"], row["grcm39_differs"], row["grcm39_base"]))
            elif row["not_lifted"]: left.append(("bxd_variant", number, None, row["chromosome"], row["position"], row["position"] + len(row["ref"]) - 1, row["not_lifted"]))
            else:
                written.append((number, row["grcm39_chromosome"], row["grcm39_position"], row["grcm39_ref"], row["grcm39_alt"], row["kind"], row["grcm39_ref"], row["grcm39_alt"]) + shared +
                               (row["grcm39_differs"], row["grcm39_base"], row["chromosome"], row["position"]))
        database.executemany("INSERT INTO bxd_variant VALUES (%s)" % ", ".join("?" * len(written[0])), written)
        if left: database.executemany("INSERT INTO not_lifted VALUES (?, ?, ?, ?, ?, ?, ?)", left)
        database.execute("CREATE INDEX bxd_variant_place ON bxd_variant (chromosome, position)"); database.execute("CREATE INDEX bxd_variant_gene ON bxd_variant (symbol)")
        say("%s: table bxd_variant, %d rows%s" % (assembly, len(written), "; %d could not be moved to GRCm39 (table not_lifted)" % len(left) if left else ""))
        old = database.execute("SELECT value FROM source WHERE item = 'confident call'").fetchone()[0]
        database.executemany("INSERT OR REPLACE INTO source (item, value) VALUES (?, ?)", [
            ("database version", VERSION), ("database name", "v%s_%s" % (VERSION, assembly)),
            ("confident call", old + "; or, from version 5.17, a DBA/2J call set by the sequenced BXD strains (call_d_source = 'BXD strains')"),
            ("BXD strains (steps 2u to 2w)", "variant.bxd_strains: for each SNP and short indel, whether the allele follows the D haplotype among 153 sequenced BXD samples (D: homozygous in at least 90%% of "
             "20 or more samples with the D haplotype there, reference in at least 90%% of 20 or more with B); the counts in bxd_d_samples, bxd_d_homozygous, bxd_d_heterozygous, bxd_b_samples, bxd_b_reference. "
             "DBA/2J's call made sure by that verdict in %d rows (filled_founders, call_before_fill, call_d_source). Table bxd_variant: %d alleles with the verdict D that the founders' callset lacks; "
             "only C57BL/6J and DBA/2J are known there" % (len(promotions), len(new_rows))),
            ("BXD strains from", "Sasani et al. 2022, Nature 605:497; ENA analysis ERZ2440686: joint GATK calls of 153 BXD samples and two libraries each of C57BL/6J and DBA/2J (mm10)"),
            ("BXD strains: design", "Rob Williams, 28 December 2026: the strains themselves carry the D haplotype about 75 times over at every place, so a doubtful DBA/2J call is settled by how the allele "
             "segregates among them, not by one more DBA/2J sample"),
            ("BXD strains added", datetime.datetime.now().strftime("%Y-%m-%d %H:%M")),
            ("version 5.17", "version 5.16 with the evidence of the sequenced BXD strains (steps 2u, 2v and 2w)")])
        database.commit()

    # ---- 3d. What changed
    say()
    for what in sorted(counts): say("%-150s %9d" % (what, counts[what]))
    say()
    after = {kind: rest for kind, *rest in mm10.execute(census)}
    added = dict(mm10.execute("SELECT kind, COUNT(*) FROM bxd_variant WHERE near_variant_id IS NULL GROUP BY kind"))
    beside = mm10.execute("SELECT COUNT(*) FROM bxd_variant WHERE near_variant_id IS NOT NULL").fetchone()[0]
    say("The BXD family in the mm10 database: rows where DBA/2J differs from C57BL/6J (any call; a sure call), and rows confident for all founders")
    for kind in ("SNP", "indel"):
        say("  %-6s version 5.16: %9d %9d %9d    version 5.17: %9d %9d %9d    new in bxd_variant: %7d" % ((kind,) + tuple(before[kind]) + tuple(after[kind]) + (added.get(kind, 0),)))
    say("  and %d indels of bxd_variant lie within %d bp of an indel the database already lists for D: kept, marked (near_variant_id), not counted as new" % (beside, NEARBY_BP))
    say()
    say("Table bxd_variant, by where the allele lies and what it does")
    for domain, function, n in mm10.execute("SELECT domain, function, COUNT(*) FROM bxd_variant GROUP BY domain, function ORDER BY 3 DESC"): say("  %-16s %-32s %8d" % (domain, function, n))
    for what, sql in (("with an rs number", "rsid IS NOT NULL"), ("in a segmental duplication", "in_duplication = 1"), ("indels in a tandem repeat", "repeat_class IS NOT NULL"),
                      ("indels inside a BXD repeat of Maksimov et al. 2023", "bxd_str_id IS NOT NULL"), ("missense with SIFT 0.05 or less", "sift_score <= 0.05"),
                      ("both DBA/2J libraries homozygous for it", "dba2j_library_1 = 'homozygous' AND dba2j_library_2 = 'homozygous'"), ("GRCm39 has other bases than the reference allele", "grcm39_differs = 1")):
        say("  %-52s %8d" % (what, mm10.execute("SELECT COUNT(*) FROM bxd_variant WHERE " + sql).fetchone()[0]))
    say()
    say("Minutes: %.0f" % ((time.time() - started) / 60))
    with open(RUN_INFO.replace(".txt", "_trial.txt") if ONLY else RUN_INFO, "w", encoding="utf-8") as out: out.write("\n".join(notes) + "\n")


if __name__ == "__main__":
    main()
