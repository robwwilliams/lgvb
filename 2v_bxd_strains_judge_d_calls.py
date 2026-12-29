#
# 2v_bxd_strains_judge_d_calls.py - Step 2v of the founder variant database: the sequenced BXD strains judge every DBA/2J allele
#
# Written by Claude (Fable 5.2) for Rob Williams, 28 December 2026. The plan below was fixed and committed before the first run.
#
#   Why. In database 5.16 the BXD family has 7.14 million variants at which DBA/2J (D) is called differently from C57BL/6J (B),
#   but only 5.63 million of them with a sure call. The gap is 0.96 million short indels and 0.56 million SNPs. Nearly all of it is
#   places where bcftools gave the one sequenced DBA/2J sample two alleles (97% of the unsure indels), which an inbred strain
#   cannot have. Rob Williams, 28 December 2026: "We do NOT need an official DBA/2J to resolve most of these ambiguities. We just
#   need to use the Sasani short read calls for 150 BXD strains at 37x coverage. That equals about 150 times 18x coverage for D
#   haplotypes. That should eliminate most ambiguities for ancestral SNPs and shorter indels."
#
#   The model. Every BXD strain is inbred from C57BL/6J and DBA/2J. At any place it carries the B haplotype or the D haplotype,
#   on both chromosomes. A variant that DBA/2J carried when the family was founded is therefore homozygous in the strains that
#   have the D haplotype there, and absent from the strains that have the B haplotype. Noise in a repeat or in duplicated DNA
#   does not follow the haplotypes: it shows up as heterozygous calls in strains of both kinds, or in no strain at all.
#
#   The steps, for each chromosome (one process each):
#     1. Read the joint GATK calls of Sasani et al. 2022 (ENA ERZ2440686, mm10): 153 BXD samples, and two libraries each of
#        C57BL/6J and DBA/2J. The four parental libraries take no part in any verdict; they are reported beside it.
#        Each alternative allele is judged on its own, written in one standard way (shared bases trimmed from the right, then
#        from the left, one base kept before an indel), so that an indel written by bcftools and by GATK can be matched.
#        A sample's call counts only on MIN_DEPTH or more reads, the database's own rule for a sure call.
#     2. Each sample's haplotype in each BIN of the chromosome, from the anchors: the SNPs at which the database is sure that D
#        differs from B, where the BXD file has the same substitution. With MIN_ANCHORS or more anchor calls in a bin, a sample is
#        D there if HAPLOTYPE_SHARE of them are homozygous for D's base, B if that share are homozygous reference, heterozygous
#        if HET_SHARE are heterozygous, and otherwise mixed (a crossover inside the bin). A bin with fewer anchors (B and D share
#        a haplotype there) takes the haplotype of its neighbors, if the nearest judged bins on both sides agree and it is one of
#        at most MAX_FILL_BINS such bins in a row; at the end of a chromosome, the haplotype of its one neighbor.
#     3. The verdict for each allele, from the BXD samples with a B or D haplotype there and a call of enough depth
#        (nD and nB of them; both must be MIN_STRAINS or more, else "too few strains"):
#          "D"                                  homozygous in SHARE of the D samples, reference in SHARE of the B samples
#          "D, with heterozygous calls"         carried (homozygous or heterozygous) by SHARE of the D samples, more of them
#                                               homozygous than heterozygous, and reference in SHARE of the B samples
#          "D only, mostly heterozygous calls"  the same, but more heterozygous than homozygous: on the D haplotype alone, yet
#                                               not a plain allele (a copy that only D has, or a repeat the reads cannot size)
#          "B"                                  the reverse of "D": the family's B haplotype carries it and D has the reference
#          "both"                               homozygous in SHARE of the D samples and of the B samples: no B-D difference
#          "mixed reads"                        heterozygous in HET_SHARE or more of all these samples: copies collapsed together
#          "neither"                            reference in SHARE of the D samples and of the B samples: a few strains or none
#          "unclear"                            anything else
#     4. Every SNP and short indel of the database is then given the verdict of its allele. The allele tested is the one D is
#        called with (each of them, if two); for a row where D is called as the reference or not at all, every allele of the row.
#        Where the allele itself has no D verdict, the row is still marked if another allele at the same place has one, or
#        (indels) an indel within NEARBY_BP: in a repeat the two callers often size the same change differently.
#   The checks, read before the result:
#     - Positive control: rows where the database is already sure that D differs from B should nearly all come out "D".
#     - Negative control: rows where the database is sure that D has the reference (variants of BALB/cByJ or C3H/HeJ alone)
#       should nearly all come out "neither" or be absent from the BXD file.
#   The result: for the rows with two alleles and the rows with a thin call (under 5 reads), how many the strains place on D,
#   how many they refute, and how many they leave open. And the converse: alleles the strains place on D that the database
#   does not list at all, or lists with D as the reference.
#   Not done here: nothing is written to the database. Which verdicts make a call sure is Rob's to decide once he sees the tables.
#
# Inputs (not in git):  data/local/sasani2022/Merged_gvcf_files_all_chromosomes_recalibrated_all_variants_PASSED.recode.vcf.gz (33 GB,
#                       fetched by step 2u) and its index bxd_vcf.tbi; data/local/founder_db/UMHET3_founder_variants_v5.16_mm10.sqlite (read only)
# Writes (not in git):  data/local/sasani2022/derived/bxd_alleles_chr<N>.tsv.gz    every allele of the BXD file, its counts and verdict
#                       data/local/sasani2022/derived/database_rows_chr<N>.tsv.gz  every database row, D's call state and its verdict
# Writes (in git):      UMHET3/variant_browser/bxd_strains_judge_d_calls.tsv           rows by kind, D's call state and verdict
#                       UMHET3/variant_browser/bxd_strains_judge_d_calls_run_info.txt
# Run from the top of the repository, at low priority:   nice -n 10 .venv/bin/python -I UMHET3/variant_browser/2v_bxd_strains_judge_d_calls.py
#
import bisect, collections, datetime, gzip, multiprocessing, os, platform, sqlite3, sys, time
import numpy, pysam

# ---- Settings (fixed before the first run) ---------------------------------------------------------------------------------------------
BXD_CALLS = "data/local/sasani2022/Merged_gvcf_files_all_chromosomes_recalibrated_all_variants_PASSED.recode.vcf.gz"
BXD_INDEX = "data/local/sasani2022/bxd_vcf.tbi"
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.16_mm10.sqlite"
DERIVED = "data/local/sasani2022/derived"
TABLE = "UMHET3/variant_browser/bxd_strains_judge_d_calls.tsv"
RUN_RECORD = "UMHET3/variant_browser/bxd_strains_judge_d_calls_run_info.txt"
CHROMOSOMES = [str(number) for number in range(1, 20)] + ["X"]
WORKERS = 8                                                                            # of Metis's 18 cores, at nice 10
MIN_DEPTH = 5                                                                          # reads under a sample's call, as for a sure call in the database
BIN = 100000                                                                           # the haplotype bins of the database
MIN_ANCHORS = 10                                                                       # anchor calls a sample needs in a bin for its haplotype to be judged there
HAPLOTYPE_SHARE = 0.95                                                                 # of a sample's anchor calls in a bin, for B or for D
HET_SHARE = 0.5                                                                        # heterozygous calls: of a sample's anchors in a bin, or of the samples at an allele
MAX_FILL_BINS = 100                                                                    # 10 Mb: the longest run of bins without anchors that takes its neighbors' haplotype
MIN_STRAINS = 20                                                                       # samples of each haplotype needed for a verdict
SHARE = 0.90                                                                           # of the samples of a haplotype, for a verdict
NEARBY_BP = 10                                                                         # an indel this near, placed on D, marks an indel row whose own allele is not
TRIAL = None                                                                           # for a trial on one stretch, e.g. ("19", 3000000, 13000000): reads only that, and writes its files with "trial" in their names

HOM_REF, HET, HOM_ALT, OTHER, NO_CALL = 0, 1, 2, 3, 4                                  # a sample's call for one allele
HAP_UNKNOWN, HAP_B, HAP_D, HAP_HET, HAP_MIXED = 0, 1, 2, 3, 4                          # a sample's haplotype in one bin
VERDICTS = ["D", "D, with heterozygous calls", "D only, mostly heterozygous calls", "B", "both", "mixed reads", "neither", "unclear", "too few strains"]
D_VERDICTS = (0, 1, 2)                                                                 # places in VERDICTS
ROW_VERDICTS = VERDICTS[:3] + ["another allele here is on D", "an indel within %d bp is on D" % NEARBY_BP] + VERDICTS[3:] + ["not in the BXD file"]
D_STATES = ["sure, differs from B", "two alleles", "thin, differs from B", "thin, same as B", "sure, same as B", "no call"]


# ---- Step 1. Reading the BXD calls ----------------------------------------------------------------------------------------------------
def standard(position, ref, alt):                                                      # one way to write an allele: trim shared bases from the right, then from the left
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]: ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]: ref, alt, position = ref[1:], alt[1:], position + 1
    return position, ref, alt


def sampleNames():
    with pysam.TabixFile(BXD_CALLS, index=BXD_INDEX) as calls:
        header = [line for line in calls.header if line.startswith("#CHROM")][0]
    return header.split("\t")[9:]


def allelesOf(genotype, cache={}):                                                     # "0/1" -> (0, 1); "./." -> None; a call on one chromosome, "1", -> (1, 1)
    if genotype not in cache:
        parts = genotype.replace("|", "/").split("/")
        cache[genotype] = None if "." in parts else (int(parts[0]), int(parts[-1]))
    return cache[genotype]


def readCalls(lines, n_samples):
    """Every alternative allele of every record: its standard position, ref and alt, and one code per sample."""
    places, refs, alts, codes = [], [], [], bytearray()
    simple = {"0/0": HOM_REF, "0/1": HET, "1/1": HOM_ALT, "1/0": HET, "0|0": HOM_REF, "0|1": HET, "1|0": HET, "1|1": HOM_ALT}
    for line in lines:
        fields = line.rstrip("\n").split("\t")
        record_alts = fields[4].split(",")
        keys = fields[8].split(":")
        depth_at = keys.index("DP") if "DP" in keys else -1
        pairs = []                                                                     # per sample: its two alleles, or None for no call or too few reads
        for sample in fields[9:]:
            parts = sample.split(":", depth_at + 1) if depth_at >= 0 else [sample.split(":", 1)[0]]
            depth = parts[depth_at] if 0 <= depth_at < len(parts) else "."
            pairs.append(parts[0] if depth.isdigit() and int(depth) >= MIN_DEPTH and parts[0][0] != "." else None)
        for number, alt in enumerate(record_alts, 1):
            if alt == "*" or alt.startswith("<"): continue                             # GATK's mark for a deletion that begins upstream
            place, ref_s, alt_s = standard(int(fields[1]), fields[3], alt)
            if len(record_alts) == 1:
                row = bytes(NO_CALL if pair is None else simple[pair] if pair in simple else OTHER for pair in pairs)
            else:
                row = bytearray(n_samples)
                for at, pair in enumerate(pairs):
                    if pair is None: row[at] = NO_CALL; continue
                    two = allelesOf(pair)
                    if two is None: row[at] = NO_CALL
                    elif two == (0, 0): row[at] = HOM_REF
                    elif two == (number, number): row[at] = HOM_ALT
                    elif number in two and 0 in two: row[at] = HET
                    else: row[at] = OTHER
            places.append(place); refs.append(ref_s); alts.append(alt_s); codes += row
    matrix = numpy.frombuffer(bytes(codes), dtype=numpy.uint8).reshape(-1, n_samples)
    return numpy.array(places, dtype=numpy.int64), refs, alts, matrix


# ---- Step 2. Each sample's haplotype in each bin ---------------------------------------------------------------------------------------
def haplotypes(places, matrix, is_anchor, n_bins):
    """bins x samples: HAP_B, HAP_D, HAP_HET, HAP_MIXED or HAP_UNKNOWN, with runs of unknown bins filled from their neighbors."""
    n_samples = matrix.shape[1]
    counts = numpy.zeros((3, n_bins, n_samples), dtype=numpy.int32)                    # anchor calls: reference, heterozygous, D's base
    anchor_bins = (places[is_anchor] // BIN).astype(numpy.int64)
    anchor_calls = matrix[is_anchor]
    for code in (HOM_REF, HET, HOM_ALT): numpy.add.at(counts[code], anchor_bins, (anchor_calls == code).astype(numpy.int32))
    total = counts.sum(axis=0)
    judged = total >= MIN_ANCHORS
    state = numpy.full((n_bins, n_samples), HAP_UNKNOWN, dtype=numpy.uint8)
    state[judged] = HAP_MIXED
    state[judged & (counts[HET] >= HET_SHARE * total)] = HAP_HET
    state[judged & (counts[HOM_REF] >= HAPLOTYPE_SHARE * total)] = HAP_B
    state[judged & (counts[HOM_ALT] >= HAPLOTYPE_SHARE * total)] = HAP_D
    before_fill = state.copy()
    for sample in range(n_samples):                                                    # fill runs of unknown bins
        column = state[:, sample]
        known = numpy.flatnonzero(column != HAP_UNKNOWN)
        if not len(known): continue
        if known[0] <= MAX_FILL_BINS and column[known[0]] in (HAP_B, HAP_D): column[:known[0]] = column[known[0]]                              # the start of the chromosome
        if n_bins - 1 - known[-1] <= MAX_FILL_BINS and column[known[-1]] in (HAP_B, HAP_D): column[known[-1] + 1:] = column[known[-1]]         # and its end
        for left, right in zip(known[:-1], known[1:]):
            if right - left > 1 and right - left - 1 <= MAX_FILL_BINS and column[left] == column[right] and column[left] in (HAP_B, HAP_D): column[left + 1:right] = column[left]
    return state, before_fill


# ---- Step 3. The verdict for each allele ----------------------------------------------------------------------------------------------
def judge(places, matrix, state):
    """For each allele: the counts among D samples and B samples (homozygous, heterozygous, reference, another allele), and the verdict."""
    n = len(places)
    counts = numpy.zeros((n, 8), dtype=numpy.int32)                                    # D: hom, het, ref, other; B: hom, het, ref, other
    for start in range(0, n, 200000):
        stop = min(n, start + 200000)
        calls = matrix[start:stop]
        here = state[(places[start:stop] // BIN).astype(numpy.int64)]
        for offset, haplotype in ((0, HAP_D), (4, HAP_B)):
            on = here == haplotype
            for column, code in enumerate((HOM_ALT, HET, HOM_REF, OTHER)): counts[start:stop, offset + column] = ((calls == code) & on).sum(axis=1)
    hom_d, het_d, ref_d, n_d = counts[:, 0], counts[:, 1], counts[:, 2], counts[:, 0:4].sum(axis=1)
    hom_b, het_b, ref_b, n_b = counts[:, 4], counts[:, 5], counts[:, 6], counts[:, 4:8].sum(axis=1)
    verdict = numpy.full(n, VERDICTS.index("unclear"), dtype=numpy.uint8)
    carried_d, b_is_ref = (hom_d + het_d) >= SHARE * n_d, ref_b >= SHARE * n_b
    verdict[(ref_d >= SHARE * n_d) & b_is_ref] = VERDICTS.index("neither")              # later lines overrule earlier ones
    verdict[(het_d + het_b) >= HET_SHARE * (n_d + n_b)] = VERDICTS.index("mixed reads")
    verdict[(hom_d >= SHARE * n_d) & (hom_b >= SHARE * n_b)] = VERDICTS.index("both")
    verdict[(hom_b >= SHARE * n_b) & (ref_d >= SHARE * n_d)] = VERDICTS.index("B")
    verdict[carried_d & b_is_ref & (het_d > hom_d)] = VERDICTS.index("D only, mostly heterozygous calls")
    verdict[carried_d & b_is_ref & (hom_d >= het_d)] = VERDICTS.index("D, with heterozygous calls")
    verdict[(hom_d >= SHARE * n_d) & b_is_ref] = VERDICTS.index("D")
    verdict[(n_d < MIN_STRAINS) | (n_b < MIN_STRAINS)] = VERDICTS.index("too few strains")
    return counts, verdict


# ---- Step 4. The database's rows --------------------------------------------------------------------------------------------------------
def stateOfD(call_d, call_b):
    if call_d == "": return D_STATES.index("no call")
    if "/" in call_d: return D_STATES.index("two alleles")
    if "?" in call_d: return D_STATES.index("thin, differs from B" if call_d.replace("?", "") != call_b else "thin, same as B")
    return D_STATES.index("sure, differs from B" if call_d != call_b else "sure, same as B")


def oneChromosome(chromosome):
    started = time.time()
    names = sampleNames()
    bxd = numpy.array([("C57BL_6J" not in name and "DBA_2J" not in name) for name in names])
    parents = {"C57BL/6J": [at for at, name in enumerate(names) if "C57BL_6J" in name], "DBA/2J": [at for at, name in enumerate(names) if "DBA_2J" in name]}
    with pysam.TabixFile(BXD_CALLS, index=BXD_INDEX) as calls:
        places, refs, alts, matrix = readCalls(calls.fetch("chr" + chromosome, *(TRIAL[1:] if TRIAL else ())), len(names))
    read_seconds = time.time() - started
    index = {}                                                                         # (place, ref, alt) -> the allele's row
    for row, key in enumerate(zip(places.tolist(), refs, alts)): index.setdefault(key, row)

    database = sqlite3.connect("file:%s?mode=ro" % DATABASE, uri=True)
    rows = database.execute("SELECT id, position, ref, alt, kind, call_B, call_D, repeat_class FROM variant WHERE chromosome = ? AND kind IN ('SNP', 'indel') AND position BETWEEN ? AND ? ORDER BY position", (chromosome, TRIAL[1] if TRIAL else 0, TRIAL[2] if TRIAL else 10 ** 10)).fetchall()
    database.close()

    is_anchor = numpy.zeros(len(places), dtype=bool)                                   # the anchors: SNPs where the database is sure that D differs from B
    for _id, position, ref, alt, kind, call_b, call_d, _repeat in rows:
        if kind == "SNP" and stateOfD(call_d, call_b) == 0 and len(ref) == 1 and len(call_d) == 1:
            row = index.get((position, ref, call_d))
            if row is not None: is_anchor[row] = True
    n_bins = int(places.max() // BIN) + 1
    state, before_fill = haplotypes(places, matrix[:, bxd], is_anchor, n_bins)
    counts, verdict = judge(places, matrix[:, bxd], state)

    is_snp = numpy.array([len(r) == 1 and len(a) == 1 for r, a in zip(refs, alts)])
    on_d = numpy.isin(verdict, D_VERDICTS)
    d_places = {True: places[on_d & is_snp], False: places[on_d & ~is_snp]}            # sorted, since the file is
    d_place_sets = {True: set(d_places[True].tolist()), False: set(d_places[False].tolist())}

    best_state = numpy.full(len(places), len(D_STATES), dtype=numpy.uint8)             # for the converse: the state of D in the database row that has this allele (len(D_STATES) = no row)
    table = collections.Counter()
    os.makedirs(DERIVED, exist_ok=True)
    with gzip.open(os.path.join(DERIVED, "database_rows_chr%s%s.tsv.gz" % (chromosome, "_trial" if TRIAL else "")), "wt", compresslevel=4) as out:
        out.write("id\tposition\tkind\td_state\tverdict\ttested\tn_D\thom_D\thet_D\tref_D\tn_B\thom_B\thet_B\tref_B\n")
        for variant_id, position, ref, alt, kind, call_b, call_d, repeat in rows:
            d_state = stateOfD(call_d, call_b)
            called = [allele for allele in call_d.replace("?", "").split("/") if allele and allele != ref]
            tested = called if called else alt.split(",")
            found, best_row = None, None
            for allele in tested:
                key = standard(position, ref, allele)
                row = index.get(key)
                if row is None: continue
                best_state[row] = min(best_state[row], d_state)
                if found is None or verdict[row] < found: found, best_row = int(verdict[row]), row
            snp = kind == "SNP"
            if found is not None and found in D_VERDICTS: row_verdict = ROW_VERDICTS.index(VERDICTS[found])
            else:
                near = False
                keys = [standard(position, ref, allele) for allele in tested]
                if any(key[0] in d_place_sets[snp] for key in keys): row_verdict = ROW_VERDICTS.index("another allele here is on D")
                else:
                    if not snp:
                        for key in keys:
                            at = bisect.bisect_left(d_places[False], key[0] - NEARBY_BP)
                            if at < len(d_places[False]) and d_places[False][at] <= key[0] + NEARBY_BP: near = True
                    row_verdict = ROW_VERDICTS.index("an indel within %d bp is on D" % NEARBY_BP) if near else ROW_VERDICTS.index(VERDICTS[found]) if found is not None else ROW_VERDICTS.index("not in the BXD file")
            in_repeat = "tandem repeat" if repeat in ("STR", "VNTR") else "not in a tandem repeat"
            table[(kind, D_STATES[d_state], in_repeat if kind == "indel" else "", ROW_VERDICTS[row_verdict])] += 1
            c = counts[best_row] if best_row is not None else None
            out.write("%d\t%d\t%s\t%s\t%s\t%s\t%s\n" % (variant_id, position, kind, D_STATES[d_state], ROW_VERDICTS[row_verdict], "/".join(tested)[:60],
                      "\t".join(str(v) for v in (c[0:4].sum(), c[0], c[1], c[2], c[4:8].sum(), c[4], c[5], c[6])) if c is not None else "\t\t\t\t\t\t\t"))

    parent_calls = collections.Counter()                                               # at alleles the strains place on D ("D"): what each parental library is called
    strict = numpy.flatnonzero(verdict == VERDICTS.index("D"))
    names_of_codes = ["reference", "heterozygous", "homozygous for it", "another allele", "no call or under %d reads" % MIN_DEPTH]
    for parent, columns in parents.items():
        for number, column in enumerate(columns, 1):
            for code, n in zip(*numpy.unique(matrix[strict, column], return_counts=True)): parent_calls[(parent, "library %d" % number, names_of_codes[int(code)])] += int(n)
    converse = collections.Counter()                                                   # alleles the strains place on D, by what the database has for them
    for kind_is_snp, kind in ((True, "SNP"), (False, "indel")):
        for d_state, n in zip(*numpy.unique(best_state[strict[is_snp[strict] == kind_is_snp]], return_counts=True)):
            converse[(kind, D_STATES[int(d_state)] if d_state < len(D_STATES) else "not in the database")] += int(n)

    with gzip.open(os.path.join(DERIVED, "bxd_alleles_chr%s%s.tsv.gz" % (chromosome, "_trial" if TRIAL else "")), "wt", compresslevel=4) as out:
        out.write("position\tref\talt\tverdict\tanchor\thom_D\thet_D\tref_D\tother_D\thom_B\thet_B\tref_B\tother_B\t" + "\t".join("%s_library_%d" % (p.replace("/", ""), i + 1) for p in parents for i in range(len(parents[p]))) + "\n")
        parent_columns = [column for p in parents for column in parents[p]]
        for row in range(len(places)):
            out.write("%d\t%s\t%s\t%s\t%d\t%s\t%s\n" % (places[row], refs[row][:60], alts[row][:60], VERDICTS[verdict[row]], is_anchor[row], "\t".join(map(str, counts[row].tolist())), "\t".join(str(int(matrix[row, c])) for c in parent_columns)))

    cells = before_fill.size
    return {"chromosome": chromosome, "samples": len(names), "bxd_samples": int(bxd.sum()), "alleles": len(places), "snp_alleles": int(is_snp.sum()), "anchors": int(is_anchor.sum()),
            "anchor_rows_in_database": sum(1 for r in rows if r[4] == "SNP" and stateOfD(r[6], r[5]) == 0), "database_rows": len(rows), "bins": n_bins,
            "haplotype_cells": {name: [int((before_fill == code).sum()), int((state == code).sum())] for name, code in (("B", HAP_B), ("D", HAP_D), ("heterozygous", HAP_HET), ("mixed", HAP_MIXED), ("unknown", HAP_UNKNOWN))},
            "cells": cells, "verdicts": {(("SNP" if snp else "indel"), VERDICTS[int(v)]): int(n) for snp in (True, False) for v, n in zip(*numpy.unique(verdict[is_snp == snp], return_counts=True))},
            "table": table, "parent_calls": parent_calls, "converse": converse, "read_seconds": read_seconds, "seconds": time.time() - started, "names": names}


# ---- Step 5. Every chromosome, the tables and the run record ----------------------------------------------------------------------------
def main():
    started = time.time()
    assert BXD_CALLS.startswith("http") or os.path.exists(BXD_CALLS), "The BXD calls are not here yet: " + BXD_CALLS
    if TRIAL: results = [oneChromosome(TRIAL[0])]
    else:
        with multiprocessing.Pool(WORKERS) as pool: results = pool.map(oneChromosome, CHROMOSOMES, chunksize=1)
    table, parent_calls, converse, verdicts, cells = collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter()
    for result in results:
        table.update(result["table"]); parent_calls.update(result["parent_calls"]); converse.update(result["converse"]); verdicts.update(result["verdicts"])
        for name, (before, after) in result["haplotype_cells"].items(): cells[(name, "before")] += before; cells[(name, "after")] += after

    table_path, record_path = (TABLE.replace(".tsv", "_trial.tsv"), RUN_RECORD.replace(".txt", "_trial.txt")) if TRIAL else (TABLE, RUN_RECORD)
    with open(table_path, "w", encoding="utf-8") as out:
        out.write("kind\td_call_in_database\ttandem_repeat\tverdict_of_the_bxd_strains\trows\n")
        for kind in ("SNP", "indel"):
            for d_state in D_STATES:
                for repeat in ("", "not in a tandem repeat", "tandem repeat"):
                    for row_verdict in ROW_VERDICTS:
                        if table[(kind, d_state, repeat, row_verdict)]: out.write("%s\t%s\t%s\t%s\t%d\n" % (kind, d_state, repeat, row_verdict, table[(kind, d_state, repeat, row_verdict)]))

    def block(kind, d_state):                                                          # one state of D: its rows by verdict, with shares
        counts = collections.Counter()
        for (k, s, _repeat, v), n in table.items():
            if k == kind and s == d_state: counts[v] += n
        total = sum(counts.values())
        lines = ["  %s, D %s: %s rows" % (kind, d_state, format(total, ","))]
        for row_verdict in ROW_VERDICTS:
            if counts[row_verdict]: lines.append("      %-40s %12s  %5.1f%%" % (row_verdict, format(counts[row_verdict], ","), 100.0 * counts[row_verdict] / total))
        return lines

    names = results[0]["names"]
    total_cells = sum(cells[(name, "after")] for name in ("B", "D", "heterozygous", "mixed", "unknown"))
    lines = ["2v_bxd_strains_judge_d_calls.py: the sequenced BXD strains judge every DBA/2J allele of the founder database",
             "Run %s on %s, Python %s, numpy %s, pysam %s; %d processes; %.0f minutes" % (datetime.datetime.now().strftime("%d %B %Y %H:%M"), platform.node().split(".")[0], platform.python_version(), numpy.__version__, pysam.__version__, WORKERS, (time.time() - started) / 60),
             "", "Settings: MIN_DEPTH %d, BIN %d, MIN_ANCHORS %d, HAPLOTYPE_SHARE %.2f, HET_SHARE %.2f, MAX_FILL_BINS %d, MIN_STRAINS %d, SHARE %.2f, NEARBY_BP %d" % (MIN_DEPTH, BIN, MIN_ANCHORS, HAPLOTYPE_SHARE, HET_SHARE, MAX_FILL_BINS, MIN_STRAINS, SHARE, NEARBY_BP),
             "BXD calls: %s%s" % (os.path.basename(BXD_CALLS), ", %s bytes" % format(os.path.getsize(BXD_CALLS), ",") if os.path.exists(BXD_CALLS) else " (read from ENA)") + (", TRIAL on Chr %s: %d to %d" % TRIAL if TRIAL else ""), "Database: %s" % os.path.basename(DATABASE),
             "Samples: %d, of which %d BXD samples; the others: %s" % (len(names), results[0]["bxd_samples"], ", ".join(name for name in names if "C57BL_6J" in name or "DBA_2J" in name)),
             "", "By chromosome: alleles in the BXD file, of them SNPs; anchors found of the database's sure B-D SNPs; database rows; minutes",
             ] + ["  Chr %-2s %10s %10s   %9s of %9s (%.1f%%)   %9s   %.1f" % (r["chromosome"], format(r["alleles"], ","), format(r["snp_alleles"], ","), format(r["anchors"], ","), format(r["anchor_rows_in_database"], ","),
                                                                             100.0 * r["anchors"] / max(1, r["anchor_rows_in_database"]), format(r["database_rows"], ","), r["seconds"] / 60) for r in results] + [
             "", "Haplotypes: share of all sample-by-bin cells, before and after runs without anchors took their neighbors' haplotype"] + [
             "  %-13s %5.1f%%  %5.1f%%" % (name, 100.0 * cells[(name, "before")] / total_cells, 100.0 * cells[(name, "after")] / total_cells) for name in ("B", "D", "heterozygous", "mixed", "unknown")] + [
             "", "Every allele of the BXD file, by verdict"] + ["  %-6s %-36s %12s" % (kind, v, format(verdicts[(kind, v)], ",")) for kind in ("SNP", "indel") for v in VERDICTS if verdicts[(kind, v)]] + [
             "", "CHECKS", "Positive control: rows where the database is sure that D differs from B"] + block("SNP", "sure, differs from B") + block("indel", "sure, differs from B") + [
             "Negative control: rows where the database is sure that D has the reference"] + block("SNP", "sure, same as B") + block("indel", "sure, same as B") + [
             "", "THE RESULT", "Rows where DBA/2J was called with two alleles"] + block("SNP", "two alleles") + block("indel", "two alleles") + [
             "Rows where DBA/2J's call is thin (under %d reads)" % MIN_DEPTH] + block("SNP", "thin, differs from B") + block("indel", "thin, differs from B") + block("SNP", "thin, same as B") + block("indel", "thin, same as B") + [
             "Rows where DBA/2J has no call"] + block("SNP", "no call") + block("indel", "no call") + [
             "", "The converse: alleles the strains place on D (verdict \"D\"), by what the database has for them"] + [
             "  %-6s %-24s %12s" % (kind, what, format(converse[(kind, what)], ",")) for kind in ("SNP", "indel") for what in D_STATES + ["not in the database"] if converse[(kind, what)]] + [
             "", "The parental libraries of the BXD file, at alleles the strains place on D (verdict \"D\")"] + [
             "  %-9s %-10s %-28s %12s" % (parent, library, what, format(n, ",")) for (parent, library, what), n in sorted(parent_calls.items())]
    with open(record_path, "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
