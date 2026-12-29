#
# 2y_sort_new_variants_by_sequence.py - Step 2y of the founder variant database: which variants from the BXD strains add sequence, and which rewrite a listed change
#
# Written by Claude (Fable 5.2) for Rob Williams, 29 December 2026. The plan below was fixed and committed before the first run.
#
#   Why. Database 5.17 keeps the variants that the sequenced BXD strains place on the D haplotype, and that the founders'
#   callset lacks, in a table of their own (bxd_variant: 284,003 rows). Step 2x showed that they are carried in every epoch,
#   so they are old variants of DBA/2J. Rob Williams, 29 December 2026: "Given the evident lack of an epoch effect I think
#   we can merge these 'BXD' variants into the main DBA/2J founder database", and of the separate table: "Let's NOT make the
#   distinction for any variant NOT regarded as unique to BXDs: epoch-type."
#   One thing has to be sorted first. Step 10 found that 55% of the "new" SNPs lie within 10 bp of an indel the callset
#   already lists for DBA/2J. Two callers can write one small change in different pieces (bcftools as one insertion, GATK
#   as a SNP beside a shorter indel). Merged as they are, such rows would put the same change into the main table twice.
#
#   The model. A set of variants at one place describes a sequence: the reference with those variants put in. Two
#   descriptions are the same change if they give the same sequence, however they are cut into SNPs and indels.
#   At each place the callset's description of DBA/2J is its rows at which DBA/2J was called with an allele that differs
#   from the reference (surely, beside the reference as a second allele, or on few reads). GATK's description is the
#   alleles that the BXD strains place on the D haplotype (step 2v: verdict "D", or "D, with heterozygous calls").
#
#   The steps, for each chromosome (one process each):
#     1. The reference sequence (GRCm38; see Inputs); every allele of the callset's description; every allele of GATK's.
#        An allele in both, written alike, is "matched". The rows of bxd_variant are all unmatched alleles of GATK's.
#     2. Clusters: alleles whose stretches of the reference lie within LINK bp of each other, chained.
#     3. In each cluster that holds a row of bxd_variant: the unmatched alleles of GATK's side (G) and of the callset's side (C).
#        Every non-empty set of G and every non-empty set of C is written out as a sequence, on top of the matched alleles.
#        A set of G that gives exactly the sequence of some set of C is that change written differently.
#     4. The class of each row of bxd_variant:
#          "adds"                        its cluster has no unmatched allele of the callset: nothing listed is near it
#          "written differently"         it is in a set of G whose sequence equals that of a set of C (the rows of C are noted)
#          "replaces a doubtful call"    not equal to any, and every unmatched callset allele near it is a doubtful one
#                                        (two alleles, or few reads)
#          "differs from a sure call"    not equal to any, and a callset allele near it is one the callset was sure of:
#                                        the two descriptions give different sequences, and one of them is wrong
#          "not compared"                a cluster with more than MAX_G or MAX_C unmatched alleles
#   The check, before the result: for CHECK_ROWS indels of the callset inside tandem repeats (seed SEED), the same indel
#   moved one repeat unit to the right must be found to give the same sequence, and the same indel made one base longer
#   must not.
#   What follows (step 2z, Rob's decision above): "adds" and "replaces a doubtful call" go into the main table. "Written
#   differently" stays in bxd_variant as another way to write a listed row. "Differs from a sure call" also stays there
#   for now, marked: two sure descriptions that contradict each other should not both sit in the main table, and DBA/2J
#   reads that neither side used (Wang et al. 2016) can settle them. That last choice is mine (Claude), for Rob to overrule.
#
# Inputs (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.17_mm10.sqlite (read only)
#                       data/local/sasani2022/derived/bxd_alleles_chr<N>.tsv.gz (step 2v)
#                       data/local/grcm38_ncbi/GCF_000001635.26_GRCm38.p6_genomic.fna.gz (0.86 GB, MD5 3ad10e77cd709a23731d739117f13826;
#                       ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.26_GRCm38.p6). Step 0 writes each chromosome out once as
#                       plain letters and checks it against the checksum that the Sanger alignment file names for its reference
#                       (data/local/mgp_dba2j_reads_2026-12-29/DBA_2J_chr19.cram, step 10), so the sequence is the one the calls were made on.
#                       (Changed before the first run, 29 December 2026: the plan named UCSC's mm10.2bit, but UCSC's server slowed to 40 KB a second.)
# Writes (not in git):  data/local/sasani2022/derived/new_variants_sorted.tsv.gz    one row per row of bxd_variant: its class and the callset rows it rewrites
# Writes (in git):      UMHET3/variant_browser/bxd_new_variants_sorted.tsv            class by kind and by how database 5.17 counted the row
#                       UMHET3/variant_browser/bxd_new_variants_sorted_run_info.txt
# Run from the top of the repository, at low priority:   nice -n 10 .venv/bin/python -I UMHET3/variant_browser/2y_sort_new_variants_by_sequence.py
#
import collections, datetime, gzip, hashlib, importlib.util, itertools, multiprocessing, os, platform, random, sqlite3, sys, time

# ---- Settings (fixed before the first run) ---------------------------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.17_mm10.sqlite"
DERIVED = "data/local/sasani2022/derived"
GENOME = "data/local/grcm38_ncbi/GCF_000001635.26_GRCm38.p6_genomic.fna.gz"            # NCBI's GRCm38.p6; its chromosomes are named NC_000067 (Chr 1) to NC_000085 (Chr 19) and NC_000086 (Chr X)
CHECKSUMS_FROM = "data/local/mgp_dba2j_reads_2026-12-29/DBA_2J_chr19.cram"             # its header gives the MD5 of every chromosome of the reference the Sanger reads were placed on
SORTED = "data/local/sasani2022/derived/new_variants_sorted.tsv.gz"
TABLE = "UMHET3/variant_browser/bxd_new_variants_sorted.tsv"
RUN_RECORD = "UMHET3/variant_browser/bxd_new_variants_sorted_run_info.txt"
CHROMOSOMES = [str(number) for number in range(1, 20)] + ["X"]
WORKERS = 8                                                                            # of Metis's 18 cores, at nice 10
LINK = 10                                                                              # bp between two alleles' stretches of the reference for them to share a cluster (as NEARBY_BP of step 2v)
MAX_G, MAX_C = 6, 10                                                                   # unmatched alleles of GATK's side and of the callset's side that a cluster may hold and still be compared
ON_D = ("D", "D, with heterozygous calls")                                             # verdicts of step 2v that make an allele part of GATK's description
LONGEST_ALLELE = 59                                                                    # step 2v's files cut alleles at 60 letters (as in step 2w)
CHECK_ROWS, SEED = 500, 20261229
ONLY = None                                                                            # for a trial, e.g. ["19"]: only these chromosomes; the files get "_trial" in their names
CLASSES = ["adds", "written differently", "replaces a doubtful call", "differs from a sure call", "not compared"]


def load(name):                                                                        # another step of this folder, as a module
    spec = importlib.util.spec_from_file_location(name.split(".")[0].replace("-", "_"), os.path.join(HERE, name))
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


step2v = load("2v_bxd_strains_judge_d_calls.py")


# ---- An allele as a change to the reference, and a set of alleles as a sequence ---------------------------------------------------------
def change(position, ref, alt):
    """(start, end, new): the bases reference[start:end] (0-based) are replaced by `new`. An indel is written without the base before it."""
    position, ref, alt = step2v.standard(position, ref, alt)
    if ref[0] == alt[0] and len(ref) != len(alt): return (position, position - 1 + len(ref), alt[1:])
    return (position - 1, position - 1 + len(ref), alt)


def sequenceOf(reference, low, high, changes):
    """reference[low:high] with the changes put in; None if two of them touch the same bases, or are insertions at one point."""
    parts, at, last_was_insertion_here = [], low, False
    for start, end, new in sorted(changes):
        if start < at or (start == end == at and last_was_insertion_here): return None
        parts.append(reference[at:start]); parts.append(new)
        last_was_insertion_here = start == end
        at = end
    parts.append(reference[at:high])
    return "".join(parts)


def sortCluster(reference, matched, g_side, c_side):
    """g_side, c_side: lists of (change, is_sure) for the unmatched alleles. Returns for each allele of g_side: its class and the places in c_side it rewrites."""
    if not c_side: return [("adds", ())] * len(g_side)
    if len(g_side) > MAX_G or len(c_side) > MAX_C: return [("not compared", ())] * len(g_side)
    everything = matched + [item[0] for item in g_side] + [item[0] for item in c_side]
    low, high = min(start for start, _end, _new in everything) - 5, max(end for _start, end, _new in everything) + 5
    of_callset = {}                                                                    # sequence -> the smallest set of callset alleles that gives it
    for size in range(1, len(c_side) + 1):
        for chosen in itertools.combinations(range(len(c_side)), size):
            sequence = sequenceOf(reference, low, high, matched + [c_side[at][0] for at in chosen])
            if sequence is not None: of_callset.setdefault(sequence, chosen)
    result = [None] * len(g_side)
    for size in range(len(g_side), 0, -1):                                             # the largest sets first: the fullest account of what was rewritten
        for chosen in itertools.combinations(range(len(g_side)), size):
            if any(result[at] is not None for at in chosen): continue
            sequence = sequenceOf(reference, low, high, matched + [g_side[at][0] for at in chosen])
            if sequence is not None and sequence in of_callset:
                for at in chosen: result[at] = ("written differently", of_callset[sequence])
    rest = "differs from a sure call" if any(is_sure for _change, is_sure in c_side) else "replaces a doubtful call"
    return [item if item is not None else (rest, ()) for item in result]


# ---- Step 0. The reference sequence, one file of plain letters per chromosome, checked ---------------------------------------------------
def prepareGenome():
    """Writes chr<N>.txt beside GENOME for each chromosome that is not there yet, and checks each against the Sanger file's checksum. Returns words for the run record."""
    folder = os.path.dirname(GENOME)
    wanted = {"NC_0000%02d" % (66 + number): str(number) for number in range(1, 20)}; wanted["NC_000086"] = "X"
    if all(os.path.exists(os.path.join(folder, "chr%s.txt" % name)) for name in wanted.values()): return "the chromosome files of an earlier run were used"
    import pysam
    with pysam.AlignmentFile(CHECKSUMS_FROM, "rc") as reads: checksum = {s["SN"]: s["M5"] for s in reads.header.to_dict()["SQ"]}
    name, parts, done = None, [], 0
    def finish():
        nonlocal done
        if name is None: return
        sequence = "".join(parts).upper()
        assert hashlib.md5(sequence.encode("ascii")).hexdigest() == checksum[name], "Chr %s of NCBI's file is not the sequence the Sanger reads were placed on" % name
        with open(os.path.join(folder, "chr%s.txt" % name), "w") as out: out.write(sequence)
        done += 1
    with gzip.open(GENOME, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                finish(); parts = []
                name = wanted.get(line[1:].split(".")[0])
                if done == len(wanted): break
            elif name is not None: parts.append(line.rstrip("\n"))
        else: finish()
    assert done == len(wanted), "only %d of %d chromosomes found" % (done, len(wanted))
    return "%d chromosomes written from NCBI's GRCm38.p6, each with the MD5 the Sanger alignment file names for its reference" % done


def chromosomeOf(chromosome):
    with open(os.path.join(os.path.dirname(GENOME), "chr%s.txt" % chromosome)) as handle: return handle.read()


def oneChromosome(chromosome):
    started = time.time()
    reference = chromosomeOf(chromosome)

    # Step 1: the two descriptions
    database = sqlite3.connect("file:%s?mode=ro" % DATABASE, uri=True)
    callset = {}                                                                       # standard allele -> (variant id, the callset was sure)
    for variant_id, position, ref, call_b, call_d, before in database.execute("SELECT id, position, ref, call_B, call_D, call_before_fill FROM variant WHERE chromosome = ? AND kind IN ('SNP', 'indel')", (chromosome,)):
        original = [part.strip()[2:] for part in (before or "").split(";") if part.strip().startswith("D:")]
        call = original[0] if original else (call_d or "")
        if call == "no call": call = ""
        state = step2v.D_STATES[step2v.stateOfD(call, call_b or "")]
        if state not in ("sure, differs from B", "two alleles", "thin, differs from B"): continue
        for allele in call.replace("?", "").split("/"):
            if allele and allele != ref and set(allele) <= set("ACGT") and set(ref) <= set("ACGT"): callset.setdefault(step2v.standard(position, ref, allele), (variant_id, state == "sure, differs from B"))
    new_rows = {}                                                                      # standard allele -> (id in bxd_variant, kind, near_variant_id)
    for row_id, position, ref, alt, kind, near in database.execute("SELECT id, position, ref, alt, kind, near_variant_id FROM bxd_variant WHERE chromosome = ?", (chromosome,)):
        new_rows[step2v.standard(position, ref, alt)] = (row_id, kind, near)
    database.close()
    gatk, cut = set(), 0
    with gzip.open(os.path.join(DERIVED, "bxd_alleles_chr%s.tsv.gz" % chromosome), "rt") as handle:
        next(handle)
        for line in handle:
            position, ref, alt, verdict = line.split("\t", 4)[:4]
            if verdict not in ON_D: continue
            if len(ref) > LONGEST_ALLELE or len(alt) > LONGEST_ALLELE: cut += 1; continue
            gatk.add((int(position), ref, alt))
    missing = [key for key in new_rows if key not in gatk]
    assert not missing, "rows of bxd_variant that are not among GATK's alleles on D: %d" % len(missing)

    # Step 2: clusters. Each item: (start, end, side, key, change); side "M" matched, "G" GATK's alone, "C" the callset's alone
    items = []
    for key in gatk | set(callset):
        start, end, new = change(*key)
        items.append((start, end, "M" if key in gatk and key in callset else "G" if key in gatk else "C", key, (start, end, new)))
    items.sort(key=lambda item: (item[0], item[1]))
    rows, tally, examples = [], collections.Counter(), collections.defaultdict(list)
    cluster, reach = [], -10 ** 9

    def close(cluster):                                                                # Steps 3 and 4 for one cluster
        g_side = [item for item in cluster if item[2] == "G"]
        if not any(item[3] in new_rows for item in g_side): return
        c_side = [item for item in cluster if item[2] == "C"]
        matched = [item[4] for item in cluster if item[2] == "M"]
        sorted_here = sortCluster(reference, matched, [(item[4], None) for item in g_side], [(item[4], callset[item[3]][1]) for item in c_side])
        for item, (name, rewrites) in zip(g_side, sorted_here):
            if item[3] not in new_rows: continue                                       # an allele "D, with heterozygous calls" that is no row of bxd_variant
            row_id, kind, near = new_rows[item[3]]
            same_as = [callset[c_side[at][3]][0] for at in rewrites]
            rows.append((row_id, chromosome, item[3][0], item[3][1], item[3][2], kind, "beside a listed indel" if near is not None else "new", name, ",".join(map(str, same_as))))
            tally[(kind, "beside a listed indel" if near is not None else "new", name)] += 1
            if len(examples[name]) < 4 and c_side:
                examples[name].append("chr%s:%d %s>%s  |  callset: %s" % (chromosome, item[3][0], item[3][1][:20], item[3][2][:20], "; ".join("%d %s>%s%s" % (c[3][0], c[3][1][:20], c[3][2][:20], " (sure)" if callset[c[3]][1] else "") for c in c_side[:4])))

    for item in items:
        if item[0] > reach + LINK and cluster: close(cluster); cluster = []
        cluster.append(item); reach = max(reach, item[1]) if len(cluster) > 1 else item[1]
    if cluster: close(cluster)
    return {"chromosome": chromosome, "rows": rows, "tally": tally, "examples": examples, "callset": len(callset), "gatk": len(gatk), "matched": len(gatk & set(callset)), "cut": cut, "new_rows": len(new_rows),
            "seconds": time.time() - started}


def check():
    """A known answer: an indel in a tandem repeat moved one unit to the right gives the same sequence; made one base longer, it does not."""
    database = sqlite3.connect("file:%s?mode=ro" % DATABASE, uri=True)
    pool = database.execute("SELECT position, ref, alt, repeat_unit FROM variant WHERE chromosome = '19' AND kind = 'indel' AND repeat_class = 'STR' AND length(repeat_unit) BETWEEN 2 AND 6 AND alt NOT LIKE '%,%' ORDER BY id").fetchall()
    database.close()
    reference = chromosomeOf("19")
    found_same, found_different, tried = 0, 0, 0
    for position, ref, alt, unit in random.Random(SEED).sample(pool, min(CHECK_ROWS, len(pool))):
        position, ref, alt = step2v.standard(position, ref, alt)
        length = abs(len(ref) - len(alt))
        if length == 0 or length % len(unit) or ref[0] != alt[0]: continue
        moved_position = position + len(unit)                                          # the same indel, written one unit to the right
        base = reference[moved_position - 1]
        moved = (moved_position, base + reference[moved_position:moved_position + length], base) if len(ref) > len(alt) else (moved_position, base, base + alt[1:1 + length])
        whole = lambda variant: sequenceOf(reference, position - 20, position + 80, [change(*variant)])
        if whole((position, ref, alt)) != whole(moved): continue                       # not a clean repeat there: the move changes the sequence, so it is no test
        tried += 1
        result = sortCluster(reference, [], [(change(*moved), None)], [(change(position, ref, alt), True)])
        found_same += result[0][0] == "written differently"
        longer = (position, ref + reference[position - 1 + len(ref)], alt) if len(ref) > len(alt) else (position, ref, alt + "A" if not alt.endswith("A") else alt + "C")
        result = sortCluster(reference, [], [(change(*longer), None)], [(change(position, ref, alt), True)])
        found_different += result[0][0] == "differs from a sure call"
    return tried, found_same, found_different


def main():
    started = time.time()
    genome_words = prepareGenome()
    tried, found_same, found_different = check()
    lines = ["2y_sort_new_variants_by_sequence.py, run %s on %s (%s, Python %s), " % (datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.platform(), platform.python_version()),
             "The plan was fixed before the run (see the header of the code).", "", "The reference sequence: %s." % genome_words,
             "Check: %d indels of the callset in tandem repeats. Moved one repeat unit to the right, found to be the same change: %d. Made one base longer, found to differ: %d. (Both should be %d.)" % (tried, found_same, found_different, tried)]
    if found_same != tried or found_different != tried:
        print("\n".join(lines)); sys.exit("STOPPED: the comparison of sequences does not give the known answers.")
    chromosomes = ONLY if ONLY else CHROMOSOMES
    with multiprocessing.Pool(min(WORKERS, len(chromosomes))) as pool: results = pool.map(oneChromosome, chromosomes, chunksize=1)
    tally = collections.Counter()
    for result in results: tally.update(result["tally"])
    suffix = "_trial" if ONLY else ""
    with gzip.open(SORTED.replace(".tsv.gz", suffix + ".tsv.gz"), "wt", compresslevel=6) as out:
        out.write("id\tchromosome\tposition\tref\talt\tkind\tin_database_5.17\tclass\trewrites_variant_ids\n")
        for result in results:
            for row in sorted(result["rows"], key=lambda row: row[2]): out.write("%d\t%s\t%d\t%s\t%s\t%s\t%s\t%s\t%s\n" % row)
    with open(TABLE.replace(".tsv", suffix + ".tsv"), "w", encoding="utf-8") as out:
        out.write("kind\tin_database_5.17\tclass\trows\n")
        for kind in ("SNP", "indel"):
            for counted in ("new", "beside a listed indel"):
                for name in CLASSES:
                    if tally[(kind, counted, name)]: out.write("%s\t%s\t%s\t%d\n" % (kind, counted, name, tally[(kind, counted, name)]))
    lines[0] += "%.0f seconds%s" % (time.time() - started, "; TRIAL on chromosomes " + ", ".join(ONLY) if ONLY else "")
    lines += ["", "Alleles: the callset's description of DBA/2J %s; GATK's description from the BXD strains %s (%s more were cut at 60 letters and left out); written alike in both %s." % (
                  format(sum(r["callset"] for r in results), ","), format(sum(r["gatk"] for r in results), ","), format(sum(r["cut"] for r in results), ","), format(sum(r["matched"] for r in results), ",")),
              "Rows of bxd_variant sorted: %s of %s." % (format(sum(tally.values()), ","), format(sum(r["new_rows"] for r in results), ",")), "",
              "The class of each row of bxd_variant, by kind and by how database 5.17 counted it",
              "  %-8s %-24s %10s  " % ("kind", "in database 5.17", "rows") + "  ".join("%26s" % name for name in CLASSES)]
    for kind in ("SNP", "indel"):
        for counted in ("new", "beside a listed indel"):
            total = sum(tally[(kind, counted, name)] for name in CLASSES)
            if total: lines.append("  %-8s %-24s %10s  " % (kind, counted, format(total, ",")) + "  ".join("%16s (%5.1f%%)" % (format(tally[(kind, counted, name)], ","), 100.0 * tally[(kind, counted, name)] / total) for name in CLASSES))
    total = sum(tally.values())
    lines.append("  %-8s %-24s %10s  " % ("all", "", format(total, ",")) + "  ".join("%16s (%5.1f%%)" % (format(sum(n for key, n in tally.items() if key[2] == name), ","), 100.0 * sum(n for key, n in tally.items() if key[2] == name) / max(total, 1)) for name in CLASSES))
    lines += ["", "Examples (the row of bxd_variant, then the unmatched callset alleles of its cluster)"]
    for name in CLASSES[1:]:
        lines.append("  %s" % name)
        for text in [e for r in results for e in r["examples"][name]][:6]: lines.append("    " + text)
    lines += ["", "Chromosomes: " + ", ".join("%s (%.0f s)" % (r["chromosome"], r["seconds"]) for r in results)]
    with open(RUN_RECORD.replace(".txt", suffix + ".txt"), "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
