#
# 2x_new_variants_by_epoch.py - Step 2x of the founder variant database: are the variants that the BXD strains added carried in every epoch?
#
# Written by Claude (Fable 5.2) for Rob Williams, 29 December 2026. The plan below was fixed and committed before the first run.
#
#   Why. Database 5.17 holds 221,561 variants that the sequenced BXD strains place on the D haplotype and that the founders' callset
#   lacks (table bxd_variant). Rob Williams, 29 December 2026: "The 222k new variants that the founders' lack: Can you comment on
#   the level of support that these variants have in epochs 1 and 2 versus all higher number epochs. This will give us an idea of
#   whether these BXD-derived variants are enriched in BXD de novos."
#
#   The model. The family was made in epochs, each from fresh C57BL/6J and DBA/2J mice of the Jackson Laboratory: epochs 1 and 2
#   by Ben Taylor (crosses of about 1970 and of the early 1990s), epochs 3a to 6 from the late 1990s on.
#     - A variant that DBA/2J already carried at the first cross is on the D haplotype of every epoch.
#     - A variant that arose in the DBA/2J colony between two crosses is on the D haplotype only of the epochs made after it
#       arose: the reference in the early epochs, the variant in the later ones.
#     - A variant that arose inside one strain is in that strain alone.
#   Step 2v's verdict "D" asks that an allele be homozygous in 90% of all the samples with the D haplotype, of every epoch
#   together. Epochs 1 and 2 are 32 of the 153 samples (21%), so a variant missing from them should fail that rule, unless few
#   early samples happen to have the D haplotype at that place. This step counts how many got through, and what was left behind.
#
#   The steps, for each chromosome (one process each):
#     1. Read the joint GATK calls of Sasani et al. 2022 and work out each sample's haplotype in each 100 kb bin, with the code
#        and settings of step 2v, from the same anchors (the sure B-D SNPs of database 5.16).
#        Check: every allele of bxd_variant must again get step 2v's verdict "D".
#     2. Each sample's epoch: GeneNetwork's case attribute Epoch (1, 2, 3a, 3b, 4, 5, 6), by the strain in the sample's name.
#        Seven sequenced strains (BXD221 to BXD227) have no epoch in GeneNetwork: they are counted with the later epochs.
#        EARLY is epochs 1 and 2; LATER is everything else (Rob's split).
#     3. For every allele and every epoch, among the samples with the D haplotype there and a call on MIN_DEPTH or more reads:
#        how many are homozygous for the allele, heterozygous, reference, or carry another allele. The same for the B haplotype.
#     4. The pattern of each allele (the shares are of the D-haplotype samples with a call):
#          "every epoch"            homozygous in SHARE of the early samples and in SHARE of the later samples
#          "later epochs only"      reference in SHARE of the early samples, homozygous in SHARE of the later samples
#          "early epochs only"      homozygous in SHARE of the early samples, reference in SHARE of the later samples
#          "in between"             anything else
#          "too few early samples"  fewer than MIN_EARLY early samples (or MIN_LATER later samples) with the D haplotype and a call
#     5. The classes compared:
#          new SNPs and new short indels    rows of bxd_variant that are counted as new (near_variant_id is empty)
#          indels beside a listed indel     rows of bxd_variant within 10 bp of an indel the database lists for D (not counted as new)
#          control SNPs and control indels  alleles the database (5.16) was already sure of for DBA/2J, with step 2v's verdict "D":
#                                           the Sanger DBA/2J animal carries them, so they show what variants known to be old look like
#        If the new variants were enriched for changes that arose in the colony after the first crosses, they would show more
#        "later epochs only" and "in between" than the controls, and lower support in epochs 1 and 2 than in the later epochs.
#     6. What was left behind (a count only; no call is made or changed): among ALL alleles of the BXD file, those with the
#        pattern "later epochs only" or "early epochs only" whose B-haplotype samples are reference (SHARE of MIN_STRAINS or
#        more). These are the candidates for variants that arose in the colony between crosses. They are counted by kind and by
#        what database 5.16 has for DBA/2J at that allele.
#     Added after the trial on Chr 19 (Claude, 29 December 2026). The trial put 5% to 7% of the new variants "in between",
#     against 0.6% of the control SNPs, with no allele "later epochs only". "In between" does not say on which side support
#     fell short, or by how much: with 5 to 9 early samples, one heterozygous call is enough. So Table 4 was added: for each
#     class, the alleles by the share of early samples and of later samples that are homozygous, each in four bands (under
#     10%, 10% to 50%, 50% to 90%, 90% or more). A variant that arose between crosses sits at "early under 10%, later 90% or more".
#   Not done here: nothing is written to the database, and no epoch-specific variant is called. Variants private to one strain
#   are not looked for.
#
# Inputs (not in git):  data/local/sasani2022/Merged_gvcf_files_all_chromosomes_recalibrated_all_variants_PASSED.recode.vcf.gz and bxd_vcf.tbi (step 2u)
#                       data/local/founder_db/UMHET3_founder_variants_v5.16_mm10.sqlite (the anchors and the controls, read only)
#                       data/local/founder_db/UMHET3_founder_variants_v5.17_mm10.sqlite (table bxd_variant, read only)
#                       data/local/census_2026-12-25/genenetwork/bxd_case_attributes.json (GeneNetwork's case attributes, fetched 25 December 2026)
# Writes (not in git):  data/local/sasani2022/derived/new_variants_by_epoch_chr<N>.tsv.gz   one row per allele of bxd_variant, its counts and pattern
#                       data/local/sasani2022/derived/epoch_candidates_chr<N>.tsv.gz        the alleles of step 6, with their counts
# Writes (in git):      UMHET3/variant_browser/bxd_new_variants_by_epoch.tsv                    class by pattern, and class by epoch
#                       UMHET3/variant_browser/bxd_new_variants_by_epoch_run_info.txt
# Run from the top of the repository, at low priority:   nice -n 10 .venv/bin/python -I UMHET3/variant_browser/2x_new_variants_by_epoch.py
#
import collections, datetime, gzip, importlib.util, json, multiprocessing, os, platform, re, sqlite3, sys, time
import numpy, pysam

# ---- Settings (fixed before the first run) ---------------------------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
DATABASE_ANCHORS = "data/local/founder_db/UMHET3_founder_variants_v5.16_mm10.sqlite"   # as step 2v read it
DATABASE_NEW = "data/local/founder_db/UMHET3_founder_variants_v5.17_mm10.sqlite"       # holds bxd_variant
ATTRIBUTES = "data/local/census_2026-12-25/genenetwork/bxd_case_attributes.json"
DERIVED = "data/local/sasani2022/derived"
TABLE = "UMHET3/variant_browser/bxd_new_variants_by_epoch.tsv"
RUN_RECORD = "UMHET3/variant_browser/bxd_new_variants_by_epoch_run_info.txt"
CHROMOSOMES = [str(number) for number in range(1, 20)] + ["X"]
WORKERS = 8                                                                            # of Metis's 18 cores, at nice 10
EPOCHS = ["1", "2", "3a", "3b", "4", "5", "6", "none given"]
EARLY = ("1", "2")                                                                     # Rob's split: epochs 1 and 2 against all later ones
SHARE = 0.90                                                                           # as in step 2v
MIN_EARLY = 5                                                                          # early samples with the D haplotype and a call, for a pattern
MIN_LATER = 15                                                                         # later samples, the same
MIN_STRAINS = 20                                                                       # B-haplotype samples with a call, for step 6
ONLY = None                                                                            # for a trial, e.g. ["19"]: only these chromosomes, and the files get "_trial" in their names
BANDS = ["under 10%", "10% to 50%", "50% to 90%", "90% or more"]                       # of the share of samples homozygous (Table 4, added after the trial)
BAND_EDGES = [0.10, 0.50, 0.90]
PATTERNS = ["every epoch", "later epochs only", "early epochs only", "in between", "too few early samples"]
CLASSES = ["new SNPs", "new short indels", "indels beside a listed indel", "control SNPs", "control indels"]


def load(name):                                                                        # another step of this folder, as a module
    spec = importlib.util.spec_from_file_location(name.split(".")[0].replace("-", "_"), os.path.join(HERE, name))
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


step2v = load("2v_bxd_strains_judge_d_calls.py")
HOM_REF, HET, HOM_ALT, OTHER = step2v.HOM_REF, step2v.HET, step2v.HOM_ALT, step2v.OTHER
CODES = (HOM_ALT, HET, HOM_REF, OTHER)                                                 # the order of the counts: homozygous, heterozygous, reference, another allele


# ---- Step 2. The epoch of each sample ---------------------------------------------------------------------------------------------------
def strainOf(sample):
    """'sample_4512-JFI-0361_BXD001_TyJ_phased_possorted_bam' -> 'BXD1'; 'BXD65a_RwwJ' -> 'BXD65a'; the parents -> None."""
    found = re.search(r"_BXD0*(\d+)([ab]?)", sample)
    return "BXD%s%s" % found.groups() if found else None


def epochs(names):
    """For each BXD sample, in the order of the file: its place in EPOCHS."""
    with open(ATTRIBUTES, encoding="utf-8") as handle:
        epoch_of = {row["strain"]: str(row["case_attributes"].get("Epoch") or "").strip() for row in json.load(handle)["data"]["values"]}
    result = []
    for name in names:
        strain = strainOf(name)
        if strain is None: continue
        epoch = epoch_of.get(strain, "")
        result.append(EPOCHS.index(epoch) if epoch in EPOCHS else EPOCHS.index("none given"))
    return numpy.array(result)


# ---- Step 3. The counts of every allele, by epoch and haplotype -------------------------------------------------------------------------
def countByEpoch(places, matrix, state, epoch_of_sample):
    """alleles x epochs x (D, B) x (homozygous, heterozygous, reference, another allele): the samples with that haplotype there."""
    counts = numpy.zeros((len(places), len(EPOCHS), 2, 4), dtype=numpy.int16)
    for epoch in range(len(EPOCHS)):
        columns = numpy.flatnonzero(epoch_of_sample == epoch)
        if not len(columns): continue
        for start in range(0, len(places), 200000):
            stop = min(len(places), start + 200000)
            calls = matrix[start:stop][:, columns]
            here = state[(places[start:stop] // step2v.BIN).astype(numpy.int64)][:, columns]
            for side, haplotype in enumerate((step2v.HAP_D, step2v.HAP_B)):
                on = here == haplotype
                for column, code in enumerate(CODES): counts[start:stop, epoch, side, column] = ((calls == code) & on).sum(axis=1)
    return counts


# ---- Step 4. The pattern of every allele ------------------------------------------------------------------------------------------------
def patterns(counts):
    """For each allele: its place in PATTERNS, and the early and later counts on the D haplotype (samples, homozygous, heterozygous, reference)."""
    early_epochs = [EPOCHS.index(epoch) for epoch in EARLY]
    later_epochs = [number for number in range(len(EPOCHS)) if number not in early_epochs]
    early, later = counts[:, early_epochs, 0, :].sum(axis=1).astype(numpy.int32), counts[:, later_epochs, 0, :].sum(axis=1).astype(numpy.int32)
    n_early, n_later = early.sum(axis=1), later.sum(axis=1)
    hom_early, ref_early, hom_later, ref_later = early[:, 0], early[:, 2], later[:, 0], later[:, 2]
    pattern = numpy.full(len(counts), PATTERNS.index("in between"), dtype=numpy.uint8)
    pattern[(hom_early >= SHARE * n_early) & (hom_later >= SHARE * n_later)] = PATTERNS.index("every epoch")
    pattern[(ref_early >= SHARE * n_early) & (hom_later >= SHARE * n_later)] = PATTERNS.index("later epochs only")
    pattern[(hom_early >= SHARE * n_early) & (ref_later >= SHARE * n_later)] = PATTERNS.index("early epochs only")
    pattern[(n_early < MIN_EARLY) | (n_later < MIN_LATER)] = PATTERNS.index("too few early samples")
    return pattern, early, later


def oneChromosome(chromosome):
    started = time.time()
    names = step2v.sampleNames()
    bxd = numpy.array([strainOf(name) is not None for name in names])
    epoch_of_sample = epochs(names)
    with pysam.TabixFile(step2v.BXD_CALLS, index=step2v.BXD_INDEX) as calls:
        places, refs, alts, matrix = step2v.readCalls(calls.fetch("chr" + chromosome), len(names))
    index = {}
    for row, key in enumerate(zip(places.tolist(), refs, alts)): index.setdefault(key, row)

    # Step 1: the haplotypes, as step 2v worked them out
    database = sqlite3.connect("file:%s?mode=ro" % DATABASE_ANCHORS, uri=True)
    rows = database.execute("SELECT position, ref, alt, kind, call_B, call_D FROM variant WHERE chromosome = ? AND kind IN ('SNP', 'indel') ORDER BY position", (chromosome,)).fetchall()
    database.close()
    is_anchor = numpy.zeros(len(places), dtype=bool)
    d_state = numpy.full(len(places), len(step2v.D_STATES), dtype=numpy.uint8)         # what database 5.16 has for DBA/2J at this allele (len(D_STATES) = not in the database)
    control = numpy.zeros(len(places), dtype=bool)                                     # an allele the database was sure of for DBA/2J
    for position, ref, alt, kind, call_b, call_d in rows:
        state_here = step2v.stateOfD(call_d, call_b)
        if kind == "SNP" and state_here == 0 and len(ref) == 1 and len(call_d) == 1:
            row = index.get((position, ref, call_d))
            if row is not None: is_anchor[row] = True
        called = [allele for allele in call_d.replace("?", "").split("/") if allele and allele != ref]
        for allele in (called if called else alt.split(",")):
            row = index.get(step2v.standard(position, ref, allele))
            if row is None: continue
            d_state[row] = min(d_state[row], state_here)
            if state_here == 0 and called: control[row] = True
    n_bins = int(places.max() // step2v.BIN) + 1
    state, _before_fill = step2v.haplotypes(places, matrix[:, bxd], is_anchor, n_bins)
    _counts, verdict = step2v.judge(places, matrix[:, bxd], state)
    strict = verdict == step2v.VERDICTS.index("D")
    control &= strict                                                                  # the controls: sure in the database, and "D" by the strains

    # Steps 3 and 4
    counts = countByEpoch(places, matrix[:, bxd], state, epoch_of_sample)
    pattern, early, later = patterns(counts)
    is_snp = numpy.array([len(r) == 1 and len(a) == 1 for r, a in zip(refs, alts)])

    # Step 5: the classes
    class_of = numpy.full(len(places), -1, dtype=numpy.int8)
    class_of[control & is_snp] = CLASSES.index("control SNPs")
    class_of[control & ~is_snp] = CLASSES.index("control indels")
    database = sqlite3.connect("file:%s?mode=ro" % DATABASE_NEW, uri=True)
    new_rows = database.execute("SELECT id, position, ref, alt, kind, near_variant_id FROM bxd_variant WHERE chromosome = ? ORDER BY position", (chromosome,)).fetchall()
    database.close()
    not_found, not_strict = 0, 0
    suffix = "_trial" if ONLY else ""
    with gzip.open(os.path.join(DERIVED, "new_variants_by_epoch_chr%s%s.tsv.gz" % (chromosome, suffix)), "wt", compresslevel=4) as out:
        out.write("id\tposition\tref\talt\tclass\tpattern\tearly_D_samples\tearly_homozygous\tearly_heterozygous\tearly_reference\tlater_D_samples\tlater_homozygous\tlater_heterozygous\tlater_reference\n")
        for variant_id, position, ref, alt, kind, near in new_rows:
            row = index.get(step2v.standard(position, ref, alt))
            if row is None: not_found += 1; continue
            if not strict[row]: not_strict += 1
            class_of[row] = CLASSES.index("indels beside a listed indel" if near is not None else "new SNPs" if kind == "SNP" else "new short indels")
            out.write("%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\n" % (variant_id, position, ref, alt, CLASSES[class_of[row]], PATTERNS[pattern[row]],
                      "\t".join(str(int(v)) for v in (early[row].sum(), early[row, 0], early[row, 1], early[row, 2])),
                      "\t".join(str(int(v)) for v in (later[row].sum(), later[row, 0], later[row, 1], later[row, 2]))))

    by_pattern, by_epoch = collections.Counter(), collections.Counter()
    for number, name in enumerate(CLASSES):
        mine = class_of == number
        for code, n in zip(*numpy.unique(pattern[mine], return_counts=True)): by_pattern[(name, PATTERNS[int(code)])] += int(n)
        for epoch, epoch_name in enumerate(EPOCHS):                                    # pooled over the alleles of the class: D samples and how many are homozygous; B samples and how many are reference
            d, b = counts[mine, epoch, 0, :].astype(numpy.int64).sum(axis=0), counts[mine, epoch, 1, :].astype(numpy.int64).sum(axis=0)
            by_epoch[(name, epoch_name, "D samples")] += int(d.sum()); by_epoch[(name, epoch_name, "D homozygous")] += int(d[0]); by_epoch[(name, epoch_name, "D heterozygous")] += int(d[1]); by_epoch[(name, epoch_name, "D reference")] += int(d[2])
            by_epoch[(name, epoch_name, "B samples")] += int(b.sum()); by_epoch[(name, epoch_name, "B reference")] += int(b[2])

    # Table 4 (added after the trial): the early and the later share of homozygous samples, in bands
    enough = (early.sum(axis=1) >= MIN_EARLY) & (later.sum(axis=1) >= MIN_LATER)
    early_band = numpy.digitize(early[:, 0] / numpy.maximum(early.sum(axis=1), 1), BAND_EDGES)
    later_band = numpy.digitize(later[:, 0] / numpy.maximum(later.sum(axis=1), 1), BAND_EDGES)
    by_band = collections.Counter()
    for number, name in enumerate(CLASSES):
        mine = (class_of == number) & enough
        for pair, n in zip(*numpy.unique(early_band[mine] * 4 + later_band[mine], return_counts=True)): by_band[(name, BANDS[int(pair) // 4], BANDS[int(pair) % 4])] += int(n)

    # Step 6: what was left behind
    b_all = counts[:, :, 1, :].astype(numpy.int32).sum(axis=1)
    b_is_reference = (b_all.sum(axis=1) >= MIN_STRAINS) & (b_all[:, 2] >= SHARE * b_all.sum(axis=1))
    candidates = collections.Counter()
    with gzip.open(os.path.join(DERIVED, "epoch_candidates_chr%s%s.tsv.gz" % (chromosome, suffix)), "wt", compresslevel=4) as out:
        out.write("position\tref\talt\tkind\tpattern\tdba2j_in_database_5.16\tverdict_step_2v\tearly_D_samples\tearly_homozygous\tearly_reference\tlater_D_samples\tlater_homozygous\tlater_reference\t" + "\t".join("epoch_%s_D_samples\tepoch_%s_homozygous" % (e, e) for e in EPOCHS) + "\n")
        for wanted in ("later epochs only", "early epochs only"):
            for row in numpy.flatnonzero((pattern == PATTERNS.index(wanted)) & b_is_reference).tolist():
                kind = "SNP" if is_snp[row] else "indel"
                in_database = step2v.D_STATES[d_state[row]] if d_state[row] < len(step2v.D_STATES) else "not in the database"
                candidates[(wanted, kind, in_database)] += 1
                out.write("%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (places[row], refs[row][:60], alts[row][:60], kind, wanted, in_database, step2v.VERDICTS[verdict[row]],
                          "\t".join(str(int(v)) for v in (early[row].sum(), early[row, 0], early[row, 2], later[row].sum(), later[row, 0], later[row, 2])),
                          "\t".join("%d\t%d" % (counts[row, e, 0, :].sum(), counts[row, e, 0, 0]) for e in range(len(EPOCHS)))))
    return {"chromosome": chromosome, "alleles": len(places), "new_rows": len(new_rows), "not_found": not_found, "not_strict": not_strict, "by_pattern": by_pattern, "by_epoch": by_epoch, "by_band": by_band,
            "candidates": candidates, "samples_by_epoch": [int((epoch_of_sample == e).sum()) for e in range(len(EPOCHS))], "seconds": time.time() - started}


# ---- Every chromosome, the tables and the run record ------------------------------------------------------------------------------------
def main():
    started = time.time()
    chromosomes = ONLY if ONLY else CHROMOSOMES
    with multiprocessing.Pool(min(WORKERS, len(chromosomes))) as pool: results = pool.map(oneChromosome, chromosomes, chunksize=1)
    by_pattern, by_epoch, by_band, candidates = collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter()
    for result in results: by_pattern.update(result["by_pattern"]); by_epoch.update(result["by_epoch"]); by_band.update(result["by_band"]); candidates.update(result["candidates"])
    samples = results[0]["samples_by_epoch"]

    lines = []
    def say(text=""): lines.append(text)
    say("2x_new_variants_by_epoch.py, run %s on %s (%s, Python %s, numpy %s, pysam %s), %.0f seconds%s" % (
        datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.platform(), platform.python_version(), numpy.__version__, pysam.__version__, time.time() - started,
        "; TRIAL on chromosomes " + ", ".join(ONLY) if ONLY else ""))
    say("The plan was fixed before the run (see the header of the code).")
    say()
    say("BXD samples by epoch (GeneNetwork's case attribute Epoch): " + ", ".join("%s: %d" % (name, n) for name, n in zip(EPOCHS, samples)))
    say("EARLY (epochs %s): %d samples. LATER: %d samples." % (" and ".join(EARLY), sum(n for name, n in zip(EPOCHS, samples) if name in EARLY), sum(n for name, n in zip(EPOCHS, samples) if name not in EARLY)))
    say("Check: %d rows of bxd_variant read; %d not found again in the BXD file; %d not given the verdict D again (both should be 0)." % (
        sum(r["new_rows"] for r in results), sum(r["not_found"] for r in results), sum(r["not_strict"] for r in results)))
    say()
    say("Table 1. The pattern of each allele (shares are of the samples with the D haplotype there and a call; SHARE = %.2f; at least %d early and %d later samples)" % (SHARE, MIN_EARLY, MIN_LATER))
    say("  %-30s %12s  " % ("class", "alleles") + "  ".join("%22s" % name for name in PATTERNS))
    for name in CLASSES:
        total = sum(by_pattern[(name, p)] for p in PATTERNS)
        say("  %-30s %12s  " % (name, format(total, ",")) + "  ".join("%13s (%5.2f%%)" % (format(by_pattern[(name, p)], ","), 100.0 * by_pattern[(name, p)] / max(total, 1)) for p in PATTERNS))
    say()
    say("Table 2. Support by epoch, pooled over the alleles of a class: of the samples with the D haplotype and a call, the share homozygous for the allele")
    say("  %-30s " % "class" + " ".join("%11s" % name for name in EPOCHS) + " %11s %11s" % ("early", "later"))
    def share(name, epochs_wanted, what="D homozygous", of="D samples"):
        top, bottom = sum(by_epoch[(name, e, what)] for e in epochs_wanted), sum(by_epoch[(name, e, of)] for e in epochs_wanted)
        return "%10.2f%%" % (100.0 * top / bottom) if bottom else "%11s" % "-"
    later_names = [e for e in EPOCHS if e not in EARLY]
    for name in CLASSES: say("  %-30s " % name + " ".join(share(name, [e]) for e in EPOCHS) + " " + share(name, EARLY) + " " + share(name, later_names))
    say("  the same, heterozygous:")
    for name in CLASSES: say("  %-30s " % name + " ".join(share(name, [e], "D heterozygous") for e in EPOCHS) + " " + share(name, EARLY, "D heterozygous") + " " + share(name, later_names, "D heterozygous"))
    say("  and of the samples with the B haplotype and a call, the share that are reference:")
    for name in CLASSES: say("  %-30s " % name + " ".join(share(name, [e], "B reference", "B samples") for e in EPOCHS) + " " + share(name, EARLY, "B reference", "B samples") + " " + share(name, later_names, "B reference", "B samples"))
    say()
    say("Table 3. What was left behind: all alleles of the BXD file on the D haplotype of some epochs only, with the B-haplotype samples reference (a count; no call is made)")
    states = step2v.D_STATES + ["not in the database"]
    for wanted in ("later epochs only", "early epochs only"):
        for kind in ("SNP", "indel"):
            total = sum(candidates[(wanted, kind, s)] for s in states)
            say("  %-18s %-6s %9s   DBA/2J in database 5.16: " % (wanted, kind, format(total, ",")) + "; ".join("%s %s" % (s, format(candidates[(wanted, kind, s)], ",")) for s in states if candidates[(wanted, kind, s)]))
    say()
    say("Table 4 (added after the trial on Chr 19). Alleles by the share of early samples and of later samples that are homozygous (D haplotype, with a call; at least %d early and %d later samples)" % (MIN_EARLY, MIN_LATER))
    for name in CLASSES:
        total = sum(by_band[(name, e, l)] for e in BANDS for l in BANDS)
        say("  %s: %s alleles" % (name, format(total, ",")))
        say("    %-22s " % "early / later" + " ".join("%20s" % l for l in BANDS))
        for e in BANDS: say("    %-22s " % e + " ".join("%10s (%6.3f%%)" % (format(by_band[(name, e, l)], ","), 100.0 * by_band[(name, e, l)] / max(total, 1)) for l in BANDS))
    say()
    say("Chromosomes: " + ", ".join("%s (%s alleles, %.0f s)" % (r["chromosome"], format(r["alleles"], ","), r["seconds"]) for r in results))

    table_path, record_path = (TABLE.replace(".tsv", "_trial.tsv"), RUN_RECORD.replace(".txt", "_trial.txt")) if ONLY else (TABLE, RUN_RECORD)
    with open(table_path, "w", encoding="utf-8") as out:
        out.write("table\tclass\trow\tcolumn\tvalue\n")
        for name in CLASSES:
            for p in PATTERNS: out.write("pattern\t%s\t%s\talleles\t%d\n" % (name, p, by_pattern[(name, p)]))
        for name in CLASSES:
            for e in EPOCHS:
                for what in ("D samples", "D homozygous", "D heterozygous", "D reference", "B samples", "B reference"): out.write("epoch\t%s\t%s\t%s\t%d\n" % (name, e, what, by_epoch[(name, e, what)]))
        for name in CLASSES:
            for e in BANDS:
                for l in BANDS: out.write("bands\t%s\tearly %s\tlater %s\t%d\n" % (name, e, l, by_band[(name, e, l)]))
        for (wanted, kind, s), n in sorted(candidates.items()): out.write("left behind\t%s\t%s\t%s\t%d\n" % (kind, wanted, s, n))
    with open(record_path, "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
