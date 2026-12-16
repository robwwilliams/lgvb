#
# 2m_add_tandem_repeats.py - Step 2m of the UM-HET3 & BXD Variant Browser: database version 5.7, with the repeat unit of every short indel
# that changes the length of a tandem repeat (a microsatellite or a minisatellite), and the unit's sequence for tandem-repeat structural variants
#
# Written by Claude (Opus 5.5) for Rob Williams, 13 December 2026. Rob: "Indels are listed in our pulldown. But don't we have finer
# granularity. Can I search for CA or CAG VTRs or LINEs or SINEs."
#   - The model. A short indel (table variant, kind indel) gains or loses a stretch of sequence. If that stretch is one or more whole copies
#     of a unit, and the reference carries the same unit in tandem where the indel sits, the indel changes the number of copies of a tandem
#     repeat. Its class, by the unit's length:
#       STR  (short tandem repeat): a unit of 1 to 6 bp, with at least MIN_COPIES copies in the reference
#       VNTR (variable number tandem repeat): a unit of 7 bp or more, with at least 2 copies in the reference
#     The terms and the 6/7 bp split are those of Maksimov et al. 2023 (Genome Research 33:689), Rob's paper on STR mutation in the BXD family,
#     whose reference set of mm10 repeats has STRs of 2-6 bp units and VNTRs of 7 bp or more (Rob, 13 December 2026: skip "micro" and "mini").
#     Any other indel gets no class. The unit is the shortest period of the stretch gained or lost (CACA gives CA).
#   - The motif. One repeat can be written many ways: CA, AC, TG and GT are one repeat, read from another start or the other strand. Its
#     motif is the first of those spellings in alphabetical order (CA gives AC; CAG gives AGC). The page turns what a reader types into the
#     motif the same way, so "CA" finds every CA repeat.
#   - Where the reference is read. The genome on disk is GRCm39 (data/local/ucsc_genome/mm39.2bit; there is no mm10 copy), so the indels are
#     read from the GRCm39 database of step 6, which holds the same variants under the same IDs. The copies are counted on GRCm39; they are
#     the same on mm10 wherever the two assemblies agree, which is nearly everywhere. An indel whose reference allele does not match the
#     genome is left without a class and counted below.
#   - Structural variants: step 2b already called tandem repeats among them (unit length and copies, from the inserted or deleted sequence).
#     Here each gets its unit's sequence and motif, from the first unit of that sequence, shortened to its own shortest period.
#   - Writes the columns repeat_unit, repeat_copies, repeat_motif and repeat_class of table variant, and repeat_motif and repeat_class of table
#     structural_variant, into a copy of v5.6 named v5.7 (both assemblies; database version 5.7). The transposons need nothing new: their
#     families (step 2f, Nellaker et al. 2012) are already on the page.
#
# Inputs (not in git): data/local/founder_db/UMHET3_founder_variants_v5.6_{mm10,mm39}.sqlite; data/local/ucsc_genome/mm39.2bit
# Writes (not in git): data/local/founder_db/UMHET3_founder_variants_v5.7_{mm10,mm39}.sqlite
# Writes (in git):     tandem_repeats_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 2m_add_tandem_repeats.py      (several minutes)
#
import collections, datetime, importlib.util, platform, shutil, sqlite3, time

FROM = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.6_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.6_mm39.sqlite"}
TO = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.7_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.7_mm39.sqlite"}
GENOME = "data/local/ucsc_genome/mm39.2bit"
RECORD = "tandem_repeats_run_info.txt"
MIN_COPIES = {1: 6, 2: 4, 3: 3, 4: 3, 5: 3, 6: 3}                                     # the fewest reference copies that make a microsatellite, by unit length
LONGEST_STR_UNIT = 6                                                                   # bp; longer units make a minisatellite (VNTR), which needs 2 copies

spec = importlib.util.spec_from_file_location("lift", "6_lift_to_grcm39.py")   # step 6's 2bit reader
lift = importlib.util.module_from_spec(spec); spec.loader.exec_module(lift)
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def shortestPeriod(sequence):                                                          # CACACA gives CA; CAGT gives CAGT
    for period in range(1, len(sequence) + 1):
        if len(sequence) % period == 0 and sequence[:period] * (len(sequence) // period) == sequence: return sequence[:period]


def motifOf(unit):                                                                     # the first spelling in alphabetical order, over starts and strands
    other = unit.translate(COMPLEMENT)[::-1]
    return min(s[i:] + s[:i] for s in (unit, other) for i in range(len(s)))


def changedStretch(ref, alt):                                                          # (offset in ref, the stretch gained or lost) or None if not a pure indel
    if alt in ("*", "") or alt.startswith("<"): return None
    start = 0
    while start < min(len(ref), len(alt)) and ref[start] == alt[start]: start += 1
    end = 0
    while end < min(len(ref), len(alt)) - start and ref[-1 - end] == alt[-1 - end]: end += 1
    gained, lost = alt[start:len(alt) - end], ref[start:len(ref) - end]
    if gained and lost: return None                                                    # a substitution as well: not a change of copy number
    return start, gained or lost


def copiesAround(genome, at, unit):                                                    # tandem copies of unit in the reference, before and after a 0-based place
    period, after, before = len(unit), 0, 0
    while genome[at + after * period: at + (after + 1) * period] == unit: after += 1
    while at - (before + 1) * period >= 0 and genome[at - (before + 1) * period: at - before * period] == unit: before += 1
    return before + after


def repeatOf(genome, position, ref, alt):                                              # (unit, reference copies, class) or None; position is 1-based, VCF style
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


# ---- Step 1: the short indels, on GRCm39
started, clock = datetime.datetime.now(), time.time()
counts, by_unit_length, motifs = collections.Counter(), collections.Counter(), collections.Counter()
found = {}                                                                             # variant id -> (unit, copies, motif, class)
source = sqlite3.connect("file:" + FROM["mm39"] + "?mode=ro", uri=True)
index = lift.readTwoBitIndex(GENOME)
chromosomes = [row[0] for row in source.execute("SELECT DISTINCT chromosome FROM variant")]
for chromosome in chromosomes:
    genome = lift.chromosomeSequence(GENOME, index["chr" + chromosome])
    for variant, position, ref, alt in source.execute("SELECT id, position, ref, alt FROM variant WHERE chromosome = ? AND kind = 'indel'", (chromosome,)):
        counts["short indels"] += 1
        if genome[position - 1: position - 1 + len(ref)] != ref.upper().encode(): counts["reference allele does not match GRCm39: left without a class"] += 1; continue
        repeat = repeatOf(genome, position, ref.upper(), alt.upper())
        if not repeat: counts["not a change in a tandem repeat"] += 1; continue
        unit, copies, kind = repeat
        found[variant] = (unit, copies, motifOf(unit), kind)
        counts["%s (%s)" % (kind, "microsatellite, unit 1 to 6 bp" if kind == "STR" else "minisatellite, unit of 7 bp or more")] += 1
        by_unit_length[min(len(unit), 7)] += 1; motifs[motifOf(unit)] += 1
    print(chromosome, len(found), round(time.time() - clock), "s", flush=True)
source.close()

# ---- Step 2: the structural variants that step 2b called tandem repeats (the same rows in both assemblies)
sv_found = {}
probe = sqlite3.connect("file:" + FROM["mm10"] + "?mode=ro", uri=True)
for sv, unit_length, sequence in probe.execute("SELECT id, repeat_unit, sequence FROM structural_variant WHERE repeat_unit IS NOT NULL AND sequence <> ''"):
    unit = shortestPeriod(sequence[:unit_length].upper())
    if "N" in unit: counts["structural tandem repeats with N in the unit: no motif"] += 1; continue
    sv_found[sv] = (motifOf(unit), "STR" if len(unit) <= LONGEST_STR_UNIT else "VNTR")
    counts["structural variants: tandem repeat, %s" % sv_found[sv][1]] += 1
probe.close()

# ---- Step 3: the database, version 5.7
for assembly in ("mm10", "mm39"):
    shutil.copyfile(FROM[assembly], TO[assembly])
    database = sqlite3.connect(TO[assembly])
    assert dict(database.execute("SELECT item, value FROM source"))["database version"] == "5.6", FROM[assembly]
    for column, kind in (("repeat_unit", "TEXT"), ("repeat_copies", "INTEGER"), ("repeat_motif", "TEXT"), ("repeat_class", "TEXT")):
        database.execute("ALTER TABLE variant ADD COLUMN %s %s" % (column, kind))
    database.executemany("UPDATE variant SET repeat_unit = ?, repeat_copies = ?, repeat_motif = ?, repeat_class = ? WHERE id = ?",
                         ((unit, copies, motif, kind, variant) for variant, (unit, copies, motif, kind) in found.items()))
    database.execute("CREATE INDEX IF NOT EXISTS variant_repeat_motif ON variant (repeat_motif)")
    for column in ("repeat_motif", "repeat_class"): database.execute("ALTER TABLE structural_variant ADD COLUMN %s TEXT" % column)
    database.executemany("UPDATE structural_variant SET repeat_motif = ?, repeat_class = ? WHERE id = ?", ((motif, kind, sv) for sv, (motif, kind) in sv_found.items()))
    database.execute("UPDATE source SET value = '5.7' WHERE item = 'database version'")
    database.execute("UPDATE source SET value = ? WHERE item = 'database name'", ("v5.7_" + assembly,))
    database.execute("INSERT OR REPLACE INTO source (item, value) VALUES (?, ?)", ("tandem repeats (step 2m)",
                     "variant.repeat_unit, repeat_copies (on GRCm39), repeat_motif, repeat_class (STR: unit 1-6 bp, at least 6/4/3 copies; VNTR: unit 7 bp or more, "
                     "at least 2 copies); structural_variant.repeat_motif, repeat_class; built %s" % started.strftime("%d %B %Y")))
    database.commit()
    assert database.execute("SELECT count(*) FROM variant WHERE repeat_class IS NOT NULL").fetchone()[0] == len(found)
    database.close()

# ---- Step 4: the run record
lines = ["Step 2m of the UM-HET3 & BXD Variant Browser: tandem repeats, database 5.7. " + started.strftime("%d %B %Y %H:%M") + ", Python " + platform.python_version(),
         "reference: " + GENOME + " (GRCm39); short indels read from " + FROM["mm39"], "rules: STR, unit 1-6 bp, reference copies at least " +
         ", ".join("%d for %d bp" % (n, k) for k, n in MIN_COPIES.items()) + "; VNTR, unit 7 bp or more, at least 2 copies", ""]
lines += ["%-75s %10d" % (name, n) for name, n in sorted(counts.items())]
lines += ["", "short indels in tandem repeats, by unit length (7 = 7 bp or more):"] + ["  %d bp  %10d" % (k, n) for k, n in sorted(by_unit_length.items())]
lines += ["", "the 25 commonest motifs among short indels:"] + ["  %-12s %10d" % (m, n) for m, n in motifs.most_common(25)]
lines += ["", "seconds: %d" % round(time.time() - clock)]
open(RECORD, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
