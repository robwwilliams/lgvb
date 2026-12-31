#
# 2s_recount_haplotype_bins.py - Step 2s of the founder variant database: the haplotype bins counted again from the calls of version 5.15
#
# Written by Claude (Fable 5.2) for Rob Williams, 28 December 2026. Rob: "Yes, please export the browser page and build next package."
#
#   The model. The table haplotype_bin says, for each 100 kb bin, at how many confident SNPs each pair of founders differs, and
#   from that which founders share a haplotype there (two founders are alike if they differ at no more than ALIKE_MAX confident
#   SNPs). Step 2r made 383,265 more SNPs confident by filling founder calls, so the counts of version 5.14 no longer describe
#   the calls of version 5.15.
#   - On mm10, step 3 (3_export_for_browser.py with WRITE_TABLES = True) writes the table again. Run it before this step.
#   - On GRCm39, step 6 wrote the table when it lifted the database, and step 6 is not run again for each version. This step
#     applies the same rule to the GRCm39 database of version 5.15. The three functions below are step 6's, copied.
#   - Check: the rule here, run on the mm10 database, must give exactly the table step 3 has just written.
#   - Report: how many bins change against version 5.14, in the groups of founders and in the genotypes told apart.
#   Run step 2p after this one: writing the table again drops the readability columns of step 2p.
#   Run again for version 5.17 (28 December 2026), against 5.16: step 2w made DBA/2J's call sure at 43,325 SNPs from the
#   sequenced BXD strains, and 14,837 of them became confident for all founders. VERSION and PREVIOUS name the two versions.
#   Run again for version 5.18 (29 December 2026), against 5.17: step 2z moved 205,758 DBA/2J variants from the BXD strains
#   into variant. BALB/cByJ and C3H/HeJ have no call there, so no bin should change; the run is the check of that.
#   A first run counted the new rows as records, and two bins went from "no data" to "C=B=H=D" for it. Steps 3, 2s and 2p
#   now count only the rows of the founders' callset (in_callset = 1).
#   Run again for version 5.20 (30 December 2026), against 5.19: step 2zd set DBA/2J's doubtful calls from the reads of the
#   2008 DBA/2J mouse, so rows became confident for all founders and bins can gain records.
#
# Inputs (not in git):  the two databases of version 5.15 (step 2r; the mm10 one after step 3 with WRITE_TABLES = True),
#                       and the two of version 5.14, read only, for the comparison
# Writes (not in git):  the table haplotype_bin of the GRCm39 database, and a row of the table source in both databases
# Writes (in git):      UMHET3/variant_browser/haplotype_bins_recount_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I UMHET3/variant_browser/2s_recount_haplotype_bins.py
#
import collections, datetime, os, pathlib, sqlite3, sys, time

VERSION, PREVIOUS = "5.20", "5.19"                                                     # 5.17 (28 December 2026): run again after step 2w set DBA/2J calls from the BXD strains; first run for 5.15 against 5.14
NEW = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v%s_mm10.sqlite" % VERSION,
       "mm39": "data/local/founder_db/UMHET3_founder_variants_v%s_mm39.sqlite" % VERSION}
OLD = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v%s_mm10.sqlite" % PREVIOUS,
       "mm39": "data/local/founder_db/UMHET3_founder_variants_v%s_mm39.sqlite" % PREVIOUS}
RUN_RECORD = "UMHET3/variant_browser/haplotype_bins_recount_run_info.txt"
BIN, ALIKE_MAX, MIN_RECORDS, FOUNDERS = 100000, 20, 3, "CBHD"                          # the haplotype bins of step 3 (3_export_for_browser.py)
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]                               # CB, CH, CD, BH, BD, HD
ELEVEN = "chromosome, start, records, differ_CB, differ_CH, differ_CD, differ_BH, differ_BD, differ_HD, groups, genotypes"


# ---- The rule: step 6's three functions, copied ------------------------------------------------------------------------------------------------
def groupsOf(differences):                                                             # founders joined when alike, e.g. [[0, 1], [2], [3]]
    group = list(range(4))
    for (one, two), differ in zip(PAIRS, differences):
        if differ <= ALIKE_MAX:
            old, new = group[two], group[one]
            group = [new if member == old else member for member in group]
    return [[founder for founder in range(4) if group[founder] == label] for label in sorted(set(group))]

def genotypesToldApart(groups):                                                        # among CH, BH, CD and BD
    of = {founder: index for index, members in enumerate(groups) for founder in members}
    return len({frozenset((of[mother], of[father])) for mother in (0, 1) for father in (2, 3)})

def haplotypeBins(database):                                                           # rows of the table haplotype_bin, from the table variant
    of_callset = " WHERE in_callset = 1" if "in_callset" in [row[1] for row in database.execute("PRAGMA table_info(variant)")] else ""      # version 5.18, as in step 3: only the callset's rows are counted
    records = dict((((chromosome, bin_number), n) for chromosome, bin_number, n in database.execute("SELECT chromosome, position / ?, COUNT(*) FROM variant" + of_callset + " GROUP BY 1, 2", (BIN,))))
    by_pattern = {}
    for chromosome, bin_number, pattern, n in database.execute("SELECT chromosome, position / ?, pattern, COUNT(*) FROM variant WHERE confident = 1 AND kind = 'SNP' GROUP BY 1, 2, 3", (BIN,)):
        by_pattern.setdefault((chromosome, bin_number), {})[pattern] = n
    rows = []
    for (chromosome, bin_number), n_records in records.items():
        patterns = by_pattern.get((chromosome, bin_number), {})
        differences = [sum(n for pattern, n in patterns.items() if pattern[one] != pattern[two]) for one, two in PAIRS]
        if n_records < MIN_RECORDS: groups, genotypes = "no data", 0
        else:
            joined = groupsOf(differences)
            groups, genotypes = " | ".join("=".join(FOUNDERS[founder] for founder in members) for members in joined), genotypesToldApart(joined)
        rows.append((chromosome, bin_number * BIN, n_records) + tuple(differences) + (groups, genotypes))
    return sorted(rows)


def readOnly(path): return sqlite3.connect(pathlib.Path(path).resolve().as_uri() + "?mode=ro", uri=True)


# ---- Step 1. On mm10, the rule must give the table step 3 has just written ----------------------------------------------------------------------
started = time.time()
for path in list(NEW.values()) + list(OLD.values()):
    if not os.path.exists(path): sys.exit("missing: %s" % path)
lines = []
mm10 = sqlite3.connect(NEW["mm10"])
mm10_rows = haplotypeBins(mm10)
assert mm10_rows == sorted(mm10.execute("SELECT %s FROM haplotype_bin" % ELEVEN).fetchall()), "the bin rule here does not give step 3's table on mm10: run step 3 with WRITE_TABLES = True first"
definition = mm10.execute("SELECT sql FROM sqlite_master WHERE type = 'table' AND name = 'haplotype_bin'").fetchone()[0]
lines.append("%-78s %10s" % ("the bin rule here, run on mm10, gives the table step 3 wrote (%d bins)" % len(mm10_rows), "passed"))

# ---- Step 2. On GRCm39, the table is written again ---------------------------------------------------------------------------------------------
mm39 = sqlite3.connect(NEW["mm39"])
mm39_rows = haplotypeBins(mm39)
mm39.execute("DROP TABLE IF EXISTS haplotype_bin")
mm39.execute(definition if "confident_records" not in definition else definition[:definition.index(", confident_records")] + ")")   # the eleven columns; step 2p adds its own
mm39.executemany("INSERT INTO haplotype_bin (%s) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)" % ELEVEN, mm39_rows)
assert sorted(mm39.execute("SELECT %s FROM haplotype_bin" % ELEVEN).fetchall()) == mm39_rows
lines.append("%-78s %10d" % ("GRCm39: bins written", len(mm39_rows)))

# ---- Step 3. What changed against version 5.14 -------------------------------------------------------------------------------------------------
changed_total = {}
for assembly, rows in (("mm10", mm10_rows), ("mm39", mm39_rows)):
    before = {(row[0], row[1]): row for row in readOnly(OLD[assembly]).execute("SELECT %s FROM haplotype_bin" % ELEVEN)}
    now = {(row[0], row[1]): row for row in rows}
    assert set(before) <= set(now), "bins of %s are missing from %s on %s" % (PREVIOUS, VERSION, assembly)
    added = sorted(set(now) - set(before))                                             # version 5.18: a bin where the callset had no record at all can gain one from the BXD strains
    shared = [key for key in now if key in before]
    counts_changed = sum(1 for key in shared if now[key][3:9] != before[key][3:9])
    groups_changed = collections.Counter((before[key][9], now[key][9]) for key in shared if now[key][9] != before[key][9])
    genotypes_changed = collections.Counter((before[key][10], now[key][10]) for key in shared if now[key][10] != before[key][10])
    changed_total[assembly] = (len(now), sum(groups_changed.values()), sum(genotypes_changed.values()))
    lines.append("")
    lines.append("%s: %d bins; counts of differing SNPs changed in %d; groups of founders changed in %d; genotypes told apart changed in %d" % (
        assembly, len(now), counts_changed, sum(groups_changed.values()), sum(genotypes_changed.values())))
    if added: lines.append("  bins new in version %s (no record in %s): %s" % (VERSION, PREVIOUS, "; ".join("Chr %s at %.1f Mb, groups '%s'" % (key[0], key[1] / 1e6, now[key][9]) for key in added)))
    lines.append("  groups, version %s -> version %s, the 12 most common changes:" % (PREVIOUS, VERSION))
    for (old, new), n in groups_changed.most_common(12): lines.append("    %6d  %-22s -> %s" % (n, old, new))
    lines.append("  genotypes told apart, version %s -> version %s:" % (PREVIOUS, VERSION))
    for (old, new), n in sorted(genotypes_changed.items()): lines.append("    %6d  %d -> %d" % (n, old, new))
    lines.append("  genotypes told apart, bins of version %s: " % VERSION + ", ".join("%d: %d" % item for item in sorted(collections.Counter(row[10] for row in rows).items())))

# ---- Step 4. Each database says so ---------------------------------------------------------------------------------------------------------------
for assembly, database in (("mm10", mm10), ("mm39", mm39)):
    n_bins, n_groups, n_genotypes = changed_total[assembly]
    database.execute("DELETE FROM source WHERE item = 'not recomputed in version 5.15'")
    database.execute("INSERT OR REPLACE INTO source VALUES ('haplotype bins in version %s', ?)" % VERSION, (
        "haplotype_bin counted again from the calls of version %s on %s (mm10: step 3; GRCm39: step 2s). Against version %s the groups of founders change in %d of %d bins "
        "and the genotypes told apart in %d. The haplotype blocks of step 2e were built again from the same calls." % (VERSION, datetime.date.today().isoformat(), PREVIOUS, n_groups, n_bins, n_genotypes),))
    database.commit()
    assert database.execute("PRAGMA quick_check").fetchone()[0] == "ok"
    database.close()

with open(RUN_RECORD, "w", encoding="utf-8") as record:
    record.write("Run record of 2s_recount_haplotype_bins.py\n")
    record.write("written: %s\n" % datetime.datetime.now().strftime("%Y-%m-%d %H:%M"))
    record.write("python: %s on %s\n" % (sys.version.split()[0], sys.platform))
    record.write("rule: bins of %d bp; two founders alike at no more than %d confident SNPs; under %d records, no data\n\n" % (BIN, ALIKE_MAX, MIN_RECORDS))
    record.write("\n".join(lines) + "\n\n")
    record.write("seconds: %.0f\n" % (time.time() - started))
print("\n".join(lines))
