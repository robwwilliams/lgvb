#
# 2d_add_copy_number_and_duplications.py - Step 2d of the UM-HET3 & BXD variant browser: copy number of two founders, and the
# reference's segmental duplications
#
# Written by Claude (Opus 5.5) for Rob Williams, 8 December 2026. Rob: "Yes please download the two Zenodo files (331 MB) and
# build the copy-number and duplication layers now."
#   - Source: Francoeur et al. 2025, bioRxiv doi 10.1101/2025.07.18.665526 (Christine Beck's lab). Data: Zenodo record 15723435
#     (doi 10.5281/zenodo.15723435), CC BY 4.0: QuicKmer2_bed.zip and sedef_SD_annotations.zip. Both on GRCm39.
#   - Copy number: QuicK-mer2 estimates from Illumina short reads, in windows of about 1 kb of unique k-mers. Only C3H/HeJ and
#     DBA/2J are ours; BALB/cByJ was not studied. A window is a deletion below 1.3 copies and a duplication above 2.7, the
#     authors' own cutoffs (2 is normal for an inbred strain). Our choice, not theirs: neighboring windows of the same state are
#     joined into a run, and a run is kept if it has at least 3 windows (MIN_WINDOWS). On X, if a strain's median is near 1
#     (one X), its values are doubled first.
#   - Segmental duplications: SEDEF's annotation of GRCm39 (at least 1 kb, at least 90% identity, Y left out by the authors).
#     Overlapping duplications are joined into regions, each with the highest identity found in it.
#   - Both are moved to mm10 with UCSC's chain file, by step 2b's reader: a run or region is kept if both its ends land in one
#     chain, on the same chromosome and strand, and its length changes by less than 20% (looser than 2b's 5%, as these are
#     masks, not alleles). The rest are counted and left out.
#   - Each short-read variant inside a duplicated region gets in_duplication = 1. Short reads from two near-identical copies can
#     pile up in one place and look like a heterozygous call in an inbred strain, so these calls are less reliable.
#   - Exploratory (an analysis added after results were seen): the share of uncertain calls inside and outside the duplications.
#
# Inputs (not in git):  data/local/beck_2025/QuicKmer2_bed.zip, data/local/beck_2025/sedef_SD_annotations.zip,
#                       data/local/ucsc_liftover/mm39ToMm10.over.chain.gz, the database after steps 2, 2b and 2c
# Writes:               tables copy_number and segmental_duplication, column variant.in_duplication (database version 5), and
#                       copy_number_run_info.txt (in git)
# Run from the top of the repository:   python3 2d_add_copy_number_and_duplications.py
#

import collections, datetime, importlib.util, io, platform, sqlite3, statistics, time, zipfile

COPY_NUMBER_ARCHIVE = "data/local/beck_2025/QuicKmer2_bed.zip"
COPY_NUMBER_FILES = {"H": "QuicKmer2_bed/C3HHeJ_wgs_canonical.qm2.CN.1k.bed", "D": "QuicKmer2_bed/DBA_wgs_canonical.qm2.CN.1k.bed"}
DUPLICATION_ARCHIVE = "data/local/beck_2025/sedef_SD_annotations.zip"
DUPLICATION_FILE = "sedef_SD_annotations/GRCm39_sedef_noY.bed"
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.2_mm10.sqlite"
RUN_RECORD = "copy_number_run_info.txt"
DATABASE_VERSION = 5
DELETION_BELOW, DUPLICATION_ABOVE, MIN_WINDOWS, LENGTH_CHANGE = 1.3, 2.7, 3, 0.20
CHROMOSOMES = [str(number) for number in range(1, 20)] + ["X"]
counts = collections.Counter()

step2b = importlib.util.spec_from_file_location("step2b", "2b_add_structural_variants.py")
sv = importlib.util.module_from_spec(step2b); step2b.loader.exec_module(sv)             # for its chain reader; 2b builds nothing when imported


# ---- Step 1. Move a GRCm39 interval to mm10 ---------------------------------------------------------------------------------------------------
def lifted(chains, chromosome, first, last):                                           # 1-based, inclusive; (start, end) in mm10 or None
    one, two = sv.liftPoint(chains, chromosome, first), sv.liftPoint(chains, chromosome, last)
    if one is None or two is None or one[0] != chromosome or two[0] != chromosome or one[2] != two[2] or one[3] != "+" or two[3] != "+": return None
    start, end = min(one[1], two[1]), max(one[1], two[1])
    if abs((end - start) - (last - first)) > LENGTH_CHANGE * (last - first + 1): return None
    return start, end


# ---- Step 2. Copy number: runs of deleted or duplicated windows ------------------------------------------------------------------------------
def copyNumberRuns(archive, member):
    windows = []
    with archive.open(member) as raw:
        for line in io.TextIOWrapper(raw, encoding="utf-8"):
            chromosome, start, end, value = line.split()[:4]
            chromosome = chromosome.replace("chr", "")
            if chromosome in CHROMOSOMES: windows.append((chromosome, int(start) + 1, int(end), float(value)))
    x_median = statistics.median(value for chromosome, _, _, value in windows if chromosome == "X")
    if x_median < 1.5: windows = [(c, s, e, v * 2 if c == "X" else v) for c, s, e, v in windows]
    runs, current = [], None
    for chromosome, start, end, value in windows:
        state = "del" if value < DELETION_BELOW else "dup" if value > DUPLICATION_ABOVE else None
        if current and state == current["state"] and chromosome == current["chromosome"]:
            current["end"] = end; current["values"].append(value); continue
        if current and len(current["values"]) >= MIN_WINDOWS: runs.append(current)
        current = {"chromosome": chromosome, "start": start, "end": end, "state": state, "values": [value]} if state else None
    if current and len(current["values"]) >= MIN_WINDOWS: runs.append(current)
    return runs, x_median, len(windows)


# ---- Step 3. Segmental duplications of the reference, joined into regions ---------------------------------------------------------------------
def duplicationRegions(archive):
    intervals = collections.defaultdict(list)
    with archive.open(DUPLICATION_FILE) as raw:
        for line in io.TextIOWrapper(raw, encoding="utf-8"):
            if not line.startswith("chr"): continue                                          # a header line
            fields = line.rstrip("\n").split("\t")
            chromosome = fields[0].replace("chr", "")
            if chromosome not in CHROMOSOMES: continue
            identity = float(fields[11])                                                  # SEDEF's fracMatch, column 12 of 15 in the GRCm39 file
            assert len(fields) == 15 and 0.9 <= identity <= 1, fields
            intervals[chromosome].append((int(fields[1]) + 1, int(fields[2]), identity))
            counts["duplications read (one row per copy)"] += 1
    regions = []
    for chromosome, items in intervals.items():
        items.sort()
        for start, end, identity in items:
            if regions and regions[-1][0] == chromosome and start <= regions[-1][2] + 1:
                regions[-1][2] = max(regions[-1][2], end); regions[-1][3] = max(regions[-1][3], identity)
            else:
                regions.append([chromosome, start, end, identity])
    return regions


# ---- Step 4. The tables, the flag and the run record ----------------------------------------------------------------------------------------------
def build():
    started = time.time()
    chains = sv.readChains()
    database = sqlite3.connect(DATABASE)
    database.executescript("DROP TABLE IF EXISTS copy_number; CREATE TABLE copy_number (id INTEGER PRIMARY KEY, chromosome TEXT, start INTEGER, end INTEGER,"
                           " founder TEXT, state TEXT, mean_copies REAL, windows INTEGER, grcm39_start INTEGER, grcm39_end INTEGER);"
                           "DROP TABLE IF EXISTS segmental_duplication; CREATE TABLE segmental_duplication (id INTEGER PRIMARY KEY, chromosome TEXT, start INTEGER,"
                           " end INTEGER, identity REAL, grcm39_start INTEGER, grcm39_end INTEGER);")
    with zipfile.ZipFile(COPY_NUMBER_ARCHIVE) as archive:
        for founder, member in COPY_NUMBER_FILES.items():
            runs, x_median, windows = copyNumberRuns(archive, member)
            counts["copy number %s: windows read" % founder] = windows
            counts["copy number %s: median on X x 100 (doubled if under 150)" % founder] = round(100 * x_median)
            for run in runs:
                place = lifted(chains, run["chromosome"], run["start"], run["end"])
                if not place: counts["copy number %s: runs left out (could not be moved to mm10)" % founder] += 1; continue
                database.execute("INSERT INTO copy_number VALUES (NULL, ?, ?, ?, ?, ?, ?, ?, ?, ?)", (run["chromosome"], place[0], place[1], founder, run["state"],
                                 round(statistics.mean(run["values"]), 2), len(run["values"]), run["start"], run["end"]))
                counts["copy number %s: runs kept, %s" % (founder, run["state"])] += 1
                counts["copy number %s: kb kept, %s" % (founder, run["state"])] += (place[1] - place[0] + 1) // 1000
    with zipfile.ZipFile(DUPLICATION_ARCHIVE) as archive:
        regions = duplicationRegions(archive)
    for chromosome, start, end, identity in regions:
        place = lifted(chains, chromosome, start, end)
        if not place: counts["duplicated regions left out (could not be moved to mm10)"] += 1; continue
        database.execute("INSERT INTO segmental_duplication VALUES (NULL, ?, ?, ?, ?, ?, ?)", (chromosome, place[0], place[1], round(identity, 4), start, end))
        counts["duplicated regions kept"] += 1
    database.executescript("CREATE INDEX copy_number_by_start ON copy_number (chromosome, start); CREATE INDEX duplication_by_start ON segmental_duplication (chromosome, start);")
    if "in_duplication" not in {row[1] for row in database.execute("PRAGMA table_info(variant)")}:
        database.execute("ALTER TABLE variant ADD COLUMN in_duplication INTEGER")
    database.execute("UPDATE variant SET in_duplication = 0")
    database.executemany("UPDATE variant SET in_duplication = 1 WHERE chromosome = ? AND position BETWEEN ? AND ?",
                         database.execute("SELECT chromosome, start, end FROM segmental_duplication").fetchall())
    counts["duplicated regions kept: Mb x 10"] = round(database.execute("SELECT sum(end - start + 1) FROM segmental_duplication").fetchone()[0] / 1e5)
    for kind, inside, total, uncertain, heterozygous in database.execute(
            "SELECT kind, in_duplication, count(*), sum(confident = 0), sum(instr(coalesce(call_C,'') || coalesce(call_H,'') || coalesce(call_D,''), '/') > 0)"
            " FROM variant GROUP BY kind, in_duplication"):
        where = "inside" if inside else "outside"
        counts["exploratory: %s %s duplications: variants" % (kind, where)] = total
        counts["exploratory: %s %s duplications: uncertain, per 1000" % (kind, where)] = round(1000 * uncertain / total)
        counts["exploratory: %s %s duplications: a heterozygous call, per 1000" % (kind, where)] = round(1000 * heterozygous / total)
    facts = [("copy number and segmental duplications from", "Francoeur et al. 2025, bioRxiv 10.1101/2025.07.18.665526 (Christine Beck's lab); Zenodo 10.5281/zenodo.15723435, CC BY 4.0"),
             ("database version", str(DATABASE_VERSION)), ("copy number and duplications added", datetime.datetime.now().strftime("%Y-%m-%d %H:%M"))]
    database.executemany("DELETE FROM source WHERE item = ?", [(item,) for item, _ in facts])
    database.executemany("INSERT INTO source VALUES (?, ?)", facts)
    database.commit()
    with open(RUN_RECORD, "w", encoding="utf-8") as handle:
        handle.write("Run record of 2d_add_copy_number_and_duplications.py\n")
        for item, value in facts: handle.write("%s: %s\n" % (item, value))
        handle.write("built by: 2d_add_copy_number_and_duplications.py\npython: %s on %s\nminutes: %.1f\n\n" % (platform.python_version(), platform.platform(), (time.time() - started) / 60))
        for key in sorted(counts): handle.write("%-75s %d\n" % (key, counts[key]))
    print(open(RUN_RECORD, encoding="utf-8").read())


if __name__ == "__main__": build()
