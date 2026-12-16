#
# 6c_grcm39_sources.py - Step 6c of the UM-HET3 & BXD Variant Browser: where GRCm39 differs from mm10's reference allele, what
# GRCm39's sequence there was made from; and the GRCm39 columns copied into the mm10 database (database version 5.3)
#
# Written by Claude (Opus 5.5) for Rob Williams, 12 December 2026, after Andrea Guarracino's question on BXD markers where GRCm39
# carries DBA/2J's base. Rob: "Why did GRCm39 team not stick with canonical B6J", then of the database fields, "Yes, add them".
#   - The components of GRCm39 (UCSC's gold track: the clone or contig each stretch of the assembly was taken from) are read once
#     from UCSC's API and kept in data/local/ucsc_genome/mm39_gold.tsv.
#   - variant.grcm39_source, for each row with grcm39_differs = 1 in the GRCm39 database: the component's accession and kind, e.g.
#     "AEKQ02047645.1: whole-genome-shotgun contig of C57BL/6J (Broad Institute, project AEKQ02; Gnerre et al. 2011, PMID 21187386)"
#     or "AC122836.4: finished clone". On 12 December 2026, 11 of 13 such BXD markers that could be placed lay in AEKQ02 contigs
#     and none of 30 unchanged C57BL/6J-private markers did: GRCm39 took those stretches from another C57BL/6J mouse.
#   - The mm10 database (v5.3_mm10, from step 2i) gets the same three columns, grcm39_differs, grcm39_base and grcm39_source, by row
#     id. grcm39_base is written on GRCm39's strand, as in the GRCm39 database.
#
# Inputs (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.3_mm39.sqlite (step 6), ..._v5.3_mm10.sqlite (step 2i)
# Writes:               the columns above; data/local/ucsc_genome/mm39_gold.tsv (not in git); grcm39_sources_run_info.txt (in git)
# Run from the top of the repository:   .venv/bin/python -I 6c_grcm39_sources.py      (about a minute; needs the network once)
#
import bisect, collections, datetime, json, os, platform, sqlite3, time, urllib.request

MM10_DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.3_mm10.sqlite"
GRCM39_DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.3_mm39.sqlite"
GOLD = "data/local/ucsc_genome/mm39_gold.tsv"
RECORD = "grcm39_sources_run_info.txt"
CHROMOSOMES = [str(number) for number in range(1, 20)] + ["X"]
KINDS = {"F": "finished clone", "W": "whole-genome-shotgun contig", "D": "draft clone", "A": "active finishing", "P": "pre-draft", "O": "other sequence"}
BROAD_C57BL6J = "AEKQ02"                                                               # Broad Institute's Illumina assembly of a C57BL/6J female


def fetchGold():                                                                        # UCSC's gold track of mm39, one chromosome at a time
    rows = []
    for chromosome in CHROMOSOMES:
        url = "https://api.genome.ucsc.edu/getData/track?genome=mm39;track=gold;chrom=chr%s" % chromosome
        items = json.load(urllib.request.urlopen(url, timeout=120))["gold"]
        rows += [(chromosome, item["chromStart"], item["chromEnd"], item["frag"], item["type"]) for item in items]
        time.sleep(0.5)
    with open(GOLD, "w", encoding="utf-8") as handle:
        handle.write("# UCSC mm39 gold track (api.genome.ucsc.edu), read %s: chromosome, start (0-based), end, component, kind\n" % datetime.date.today())
        for row in rows: handle.write("\t".join(map(str, row)) + "\n")


def readGold():                                                                         # dict: chromosome -> (list of starts, list of rows), sorted
    by = collections.defaultdict(list)
    with open(GOLD, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"): continue
            chromosome, start, end, fragment, kind = line.rstrip("\n").split("\t")
            by[chromosome].append((int(start), int(end), fragment, kind))
    return {c: ([r[0] for r in sorted(rows)], sorted(rows)) for c, rows in by.items()}


def sourceAt(gold, chromosome, position):                                               # the component holding a 1-based position, described
    starts, rows = gold[chromosome]
    k = bisect.bisect_right(starts, position - 1) - 1
    if k < 0 or not rows[k][0] < position <= rows[k][1]: return "no component (a gap)"
    fragment, kind = rows[k][2], rows[k][3]
    if fragment.startswith(BROAD_C57BL6J): return "%s: whole-genome-shotgun contig of C57BL/6J (Broad Institute, project AEKQ02; Gnerre et al. 2011, PMID 21187386)" % fragment
    return "%s: %s" % (fragment, KINDS.get(kind, "kind " + kind))


def build():
    began = time.time()
    if not os.path.exists(GOLD): fetchGold()
    gold = readGold()
    grcm39 = sqlite3.connect(GRCM39_DATABASE)
    for database in (grcm39,):
        assert dict(database.execute("SELECT item, value FROM source"))["database version"] == "5.3"
    columns = [row[1] for row in grcm39.execute("PRAGMA table_info(variant)")]
    if "grcm39_source" not in columns: grcm39.execute("ALTER TABLE variant ADD COLUMN grcm39_source TEXT")
    flagged = grcm39.execute("SELECT id, chromosome, position, grcm39_base, b6j_private FROM variant WHERE grcm39_differs = 1").fetchall()
    sources = [(sourceAt(gold, chromosome, position), variant_id) for variant_id, chromosome, position, _, _ in flagged]
    grcm39.executemany("UPDATE variant SET grcm39_source = ? WHERE id = ?", sources)
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    grcm39.execute("INSERT OR REPLACE INTO source VALUES (?, ?)", ("GRCm39 sources", "variant.grcm39_source where grcm39_differs = 1: the GRCm39 component (UCSC gold track) holding the site (step 6c, %s)" % now))
    grcm39.commit(); grcm39.close()

    mm10 = sqlite3.connect(MM10_DATABASE)
    assert dict(mm10.execute("SELECT item, value FROM source"))["database version"] == "5.3"
    columns = [row[1] for row in mm10.execute("PRAGMA table_info(variant)")]
    for column, kind in (("grcm39_differs", "INTEGER NOT NULL DEFAULT 0"), ("grcm39_base", "TEXT"), ("grcm39_source", "TEXT")):
        if column not in columns: mm10.execute("ALTER TABLE variant ADD COLUMN %s %s" % (column, kind))
    mm10.execute("UPDATE variant SET grcm39_differs = 0, grcm39_base = NULL, grcm39_source = NULL WHERE grcm39_differs = 1")
    by_id = {variant_id: (base, source) for (variant_id, _, _, base, _), (source, _) in zip(flagged, sources)}
    mm10.executemany("UPDATE variant SET grcm39_differs = 1, grcm39_base = ?, grcm39_source = ? WHERE id = ?", [(b, s, i) for i, (b, s) in by_id.items()])
    mm10.executemany("INSERT OR REPLACE INTO source VALUES (?, ?)", [
        ("GRCm39 differs", "variant.grcm39_differs = 1 where GRCm39 carries other bases than this reference allele (C57BL/6J's, mm10's); grcm39_base, on GRCm39's "
         "strand; grcm39_source, the GRCm39 component holding the site (steps 6 and 6c, %s)" % now)])
    mm10.commit(); mm10.close()

    kinds = collections.Counter()
    for (variant_id, chromosome, position, base, private), (source, _) in zip(flagged, sources):
        kinds[("C57BL/6J-private" if private else "not C57BL/6J-private", "Broad C57BL/6J WGS contig (AEKQ02)" if "AEKQ02" in source else source.split(": ")[-1])] += 1
    with open(RECORD, "w", encoding="utf-8") as record:
        record.write("Run record of 6c_grcm39_sources.py: where GRCm39 differs from mm10's reference allele, what it was made from\n")
        record.write("date: %s\npython: %s on %s\nminutes: %.1f\n" % (now, platform.python_version(), platform.platform(), (time.time() - began) / 60))
        record.write("gold: %s (%d components)\n\n" % (GOLD, sum(len(rows) for _, rows in gold.values())))
        record.write("variants flagged grcm39_differs: %d; columns copied into %s by id\n\n" % (len(flagged), MM10_DATABASE))
        record.write("%-24s %-60s %8s\n" % ("variant", "GRCm39 component", "count"))
        for (private, kind), n in sorted(kinds.items()): record.write("%-24s %-60s %8d\n" % (private, kind, n))
        whole = collections.Counter(row[3] for _, rows in gold.values() for row in rows for _ in [0])
        length = collections.Counter()
        for _, rows in gold.values():
            for start, end, fragment, kind in rows: length["Broad C57BL/6J WGS contig (AEKQ02)" if fragment.startswith(BROAD_C57BL6J) else KINDS.get(kind, kind)] += end - start
        total = sum(length.values())
        record.write("\nFor comparison, the share of GRCm39 (chromosomes 1-19, X) in each kind of component:\n")
        for kind, bases in sorted(length.items(), key=lambda pair: -pair[1]): record.write("%-60s %6.2f%%\n" % (kind, 100 * bases / total))
    print(open(RECORD, encoding="utf-8").read())


if __name__ == "__main__": build()
