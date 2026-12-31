#
# 2p_add_bin_readability.py - Step 2p of the founder variant database: whether each 100 kb bin could be read at all
#
# Written by Claude (Opus 5) for Rob Williams, 16 December 2026, after Sandy Via's group found the Chr 5 gap at 93.7-96.3 Mb.
#
#   The model. haplotype_bin says which founders share a haplotype in each 100 kb bin. It cannot say whether the founders
#   are alike because they are identical by descent, or because the short reads could not be called there. The VCF holds
#   variants only, so both look the same: few records and nothing differing. Step 3 calls a bin "no data" only below
#   MIN_RECORDS = 3 records, so a bin of 14 records is reported as "C=B=H=D", all four founders alike, on 3% of the
#   density of an ordinary bin. Genome-wide, 6,878 of the 8,357 bins called all-alike rest on fewer than 50 records.
#
#   What can and cannot be told apart. Unconfident calls alone do not settle it in a thin bin: where the founders
#   really are identical, the few records that exist are mostly calling errors, so "mostly uncertain" is expected there
#   too. Independent evidence is needed, and there is one kind in the database: segmental duplication, measured in base
#   pairs from the table segmental_duplication and so independent of the variant records. The Chr 5 gap is three blocks
#   of 270 kb, 362 kb and 1.68 Mb at 99.5 to 99.7% identity; no short read can be placed in that.
#
#   So each bin gets the counts, the fraction of its base pairs inside a segmental duplication, and one of three words:
#     unreadable  half or more of the bin is segmental duplication, or it has SPARSE_RECORDS or more records and
#                 nearly all of them are unconfident. Alike founders here are not evidence of anything.
#     sparse      fewer than SPARSE_RECORDS records and no such duplication. Alike founders are consistent with
#                 identity by descent, but too few records to show it.
#     readable    the rest. Alike founders here are evidence of identity by descent.
#
#   This step changes no existing table, column or value: every earlier query gives the same answer.
#
# Inputs (not in git):  the databases listed in DATABASES, written by steps 2 to 2o and 6
# Run it last, on copies named for the new version: steps 3 and 6 check haplotype_bin row for row against what they
#                       would write, and they expect its original 11 columns.
# Writes:               the new columns of haplotype_bin, in place, and UMHET3/variant_browser/bin_readability_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I UMHET3/variant_browser/2p_add_bin_readability.py
#
import datetime, hashlib, os, sqlite3, sys, time

DATABASES = ["data/local/founder_db/UMHET3_founder_variants_v5.20_mm10.sqlite",   # 5.20 (30 December 2026): again, after step 2zd; 5.15 (28 December 2026): run again after steps 3 and 2s wrote the bins again from the filled calls
             "data/local/founder_db/UMHET3_founder_variants_v5.20_mm39.sqlite"]   # 5.17 (28 December 2026): again, after step 2w
RUN_RECORD = "UMHET3/variant_browser/bin_readability_run_info.txt"
VERSION = "5.20"                    # the database version these columns make
BIN = 100000                        # bp, the bin of haplotype_bin
SPARSE_RECORDS = 50                 # a bin with fewer records than this is thinly covered, whatever its calls look like
UNREADABLE_UNCERTAIN = 0.90         # with SPARSE_RECORDS or more records, a bin at or above this unconfident fraction cannot be read
UNREADABLE_DUPLICATED = 0.50        # nor can a bin with this fraction of its base pairs inside a segmental duplication
NEW_COLUMNS = [("confident_records", "INTEGER"), ("uncertain_records", "INTEGER"),
               ("het_C", "INTEGER"), ("het_H", "INTEGER"), ("het_D", "INTEGER"),
               ("duplicated_records", "INTEGER"), ("duplication_fraction", "REAL"), ("readability", "TEXT")]


def readability(records, uncertain, duplication_fraction):
    """unreadable, sparse or readable: see the header."""
    if duplication_fraction >= UNREADABLE_DUPLICATED:
        return "unreadable"
    if records >= SPARSE_RECORDS and uncertain / records >= UNREADABLE_UNCERTAIN:
        return "unreadable"
    if records < SPARSE_RECORDS:
        return "sparse"
    return "readable"


def duplicated_base_pairs(database):
    """Base pairs of each bin inside a segmental duplication: overlapping blocks are merged first, so nothing counts twice."""
    covered = {}
    blocks = {}
    for chromosome, start, end in database.execute("SELECT chromosome, start, end FROM segmental_duplication ORDER BY chromosome, start"):
        blocks.setdefault(chromosome, []).append([start, end])
    for chromosome, spans in blocks.items():
        merged = [spans[0]]
        for start, end in spans[1:]:
            if start <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], end)
            else: merged.append([start, end])
        for start, end in merged:
            for bin_start in range(start // BIN * BIN, end, BIN):
                overlap = min(end, bin_start + BIN) - max(start, bin_start)
                if overlap > 0: covered[(chromosome, bin_start)] = covered.get((chromosome, bin_start), 0) + overlap
    return covered


started = time.time()
lines = []
for path in DATABASES:
    if not os.path.exists(path):
        sys.exit("missing: %s" % path)
    database = sqlite3.connect(path)

    # Step 1. Add the columns, if a previous run did not.
    existing = {row[1] for row in database.execute("PRAGMA table_info(haplotype_bin)")}
    for name, kind in NEW_COLUMNS:
        if name not in existing:
            database.execute("ALTER TABLE haplotype_bin ADD COLUMN %s %s" % (name, kind))

    # Step 2. Count, in one pass over the variants, per bin.
    counts = {}
    for row in database.execute(
            "SELECT chromosome, position / ? * ?, COUNT(*), SUM(confident), SUM(call_C LIKE '%/%'),"
            " SUM(call_H LIKE '%/%'), SUM(call_D LIKE '%/%'), SUM(in_duplication)"
            " FROM variant" + (" WHERE in_callset = 1" if "in_callset" in [column[1] for column in database.execute("PRAGMA table_info(variant)")] else "") +      # version 5.18, as in step 3: only the callset's rows
            " GROUP BY chromosome, position / ?", (BIN, BIN, BIN)):
        counts[(row[0], row[1])] = tuple(value or 0 for value in row[2:])

    # Step 3. Write them onto the bins, with the duplicated fraction of each bin's base pairs.
    covered = duplicated_base_pairs(database)
    updates = []
    for chromosome, start, records in database.execute("SELECT chromosome, start, records FROM haplotype_bin"):
        total, confident, het_C, het_H, het_D, duplicated = counts.get((chromosome, start), (0, 0, 0, 0, 0, 0))
        fraction = round(covered.get((chromosome, start), 0) / BIN, 4)
        updates.append((confident, total - confident, het_C, het_H, het_D, duplicated, fraction,
                        readability(total, total - confident, fraction), chromosome, start))
    database.executemany(
        "UPDATE haplotype_bin SET confident_records=?, uncertain_records=?, het_C=?, het_H=?, het_D=?,"
        " duplicated_records=?, duplication_fraction=?, readability=? WHERE chromosome=? AND start=?", updates)
    # Step 4. The database says what it is: version 5.13, and where the new columns came from.
    assembly = "mm39" if "mm39" in os.path.basename(path) else "mm10"
    database.execute("INSERT OR REPLACE INTO source VALUES ('database version', ?)", (VERSION,))
    database.execute("INSERT OR REPLACE INTO source VALUES ('database name', ?)", ("v%s_%s" % (VERSION, assembly),))
    database.execute("INSERT OR REPLACE INTO source VALUES ('bin readability', ?)", (
        "haplotype_bin.confident_records, uncertain_records, het_C, het_H, het_D, duplicated_records, "
        "duplication_fraction and readability (step 2p, %s). duplication_fraction is the share of the bin's base pairs "
        "inside a segmental duplication. readability is 'unreadable' where that share is %.0f%% or more, or where the "
        "bin has %d or more records and %.0f%% or more of them are unconfident; 'sparse' under %d records; otherwise "
        "'readable'. A bin whose founders look alike is evidence of identity by descent only where it is readable."
        % (datetime.date.today().isoformat(), 100 * UNREADABLE_DUPLICATED, SPARSE_RECORDS, 100 * UNREADABLE_UNCERTAIN,
           SPARSE_RECORDS),))
    database.commit()

    # Step 5. Report.
    tally = dict(database.execute("SELECT readability, COUNT(*) FROM haplotype_bin GROUP BY readability"))
    alike = dict(database.execute("SELECT readability, COUNT(*) FROM haplotype_bin WHERE groups='C=B=H=D'"
                                  " GROUP BY readability"))
    lines.append("%s" % os.path.basename(path))
    lines.append("  bins %d; %s" % (len(updates), ", ".join("%s %d" % (k, v) for k, v in sorted(tally.items()))))
    lines.append("  of the bins called C=B=H=D: %s" % ", ".join("%s %d" % (k, v) for k, v in sorted(alike.items())))
    database.close()

with open(RUN_RECORD, "w", encoding="utf-8") as out:
    out.write("Run record of 2p_add_bin_readability.py\n")
    out.write("written: %s\n" % datetime.datetime.now().strftime("%Y-%m-%d %H:%M"))
    out.write("python: %s on %s\n" % (sys.version.split()[0], sys.platform))
    out.write("unreadable: %.2f or more of the base pairs in a segmental duplication, or %d or more records and %.2f or more "
              "unconfident; sparse: under %d records\n\n"
              % (UNREADABLE_DUPLICATED, SPARSE_RECORDS, UNREADABLE_UNCERTAIN, SPARSE_RECORDS))
    out.write("\n".join(lines) + "\n\n")
    for path in DATABASES:
        digest = hashlib.sha256()
        with open(path, "rb") as handle:
            for block in iter(lambda: handle.read(1 << 22), b""):
                digest.update(block)
        out.write("%s  %s\n" % (digest.hexdigest(), os.path.basename(path)))
    out.write("\nminutes: %.1f\n" % ((time.time() - started) / 60))
print("\n".join(lines))
print("minutes: %.1f" % ((time.time() - started) / 60))
