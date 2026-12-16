#
# 2i_flag_b6j_private.py - Step 2i of the UM-HET3 & BXD Variant Browser: database version 5.3, with C57BL/6J-private variants flagged
#
# Written by Claude (Opus 5.5) for Rob Williams, 12 December 2026. Andrea Guarracino found BXD markers where GRCm39 carries DBA/2J's
# base and mm10 C57BL/6J's. Rob: "Add 1. a flag variable for 'controversial variant'. 2. Add a Note on controversial variant", then
# "And are we adding fields to the SQLite to note these likely de novos", then "Yes, add them".
#   - Copies v5.2_mm10 to v5.3_mm10 (v5.2 is left as it was) and adds the column variant.b6j_private:
#       1 where C57BL/6J alone carries its allele: the founders' pattern is "C57BL/6J alone" (0100) and C57BL/6NJ, sequenced with
#       the founders, carries the same allele as DBA/2J. Such an allele arose in the C57BL/6J lineage after it parted from C57BL/6N
#       (1951), or it is an error of mm10; the founders' sequence cannot tell which. Rob's word for them: "likely de novos".
#       0 otherwise, including variants whose pattern is uncertain.
#   - Sets "database version" to 5.3 and "database name" to v5.3_mm10. The GRCm39 columns (grcm39_differs, grcm39_base,
#     grcm39_source) come next, from steps 6 and 6c.
#
# Input (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.2_mm10.sqlite
# Writes (not in git): data/local/founder_db/UMHET3_founder_variants_v5.3_mm10.sqlite
# Writes (in git):     b6j_private_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 2i_flag_b6j_private.py      (about a minute)
#
import datetime, os, platform, shutil, sqlite3, time

FROM_DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.2_mm10.sqlite"
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.3_mm10.sqlite"
RECORD = "b6j_private_run_info.txt"


def build():
    began = time.time()
    with sqlite3.connect("file:%s?mode=ro" % FROM_DATABASE, uri=True) as source:
        assert dict(source.execute("SELECT item, value FROM source"))["database version"] == "5.2"
    shutil.copyfile(FROM_DATABASE, DATABASE)
    database = sqlite3.connect(DATABASE)
    database.execute("ALTER TABLE variant ADD COLUMN b6j_private INTEGER NOT NULL DEFAULT 0")
    database.execute("UPDATE variant SET b6j_private = 1 WHERE pattern = '0100' AND b6nj_differs_from_reference = 1 AND call_6NJ = call_D AND call_D != ''")
    counts = dict(database.execute("SELECT kind, SUM(b6j_private) FROM variant GROUP BY kind"))
    confident = database.execute("SELECT SUM(b6j_private) FROM variant WHERE confident = 1").fetchone()[0]
    b6_alone = database.execute("SELECT COUNT(*) FROM variant WHERE pattern = '0100'").fetchone()[0]
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    database.execute("UPDATE source SET value = '5.3' WHERE item = 'database version'")
    database.executemany("INSERT OR REPLACE INTO source VALUES (?, ?)", [
        ("database name", "v5.3_mm10"),
        ("C57BL/6J-private variants", "variant.b6j_private = 1 where the founders' pattern is C57BL/6J alone (0100) and C57BL/6NJ carries "
         "DBA/2J's allele: arose in the C57BL/6J lineage after 1951, or an error of mm10 (step 2i, 12 December 2026)"),
        ("C57BL/6J-private variants added", now)])
    database.commit()
    database.close()
    total = sum(counts.values())
    with open(RECORD, "w", encoding="utf-8") as record:
        record.write("Run record of 2i_flag_b6j_private.py: database 5.3, C57BL/6J-private variants flagged\n")
        record.write("date: %s\npython: %s on %s\nminutes: %.1f\n" % (now, platform.python_version(), platform.platform(), (time.time() - began) / 60))
        record.write("from: %s\nto:   %s (%.0f MB)\n\n" % (FROM_DATABASE, DATABASE, os.path.getsize(DATABASE) / 1e6))
        record.write("variants with the pattern C57BL/6J alone (0100): %d\n" % b6_alone)
        record.write("of these, C57BL/6NJ carries DBA/2J's allele (b6j_private = 1): %d (%s); confident: %d\n" %
                     (total, ", ".join("%s %d" % (kind, n) for kind, n in sorted(counts.items())), confident))
        record.write("the rest of the 0100 variants are carried by C57BL/6NJ too (both substrains), or C57BL/6NJ has no clean call\n")
    print(open(RECORD, encoding="utf-8").read())


if __name__ == "__main__": build()
