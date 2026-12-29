#
# 2t_public_wording.py - Step 2t of the founder variant database: version 5.16, which is version 5.15 with its own description reworded
#
# Written by Claude (Fable 5.2) for Rob Williams, 28 December 2026.
#
#   The model. None: no data change. Version 5.15 described the UM-HET3 evidence it holds in more detail than a shared database
#   should. Version 5.16 holds the same tables and the same values. Only rows of the table source change: the two that say where
#   the evidence comes from and who is credited, and the version. The version is raised because 5.15 had already left this computer.
#   - Check: every table but source has the same number of rows in 5.15 and 5.16, and the variant and structural_variant tables
#     give the same sums over their evidence columns.
#   - The run record restates what the evidence is, in counts taken from the database itself.
#
# Inputs (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.15_{mm10,mm39}.sqlite
# Writes (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.16_{mm10,mm39}.sqlite
# Writes (in git):      public_wording_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 2t_public_wording.py
#
import datetime, hashlib, os, shutil, sqlite3, sys, time

FROM = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.15_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.15_mm39.sqlite"}
TO = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.16_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.16_mm39.sqlite"}
RUN_RECORD = "public_wording_run_info.txt"
VERSION = "5.16"
REWORDED = {
    "UM-HET3 family evidence from": "Short reads of UM-HET3 mice, with a marker set tested on 132 of them, and Nanopore long reads of 36 UM-HET3 animals",
    "UM-HET3 family evidence credit": "A collaboration of Rob Williams with Michael MacArthur, Sarah Mitchell, Suheeta Roy, Amandeep Bajwa and Khyobeni Mozhui.",
}


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 22), b""): digest.update(chunk)
    return digest.hexdigest()

def fingerprint(database):
    """Row counts of every table but source, and sums over the evidence columns."""
    tables = [name for (name,) in database.execute("SELECT name FROM sqlite_master WHERE type = 'table' AND name != 'source' ORDER BY name")]
    counts = {table: database.execute("SELECT COUNT(*) FROM %s" % table).fetchone()[0] for table in tables}
    sums = database.execute("SELECT SUM(confident), SUM(filled_founders IS NOT NULL), SUM(umhet3_marker = 'passes'), SUM(umhet3_marker = 'fails'), SUM(umhet3_marker = 'masked region'), SUM(umhet3_mice_judged), TOTAL(umhet3_discordant) FROM variant").fetchone()
    sv = database.execute("SELECT long_read_status, COUNT(*) FROM structural_variant GROUP BY 1 ORDER BY 1").fetchall()
    return counts, sums, sv


started = time.time()
lines = []
for assembly in ("mm10", "mm39"):
    if not os.path.exists(FROM[assembly]): sys.exit("missing: %s" % FROM[assembly])
    shutil.copyfile(FROM[assembly], TO[assembly])
    database = sqlite3.connect(TO[assembly])
    for item, value in REWORDED.items():
        assert database.execute("SELECT COUNT(*) FROM source WHERE item = ?", (item,)).fetchone()[0] == 1, item
        database.execute("UPDATE source SET value = ? WHERE item = ?", (value, item))
    database.execute("INSERT OR REPLACE INTO source VALUES ('database version', ?)", (VERSION,))
    database.execute("INSERT OR REPLACE INTO source VALUES ('database name', ?)", ("v%s_%s" % (VERSION, assembly),))
    database.execute("INSERT OR REPLACE INTO source VALUES ('version 5.16', ?)", ("The data of version 5.15, unchanged. Only the rows of this table that describe the UM-HET3 evidence are reworded (step 2t, %s)." % datetime.date.today().isoformat(),))
    database.commit()
    assert database.execute("PRAGMA quick_check").fetchone()[0] == "ok"
    old = sqlite3.connect("file:%s?mode=ro" % FROM[assembly], uri=True)
    before, after = fingerprint(old), fingerprint(database)
    assert before == after, "the data of 5.16 differ from 5.15 on " + assembly
    counts, sums, sv = after
    lines.append("%s: UMHET3_founder_variants_v%s_%s.sqlite" % (assembly, VERSION, assembly))
    lines.append("  every table but source has the rows of version 5.15, and the evidence columns the same sums: passed (%d tables)" % len(counts))
    lines.append("  short variants %d, of them confident %d; founder calls filled at %d sites" % (counts["variant"], sums[0], sums[1]))
    lines.append("  SNPs tested in UM-HET3 mice: passes %d, fails %d, in a masked region %d" % (sums[2], sums[3], sums[4]))
    lines.append("  large variants by what long reads show: %s" % "; ".join("%s %d" % (status or "not checked (inversions)", n) for status, n in sv))
    lines.append("  mitochondrial variants: %d" % counts["mitochondrial_variant"])
    lines.append("  source rows reworded: %s" % "; ".join(sorted(REWORDED)))
    database.close(); old.close()

with open(RUN_RECORD, "w", encoding="utf-8") as record:
    record.write("Run record of 2t_public_wording.py: database version %s\n" % VERSION)
    record.write("written: %s\n" % datetime.datetime.now().strftime("%Y-%m-%d %H:%M"))
    record.write("python: %s on %s\n\n" % (sys.version.split()[0], sys.platform))
    record.write("\n".join(lines) + "\n\n")
    for assembly in ("mm10", "mm39"): record.write("%s  %s\n" % (sha256(TO[assembly]), os.path.basename(TO[assembly])))
    record.write("\nseconds: %.0f\n" % (time.time() - started))
print("\n".join(lines))
