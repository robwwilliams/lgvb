#
# 2z_merge_bxd_variants.py - Step 2z of the founder variant database: version 5.18, with the DBA/2J variants from the BXD strains in the main table
#
# Written by Claude (Fable 5.2) for Rob Williams, 29 December 2026. The plan below was fixed and committed before the first run.
#
#   Why. Rob Williams, 29 December 2026: "Given the evident lack of an epoch effect I think we can merge these 'BXD'
#   variants into the main DBA/2J founder database." And of keeping them in a table of their own: "Let's NOT make the
#   distinction for any variant NOT regarded as unique to BXDs: epoch-type." Step 2x had shown that the variants the
#   sequenced BXD strains added are carried equally in every epoch, and step 10 that the Sanger DBA/2J mouse's own reads
#   show them: they are old variants of DBA/2J that one caller missed, not variants of the BXD family.
#
#   The model. A row of the main table (variant) is a place where a founder departs from the reference. A variant that
#   the BXD strains place on the D haplotype of every epoch is such a place for DBA/2J, whichever caller found it. What
#   sets these rows apart is only how much is known at them: DBA/2J's allele (from 153 strains) and C57BL/6J's (the
#   reference), but not BALB/cByJ's or C3H/HeJ's, which nobody has read there.
#
#   The steps, the same for the mm10 and the GRCm39 database:
#     1. Version 5.17 is copied to 5.18. Nothing in 5.17 is changed.
#     2. Each row of bxd_variant has a class from step 2y. The rows of the classes MERGED ("adds": nothing listed is near
#        it; "replaces a doubtful call": it differs in sequence from a doubtful call of the callset beside it) become rows of
#        variant, with these values:
#          call_B the reference allele, call_D the variant; call_C, call_H and call_6NJ empty (no call), no read depths
#          confident 0 and no pattern: the four-founder pattern needs all four founders. (For the BXD family the browser and
#          the counts judge DBA/2J's call alone, and that call is sure.)
#          bxd_strains "D" with the strains' counts; call_d_source "BXD strains"; filled_founders "D";
#          call_before_fill "D:not in the callset"; in_callset 0
#          the annotation step 2w gave the row (gene, effect, SIFT, phyloP, rs number, repeat, place on the other assembly)
#        New columns of variant: in_callset (1 for every row the founders' callset holds, 0 for these), and GATK's calls
#        for the two DBA/2J and the two C57BL/6J libraries of Sasani et al. 2022 (empty for the callset's rows).
#        The new rows take the ids after the last one, in the order of bxd_variant, the same ids in both databases.
#     3. The other rows stay in bxd_variant, which becomes the table of alleles from the BXD strains that are not rows of
#        variant, each with its class (new column) and the rows of variant it rewrites (new column rewrites_variant_ids):
#          "written differently"        the same sequence as rows the callset lists, cut into SNPs and indels another way
#          "differs from a sure call"   it contradicts a call the callset was sure of within 10 bp; one of the two is wrong
#          "not compared"               too many alleles at the place to compare
#        None of them is counted as a variant of its own.
#   Not done here: no row of the callset is changed or removed. The consequence table (one row per transcript a variant
#   touches) gets no rows for the new variants, as bxd_variant had none; their main effect is in variant itself.
#   The checks, before anything is kept: every row of bxd_variant in 5.17 is in exactly one of the two tables in 5.18;
#   no new row has the place and alleles of a row variant already held; SQLite's quick check passes.
#   After this step: step 3 with WRITE_TABLES = True, 2s, 2p, 2e, step 3 with WRITE_TABLES = False, 5_serve, step 4.
#
# Inputs (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.17_mm10.sqlite and _mm39.sqlite (read only)
#                       data/local/sasani2022/derived/new_variants_sorted.tsv.gz (step 2y)
# Writes (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.18_mm10.sqlite and _mm39.sqlite
# Writes (in git):      UMHET3/variant_browser/bxd_variants_merged_run_info.txt
# Run from the top of the repository:   nice -n 10 .venv/bin/python -I UMHET3/variant_browser/2z_merge_bxd_variants.py
#
import collections, datetime, gzip, os, platform, shutil, sqlite3, sys, time

# ---- Settings (fixed before the first run) ---------------------------------------------------------------------------------------------
FOLDER = "data/local/founder_db"
FROM, TO = "5.17", "5.18"
SORTED = "data/local/sasani2022/derived/new_variants_sorted.tsv.gz"
RUN_RECORD = "UMHET3/variant_browser/bxd_variants_merged_run_info.txt"
MERGED = ("adds", "replaces a doubtful call")                                          # the classes of step 2y whose rows go into variant
KEPT_APART = ("written differently", "differs from a sure call", "not compared")       # and those that stay in bxd_variant
SHARED = ["symbol", "gene_id", "transcript", "exon", "domain", "function", "detail", "residue", "transcripts_touched", "agrees_with_ensembl", "phylop", "sift_score", "sift", "in_duplication", "rsid",
          "repeat_unit", "repeat_copies", "repeat_motif", "repeat_class", "grcm39_differs", "grcm39_base"]      # columns that bxd_variant and variant both have, under one name
LIBRARIES = ["dba2j_library_1", "dba2j_library_2", "c57bl6j_library_1", "c57bl6j_library_2"]


def path(version, assembly): return os.path.join(FOLDER, "UMHET3_founder_variants_v%s_%s.sqlite" % (version, assembly))


def main():
    started = time.time()
    lines = []
    def say(text=""): lines.append(text); print(text, flush=True)
    say("2z_merge_bxd_variants.py, run %s on %s (%s, Python %s, SQLite %s)" % (datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.platform(), platform.python_version(), sqlite3.sqlite_version))
    say("The plan was fixed before the run (see the header of the code).")
    with gzip.open(SORTED, "rt") as handle:
        assert next(handle) == "id\tchromosome\tposition\tref\talt\tkind\tin_database_5.17\tclass\trewrites_variant_ids\n"
        sorted_rows = {int(f[0]): (f[7], f[8]) for f in (line.rstrip("\n").split("\t") for line in handle)}
    merged_ids = sorted(row_id for row_id, (name, _rewrites) in sorted_rows.items() if name in MERGED)
    say(); say("Step 2y's classes of the %s rows of bxd_variant: %s" % (format(len(sorted_rows), ","), "; ".join("%s %s" % (name, format(n, ",")) for name, n in collections.Counter(v[0] for v in sorted_rows.values()).most_common())))

    first_new = None
    for assembly in ("mm10", "mm39"):
        if os.path.exists(path(TO, assembly)): os.remove(path(TO, assembly))
        shutil.copyfile(path(FROM, assembly), path(TO, assembly))
        database = sqlite3.connect(path(TO, assembly)); database.row_factory = sqlite3.Row
        variant_columns = [row[1] for row in database.execute("PRAGMA table_info(variant)")]
        bxd_columns = [row[1] for row in database.execute("PRAGMA table_info(bxd_variant)")]
        before_variant, before_bxd, last_id = database.execute("SELECT COUNT(*) FROM variant").fetchone()[0], database.execute("SELECT COUNT(*) FROM bxd_variant").fetchone()[0], database.execute("SELECT MAX(id) FROM variant").fetchone()[0]
        if first_new is None: first_new = last_id + 1                                   # the same ids in both databases
        assert last_id < first_new, "the two databases do not end at the same id"
        missing = [row[0] for row in database.execute("SELECT id FROM bxd_variant") if row[0] not in sorted_rows]
        assert not missing, "%d rows of bxd_variant have no class from step 2y" % len(missing)

        # Step 2: the new columns, and the rows that go into variant
        database.execute("ALTER TABLE variant ADD COLUMN in_callset INTEGER")
        for column in LIBRARIES: database.execute("ALTER TABLE variant ADD COLUMN %s TEXT" % column)
        database.execute("UPDATE variant SET in_callset = 1")
        new_id = {row_id: first_new + rank for rank, row_id in enumerate(merged_ids)}
        written, by_kind = [], collections.Counter()
        for row in database.execute("SELECT * FROM bxd_variant ORDER BY id"):
            if row["id"] not in new_id: continue
            values = {"id": new_id[row["id"]], "chromosome": row["chromosome"], "position": row["position"], "ref": row["ref"], "alt": row["alt"], "kind": row["kind"],
                      "call_C": "", "call_B": row["call_B"], "call_H": "", "call_D": row["call_D"], "call_6NJ": "", "confident": 0, "b6nj_differs_from_reference": 0, "b6j_private": 0,
                      "filled_founders": "D", "call_before_fill": "D:not in the callset", "bxd_strains": "D", "bxd_d_samples": row["d_samples"], "bxd_d_homozygous": row["d_homozygous"],
                      "bxd_d_heterozygous": row["d_heterozygous"], "bxd_b_samples": row["b_samples"], "bxd_b_reference": row["b_reference"], "call_d_source": "BXD strains", "in_callset": 0}
            for column in SHARED + LIBRARIES: values[column] = row[column]
            values["grcm39_differs"] = row["grcm39_differs"] or 0                       # empty for the 6 rows that could not be moved to GRCm39; variant holds 0 there (fixed after the first try stopped on this, before anything was kept)
            for column in ("bxd_str_id", "mm10_chromosome", "mm10_position"):             # bxd_str_id: the mm10 database only; mm10_...: the GRCm39 database only
                if column in variant_columns and column in bxd_columns: values[column] = row[column]
            unknown = [column for column in values if column not in variant_columns + ["in_callset"] + LIBRARIES]
            assert not unknown, "columns that variant does not have: %s" % unknown
            written.append(values); by_kind[row["kind"]] += 1
        columns = list(written[0])
        assert all(list(values) == columns for values in written)
        database.executemany("INSERT INTO variant (%s) VALUES (%s)" % (", ".join(columns), ", ".join("?" * len(columns))), ([values[column] for column in columns] for values in written))

        # Step 3: bxd_variant keeps the rest, each with its class
        database.execute("ALTER TABLE bxd_variant ADD COLUMN class TEXT"); database.execute("ALTER TABLE bxd_variant ADD COLUMN rewrites_variant_ids TEXT")
        database.executemany("DELETE FROM bxd_variant WHERE id = ?", ((row_id,) for row_id in merged_ids))
        database.executemany("UPDATE bxd_variant SET class = ?, rewrites_variant_ids = ? WHERE id = ?", ((name, rewrites or None, row_id) for row_id, (name, rewrites) in sorted_rows.items() if name not in MERGED))

        # The checks
        after_variant, after_bxd = database.execute("SELECT COUNT(*) FROM variant").fetchone()[0], database.execute("SELECT COUNT(*) FROM bxd_variant").fetchone()[0]
        assert after_variant - before_variant == len(written) and before_bxd - after_bxd == len(written), "rows were lost or doubled"
        assert database.execute("SELECT COUNT(*) FROM bxd_variant WHERE class IS NULL OR class NOT IN (%s)" % ", ".join("?" * len(KEPT_APART)), KEPT_APART).fetchone()[0] == 0
        doubled = database.execute("SELECT COUNT(*) FROM variant AS new JOIN variant AS old ON old.chromosome = new.chromosome AND old.position = new.position AND old.ref = new.ref AND old.alt = new.alt AND old.in_callset = 1 "
                                   "WHERE new.in_callset = 0").fetchone()[0]
        assert doubled == 0, "%d new rows have the place and alleles of a row variant already held" % doubled
        database.executemany("INSERT OR REPLACE INTO source (item, value) VALUES (?, ?)", [
            ("database version", TO), ("database name", "v%s_%s" % (TO, assembly)),
            ("version %s" % TO, "version %s with the DBA/2J variants that the sequenced BXD strains added moved into the main table (steps 2x, 2y and 2z)" % FROM),
            ("BXD strains: merged (steps 2y and 2z)", "Rob Williams, 29 December 2026: these are old variants of DBA/2J, carried equally in every epoch of the family (step 2x), so they belong with DBA/2J's other variants. "
             "%d rows of variant have in_callset = 0: the founders' callset lacks them, the strains place them on the D haplotype (bxd_strains = 'D' and the counts), and BALB/cByJ and C3H/HeJ have no call there, "
             "so the row is not 'confident' for the four founders and has no pattern. Table bxd_variant keeps %d alleles from the strains that are not rows of variant, by class: written differently "
             "(the same sequence as the rows in rewrites_variant_ids), differs from a sure call, not compared" % (len(written), after_bxd)),
            ("BXD strains merged on", datetime.datetime.now().strftime("%Y-%m-%d %H:%M"))])
        database.commit()
        check = database.execute("PRAGMA quick_check").fetchone()[0]
        assert check == "ok", "SQLite's quick check: " + check
        say(); say("%s: variant %s -> %s rows (%s new: %s; ids %d to %d); bxd_variant %s -> %s rows (%s); quick check %s" % (
            assembly, format(before_variant, ","), format(after_variant, ","), format(len(written), ","), ", ".join("%s %s" % (kind, format(n, ",")) for kind, n in sorted(by_kind.items())), written[0]["id"], written[-1]["id"],
            format(before_bxd, ","), format(after_bxd, ","), "; ".join("%s %s" % (name, format(n, ",")) for name, n in database.execute("SELECT class, COUNT(*) FROM bxd_variant GROUP BY class ORDER BY 2 DESC")), check))
        sure_D = "call_D <> '' AND call_D NOT LIKE '%?%' AND call_D NOT LIKE '%/%' AND call_D <> call_B"
        for kind in ("SNP", "indel"):
            say("  %-6s DBA/2J surely differs from C57BL/6J: %s rows (of the callset %s, from the strains alone %s)" % (kind, format(database.execute("SELECT COUNT(*) FROM variant WHERE kind = ? AND " + sure_D, (kind,)).fetchone()[0], ","),
                format(database.execute("SELECT COUNT(*) FROM variant WHERE in_callset = 1 AND kind = ? AND " + sure_D, (kind,)).fetchone()[0], ","), format(database.execute("SELECT COUNT(*) FROM variant WHERE in_callset = 0 AND kind = ?", (kind,)).fetchone()[0], ",")))
        database.close()
    say(); say("%.0f seconds" % (time.time() - started))
    with open(RUN_RECORD, "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
