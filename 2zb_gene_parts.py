#
# 2zb_gene_parts.py - Step 2zb of the founder variant database: version 5.19, in which every variant inside a gene says its exon or intron
#
# Written by Claude (Fable 5.2) for Rob Williams, 30 December 2026. Python's standard library only.
#
# Why. Browser 23.62 began to say "exon 7 of 10" or "intron 1 of 15" for each variant, from the canonical transcripts of step 2za, but
# only on the page. Rob Williams, 30 December 2026, asked whether the database should carry it: "Yes, by all means build 5.19 of the
# SQLite." So a reader in SQL can ask, for example, for every large insertion private to one founder in a first intron.
#
# What version 5.19 adds to version 5.18, the same on mm10 and on GRCm39. Nothing else is changed: no call, no position, no count.
#   1. Table canonical_transcript: one transcript for each gene of Ensembl release 102 (step 2za gives the rule), with its exons.
#      Its positions are on mm10 in both files, and the column names say so (mm10_start, mm10_exon_starts, ...).
#   2. Columns gene_part and gene_part_transcript in the tables variant and structural_variant.
#        A variant in an exon:    gene_part "exon 7 of 10"; the transcript and exon number are those the database already gave it
#                                 (columns transcript and exon), and 10 is that transcript's number of exons.
#        A variant in an intron:  gene_part "intron 1 of 15", counted in the canonical transcript of its gene (column symbol), which
#                                 gene_part_transcript names. Introns are counted from the 5' end: intron 1 lies between exons 1 and 2.
#                                 An intron variant outside the canonical transcript (in a longer alternative one) has no gene_part.
#        A structural variant:    its own exon or intron, as step 2b placed it (columns exon and intron), in its own transcript.
#   3. Three Curator's Notes come with this version through curator_notes.tsv and step 3 (the 5,428 bp insertion of DBA/2J in Glb1;
#      the 12 bp difference before Nnmt; and at Nnt, what this database lacks). Step 2zc carries them to the GRCm39 file.
#
# The checks, before a file is kept:
#   - the two rows that prompted the work: structural variant 51902 is "intron 1 of 15" of Glb1; rs28209138 is "exon 7 of 10" of Rad51d;
#   - in Glb1 and 100 kb on each side, gene_part equals what the browser's row builder says, row for row;
#   - every gene_part of the GRCm39 file equals that of the mm10 file's row with the same id.
#
# Inputs (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.18_mm10.sqlite and _mm39.sqlite (read only)
# Input (in git):       UMHET3/variant_browser/canonical_transcripts.tsv.gz (step 2za)
# Writes (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.19_mm10.sqlite and _mm39.sqlite
# Writes (in git):      UMHET3/variant_browser/gene_parts_run_info.txt
# Run:                  nice -n 10 .venv/bin/python -I UMHET3/variant_browser/2zb_gene_parts.py        (about 3 minutes)
# Then:                 step 3 with WRITE_TABLES = True (the notes), step 2zc, step 3 with WRITE_TABLES = False.
#

import bisect, gzip, os, shutil, sqlite3, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
FOLDER = os.path.join(HERE, "..", "..", "data", "local", "founder_db")
GENE_MODELS = os.path.join(HERE, "canonical_transcripts.tsv.gz")
RUN_INFO = os.path.join(HERE, "gene_parts_run_info.txt")
FROM, TO = "5.18", "5.19"
CHECK_REGION = ("9", 114301076, 114574898)                                             # Glb1 and 100 kb on each side (mm10)


def path(version, assembly): return os.path.join(FOLDER, "UMHET3_founder_variants_v%s_%s.sqlite" % (version, assembly))


def readGeneModels():
    canonical, exons, rows = {}, {}, []
    with gzip.open(GENE_MODELS, "rt") as handle:
        for line in handle:
            part = line.rstrip("\n").split("\t")
            if part[0] == "N": exons[int(part[1])] = int(part[2])
            elif part[0] == "G":
                starts, ends = [int(value) for value in part[7].split(",")], [int(value) for value in part[8].split(",")]
                canonical.setdefault((part[1], part[2]), []).append((part[3], int(part[4]), int(part[5]), int(part[6]), starts, ends))
                rows.append((part[2], part[1], part[3], "ENSMUST%011d" % int(part[4]), len(starts), len(starts) - 1, int(part[5]), int(part[6]), part[7], part[8]))
    return canonical, exons, rows


def partOfVariant(canonical, exons, chromosome, position, symbol, transcript, exon, domain):
    """gene_part and gene_part_transcript of a short variant; the rule of browser_rows.numberExonsAndIntrons."""
    if exon:
        number = int(transcript[7:]) if transcript else 0
        return ("exon %d of %d" % (exon, exons[number]), transcript) if number in exons else (None, None)
    if domain == "Intron" and symbol:
        for strand, number, start, end, starts, ends in canonical.get((chromosome, symbol), ()):
            at = bisect.bisect_right(starts, position) - 1
            if start <= position <= end and 0 <= at < len(starts) - 1 and position > ends[at]:
                return "intron %d of %d" % (at + 1 if strand == "+" else len(starts) - 1 - at, len(starts) - 1), "ENSMUST%011d" % number
    return None, None


def main():
    started, lines = time.time(), []
    def say(text=""): lines.append(text); print(text, flush=True)
    say("Step 2zb: database %s from %s, with the exon or intron of every variant inside a gene" % (TO, FROM))
    say("Run on %s with Python %s and SQLite %s" % (time.strftime("%d %B %Y %H:%M"), sys.version.split()[0], sqlite3.sqlite_version))
    canonical, exons, model_rows = readGeneModels()
    say("Gene models: %d canonical transcripts, the number of exons of %d transcripts" % (len(model_rows), len(exons)))
    for assembly in ("mm10", "mm39"):
        for version in (FROM,): assert os.path.exists(path(version, assembly)), path(version, assembly)
        shutil.copyfile(path(FROM, assembly), path(TO, assembly))
        database = sqlite3.connect(path(TO, assembly))
        where_chromosome, where_position = ("chromosome", "position") if assembly == "mm10" else ("mm10_chromosome", "mm10_position")
        # 1. the canonical transcripts
        database.execute("DROP TABLE IF EXISTS canonical_transcript")
        database.execute("CREATE TABLE canonical_transcript (symbol TEXT, chromosome TEXT, strand TEXT, transcript TEXT, exons INTEGER, introns INTEGER, "
                         "mm10_start INTEGER, mm10_end INTEGER, mm10_exon_starts TEXT, mm10_exon_ends TEXT)")
        database.executemany("INSERT INTO canonical_transcript VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", model_rows)
        database.execute("CREATE INDEX canonical_transcript_symbol ON canonical_transcript (symbol)")
        # 2. the short variants
        for table in ("variant", "structural_variant"):
            for column in ("gene_part", "gene_part_transcript"): database.execute("ALTER TABLE %s ADD COLUMN %s TEXT" % (table, column))
        found, batch, tally = 0, [], {"exon": 0, "intron": 0, "intron outside the canonical transcript": 0, "exon of a transcript without a count": 0}
        reader = database.cursor()
        reader.execute("SELECT id, %s, %s, symbol, transcript, exon, domain FROM variant WHERE exon IS NOT NULL OR (domain = 'Intron' AND symbol IS NOT NULL)" % (where_chromosome, where_position))
        writer = database.cursor()
        for number, chromosome, position, symbol, transcript, exon, domain in reader.fetchall():
            part, of = partOfVariant(canonical, exons, chromosome, position, symbol, transcript, exon, domain)
            if part is None: tally["exon of a transcript without a count" if exon else "intron outside the canonical transcript"] += 1; continue
            tally[part.split(" ")[0]] += 1
            batch.append((part, of, number))
            if len(batch) >= 200000: writer.executemany("UPDATE variant SET gene_part = ?, gene_part_transcript = ? WHERE id = ?", batch); batch = []
        writer.executemany("UPDATE variant SET gene_part = ?, gene_part_transcript = ? WHERE id = ?", batch)
        # 3. the structural variants: their own exon or intron (step 2b), in their own transcript
        sv_exon = sv_intron = 0
        for number, transcript, exon, intron in database.execute("SELECT id, transcript, exon, intron FROM structural_variant WHERE exon IS NOT NULL OR (intron IS NOT NULL AND intron <> '')").fetchall():
            count = exons.get(int(transcript[7:])) if transcript else None
            part = intron if intron else ("exon %d of %d" % (exon, count) if count else None)
            if part is None: continue
            sv_exon += part.startswith("exon"); sv_intron += part.startswith("intron")
            writer.execute("UPDATE structural_variant SET gene_part = ?, gene_part_transcript = ? WHERE id = ?", (part, transcript, number))
        database.executemany("INSERT OR REPLACE INTO source (item, value) VALUES (?, ?)", [
            ("version " + TO, "version %s with the exon or intron of every variant inside a gene (step 2zb, %s): table canonical_transcript, and columns gene_part and "
                              "gene_part_transcript in variant and structural_variant. No call, position or count is changed." % (FROM, time.strftime("%Y-%m-%d"))),
            ("canonical transcripts from", "Ensembl release 102 (GRCm38), one for each gene: a Consensus CDS transcript, then one of GENCODE's basic set, then a protein-coding one, "
                                           "then the longest coding sequence, the longest transcript, the lowest ID (step 2za). Positions in canonical_transcript are on mm10 in both files."),
            ("database version", TO), ("database name", "v%s_%s" % (TO, assembly))])
        database.commit()
        # the checks
        sv = database.execute("SELECT gene_part, gene_part_transcript FROM structural_variant WHERE id = 51902").fetchone()
        snp = database.execute("SELECT gene_part, gene_part_transcript FROM variant WHERE rsid = 'rs28209138'").fetchone()
        assert sv == ("intron 1 of 15", "ENSMUST00000063042") and snp == ("exon 7 of 10", "ENSMUST00000018985"), (sv, snp)
        say()
        say("%s: variant: exon %s, intron %s; left without: %s intron variants outside the canonical transcript, %s in an exon of a transcript without a count" % (
            assembly, format(tally["exon"], ","), format(tally["intron"], ","), format(tally["intron outside the canonical transcript"], ","), format(tally["exon of a transcript without a count"], ",")))
        say("%s: structural_variant: exon %s, intron %s" % (assembly, format(sv_exon, ","), format(sv_intron, ",")))
        say("%s: checks: structural variant 51902 is %s of %s; rs28209138 is %s of %s" % (assembly, sv[0], sv[1], snp[0], snp[1]))
        if assembly == "mm10":                                                         # against the browser's row builder, row for row
            sys.path.insert(0, HERE)
            import browser_rows
            rows = browser_rows.rowsOf(database, *CHECK_REGION)
            in_database = {str(number): part for number, part in database.execute("SELECT id, gene_part FROM variant WHERE chromosome = ? AND position BETWEEN ? AND ?", CHECK_REGION)}
            in_database.update({"SV%d" % number: part for number, part in database.execute("SELECT id, gene_part FROM structural_variant WHERE chromosome = ? AND start <= ? AND end >= ?", (CHECK_REGION[0], CHECK_REGION[2], CHECK_REGION[1]))})
            compared = [(str(row[0]), row[12] if isinstance(row[12], str) else None) for row in rows if str(row[0]) in in_database]
            differ = [(key, said, in_database[key]) for key, said in compared if said != in_database[key]]
            say("mm10: check against the browser's rows in Glb1 and 100 kb on each side: %d rows compared, %d differ" % (len(compared), len(differ)))
            assert compared and not differ, differ[:5]
        database.close()
    # the two files against each other, by id
    database = sqlite3.connect("file:" + path(TO, "mm39") + "?mode=ro", uri=True)
    database.execute("ATTACH DATABASE ? AS mm10", ("file:" + path(TO, "mm10") + "?mode=ro",))
    both, differ = database.execute("SELECT COUNT(*), SUM(a.gene_part IS NOT b.gene_part OR a.gene_part_transcript IS NOT b.gene_part_transcript) FROM variant a JOIN mm10.variant b ON a.id = b.id").fetchone()
    say()
    say("The two files, row for row by id: %s variants in both, %d with a different gene_part" % (format(both, ","), differ or 0))
    assert not differ
    database.close()
    for assembly in ("mm10", "mm39"): say("%s: %s, %.2f GB" % (assembly, os.path.basename(path(TO, assembly)), os.path.getsize(path(TO, assembly)) / 1e9))
    say("Minutes: %.1f" % ((time.time() - started) / 60))
    open(RUN_INFO, "w", encoding="utf-8").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
