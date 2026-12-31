#
# 2zd_settle_with_2008_reads.py - Step 2zd of the founder variant database: version 5.20, in which the reads of Rob Williams's 2008 DBA/2J mouse settle DBA/2J calls
#
# Written by Claude (Fable 5.2) for Rob Williams, 30 December 2026. Rob Williams, the same day, asked "Score every doubtful place
# with the 2008 reads and build database 5.20 from the result?": "Yes, build 5.20". The rule is Claude's: its six lines stand in the
# header of step 13c and were committed (3b8caeb) before the reads were scored. This step applies them and adds nothing but one
# guard (line 3 below), written while the full pass was running and before any of its numbers was seen.
#
#   The animals. Two F224 females of the DBA/2J foundation stock of The Jackson Laboratory, born in 2008 and sequenced at the
#   University of Tennessee Health Science (Wang et al. 2016, Nature Communications 7:10464; SRA009489). Their Illumina reads
#   (16 runs, 1.61 billion reads, about 51 times the genome) were placed on GRCm38 in step 13 and scored in step 13c. They
#   are a third source for DBA/2J's alleles, beside the Sanger sample of the founders' callset and the 153 sequenced BXD
#   samples (Sasani et al. 2022), and independent of both.
#
#   The rule (step 13c gives the verdicts; "the allele" is an alternate allele of a row):
#     1. Every scored allele gets the verdict of the 2008 mouse and its read counts: one row each in the new table
#        dba2j_2008_allele, and the leading allele of a row in four new columns of variant and bxd_variant (the leading
#        allele: the one that is "homozygous for the allele", else the one with the most reads).
#     2. A doubtful call (two alleles, few reads, no call) becomes a sure call of an allele whose verdict is "homozygous for
#        the allele", unless the BXD strains tested the allele and did not find it on the D haplotype ("neither", "B").
#     3. A doubtful reference call (few reads) becomes a sure reference call where the verdict of every alternate allele of
#        the row is "not carried". The guard added here, mirroring line 2: not where the BXD strains place an alternate
#        allele of the row on the D haplotype (a verdict that begins with "D").
#     4. An allele kept apart (table bxd_variant, class "differs from a sure call") becomes a row of variant where its
#        verdict is "homozygous for the allele". It is written as step 2z wrote the rows from the strains: in_callset 0,
#        BALB/cByJ and C3H/HeJ blank, not "confident" for the four founders.
#     5. Lines 2 and 4 hold only if no allele that cannot be there together with the allele stays a sure call. Such an
#        allele of the founders' callset loses DBA/2J's call (call_D empty, the old call kept in call_before_fill,
#        call_d_source "2008 reads: another allele") if its own verdict is "another allele"; if its verdict is anything
#        else, or the call is one from the BXD strains, nothing at that place changes. And they hold only if at most
#        MAX_AT_ODDS of the reads with the allele fit it only when a sure neighbor is left out.
#        ADDED AFTER THE FIRST BUILD (30 December 2026, 22:40), the one change made after results were seen: a sure call of
#        the callset that the BXD strains themselves bear out (their verdict for it begins with "D") is not withdrawn, so
#        nothing at that place changes. The first build withdrew 150 such calls (of 5,538): the 2008 reads fit another
#        allele at the place, but the strains carry the callset's one, in 77 of 77 samples with the D haplotype at the
#        first place looked at. Line 6 already says that 153 strains outweigh one mouse; line 5 as first written forgot
#        the callset calls that the strains confirm. The guard only leaves calls as they were.
#     6. Nothing else changes. Calls from the BXD strains stay whatever one mouse shows. A two-allele call that the 2008
#        reads show as "not carried" stays in doubt, with the verdict in its column: making DBA/2J surely the reference
#        there is Rob Williams's decision.
#   The columns that follow from the calls (confident, pattern, alleles, mother_differs, father_differs) are worked out
#   again by step 2's rule, which is first checked against one row in seven of the database as it stands.
#   If the yardstick or the control of step 13c failed (its predictions P1 and P2), this step stops and changes nothing.
#
#   The same changes are made, by row id, in the mm10 and the GRCm39 database. Version 5.19 is copied and not changed.
#   After this step: step 3 with WRITE_TABLES = True, 2s, 2p, 2e, step 3 with WRITE_TABLES = False, 5_serve, step 4.
#
# Inputs (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.19_mm10.sqlite and _mm39.sqlite (read only)
#                       data/local/dba2j_2008_reads/every_doubtful_place_chr<N>.tsv.gz (step 13c)
# Writes (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.20_mm10.sqlite and _mm39.sqlite
# Writes (in git):      UMHET3/variant_browser/dba2j_2008_reads_settle_run_info.txt and dba2j_2008_reads_settle_counts.tsv
# Run from the top of the repository:   nice -n 10 .venv/bin/python -I UMHET3/variant_browser/2zd_settle_with_2008_reads.py
#
import collections, datetime, gzip, importlib.util, os, platform, shutil, sqlite3, time

# ---- Settings ----------------------------------------------------------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
FOLDER = "data/local/founder_db"
FROM, TO = "5.19", "5.20"
SCORED = "data/local/dba2j_2008_reads/every_doubtful_place_chr%s.tsv.gz"
CHROMOSOMES = [str(n) for n in range(1, 20)] + ["X"]
MAX_AT_ODDS = 0.10                                                                     # as in step 13c
HOMOZYGOUS, NOT_CARRIED, ANOTHER = "homozygous for the allele", "not carried", "another allele"
CALLED = [HOMOZYGOUS, "two alleles", NOT_CARRIED, ANOTHER, "not carried or another allele", "without the allele"]
YARDSTICKS = [("P1", "A", "SNP", False, [HOMOZYGOUS], 0.97), ("P1", "A", "indel", True, [HOMOZYGOUS], 0.97), ("P2", "F", "SNP", False, CALLED[2:], 0.98), ("P2", "F", "indel", False, CALLED[2:], 0.98)]
SOURCE_SET, SOURCE_WITHDRAWN = "2008 reads", "2008 reads: another allele"
RUN_RECORD, COUNTS = "UMHET3/variant_browser/dba2j_2008_reads_settle_run_info.txt", "UMHET3/variant_browser/dba2j_2008_reads_settle_counts.tsv"
SHARED = ["symbol", "gene_id", "transcript", "exon", "domain", "function", "detail", "residue", "transcripts_touched", "agrees_with_ensembl", "phylop", "sift_score", "sift", "in_duplication", "rsid",
          "repeat_unit", "repeat_copies", "repeat_motif", "repeat_class", "grcm39_differs", "grcm39_base"]      # columns that bxd_variant and variant both have, under one name (step 2z)
LIBRARIES = ["dba2j_library_1", "dba2j_library_2", "c57bl6j_library_1", "c57bl6j_library_2"]
NEW_COLUMNS = [("dba2j_2008_reads", "TEXT"), ("dba2j_2008_allele", "TEXT"), ("dba2j_2008_with", "INTEGER"), ("dba2j_2008_without", "INTEGER")]
ALLELE_TABLE = ("CREATE TABLE dba2j_2008_allele (in_table TEXT, row_id INTEGER, allele_number INTEGER, chromosome TEXT, mm10_position INTEGER, ref TEXT, alt TEXT, kind TEXT, asked_as TEXT, verdict TEXT, "
                "reads_with INTEGER, reads_with_at_odds_with_a_sure_neighbor INTEGER, reads_without INTEGER, reads_not_carried INTEGER, reads_another_allele INTEGER, reads_cannot_tell INTEGER, "
                "reads_low_mapping_quality INTEGER, alleles_at_the_same_place INTEGER, sure_alleles_at_the_same_place TEXT, other_alleles_within_30_bases INTEGER, best_other_allele TEXT, change_made TEXT)")
ASKED_AS = {"A": "yardstick: sure in the Sanger sample", "F": "control: DBA/2J surely reference", "B": "made sure by the BXD strains", "C": "added from the BXD strains", "E1": "in doubt: two alleles",
            "E2": "in doubt: few reads, an alternate allele", "E2r": "in doubt: few reads, the reference", "E3": "in doubt: no call", "G": "kept apart: differs from a sure call",
            "S": "sure in the callset, cannot be there with another allele asked about"}


def path(version, assembly): return os.path.join(FOLDER, "UMHET3_founder_variants_v%s_%s.sqlite" % (version, assembly))


def load(name):                                                                        # another step of this folder, as a module
    spec = importlib.util.spec_from_file_location(name.split(".")[0].replace("-", "_"), os.path.join(HERE, name))
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def sure(call): return bool(call) and "?" not in call and "/" not in call


def derived(c, b, h, d, call_6nj):                                                     # step 2's rule, as step 2w wrote it: (confident, pattern, alleles, mother_differs, father_differs)
    if not (sure(c) and sure(h) and sure(d)) or "/" in (call_6nj or ""): return 0, None, None, None, None
    numbered = {}
    pattern = "".join(str(numbered.setdefault(allele, len(numbered))) for allele in (c, b, h, d))
    return 1, pattern, len(numbered), int(c != b), int(h != d)


def main():
    started, lines = time.time(), []
    def say(text=""): lines.append(text); print(text, flush=True)
    say("2zd_settle_with_2008_reads.py, run %s on %s (%s, Python %s, SQLite %s)" % (datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.platform(), platform.python_version(), sqlite3.sqlite_version))
    say("Database %s from %s. The rule was fixed in the header of step 13c before the reads were scored; this step applies it." % (TO, FROM))

    # ---- Step 1: what step 13c found, allele by allele ----
    scored, head = {}, None                                                             # (table, row id, allele number) -> the row of step 13c's table
    for chromosome in CHROMOSOMES:
        assert os.path.exists(SCORED % chromosome + ".done"), "step 13c has not finished Chr %s" % chromosome
        with gzip.open(SCORED % chromosome, "rt") as handle:
            head = next(handle).rstrip("\n").split("\t")
            for line in handle:
                f = dict(zip(head, line.rstrip("\n").split("\t")))
                for name in ("id", "allele_number", "position", "rivals", "near", "reads_with", "reads_with_at_odds_with_a_sure_neighbor", "reads_without", "reads_not_carried", "reads_another_allele", "reads_cannot_tell", "reads_low_mapping_quality"): f[name] = int(f[name])
                scored[(f["table"], f["id"], f["allele_number"])] = f
    by_row = collections.defaultdict(list)
    for (table, row_id, number), f in scored.items(): by_row[(table, row_id)].append(f)
    for results in by_row.values(): results.sort(key=lambda f: f["allele_number"])
    say(); say("Step 13c scored %s alleles of %s rows." % (format(len(scored), ","), format(len(by_row), ",")))

    # ---- Step 2: the yardstick and the control must have held ----
    for label, name, kind, alone, verdicts, least in YARDSTICKS:
        chosen = [f["verdict"] for f in scored.values() if f["set"] == name and f["kind"] == kind and (not alone or f["near"] == 0) and f["verdict"] in CALLED]
        share = sum(v in verdicts for v in chosen) / len(chosen)
        say("  %s  %s %-5s%s: %.2f%% of %s (%.0f%% or more is asked)" % (label, name, kind, ", alone" if alone else "", 100 * share, format(len(chosen), ","), 100 * least))
        assert share >= least, "the yardstick or the control of step 13c did not hold: nothing is changed"

    # ---- Step 3: the rule for a call, checked against the database as it stands ----
    database = sqlite3.connect("file:%s?mode=ro" % path(FROM, "mm10"), uri=True); database.row_factory = sqlite3.Row
    checked = differ = 0
    for row in database.execute("SELECT call_C, call_B, call_H, call_D, call_6NJ, confident, pattern, alleles, mother_differs, father_differs FROM variant WHERE id % 7 = 0"):
        checked += 1; differ += derived(*tuple(row)[:5]) != tuple(row)[5:]
    say(); say("Step 2's rule for confident, pattern, alleles, mother_differs and father_differs, against one row in seven of %s: %s rows, %d differ." % (FROM, format(checked, ","), differ))
    assert differ == 0

    # ---- Step 4: what changes, by the six lines of the rule ----
    facts = {}                                                                         # row id -> what 5.19 holds for the rows of variant that were scored
    wanted = sorted(row_id for table, row_id in by_row if table == "variant")
    for start in range(0, len(wanted), 900):
        chunk = wanted[start:start + 900]
        for row in database.execute("SELECT id, ref, alt, kind, call_C, call_B, call_H, call_D, call_6NJ, filled_founders, call_before_fill, call_d_source, in_callset, bxd_strains FROM variant WHERE id IN (%s)" % ",".join("?" * len(chunk)), chunk): facts[row["id"]] = dict(row)
    database.close()
    why_not = collections.Counter()
    def rivalsAllow(f):
        """Line 5: the sure alleles that cannot be there together with this one. Returns the rows that lose their call, or None if one of them stays sure."""
        lose = []
        for key in filter(None, f["sure_rivals"].split(";")):
            table, row_id, number = key.split(":")
            rival, of = scored.get((table, int(row_id), int(number))), facts.get(int(row_id))
            if rival is None or of is None or of["in_callset"] != 1 or of["call_d_source"] == "BXD strains" or rival["verdict"] != ANOTHER: return None
            if (of["bxd_strains"] or "").startswith("D"): return None                   # added after the first build: the strains bear this sure call out (see the header)
            lose.append(int(row_id))
        return lose
    def atOdds(f): return f["reads_with_at_odds_with_a_sure_neighbor"] > MAX_AT_ODDS * f["reads_with"]
    set_allele, set_reference, moved, withdrawn, chosen = {}, set(), {}, {}, set()      # row id -> allele; row ids; bxd_variant id -> its result; row id -> the row that takes its place; (row id, allele number) set
    for (table, row_id), results in sorted(by_row.items()):
        name = results[0]["set"]
        kind = results[0]["kind"]
        if name in ("E1", "E2", "E3"):                                                 # line 2
            homozygous = [f for f in results if f["verdict"] == HOMOZYGOUS]
            if not homozygous: continue
            f = homozygous[0]
            if len(homozygous) > 1: why_not[(name, kind, "two alleles of the row are both homozygous")] += 1; continue
            if facts[row_id]["bxd_strains"] in ("neither", "B"): why_not[(name, kind, "the BXD strains tested the allele and did not find it on D")] += 1; continue
            if atOdds(f): why_not[(name, kind, "the allele is at odds with a sure neighbor")] += 1; continue
            lose = rivalsAllow(f)
            if lose is None: why_not[(name, kind, "an allele that cannot be there with it stays sure")] += 1; continue
            set_allele[row_id] = facts[row_id]["alt"].split(",")[f["allele_number"] - 1]; chosen.add((row_id, f["allele_number"]))
            for other in lose: withdrawn[other] = "variant:%d" % row_id
        elif name == "E2r":                                                            # line 3
            alts = facts[row_id]["alt"].split(",")
            if len(results) != len(alts) or any(f["verdict"] != NOT_CARRIED for f in results): continue
            if (facts[row_id]["bxd_strains"] or "").startswith("D"): why_not[(name, kind, "the BXD strains place an allele of the row on D")] += 1; continue
            set_reference.add(row_id)
        elif name == "G":                                                              # line 4
            f = results[0]
            if f["verdict"] != HOMOZYGOUS: continue
            if atOdds(f): why_not[(name, kind, "the allele is at odds with a sure neighbor")] += 1; continue
            lose = rivalsAllow(f)
            if lose is None: why_not[(name, kind, "an allele that cannot be there with it stays sure")] += 1; continue
            moved[row_id] = f
            for other in lose: withdrawn[other] = "bxd_variant:%d" % row_id
    assert not (set(withdrawn) & set(set_allele)) and not (set(withdrawn) & set_reference)
    say(); say("By the rule: %s doubtful calls become a sure call of an allele; %s doubtful reference calls become sure; %s alleles kept apart become rows of variant; %s sure calls of the callset are withdrawn (another allele)." % (
        format(len(set_allele), ","), format(len(set_reference), ","), format(len(moved), ","), format(len(withdrawn), ",")))
    say("Homozygous in the 2008 reads but left as they were, by reason:")
    for (name, kind, reason), n in sorted(why_not.items()): say("  %-3s %-5s %-62s %8s" % (name, kind, reason, format(n, ",")))

    # ---- Step 5: the two databases ----
    step2zb = load("2zb_gene_parts.py")
    canonical, exons, _model_rows = step2zb.readGeneModels()
    first_new, tally = None, collections.Counter()
    census = ("SELECT kind, SUM(call_D <> '' AND replace(call_D, '?', '') <> call_B), SUM(call_D <> '' AND call_D NOT LIKE '%?%' AND call_D NOT LIKE '%/%' AND call_D <> call_B), SUM(confident), "
              "SUM(call_D <> '' AND call_D NOT LIKE '%?%' AND call_D NOT LIKE '%/%') FROM variant WHERE kind IN ('SNP', 'indel') GROUP BY kind")
    for assembly in ("mm10", "mm39"):
        if os.path.exists(path(TO, assembly)): os.remove(path(TO, assembly))
        shutil.copyfile(path(FROM, assembly), path(TO, assembly))
        database = sqlite3.connect(path(TO, assembly)); database.row_factory = sqlite3.Row
        before = {row[0]: tuple(row)[1:] for row in database.execute(census)}
        variant_columns = [row[1] for row in database.execute("PRAGMA table_info(variant)")]
        bxd_columns = [row[1] for row in database.execute("PRAGMA table_info(bxd_variant)")]
        before_variant, before_bxd, last_id = database.execute("SELECT COUNT(*) FROM variant").fetchone()[0], database.execute("SELECT COUNT(*) FROM bxd_variant").fetchone()[0], database.execute("SELECT MAX(id) FROM variant").fetchone()[0]
        if first_new is None: first_new = last_id + 1                                   # the same ids in both databases
        assert last_id < first_new, "the two databases do not end at the same id"
        new_id = {row_id: first_new + rank for rank, row_id in enumerate(sorted(moved))}

        # line 1: the verdicts
        database.execute("DROP TABLE IF EXISTS dba2j_2008_allele"); database.execute(ALLELE_TABLE)
        for table in ("variant", "bxd_variant"):
            for column, kind in NEW_COLUMNS: database.execute("ALTER TABLE %s ADD COLUMN %s %s" % (table, column, kind))
        def changeOf(table, row_id, number):
            if table == "variant" and (row_id, number) in chosen: return "DBA/2J's call set to this allele"
            if table == "variant" and row_id in set_reference: return "DBA/2J's call set to the reference"
            if table == "variant" and row_id in withdrawn: return "DBA/2J's call withdrawn: the allele of %s is carried" % ("variant:%d" % new_id[int(withdrawn[row_id].split(":")[1])] if withdrawn[row_id].startswith("bxd_variant") else withdrawn[row_id])
            if table == "bxd_variant" and row_id in moved: return "moved into table variant as row %d" % new_id[row_id]
            return None
        def rowOf(key, f):
            table, row_id, number = key
            placed = ("variant", new_id[row_id]) if table == "bxd_variant" and row_id in moved else (table, row_id)
            return (placed[0], placed[1], number, f["chromosome"], f["position"], f["ref"], f["alt"], f["kind"], ASKED_AS[f["set"]], f["verdict"], f["reads_with"], f["reads_with_at_odds_with_a_sure_neighbor"], f["reads_without"],
                    f["reads_not_carried"], f["reads_another_allele"], f["reads_cannot_tell"], f["reads_low_mapping_quality"], f["rivals"], f["sure_rivals"] or None, f["near"], f["top_rival"] or None, changeOf(table, row_id, number))
        allele_rows = [rowOf(key, f) for key, f in sorted(scored.items())]
        database.executemany("INSERT INTO dba2j_2008_allele VALUES (%s)" % ", ".join("?" * 22), allele_rows)
        database.execute("CREATE INDEX dba2j_2008_allele_row ON dba2j_2008_allele (in_table, row_id)")
        leading = []
        for (table, row_id), results in by_row.items():
            f = min(results, key=lambda f: (f["verdict"] != HOMOZYGOUS, -f["reads_with"], f["allele_number"]))
            leading.append((table, (f["verdict"], f["alt"], f["reads_with"], f["reads_without"], row_id)))
        for table in ("variant", "bxd_variant"):
            database.executemany("UPDATE %s SET dba2j_2008_reads = ?, dba2j_2008_allele = ?, dba2j_2008_with = ?, dba2j_2008_without = ? WHERE id = ?" % table, (values for name, values in leading if name == table))

        # lines 2, 3 and 5: the calls
        def setCall(row_id, call, source):
            row = database.execute("SELECT call_C, call_B, call_H, call_D, call_6NJ, filled_founders, call_before_fill FROM variant WHERE id = ?", (row_id,)).fetchone()
            if row is None: tally[(assembly, "rows this database does not hold")] += 1; return
            c, b, h, d, call_6nj, filled, kept = tuple(row)
            confident, pattern, alleles, mother, father = derived(c, b, h, call, call_6nj)
            filled_now = filled if (not call or "D" in (filled or "").split("+")) else "+".join(filter(None, [filled, "D"]))
            database.execute("UPDATE variant SET call_D = ?, confident = ?, pattern = ?, alleles = ?, mother_differs = ?, father_differs = ?, filled_founders = ?, call_before_fill = ?, call_d_source = ? WHERE id = ?",
                             (call, confident, pattern, alleles, mother, father, filled_now, "; ".join(filter(None, [kept, "D:%s" % (d or "no call")])), source, row_id))
            tally[(assembly, source, "confident for the four founders" if confident else "not confident for the four founders")] += 1
        for row_id, allele in sorted(set_allele.items()): setCall(row_id, allele, SOURCE_SET)
        for row_id in sorted(set_reference): setCall(row_id, facts[row_id]["ref"], SOURCE_SET)
        for row_id in sorted(withdrawn): setCall(row_id, "", SOURCE_WITHDRAWN)

        # line 4: the alleles kept apart that the 2008 mouse carries, as step 2z wrote the rows from the strains
        where_chromosome, where_position = ("chromosome", "position") if assembly == "mm10" else ("mm10_chromosome", "mm10_position")
        written = []
        for row in database.execute("SELECT * FROM bxd_variant ORDER BY id").fetchall():
            if row["id"] not in new_id: continue
            f = moved[row["id"]]
            values = {"id": new_id[row["id"]], "chromosome": row["chromosome"], "position": row["position"], "ref": row["ref"], "alt": row["alt"], "kind": row["kind"],
                      "call_C": "", "call_B": row["call_B"], "call_H": "", "call_D": row["call_D"], "call_6NJ": "", "confident": 0, "b6nj_differs_from_reference": 0, "b6j_private": 0,
                      "filled_founders": "D", "call_before_fill": "D:not in the callset", "bxd_strains": "D", "bxd_d_samples": row["d_samples"], "bxd_d_homozygous": row["d_homozygous"],
                      "bxd_d_heterozygous": row["d_heterozygous"], "bxd_b_samples": row["b_samples"], "bxd_b_reference": row["b_reference"], "call_d_source": "BXD strains", "in_callset": 0,
                      "dba2j_2008_reads": f["verdict"], "dba2j_2008_allele": f["alt"], "dba2j_2008_with": f["reads_with"], "dba2j_2008_without": f["reads_without"]}
            for column in SHARED + LIBRARIES: values[column] = row[column]
            values["grcm39_differs"] = row["grcm39_differs"] or 0
            for column in ("bxd_str_id", "mm10_chromosome", "mm10_position"):             # bxd_str_id: the mm10 database only; mm10_...: the GRCm39 database only
                if column in variant_columns and column in bxd_columns: values[column] = row[column]
            values["gene_part"], values["gene_part_transcript"] = step2zb.partOfVariant(canonical, exons, row[where_chromosome], row[where_position], row["symbol"], row["transcript"], row["exon"], row["domain"])
            unknown = [column for column in values if column not in variant_columns + [name for name, _kind in NEW_COLUMNS]]
            assert not unknown, "columns that variant does not have: %s" % unknown
            written.append(values)
        if written:
            columns = list(written[0])
            assert all(list(values) == columns for values in written)
            database.executemany("INSERT INTO variant (%s) VALUES (%s)" % (", ".join(columns), ", ".join("?" * len(columns))), ([values[column] for column in columns] for values in written))
            old_id = {new: old for old, new in new_id.items()}
            database.executemany("DELETE FROM bxd_variant WHERE id = ?", ((old_id[values["id"]],) for values in written))
        missing = len(new_id) - len(written)
        for table in ("variant", "bxd_variant"):                                        # the GRCm39 database lacks the rows that could not be moved to it
            tally[(assembly, "scored alleles of rows this database does not hold")] += database.execute("DELETE FROM dba2j_2008_allele WHERE in_table = ? AND row_id NOT IN (SELECT id FROM %s)" % table, (table,)).rowcount

        # The checks
        after_variant, after_bxd = database.execute("SELECT COUNT(*) FROM variant").fetchone()[0], database.execute("SELECT COUNT(*) FROM bxd_variant").fetchone()[0]
        assert after_variant - before_variant == len(written) and before_bxd - after_bxd == len(written), "rows were lost or doubled"
        doubled = database.execute("SELECT COUNT(*) FROM variant AS new JOIN variant AS old ON old.chromosome = new.chromosome AND old.position = new.position AND old.ref = new.ref AND old.alt = new.alt AND old.id < ? WHERE new.id >= ?", (first_new, first_new)).fetchone()[0]
        assert doubled == 0, "%d new rows have the place and alleles of a row variant already held" % doubled
        unruly = database.execute("SELECT COUNT(*) FROM variant WHERE call_d_source IN (?, ?) AND confident = 1 AND (call_D = '' OR call_D LIKE '%/%' OR call_D LIKE '%?%')", (SOURCE_SET, SOURCE_WITHDRAWN)).fetchone()[0]
        assert unruly == 0
        after = {row[0]: tuple(row)[1:] for row in database.execute(census)}
        old = database.execute("SELECT value FROM source WHERE item = 'confident call'").fetchone()[0]
        database.executemany("INSERT OR REPLACE INTO source (item, value) VALUES (?, ?)", [
            ("database version", TO), ("database name", "v%s_%s" % (TO, assembly)),
            ("version %s" % TO, "version %s with DBA/2J's doubtful calls settled by the reads of the 2008 DBA/2J mouse of Wang et al. 2016 (steps 11, 13, 13c and 2zd)" % FROM),
            ("confident call", old + "; or, from version 5.20, a DBA/2J call set by the reads of the 2008 DBA/2J mouse (call_d_source = '2008 reads')"),
            ("2008 DBA/2J reads (steps 13c and 2zd)", "Two F224 females of the DBA/2J foundation stock of The Jackson Laboratory, born 2008 (Wang et al. 2016, Nature Communications 7:10464; SRA009489): 16 Illumina runs, "
             "about 51 times the genome, placed on GRCm38 with minimap2. At every place where DBA/2J's call was in doubt or came from the BXD strains, each read was compared with every sequence the database could mean "
             "there (the reference and DBA/2J's neighboring alleles, without and with the allele, and with each other allele listed at the place). Table dba2j_2008_allele has one row per allele scored (%d); columns "
             "dba2j_2008_reads, dba2j_2008_allele, dba2j_2008_with and dba2j_2008_without of variant and bxd_variant give the verdict and the reads for the leading allele of a row. Calls changed (call_d_source, "
             "call_before_fill): %d doubtful calls set to an allele the 2008 mouse is homozygous for, %d doubtful reference calls made sure, %d alleles of the BXD strains that had been kept apart moved into variant "
             "(in_callset = 0), %d sure calls of the callset withdrawn where the strains or the callset and the 2008 mouse carry another allele. A doubtful call that the 2008 reads do not bear out is left in doubt" % (
                 len(scored), len(set_allele), len(set_reference), len(written), len(withdrawn))),
            ("2008 DBA/2J reads settled on", datetime.datetime.now().strftime("%Y-%m-%d %H:%M"))])
        database.commit()
        check = database.execute("PRAGMA quick_check").fetchone()[0]
        assert check == "ok", "SQLite's quick check: " + check
        say(); say("%s: variant %s -> %s rows (%s moved in from bxd_variant, ids %s%s); bxd_variant %s -> %s rows; dba2j_2008_allele %s rows; quick check %s" % (
            assembly, format(before_variant, ","), format(after_variant, ","), format(len(written), ","), "%d to %d" % (written[0]["id"], written[-1]["id"]) if written else "none",
            "; %d more are rows this database does not hold" % missing if missing else "", format(before_bxd, ","), format(after_bxd, ","), format(database.execute("SELECT COUNT(*) FROM dba2j_2008_allele").fetchone()[0], ","), check))
        for key, n in sorted(tally.items()):
            if key[0] == assembly: say("  %-28s %-40s %9s" % (key[1], key[2] if len(key) > 2 else "", format(n, ",")))
        say("  %-6s %38s %38s %30s %30s" % ("kind", "DBA/2J differs from C57BL/6J, any call", "DBA/2J surely differs from C57BL/6J", "DBA/2J's call is sure", "confident for the four founders"))
        for kind in ("SNP", "indel"):
            say("  %-6s %38s %38s %30s %30s" % ((kind,) + tuple("%s -> %s" % (format(before[kind][i], ","), format(after[kind][i], ",")) for i in (0, 1, 3, 2))))
        if assembly == "mm10":
            grouped = collections.Counter((row[8], row[7], row[9], (row[21] or "").split(":")[0].split(" as row")[0]) for row in allele_rows)
            with open(COUNTS, "w", encoding="utf-8") as out:
                out.write("# Written by 2zd_settle_with_2008_reads.py: the alleles scored in the 2008 reads, by what database %s said of DBA/2J there, the verdict of the reads, and what the step did.\n" % FROM)
                out.write("asked_as\tkind\tverdict\tchange_made\talleles\n")
                for (asked, kind, verdict, change), n in sorted(grouped.items(), key=lambda item: (item[0][0], item[0][1], -item[1])): out.write("%s\t%s\t%s\t%s\t%d\n" % (asked, kind, verdict, change, n))
        database.close()
    say(); say("%.1f minutes" % ((time.time() - started) / 60))
    with open(RUN_RECORD, "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
