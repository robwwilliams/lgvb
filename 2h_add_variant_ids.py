#
# 2h_add_variant_ids.py - Step 2h of the UM-HET3 & BXD Variant Browser: public identifiers for the variants (database version 5.2)
#
# Written by Claude (Opus 5.5) for Rob Williams, 9 December 2026. Rob: "we do not have the rs identifiers for SNPs. That is almost
# obligatory in a variant browser"; "Sure, please do that."
#   - Short variants: the rs numbers of the European Variation Archive (EVA), which has kept the rs numbers of non-human species since
#     dbSNP stopped taking them in 2017. Release 9, Mus musculus, GRCm38.p4 (= mm10), current rs IDs only.
#     A variant takes an rs number when EVA has the same chromosome, position, reference allele and other allele. Where the two files
#     write an indel with different padding, both are first cut to their shortest form (the bases the two alleles share at the end, then
#     at the start, are taken off, and the position moved to match). A record with two other alleles takes the rs numbers of both.
#     Where EVA knows the position but only with other alleles, no rs number is given; the run record counts these.
#   - Structural variants: the archive IDs (dbVar and DGVa, now EVA) that Ensembl release 102 lists for mouse. Each archived call (nssv,
#     essv) belongs to a variant region (nsv, esv); the region's ID is kept. Types used: deletion, insertion, mobile-element insertion
#     (as an insertion; imprecise insertions are left out), inversion. Duplications and copy-number calls are not matched.
#     A deletion or inversion matches an archived variant of the same type that overlaps it by at least half of the longer of the two
#     (reciprocal overlap 0.5). An insertion matches an archived insertion within 100 bp whose length, where the archive gives one, is
#     within 20% of ours. The archive does not say here which strain carried it, so a match names the same event, not the same founder.
#     Where several archived variants match, the one with the largest overlap (or the nearest insertion) is kept.
#   - Adds variant.rsid and structural_variant.archive_id (with an index on rsid), sets "database version" to 5.2, and writes the counts.
#
# Inputs (not in git): data/local/founder_db/UMHET3_founder_variants_v5.2_mm10.sqlite (a copy of v5.1_mm10 with step 2g's inversions);
#   data/local/eva_release_9/10090_GCA_000001635.6_current_ids.vcf.gz (1.1 GB, md5 965a70cd2dba682b8c8f72ba15948166, from
#   ftp.ebi.ac.uk/pub/databases/eva/rs_releases/release_9/by_species/mus_musculus/GRCm38.p4/);
#   data/local/ensembl_102/variation/mus_musculus_structural_variations.vcf.gz (28 MB, from ftp.ensembl.org/pub/release-102/variation/vcf/mus_musculus/)
# Writes: the two columns; variant_ids_run_info.txt (in git)
# Run from the top of the repository:   .venv/bin/python -I 2h_add_variant_ids.py      (about 15 minutes)
#
import bisect, collections, datetime, gzip, hashlib, os, platform, sqlite3, time

DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.2_mm10.sqlite"
EVA = "data/local/eva_release_9/10090_GCA_000001635.6_current_ids.vcf.gz"
EVA_MD5 = "965a70cd2dba682b8c8f72ba15948166"
ENSEMBL_SV = "data/local/ensembl_102/variation/mus_musculus_structural_variations.vcf.gz"
RECORD = "variant_ids_run_info.txt"
OVERLAP = 0.5                                                                          # reciprocal overlap for deletions and inversions
INSERTION_WINDOW, INSERTION_LENGTH = 100, 0.2                                          # bp; share of the length


def md5Of(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 24), b""): digest.update(block)
    return digest.hexdigest()


def shortest(position, ref, alt):                                                      # the allele pair cut to its shortest form: (position, ref, alt)
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]: ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]: ref, alt, position = ref[1:], alt[1:], position + 1
    return position, ref, alt


# ---- Short variants: rs numbers from EVA -------------------------------------------------------------------------------------------------
def ourVariants(database, chromosome):
    cut, written, at = collections.defaultdict(list), collections.defaultdict(list), collections.defaultdict(list)
    for variant_id, position, ref, alt in database.execute("SELECT id, position, ref, alt FROM variant WHERE chromosome = ?", (chromosome,)):
        at[position].append(variant_id)
        for one in alt.split(","):
            cut[shortest(position, ref, one)].append(variant_id)
            written[(position, ref, one)].append(variant_id)
    return cut, written, at


def matchRsNumbers(database, counts):
    found = collections.defaultdict(set)                                                # variant id: rs numbers
    as_written = set()                                                                   # variant ids matched without cutting the alleles
    position_known = set()                                                               # variant ids whose position EVA knows, matched or not
    done, chromosome = set(), None
    cut = written = at = {}
    with gzip.open(EVA, "rt") as handle:
        for line in handle:
            if line[0] == "#": continue
            c, position, rs, ref, alts = line.split("\t", 5)[:5]
            if c != chromosome:
                if c in done: raise SystemExit("STOPPED: the EVA file is not grouped by chromosome (%s comes again)" % c)
                if chromosome is not None: done.add(chromosome)
                chromosome = c; cut, written, at = ourVariants(database, c)
            counts["EVA records read"] += 1
            position = int(position)
            if position in at: position_known.update(at[position])
            for alt in alts.split(","):
                for variant_id in cut.get(shortest(position, ref, alt), ()): found[variant_id].add(rs)
                for variant_id in written.get((position, ref, alt), ()): as_written.add(variant_id)
    counts["EVA chromosomes read"] = len(done) + 1
    return found, as_written, position_known


# ---- Structural variants: archive IDs listed by Ensembl ------------------------------------------------------------------------------------
def archivedVariants():                                                                  # {(chromosome, type): sorted [(start, end, length or None, id)]}
    archived, kinds = collections.defaultdict(list), collections.Counter()
    with gzip.open(ENSEMBL_SV, "rt") as handle:
        for line in handle:
            if line[0] == "#": continue
            c, position, ident, ref, alt, _, _, info = line.rstrip("\n").split("\t")[:8]
            fields = dict(item.split("=", 1) if "=" in item else (item, "") for item in info.split(";"))
            kinds[fields.get("SVTYPE", alt.strip("<>"))] += 1
            kind = {"deletion": "DEL", "insertion": "INS", "mobile_element_insertion": "INS", "inversion": "INV"}.get(fields.get("SVTYPE", ""))
            if kind is None: continue
            if kind == "INS" and "IMPRECISE" in fields: kinds["insertion or mobile-element insertion, imprecise (not used)"] += 1; continue
            ident = fields.get("Parent", ident)                                         # the region (nsv, esv), as dbVar and Ensembl show it, rather than the single call (nssv, essv)
            start = int(position) + 1                                                   # VCF places a structural variant after the base at POS
            end = int(fields.get("END", position))
            length = abs(int(fields["SVLEN"])) if fields.get("SVLEN", "").lstrip("-").isdigit() else None
            archived[(c, kind)].append((start, end, length, ident))
    for key in archived: archived[key].sort()
    return archived, kinds


def matchArchiveIds(database, counts):
    archived, kinds = archivedVariants()
    for kind, n in sorted(kinds.items()): counts["Ensembl 102 structural variants of type %s" % (kind or "(none given)")] = n
    starts = {key: [x[0] for x in rows] for key, rows in archived.items()}
    longest = {key: max([x[1] - x[0] + 1 for x in rows] or [0]) for key, rows in archived.items()}
    found = {}
    for sv_id, c, start, end, kind, length in database.execute("SELECT id, chromosome, start, end, kind, length FROM structural_variant").fetchall():
        rows, first = archived.get((c, kind), []), starts.get((c, kind), [])
        best = None
        if kind == "INS":
            for a_start, a_end, a_length, ident in rows[bisect.bisect_left(first, start - INSERTION_WINDOW):bisect.bisect_right(first, start + INSERTION_WINDOW)]:
                if a_length is not None and abs(a_length - length) > INSERTION_LENGTH * length: continue
                distance = abs(a_start - start)
                if best is None or distance < best[0]: best = (distance, ident)
        else:
            for a_start, a_end, a_length, ident in rows[bisect.bisect_left(first, start - longest[(c, kind)]):bisect.bisect_right(first, end)]:
                shared = min(end, a_end) - max(start, a_start) + 1
                if shared <= 0 or shared < OVERLAP * max(end - start + 1, a_end - a_start + 1): continue
                if best is None or shared > -best[0]: best = (-shared, ident)
        if best: found[sv_id] = best[1]
        counts["structural variants %s: %s" % (kind, "archive ID found" if best else "no archived match")] += 1
    return found


def build():
    began = time.time()
    assert os.path.exists(DATABASE), DATABASE
    if md5Of(EVA) != EVA_MD5: raise SystemExit("STOPPED: %s does not have EVA's md5 %s" % (EVA, EVA_MD5))
    database = sqlite3.connect(DATABASE)
    counts = collections.Counter()
    found, as_written, position_known = matchRsNumbers(database, counts)
    archive = matchArchiveIds(database, counts)

    columns = {row[1] for row in database.execute("PRAGMA table_info(variant)")}
    if "rsid" not in columns: database.execute("ALTER TABLE variant ADD COLUMN rsid TEXT")
    database.execute("UPDATE variant SET rsid = NULL")
    database.executemany("UPDATE variant SET rsid = ? WHERE id = ?", ((",".join(sorted(rs, key=lambda x: int(x[2:]))), variant_id) for variant_id, rs in found.items()))
    database.execute("DROP INDEX IF EXISTS variant_by_rsid"); database.execute("CREATE INDEX variant_by_rsid ON variant (rsid)")
    columns = {row[1] for row in database.execute("PRAGMA table_info(structural_variant)")}
    if "archive_id" not in columns: database.execute("ALTER TABLE structural_variant ADD COLUMN archive_id TEXT")
    database.execute("UPDATE structural_variant SET archive_id = NULL")
    database.executemany("UPDATE structural_variant SET archive_id = ? WHERE id = ?", ((ident, sv_id) for sv_id, ident in archive.items()))
    for item in ("rs numbers from", "structural variant archive IDs from", "variant IDs added", "database version"): database.execute("DELETE FROM source WHERE item = ?", (item,))
    database.executemany("INSERT INTO source VALUES (?, ?)", [
        ("rs numbers from", "European Variation Archive, release 9, Mus musculus GRCm38.p4, current rs IDs (10090_GCA_000001635.6_current_ids.vcf.gz); same position and alleles"),
        ("structural variant archive IDs from", "Ensembl release 102, mus_musculus_structural_variations.vcf.gz (dbVar and DGVa); same type, reciprocal overlap 0.5, insertions within 100 bp and 20% of length"),
        ("variant IDs added", datetime.datetime.now().strftime("%Y-%m-%d %H:%M")), ("database version", "5.2")])
    database.commit()

    lines = []
    for kind, total, with_rs in database.execute("SELECT kind, COUNT(*), SUM(rsid IS NOT NULL) FROM variant GROUP BY kind").fetchall():
        ids = [row[0] for row in database.execute("SELECT id FROM variant WHERE kind = ?", (kind,))]
        written_n = sum(1 for i in ids if i in as_written and i in found)
        other = sum(1 for i in ids if i in position_known and i not in found)
        confident_total, confident_rs = database.execute("SELECT COUNT(*), SUM(rsid IS NOT NULL) FROM variant WHERE kind = ? AND confident = 1", (kind,)).fetchone()
        lines.append("%-6s %9d variants; with an rs number %9d (%.1f%%; %d as written, %d after cutting to the shortest form); "
                     "EVA knows the position only with other alleles %d; confident calls with an rs number %d of %d (%.1f%%)" %
                     (kind, total, with_rs, 100 * with_rs / total, written_n, with_rs - written_n, other, confident_rs, confident_total, 100 * confident_rs / confident_total))
    several = sum(1 for rs in found.values() if len(rs) > 1)
    with open(RECORD, "w") as out:
        out.write("Run record of 2h_add_variant_ids.py (%s)\n" % datetime.datetime.now().strftime("%Y-%m-%d %H:%M"))
        out.write("python: %s on %s\nminutes: %.1f\ndatabase: %s\n" % (platform.python_version(), platform.platform(), (time.time() - began) / 60, DATABASE))
        out.write("EVA file: %s (md5 %s, checked)\nEnsembl file: %s (md5 %s)\n\n" % (EVA, EVA_MD5, ENSEMBL_SV, md5Of(ENSEMBL_SV)))
        out.write("Short variants\n" + "\n".join(lines) + "\nvariants with more than one rs number: %d\n\n" % several)
        out.write("Structural variants (match: same type; deletions and inversions by reciprocal overlap %.1f; insertions within %d bp and %d%% of length)\n" % (OVERLAP, INSERTION_WINDOW, 100 * INSERTION_LENGTH))
        for key in sorted(counts): out.write("%-70s %d\n" % (key, counts[key]))
    print(open(RECORD).read())


if __name__ == "__main__": build()
