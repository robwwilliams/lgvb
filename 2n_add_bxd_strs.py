#
# 2n_add_bxd_strs.py - Step 2n of the Locus & Genome Variant Browser (LGVB): database version 5.11, with the short tandem repeat (STR)
# genotypes of the BXD family from Maksimov et al. 2023 (Genome Research 33:689), and a link from each founder indel to the BXD STR it changes
#
# Written by Claude (Opus 5.5) for Rob Williams, 13 December 2026. Rob, of his paper's data: "Is there an STR database with the Maksimov
# paper?", then "Yes, add it", and "Do not ask question for which you are quite sure of the answer."
#   - The data (EVA study PRJEB61080, files of 4 April 2023, mm10):
#       BXD_variants_MM_strs_highQ_calls_reformat.vcf.gz: GangSTR 2.4 calls, filtered by dumpSTR (call depth 20 to 1,000, call quality 0.9 or
#         more, bad confidence intervals removed, at least 2 supporting reads), for C57BL/6J, DBA/2J and 152 BXD samples, at 1,176,016 repeats of
#         mm10 (STRs of 2-6 bp units and VNTRs of 7 bp or more; no homopolymers)
#       BXD_variants_MM_strs_highQ_calls_reformat.accessioned.vcf.gz: the 111,082 of them that vary, with their EVA submitted-SNP IDs (ss)
#   - Kept: each repeat of the accessioned list. A sample's call counts only if its call-level FILTER is PASS. The paper counted homozygous
#     calls only, since the BXD strains are inbred and heterozygous calls are enriched for genotyping errors; both kinds are kept here, written
#     "12" (homozygous) or "12/14", and the summaries use the homozygous calls alone.
#   - CORRECTED BY STEP 2q (19 December 2026, database 5.14): the unit length inferred in the next point is a multiple of the true unit at
#     9,757 of the 76,867 repeats (all alleles there differ by two or more units), with the motif and end to match. The copy numbers are
#     right. Step 2q takes the unit from the calls, (difference in allele length) / (difference in REPCN), and must follow this step.
#   - The file's INFO column is empty, so each repeat's unit length is the greatest common divisor of the length differences between its
#     alleles, its unit the first bases after VCF's anchor base in its longest allele (the reference allele is often the anchor base alone),
#     and its end the start plus the longer of the reference allele (less its anchor) and C57BL/6J's copies times the unit length.
#     reference_copies is C57BL/6J's homozygous copy number (C57BL/6J is the reference), or NULL where it is not called.
#   - Summaries per repeat: the copy number of C57BL/6J and of DBA/2J, how many samples are called, how many different homozygous copy numbers
#     occur, and how many BXD strains carry a BXD-specific allele: a homozygous length that neither founder (C57BL/6J, DBA/2J) carries. Rob,
#     13 December 2026: "Founder is a term we restrict mainly to the core inbred strains"; alleles seen only in BXD strains are BXD-specific.
#     That count is not the paper's measure of new mutations, which compared each strain with the founder whose haplotype it inherits there;
#     it is a simpler flag, without haplotypes.
#   - Strain names: the sample IDs are cleaned (BXD073_RwwJ_0438 gives BXD73; BBXD24_TyJ_Cep290_J_0348 gives BXD24-Cep290; BXD29_Tlr4_J_0345
#     gives BXD29-Tlr4). The sample labeled BXD77 is BXD75 by genotype, and the one labeled BXD68 is BXD34 (note of 10 December 2026); they
#     keep their labels here, with that warning in the table bxd_str_sample.
#   - Writes the tables bxd_str (one row per repeat) and bxd_str_sample (one row per sample, in the order of bxd_str.calls), and the column
#     variant.bxd_str_id (the BXD repeat that a founder indel lies in), into a copy of v5.9 named v5.11 (5.10, with the column named neither_parent, is superseded) (both assemblies; positions are mm10's,
#     also in the GRCm39 copy, whose bxd_str table is for lookup by ID).
#
# Inputs (not in git): data/local/maksimov_2023/BXD_variants_MM_strs_highQ_calls_reformat{,.accessioned}.vcf.gz;
#                      data/local/founder_db/UMHET3_founder_variants_v5.9_{mm10,mm39}.sqlite
# Writes (not in git): data/local/founder_db/UMHET3_founder_variants_v5.11_{mm10,mm39}.sqlite
#                      data/local/share/BXD_STRs_Maksimov2023_13Dec2026_v2.zip: the same repeats on their own, for the BXD pangenome and for
#                      Andrea: a small SQLite (bxd_str, bxd_str_sample, source), one tab-separated table with a column per sample, and a README
# Writes (in git):     bxd_strs_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 2n_add_bxd_strs.py      (15 to 30 minutes: one pass over 4.2 GB)
#
import collections, datetime, gzip, hashlib, math, os, platform, re, shutil, sqlite3, subprocess, time, zipfile

FOLDER = "data/local/maksimov_2023/"
CALLS = FOLDER + "BXD_variants_MM_strs_highQ_calls_reformat.vcf.gz"
SITES = FOLDER + "BXD_variants_MM_strs_highQ_calls_reformat.accessioned.vcf.gz"
FROM = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.9_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.9_mm39.sqlite"}
TO = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.11_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.11_mm39.sqlite"}
RECORD = "bxd_strs_run_info.txt"
STANDALONE = "BXD_STRs_Maksimov2023_13Dec2026_v2"                                    # Rob: "Andrea will want them ... perhaps as a small SQLite or just a file"
SHARE = "data/local/share/"
IDENTITY = {"BXD77": "genotypes match BXD75 (note of 10 December 2026)", "BXD68": "genotypes match BXD34 (note of 10 December 2026)"}


def strainOf(sample):                                                                  # a sample ID of the file -> a strain name
    if sample.startswith("C67BL_6J") or sample.startswith("C57BL_6J"): return "C57BL/6J"
    if sample.startswith("DBA_2J"): return "DBA/2J"
    match = re.match(r"B?BXD0*(\d+[a-z]?)", sample)
    name = "BXD" + match.group(1)
    if "Cep290" in sample: name += "-Cep290"
    if "Tlr4" in sample: name += "-Tlr4"
    return name


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""): h.update(block)
    return h.hexdigest()


# ---- Step 1: the repeats that vary, with their EVA IDs
started, clock = datetime.datetime.now(), time.time()
ss_of = {}
with gzip.open(SITES, "rt") as f:
    for line in f:
        if line[0] == "#": continue
        chrom, pos, ss = line.split("\t", 3)[:3]
        ss_of[(chrom[3:], int(pos))] = ss

# ---- Step 2: one pass over the calls (gzip in its own process, for speed)
rows, counts = [], collections.Counter()
reader = subprocess.Popen(["gzip", "-dc", CALLS], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
samples = strains = None
for line in reader.stdout:
    if line[0] == "#":
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]; strains = [strainOf(s) for s in samples]
        continue
    counts["repeats in the file"] += 1
    head = line.split("\t", 9)
    chrom, pos = head[0][3:], int(head[1])
    ss = ss_of.get((chrom, pos))
    if ss is None: continue
    fields = line.rstrip("\n").split("\t")
    info = dict(item.split("=", 1) for item in fields[7].split(";") if "=" in item)
    keys = fields[8].split(":"); at_cn, at_filter = keys.index("REPCN"), keys.index("FILTER")
    calls, homozygous = [], []
    for value in fields[9:]:
        parts = value.split(":")
        if len(parts) <= at_filter or parts[at_filter] != "PASS" or parts[at_cn] in (".", ".,."): calls.append("."); continue
        a, b = parts[at_cn].split(",")
        calls.append(a if a == b else a + "/" + b); homozygous.append(int(a) if a == b else None)
    b6, d2 = calls[0], calls[1]
    lengths = {c for c in homozygous if c is not None}
    both = b6 != "." and "/" not in b6 and d2 != "." and "/" not in d2                    # both founders called, homozygous
    neither = sum(1 for c in homozygous[2:] if c is not None and c not in (int(b6), int(d2))) if both else None
    ref, alts = fields[3].upper(), [x.upper() for x in fields[4].split(",") if x not in (".", "*")]
    period = 0                                                                         # the file's INFO is empty: the unit from the alleles,
    for alt in alts: period = math.gcd(period, abs(len(alt) - len(ref)))               #   the greatest common divisor of their length differences
    period = period or 1
    longest = max([ref] + alts, key=len)                                               # the reference allele is often the anchor base alone:
    motif = longest[1:1 + period]                                                      #   the unit from the longest allele, after the anchor
    b6_copies = int(calls[0]) if calls[0] != "." and "/" not in calls[0] else None     # C57BL/6J is the reference: its copies give the tract
    span = max(len(ref) - 1, period * (b6_copies or 0))
    rows.append((chrom, pos, pos + span, motif, period, b6_copies, ss,
                 None if b6 in (".",) or "/" in b6 else int(b6), None if d2 in (".",) or "/" in d2 else int(d2),
                 sum(1 for c in calls if c != "."), len(lengths), neither, ",".join(calls)))
    counts["varying repeats kept"] += 1
    if counts["varying repeats kept"] % 20000 == 0: print(counts["varying repeats kept"], round(time.time() - clock), "s", flush=True)
reader.wait()
assert reader.returncode == 0, "gzip failed"
counts["varying repeats in the EVA list but not in the calls"] = len(ss_of) - counts["varying repeats kept"]

# ---- Step 3: the database, version 5.11
for assembly in ("mm10", "mm39"):
    shutil.copyfile(FROM[assembly], TO[assembly])
    database = sqlite3.connect(TO[assembly])
    assert dict(database.execute("SELECT item, value FROM source"))["database version"] == "5.9", FROM[assembly]
    database.execute("CREATE TABLE bxd_str (id INTEGER PRIMARY KEY, chromosome TEXT, start INTEGER, end INTEGER, motif TEXT, period INTEGER, "
                     "reference_copies REAL, eva_ss TEXT, c57bl6j_copies INTEGER, dba2j_copies INTEGER, called INTEGER, lengths INTEGER, "
                     "bxd_specific INTEGER, calls TEXT)")
    database.executemany("INSERT INTO bxd_str (chromosome, start, end, motif, period, reference_copies, eva_ss, c57bl6j_copies, dba2j_copies, called, "
                         "lengths, bxd_specific, calls) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
    database.execute("CREATE INDEX bxd_str_place ON bxd_str (chromosome, start)")
    database.execute("CREATE TABLE bxd_str_sample (position INTEGER PRIMARY KEY, sample TEXT, strain TEXT, note TEXT)")
    database.executemany("INSERT INTO bxd_str_sample VALUES (?,?,?,?)", [(i, s, n, IDENTITY.get(n, "")) for i, (s, n) in enumerate(zip(samples, strains))])
    if assembly == "mm10":                                                              # the founder indels that lie in a BXD repeat (same mm10 positions)
        database.execute("ALTER TABLE variant ADD COLUMN bxd_str_id INTEGER")
        linked = 0
        for chrom in sorted({r[0] for r in rows}):
            spans = database.execute("SELECT id, start, end FROM bxd_str WHERE chromosome = ? ORDER BY start", (chrom,)).fetchall()
            updates = []
            for variant, position in database.execute("SELECT id, position FROM variant WHERE chromosome = ? AND kind = 'indel'", (chrom,)):
                lo, hi = 0, len(spans)                                                  # the last repeat starting at or before the indel's first base
                while lo < hi:
                    mid = (lo + hi) // 2
                    if spans[mid][1] <= position + 1: lo = mid + 1
                    else: hi = mid
                if lo and spans[lo - 1][2] >= position: updates.append((spans[lo - 1][0], variant))
            database.executemany("UPDATE variant SET bxd_str_id = ? WHERE id = ?", updates); linked += len(updates)
        counts["founder indels (mm10) inside a varying BXD repeat"] = linked
    database.execute("UPDATE source SET value = '5.11' WHERE item = 'database version'")
    database.execute("UPDATE source SET value = ? WHERE item = 'database name'", ("v5.11_" + assembly,))
    database.execute("INSERT OR REPLACE INTO source (item, value) VALUES (?, ?)", ("BXD STRs (step 2n)",
                     "Maksimov et al. 2023, Genome Research 33:689 (CC BY 4.0); EVA PRJEB61080, GangSTR calls of C57BL/6J, DBA/2J and 152 BXD samples at "
                     "the repeats that vary; tables bxd_str and bxd_str_sample; mm10 positions in both assemblies; built %s" % started.strftime("%d %B %Y")))
    database.commit(); database.close()

# ---- Step 4: the same repeats on their own (Rob: "They belong in our pangenome graph of the BXDs and Andrea will want them")
folder = os.path.join(SHARE, STANDALONE); os.makedirs(folder, exist_ok=True)
small = os.path.join(folder, STANDALONE + ".sqlite")
if os.path.exists(small): os.remove(small)
database = sqlite3.connect(small)
database.execute("CREATE TABLE source (item TEXT PRIMARY KEY, value TEXT)")
facts = [("title", "STR genotypes of the BXD family at the repeats that vary (Maksimov et al. 2023)"), ("version", "2, " + started.strftime("%d %B %Y") + "; v2 renames neither_parent to bxd_specific (Rob: founders are the core inbred strains)"),
         ("paper", "Maksimov MO, Wu C, Ashbrook DG, ... Williams RW, Palmer AA, Gymrek M (2023) Genome Research 33:689-702, doi:10.1101/gr.277576.122 (CC BY 4.0)"),
         ("data", "EVA PRJEB61080: BXD_variants_MM_strs_highQ_calls_reformat.vcf.gz (sha256 " + sha256(CALLS) + ") and its .accessioned.vcf.gz"),
         ("assembly", "mm10 (GRCm38)"), ("caller", "GangSTR 2.4, filtered by dumpSTR (call depth 20 to 1,000, call quality 0.9 or more, at least 2 supporting reads)"),
         ("calls", "per sample, in the order of bxd_str_sample: copy number (12), or two (12/14) when heterozygous, or . when not called or filtered"),
         ("unit", "the greatest common divisor of the alleles' length differences; the motif is read after VCF's anchor base in the longest allele"),
         ("warning", "the sample labeled BXD77 is BXD75 by genotype, and the one labeled BXD68 is BXD34 (note of 10 December 2026)"),
         ("built by", "2n_add_bxd_strs.py, Claude (Opus 5.5) for Rob Williams")]
database.executemany("INSERT INTO source VALUES (?,?)", facts)
database.execute("CREATE TABLE bxd_str (id INTEGER PRIMARY KEY, chromosome TEXT, start INTEGER, end INTEGER, motif TEXT, period INTEGER, "
                 "reference_copies REAL, eva_ss TEXT, c57bl6j_copies INTEGER, dba2j_copies INTEGER, called INTEGER, lengths INTEGER, bxd_specific INTEGER, calls TEXT)")
database.executemany("INSERT INTO bxd_str (chromosome, start, end, motif, period, reference_copies, eva_ss, c57bl6j_copies, dba2j_copies, called, lengths, "
                     "bxd_specific, calls) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)", rows)
database.execute("CREATE INDEX bxd_str_place ON bxd_str (chromosome, start)")
database.execute("CREATE TABLE bxd_str_sample (position INTEGER PRIMARY KEY, sample TEXT, strain TEXT, note TEXT)")
database.executemany("INSERT INTO bxd_str_sample VALUES (?,?,?,?)", [(i, x, n, IDENTITY.get(n, "")) for i, (x, n) in enumerate(zip(samples, strains))])
database.commit(); database.execute("VACUUM"); database.close()
table = os.path.join(folder, STANDALONE + ".tsv")
with open(table, "w") as out:
    for key, value in facts: out.write("#%s\t%s\n" % (key.replace(" ", "_").capitalize(), value))
    out.write("#Columns\tchromosome, start, end (mm10), motif, period (bp), reference copies, EVA ss ID, the founders' (C57BL/6J, DBA/2J) copies, samples called, "
              "different homozygous lengths, BXD strains with a BXD-specific allele (a homozygous length neither founder carries), then one column per sample (its strain name)\n")
    out.write("\t".join(["chromosome", "start", "end", "motif", "period", "reference_copies", "eva_ss", "c57bl6j_copies", "dba2j_copies", "called", "lengths", "bxd_specific"] + strains) + "\n")
    for r in rows: out.write("\t".join("" if v is None else str(v) for v in r[:12]) + "\t" + r[12].replace(",", "\t") + "\n")
open(os.path.join(folder, "README.txt"), "w").write(
    "BXD STRs of Maksimov et al. 2023, version 2 (" + started.strftime("%d %B %Y") + ")\n\n"
    "The short tandem repeats (STRs, units of 2 to 6 bp) and VNTRs (7 bp or more) that vary among C57BL/6J, DBA/2J and 152 BXD samples, with each sample's\n"
    "copy number: %d repeats. They are BXD-specific variation, for the BXD pangenome graph and other uses.\n\n" % len(rows) +
    STANDALONE + ".sqlite: table bxd_str (one row per repeat; calls in the order of bxd_str_sample), bxd_str_sample, and source.\n" +
    STANDALONE + ".tsv: the same, one row per repeat and one column per sample, with #Key lines of metadata at the top.\n\n"
    "Positions are mm10. A call is a copy number, two copy numbers when heterozygous, or . when missing. bxd_specific counts BXD strains with a\n"
    "BXD-specific allele, a homozygous length that neither founder (C57BL/6J, DBA/2J) carries: candidate new mutations, a simpler flag than the\n"
    "paper's haplotype-aware count.\n"
    "Warning: the sample labeled BXD77 is BXD75 by genotype, and the one labeled BXD68 is BXD34.\n\n"
    "Source: Maksimov et al. 2023, Genome Research 33:689 (CC BY 4.0); EVA PRJEB61080. Built by 2n_add_bxd_strs.py.\n")
archive = os.path.join(SHARE, STANDALONE + ".zip")
with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as z:
    for name in (STANDALONE + ".sqlite", STANDALONE + ".tsv", "README.txt"): z.write(os.path.join(folder, name), STANDALONE + "/" + name)
shutil.rmtree(folder)
counts["standalone package (bytes)"] = os.path.getsize(archive)

# ---- Step 5: the run record
by_period = collections.Counter(min(r[4], 7) for r in rows)
lines = ["Step 2n of the LGVB: BXD STR genotypes (Maksimov et al. 2023), database 5.11. " + started.strftime("%d %B %Y %H:%M") + ", Python " + platform.python_version(),
         "calls: " + CALLS + "  sha256 " + sha256(CALLS), "sites: " + SITES + "  sha256 " + sha256(SITES), "samples: %d (C57BL/6J, DBA/2J and %d BXD)" % (len(samples), len(samples) - 2), ""]
lines += ["%-70s %10d" % (name, n) for name, n in sorted(counts.items())]
lines += ["", "varying repeats by unit length (7 = 7 bp or more):"] + ["  %d bp  %9d" % (k, n) for k, n in sorted(by_period.items())]
lines += ["", "repeats where C57BL/6J and DBA/2J differ (both called, homozygous): %d" % sum(1 for r in rows if r[7] is not None and r[8] is not None and r[7] != r[8]),
          "repeats with a BXD-specific allele (a homozygous BXD length that neither founder carries): %d" % sum(1 for r in rows if r[11])]
lines += ["", "sample labels kept as given, with a warning:"] + ["  %s: %s" % (k, v) for k, v in IDENTITY.items()]
lines += ["", "seconds: %d" % round(time.time() - clock)]
open(RECORD, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
