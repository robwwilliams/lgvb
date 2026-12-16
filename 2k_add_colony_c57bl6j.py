#
# 2k_add_colony_c57bl6j.py - Step 2k of the UM-HET3 & BXD Variant Browser: database version 5.5, with the base that the BXD project's
# own C57BL/6J carries at each C57BL/6J-private SNP
#
# Written by Claude (Opus 5.5) for Rob Williams, 12 December 2026, as a correction. The founder database never sequenced C57BL/6J: its
# B6 is the mm10 reference. So b6j_private = 1 (step 2i: no sequenced founder, C57BL/6NJ included, carries mm10's base) marks three
# kinds of site: mutations of the C57BL/6J lineage, bases private to the mouse sequenced for mm10, and errors of mm10. The colony's own
# C57BL/6J, sequenced with the BXD strains by Sasani et al. 2022 (ENA ERZ2440686; two libraries), tells the first from the other two.
#   - variant.bxd_colony_c57bl6j, for the b6j_private SNPs that have a record in that VCF (QTL/sub_epochs/input/deep_calls.tsv):
#       "mm10's base"  both libraries homozygous for mm10's base, at least 3 reads each: a C57BL/6J-lineage mutation the BXD's B
#                      parents carried
#       "other base"   both homozygous for the other base: mm10's base is private to the reference mouse, or an error of mm10
#       "unclear"      the libraries disagree, or a library is heterozygous or has fewer than 3 reads
#     NULL elsewhere: not a b6j_private SNP, or no record in the VCF (where every sample was called as mm10, or the site failed filters).
#   - Copies v5.4 to v5.5 (both assemblies; 5.4 then pruned, as Rob asked) and sets "database version" to 5.5.
#
# Inputs (not in git): data/local/founder_db/UMHET3_founder_variants_v5.4_{mm10,mm39}.sqlite
# Inputs (in git): QTL/sub_epochs/input/deep_calls.tsv, deep_samples.tsv, sites.tsv (QTL/sub_epochs/1_fetch_sites.py)
# Writes (not in git): data/local/founder_db/UMHET3_founder_variants_v5.5_{mm10,mm39}.sqlite
# Writes (in git): colony_c57bl6j_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 2k_add_colony_c57bl6j.py      (about a minute)
#
import collections, csv, datetime, platform, shutil, sqlite3, time

FROM = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.4_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.4_mm39.sqlite"}
TO = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.5_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.5_mm39.sqlite"}
DEEP_CALLS = "QTL/sub_epochs/input/deep_calls.tsv"
DEEP_SAMPLES = "QTL/sub_epochs/input/deep_samples.tsv"
RECORD = "colony_c57bl6j_run_info.txt"
MIN_READS = 3


def baseOf(value, ref, alt):                                                           # one library's homozygous base, or None
    gt, ad = (value.split(":") + ["."])[:2]
    alleles = gt.replace("|", "/").split("/")
    try: reads = sum(int(x) for x in ad.split(","))
    except ValueError: reads = 0
    if len(alleles) != 2 or "." in alleles or reads < MIN_READS or alleles[0] != alleles[1]: return None
    return ([ref] + alt.split(","))[int(alleles[0])]


def build():
    began = time.time()
    libraries = [r["sample_id"] for r in csv.DictReader(open(DEEP_SAMPLES, encoding="utf-8"), delimiter="\t") if r["strain"] == "C57BL/6J"]
    colony = {}                                                                        # dict: (chromosome, mm10 position, mm10 base) -> verdict
    with open(DEEP_CALLS, encoding="utf-8") as handle:
        for r in csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"):
            bases = [baseOf(r[x], r["ref"], r["alt"]) for x in libraries]
            verdict = "unclear" if None in bases or len(set(bases)) != 1 else ("mm10's base" if bases[0] == r["ref"] else "other base")
            colony[(r["chromosome"], int(r["position"]), r["ref"])] = verdict
    counts = collections.Counter()
    for assembly in ("mm10", "mm39"):
        with sqlite3.connect("file:%s?mode=ro" % FROM[assembly], uri=True) as source:
            assert dict(source.execute("SELECT item, value FROM source"))["database version"] == "5.4", FROM[assembly]
        shutil.copyfile(FROM[assembly], TO[assembly])
    mm10 = sqlite3.connect(TO["mm10"]); mm39 = sqlite3.connect(TO["mm39"])
    updates = []
    for variant_id, chromosome, position, ref, grcm39_differs in mm10.execute("SELECT id, chromosome, position, ref, grcm39_differs FROM variant WHERE b6j_private = 1 AND kind = 'SNP'"):
        verdict = colony.get((chromosome, position, ref))
        counts[(verdict or "no record", "GRCm39 differs" if grcm39_differs else "GRCm39 = mm10")] += 1
        if verdict: updates.append((verdict, variant_id))
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    for database, name in ((mm10, "v5.5_mm10"), (mm39, "v5.5_mm39")):
        database.execute("ALTER TABLE variant ADD COLUMN bxd_colony_c57bl6j TEXT")
        database.executemany("UPDATE variant SET bxd_colony_c57bl6j = ? WHERE id = ?", updates)     # the same row ids in both databases
        database.execute("UPDATE source SET value = '5.5' WHERE item = 'database version'")
        database.executemany("INSERT OR REPLACE INTO source VALUES (?, ?)", [
            ("database name", name),
            ("C57BL/6J-private variants", "variant.b6j_private = 1 where no sequenced founder (BALB/cByJ, C3H/HeJ, DBA/2J, C57BL/6NJ) carries mm10's base. C57BL/6J itself "
             "was not sequenced here (its allele is taken to be mm10's), so this marks C57BL/6J-lineage mutations, bases private to the mouse sequenced for mm10, and errors "
             "of mm10 alike; variant.bxd_colony_c57bl6j tells them apart where it is known (step 2i, corrected by step 2k)"),
            ("BXD colony C57BL/6J", "variant.bxd_colony_c57bl6j: the base the BXD project's C57BL/6J carries at b6j_private SNPs, from Sasani et al. 2022 (ENA ERZ2440686; "
             "two libraries, homozygous, 3 or more reads each): mm10's base, other base, or unclear (step 2k, %s)" % now),
            ("GRCm39 differs", "variant.grcm39_differs = 1 where GRCm39 carries other bases than mm10's (this reference allele); grcm39_base, on GRCm39's strand; grcm39_source, "
             "the GRCm39 component holding the site. Where bxd_colony_c57bl6j is known it says whose base GRCm39 has (steps 6, 6c, 2k)")])
        database.commit(); database.close()
    with open(RECORD, "w", encoding="utf-8") as record:
        record.write("Run record of 2k_add_colony_c57bl6j.py: database 5.5, the BXD colony's C57BL/6J at C57BL/6J-private SNPs\n")
        record.write("date: %s\npython: %s on %s\nminutes: %.1f\n" % (now, platform.python_version(), platform.platform(), (time.time() - began) / 60))
        record.write("colony C57BL/6J libraries: %s\nrecords in %s: %d\n\n" % (", ".join(libraries), DEEP_CALLS, len(colony)))
        record.write("%-14s %-16s %6s\n" % ("colony", "GRCm39", "SNPs"))
        for (verdict, grcm39), n in sorted(counts.items()): record.write("%-14s %-16s %6d\n" % (verdict, grcm39, n))
    print(open(RECORD, encoding="utf-8").read())


if __name__ == "__main__": build()
