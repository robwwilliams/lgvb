#
# 6b_check_grcm39_lift.py - Step 6b of the UM-HET3 & BXD Variant Browser: two outside checks of the database on GRCm39
#
# Written by Claude (Fable 5.2) for Rob Williams, 9 December 2026. Step 6 moved every position from mm10 to GRCm39 with UCSC's
# chain files. This step asks two services that hold GRCm39 itself whether the result is right. Anyone can run it again.
#   1. UCSC's GRCm39 sequence, in seven windows of 20 kb: the reference allele of every short variant in a window must equal
#      the sequence there. Three windows lie in proximal Chr 14, where GRCm39 holds 16.4 Mb of mm10 on the opposite strand, so
#      this tests the alleles that step 6 wrote on that strand.
#   2. Ensembl's current gene set on GRCm39: 800 genes drawn at random (seed 20261209) and 200 of the genes whose strand step 6
#      turned. For the same gene ID, chromosome and strand must agree and the positions must overlap. Starts and ends can differ
#      where Ensembl has revised a gene model since release 102.
# It sends only chromosome windows and Ensembl gene IDs. It needs the internet and both databases.
#
# Inputs (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.2_mm39.sqlite and ..._v5.2_mm10.sqlite
# Asks:                 api.genome.ucsc.edu (getData/sequence, 7 requests) and rest.ensembl.org (lookup/id, 1 request)
# Writes (in git):      grcm39_lift_checks_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 6b_check_grcm39_lift.py     (15 seconds)
#

import collections, datetime, json, pathlib, random, sqlite3, time, urllib.request

RUN_RECORD = "grcm39_lift_checks_run_info.txt"
lines = ["Run record of 6b_check_grcm39_lift.py: outside checks of the database on GRCm39", "date: " + datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), ""]
def say(text): print(text); lines.append(text)
new = sqlite3.connect(pathlib.Path("data/local/founder_db/UMHET3_founder_variants_v5.2_mm39.sqlite").resolve().as_uri() + "?mode=ro", uri=True)
new.execute("ATTACH DATABASE ? AS mm10", (pathlib.Path("data/local/founder_db/UMHET3_founder_variants_v5.2_mm10.sqlite").resolve().as_uri() + "?mode=ro",))
def fetch(url, data=None, headers={}):
    request = urllib.request.Request(url, data=data, headers=dict({"User-Agent": "python-urllib"}, **headers))
    with urllib.request.urlopen(request, timeout=120) as reply: return json.loads(reply.read().decode("utf-8"))

say("1. Reference alleles against UCSC's GRCm39 sequence, in windows of 20 kb")
windows = [("14", 6000000), ("14", 12000000), ("14", 17500000), ("9", 124300000), ("8", 20300000), ("1", 5180000), ("4", 148550000)]
for chromosome, start in windows:
    end = start + 20000
    dna = fetch("https://api.genome.ucsc.edu/getData/sequence?genome=mm39;chrom=chr%s;start=%d;end=%d" % (chromosome, start, end))["dna"].upper()
    tally = collections.Counter()
    for vid, position, ref, kind in new.execute("SELECT id, position, ref, kind FROM variant WHERE chromosome = ? AND position > ? AND position + LENGTH(ref) - 1 <= ?", (chromosome, start, end)):
        old_ref = new.execute("SELECT ref FROM mm10.variant WHERE id = ?", (vid,)).fetchone()[0]
        strand = "same strand" if old_ref == ref else "opposite strand"
        tally[(kind, strand, "equal" if dna[position - start - 1:position - start - 1 + len(ref)] == ref.upper() else "DIFFER")] += 1
    say("   chr%s:%d-%d  %s" % (chromosome, start, end, ";  ".join("%s, %s, %s: %d" % (key + (n,)) for key, n in sorted(tally.items())) or "no variants here"))
    time.sleep(1)

say("2. Gene positions against Ensembl's current GRCm39 gene set (the same gene ID)")
random.seed(20261209)
genes = new.execute("SELECT g.gene_id, g.symbol, g.chromosome, g.start, g.end, g.strand, o.strand FROM gene g JOIN mm10.gene o ON o.gene_id = g.gene_id").fetchall()
turned = [g for g in genes if g[5] != g[6]]
sample = random.sample([g for g in genes if g[5] == g[6]], 800) + random.sample(turned, min(200, len(turned)))
found = fetch("https://rest.ensembl.org/lookup/id", data=json.dumps({"ids": [g[0] for g in sample]}).encode("utf-8"), headers={"Content-Type": "application/json", "Accept": "application/json"})
tally = collections.Counter(); examples = []
for gene_id, symbol, chromosome, start, end, strand, old_strand in sample:
    group = "strand turned" if strand != old_strand else "same strand"
    there = found.get(gene_id)
    if not there: tally[(group, "gene ID no longer in Ensembl")] += 1; continue
    if there.get("assembly_name") != "GRCm39": tally[(group, "other assembly " + str(there.get("assembly_name")))] += 1; continue
    their_strand = "+" if there["strand"] == 1 else "-"
    if str(there["seq_region_name"]) != chromosome: tally[(group, "another chromosome")] += 1; examples.append((symbol, chromosome, start, end, there["seq_region_name"], there["start"], there["end"])); continue
    if their_strand != strand: tally[(group, "STRAND DIFFERS")] += 1; examples.append((symbol, strand, their_strand)); continue
    if (there["start"], there["end"]) == (start, end): tally[(group, "start and end equal")] += 1
    elif abs(there["start"] - start) <= 1000 and abs(there["end"] - end) <= 1000: tally[(group, "within 1 kb at both ends")] += 1
    elif there["start"] <= end and there["end"] >= start: tally[(group, "overlap; an end differs by more than 1 kb (gene model revised?)")] += 1
    else: tally[(group, "NO OVERLAP")] += 1; examples.append((symbol, chromosome, start, end, there["start"], there["end"]))
for key, n in sorted(tally.items()): say("   %-16s %-66s %5d" % (key[0], key[1], n))
say("   the odd ones: " + (str(examples[:8]) if examples else "none"))
with open(RUN_RECORD, "w", encoding="utf-8") as record: record.write("\n".join(lines) + "\n")
