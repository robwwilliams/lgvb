#
# 2za_canonical_transcripts.py - One transcript for each gene, to number its exons and introns
#
# Written by Claude (Fable 5.2) for Rob Williams, 30 December 2026. Python's standard library only.
#
# Why. Rob Williams, looking for the 5.4 kb insertion in Glb1: "I do find it but I do not know is which intron number (can we also
# add some kind of cannonical exon and intron numbering scheme?)". Until now only a variant inside an exon had a number, and a variant
# in an intron had none (a structural variant said "intron 1 of 15" at the far right, under Seq Specs).
#
# The scheme. Each gene gets one canonical transcript, chosen from Ensembl release 102 (GRCm38, mm10) by the order the database
# already uses to choose the transcript of a variant inside an exon (step 2, readGeneModels and consequences):
#     1. a transcript of the Consensus CDS set (tag CCDS),
#     2. then one of GENCODE's basic set,
#     3. then a protein-coding one,
#     4. then the longest coding sequence,
#     5. then the longest transcript,
#     6. then the lowest Ensembl ID.
# Exons and introns are numbered along the transcript, from its 5' end: intron 1 lies between exons 1 and 2. A variant in an intron
# of the canonical transcript is "intron 1 of 15"; a variant in an exon keeps the transcript and exon number the database gave it, and
# gains the transcript's number of exons: "exon 7 of 10".
#
# Limits. Release 102 has no "Ensembl canonical" tag for mouse, so this is our rule, not Ensembl's label. A variant that lies in an
# intron of the gene but outside the canonical transcript (in a longer alternative transcript) gets no number.
#
# Input:   data/local/ensembl_102/Mus_musculus.GRCm38.102.gtf.gz
# Output:  UMHET3/variant_browser/canonical_transcripts.tsv.gz, read by browser_rows.py; two kinds of line:
#              G  chromosome  symbol  strand  transcript number  start  end  exon starts  exon ends     (exons in order along the chromosome)
#              N  transcript number  number of exons                                                     (every transcript)
#          and canonical_transcripts_run_info.txt
# Run:     .venv/bin/python -I UMHET3/variant_browser/2za_canonical_transcripts.py
#

import gzip, hashlib, os, time

HERE = os.path.dirname(os.path.abspath(__file__))
GENE_MODELS = os.path.join(HERE, "..", "..", "data", "local", "ensembl_102", "Mus_musculus.GRCm38.102.gtf.gz")
OUT = os.path.join(HERE, "canonical_transcripts.tsv.gz")
RUN_INFO = os.path.join(HERE, "canonical_transcripts_run_info.txt")
CHROMOSOMES = [str(n) for n in range(1, 20)] + ["X", "Y", "MT"]
CHECKS = [("Glb1", "9", 114416631, "intron 1 of 15"),              # the IAP insertion of DBA/2J, as step 2b placed it
          ("Rad51d", "11", 82881803, "exon 7 of 10")]             # rs28209138, exon 7 in the database


def attribute(text, key):                                                              # the value of one key of a GTF attribute column
    at = text.find(key + ' "')
    if at < 0: return ""
    at += len(key) + 2
    return text[at:text.index('"', at)]


def readTranscripts():
    transcripts = {}
    with gzip.open(GENE_MODELS, "rt") as handle:
        for line in handle:
            if line[0] == "#": continue
            chromosome, _, feature, start, end, _, strand, _, attributes = line.rstrip("\n").split("\t")
            if chromosome not in CHROMOSOMES: continue
            if feature == "transcript":
                transcripts[attribute(attributes, "transcript_id")] = {
                    "gene": attribute(attributes, "gene_id"), "symbol": attribute(attributes, "gene_name") or attribute(attributes, "gene_id"),
                    "chromosome": chromosome, "strand": strand, "start": int(start), "end": int(end), "ccds": 'tag "CCDS"' in attributes,
                    "basic": 'tag "basic"' in attributes, "coding": attribute(attributes, "transcript_biotype") == "protein_coding", "exons": [], "cds": 0}
            elif feature == "exon":
                transcripts[attribute(attributes, "transcript_id")]["exons"].append((int(start), int(end)))
            elif feature == "CDS":
                transcripts[attribute(attributes, "transcript_id")]["cds"] += int(end) - int(start) + 1
    return transcripts


def partAt(gene, position):
    """Where a position lies in a gene's canonical transcript: "exon 7 of 10", "intron 1 of 15", or "" outside it."""
    exons = gene["exons"]
    if not gene["start"] <= position <= gene["end"]: return ""
    for k, (start, end) in enumerate(exons):
        number = k + 1 if gene["strand"] == "+" else len(exons) - k
        if start <= position <= end: return "exon %d of %d" % (number, len(exons))
        if k + 1 < len(exons) and end < position < exons[k + 1][0]:
            return "intron %d of %d" % (k + 1 if gene["strand"] == "+" else len(exons) - 1 - k, len(exons) - 1)
    return ""


def main():
    started = time.time()
    transcripts = readTranscripts()
    by_gene = {}
    for name, t in transcripts.items():
        t["exons"].sort()
        t["length"] = sum(end - start + 1 for start, end in t["exons"])
        by_gene.setdefault(t["gene"], []).append((not t["ccds"], not t["basic"], not t["coding"], -t["cds"], -t["length"], name))
    canonical = {gene: transcripts[min(ranked)[5]] | {"id": min(ranked)[5]} for gene, ranked in by_gene.items()}
    order = {chromosome: place for place, chromosome in enumerate(CHROMOSOMES)}
    lines = ["# One canonical transcript for each gene of Ensembl release 102 (GRCm38, mm10), and the number of exons of every transcript",
             "# Written by 2za_canonical_transcripts.py; rule: CCDS, then basic, then protein-coding, then longest coding sequence, then longest transcript, then lowest ID",
             "# G chromosome symbol strand transcript start end exon_starts exon_ends (exons in order along the chromosome) | N transcript exons"]
    for gene in sorted(canonical, key=lambda g: (order[canonical[g]["chromosome"]], canonical[g]["start"], g)):
        t = canonical[gene]
        lines.append("\t".join(["G", t["chromosome"], t["symbol"], t["strand"], str(int(t["id"][7:])), str(t["start"]), str(t["end"]),
                                ",".join(str(start) for start, _ in t["exons"]), ",".join(str(end) for _, end in t["exons"])]))
    for name in sorted(transcripts):
        lines.append("N\t%d\t%d" % (int(name[7:]), len(transcripts[name]["exons"])))
    with open(OUT, "wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as handle:      # no time stamp inside, so the same input gives the same file
            handle.write(("\n".join(lines) + "\n").encode("utf-8"))
    record = ["Canonical transcripts for the exon and intron numbers of the browser's table (2za_canonical_transcripts.py)",
              "Run on %s, %.0f seconds" % (time.strftime("%d %B %Y %H:%M"), time.time() - started),
              "Input: %s, md5 %s" % (os.path.basename(GENE_MODELS), hashlib.md5(open(GENE_MODELS, "rb").read()).hexdigest()),
              "Transcripts read: %d; genes: %d" % (len(transcripts), len(canonical)),
              "Canonical transcripts by the rule that chose them: CCDS %d, basic but not CCDS %d, neither %d" % (
                  sum(1 for t in canonical.values() if t["ccds"]), sum(1 for t in canonical.values() if t["basic"] and not t["ccds"]), sum(1 for t in canonical.values() if not t["basic"])),
              "Genes with one exon: %d; median number of exons of the others: %d" % (
                  sum(1 for t in canonical.values() if len(t["exons"]) == 1), sorted(len(t["exons"]) for t in canonical.values() if len(t["exons"]) > 1)[sum(1 for t in canonical.values() if len(t["exons"]) > 1) // 2]),
              "Output: %s, %d bytes, md5 %s" % (os.path.basename(OUT), os.path.getsize(OUT), hashlib.md5(open(OUT, "rb").read()).hexdigest()), "Checks:"]
    by_symbol = {}
    for t in canonical.values(): by_symbol.setdefault((t["chromosome"], t["symbol"]), []).append(t)
    for symbol, chromosome, position, expected in CHECKS:
        found = [partAt(t, position) for t in by_symbol[(chromosome, symbol)]]
        record.append("  %s, Chr %s at %s: %s (%s); expected %s: %s" % (symbol, chromosome, format(position, ","), ", ".join(found), by_symbol[(chromosome, symbol)][0]["id"], expected, "agrees" if expected in found else "DIFFERS"))
        assert expected in found, (symbol, found)
    open(RUN_INFO, "w", encoding="utf-8").write("\n".join(record) + "\n")
    print("\n".join(record))


if __name__ == "__main__":
    main()
