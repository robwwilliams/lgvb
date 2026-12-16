#
# 2j_add_mit_microsatellites.py - Step 2j of the UM-HET3 & BXD Variant Browser: database version 5.4, with the MIT (Whitehead)
# microsatellite markers placed on GRCm39 and mm10, and the per-marker verdicts of the ATHENA job bxd_j_private_markers
#
# Written by Claude (Opus 5.5) for Rob Williams, 12 December 2026. Rob: "We should add all of the old Whitehead Lander MIT
# microsatellite markers into our SQLite if they are not already there as MIT markers. Williams et al. 2001 in Genome Biology had the
# key ones for RI strains", then "Yes, go ahead" to notes/Plan_MIT_microsatellites_12Dec2026.md.
#   - The markers: MGI's MRK_List2.rpt (every marker named D<chromosome>Mit<number>, with MGI ID and cM) and PRB_PrimerSeq.rpt (their
#     primer pairs and product sizes). MGI gives no genome coordinates for them, so they are placed here.
#   - In-silico PCR on GRCm39 (UCSC's mm39.2bit): every exact match of each primer, on either strand, found through its first 16 bases
#     and then checked in full. A primer pair places a marker where one primer matches the plus strand and the other the minus strand,
#     facing each other, with an amplicon of at most MAX_AMPLICON bp. A marker is "placed" if all its amplicons (from all its primer
#     pairs) lie within MAX_AMPLICON of each other; "ambiguous" if they lie in two or more places; "unplaced" if none is found.
#     A rescue: where only one primer of a pair matches exactly, its partner is sought within MAX_AMPLICON on the facing strand with
#     up to MAX_MISMATCHES mismatches (primers designed on 1990s sequence, or on another strain); the marker is placed if that gives one
#     place, and status_reason says how many mismatches the partner has.
#   - mm10: the GRCm39 amplicon moved with UCSC's chain file mm39ToMm10.over.chain.gz (the functions of step 6).
#   - The reference amplicon: its length (beside MGI's product size, which is the size in the strain the primers were designed in), and
#     its longest perfect tandem repeat (unit 1 to 6 bp): the microsatellite.
#   - The founders inside the amplicon (mm10 database): how many variants, how many indels (the microsatellite's length alleles show as
#     indels), and which founder contrasts their confident calls show: C vs B (mother's), H vs D (father's), B vs D (the BXD's).
#   - The new table microsatellite, in both databases; and the table b6j_private_bxd_marker, the verdict for each C57BL/6J-private BXD
#     marker from the ATHENA job bxd_j_private_markers (output/squirm/bxd_j_private_markers/per_target.tsv; exploratory).
#   - Copies v5.3_mm10 and v5.3_mm39 to v5.4 (5.3 is left as it was) and sets "database version" to 5.4.
#
# Inputs (not in git): data/local/founder_db/UMHET3_founder_variants_v5.3_{mm10,mm39}.sqlite; data/local/mgi/MRK_List2.rpt and PRB_PrimerSeq.rpt
#   (www.informatics.jax.org/downloads/reports, 12 December 2026); data/local/ucsc_genome/mm39.2bit; data/local/ucsc_liftover/mm39ToMm10.over.chain.gz
# Inputs (in git): QTL/marker_blocks/input/curated_genotypes.tsv (which MIT markers the curated BXD file holds);
#   output/squirm/bxd_j_private_markers/per_target.tsv
# Writes (not in git): data/local/founder_db/UMHET3_founder_variants_v5.4_{mm10,mm39}.sqlite
# Writes (in git): mit_microsatellites_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 2j_add_mit_microsatellites.py      (a few minutes; needs numpy)
#
import collections, csv, datetime, importlib.util, os, platform, re, shutil, sqlite3, time
import numpy

FROM = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.3_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.3_mm39.sqlite"}
TO = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.4_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.4_mm39.sqlite"}
MARKERS = "data/local/mgi/MRK_List2.rpt"
PRIMERS = "data/local/mgi/PRB_PrimerSeq.rpt"
GENOME = "data/local/ucsc_genome/mm39.2bit"
TO_MM10_CHAIN = "data/local/ucsc_liftover/mm39ToMm10.over.chain.gz"
CURATED = "QTL/marker_blocks/input/curated_genotypes.tsv"
VERDICTS = "output/squirm/bxd_j_private_markers/per_target.tsv"
RECORD = "mit_microsatellites_run_info.txt"
MAX_AMPLICON = 2000                                                                    # bp
MAX_MISMATCHES = 2                                                                     # in the rescue: mismatches allowed in the partner primer
MAX_PRIMER_MATCHES = 500                                                               # a primer matching more places than this is repetitive: its pair is not used
SEED = 16                                                                              # bases of a primer used to find it
CHUNK = 20000000                                                                       # bases of a chromosome encoded at once
MIT_NAME = re.compile(r"^D(\d+|X|Y)Mit\d+$")
COMPLEMENT = str.maketrans("ACGT", "TGCA")

spec = importlib.util.spec_from_file_location("lift", "6_lift_to_grcm39.py")   # step 6's chain and 2bit readers
lift = importlib.util.module_from_spec(spec); spec.loader.exec_module(lift)


def revcomp(sequence): return sequence.translate(COMPLEMENT)[::-1]


# ---- Step 1. The MIT markers and their primers ---------------------------------------------------------------------------------------
def readMarkers():                                                                     # dict: name -> dict(mgi_id, chromosome, cm, pairs)
    markers = {}
    with open(MARKERS, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) > 7 and MIT_NAME.match(f[6]):
                cm = f[2].strip()
                markers[f[6]] = {"mgi_id": f[0], "chromosome": f[1], "cm": float(cm) if re.fullmatch(r"[0-9.]+", cm) else None, "pairs": []}
    with open(PRIMERS, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) > 7 and f[0] in markers and f[5] and f[6]:
                a, b = f[5].strip().upper(), f[6].strip().upper()
                size = re.fullmatch(r"(\d+)(bp)?", f[7].strip())
                markers[f[0]]["pairs"].append((a, b, int(size.group(1)) if size else None))
    return markers


# ---- Step 2. In-silico PCR on GRCm39 ---------------------------------------------------------------------------------------------
def seedCode(sequence):                                                                # a 16-base string as a 32-bit number (A 0, C 1, G 2, T 3)
    code = 0
    for base in sequence[:SEED]: code = (code << 2) | "ACGT".index(base)
    return code


def findPrimers(markers):                                                              # dict: primer sequence -> list of (chromosome, 0-based start, strand)
    primers = {p for m in markers.values() for a, b, _ in m["pairs"] for p in (a, b) if len(p) >= SEED and re.fullmatch("[ACGT]+", p)}
    seeds = collections.defaultdict(list)                                              # seed code -> list of (primer, strand, the string to match)
    for p in primers:
        seeds[seedCode(p)].append((p, "+", p))
        seeds[seedCode(revcomp(p))].append((p, "-", revcomp(p)))
    seed_codes = numpy.array(sorted(seeds), dtype=numpy.uint32)
    lookup = numpy.full(256, 255, dtype=numpy.uint8)
    for k, base in enumerate(b"ACGT"): lookup[base] = k
    index, found = lift.readTwoBitIndex(GENOME), collections.defaultdict(list)
    for chromosome in lift.CHROMOSOMES + ["Y"]:
        if "chr" + chromosome not in index: continue
        sequence = lift.chromosomeSequence(GENOME, index["chr" + chromosome])
        codes_all = lookup[numpy.frombuffer(sequence, dtype=numpy.uint8)]              # uint8 per base: 0-3, or 255 for N
        for start in range(0, len(sequence), CHUNK):
            part = codes_all[start:start + CHUNK + SEED - 1]
            windows = len(part) - SEED + 1
            if windows <= 0: continue
            code = numpy.zeros(windows, dtype=numpy.uint32)
            bad = numpy.zeros(windows, dtype=bool)
            for j in range(SEED):
                piece = part[j:j + windows]
                code = (code << numpy.uint32(2)) | (piece & 3).astype(numpy.uint32)
                bad |= piece == 255
            for offset in numpy.nonzero(numpy.isin(code, seed_codes) & ~bad)[0]:
                at = start + int(offset)
                for primer, strand, text in seeds[int(code[offset])]:
                    if sequence[at:at + len(text)] == text.encode("ascii"): found[primer].append((chromosome, at, strand))
        print("chromosome %s searched (%.0f Mb)" % (chromosome, len(sequence) / 1e6), flush=True)
    return found


def amplicons(pair, found):                                                            # list of (chromosome, 0-based start, end) for one primer pair
    a, b, _ = pair
    if len(found.get(a, [])) > MAX_PRIMER_MATCHES or len(found.get(b, [])) > MAX_PRIMER_MATCHES: return None   # a repetitive primer
    result = []
    for one, two in ((a, b), (b, a)):                                                  # either primer may be the one on the plus strand
        for chromosome, x, strand in found.get(one, []):
            if strand != "+": continue
            for chromosome2, y, strand2 in found.get(two, []):
                if strand2 == "-" and chromosome2 == chromosome and x <= y and y + len(two) - x <= MAX_AMPLICON:
                    result.append((chromosome, x, y + len(two)))
    return sorted(set(result))


def rescue(pairs, found, sequence_of):                                                 # list of (chromosome, start, end, mismatches) from one exact primer and a near partner
    result = []
    for a, b, _ in pairs:
        for exact, partner in ((a, b), (b, a)):
            hits = found.get(exact, [])
            if not hits or len(hits) > 20 or found.get(partner): continue
            for chromosome, at, strand in hits:
                sequence = sequence_of(chromosome)
                if strand == "+":                                                       # the partner lies downstream, on the minus strand
                    lo, target = at, revcomp(partner)
                    window = sequence[lo:lo + MAX_AMPLICON]
                else:                                                                   # the exact primer is on the minus strand: the partner lies upstream, plus strand
                    lo, target = max(0, at + len(exact) - MAX_AMPLICON), partner
                    window = sequence[lo:at + len(exact)]
                if len(window) < len(target): continue
                view = numpy.lib.stride_tricks.sliding_window_view(numpy.frombuffer(window, dtype=numpy.uint8), len(target))
                mismatches = (view != numpy.frombuffer(target.encode("ascii"), dtype=numpy.uint8)).sum(axis=1)
                best = int(mismatches.min()) if len(mismatches) else 99
                if best > MAX_MISMATCHES: continue
                for k in numpy.nonzero(mismatches == best)[0]:
                    x = lo + int(k)
                    start, end = (at, x + len(target)) if strand == "+" else (x, at + len(exact))
                    if 0 < end - start <= MAX_AMPLICON: result.append((chromosome, start, end, best))
    return sorted(set(result))


# ---- Step 3. What the amplicon holds -------------------------------------------------------------------------------------------------
def longestRepeat(sequence):                                                           # (motif, copies) of the longest perfect tandem repeat, unit 1 to 6 bp
    best = ("", 0, 0)                                                                  # motif, copies, bases
    for unit in range(1, 7):
        start = 0
        while start + 2 * unit <= len(sequence):
            motif, copies = sequence[start:start + unit], 1
            while sequence[start + copies * unit:start + (copies + 1) * unit] == motif: copies += 1
            if copies >= 2 and copies * unit > best[2] and len(set(motif)) > 1 or (unit == 1 and copies * unit > best[2] and copies >= 2):
                best = (motif, copies, copies * unit)
            start += max(1, (copies - 1) * unit) if copies > 1 else 1
    return best[0], best[1]


def founderContrasts(database, chromosome, start, end):                                # counts and contrasts of the founders' variants inside an mm10 interval
    rows = database.execute("SELECT kind, confident, mother_differs, father_differs, ref, call_D FROM variant WHERE chromosome = ? AND position BETWEEN ? AND ?",
                            (chromosome, start, end)).fetchall()
    confident = [r for r in rows if r[1] == 1]
    said = [name for name, test in (("C vs B", lambda r: r[2] == 1), ("H vs D", lambda r: r[3] == 1), ("B vs D", lambda r: r[5] not in ("", r[4])))
            if any(test(r) for r in confident)]
    return len(rows), sum(1 for r in rows if r[0] != "SNP"), ", ".join(said)


# ---- Step 4. Build -------------------------------------------------------------------------------------------------------------------
def build():
    began = time.time()
    markers = readMarkers()
    found = findPrimers(markers)
    to_mm10 = lift.readChains(TO_MM10_CHAIN)
    curated_names = set()
    with open(CURATED, encoding="utf-8") as handle:
        for line in handle:
            name = line.split("\t", 1)[0]
            for part in name.split("_"):
                if MIT_NAME.match(part): curated_names.add(part)
    for build_name in ("mm10", "mm39"):
        with sqlite3.connect("file:%s?mode=ro" % FROM[build_name], uri=True) as source:
            assert dict(source.execute("SELECT item, value FROM source"))["database version"] == "5.3", FROM[build_name]
        shutil.copyfile(FROM[build_name], TO[build_name])
    mm10 = sqlite3.connect(TO["mm10"]); mm39 = sqlite3.connect(TO["mm39"])
    index = lift.readTwoBitIndex(GENOME)
    rows, counts, sequences = [], collections.Counter(), {}

    def sequenceOf(chromosome):                                                        # one chromosome of GRCm39 at a time, kept while it is used
        if chromosome not in sequences:
            sequences.clear(); sequences[chromosome] = lift.chromosomeSequence(GENOME, index["chr" + chromosome])
        return sequences[chromosome]
    for name in sorted(markers, key=lambda n: (markers[n]["chromosome"], n)):
        m = markers[name]
        per_pair = [amplicons(pair, found) for pair in m["pairs"]]
        repetitive = any(p is None for p in per_pair)
        places = sorted({amp for p in per_pair if p for amp in p})
        clusters = []
        for amp in places:
            if clusters and clusters[-1][0] == amp[0] and amp[1] - clusters[-1][2] <= MAX_AMPLICON: clusters[-1] = (amp[0], min(clusters[-1][1], amp[1]), max(clusters[-1][2], amp[2]))
            else: clusters.append(amp)
        rescued = ""
        if m["pairs"] and not clusters and not repetitive:
            near = rescue(m["pairs"], found, sequenceOf)
            places_near = sorted({(c, s0, e0) for c, s0, e0, _ in near})
            if len({(c, s0 // MAX_AMPLICON) for c, s0, e0 in places_near}) == 1:
                clusters = [(places_near[0][0], min(p[1] for p in places_near), max(p[2] for p in places_near))]
                rescued = "partner primer with %d mismatch%s" % (min(n[3] for n in near), "" if min(n[3] for n in near) == 1 else "es")
                counts["placed by the rescue (partner primer with mismatches)"] += 1
        status = "unplaced" if not m["pairs"] else ("placed" if len(clusters) == 1 else "ambiguous" if clusters else "unplaced")
        if not m["pairs"]: reason = "no primer pair at MGI"
        elif status == "unplaced":
            matched = sum(1 for a, b, _ in m["pairs"] for p in (a, b) if found.get(p))
            reason = "a primer matches more than %d places (repetitive)" % MAX_PRIMER_MATCHES if repetitive else "no primer matches GRCm39 exactly" if matched == 0 else \
                     "one primer matches exactly; no partner within %d bp with %d mismatches or fewer" % (MAX_AMPLICON, MAX_MISMATCHES) if matched == 1 else "primers match, but not as a pair within %d bp" % MAX_AMPLICON
        elif status == "ambiguous": reason = "amplified in %d places" % len(clusters)
        else: reason = rescued
        counts[status] += 1
        row = {"name": name, "mgi_id": m["mgi_id"], "mgi_chromosome": m["chromosome"], "cm": m["cm"], "status": status, "status_reason": reason,
               "primer_1": m["pairs"][0][0] if m["pairs"] else "", "primer_2": m["pairs"][0][1] if m["pairs"] else "",
               "mgi_product_size": m["pairs"][0][2] if m["pairs"] else None, "in_curated_bxd_genotypes": int(name in curated_names),
               "grcm39_chromosome": None, "grcm39_start": None, "grcm39_end": None, "mm10_chromosome": None, "mm10_start": None, "mm10_end": None,
               "reference_product_size": None, "motif": "", "motif_copies": None, "founder_variants": None, "founder_indels": None, "founder_contrasts": ""}
        if status == "placed":
            chromosome, start, end = clusters[0]                                          # 0-based start, end exclusive
            amplicon = sequenceOf(chromosome)[start:end].decode("ascii")
            motif, copies = longestRepeat(amplicon)
            row.update(grcm39_chromosome=chromosome, grcm39_start=start + 1, grcm39_end=end, reference_product_size=end - start, motif=motif, motif_copies=copies)
            if m["chromosome"] not in (chromosome, "UN"): counts["placed on another chromosome than MGI's"] += 1
            moved, why = lift.liftInterval(to_mm10, chromosome, start + 1, end)
            if moved:
                row.update(mm10_chromosome=moved[0], mm10_start=moved[1], mm10_end=moved[2])
                n, indels, contrasts = founderContrasts(mm10, moved[0], moved[1], moved[2])
                row.update(founder_variants=n, founder_indels=indels, founder_contrasts=contrasts)
                counts["placed and moved to mm10"] += 1
                if "B vs D" in contrasts: counts["placed: B and D differ inside (confident calls)"] += 1
            else:
                counts["placed, not moved to mm10: " + why] += 1
        rows.append(row)
    columns = list(rows[0].keys())
    for database, own in ((mm10, "mm10"), (mm39, "grcm39")):                        # each database's own coordinates first, the other's beside them
        ordered = ["name", "mgi_id", "mgi_chromosome", "cm", "status", "status_reason", own + "_chromosome", own + "_start", own + "_end"] + \
                  [c for c in columns if c not in ("name", "mgi_id", "mgi_chromosome", "cm", "status", "status_reason", own + "_chromosome", own + "_start", own + "_end")]
        database.execute("DROP TABLE IF EXISTS microsatellite")
        database.execute("CREATE TABLE microsatellite (%s)" % ", ".join("%s %s" % (c, "REAL" if c == "cm" else "INTEGER" if re.search(r"(start|end|size|copies|variants|indels|curated)", c) else "TEXT") for c in ordered))
        database.executemany("INSERT INTO microsatellite VALUES (%s)" % ", ".join("?" * len(ordered)), [tuple(r[c] for c in ordered) for r in rows])
        database.execute("CREATE INDEX microsatellite_by_name ON microsatellite (name)")
        database.execute("CREATE INDEX microsatellite_by_place ON microsatellite (%s_chromosome, %s_start)" % (own, own))
    # the ATHENA verdicts for the C57BL/6J-private BXD markers (exploratory)
    with open(VERDICTS, encoding="utf-8") as handle:
        verdicts = list(csv.DictReader(handle, delimiter="\t"))
    verdict_columns = list(verdicts[0].keys())
    for database in (mm10, mm39):
        database.execute("DROP TABLE IF EXISTS b6j_private_bxd_marker")
        database.execute("CREATE TABLE b6j_private_bxd_marker (%s)" % ", ".join("%s %s" % (c, "INTEGER" if c in ("position",) or c.startswith(("b_with", "d_with", "het", "haplotype", "curated")) else "TEXT") for c in verdict_columns))
        database.executemany("INSERT INTO b6j_private_bxd_marker VALUES (%s)" % ", ".join("?" * len(verdict_columns)), [tuple(v[c] for c in verdict_columns) for v in verdicts])
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    for database, name in ((mm10, "v5.4_mm10"), (mm39, "v5.4_mm39")):
        database.execute("UPDATE source SET value = '5.4' WHERE item = 'database version'")
        database.executemany("INSERT OR REPLACE INTO source VALUES (?, ?)", [
            ("database name", name),
            ("MIT microsatellites", "table microsatellite: the %d MIT (Whitehead) markers of MGI (MRK_List2.rpt, PRB_PrimerSeq.rpt, 12 December 2026), placed on GRCm39 by "
             "in-silico PCR with their primer pairs (exact matches, amplicon at most %d bp) and moved to mm10 with UCSC's chain file (step 2j, %s)" % (len(rows), MAX_AMPLICON, now)),
            ("C57BL/6J-private BXD markers", "table b6j_private_bxd_marker: per marker, whether every BXD B haplotype carries the C57BL/6J base, from the BXD deep sequence of "
             "Sasani et al. 2022 (Squirm job bxd_j_private_markers on ATHENA; exploratory; notes/Note_BXD_J_private_markers_12Dec2026.md)")])
        database.commit()
    mm10.close(); mm39.close()
    with open(RECORD, "w", encoding="utf-8") as record:
        record.write("Run record of 2j_add_mit_microsatellites.py: database 5.4, MIT microsatellites and the C57BL/6J-private BXD marker verdicts\n")
        record.write("date: %s\npython: %s on %s\nminutes: %.1f\n" % (now, platform.python_version(), platform.platform(), (time.time() - began) / 60))
        record.write("MIT markers at MGI: %d; with a primer pair: %d; in the curated BXD genotype file: %d\n\n" % (len(rows), sum(1 for m in markers.values() if m["pairs"]), len(curated_names)))
        for what, n in sorted(counts.items()): record.write("%-70s %6d\n" % (what, n))
        reasons = collections.Counter(r["status_reason"] for r in rows if r["status"] != "placed")
        record.write("\nwhy not placed:\n" + "".join("  %-66s %6d\n" % (why, n) for why, n in sorted(reasons.items())))
        placed = [r for r in rows if r["status"] == "placed" and r["mgi_product_size"]]
        close = sum(1 for r in placed if abs(r["reference_product_size"] - r["mgi_product_size"]) <= 20)
        record.write("\nplaced markers with an MGI product size: %d; reference product within 20 bp of it: %d (%.0f%%)\n" % (len(placed), close, 100 * close / max(1, len(placed))))
        motifs = collections.Counter(len(r["motif"]) for r in rows if r["status"] == "placed")
        record.write("longest tandem repeat in the reference amplicon, by unit length: %s\n" % ", ".join("%d bp %d" % kv for kv in sorted(motifs.items())))
        record.write("verdict table: %d C57BL/6J-private BXD markers\n" % len(verdicts))
    print(open(RECORD, encoding="utf-8").read())


if __name__ == "__main__": build()
