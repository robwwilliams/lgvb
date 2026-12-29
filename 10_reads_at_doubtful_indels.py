#
# 10_reads_at_doubtful_indels.py - Why was one inbred DBA/2J mouse given two alleles at so many indels? A look at its reads
#
# Written by Claude (Fable 5.2) for Rob Williams, 29 December 2026. Descriptive and exploratory: it gathers what two explanatory
# figures are drawn from (steps 10b and 10c). What I expect to see is written here, and was committed, before any read was looked
# at (one 300 bp stretch had been fetched to test the connection; its 64 reads were only counted).
#
#   Why. In the founders' callset (bcftools 1.9 on the Sanger Mouse Genomes Project's DBA/2J reads) two thirds of DBA/2J's indel
#   calls have two alleles, which an inbred mouse cannot have. The sequenced BXD strains (step 2v) show that most of the ones
#   they can judge are plain homozygous variants of the D haplotype. Rob Williams, 29 December 2026, asked for a figure "that
#   explain[s] visually the higher error rate of bcftools" against GATK, and "a similar figure to explain alignment errors in
#   tandem repeats that cause spurious heterozygous calls".
#
#   The model. A short read is placed on the reference by itself. Where the mouse has a deletion or an insertion, the read
#   can be placed in two ways: with a gap, or, if the indel falls near the end of the read, without one, at the price of a
#   few mismatched or clipped bases, which costs less than opening a gap. bcftools mpileup counts what the placed reads show,
#   so the reads placed without the gap count as reads of the reference, and the call becomes heterozygous. A repeat makes it
#   worse: an indel inside a run of repeated units can sit at any unit, so a read tells the length of the run only if it
#   reaches unique sequence on both sides. A read that ends inside the run fits both alleles, and is placed without a gap.
#   GATK's HaplotypeCaller instead rebuilds the local sequences (haplotypes) from all the reads of a region and scores every
#   read against each, so a read that ends near the indel still counts for the haplotype it fits best, and a read that cannot
#   tell counts for neither.
#
#   What I expect if this is right (written before looking):
#     1. At indels where the callset gave DBA/2J two alleles and the BXD strains say "D" (homozygous), the Sanger reads that
#        do not show the gap are those in which the indel lies close to an end of the read (little sequence beyond it on one
#        side). Reads with plenty of sequence on both sides nearly all show the gap.
#     2. The farther an indel can slide (the longer the run of repeated sequence around it), the larger the share of reads
#        without the gap, and the larger the share of two-allele calls among all of DBA/2J's indel calls.
#     3. At the same sites, GATK's read counts for the two DBA/2J libraries of Sasani et al. 2022 are nearly all for the variant.
#     4. Among reads that do span a repeat, some show a length one unit off (slippage when the DNA was copied): more so in
#        runs of one base than of longer units.
#   What would speak against it: reads without the gap spread evenly along the read, whatever lies beyond the indel. Then
#   something else is at work (a second copy of the place elsewhere in the genome, say), and the figures must say so.
#   Not tested here: GATK is not run on the Sanger reads, so the reads (Sanger's against the 10x linked reads of Sasani et al.),
#   the aligner and the caller all differ between the two sides. The figures say so.
#
#   Added after the trial of 12 indels per set (Claude, 29 December 2026):
#     - Three more sets. Step 2x had by then shown that the variants the strains added (table bxd_variant) are carried in
#       every epoch, so the Sanger DBA/2J mouse must carry them too. Expected, before looking: its reads do show them, and the
#       callset lacks them because many reads at those places have a mapping quality under 30, which mpileup -q 30 left out.
#       "SNP, not in the callset" and "indel, not in the callset" are samples of bxd_variant (near_variant_id empty);
#       "SNP, sure" is a sample of SNPs the callset was sure of, for comparison.
#     - Reads of every mapping quality are now kept in the read table, with the quality, so that what -q 30 removed can be counted.
#     - The server answered eight connections at once with empty results, without an error, and stalled with four and with
#       two. Now one connection (about 1.5 seconds a place), and a stretch that comes back with no read at all is fetched
#       again (TRIES times) before it is believed.
#     - A first full run came in at 13 places a minute, not the 40 of the test, and was stopped after 6 minutes; nothing of it
#       was looked at. To keep the run near 40 minutes the samples were made smaller than first set (400, 400, 200 and 200
#       indels): see SETS. The places are now fetched in random order and each result is written at once to a checkpoint file
#       (with the read's sequence, for step 10b), so an interrupted run loses nothing and can be taken up again.
#       The reads are no longer kept as a BAM file.
#     - That run in turn slowed to 5 places a minute and was stopped at 32 places (kept in the checkpoint file; not looked at
#       beyond their read counts). The server gives each connection about 0.6 MB a second however it is asked, and every
#       small request waits its turn. So the reads of all of Chr 19 are now downloaded once, as one stretch of the remote
#       file cut into PARTS-sized pieces fetched side by side (Step 0), and joined to the file's header and its end marker
#       to make a small local alignment file. The index says where Chr 19 begins and ends in the remote file. With the
#       reads local, the samples are back to the sizes first set, and the 32 places fetched remotely serve as a check: the
#       local file must give the same reads there.
#     - The server turned out to give one client about 0.6 MB a second in all, however many connections ask (three are
#       served, the rest wait). All of Chr 19 is 1.8 GB, about 45 minutes. So only the first STRETCH_END of the chromosome is
#       downloaded (a third of it), and the read-level samples are drawn from there. The counts of all of DBA/2J's indel
#       calls (the window table here, and step 10a) still cover the whole chromosome.
#
#   The steps:
#     1. Chr 19 of database 5.17 (one chromosome keeps the downloads small). Four sets of indels, each a random sample (SEED):
#          "two alleles, not in a repeat"   DBA/2J had two alleles in the callset; the strains' verdict is "D"; outside tandem repeats
#          "two alleles, in a repeat"       the same, inside a tandem repeat (the database's repeat_class STR or VNTR)
#          "sure, not in a repeat"          the callset was already sure of DBA/2J's allele; the strains' verdict is "D"
#          "sure, in a repeat"              the same, inside a tandem repeat
#        All with a read depth of MIN_DEPTH or more for DBA/2J in the callset.
#     2. For every indel of Chr 19 that DBA/2J is called with (sampled or not): how far it can slide. The indel is shifted left
#        and right along the reference for as long as the resulting sequence is the same; the "window" runs from the leftmost
#        base before it to the rightmost base it can touch. Its length (window_bp) is 0 for an indel that can sit in one place only.
#     3. The Sanger DBA/2J reads over each sampled indel, read remotely from the project's alignment file (release REL-1905,
#        GRCm38; bwa mem, then GATK IndelRealigner, as its header records). Reads are kept as bcftools mpileup kept them:
#        mapping quality MIN_MAPQ or more, not duplicates, not secondary. Each read that covers the base before the indel is
#        classed: "shows the indel" (a gap of the same kind and length, anywhere in the window), "another gap here",
#        or "no gap"; with the number of its placed bases to the left of the window and to the right of it, its clipped
#        bases, and its mismatches in and beside the window.
#     4. GATK's calls and read counts (AD) for the two DBA/2J libraries of Sasani et al. 2022 at the same indels.
#
# Inputs:   data/local/founder_db/UMHET3_founder_variants_v5.17_mm10.sqlite (read only)
#           https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1905-CRAMs/DBA_2J.cram and .crai (85 GB; only the stretches needed are read)
#           the reference sequence of Chr 19, fetched by htslib from ENA by its checksum into data/local/mgp_dba2j_reads_2026-12-29/ref_cache
#           data/local/sasani2022/Merged_gvcf_files_all_chromosomes_recalibrated_all_variants_PASSED.recode.vcf.gz (step 2u)
# Writes (not in git):  data/local/mgp_dba2j_reads_2026-12-29/checkpoint.jsonl     one line per place fetched: its reads, classed, with their sequences
# Writes (in git):      UMHET3/variant_browser/doubtful_indels_sites.tsv           one row per sampled indel
#                       UMHET3/variant_browser/doubtful_indels_reads.tsv.gz        one row per read over a sampled indel
#                       UMHET3/variant_browser/doubtful_indels_windows.tsv         every DBA/2J indel of Chr 19 by window length and call
#                       UMHET3/variant_browser/doubtful_indels_run_info.txt
# Run from the top of the repository:
#   C="$PWD/data/local/mgp_dba2j_reads_2026-12-29/ref_cache"; REF_CACHE="$C/%2s/%2s/%s" REF_PATH="$C/%2s/%2s/%s:https://www.ebi.ac.uk/ena/cram/md5/%s" nice -n 10 .venv/bin/python -I UMHET3/variant_browser/10_reads_at_doubtful_indels.py
#
import collections, concurrent.futures, datetime, gzip, importlib.util, json, os, platform, random, sqlite3, subprocess, sys, time
import pysam

# ---- Settings (fixed before the first run) ---------------------------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.17_mm10.sqlite"
READS = "https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1905-CRAMs/DBA_2J.cram"
LOCAL = "data/local/mgp_dba2j_reads_2026-12-29"
BXD_CALLS = "data/local/sasani2022/Merged_gvcf_files_all_chromosomes_recalibrated_all_variants_PASSED.recode.vcf.gz"
BXD_INDEX = "data/local/sasani2022/bxd_vcf.tbi"
SITES = "UMHET3/variant_browser/doubtful_indels_sites.tsv"
READ_TABLE = "UMHET3/variant_browser/doubtful_indels_reads.tsv.gz"
WINDOWS = "UMHET3/variant_browser/doubtful_indels_windows.tsv"
RUN_RECORD = "UMHET3/variant_browser/doubtful_indels_run_info.txt"
CHROMOSOME = "19"
SETS = {"two alleles, not in a repeat": 400, "two alleles, in a repeat": 400, "sure, not in a repeat": 200, "sure, in a repeat": 200,     # indels sampled per set
        "indel, not in the callset": 200, "SNP, not in the callset": 200, "SNP, sure": 200}                                             # added after the trial
SEED = 20261229
MIN_DEPTH = 15                                                                         # DBA/2J's read depth in the callset, for a sampled indel
MIN_MAPQ = 30                                                                          # as bcftools mpileup -q 30 in the callset
FLANK = 200                                                                            # bp fetched on each side of an indel
BESIDE = 10                                                                            # bp beside the window in which mismatches are counted
TRIES = 5                                                                              # for opening the remote file or fetching one stretch of it
LOCAL_READS = LOCAL + "/DBA_2J_chr19.cram"                                             # Step 0 builds it: the remote file's header, its containers of Chr 19, its end marker
PART_BYTES = 32 * 1024 * 1024                                                          # the stretch is downloaded in pieces of this size,
STRETCH_END = 25000000                                                                 # the reads are downloaded for Chr 19 up to here, and the samples drawn up to SAMPLE_END
SAMPLE_END = 24800000
CONNECTIONS = 3                                                                        # this many at a time: the server gives each about 0.7 MB a second and serves about three; sixteen were tried, and thirteen waited
TRIAL = None                                                                           # e.g. 12: only that many indels per set, files get "_trial" in their names


def load(name):                                                                        # another step of this folder, as a module
    spec = importlib.util.spec_from_file_location(name.split(".")[0].replace("-", "_"), os.path.join(HERE, name))
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


step2v = load("2v_bxd_strains_judge_d_calls.py")


# ---- Step 2. How far an indel can slide -------------------------------------------------------------------------------------------------
def window(reference, position, ref, alt):
    """An indel written as in a VCF (position = the base before it, 1-based). Returns its kind, its length, and the first and last
    1-based positions of the stretch within which it can be written without changing the sequence: from the leftmost possible
    base-before-it to the last base it can touch. None if it is not a plain insertion or deletion."""
    position, ref, alt = step2v.standard(position, ref, alt)
    if len(ref) > 1 and len(alt) == 1 and ref[0] == alt[0]:                             # deletion of ref[1:]
        length, p = len(ref) - 1, position                                             # reference[p] (0-based) is the first deleted base
        right = 0
        while p + length + right < len(reference) and reference[p + right] == reference[p + length + right]: right += 1
        left = 0
        while p - 1 - left >= 0 and reference[p - 1 - left] == reference[p + length - 1 - left]: left += 1
        return "deletion", length, position - left, position + length + right
    if len(alt) > 1 and len(ref) == 1 and ref[0] == alt[0]:                             # insertion of alt[1:] after the base at position
        inserted, length, p = alt[1:], len(alt) - 1, position
        right = 0
        while p + right < len(reference) and reference[p + right] == inserted[right % length]: right += 1
        left = 0
        while p - 1 - left >= 0 and reference[p - 1 - left] == inserted[(length - 1 - left) % length]: left += 1
        return "insertion", length, position - left, position + right
    return None


def openRemote():
    """The remote alignment file, with its index kept locally (fetched once); the server sometimes times out, so a few tries."""
    index = os.path.join(LOCAL, "DBA_2J.cram.crai")
    if not os.path.exists(index):
        import urllib.request
        urllib.request.urlretrieve(READS + ".crai", index)
    for attempt in range(TRIES):
        try: return pysam.AlignmentFile(READS, "rc", index_filename=index)
        except OSError:
            if attempt == TRIES - 1: raise
            time.sleep(20 * (attempt + 1))


# ---- Step 0. The reads of the whole chromosome, as a local file --------------------------------------------------------------------------
def fetchBytes(job):
    """One piece of the remote file, by range requests; a piece that comes back short is taken up where it stopped."""
    first, last, path = job
    for attempt in range(60):
        have = os.path.getsize(path) if os.path.exists(path) else 0
        if have == last - first + 1: return path
        if have > last - first + 1: os.remove(path); continue
        with open(path, "ab") as out:
            subprocess.run(["curl", "-s", "--fail", "--speed-time", "120", "--speed-limit", "20000", "-r", "%d-%d" % (first + have, last), READS], stdout=out, check=False)
        time.sleep(3)
    raise OSError("could not fetch bytes %d to %d of the remote file" % (first, last))


def fetchStretch(chromosome):
    """Builds LOCAL_READS: header of the remote file + every container of this chromosome + the end marker. Returns what it did, in words."""
    if os.path.exists(LOCAL_READS) and os.path.exists(LOCAL_READS + ".crai"): return "the local file of an earlier run was used"
    remote = openRemote()
    order = [s["SN"] for s in remote.header.to_dict()["SQ"]]
    closeReads(remote)
    with gzip.open(os.path.join(LOCAL, "DBA_2J.cram.crai"), "rt") as handle: entries = [tuple(int(v) for v in line.split("\t")) for line in handle]   # sequence, start, span, container offset, slice offset, slice size
    mine = sorted({entry[3] for entry in entries if entry[0] == order.index(chromosome) and entry[1] < STRETCH_END})
    later = sorted({entry[3] for entry in entries if entry[3] > mine[-1]})
    header_end, first, last = min(entry[3] for entry in entries), mine[0], later[0] - 1   # the header ends where the first container begins; the chromosome ends where the next container begins
    assert not any(entry[0] != order.index(chromosome) and first <= entry[3] <= last for entry in entries), "a container of this stretch also holds reads of another chromosome"
    for stale in os.listdir(os.path.join(LOCAL, "stretch_parts")) if os.path.isdir(os.path.join(LOCAL, "stretch_parts")) else []:     # pieces of an earlier, longer stretch that lie beyond this one
        if stale.startswith("part_") and first + int(stale[5:]) * PART_BYTES > last: os.remove(os.path.join(LOCAL, "stretch_parts", stale))
    folder = os.path.join(LOCAL, "stretch_parts"); os.makedirs(folder, exist_ok=True)
    jobs = [(0, header_end - 1, os.path.join(folder, "header"))] + [(start, min(start + PART_BYTES, last + 1) - 1, os.path.join(folder, "part_%05d" % number)) for number, start in enumerate(range(first, last + 1, PART_BYTES))]
    with concurrent.futures.ThreadPoolExecutor(CONNECTIONS) as pool: paths = list(pool.map(fetchBytes, jobs))
    end_marker = bytes.fromhex("0f000000ffffffff0fe0454f46000000000100" "05bdd94f0001000606010001000100ee63014b")   # the end marker of a CRAM 3 file (the remote file ends with these 38 bytes)
    assert len(end_marker) == 38
    with open(LOCAL_READS, "wb") as out:
        for path in paths:
            with open(path, "rb") as piece: out.write(piece.read())
        out.write(end_marker)
    pysam.index(LOCAL_READS)
    for path in paths[1:]: os.remove(path)
    return "Chr %s up to %s: bytes %s to %s of the remote file (%.2f GB, %d pieces), with its header (%s bytes) and end marker" % (chromosome, format(STRETCH_END, ","), format(first, ","), format(last, ","), (last - first + 1) / 1e9, len(jobs) - 1, format(header_end, ","))


def openReads():
    return pysam.AlignmentFile(LOCAL_READS, "rc")


def closeReads(reads):                                                                 # closing a remote file fails with "Illegal seek" in pysam 0.24; nothing was written to it, so that is harmless
    try: reads.close()
    except OSError: pass


def referencePath(chromosome):
    """Where htslib cached the chromosome's sequence (it fetches it by checksum the first time reads are decoded there)."""
    reads = openRemote()
    checksum = [s["M5"] for s in reads.header.to_dict()["SQ"] if s["SN"] == chromosome][0]
    path = os.path.join(LOCAL, "ref_cache", checksum[:2], checksum[2:4], checksum[4:])
    if not os.path.exists(path): list(reads.fetch(chromosome, 20000000, 20000010))
    closeReads(reads)
    return path


def referenceOf(path):
    with open(path, "rb") as handle: return handle.read().decode("ascii").upper()


# ---- Step 3. The reads over one indel ---------------------------------------------------------------------------------------------------
def classRead(read, reference, kind, length, first, last, position):
    """One read that covers the base before the indel: what it shows there, and how much of it lies on each side of the window."""
    at, gaps = read.reference_start, []                                                # at: 0-based reference position of the next placed base
    cigar = read.cigartuples
    for operation, n in cigar:
        if operation in (0, 7, 8): at += n
        elif operation == 2: gaps.append(("deletion", at, n)); at += n                 # the base before the gap is 1-based position `at`
        elif operation == 1: gaps.append(("insertion", at, n))
        elif operation == 3: at += n
    shows = "no gap"
    for gap_kind, before, n in gaps:
        if first <= before <= last:
            if gap_kind == kind and n == length: shows = "shows the indel"; break
            shows = "another gap here"
    if kind == "SNP":                                                                  # the base the read has at the place
        base = [read.query_sequence[query_at] for query_at, reference_at in read.get_aligned_pairs(matches_only=True) if reference_at == position - 1]
        shows = "another gap here" if not base else "shows the variant" if base[0] == length else "reference" if base[0] == reference[position - 1] else "another base"
    left_clip = cigar[0][1] if cigar[0][0] == 4 else 0
    right_clip = cigar[-1][1] if cigar[-1][0] == 4 else 0
    sequence, mismatches = read.query_sequence, []
    for query_at, reference_at in read.get_aligned_pairs(matches_only=True):
        if first - BESIDE <= reference_at + 1 <= last + BESIDE and sequence[query_at] != reference[reference_at]: mismatches.append(reference_at + 1)
    return {"start": read.reference_start + 1, "end": read.reference_end, "left_of_window": first - read.reference_start, "right_of_window": read.reference_end - last,
            "left_clip": left_clip, "right_clip": right_clip, "shows": shows, "mismatches": mismatches, "reverse": int(read.is_reverse), "length": read.query_length, "mapq": read.mapping_quality,
            "gaps": ";".join("%s:%d:%d" % (k[0], b, n) for k, b, n in gaps), "sequence": read.query_sequence}


def gatkCounts(calls, names, position, ref, alt):
    """GATK's call and read counts (reference, this allele) for each DBA/2J library at this allele; None where the file has no such record."""
    wanted = step2v.standard(position, ref, alt)
    libraries = [at for at, name in enumerate(names) if "DBA_2J" in name]
    for line in calls.fetch("chr" + CHROMOSOME, max(0, position - 60), position + len(ref) + 60):
        fields = line.rstrip("\n").split("\t")
        for number, record_alt in enumerate(fields[4].split(","), 1):
            if record_alt == "*" or step2v.standard(int(fields[1]), fields[3], record_alt) != wanted: continue
            keys = fields[8].split(":")
            result = []
            for library in libraries:
                parts = fields[9 + library].split(":")
                depths = parts[keys.index("AD")].split(",") if "AD" in keys and len(parts) > keys.index("AD") else []
                result.append((parts[0], int(depths[0]) if len(depths) > number and depths[0].isdigit() else -1, int(depths[number]) if len(depths) > number and depths[number].isdigit() else -1,
                               sum(int(d) for d in depths if d.isdigit()) if depths else -1))
            return result
    return None


def fetchAll(sites, reference, checkpoint_path):
    """Fetches the reads over each place, one place after another on one connection, and writes each result to the checkpoint file at once."""
    names = step2v.sampleNames()
    results = []
    reads = openReads()
    with pysam.TabixFile(BXD_CALLS, index=BXD_INDEX) as calls, open(checkpoint_path, "a", encoding="utf-8") as checkpoint:
        for site in sites:
            kind, length, first, last = site["kind"], site["length"], site["first"], site["last"]
            rows, dropped = [], collections.Counter()
            for attempt in range(TRIES):
                try: fetched = list(reads.fetch(CHROMOSOME, max(0, first - FLANK), last + FLANK))
                except OSError: fetched = []
                if fetched: break
                dropped["a stretch that came back empty and was read again"] += 1
                closeReads(reads); reads = openReads()
            if not fetched: dropped["a stretch with no read after %d tries" % TRIES] += 1
            for read in fetched:
                if read.is_unmapped or read.is_secondary or read.is_duplicate or read.is_qcfail or read.is_supplementary: dropped["flag"] += 1; continue
                if not (read.reference_start < site["position"] <= read.reference_end): continue    # must cover the base before the indel
                if read.mapping_quality < MIN_MAPQ: dropped["mapping quality under %d (kept in the read table, marked)" % MIN_MAPQ] += 1
                rows.append(classRead(read, reference, kind, site["alt"] if kind == "SNP" else length, first, last, site["position"]))
            results.append((site, rows, dict(dropped), gatkCounts(calls, names, site["position"], site["ref"], site["alt"])))
            checkpoint.write(json.dumps({"site": results[-1][0], "rows": results[-1][1], "dropped": results[-1][2], "gatk": results[-1][3]}) + "\n"); checkpoint.flush()
    closeReads(reads)
    return results


def main():
    started = time.time()
    os.makedirs(LOCAL, exist_ok=True)
    reference_path = referencePath(CHROMOSOME)
    reference = referenceOf(reference_path)
    stretch_words = fetchStretch(CHROMOSOME)
    database = sqlite3.connect("file:%s?mode=ro" % DATABASE, uri=True)
    database.row_factory = sqlite3.Row
    rows = database.execute("SELECT id, position, ref, alt, call_B, call_D, call_before_fill, call_d_source, depth_D, bxd_strains, bxd_d_samples, bxd_d_homozygous, bxd_d_heterozygous, "
                            "repeat_class, repeat_unit, repeat_copies FROM variant WHERE chromosome = ? AND kind = 'indel' ORDER BY position", (CHROMOSOME,)).fetchall()
    new_rows = database.execute("SELECT id, position, ref, alt, kind, repeat_class, repeat_unit, repeat_copies, d_samples, d_homozygous, d_heterozygous FROM bxd_variant WHERE chromosome = ? AND near_variant_id IS NULL ORDER BY position", (CHROMOSOME,)).fetchall()
    snp_rows = database.execute("SELECT id, position, ref, alt, call_B, call_D, depth_D, bxd_d_samples, bxd_d_homozygous, bxd_d_heterozygous FROM variant WHERE chromosome = ? AND kind = 'SNP' AND bxd_strains = 'D' AND call_d_source IS NULL "
                                "AND depth_D >= ? AND length(call_D) = 1 AND call_D != call_B ORDER BY position", (CHROMOSOME, MIN_DEPTH)).fetchall()
    database.close()

    # Step 2: every indel DBA/2J is called with, its window and the state of its call in the callset (before the strains set any)
    pools, tally = collections.defaultdict(list), collections.Counter()
    for row in rows:
        before = row["call_before_fill"] or ""
        original = [part[2:] for part in before.split(";") if part.startswith("D:")]    # DBA/2J's call in the callset, where a later step changed it
        call_d = original[0] if original else (row["call_D"] or "")
        state = step2v.D_STATES[step2v.stateOfD(call_d, row["call_B"] or "")]
        if state not in ("sure, differs from B", "two alleles"): continue
        alleles = [allele for allele in call_d.replace("?", "").split("/") if allele and allele != row["ref"]]
        if len(alleles) != 1: continue                                                 # two different non-reference alleles: left out
        found = window(reference, row["position"], row["ref"], alleles[0])
        if found is None: continue
        kind, length, first, last = found
        in_repeat = row["repeat_class"] in ("STR", "VNTR")
        tally[(state, in_repeat, min(last - first - (length if kind == "deletion" else 0), 60), row["bxd_strains"] or "")] += 1
        if row["bxd_strains"] == "D" and (row["depth_D"] or 0) >= MIN_DEPTH and last < SAMPLE_END:
            name = "%s, %s" % ("two alleles" if state == "two alleles" else "sure", "in a repeat" if in_repeat else "not in a repeat")
            pools[name].append({"set": name, "id": row["id"], "position": step2v.standard(row["position"], row["ref"], alleles[0])[0], "ref": step2v.standard(row["position"], row["ref"], alleles[0])[1],
                                "alt": step2v.standard(row["position"], row["ref"], alleles[0])[2], "kind": kind, "length": length, "first": first, "last": last,
                                "window_bp": last - first - (length if kind == "deletion" else 0), "depth_D": row["depth_D"], "repeat_class": row["repeat_class"] or "", "repeat_unit": row["repeat_unit"] or "",
                                "repeat_copies": row["repeat_copies"] or "", "bxd_d_samples": row["bxd_d_samples"], "bxd_d_homozygous": row["bxd_d_homozygous"], "bxd_d_heterozygous": row["bxd_d_heterozygous"]})
    def place(name, row_id, position, ref, alt, kind, length, first, last, depth, repeat, samples):               # one indel or SNP to fetch reads for
        return {"set": name, "id": row_id, "position": position, "ref": ref, "alt": alt, "kind": kind, "length": length, "first": first, "last": last, "window_bp": last - first - (length if kind == "deletion" else 0),
                "depth_D": depth, "repeat_class": repeat[0] or "", "repeat_unit": repeat[1] or "", "repeat_copies": repeat[2] or "", "bxd_d_samples": samples[0], "bxd_d_homozygous": samples[1], "bxd_d_heterozygous": samples[2]}
    for row in new_rows:                                                               # added after the trial: the variants the strains added
        if row["position"] >= SAMPLE_END - 100: continue
        position, ref, alt = step2v.standard(row["position"], row["ref"], row["alt"])
        samples, repeat = (row["d_samples"], row["d_homozygous"], row["d_heterozygous"]), (row["repeat_class"], row["repeat_unit"], row["repeat_copies"])
        if row["kind"] == "SNP": pools["SNP, not in the callset"].append(place("SNP, not in the callset", -row["id"], position, ref, alt, "SNP", 0, position, position, "", repeat, samples))
        else:
            found = window(reference, position, ref, alt)
            if found: pools["indel, not in the callset"].append(place("indel, not in the callset", -row["id"], position, ref, alt, found[0], found[1], found[2], found[3], "", repeat, samples))
    for row in snp_rows:
        if row["position"] >= SAMPLE_END: continue
        pools["SNP, sure"].append(place("SNP, sure", row["id"], row["position"], row["ref"], row["call_D"], "SNP", 0, row["position"], row["position"], row["depth_D"], ("", "", ""),
                                       (row["bxd_d_samples"], row["bxd_d_homozygous"], row["bxd_d_heterozygous"])))
    with open(WINDOWS.replace(".tsv", "_trial.tsv") if TRIAL else WINDOWS, "w", encoding="utf-8") as out:
        out.write("call_of_dba2j_in_callset\tin_tandem_repeat\twindow_bp\tverdict_of_bxd_strains\tindels\n")
        for (state, in_repeat, bp, verdict), n in sorted(tally.items()): out.write("%s\t%d\t%d\t%s\t%d\n" % (state, in_repeat, bp, verdict, n))

    # Step 1: the samples
    random_source = random.Random(SEED)
    sampled = []
    for name, wanted in SETS.items():
        pool = sorted(pools[name], key=lambda site: site["id"])
        sampled += random_source.sample(pool, min(TRIAL or wanted, len(pool)))
    random_source.shuffle(sampled)                                                     # fetched in random order, so that an interrupted run still holds a fair sample

    # Steps 3 and 4: first what an earlier, interrupted run already read from the local file, then the rest
    checkpoint_path = os.path.join(LOCAL, "checkpoint%s.jsonl" % ("_trial" if TRIAL else ""))
    remote_path = os.path.join(LOCAL, "checkpoint_remote.jsonl")                       # the places an earlier run fetched one by one from the remote file
    if os.path.exists(checkpoint_path) and not os.path.exists(remote_path) and not os.path.exists(checkpoint_path + ".local"): os.rename(checkpoint_path, remote_path)
    open(checkpoint_path + ".local", "a").close()                                      # marks the checkpoint file as one written from the local file
    done = {}
    if os.path.exists(checkpoint_path):
        with open(checkpoint_path, encoding="utf-8") as handle:
            for line in handle:
                if line.endswith("\n"): item = json.loads(line); done[item["site"]["id"]] = (item["site"], item["rows"], item["dropped"], [tuple(library) for library in item["gatk"]] if item["gatk"] else None)
    wanted_ids = {site["id"] for site in sampled}
    results = [done[site_id] for site_id in done if site_id in wanted_ids]
    results += fetchAll([site for site in sampled if site["id"] not in done], reference, checkpoint_path)
    check_words = "no place had been fetched from the remote file one by one"
    if os.path.exists(remote_path):                                                    # the check: the local file must give the same reads as the remote file gave
        with open(remote_path, encoding="utf-8") as handle: earlier = [json.loads(line) for line in handle if line.endswith("\n")]
        earlier = [item for item in earlier if item["site"]["last"] < SAMPLE_END]       # those inside the downloaded stretch
        again = fetchAll([item["site"] for item in earlier], reference, os.devnull)
        key = lambda rows: sorted((row["start"], row["end"], row["mapq"], row["shows"], row["sequence"]) for row in rows)
        same = sum(1 for item, (_site, rows, _dropped, _gatk) in zip(earlier, again) if key(item["rows"]) == key(rows))
        check_words = "%d places inside the stretch had been fetched one by one from the remote file; the local file gives exactly the same reads at %d of them" % (len(earlier), same)
    results.sort(key=lambda item: item[0]["position"])
    suffix = "_trial" if TRIAL else ""
    dropped_all, by_set = collections.Counter(), collections.defaultdict(collections.Counter)
    with open(SITES.replace(".tsv", suffix + ".tsv"), "w", encoding="utf-8") as sites_out, gzip.open(READ_TABLE.replace(".tsv.gz", suffix + ".tsv.gz"), "wt", compresslevel=6) as reads_out:
        sites_out.write("set\tid\tposition\tref\talt\tkind\tlength_bp\twindow_first\twindow_last\twindow_bp\trepeat_class\trepeat_unit\trepeat_copies\tdepth_in_callset\tbxd_d_samples\tbxd_d_homozygous\tbxd_d_heterozygous\t"
                        "reads\treads_show_variant\treads_another_gap_or_base\treads_no_gap_or_reference\treads_mapq_under_30\treads_mapq_under_30_show_variant\tgatk_library_1_call\tgatk_library_1_reference_reads\tgatk_library_1_variant_reads\tgatk_library_1_all_reads\t"
                        "gatk_library_2_call\tgatk_library_2_reference_reads\tgatk_library_2_variant_reads\tgatk_library_2_all_reads\n")
        reads_out.write("id\tread_start\tread_end\tread_length\tmapping_quality\treverse\tleft_clip\tright_clip\tbases_left_of_window\tbases_right_of_window\tshows\tmismatches_at\tgaps\n")
        for site, rows_here, dropped, gatk in results:
            dropped_all.update(dropped)
            good = [row for row in rows_here if row["mapq"] >= MIN_MAPQ]
            low = [row for row in rows_here if row["mapq"] < MIN_MAPQ]
            shows = collections.Counter("shows" if row["shows"] in ("shows the indel", "shows the variant") else "other" if row["shows"] in ("another gap here", "another base") else "not" for row in good)
            low_shows = sum(1 for row in low if row["shows"] in ("shows the indel", "shows the variant"))
            by_set[site["set"]].update(shows); by_set[site["set"]]["indels"] += 1; by_set[site["set"]]["low"] += len(low); by_set[site["set"]]["low shows"] += low_shows
            if len(good) <= 10: by_set[site["set"]]["sites with 10 or fewer good reads"] += 1
            gatk_text = "\t".join("%s\t%d\t%d\t%d" % library for library in gatk) if gatk else "\t".join([""] * 8)
            sites_out.write("%s\t%d\t%d\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%s\n" % (
                site["set"], site["id"], site["position"], site["ref"][:60], site["alt"][:60], site["kind"], site["length"], site["first"], site["last"], site["window_bp"], site["repeat_class"], site["repeat_unit"],
                site["repeat_copies"], site["depth_D"], site["bxd_d_samples"], site["bxd_d_homozygous"], site["bxd_d_heterozygous"], len(good), shows["shows"], shows["other"], shows["not"], len(low), low_shows, gatk_text))
            for row in rows_here:
                reads_out.write("%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\t%s\n" % (site["id"], row["start"], row["end"], row["length"], row["mapq"], row["reverse"], row["left_clip"], row["right_clip"], row["left_of_window"],
                                row["right_of_window"], row["shows"], ";".join(map(str, row["mismatches"])), row["gaps"]))

    lines = ["10_reads_at_doubtful_indels.py, run %s on %s (%s, Python %s, pysam %s), %.0f seconds%s" % (
        datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.platform(), platform.python_version(), pysam.__version__, time.time() - started, "; TRIAL" if TRIAL else ""),
        "Descriptive and exploratory. What was expected is in the header of the code, written before the reads were looked at; three sets were added after a trial (see there).", "",
        "The reads: %s." % stretch_words, "The check: %s." % check_words, "",
        "Chr %s: %s indels at which DBA/2J is called with one allele that differs from the reference (sure, or beside the reference as a second allele)." % (CHROMOSOME, format(sum(tally.values()), ",")),
        "Places in each pool (Chr %s up to %s; strains' verdict D; depth %d or more in the callset, where it lists the place) and sampled (seed %d):" % (CHROMOSOME, format(SAMPLE_END, ","), MIN_DEPTH, SEED)]
    for name in SETS: lines.append("  %-32s pool %7s   sampled %4d" % (name, format(len(pools[name]), ","), by_set[name]["indels"]))
    lines += ["", "Sanger DBA/2J reads over the sampled places (covering the base before the indel, or the SNP). Shares are of the reads with mapping quality %d or more:" % MIN_MAPQ,
              "  %-32s %8s %18s %18s %22s %14s %16s %22s" % ("set", "reads", "show the variant", "another gap/base", "no gap, or reference", "quality < %d" % MIN_MAPQ, "of those, show it", "places with <= 10 reads")]
    for name in SETS:
        c = by_set[name]; total = max(c["shows"] + c["other"] + c["not"], 1)
        lines.append("  %-32s %8s %9s (%5.1f%%) %9s (%5.1f%%) %13s (%5.1f%%) %6s (%4.1f%%) %16s %22d" % (name, format(total, ","), format(c["shows"], ","), 100.0 * c["shows"] / total,
                     format(c["other"], ","), 100.0 * c["other"] / total, format(c["not"], ","), 100.0 * c["not"] / total, format(c["low"], ","), 100.0 * c["low"] / max(total + c["low"], 1), format(c["low shows"], ","),
                     c["sites with 10 or fewer good reads"]))
    lines += ["", "Reads left out: " + (", ".join("%s %s" % (what, format(n, ",")) for what, n in sorted(dropped_all.items())) or "none")]
    with open(RUN_RECORD.replace(".txt", suffix + ".txt"), "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
