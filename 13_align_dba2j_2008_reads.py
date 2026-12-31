#
# 13_align_dba2j_2008_reads.py - Place the Illumina reads of Rob Williams's DBA/2J mouse (Wang et al. 2016) on mm10, with gaps
#
# Written by Claude (Fable 5.2) for Rob Williams, 29 December 2026. A tool step: it places reads and counts nothing.
# The count of alleles in these reads is step 13a, whose plan is written and committed before any read is scored.
#
#   Why. Step 12a compared the SNP calls of 2011 with database 5.18. They carry only 14% of the SNPs that the BXD strains
#   added, and step 12b showed why that says little: the programs of 2011 placed reads without gaps and with two mismatches
#   at most, so they lost SNPs beside indels and in clusters, which is where those SNPs lie. The reads themselves can answer,
#   if they are placed by a program that allows gaps. Rob Williams, 29 December 2026: "use Metis to count to your heart
#   core's content."
#
#   The reads. 16 Illumina runs of two F224 females of the DBA/2J foundation stock (SRA009489; step 11 fetches them and
#   checks each file against ENA's MD5): paired reads of 100 bases, 161 Gb, about 59 times the genome.
#
#   The aligner. minimap2 2.31 (Li 2018, Bioinformatics 34:3094), preset sr for short reads, built from the source of its
#   release on GitHub (minimap2-2.31.tar.bz2, SHA-256 in TARBALL_SHA256) in data/local/tools. Neither bwa nor samtools is on
#   this machine; sorting and indexing use the samtools code inside pysam. minimap2 is not the aligner behind the Sanger
#   sample (bwa mem), which is no loss: step 13a scores each read against both sequences and does not trust its placement.
#
#   The reference. The primary assembly of GRCm38 (mm10): Chr 1 to 19, X, Y, the mitochondrion and the 44 unlocalized and
#   unplaced contigs, 66 sequences. The 74 patches and 99 alternate loci of GRCm38.p6 are left out: a read would be torn
#   between a patch and its chromosome. Chromosomes are named as in the database (1 to 19, X, Y, MT).
#
#   The steps:
#     1. Write the reference and its index, once. Each chromosome's length is checked against the sequence used in step 2y.
#     2. For each run whose two files are on the drive with step 11's checksum mark: minimap2, then sort by position, index,
#        and count what was placed. Runs still being fetched are waited for; the step ends when all 16 are placed, or when
#        no fetch is running and a file is missing.
#
# Reads:   <READS>/<run>_1.fastq.gz and _2.fastq.gz ; data/local/grcm38_ncbi/GCF_000001635.26_GRCm38.p6_genomic.fna.gz
# Writes (not in git):  <ALIGNED>/<run>.bam and .bai ; data/local/grcm38_ncbi/GRCm38_primary.fa and GRCm38_primary_sr.mmi
# Writes (in git):      UMHET3/variant_browser/dba2j_2008_alignment_run_info.txt
# Run from the top of the repository:   caffeinate -i nice -n 10 .venv/bin/python -I UMHET3/variant_browser/13_align_dba2j_2008_reads.py
#
import datetime, gzip, os, platform, re, subprocess, sys, time

# ---- Settings ----------------------------------------------------------------------------------------------------------------------------
MINIMAP2 = "data/local/tools/minimap2_2.31/minimap2-2.31/minimap2"
TARBALL_SHA256 = "c1351de6319c123369c2f4f37ba0ccf18c7ace47e2b1c0a35e30056b4a3bd9c9"         # of minimap2-2.31.tar.bz2, as fetched from github.com/lh3/minimap2/releases on 29 December 2026
GENOME_GZ = "data/local/grcm38_ncbi/GCF_000001635.26_GRCm38.p6_genomic.fna.gz"            # NCBI's file; its MD5 was checked in step 2y
REFERENCE = "data/local/grcm38_ncbi/GRCm38_primary.fa"
INDEX = "data/local/grcm38_ncbi/GRCm38_primary_sr.mmi"
CHECKED = "data/local/grcm38_ncbi/chr%s.txt"                                              # step 2y: each matches the checksum in the Sanger file's header
DRIVE = "/Volumes/SANDISK SSD/DBA2J_2008_reads_SRA009489"
READS = DRIVE + "/illumina"
ALIGNED = DRIVE + "/aligned_GRCm38"
SCRATCH = "data/local/dba2j_2008_sort_scratch"                                            # the sorter's temporary files, on the internal disk
RUNS = [("SRR030723", "0904"), ("SRR030724", "0904"), ("SRR030725", "0904"), ("SRR030726", "0904"), ("SRR030727", "0904"), ("SRR030728", "0904"),
        ("SRR031081", "0906"), ("SRR031082", "0906"), ("SRR031083", "0906"), ("SRR031084", "0906"), ("SRR031085", "0906"), ("SRR031086", "0906"),
        ("SRR090423", "1211"), ("SRR090424", "1211"), ("SRR090425", "1211"), ("SRR090426", "1211")]   # run, library; ENA's report for SRP001135
THREADS = 8                                                                               # for minimap2; the machine has 18 cores. 12 for the first 13 runs; 8 for the last 3 (30 December 2026), beside another job
SORT_THREADS, SORT_MEMORY = 3, "2G"
WAIT_SECONDS = 120
FETCH = "11_fetch_dba2j_2008_reads"                                                       # the step that brings the files; while it runs, missing files are waited for
RUN_RECORD = "UMHET3/variant_browser/dba2j_2008_alignment_run_info.txt"
NAMES = {"NC_0000%02d" % (66 + n): str(n) for n in range(1, 20)}; NAMES.update({"NC_000086": "X", "NC_000087": "Y", "NC_005089": "MT"})


def writeReference():
    """Writes the primary assembly with the database's chromosome names. Returns {name: length}."""
    lengths, name, keep = {}, None, False
    with gzip.open(GENOME_GZ, "rt", encoding="ascii") as handle, open(REFERENCE + ".part", "w", encoding="ascii") as out:
        for line in handle:
            if line.startswith(">"):
                accession = line[1:].split()[0]
                keep = ("C57BL/6J" in line and "patch" not in line and "alternate locus" not in line) or accession.startswith("NC_005089")
                name = NAMES.get(accession.split(".")[0], accession)
                if keep: out.write(">%s\n" % name); lengths[name] = 0
            elif keep:
                out.write(line); lengths[name] += len(line) - 1
    for chromosome in [str(n) for n in range(1, 20)] + ["X"]:
        assert lengths[chromosome] == os.path.getsize(CHECKED % chromosome), "Chr %s is not as long as the sequence checked in step 2y" % chromosome
    os.replace(REFERENCE + ".part", REFERENCE)
    return lengths


def placed(run):
    """The files of a run are on the drive, each with its checksum mark."""
    return all(os.path.exists("%s/%s_%d.fastq.gz%s" % (READS, run, mate, mark)) for mate in (1, 2) for mark in ("", ".md5_ok"))


def align(run, library):
    """minimap2, then sort and index. Returns the counts of pysam's flagstat and the minutes it took."""
    started = time.time()
    bam = "%s/%s.bam" % (ALIGNED, run)
    group = "@RG\\tID:%s\\tSM:DBA2J_F224_2008\\tLB:%s\\tPL:ILLUMINA\\tPU:%s" % (run, library, run)
    with open("%s/%s.minimap2.log" % (ALIGNED, run), "wb") as log:
        aligner = subprocess.Popen([MINIMAP2, "-ax", "sr", "--secondary=no", "-t", str(THREADS), "-R", group, INDEX, "%s/%s_1.fastq.gz" % (READS, run), "%s/%s_2.fastq.gz" % (READS, run)], stdout=subprocess.PIPE, stderr=log)
        sorter = subprocess.Popen([sys.executable, "-I", "-c", "import pysam, sys; pysam.sort('-@', sys.argv[1], '-m', sys.argv[2], '-T', sys.argv[3], '-o', sys.argv[4], '-')",
                                   str(SORT_THREADS), SORT_MEMORY, "%s/%s" % (SCRATCH, run), bam + ".part"], stdin=aligner.stdout)
        aligner.stdout.close()
        assert sorter.wait() == 0 and aligner.wait() == 0, "minimap2 or the sorter failed on %s; see %s/%s.minimap2.log" % (run, ALIGNED, run)
    os.replace(bam + ".part", bam)
    import pysam
    pysam.index(bam)
    counts = {}
    for line in pysam.flagstat(bam).split("\n"):
        found = re.match(r"(\d+) \+ \d+ (in total|primary$|mapped \(|properly paired|supplementary|primary mapped)", line)
        if found: counts[found.group(2).strip(" (")] = int(found.group(1))
    with open(bam + ".done", "w", encoding="utf-8") as out: out.write(repr(counts) + "\n")
    return counts, (time.time() - started) / 60


def main():
    started = time.time()
    os.makedirs(ALIGNED, exist_ok=True); os.makedirs(SCRATCH, exist_ok=True)
    version = subprocess.run([MINIMAP2, "--version"], capture_output=True, text=True).stdout.strip()
    lines = ["13_align_dba2j_2008_reads.py, started %s on %s (%s, Python %s)" % (datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.platform(), platform.python_version()),
             "The Illumina reads of the DBA/2J mouse of Wang et al. 2016 (SRA009489), placed on the primary assembly of GRCm38 by minimap2 %s, preset sr, %d threads." % (version, THREADS),
             "The source of minimap2: minimap2-2.31.tar.bz2 from github.com/lh3/minimap2/releases, SHA-256 %s." % TARBALL_SHA256, ""]

    # ---- Step 1: the reference and its index ----
    if not os.path.exists(REFERENCE):
        lengths = writeReference()
        lines.append("Reference written: %d sequences, %s bases; Chr 1 to 19 and X are as long as the sequences checked in step 2y." % (len(lengths), format(sum(lengths.values()), ",")))
    else: lines.append("Reference: the file of an earlier run was used.")
    if not os.path.exists(INDEX):
        subprocess.run([MINIMAP2, "-x", "sr", "-t", str(THREADS), "-d", INDEX + ".part", REFERENCE], check=True, stderr=subprocess.DEVNULL)
        os.replace(INDEX + ".part", INDEX)
        lines.append("Index written: %.1f GB, %.0f minutes from the start." % (os.path.getsize(INDEX) / 1e9, (time.time() - started) / 60))
    else: lines.append("Index: the file of an earlier run was used.")
    print("\n".join(lines), flush=True)

    # ---- Step 2: the runs, as they arrive ----
    lines += ["", "%-10s %-8s %14s %10s %16s %9s" % ("run", "library", "reads", "placed", "properly paired", "minutes")]
    results, waiting = {}, list(RUNS)
    while waiting:
        ready = [(run, library) for run, library in waiting if placed(run)]
        if not ready:
            fetching = subprocess.run(["pgrep", "-f", FETCH], capture_output=True, text=True).stdout.strip()
            if not fetching:
                lines += ["", "STOPPED: no fetch is running and these runs are not on the drive with their checksum marks: " + ", ".join(run for run, _l in waiting)]
                break
            time.sleep(WAIT_SECONDS); continue
        run, library = ready[0]; waiting.remove((run, library))
        if os.path.exists("%s/%s.bam.done" % (ALIGNED, run)):
            counts, minutes = eval(open("%s/%s.bam.done" % (ALIGNED, run)).read()), 0.0
        else: counts, minutes = align(run, library)
        results[run] = counts
        lines.append("%-10s %-8s %14s %9.2f%% %15.2f%% %9.0f" % (run, library, format(counts["primary"], ","), 100.0 * counts["primary mapped"] / counts["primary"], 100.0 * counts["properly paired"] / counts["primary"], minutes))
        print(lines[-1], flush=True)
        with open(RUN_RECORD, "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    reads = sum(c["primary"] for c in results.values()); mapped = sum(c["primary mapped"] for c in results.values())
    lines += ["", "%d of %d runs placed: %s reads, %.2f%% placed, about %.0f times the genome (100 bases a read, 2.73 Gb). %.1f hours." % (len(results), len(RUNS), format(reads, ","), 100.0 * mapped / max(reads, 1), mapped * 100 / 2.73e9, (time.time() - started) / 3600)]
    with open(RUN_RECORD, "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    print(lines[-1])
    if len(results) < len(RUNS): sys.exit(1)


if __name__ == "__main__":
    main()
