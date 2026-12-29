"""Whose DNA is in each Nanopore barcode: an F1 parent, or a UM-HET3 animal?

The question
    Mike MacArthur's drive (received 28 December 2026) holds Nanopore reads of
    mouse embryonic fibroblast (MEF) lines in the folder "HET3 MEFs Nanopore".
    The run sheets name no samples, only barcodes. Rob Williams, 28 December
    2026: "I do not know for sure if these are the F1s or the UM-HET3 ONT data.
    By label, they are UM-HET3."

The model
    The four founders are C (BALB/cByJ), B (C57BL/6J), H (C3H/HeJ) and
    D (DBA/2J). A founder-private SNP is one where one founder has a base that
    the other three lack. At the private SNPs of founder X, the share of reads
    that show X's base estimates the share of X's haplotype in the sample:

        a UM-HET3 animal (mother C x B, father H x D)   C, B, H, D each near 1/4
        the mothers' line, CByB6F1                       C and B near 1/2, H and D near 0
        the fathers' line, C3D2F1                        H and D near 1/2, C and B near 0

    Within one animal the share is all or nothing along a chromosome: where its
    maternal chromosome is C, the C share is 1/2 and the B share 0. So the
    shares in 10 Mb bins are a fingerprint of the animal. Two barcodes with the
    same fingerprint are the same line, and a pool of many animals has no
    fingerprint (every bin near 1/4).

    Sex comes from depth: reads on Chr X per base over reads on the autosomes
    per base is near 1 in a female and near 1/2 in a male.

The plan (Claude, 28 December 2026, written before any read was counted)
    1. Private SNPs come from the founder variant database, version 5.14 on
       GRCm39: confident SNPs, one base each, outside duplications, where
       GRCm39 has C57BL/6J's base.
    2. Reads come from the drive's own alignments (minimap2 on GRCm39, made by
       guppy 6.5.7). Primary alignments with mapping quality of 20 or more and
       bases with quality of 10 or more are counted.
    3. Verdict for a barcode with at least MIN_OBSERVATIONS bases counted for
       each founder, from the autosomes:
         "UM-HET3"   every founder's share is between 0.10 and 0.40
         "CByB6F1"   C and B each 0.35 or more, H and D each 0.05 or less
         "C3D2F1"    H and D each 0.35 or more, C and B each 0.05 or less
         "other"     anything else
    4. Two barcodes are called the same line when their fingerprints correlate
       at SAME_LINE_R or more.

    This is a first look, and the unit is the barcode. Nothing here is a test
    of a hypothesis about lifespan.

Run from anywhere:  .venv/bin/python UMHET3/macarthur_drive/1_founder_alleles_in_nanopore_reads.py
"""

import glob
import os
import sqlite3
import sys
import time
from multiprocessing import Pool

import numpy
import pysam

# ---------------------------------------------------------------- settings
REPOSITORY = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.14_mm39.sqlite"
WORKING_SET = "data/local/UMHET3_MacArthur_drive_2026-12-28"
READS = WORKING_SET + "/HET3_MEFs_Nanopore"
MARKER_CACHE = WORKING_SET + "/derived/founder_private_snps_v5.14_mm39.npz"
OUT = "UMHET3/macarthur_drive"

FOUNDERS = ("C", "B", "H", "D")
PATTERN_OF_PRIVATE_SNP = {"0111": 0, "0100": 1, "0010": 2, "0001": 3}  # digits are C, B, H, D
AUTOSOMES = [str(n) for n in range(1, 20)]
CHROMOSOMES = AUTOSOMES + ["X"]
# RefSeq names of GRCm39 without their version: NC_000067 is Chr 1 (as NC_000067.7), Chr 2 is NC_000068.8
REFSEQ_ACCESSION = {f"NC_{66 + n:06d}": str(n) for n in range(1, 20)}
REFSEQ_ACCESSION["NC_000086"] = "X"

BIN_MB = 10
MIN_MAPPING_QUALITY = 20
MIN_BASE_QUALITY = 10
MIN_OBSERVATIONS = 2000  # bases counted per founder before a verdict is given
MIN_BIN_OBSERVATIONS = 60  # bases counted in a bin before it joins a fingerprint
SAME_LINE_R = 0.80
PROCESSES = 8  # of Metis's 18 cores; the job runs at low priority

# CIGAR operations: M I D N S H P = X
REFERENCE_CONSUMED = numpy.array([1, 0, 1, 1, 0, 0, 0, 1, 1], dtype=bool)
QUERY_CONSUMED = numpy.array([1, 1, 0, 0, 1, 0, 0, 1, 1], dtype=bool)
ALIGNED_BLOCK = numpy.array([1, 0, 0, 0, 0, 0, 0, 1, 1], dtype=bool)


# ------------------------------------------- step 1: founder-private SNPs
def load_private_snps():
    """Positions (0-based), X's base, the others' base, the founder and the bin."""
    if not os.path.exists(MARKER_CACHE):
        connection = sqlite3.connect(f"file:{DATABASE}?mode=ro", uri=True)
        rows = connection.execute(
            "SELECT chromosome, position, call_C, call_B, call_H, call_D, pattern FROM variant "
            "WHERE kind = 'SNP' AND confident = 1 AND COALESCE(in_duplication, 0) = 0 "
            "AND grcm39_differs = 0 AND length(ref) = 1 AND length(alt) = 1 "
            "AND pattern IN ('0111', '0100', '0010', '0001')"
        )
        columns = {c: ([], [], [], []) for c in CHROMOSOMES}
        for chromosome, position, call_c, call_b, call_h, call_d, pattern in rows:
            if chromosome not in columns:
                continue
            calls = (call_c, call_b, call_h, call_d)
            if any(call not in ("A", "C", "G", "T") for call in calls):
                continue
            founder = PATTERN_OF_PRIVATE_SNP[pattern]
            own = calls[founder]
            other = calls[1] if founder == 0 else calls[0]
            if own == other:
                continue
            store = columns[chromosome]
            store[0].append(position - 1)
            store[1].append(ord(own))
            store[2].append(ord(other))
            store[3].append(founder)
        connection.close()
        arrays = {}
        for chromosome, (position, own, other, founder) in columns.items():
            order = numpy.argsort(numpy.array(position, dtype=numpy.int64), kind="stable")
            arrays[f"position_{chromosome}"] = numpy.array(position, dtype=numpy.int64)[order]
            arrays[f"own_{chromosome}"] = numpy.array(own, dtype=numpy.uint8)[order]
            arrays[f"other_{chromosome}"] = numpy.array(other, dtype=numpy.uint8)[order]
            arrays[f"founder_{chromosome}"] = numpy.array(founder, dtype=numpy.int64)[order]
        os.makedirs(os.path.dirname(MARKER_CACHE), exist_ok=True)
        numpy.savez(MARKER_CACHE, **arrays)
    return dict(numpy.load(MARKER_CACHE))


def lay_out_bins(snps):
    """Give every 10 Mb bin of every chromosome one row number."""
    first_bin, labels = {}, []
    for chromosome in CHROMOSOMES:
        first_bin[chromosome] = len(labels)
        bins = int(snps[f"position_{chromosome}"].max() // (BIN_MB * 1_000_000)) + 1
        labels += [(chromosome, b * BIN_MB) for b in range(bins)]
    return first_bin, labels


# ----------------------------------------------- step 2: count the reads
def start_worker():
    global SNPS, FIRST_BIN, BIN_LABELS
    SNPS = load_private_snps()
    FIRST_BIN, BIN_LABELS = lay_out_bins(SNPS)
    pysam.set_verbosity(0)


def count_file(task):
    """Count own and other bases at private SNPs in one BAM file."""
    sample, path = task
    counts = numpy.zeros(len(BIN_LABELS) * 8, dtype=numpy.int64)
    reads = 0
    aligned = {"autosomes": 0, "X": 0}
    with pysam.AlignmentFile(path, "rb") as bam:
        chromosome_of = {name: REFSEQ_ACCESSION.get(name.split(".")[0]) for name in bam.references}
        for read in bam:
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < MIN_MAPPING_QUALITY:
                continue
            chromosome = chromosome_of[read.reference_name]
            if chromosome is None:
                continue
            reads += 1
            aligned["X" if chromosome == "X" else "autosomes"] += read.reference_length
            positions = SNPS[f"position_{chromosome}"]
            low = numpy.searchsorted(positions, read.reference_start)
            high = numpy.searchsorted(positions, read.reference_end)
            if high == low or read.query_qualities is None:
                continue
            cigar = numpy.array(read.cigartuples, dtype=numpy.int64)
            operation, length = cigar[:, 0], cigar[:, 1]
            on_reference = numpy.where(REFERENCE_CONSUMED[operation], length, 0)
            on_query = numpy.where(QUERY_CONSUMED[operation], length, 0)
            reference_start = read.reference_start + numpy.cumsum(on_reference) - on_reference
            query_start = numpy.cumsum(on_query) - on_query
            block = ALIGNED_BLOCK[operation]
            block_reference, block_query, block_length = reference_start[block], query_start[block], length[block]
            if block_reference.size == 0:
                continue
            site = positions[low:high]
            which = numpy.searchsorted(block_reference, site, side="right") - 1
            offset = site - block_reference[which]
            covered = (which >= 0) & (offset < block_length[which])
            query_position = (block_query[which] + offset)[covered]
            index = numpy.arange(low, high)[covered]
            base = numpy.frombuffer(read.query_sequence.encode("ascii"), dtype=numpy.uint8)[query_position]
            quality = numpy.frombuffer(read.query_qualities, dtype=numpy.uint8)[query_position]
            keep = quality >= MIN_BASE_QUALITY
            index, base = index[keep], base[keep]
            is_own = base == SNPS[f"own_{chromosome}"][index]
            is_other = base == SNPS[f"other_{chromosome}"][index]
            bin_row = FIRST_BIN[chromosome] + positions[index] // (BIN_MB * 1_000_000)
            cell = bin_row * 8 + SNPS[f"founder_{chromosome}"][index] * 2
            counts += numpy.bincount(cell[is_own], minlength=counts.size)
            counts += numpy.bincount(cell[is_other] + 1, minlength=counts.size)
    return sample, counts, reads, aligned["autosomes"], aligned["X"]


def find_files():
    """One task per BAM file; the sample is (library, run, barcode)."""
    tasks = []
    for path in sorted(glob.glob(f"{READS}/*/*/fastq_pass/alignment/*/*/*.bam")):
        parts = path.split(os.sep)
        library, run, barcode = parts[-7], parts[-6], parts[-2]
        tasks.append(((library, run[-8:], barcode), path))
    return tasks


# ------------------------------------------------------ step 3: verdicts
def verdict(share, observations):
    if min(observations) < MIN_OBSERVATIONS:
        return "too few reads"
    c, b, h, d = share
    if all(0.10 <= s <= 0.40 for s in share):
        return "UM-HET3"
    if c >= 0.35 and b >= 0.35 and h <= 0.05 and d <= 0.05:
        return "CByB6F1"
    if h >= 0.35 and d >= 0.35 and c <= 0.05 and b <= 0.05:
        return "C3D2F1"
    return "other"


def fingerprint(table, autosome_rows):
    """Shares of the C base and of the H base in every 10 Mb autosomal bin."""
    values = []
    for founder in (0, 2):
        own = table[autosome_rows, founder, 0].astype(float)
        total = own + table[autosome_rows, founder, 1]
        values.append(numpy.where(total >= MIN_BIN_OBSERVATIONS, own / numpy.maximum(total, 1), numpy.nan))
    return numpy.concatenate(values)


def main():
    os.chdir(REPOSITORY)
    started = time.time()
    snps = load_private_snps()
    first_bin, bin_labels = lay_out_bins(snps)
    autosome_rows = numpy.array([i for i, (chromosome, _) in enumerate(bin_labels) if chromosome != "X"])
    autosome_length = sum(int(snps[f"position_{c}"].max()) for c in AUTOSOMES)
    x_length = int(snps["position_X"].max())
    snp_counts = {
        f: sum(int((snps[f"founder_{c}"] == i).sum()) for c in AUTOSOMES) for i, f in enumerate(FOUNDERS)
    }

    tasks = find_files()
    with pysam.AlignmentFile(tasks[0][1], "rb") as bam:
        present = {name.split(".")[0] for name in bam.references}
    missing = [name for name in REFSEQ_ACCESSION if name not in present]
    if missing:
        sys.exit(f"The alignments lack these reference sequences: {missing}")

    totals = {}
    with Pool(PROCESSES, initializer=start_worker) as pool:
        for sample, counts, reads, on_autosomes, on_x in pool.imap_unordered(count_file, tasks, chunksize=4):
            entry = totals.setdefault(sample, [numpy.zeros(len(bin_labels) * 8, dtype=numpy.int64), 0, 0, 0, 0])
            entry[0] += counts
            entry[1] += reads
            entry[2] += on_autosomes
            entry[3] += on_x
            entry[4] += 1

    # ---------------------------------------------------- step 4: write
    samples = sorted(totals)
    rows, prints = [], {}
    for sample in samples:
        counts, reads, on_autosomes, on_x, files = totals[sample]
        table = counts.reshape(len(bin_labels), 4, 2)
        own = table[autosome_rows, :, 0].sum(axis=0)
        other = table[autosome_rows, :, 1].sum(axis=0)
        observations = own + other
        share = own / numpy.maximum(observations, 1)
        depth = on_autosomes / autosome_length
        x_ratio = (on_x / x_length) / depth if depth > 0 else float("nan")
        call = verdict(share, observations)
        rows.append((sample, files, reads, on_autosomes + on_x, depth, x_ratio, share, observations, call))
        if call != "too few reads":
            prints[sample] = fingerprint(table, autosome_rows)

    with open(f"{OUT}/1_founder_alleles_by_barcode.tsv", "w") as out:
        out.write("# Share of each founder's base at that founder's private SNPs, autosomes, per Nanopore barcode\n")
        out.write("# Source: HET3 MEFs Nanopore on Mike MacArthur's drive; written by 1_founder_alleles_in_nanopore_reads.py\n")
        out.write(
            "library\trun\tbarcode\tbam_files\treads\taligned_Gb\tautosome_depth\tx_to_autosome_depth\t"
            "share_C\tshare_B\tshare_H\tshare_D\tbases_counted_C\tbases_counted_B\tbases_counted_H\tbases_counted_D\tverdict\n"
        )
        for (library, run, barcode), files, reads, aligned, depth, x_ratio, share, observations, call in rows:
            out.write(
                f"{library}\t{run}\t{barcode}\t{files}\t{reads}\t{aligned / 1e9:.3f}\t{depth:.3f}\t{x_ratio:.2f}\t"
                + "\t".join(f"{s:.3f}" for s in share) + "\t" + "\t".join(str(int(o)) for o in observations)
                + f"\t{call}\n"
            )

    with open(f"{OUT}/1_founder_alleles_by_bin.tsv", "w") as out:
        out.write("# Bases counted at founder-private SNPs in 10 Mb bins: the founder's own base, and the other base\n")
        out.write("library\trun\tbarcode\tchromosome\tbin_start_mb\t" + "\t".join(f"{f}_own\t{f}_other" for f in FOUNDERS) + "\n")
        for sample in samples:
            if sample not in prints:
                continue
            table = totals[sample][0].reshape(len(bin_labels), 4, 2)
            for row, (chromosome, start) in enumerate(bin_labels):
                out.write("\t".join(sample) + f"\t{chromosome}\t{start}\t" + "\t".join(str(int(v)) for v in table[row].ravel()) + "\n")

    # Which barcodes are the same line: correlation of fingerprints.
    names = sorted(prints)
    pairs = []
    for i, first in enumerate(names):
        for second in names[i + 1:]:
            both = ~numpy.isnan(prints[first]) & ~numpy.isnan(prints[second])
            if both.sum() < 50:
                continue
            r = numpy.corrcoef(prints[first][both], prints[second][both])[0, 1]
            pairs.append((r, int(both.sum()), first, second))
    with open(f"{OUT}/1_founder_alleles_same_line.tsv", "w") as out:
        out.write("# Correlation of 10 Mb fingerprints (shares of the C base and of the H base) between barcodes\n")
        out.write("library_1\trun_1\tbarcode_1\tlibrary_2\trun_2\tbarcode_2\tbins\tr\tsame_line\n")
        for r, bins, first, second in sorted(pairs, reverse=True):
            out.write("\t".join(first) + "\t" + "\t".join(second) + f"\t{bins}\t{r:.3f}\t{'yes' if r >= SAME_LINE_R else 'no'}\n")

    # Lines: barcodes joined by "same line" pairs.
    line_of = {name: name for name in names}

    def root(name):
        while line_of[name] != name:
            name = line_of[name]
        return name

    for r, _, first, second in pairs:
        if r >= SAME_LINE_R:
            line_of[root(second)] = root(first)
    lines = {}
    for name in names:
        lines.setdefault(root(name), []).append(name)

    verdicts = {}
    for row in rows:
        verdicts[row[-1]] = verdicts.get(row[-1], 0) + 1
    same = [r for r, *_ in pairs if r >= SAME_LINE_R]
    different = [r for r, *_ in pairs if r < SAME_LINE_R]
    with open(f"{OUT}/1_founder_alleles_run_info.txt", "w") as info:
        def say(text=""):
            print(text)
            info.write(text + "\n")

        say("1_founder_alleles_in_nanopore_reads.py")
        say(f"Run on {time.strftime('%Y-%m-%d %H:%M')}, {time.time() - started:.0f} seconds, {PROCESSES} processes")
        say(f"Python {sys.version.split()[0]}, numpy {numpy.__version__}, pysam {pysam.__version__}")
        say(f"Database: {DATABASE}")
        say(f"Reads: {READS} ({len(tasks)} BAM files)")
        say(f"Settings: mapping quality >= {MIN_MAPPING_QUALITY}, base quality >= {MIN_BASE_QUALITY}, bins of {BIN_MB} Mb,")
        say(f"  verdict needs {MIN_OBSERVATIONS} bases per founder, fingerprint bins need {MIN_BIN_OBSERVATIONS}, same line at r >= {SAME_LINE_R}")
        say()
        say("Founder-private SNPs on the autosomes: " + ", ".join(f"{f} {n:,}" for f, n in snp_counts.items()))
        say()
        say(f"Barcodes with reads: {len(rows)}")
        for call, n in sorted(verdicts.items(), key=lambda item: -item[1]):
            say(f"  {call}: {n}")
        say()
        say("library       run       barcode    files    reads  Gb     depth  X:A    C      B      H      D      verdict")
        for (library, run, barcode), files, reads, aligned, depth, x_ratio, share, observations, call in rows:
            if call == "too few reads":
                continue
            say(
                f"{library:13s} {run:9s} {barcode:10s} {files:5d} {reads:8d}  {aligned / 1e9:5.2f}  {depth:5.2f}  {x_ratio:4.2f}   "
                + "  ".join(f"{s:.3f}" for s in share) + f"  {call}"
            )
        say()
        say(f"Pairs of barcodes compared: {len(pairs)}; same line (r >= {SAME_LINE_R}): {len(same)}")
        if same:
            say(f"  r among same-line pairs: {min(same):.3f} to {max(same):.3f}")
        if different:
            say(f"  r among the other pairs: {min(different):.3f} to {max(different):.3f}")
        say(f"Distinct lines: {len(lines)}")
        for number, members in enumerate(sorted(lines.values(), key=lambda m: (-len(m), m)), start=1):
            say(f"  line {number:2d}: " + "; ".join(f"{library} {barcode}" for library, _, barcode in members))


if __name__ == "__main__":
    main()
