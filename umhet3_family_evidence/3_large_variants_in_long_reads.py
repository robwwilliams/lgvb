"""Do the long reads of UM-HET3 animals show the large variants our database lists?

The question
    Our founder database lists about 91,000 large insertions and deletions
    (50 bp and longer) from the PacBio assemblies of Ferraj et al. 2023, each
    with a call for the C (BALB/cByJ), H (C3H/HeJ) and D (DBA/2J) haplotypes;
    B (C57BL/6J) is the reference. Those calls come from one animal of each
    strain. Mike MacArthur's drive holds Nanopore reads of 36 UM-HET3 animals
    (steps 1 and 1b). Each read comes from one founder haplotype. Do reads of
    founder X show the variants that the database gives to X, and no others?
    D and B are also the two haplotypes of the BXD family.

The model
    1. A read is given to a founder by SNPs. At every confident SNP that
       differs among the founders, each founder has an expected base. A read's
       mismatches with founder X are the SNPs where it shows the other base.
       The read is given to the set of founders within a small tolerance of the
       fewest mismatches. A set of one founder is a "sure" read. A set of two
       or more arises where founders share a haplotype.
    2. A read spans a variant when its alignment covers the variant and 100 bp
       on each side. Among insertions or deletions of 20 bp or more in the
       read's alignment (its CIGAR), those of the variant's kind that lie
       within the window around the variant are added up:
         "shows the variant"    the sum is between half and twice its length
         "shows the reference"  the sum is zero
         "unclear"              anything else
    3. The expected allele of a read is the database's call for its founder
       set, if every founder in the set has the same call.

The plan (Claude, 28 December 2026, written before any variant was checked)
    - Per read, per variant: "agrees" if the read shows what is expected.
    - Per variant and founder, from sure reads only: "supported" if most reads
      agree; "contradicted" if there are 2 or more reads and 80% or more
      disagree; otherwise "not tested" or "unclear".
    - Reported by kind of variant, by length, by whether the reference is a
      tandem repeat there, and apart for the D haplotype against B.
    - Limits known beforehand: depth is about 2 reads per founder haplotype in
      all 36 animals together, so many variants get no read; an insertion is
      seen only by a read long enough to hold it; inversions are not checked;
      variants over 20 kb are counted but mostly out of reach.

    Nothing in the database is changed here.

Run from anywhere:  .venv/bin/python UMHET3/macarthur_drive/3_large_variants_in_long_reads.py
"""

import glob
import gzip
import os
import sqlite3
import sys
import time
from collections import Counter
from multiprocessing import Pool

import numpy
import pysam

# ---------------------------------------------------------------- settings
REPOSITORY = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.14_mm39.sqlite"
WORKING_SET = "data/local/UMHET3_MacArthur_drive_2026-12-28"
READS = WORKING_SET + "/HET3_MEFs_Nanopore"
SNP_CACHE = WORKING_SET + "/derived/founder_snps_all_patterns_v5.14_mm39.npz"
OUT = "UMHET3/macarthur_drive"

FOUNDERS = ("C", "B", "H", "D")
CHROMOSOMES = [str(n) for n in range(1, 20)] + ["X"]
REFSEQ_ACCESSION = {f"NC_{66 + n:06d}": str(n) for n in range(1, 20)}
REFSEQ_ACCESSION["NC_000086"] = "X"

MIN_MAPPING_QUALITY = 20
MIN_BASE_QUALITY = 10
MIN_SNPS_ON_READ = 3  # SNPs read as one of the two known bases, before a read is given to a founder
MIN_EVENT = 20  # shortest insertion or deletion in an alignment that is recorded
FLANK = 100  # a read must cover this much on each side of a variant
PROCESSES = 8

# CIGAR operations: M I D N S H P = X
REFERENCE_CONSUMED = numpy.array([1, 0, 1, 1, 0, 0, 0, 1, 1], dtype=bool)
QUERY_CONSUMED = numpy.array([1, 1, 0, 0, 1, 0, 0, 1, 1], dtype=bool)
ALIGNED_BLOCK = numpy.array([1, 0, 0, 0, 0, 0, 0, 1, 1], dtype=bool)

SIZE_CLASSES = ((50, 300, "50 to 299 bp"), (300, 1000, "300 to 999 bp"), (1000, 5000, "1 to 5 kb"),
                (5000, 20000, "5 to 20 kb"), (20000, 10**9, "20 kb and over"))


def size_class(length):
    return next(label for low, high, label in SIZE_CLASSES if low <= length < high)


# ----------------------------------------------- step 1: SNPs of all patterns
def load_snps():
    """Confident SNPs that differ among the founders: position and each founder's base."""
    if not os.path.exists(SNP_CACHE):
        connection = sqlite3.connect(f"file:{DATABASE}?mode=ro", uri=True)
        rows = connection.execute(
            "SELECT chromosome, position, ref, alt, call_C, call_B, call_H, call_D FROM variant "
            "WHERE kind = 'SNP' AND confident = 1 AND COALESCE(in_duplication, 0) = 0 "
            "AND grcm39_differs = 0 AND length(ref) = 1 AND length(alt) = 1"
        )
        columns = {c: [] for c in CHROMOSOMES}
        for chromosome, position, ref, alt, call_c, call_b, call_h, call_d in rows:
            calls = (call_c, call_b, call_h, call_d)
            if chromosome not in columns or any(call not in (ref, alt) for call in calls):
                continue
            if len(set(calls)) == 1 or ref not in "ACGT" or alt not in "ACGT":
                continue
            columns[chromosome].append((position - 1,) + tuple(ord(call) for call in calls))
        connection.close()
        arrays = {}
        for chromosome, values in columns.items():
            table = numpy.array(sorted(values), dtype=numpy.int64)
            arrays[f"position_{chromosome}"] = table[:, 0]
            arrays[f"base_{chromosome}"] = table[:, 1:].astype(numpy.uint8)  # columns C, B, H, D
        os.makedirs(os.path.dirname(SNP_CACHE), exist_ok=True)
        numpy.savez(SNP_CACHE, **arrays)
    return dict(numpy.load(SNP_CACHE))


# ------------------------------------------------ step 2: reads and events
def start_worker():
    global SNPS
    SNPS = load_snps()
    pysam.set_verbosity(0)


def read_file(path):
    """Per read: place, founder set (4 bits: C=1, B=2, H=4, D=8) and its long insertions and deletions."""
    reads, events = [], []
    with pysam.AlignmentFile(path, "rb") as bam:
        chromosome_of = {name: REFSEQ_ACCESSION.get(name.split(".")[0]) for name in bam.references}
        for read in bam:
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < MIN_MAPPING_QUALITY or read.query_qualities is None:
                continue
            chromosome = chromosome_of[read.reference_name]
            if chromosome is None:
                continue
            cigar = numpy.array(read.cigartuples, dtype=numpy.int64)
            operation, length = cigar[:, 0], cigar[:, 1]
            on_reference = numpy.where(REFERENCE_CONSUMED[operation], length, 0)
            on_query = numpy.where(QUERY_CONSUMED[operation], length, 0)
            reference_start = read.reference_start + numpy.cumsum(on_reference) - on_reference
            query_start = numpy.cumsum(on_query) - on_query

            # The founder set, from SNPs.
            founder_bits = 0
            positions = SNPS[f"position_{chromosome}"]
            low = numpy.searchsorted(positions, read.reference_start)
            high = numpy.searchsorted(positions, read.reference_end)
            block = ALIGNED_BLOCK[operation]
            if high > low and block.any():
                block_reference, block_query, block_length = reference_start[block], query_start[block], length[block]
                site = positions[low:high]
                which = numpy.searchsorted(block_reference, site, side="right") - 1
                offset = site - block_reference[which]
                covered = (which >= 0) & (offset < block_length[which])
                query_position = (block_query[which] + offset)[covered]
                index = numpy.arange(low, high)[covered]
                base = numpy.frombuffer(read.query_sequence.encode("ascii"), dtype=numpy.uint8)[query_position]
                quality = numpy.frombuffer(read.query_qualities, dtype=numpy.uint8)[query_position]
                expected = SNPS[f"base_{chromosome}"][index]
                known = (quality >= MIN_BASE_QUALITY) & (base[:, None] == expected).any(axis=1)
                if known.sum() >= MIN_SNPS_ON_READ:
                    mismatches = (base[known, None] != expected[known]).sum(axis=0)
                    fewest = mismatches.min()
                    informative = int(known.sum())
                    if fewest <= 1 + 0.15 * informative:
                        tolerance = max(1, int(0.03 * informative))
                        for bit, count in enumerate(mismatches):
                            if count <= fewest + tolerance:
                                founder_bits |= 1 << bit

            read_number = len(reads)
            reads.append((CHROMOSOMES.index(chromosome), read.reference_start, read.reference_end, founder_bits))
            long_event = ((operation == 1) | (operation == 2)) & (length >= MIN_EVENT)
            for kind, position, size in zip(operation[long_event], reference_start[long_event], length[long_event]):
                events.append((read_number, kind, position, size))
    return (numpy.array(reads, dtype=numpy.int64).reshape(-1, 4), numpy.array(events, dtype=numpy.int64).reshape(-1, 4))


# ------------------------------------------------------- step 3: variants
def expected_allele(bits, calls):
    """The database's call for a founder set: 0, 1, or None if the set disagrees or has no call."""
    seen = {calls[i] for i in range(4) if bits >> i & 1}
    if len(seen) == 1 and seen <= {"0", "1"}:
        return int(next(iter(seen)))
    return None


def main():
    os.chdir(REPOSITORY)
    started = time.time()
    load_snps()
    paths = sorted(glob.glob(f"{READS}/*/*/fastq_pass/alignment/barcode*/*/*.bam"))

    reads_parts, events_parts, offset = [], [], 0
    with Pool(PROCESSES, initializer=start_worker) as pool:
        for reads, events in pool.imap(read_file, paths, chunksize=4):
            events[:, 0] += offset
            offset += len(reads)
            reads_parts.append(reads)
            events_parts.append(events)
    reads = numpy.concatenate(reads_parts)
    events = numpy.concatenate(events_parts)
    set_counts = Counter(reads[:, 3].tolist())

    connection = sqlite3.connect(f"file:{DATABASE}?mode=ro", uri=True)
    variants = connection.execute(
        "SELECT id, chromosome, start, end, kind, length, call_C, call_H, call_D, confident, "
        "COALESCE(reference_tandem_repeat, 0), symbol FROM structural_variant WHERE kind IN ('DEL', 'INS') "
        "ORDER BY id"
    ).fetchall()
    connection.close()

    read_tally = Counter()  # (kind, size class, tandem repeat, expected allele, what the read shows)
    founder_tally = Counter()  # (founder, kind, expected allele, verdict)
    variant_tally = Counter()  # (kind, size class, status)
    d_against_b = Counter()
    rows_out = []
    by_chromosome = {}
    for number, chromosome in enumerate(CHROMOSOMES):
        mine = reads[:, 0] == number
        index = numpy.flatnonzero(mine)
        order = numpy.argsort(reads[index, 1], kind="stable")
        index = index[order]
        chromosome_events = events[numpy.isin(events[:, 0], index)] if len(index) else events[:0]
        chromosome_events = chromosome_events[numpy.argsort(chromosome_events[:, 2], kind="stable")]
        longest = int((reads[index, 2] - reads[index, 1]).max()) if len(index) else 0
        by_chromosome[chromosome] = (index, reads[index, 1], reads[index, 2], reads[index, 3], chromosome_events, longest)

    for identifier, chromosome, start, end, kind, length, call_c, call_h, call_d, confident, tandem, symbol in variants:
        if chromosome not in by_chromosome:
            continue
        index, starts, ends, bits, chromosome_events, longest = by_chromosome[chromosome]
        calls = (call_c, "0", call_h, call_d)  # order C, B, H, D; B is the reference
        left, right = start - 1, (end if kind == "DEL" else start - 1)  # 0-based span on the reference
        first = numpy.searchsorted(starts, left - FLANK - longest)
        last = numpy.searchsorted(starts, left - FLANK, side="right")
        spanning = numpy.flatnonzero(ends[first:last] >= right + FLANK) + first
        counts = numpy.zeros((4, 3), dtype=int)  # founder x (shows variant, shows reference, unclear), sure reads
        any_read = False
        if len(spanning):
            window = max(200, length // 2)
            operation = 2 if kind == "DEL" else 1
            low = numpy.searchsorted(chromosome_events[:, 2], left - window - (2 * length if kind == "DEL" else 0))
            high = numpy.searchsorted(chromosome_events[:, 2], right + window, side="right")
            near = chromosome_events[low:high]
            near = near[near[:, 1] == operation]
            if kind == "DEL":
                near = near[near[:, 2] + near[:, 3] >= left - window]
            total = Counter()
            for read_number, _, _, size in near.tolist():
                total[read_number] += size
            for local in spanning.tolist():
                added = total.get(int(index[local]), 0)
                shows = 0 if 0.5 * length <= added <= 2 * length else 1 if added == 0 else 2
                read_bits = int(bits[local])
                expected = expected_allele(read_bits, calls) if read_bits else None
                if expected is not None and shows < 2:
                    any_read = True
                    agrees = (shows == 0) == (expected == 1)
                    read_tally[(kind, size_class(length), tandem, expected, "agrees" if agrees else "disagrees")] += 1
                elif expected is not None:
                    read_tally[(kind, size_class(length), tandem, expected, "unclear")] += 1
                if read_bits in (1, 2, 4, 8):
                    counts[(1, 2, 4, 8).index(read_bits), shows] += 1
        verdicts = []
        for founder in range(4):
            shows_variant, shows_reference, _ = counts[founder]
            call = calls[founder]
            if call not in ("0", "1") or shows_variant + shows_reference == 0:
                verdicts.append("not tested")
                continue
            agree = shows_variant if call == "1" else shows_reference
            against = shows_reference if call == "1" else shows_variant
            if against >= 2 and against >= 0.8 * (agree + against):
                verdict = "contradicted"
            elif agree > against:
                verdict = "supported"
            else:
                verdict = "unclear"
            verdicts.append(verdict)
            founder_tally[(FOUNDERS[founder], kind, call, verdict)] += 1
        carriers_supported = any(v == "supported" and calls[i] == "1" for i, v in enumerate(verdicts))
        if "contradicted" in verdicts:
            status = "contradicted in a founder"
        elif carriers_supported:
            status = "seen in a carrier"
        elif "supported" in verdicts:
            status = "only non-carriers read"
        else:
            status = "no read"
        variant_tally[(kind, size_class(length), status)] += 1
        if call_d in ("0", "1"):  # D against B, the two haplotypes of the BXD family
            d_against_b[(kind, "D differs from B" if call_d == "1" else "D like B", verdicts[3], verdicts[1])] += 1
        rows_out.append(
            (identifier, chromosome, start, end, kind, length, call_c, call_h, call_d, confident, tandem, symbol or "")
            + tuple(int(v) for v in counts[:, :2].ravel()) + tuple(verdicts) + (status,)
        )

    # ------------------------------------------------------- step 4: write
    with gzip.open(f"{OUT}/3_large_variants_in_long_reads.tsv.gz", "wt") as out:
        out.write("# Large insertions and deletions of the founder database v5.14 (GRCm39) in Nanopore reads of 36 UM-HET3 animals\n")
        out.write("# Counts are sure reads (given to one founder) that span the variant. Written by 3_large_variants_in_long_reads.py\n")
        out.write(
            "id\tchromosome\tstart\tend\tkind\tlength\tcall_C\tcall_H\tcall_D\tconfident\treference_tandem_repeat\tsymbol\t"
            + "\t".join(f"{f}_reads_variant\t{f}_reads_reference" for f in FOUNDERS) + "\t"
            + "\t".join(f"verdict_{f}" for f in FOUNDERS) + "\tstatus\n"
        )
        for row in rows_out:
            out.write("\t".join(str(v) for v in row) + "\n")

    names = {0: "none"}
    for bits in range(1, 16):
        names[bits] = "".join(f for i, f in enumerate(FOUNDERS) if bits >> i & 1)
    with open(f"{OUT}/3_large_variants_in_long_reads_run_info.txt", "w") as info:
        def say(text=""):
            print(text)
            info.write(text + "\n")

        say("3_large_variants_in_long_reads.py")
        say(f"Run on {time.strftime('%Y-%m-%d %H:%M')}, {time.time() - started:.0f} seconds, {PROCESSES} processes")
        say(f"Python {sys.version.split()[0]}, numpy {numpy.__version__}, pysam {pysam.__version__}")
        say(f"Database: {DATABASE}")
        say(f"Reads: {READS} ({len(paths)} BAM files of barcodes; unclassified reads left out)")
        say(f"Settings: mapping quality >= {MIN_MAPPING_QUALITY}, base quality >= {MIN_BASE_QUALITY}, "
            f"{MIN_SNPS_ON_READ} SNPs to place a read, events >= {MIN_EVENT} bp, flank {FLANK} bp")
        say()
        say(f"Reads used: {len(reads):,}; long insertions and deletions in their alignments: {len(events):,}")
        say("Reads by founder set:")
        for bits, count in sorted(set_counts.items(), key=lambda item: -item[1]):
            say(f"  {names[bits]:5s} {count:9,d}  {100 * count / len(reads):5.1f}%")
        say()
        say(f"Variants checked: {len(rows_out):,} insertions and deletions")
        say("By kind and length (variants):")
        say(f"  {'kind':4s} {'length':15s} {'all':>7s} {'seen in a carrier':>18s} {'only non-carriers':>18s} {'contradicted':>13s} {'no read':>8s}")
        for kind in ("DEL", "INS"):
            for _, _, label in SIZE_CLASSES:
                cells = [variant_tally[(kind, label, s)] for s in ("seen in a carrier", "only non-carriers read", "contradicted in a founder", "no read")]
                if sum(cells):
                    say(f"  {kind:4s} {label:15s} {sum(cells):7,d} {cells[0]:18,d} {cells[1]:18,d} {cells[2]:13,d} {cells[3]:8,d}")
        say()
        say("Reads that span a variant and have an expected allele (reads, all founder sets):")
        say(f"  {'kind':4s} {'length':15s} {'tandem':>6s} {'expected':>9s} {'agree':>8s} {'disagree':>9s} {'unclear':>8s} {'agree %':>8s}")
        for kind in ("DEL", "INS"):
            for _, _, label in SIZE_CLASSES:
                for tandem in (0, 1):
                    for expected in (1, 0):
                        a = read_tally[(kind, label, tandem, expected, "agrees")]
                        d = read_tally[(kind, label, tandem, expected, "disagrees")]
                        u = read_tally[(kind, label, tandem, expected, "unclear")]
                        if a + d:
                            say(f"  {kind:4s} {label:15s} {'yes' if tandem else 'no':>6s} {'variant' if expected else 'reference':>9s} "
                                f"{a:8,d} {d:9,d} {u:8,d} {100 * a / (a + d):7.1f}%")
        say()
        say("Founder calls, from sure reads (variant-by-founder):")
        say(f"  {'founder':7s} {'kind':4s} {'database call':>14s} {'supported':>10s} {'contradicted':>13s} {'unclear':>8s}")
        for founder in FOUNDERS:
            for kind in ("DEL", "INS"):
                for call in ("1", "0"):
                    s, c, u = (founder_tally[(founder, kind, call, v)] for v in ("supported", "contradicted", "unclear"))
                    if s + c + u:
                        say(f"  {founder:7s} {kind:4s} {'carries it' if call == '1' else 'reference':>14s} {s:10,d} {c:13,d} {u:8,d}")
        say()
        say("D against B, the two haplotypes of the BXD family (variants; verdict for D, then for B):")
        for key, count in sorted(d_against_b.items(), key=lambda item: -item[1])[:24]:
            say(f"  {key[0]:4s} {key[1]:17s} D {key[2]:12s} B {key[3]:12s} {count:7,d}")


if __name__ == "__main__":
    main()
