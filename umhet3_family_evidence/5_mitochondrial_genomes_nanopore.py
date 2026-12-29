"""The whole mitochondrial genome of the 36 Nanopore animals.

The question
    Rob Williams, 28 December 2026: "focus on ONT mitochondria."

    Step 4 named each animal's mitochondria from three published sites: all
    BALB/cByJ. This step reads the whole 16,299 bases. Is the mitochondrial
    genome of these animals the published BALB/cByJ genome everywhere, does
    any animal differ from the others, and how long is the run of A near 9821
    that also separates the strains?

The model
    Reads on NC_005089.1 (the C57BL/6J reference) are piled up by animal and by
    strand. Nanopore reads make errors that depend on the strand, so a base
    counts as different from the reference only when both strands show it.

      pooled      all 36 animals together, plus the unclassified reads. A
                  position differs when the other base is the most common base
                  on both strands. A position is "mixed" when a second base
                  makes up 10% or more of the reads on both strands, with 5 or
                  more reads on each.
      one animal  a position differs from the pooled sequence when 3 or more
                  reads on each strand show the other base and it makes up 70%
                  or more of that animal's reads there.
      run of A    in each read that spans it, the number of T and of A between
                  the fixed bases on each side (reference: 3 T then 8 A;
                  published BALB/cByJ and DBA/2J: 3 T, 9 A; C3H/HeJ: 4 T, 9 A).

The plan (Claude, 28 December 2026, written before this was run)
    Report the pooled differences from the reference and from the published
    BALB/cByJ genome (GenBank EF108333), the mixed positions, any animal that
    differs from the pool, and the run lengths, pooled and by animal. At 6 to
    30 reads per animal, a variant carried by a minority of an animal's
    mitochondria cannot be seen, and the run record says so.

Run from anywhere:  .venv/bin/python UMHET3/macarthur_drive/5_mitochondrial_genomes_nanopore.py
"""

import csv
import difflib
import glob
import os
import re
import sys
import time
from collections import Counter
from multiprocessing import Pool

import numpy
import pysam

# ---------------------------------------------------------------- settings
REPOSITORY = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
WORKING_SET = "data/local/UMHET3_MacArthur_drive_2026-12-28"
READS = WORKING_SET + "/HET3_MEFs_Nanopore"
REFERENCE = WORKING_SET + "/reference/NC_005089.1.fasta"
PUBLISHED = {"BALB/cByJ": "EF108333", "C3H/HeJ": "EF108335", "DBA/2J": "EF108337"}
OUT = "UMHET3/macarthur_drive"
LINES = OUT + "/1b_lines.tsv"

MITOCHONDRION_NAME = "NC_005089"
MIN_MAPPING_QUALITY = 20
MIN_BASE_QUALITY = 10
RUN_LEFT, RUN_RIGHT = 9808, 9834  # 0-based reference span that holds ...TAG TTT AAAAAAAA TTAA...
RUN_PATTERN = re.compile("TAG(T+)(A+)TTAA")
PROCESSES = 8
BASES = "ACGT"


def read_fasta(path):
    with open(path) as handle:
        return "".join(line.strip() for line in handle if not line.startswith(">")).upper()


def pile_up(path):
    """Base counts by position and strand, and the T and A run lengths near 9821, in one BAM file."""
    pysam.set_verbosity(0)
    parts = path.split(os.sep)
    key = (parts[-7], parts[-2])
    runs = Counter()
    reads = 0
    with pysam.AlignmentFile(path, "rb") as bam:
        name = next((n for n in bam.references if n.startswith(MITOCHONDRION_NAME)), None)
        counts = numpy.zeros((bam.get_reference_length(name), 2, 4), dtype=numpy.int64)
        for read in bam:
            if read.reference_name != name or read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < MIN_MAPPING_QUALITY or read.query_qualities is None:
                continue
            pairs = numpy.array(read.get_aligned_pairs(matches_only=True), dtype=numpy.int64)
            if not len(pairs):
                continue
            reads += 1
            strand = 1 if read.is_reverse else 0
            sequence = numpy.frombuffer(read.query_sequence.encode("ascii"), dtype=numpy.uint8)[pairs[:, 0]]
            quality = numpy.frombuffer(read.query_qualities, dtype=numpy.uint8)[pairs[:, 0]]
            for column, base in enumerate(BASES):
                keep = (sequence == ord(base)) & (quality >= MIN_BASE_QUALITY)
                numpy.add.at(counts[:, strand, column], pairs[keep, 1], 1)
            left = numpy.searchsorted(pairs[:, 1], RUN_LEFT)
            right = numpy.searchsorted(pairs[:, 1], RUN_RIGHT)
            if left < len(pairs) and right < len(pairs) and pairs[left, 1] == RUN_LEFT and pairs[right, 1] == RUN_RIGHT:
                match = RUN_PATTERN.search(read.query_sequence[pairs[left, 0]:pairs[right, 0] + 1])
                runs[(len(match.group(1)), len(match.group(2))) if match else "unreadable"] += 1
    return key, counts, runs, reads


def main():
    os.chdir(REPOSITORY)
    started = time.time()
    reference = read_fasta(REFERENCE)
    reference_code = numpy.array([BASES.find(base) for base in reference])

    with open(LINES) as handle:
        rows = list(csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"))
    line_of, members = {}, {}
    for row in rows:
        members[int(row["line"])] = row
        for member in row["barcodes"].split("; "):
            line_of[tuple(member.split(" "))] = int(row["line"])

    paths = sorted(glob.glob(f"{READS}/*/*/fastq_pass/alignment/*/*/*.bam"))
    piles = {line: numpy.zeros((len(reference), 2, 4), dtype=numpy.int64) for line in members}
    runs = {line: Counter() for line in members}
    pooled = numpy.zeros((len(reference), 2, 4), dtype=numpy.int64)
    pooled_runs = Counter()
    reads_by_line, other_reads = Counter(), 0
    with Pool(PROCESSES) as pool:
        for key, counts, run_counts, reads in pool.imap_unordered(pile_up, paths, chunksize=4):
            pooled += counts
            pooled_runs.update(run_counts)
            if key in line_of:
                piles[line_of[key]] += counts
                runs[line_of[key]].update(run_counts)
                reads_by_line[line_of[key]] += reads
            else:
                other_reads += reads

    # ------------------------------------------------- the pooled sequence
    depth = pooled.sum(axis=(1, 2))
    strand_depth = pooled.sum(axis=2)
    top = pooled.argmax(axis=2)  # most common base on each strand
    consensus = numpy.where(top[:, 0] == top[:, 1], top[:, 0], reference_code)
    pooled_differences = numpy.flatnonzero((top[:, 0] == top[:, 1]) & (top[:, 0] != reference_code) & (strand_depth.min(axis=1) >= 5))
    one_strand_only = int(((top[:, 0] != top[:, 1]) & (strand_depth.min(axis=1) >= 5)).sum())
    mixed = []
    for position in range(len(reference)):
        if strand_depth[position].min() < 5:
            continue
        for base in range(4):
            if base == consensus[position]:
                continue
            share = pooled[position, :, base] / strand_depth[position]
            if share.min() >= 0.10 and pooled[position, :, base].min() >= 5:
                mixed.append((position, base, share))

    published = {}
    for strain, accession in PUBLISHED.items():
        genome = read_fasta(f"{WORKING_SET}/reference/strain_mtdna/{accession}.fasta")
        published[strain] = [op for op in difflib.SequenceMatcher(None, reference, genome, autojunk=False).get_opcodes() if op[0] != "equal"]
        published[strain] = [(tag, i1, reference[i1:i2], genome[j1:j2]) for tag, i1, i2, j1, j2 in published[strain]]

    # ---------------------------------------------------------- each animal
    animal_differences = {}
    for line, pile in piles.items():
        found = []
        total = pile.sum(axis=(1, 2))
        for base in range(4):
            both = (pile[:, 0, base] >= 3) & (pile[:, 1, base] >= 3) & (pile[:, :, base].sum(axis=1) >= 0.7 * numpy.maximum(total, 1))
            for position in numpy.flatnonzero(both & (consensus != base)):
                found.append((int(position), BASES[base], int(pile[position, :, base].sum()), int(total[position])))
        animal_differences[line] = found

    def run_mode(counter):
        readable = {k: v for k, v in counter.items() if k != "unreadable"}
        if not readable:
            return None, 0, 0
        mode = max(readable, key=readable.get)
        return mode, readable[mode], sum(readable.values())

    # ---------------------------------------------------------------- write
    with open(f"{OUT}/5_mitochondrial_genomes_nanopore.tsv", "w") as out:
        out.write("# Mitochondrial genome of the 36 Nanopore animals against the pooled sequence of all of them\n")
        out.write("# Positions are 1-based on NC_005089.1. Written by 5_mitochondrial_genomes_nanopore.py\n")
        out.write("line\tsex\tmitochondrial_reads\tmean_depth\tpositions_with_4_reads_or_more\tdiffers_from_pool\t"
                  "run_near_9821_most_common_T_A\treads_with_that_run\treads_that_span_the_run\n")
        for line in sorted(members):
            pile = piles[line]
            covered = int((pile.sum(axis=(1, 2)) >= 4).sum())
            mode, with_mode, spanning = run_mode(runs[line])
            differs = "; ".join(f"{p + 1}{reference[p]}>{b} ({a} of {t} reads)" for p, b, a, t in animal_differences[line]) or "none"
            out.write(f"{line}\t{members[line]['sex']}\t{reads_by_line[line]}\t{pile.sum() / len(reference):.1f}\t{covered}\t{differs}\t"
                      + (f"{mode[0]} T, {mode[1]} A" if mode else "") + f"\t{with_mode}\t{spanning}\n")

    with open(f"{OUT}/5_mitochondrial_genomes_nanopore_run_info.txt", "w") as info:
        def say(text=""):
            print(text)
            info.write(text + "\n")

        say("5_mitochondrial_genomes_nanopore.py")
        say(f"Run on {time.strftime('%Y-%m-%d %H:%M')}, {time.time() - started:.0f} seconds, {PROCESSES} processes")
        say(f"Python {sys.version.split()[0]}, numpy {numpy.__version__}, pysam {pysam.__version__}")
        say(f"Settings: mapping quality >= {MIN_MAPPING_QUALITY}, base quality >= {MIN_BASE_QUALITY}")
        say()
        say(f"Mitochondrial reads: {sum(reads_by_line.values()):,} in the 36 animals, {other_reads:,} unclassified or in empty barcodes")
        say(f"Pooled depth: median {int(numpy.median(depth))}, lowest {int(depth.min())} (at {int(depth.argmin()) + 1}); "
            f"positions with 5 or more reads on each strand: {int((strand_depth.min(axis=1) >= 5).sum()):,} of {len(reference):,}")
        say()
        say("Pooled sequence against the C57BL/6J reference (both strands agree):")
        for position in pooled_differences:
            say(f"  {position + 1}: {reference[position]} > {BASES[consensus[position]]}   forward {pooled[position, 0].tolist()}  reverse {pooled[position, 1].tolist()}  (A C G T)")
        say(f"  positions where the two strands disagree on the most common base, taken as read errors: {one_strand_only}")
        say()
        say("Published differences from the reference (GenBank, Yu et al. 2009):")
        for strain in PUBLISHED:
            say(f"  {strain} ({PUBLISHED[strain]}): " + "; ".join(
                f"{i + 1} {old or '-'}>{new or '-'}" for _, i, old, new in published[strain]))
        balb = {i for tag, i, old, new in published["BALB/cByJ"] if tag == "replace"}
        say(f"  The pooled single-base differences are {'the same as' if set(pooled_differences.tolist()) == balb else 'NOT the same as'} "
            f"the published BALB/cByJ single-base differences.")
        say()
        say(f"Mixed positions in the pool (a second base at 10% or more on both strands): {len(mixed)}")
        for position, base, share in mixed[:20]:
            say(f"  {position + 1}: {BASES[consensus[position]]} with {BASES[base]} at {share[0]:.0%} forward, {share[1]:.0%} reverse; "
                f"context {reference[position - 6:position].lower()}[{reference[position]}]{reference[position + 1:position + 7].lower()}")
        say()
        with_difference = {line: found for line, found in animal_differences.items() if found}
        say(f"Animals that differ from the pooled sequence (3 or more reads on each strand, 70% or more of reads): {len(with_difference)}")
        for line, found in sorted(with_difference.items()):
            say(f"  line {line} ({members[line]['barcodes']}): " + "; ".join(f"{p + 1} {reference[p]}>{b}, {a} of {t} reads" for p, b, a, t in found))
        say()
        say("The run of T and A near 9821 (reference 3 T, 8 A; BALB/cByJ and DBA/2J 3 T, 9 A; C3H/HeJ 4 T, 9 A):")
        readable = sum(v for k, v in pooled_runs.items() if k != "unreadable")
        say(f"  reads that span it: {sum(pooled_runs.values())}; readable: {readable}")
        for key, count in sorted(((k, v) for k, v in pooled_runs.items() if k != "unreadable"), key=lambda item: -item[1])[:8]:
            say(f"    {key[0]} T, {key[1]} A: {count:5d}  {100 * count / readable:5.1f}%")
        modes = Counter()
        for line in members:
            mode, _, _ = run_mode(runs[line])
            modes[f"{mode[0]} T, {mode[1]} A" if mode else "no read"] += 1
        say("  most common run in each animal: " + "; ".join(f"{k}: {v} animals" for k, v in modes.most_common()))
        say()
        depths = sorted(piles[line].sum() / len(reference) for line in members)
        say(f"Depth per animal: {depths[0]:.1f} to {depths[-1]:.1f} (median {depths[len(depths) // 2]:.1f}). At this depth a variant in a minority")
        say("of an animal's mitochondria cannot be told from read errors.")


if __name__ == "__main__":
    main()
