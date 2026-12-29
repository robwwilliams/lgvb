"""Which way was each UM-HET3 animal made? Mitochondria and the X chromosome.

The question
    Rob Williams, 28 December 2026: "Check for mitochondrial haplotypes. We did
    make UM-HET3 in several ways."

The model
    The usual UM-HET3 animal has a CByB6F1 mother (BALB/cByJ dam x C57BL/6J
    sire) and a C3D2F1 father (C3H/HeJ dam x DBA/2J sire). Three things in an
    animal say how its parents were made, and none of them recombines:

      mitochondria        from the mother's mother: BALB/cByJ in the usual cross
      the father's X      (daughters only) from the father's mother: C3H/HeJ
                          along the whole chromosome in the usual cross
      the single X of a   from the mother, so a mix of C and B stretches;
      son                 H or D there would mean the parents were swapped

    Part A, mitochondria of the 36 Nanopore animals. Reads on the
    mitochondrial genome (NC_005089.1, which is C57BL/6J) are piled up for
    each animal. A position is called when 4 or more reads cover it and 75% or
    more of them show one base. Positions where any animal differs from the
    reference, or from another animal, define the haplotypes.

    Part B, the X chromosome of the 36 Nanopore animals, from the counts of
    step 1 at founder-private SNPs. In a daughter of the usual cross the share
    of D's base is near 0 and the shares of C's and B's bases add to about
    1/2. In a son the shares of C and B add to about 1, and H and D are near 0.

    Naming the haplotypes. The published mitochondrial genomes of the founders
    (GenBank EF108333 BALB/cByJ, EF108335 C3H/HeJ, EF108337 DBA/2J, from Yu et
    al. 2009, Genome Res 19:159) differ from the C57BL/6J reference at three
    single bases, which tell all four apart:

                      8889   9348   9461
        C57BL/6J       G      G      T
        BALB/cByJ      G      A      C
        C3H/HeJ        A      A      C
        DBA/2J         G      G      C

    They also differ in the length of a run of A near 9821, which is not used
    here because Nanopore reads miscount such runs.

The plan (Claude, 28 December 2026, written before any of this was looked at)
    Report, for each Nanopore animal, its mitochondrial haplotype and its X
    shares. Say how many
    animals fit the usual cross and list those that do not. (The plan had a
    third part, on other animals, that is not part of this public copy.) Which strain each
    mitochondrial haplotype belongs to is settled afterwards from published
    strain sequences, and the run record says so where it is used.

Changed after the first run (same day)
    - The first run called positions at a depth of 4, which left 3 animals
      without a call at 9348 and 9461 and produced single-animal calls that
      cannot be told from read errors. The strain is now named from the read
      counts at the three published sites, for every animal, and the pooled
      counts at every other variable position are shown by strand, since a
      true variant shows on both strands.

Run from anywhere:  .venv/bin/python UMHET3/macarthur_drive/4_mitochondria_and_parental_x.py
"""

import csv
import difflib
import glob
import os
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
MITOCHONDRION = WORKING_SET + "/reference/NC_005089.1.fasta"
STRAIN_GENOMES = {  # GenBank, Yu et al. 2009
    "BALB/cByJ": WORKING_SET + "/reference/strain_mtdna/EF108333.fasta",
    "C3H/HeJ": WORKING_SET + "/reference/strain_mtdna/EF108335.fasta",
    "DBA/2J": WORKING_SET + "/reference/strain_mtdna/EF108337.fasta",
}
OUT = "UMHET3/macarthur_drive"
LINES = OUT + "/1b_lines.tsv"
BY_BIN = OUT + "/1_founder_alleles_by_bin.tsv"

MITOCHONDRION_NAME = "NC_005089"
MIN_MAPPING_QUALITY = 20
MIN_BASE_QUALITY = 10
MIN_DEPTH = 4
MIN_MAJOR_SHARE = 0.75
PROCESSES = 8
BASES = "ACGT"


def read_table(path):
    with open(path) as handle:
        return list(csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"))


def read_fasta(path):
    with open(path) as handle:
        return "".join(line.strip() for line in handle if not line.startswith(">")).upper()


def strain_sites(reference):
    """Single-base differences of each published strain genome from the reference: {position: {strain: base}}."""
    sites = {}
    for strain, path in STRAIN_GENOMES.items():
        genome = read_fasta(path)
        for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, reference, genome, autojunk=False).get_opcodes():
            if tag == "replace" and i2 - i1 == 1 and j2 - j1 == 1:
                sites.setdefault(i1, {})[strain] = genome[j1]
    table = {}
    for position in sorted(sites):
        table[position] = {"C57BL/6J": reference[position]}
        for strain in STRAIN_GENOMES:
            table[position][strain] = sites[position].get(strain, reference[position])
    return table


# ------------------------------------------- part A: mitochondrial reads
def pile_up(path):
    """Counts of A, C, G, T at every mitochondrial position in one BAM file."""
    pysam.set_verbosity(0)
    parts = path.split(os.sep)
    key = (parts[-7], parts[-2])
    counts = None
    reads = 0
    with pysam.AlignmentFile(path, "rb") as bam:
        name = next((n for n in bam.references if n.startswith(MITOCHONDRION_NAME)), None)
        if name is None:
            return key, None, 0
        counts = numpy.zeros((bam.get_reference_length(name), 2, 4), dtype=numpy.int64)  # position, strand, base
        for read in bam:
            if read.reference_name != name or read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < MIN_MAPPING_QUALITY or read.query_qualities is None:
                continue
            pairs = numpy.array(read.get_aligned_pairs(matches_only=True), dtype=numpy.int64)
            if not len(pairs):
                continue
            sequence = numpy.frombuffer(read.query_sequence.encode("ascii"), dtype=numpy.uint8)[pairs[:, 0]]
            quality = numpy.frombuffer(read.query_qualities, dtype=numpy.uint8)[pairs[:, 0]]
            strand = 1 if read.is_reverse else 0
            for column, base in enumerate(BASES):
                keep = (sequence == ord(base)) & (quality >= MIN_BASE_QUALITY)
                numpy.add.at(counts[:, strand, column], pairs[keep, 1], 1)
            reads += 1
    return key, counts, reads


def main():
    os.chdir(REPOSITORY)
    started = time.time()
    reference = read_fasta(MITOCHONDRION)
    published = strain_sites(reference)

    line_of, members = {}, {}
    for row in read_table(LINES):
        for member in row["barcodes"].split("; "):
            library, barcode = member.split(" ")
            line_of[(library, barcode)] = int(row["line"])
        members[int(row["line"])] = row
    paths = sorted(glob.glob(f"{READS}/*/*/fastq_pass/alignment/barcode*/*/*.bam"))

    stranded = {line: numpy.zeros((len(reference), 2, 4), dtype=numpy.int64) for line in members}
    mito_reads = Counter()
    with Pool(PROCESSES) as pool:
        for key, counts, reads in pool.imap_unordered(pile_up, paths, chunksize=4):
            if counts is None or key not in line_of:
                continue
            stranded[line_of[key]] += counts
            mito_reads[line_of[key]] += reads

    piles = {line: pile.sum(axis=1) for line, pile in stranded.items()}
    pooled = sum(stranded.values())

    # The strain of each animal's mitochondria, from the read counts at the published sites.
    strain_of, site_counts = {}, {}
    for line, pile in piles.items():
        site_counts[line] = {position: pile[position] for position in published}
        fits = []
        for strain in ["C57BL/6J"] + list(STRAIN_GENOMES):
            agree = sum(int(pile[position][BASES.find(published[position][strain])]) for position in published)
            total = sum(int(pile[position].sum()) for position in published)
            fits.append((agree / total if total else 0.0, strain))
        fits.sort(reverse=True)
        strain_of[line] = fits[0][1] if fits[0][0] >= 0.85 and fits[0][0] - fits[1][0] >= 0.15 else "unclear"

    calls = {}
    for line, pile in piles.items():
        depth = pile.sum(axis=1)
        major = pile.argmax(axis=1)
        share = pile.max(axis=1) / numpy.maximum(depth, 1)
        called = (depth >= MIN_DEPTH) & (share >= MIN_MAJOR_SHARE)
        calls[line] = numpy.where(called, major, -1)
    reference_code = numpy.array([BASES.find(base) for base in reference])
    table = numpy.array([calls[line] for line in sorted(calls)])
    differs_from_reference = ((table >= 0) & (table != reference_code)).any(axis=0)
    differs_among = numpy.array([len(set(column[column >= 0])) > 1 for column in table.T])
    sites = numpy.flatnonzero(differs_from_reference | differs_among)

    haplotype_of = {}
    for line in sorted(calls):
        haplotype_of[line] = "".join(BASES[calls[line][s]] if calls[line][s] >= 0 else "." for s in sites)
    groups = Counter(haplotype_of.values())

    # --------------------------------- part B: the X of the Nanopore animals
    x_counts = {line: numpy.zeros((4, 2)) for line in members}
    for row in read_table(BY_BIN):
        key = (row["library"], row["barcode"])
        if row["chromosome"] == "X" and key in line_of:
            x_counts[line_of[key]] += numpy.array([[int(row[f"{f}_own"]), int(row[f"{f}_other"])] for f in "CBHD"])

    # ------------------------------------------------------------- write
    with open(f"{OUT}/4_mitochondria_nanopore.tsv", "w") as out:
        out.write("# Mitochondrial haplotype and X chromosome shares of the 36 Nanopore animals (lines of step 1b)\n")
        out.write("# Positions are 1-based on NC_005089.1 (C57BL/6J). Written by 4_mitochondria_and_parental_x.py\n")
        out.write("line\tbarcodes\tsex\tmitochondrial_reads\tmean_depth\t"
                  + "\t".join(f"reads_{position + 1}_{base}" for position in published for base in BASES)
                  + "\tmitochondria\tx_share_C\tx_share_B\tx_share_H\tx_share_D\tx_bases_counted_D\n")
        for line in sorted(members):
            share = x_counts[line][:, 0] / numpy.maximum(x_counts[line].sum(axis=1), 1)
            out.write(
                f"{line}\t{members[line]['barcodes']}\t{members[line]['sex']}\t{mito_reads[line]}\t"
                f"{piles[line].sum() / len(reference):.1f}\t"
                + "\t".join(str(int(v)) for position in published for v in site_counts[line][position])
                + f"\t{strain_of[line]}\t"
                + "\t".join(f"{s:.3f}" for s in share) + f"\t{int(x_counts[line][3].sum())}\n"
            )
    with open(f"{OUT}/4_mitochondria_and_parental_x_run_info.txt", "w") as info:
        def say(text=""):
            print(text)
            info.write(text + "\n")

        say("4_mitochondria_and_parental_x.py")
        say(f"Run on {time.strftime('%Y-%m-%d %H:%M')}, {time.time() - started:.0f} seconds, {PROCESSES} processes")
        say(f"Python {sys.version.split()[0]}, numpy {numpy.__version__}, pysam {pysam.__version__}")
        say(f"Settings: mapping quality >= {MIN_MAPPING_QUALITY}, base quality >= {MIN_BASE_QUALITY}, "
            f"a position is called at depth >= {MIN_DEPTH} with {MIN_MAJOR_SHARE:.0%} of reads on one base")
        say()
        say("Part A. Mitochondria of the 36 Nanopore animals")
        depths = sorted(piles[line].sum() / len(reference) for line in members)
        say(f"  mitochondrial reads: {sum(mito_reads.values()):,}; mean depth per animal from {depths[0]:.1f} to {depths[-1]:.1f}, median {depths[len(depths) // 2]:.1f}")
        say("  Published sites (1-based position: base in C57BL/6J, BALB/cByJ, C3H/HeJ, DBA/2J):")
        for position in published:
            row = published[position]
            say(f"    {position + 1}: {row['C57BL/6J']}, {row['BALB/cByJ']}, {row['C3H/HeJ']}, {row['DBA/2J']}")
        say("  Mitochondria named from the reads at those sites:")
        for strain, n in Counter(strain_of.values()).most_common():
            say(f"    {strain}: {n} animals")
        say("  line sex reads  " + "  ".join(f"{position + 1} (A C G T)".ljust(18) for position in published) + " mitochondria")
        for line in sorted(members):
            say(f"  {line:4d} {members[line]['sex']:3s} {mito_reads[line]:5d}  "
                + "  ".join(" ".join(f"{int(v):3d}" for v in site_counts[line][position]).ljust(18) for position in published)
                + f" {strain_of[line]}")
        say()
        say(f"  Other positions where an animal was called unlike the reference or unlike another animal: "
            f"{len([s for s in sites if s not in published])}")
        say("  Pooled over the 36 animals, by strand (a true variant shows on both strands):")
        say(f"  {'position':>8s} {'ref':>3s}  {'forward A C G T':>24s}  {'reverse A C G T':>24s}  animals called (base: n)")
        for index, site in enumerate(sites):
            if site in published:
                continue
            seen = Counter(haplotype_of[line][index] for line in sorted(calls))
            say(f"  {site + 1:8d} {reference[site]:>3s}  " + " ".join(f"{int(v):5d}" for v in pooled[site, 0]) + "   "
                + " ".join(f"{int(v):5d}" for v in pooled[site, 1]) + "   "
                + ", ".join(f"{base}: {n}" for base, n in seen.most_common() if base != "."))
        say()
        say("Part B. Chr X of the 36 Nanopore animals (shares of each founder's base at its private SNPs)")
        say("  line sex   C      B      H      D     bases counted at D's SNPs")
        for line in sorted(members):
            share = x_counts[line][:, 0] / numpy.maximum(x_counts[line].sum(axis=1), 1)
            say(f"  {line:4d} {members[line]['sex']:3s} " + " ".join(f"{s:6.3f}" for s in share) + f"   {int(x_counts[line][3].sum()):6d}")
        females = [line for line in members if members[line]["sex"] == "F"]
        males = [line for line in members if members[line]["sex"] == "M"]
        share = lambda line, founder: x_counts[line][founder, 0] / max(x_counts[line][founder].sum(), 1)
        say(f"  daughters: {len(females)}; share of D's base on Chr X from {min(share(l, 3) for l in females):.3f} to {max(share(l, 3) for l in females):.3f}")
        say(f"  sons: {len(males)}; share of D's base from {min(share(l, 3) for l in males):.3f} to {max(share(l, 3) for l in males):.3f}, "
            f"of H's base from {min(share(l, 2) for l in males):.3f} to {max(share(l, 2) for l in males):.3f}")
        say("  (H has only 244 private SNPs on Chr X, so its share is noisy; D has 4,839.)")


if __name__ == "__main__":
    main()
