"""Which Nanopore barcodes are the same MEF line, and is each one animal?

EXPLORATORY: added on 28 December 2026 after the results of step 1 were seen.

Why this step
    Step 1 planned to call two barcodes the same line when their 10 Mb
    fingerprints correlate at 0.80 or more. At the depths found (0.02 to 0.46
    of the genome per barcode) that rule was too strict: it joined only 8
    pairs, although one library was sequenced twice on the same flow cell
    (HET_Lib4 and HET3_Lib4_2, flow cell FAW16991), so its 20 barcodes must
    pair up. This step uses that repeat as a control.

The model
    In one animal each 10 Mb bin has one maternal haplotype (C or B) and one
    paternal haplotype (H or D). With the counts of step 1, per bin:

        maternal score = share of C's base at C-private SNPs
                         - share of B's base at B-private SNPs     (+1/2 is C, -1/2 is B)
        paternal score = share of H's base at H-private SNPs
                         - share of D's base at D-private SNPs     (+1/2 is H, -1/2 is D)

    This uses all four founders' SNPs, where step 1 used two, so it is less
    noisy. Two barcodes of the same animal have scores that correlate near 1;
    two different animals correlate near 0. A pool of animals, or a barcode
    filled with reads that leaked from other barcodes, has scores near 0 in
    every bin, so the mean size of its scores is small.

The plan (Claude, written before this step was run, after step 1 was seen)
    1. Control: correlate every barcode of HET_Lib4 with every barcode of
       HET3_Lib4_2. Same barcode number is "must match" (20 pairs); different
       numbers are "must not match" (380 pairs).
    2. The same-line threshold is halfway between the lowest "must match" r and
       the highest "must not match" r, if the two do not overlap. If they
       overlap, no threshold is set and the step says so.
    3. With that threshold, barcodes are joined into lines across all runs.
    4. For each line: sex from the pooled depth on Chr X, depth summed over
       its barcodes, and the mean size of its scores (near 1/2 for one animal).

Run from anywhere:  .venv/bin/python UMHET3/macarthur_drive/1b_lines_among_nanopore_barcodes.py
"""

import csv
import os
import sys
import time
import warnings

import numpy

# ---------------------------------------------------------------- settings
REPOSITORY = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = "UMHET3/macarthur_drive"
BY_BIN = OUT + "/1_founder_alleles_by_bin.tsv"
BY_BARCODE = OUT + "/1_founder_alleles_by_barcode.tsv"
MIN_BIN_OBSERVATIONS = 30  # bases counted per founder in a bin before the bin is scored
MIN_SHARED_BINS = 60  # scored values two barcodes must share before they are compared
CONTROL = ("HET_Lib4", "HET3_Lib4_2")  # one library, sequenced twice on flow cell FAW16991


def read_table(path):
    with open(path) as handle:
        return list(csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"))


def main():
    os.chdir(REPOSITORY)
    started = time.time()

    # ------------------------------------------------ step 1: scores per bin
    counts = {}
    for row in read_table(BY_BIN):
        if row["chromosome"] == "X" or row["barcode"] == "unclassified":
            continue
        key = (row["library"], row["barcode"])
        counts.setdefault(key, []).append([int(row[f"{f}_{w}"]) for f in "CBHD" for w in ("own", "other")])
    scores = {}
    for key, table in counts.items():
        table = numpy.array(table, dtype=float).reshape(-1, 4, 2)
        total = table.sum(axis=2)
        share = table[:, :, 0] / numpy.maximum(total, 1)
        maternal = numpy.where(total[:, :2].min(axis=1) >= MIN_BIN_OBSERVATIONS, share[:, 0] - share[:, 1], numpy.nan)
        paternal = numpy.where(total[:, 2:].min(axis=1) >= MIN_BIN_OBSERVATIONS, share[:, 2] - share[:, 3], numpy.nan)
        scores[key] = numpy.concatenate([maternal, paternal])

    def correlation(first, second):
        both = ~numpy.isnan(scores[first]) & ~numpy.isnan(scores[second])
        if both.sum() < MIN_SHARED_BINS:
            return None
        return float(numpy.corrcoef(scores[first][both], scores[second][both])[0, 1])

    # ------------------------------------------------------ step 2: control
    must_match, must_not = [], []
    for first in sorted(k for k in scores if k[0] == CONTROL[0]):
        for second in sorted(k for k in scores if k[0] == CONTROL[1]):
            r = correlation(first, second)
            if r is not None:
                (must_match if first[1] == second[1] else must_not).append((r, first[1], second[1]))
    lowest_match = min(must_match)[0]
    highest_other = max(must_not)[0]
    threshold = (lowest_match + highest_other) / 2 if lowest_match > highest_other else None

    # ------------------------------------------------------- step 3: lines
    names = sorted(scores)
    pairs = []
    for i, first in enumerate(names):
        for second in names[i + 1:]:
            r = correlation(first, second)
            if r is not None:
                pairs.append((r, first, second))
    line_of = {name: name for name in names}

    def root(name):
        while line_of[name] != name:
            name = line_of[name]
        return name

    if threshold is not None:
        for r, first, second in pairs:
            if r >= threshold:
                line_of[root(second)] = root(first)
    lines = {}
    for name in names:
        lines.setdefault(root(name), []).append(name)

    barcode = {(row["library"], row["barcode"]): row for row in read_table(BY_BARCODE)}
    autosome_length, x_length = 2_460e6, 169e6  # GRCm39, rounded; used only to pool the X ratio
    table = []
    for members in lines.values():
        gb = sum(float(barcode[m]["aligned_Gb"]) for m in members)
        depth = sum(float(barcode[m]["autosome_depth"]) for m in members)
        x_depth = sum(float(barcode[m]["autosome_depth"]) * float(barcode[m]["x_to_autosome_depth"]) for m in members)
        x_ratio = x_depth / depth if depth else float("nan")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # a bin that no member scored stays empty
            pooled = numpy.nanmean(numpy.array([scores[m] for m in members]), axis=0)
        size = float(numpy.nanmean(numpy.abs(pooled)))
        within = [r for r, a, b in pairs if a in members and b in members]
        sex = "F" if x_ratio >= 0.80 else "M" if x_ratio <= 0.60 else "unclear"
        animal = "one animal" if size >= 0.35 else "mixture or leaked reads" if size < 0.25 else "unclear"
        table.append((members, gb, depth, x_ratio, sex, size, animal, min(within) if within else None))
    table.sort(key=lambda row: (row[0][0][0] != "HET3_Lib3", row[0]))

    # ------------------------------------------------------- step 4: write
    with open(f"{OUT}/1b_lines.tsv", "w") as out:
        out.write("# EXPLORATORY. MEF lines among the Nanopore barcodes: barcodes joined by the correlation of their 10 Mb haplotype scores\n")
        out.write("# Written by 1b_lines_among_nanopore_barcodes.py\n")
        out.write("line\tbarcodes\tbarcodes_joined\taligned_Gb\tautosome_depth\tx_to_autosome_depth\tsex\tmean_score_size\tone_animal\tlowest_r_within_line\n")
        for number, (members, gb, depth, x_ratio, sex, size, animal, lowest) in enumerate(table, start=1):
            out.write(
                f"{number}\t" + "; ".join(f"{library} {code}" for library, code in members)
                + f"\t{len(members)}\t{gb:.2f}\t{depth:.3f}\t{x_ratio:.2f}\t{sex}\t{size:.3f}\t{animal}\t"
                + (f"{lowest:.3f}" if lowest is not None else "") + "\n"
            )

    with open(f"{OUT}/1b_lines_run_info.txt", "w") as info:
        def say(text=""):
            print(text)
            info.write(text + "\n")

        say("1b_lines_among_nanopore_barcodes.py   (EXPLORATORY: added after step 1 was seen)")
        say(f"Run on {time.strftime('%Y-%m-%d %H:%M')}, {time.time() - started:.0f} seconds")
        say(f"Python {sys.version.split()[0]}, numpy {numpy.__version__}")
        say(f"Settings: bins scored at {MIN_BIN_OBSERVATIONS} bases per founder; pairs compared on {MIN_SHARED_BINS} shared values or more")
        say()
        say(f"Control: {CONTROL[0]} against {CONTROL[1]} (one library, sequenced twice)")
        say(f"  same barcode number, must match: {len(must_match)} pairs, r from {lowest_match:.3f} to {max(must_match)[0]:.3f}")
        say(f"  different numbers, must not match: {len(must_not)} pairs, r from {min(must_not)[0]:.3f} to {highest_other:.3f}")
        if threshold is None:
            say("  The two overlap, so no same-line threshold was set and no barcodes were joined.")
        else:
            say(f"  Same-line threshold, halfway between: r >= {threshold:.3f}")
        say()
        joined = [r for r, _, _ in pairs if threshold is not None and r >= threshold]
        apart = [r for r, _, _ in pairs if threshold is None or r < threshold]
        say(f"All pairs compared: {len(pairs)}; joined: {len(joined)}; highest r among pairs not joined: {max(apart):.3f}")
        say(f"Barcodes scored: {len(names)}; lines: {len(table)}")
        say(f"  one animal: {sum(row[6] == 'one animal' for row in table)}; mixture or leaked reads: "
            f"{sum(row[6] == 'mixture or leaked reads' for row in table)}; unclear: {sum(row[6] == 'unclear' for row in table)}")
        say(f"  sex: F {sum(row[4] == 'F' for row in table)}, M {sum(row[4] == 'M' for row in table)}, unclear {sum(row[4] == 'unclear' for row in table)}")
        say()
        say("line  Gb     depth  X:A   sex      score  one animal?               barcodes")
        for number, (members, gb, depth, x_ratio, sex, size, animal, lowest) in enumerate(table, start=1):
            say(f"{number:4d}  {gb:5.2f}  {depth:5.2f}  {x_ratio:4.2f}  {sex:7s}  {size:5.3f}  {animal:24s}  "
                + "; ".join(f"{library} {code[-2:]}" for library, code in members))


if __name__ == "__main__":
    main()
