#
# 2e_haplotype_blocks.py - Step 2e of the UM-HET3 & BXD Variant Browser: haplotype blocks of the four founders, variant by variant
#
# Plan by Claude (Opus 5.5), 8 December 2026, approved by Rob Williams the same day ("Suggestion 1 = brilliant. Let's do that.").
# Exploratory.
#   - Model: a hidden Markov chain along each locus whose hidden state is one of the 15 ways to split the founders C, B, H, D into groups
#     (a partition). A variant's pattern (which founders share an allele) is expected if it only separates founders the partition keeps
#     apart. Each partition spreads its probability evenly over the patterns it allows, so a finer partition pays for allowing more
#     (an Occam penalty): all four distinct is chosen only where the variants demand it. Any other pattern is a mismatch (a new mutation,
#     an old difference, an error), with probability MISMATCH. Moving to another partition costs SWITCH. The Viterbi path gives the blocks.
#   - Two chains (Rob: "a sensitive chain or a mellow chain and let the user decide on their level of smoothing"): sensitive and mellow.
#   - Variants: confident SNPs and indels, and structural variants with calls in all three of C, H, D; not inside a segmental
#     duplication of the reference (their calls are largely false heterozygotes). Runs of variants with one pattern are taken together.
#   - Per block: distinct haplotypes (1-4); genotypes told apart in UM-HET3 (mother's C vs B times father's H vs D; 3 when CH and BD
#     or BH and CD are the same pair); effective number of haplotypes, 1 / sum of squared group shares (each founder a quarter).
#   - Per locus: number of blocks, median length, and the three measures' mean and SD weighted by block length, and at the peak block.
#
# Inputs:  the database (steps 2, 2b, 2d); loci_mm10.txt and bxd_loci_draft_mm10.txt
# Writes:  UMHET3/variant_browser/haplotype_blocks.tsv and haplotype_block_summary.tsv (in git)
# Run from the top of the repository:   .venv/bin/python -I UMHET3/variant_browser/2e_haplotype_blocks.py        (needs numpy)
#

import csv, math, sqlite3, statistics
import numpy

DATABASE = "file:data/local/founder_db/UMHET3_founder_variants_v5.20_mm10.sqlite?mode=ro"    # 5.20 (30 December 2026): again, after step 2zd; 5.15 (28 December 2026): built again from the calls filled in step 2r; first built on 5.2
FOLDER = "UMHET3/variant_browser/"
CHAINS = {"sensitive": (0.02, 1e-3), "mellow": (0.05, 1e-6)}                          # (MISMATCH, SWITCH)


def partitions(items):                                                                 # every way to split the items into groups
    if not items: yield []; return
    first, rest = items[0], items[1:]
    for smaller in partitions(rest):
        for i in range(len(smaller)): yield smaller[:i] + [[first] + smaller[i]] + smaller[i + 1:]
        yield [[first]] + smaller


STATES = [sorted(sorted(g) for g in p) for p in partitions([0, 1, 2, 3])]              # founders 0 C, 1 B, 2 H, 3 D
GROUP = [[next(i for i, g in enumerate(p) if f in g) for f in range(4)] for p in STATES]


def allows(state, pattern):                                                           # founders kept together share the allele
    return all(pattern[a] == pattern[b] for a in range(4) for b in range(4) if GROUP[state][a] == GROUP[state][b])


def normal(labels):                                                                    # as the database writes a pattern: alleles numbered by first appearance
    seen = []
    for x in labels:
        if x not in seen: seen.append(x)
    return "".join(str(seen.index(x)) for x in labels)


PATTERNS = sorted({normal(p) for p in __import__("itertools").product("0123", repeat=4)} - {"0000"})   # the 14 patterns a variant can have
ALLOWED = [sum(1 for p in PATTERNS if allows(s, p)) for s in range(15)]   # 0, 1, 4 or 14


def measures(state):
    g = GROUP[state]; groups = len(STATES[state])
    mother, father = g[0] != g[1], g[2] != g[3]
    told = 1 if not (mother or father) else 2 if not (mother and father) else 3 if (g[0] == g[2] and g[1] == g[3]) or (g[0] == g[3] and g[1] == g[2]) else 4
    return groups, told, round(1 / sum((len(x) / 4) ** 2 for x in STATES[state]), 3)


def runs(database, chromosome, start, end):                                           # (position of first, of last, pattern, count)
    rows = database.execute("SELECT position, pattern FROM variant WHERE chromosome = ? AND position BETWEEN ? AND ? AND confident = 1 AND pattern IS NOT NULL"
                            " AND coalesce(in_duplication, 0) = 0 UNION ALL SELECT start, pattern FROM structural_variant WHERE chromosome = ? AND start BETWEEN ? AND ?"
                            " AND confident = 1 AND pattern IS NOT NULL ORDER BY 1", (chromosome, start, end, chromosome, start, end)).fetchall()
    out = []
    for position, pattern in rows:
        if out and out[-1][2] == pattern: out[-1][1] = position; out[-1][3] += 1
        else: out.append([position, position, pattern, 1])
    return out


def viterbi(blocks_in, mismatch, switch):
    emit = {}
    for _, _, pattern, _ in blocks_in:
        if pattern not in emit: emit[pattern] = numpy.array([math.log((1 - mismatch) / ALLOWED[s]) if ALLOWED[s] and allows(s, pattern) else math.log(mismatch / len(PATTERNS)) for s in range(15)])
    stay, move = math.log(1 - switch), math.log(switch / 14)
    trans = numpy.full((15, 15), move); numpy.fill_diagonal(trans, stay)
    score = emit[blocks_in[0][2]] * blocks_in[0][3]; back = []
    for _, _, pattern, count in blocks_in[1:]:
        candidates = score[:, None] + trans
        back.append(candidates.argmax(0)); score = candidates.max(0) + emit[pattern] * count
    path = [int(score.argmax())]
    for pointers in reversed(back): path.append(int(pointers[path[-1]]))
    return path[::-1]


def loci():
    for name in ("loci_mm10.txt", "bxd_loci_draft_mm10.txt"):
        with open(FOLDER + name) as handle:
            for row in csv.DictReader((l for l in handle if not l.startswith("#")), delimiter="\t"):
                yield row["locus"], row["chromosome"], float(row["proximal_mb"]), float(row["peak_mb"]), float(row["distal_mb"])


def build():
    database = sqlite3.connect(DATABASE, uri=True)
    blocks_out = open(FOLDER + "haplotype_blocks.tsv", "w"); summary_out = open(FOLDER + "haplotype_block_summary.tsv", "w")
    blocks_out.write("# Haplotype blocks of the four founders, by 2e_haplotype_blocks.py (exploratory; see its header). Founder groups: C B H D.\n"
                     "chain\tlocus\tchromosome\tstart\tend\tgroups\thaplotypes\tgenotypes_told_apart\teffective_haplotypes\tvariants\tmismatches\n")
    summary_out.write("# Per locus, from haplotype_blocks.tsv: means and SDs weighted by block length (exploratory).\n"
                      "chain\tlocus\tblocks\tmedian_kb\thaplotypes_mean\thaplotypes_sd\tgenotypes_mean\tgenotypes_sd\teffective_mean\teffective_sd\tpeak_haplotypes\tpeak_genotypes\tpeak_effective\n")
    for locus, chromosome, start, peak, end in loci():
        found = runs(database, chromosome, int(start * 1e6), int(end * 1e6))
        if not found: continue
        for chain, (mismatch, switch) in CHAINS.items():
            path = viterbi(found, mismatch, switch); blocks = []
            for i, state in enumerate(path):
                count, wrong = found[i][3], 0 if allows(state, found[i][2]) else found[i][3]
                if blocks and blocks[-1]["state"] == state: b = blocks[-1]; b["end"] = found[i][1]; b["variants"] += count; b["mismatches"] += wrong
                else: blocks.append({"state": state, "start": found[i][0], "end": found[i][1], "variants": count, "mismatches": wrong})
            for i in range(len(blocks) - 1): blocks[i]["end"] = blocks[i + 1]["start"] = (blocks[i]["end"] + blocks[i + 1]["start"]) // 2
            blocks[0]["start"], blocks[-1]["end"] = int(start * 1e6), int(end * 1e6)
            lengths, values = [], []
            for b in blocks:
                h, g, e = measures(b["state"]); lengths.append(b["end"] - b["start"] + 1); values.append((h, g, e))
                blocks_out.write("%s\t%s\t%s\t%d\t%d\t%s\t%d\t%d\t%.3f\t%d\t%d\n" % (chain, locus, chromosome, b["start"], b["end"], " | ".join("=".join("CBHD"[f] for f in x) for x in STATES[b["state"]]), h, g, e, b["variants"], b["mismatches"]))
            total = sum(lengths); stats = []
            for k in range(3):
                mean = sum(l * v[k] for l, v in zip(lengths, values)) / total
                stats += [mean, math.sqrt(sum(l * (v[k] - mean) ** 2 for l, v in zip(lengths, values)) / total)]
            at_peak = next(v for b, v in zip(blocks, values) if b["start"] <= peak * 1e6 <= b["end"])
            summary_out.write("%s\t%s\t%d\t%.0f\t%s\t%d\t%d\t%.2f\n" % (chain, locus, len(blocks), statistics.median(lengths) / 1000, "\t".join("%.2f" % s for s in stats), at_peak[0], at_peak[1], at_peak[2]))
        print(locus, len(found), "runs", flush=True)


if __name__ == "__main__": build()
