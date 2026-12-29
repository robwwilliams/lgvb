#
# 10a_indels_by_length_and_window.py - Every indel call of DBA/2J on Chr 19, by its length, by how far it can slide, and by the state of its call
#
# Written by Claude (Fable 5.2) for Rob Williams, 29 December 2026. Descriptive and exploratory, and added after results were
# seen: step 10's table of all Chr 19 indels by window length showed that the share of two-allele calls does not rise
# steadily with the window alone (57% where the indel cannot slide at all, 49% for windows of 6 to 10 bp, 98% above 20 bp).
# A first look by the indel's own length explained it (28% at 1 bp, 71% at 2 bp, 87% at 6 to 10 bp), so the table is written
# out properly here, for the two explanatory figures (steps 10c and 10d).
#
#   The model, from step 10. A read shows an indel only if enough of it lies beyond the indel on both sides. "Enough" grows
#   with the indel's length (a longer gap costs the aligner more, so it prefers mismatches or a clipped end for longer) and
#   with the window, the stretch of repeated sequence within which the indel can sit (a read that ends inside it cannot tell).
#   The more reads fail to show the indel, the more often a pileup caller sees two alleles.
#
#   The step. Every indel of Chr 19 in database 5.17 at which the callset (bcftools 1.9) called DBA/2J with one allele that
#   differs from the reference, either surely ("sure, differs from B") or beside the reference ("two alleles"): its kind,
#   its length, its window (code of step 10), the length of its repeat unit where the database marks a tandem repeat, the
#   callset's read depth for DBA/2J, and the verdict of the sequenced BXD strains (step 2v). Counted, not sampled.
#   Beside the counts, for the indels the strains could judge: the number of BXD samples with the D haplotype there and a call,
#   and how many of those GATK called heterozygous. That shows where joint GATK calls of 153 strains still falter (expected,
#   before looking: in the longer windows).
#
# Inputs:  data/local/founder_db/UMHET3_founder_variants_v5.17_mm10.sqlite (read only); the reference of Chr 19 in step 10's cache
# Writes:  UMHET3/variant_browser/dba2j_indels_by_length_and_window.tsv       one row per combination, with the number of indels
#          UMHET3/variant_browser/dba2j_indels_by_length_and_window_run_info.txt
# Run from the top of the repository:   nice -n 10 .venv/bin/python -I UMHET3/variant_browser/10a_indels_by_length_and_window.py
#
import collections, datetime, glob, importlib.util, os, platform, sqlite3, statistics, time

# ---- Settings --------------------------------------------------------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.17_mm10.sqlite"
LOCAL = "data/local/mgp_dba2j_reads_2026-12-29"
TABLE = "UMHET3/variant_browser/dba2j_indels_by_length_and_window.tsv"
RUN_RECORD = "UMHET3/variant_browser/dba2j_indels_by_length_and_window_run_info.txt"
CHROMOSOME = "19"
LENGTHS = [(1, 1), (2, 2), (3, 5), (6, 10), (11, 20), (21, 60)]                         # bands of the indel's length, bp
WINDOWS = [(0, 0), (1, 2), (3, 5), (6, 10), (11, 20), (21, 40), (41, 10 ** 6)]          # bands of the window, bp
STRICT_OR_NEARLY = ("D", "D, with heterozygous calls")                                 # verdicts of step 2v under which the strains place an indel on the D haplotype as a plain allele


def load(name):                                                                        # another step of this folder, as a module
    spec = importlib.util.spec_from_file_location(name.split(".")[0].replace("-", "_"), os.path.join(HERE, name))
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def band(value, bands): return [b for b in bands if b[0] <= value <= b[1]][0]
def words(b): return "%d" % b[0] if b[0] == b[1] else "over %d" % (b[0] - 1) if b[1] >= 10 ** 6 else "%d to %d" % b


def main():
    started = time.time()
    step10 = load("10_reads_at_doubtful_indels.py"); step2v = step10.step2v
    cached = glob.glob(os.path.join(LOCAL, "ref_cache", "*", "*", "*"))
    assert len(cached) == 1, "expected the one cached chromosome of step 10, found %d files" % len(cached)
    reference = step10.referenceOf(cached[0])
    database = sqlite3.connect("file:%s?mode=ro" % DATABASE, uri=True); database.row_factory = sqlite3.Row
    rows = database.execute("SELECT position, ref, alt, call_B, call_D, call_before_fill, depth_D, bxd_strains, bxd_d_samples, bxd_d_homozygous, bxd_d_heterozygous, repeat_class, repeat_unit FROM variant WHERE chromosome = ? AND kind = 'indel' ORDER BY position", (CHROMOSOME,)).fetchall()
    database.close()
    tally, depths, samples = collections.Counter(), collections.defaultdict(list), collections.defaultdict(lambda: [0, 0, 0])
    for row in rows:
        original = [part[2:] for part in (row["call_before_fill"] or "").split(";") if part.startswith("D:")]    # the callset's own call, where a later step changed it
        call_d = original[0] if original else (row["call_D"] or "")
        state = step2v.D_STATES[step2v.stateOfD(call_d, row["call_B"] or "")]
        if state not in ("sure, differs from B", "two alleles"): continue
        alleles = [allele for allele in call_d.replace("?", "").split("/") if allele and allele != row["ref"]]
        if len(alleles) != 1: continue
        found = step10.window(reference, row["position"], row["ref"], alleles[0])
        if found is None: continue
        kind, length, first, last = found
        window_bp = last - first - (length if kind == "deletion" else 0)
        unit = len(row["repeat_unit"]) if row["repeat_class"] in ("STR", "VNTR") and row["repeat_unit"] else 0
        key = (kind, band(length, LENGTHS), band(window_bp, WINDOWS), state, min(unit, 7), row["bxd_strains"] or "")
        tally[key] += 1
        if row["bxd_d_samples"]:
            for at, column in enumerate(("bxd_d_samples", "bxd_d_homozygous", "bxd_d_heterozygous")): samples[key][at] += row[column] or 0
        depths[state].append(row["depth_D"] or 0)
    with open(TABLE, "w", encoding="utf-8") as out:
        out.write("kind\tlength_bp\twindow_bp\tcall_of_dba2j_in_callset\trepeat_unit_bp\tverdict_of_bxd_strains\tindels\tbxd_d_samples\tbxd_d_homozygous\tbxd_d_heterozygous\n")
        for key, n in sorted(tally.items()):
            kind, length, window_bp, state, unit, verdict = key
            out.write("%s\t%s\t%s\t%s\t%d\t%s\t%d\t%d\t%d\t%d\n" % ((kind, words(length), words(window_bp), state, unit, verdict, n) + tuple(samples[key])))

    def share(test):
        two = sum(n for key, n in tally.items() if test(key) and key[3] == "two alleles"); total = sum(n for key, n in tally.items() if test(key))
        return "%5.1f%% of %6s" % (100.0 * two / total, format(total, ",")) if total else "%16s" % "-"
    lines = ["10a_indels_by_length_and_window.py, run %s on %s (%s, Python %s), %.0f seconds" % (datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.platform(), platform.python_version(), time.time() - started),
             "Descriptive and exploratory; added after results of step 10 were seen (see the header of the code).", "",
             "Chr %s: %s indels at which the callset called DBA/2J with one allele that differs from the reference; %s of them (%.1f%%) with two alleles." % (
                 CHROMOSOME, format(sum(tally.values()), ","), format(sum(n for key, n in tally.items() if key[3] == "two alleles"), ","), 100.0 * sum(n for key, n in tally.items() if key[3] == "two alleles") / sum(tally.values())),
             "Read depth of DBA/2J in the callset: " + "; ".join("%s: median %d, quartiles %d and %d" % (state, statistics.median(values), statistics.quantiles(values, n=4)[0], statistics.quantiles(values, n=4)[2]) for state, values in sorted(depths.items())), "",
             "Share of indels with two alleles in the callset, by the indel's length (rows) and its window (columns), in bp",
             "  %-10s " % "length" + " ".join("%16s" % words(w) for w in WINDOWS) + " %16s" % "any window"]
    for length in LENGTHS: lines.append("  %-10s " % words(length) + " ".join(share(lambda key, l=length, w=w: key[1] == l and key[2] == w) for w in WINDOWS) + " " + share(lambda key, l=length: key[1] == l))
    lines.append("  %-10s " % "any length" + " ".join(share(lambda key, w=w: key[2] == w) for w in WINDOWS) + " " + share(lambda key: True))
    lines += ["", "The same for deletions and for insertions, any window: " + "; ".join("%s %s" % (kind, share(lambda key, k=kind: key[0] == k).strip()) for kind in ("deletion", "insertion"))]
    lines += ["", "GATK's calls in the BXD samples with the D haplotype, at indels whose verdict is D or D with heterozygous calls: share called heterozygous, by window",
              "  " + "; ".join("%s bp: %.2f%% of %s calls" % (words(w), 100.0 * sum(v[2] for k, v in samples.items() if k[2] == w and k[5] in STRICT_OR_NEARLY) / max(sum(v[0] for k, v in samples.items() if k[2] == w and k[5] in STRICT_OR_NEARLY), 1),
                                 format(sum(v[0] for k, v in samples.items() if k[2] == w and k[5] in STRICT_OR_NEARLY), ",")) for w in WINDOWS)]
    with open(RUN_RECORD, "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
