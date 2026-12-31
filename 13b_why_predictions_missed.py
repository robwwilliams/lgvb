#
# 13b_why_predictions_missed.py - Why did three of the ten predictions of step 13a not hold?
#
# EXPLORATORY. Written by Claude (Fable 5.2) for Rob Williams on 30 December 2026, AFTER the results of step 13a were seen.
# Nothing here was planned before the count, so nothing here is a test: it describes the places that step 13a scored.
#
#   What did not hold in step 13a (the reads of the 2008 DBA/2J mouse at 64,000 places of database 5.18):
#     B  SNPs made sure by the BXD strains: 92.5% homozygous variant (predicted 95% or more); 7.3% heterozygous.
#     E1 SNPs still in doubt, two alleles: 10.4% homozygous variant (predicted 20% to 70%); 56.3% heterozygous.
#     F  control indels, DBA/2J surely reference: 96.3% homozygous reference (predicted 98% or more); 2.4% homozygous variant.
#
#   Question 1, for B and E1. An inbred mouse should not be heterozygous. Where its reads show two alleles, the usual cause is
#   that the stretch lies in the genome more than once, and reads of both copies are placed on one. If so, the places called
#   heterozygous should (a) carry more reads than the places called homozygous, (b) have more reads set aside for low mapping
#   quality, and (c) lie more often where database 5.18 marks a duplication (column in_duplication).
#
#   Question 2, for F. Step 13a compares a read with two sequences only: the reference, and the reference with the allele of
#   the row. Its header says that other variants beside the place cost a read the same against both. That holds for a SNP
#   beside the place. It does not hold where DBA/2J carries ANOTHER allele at the same place, for example an insertion of
#   five bases where the row lists one of nine: its reads fit the row's allele better than the reference and carry neither.
#   If so, the control indels called variant should mostly have another row of table variant within NEAR bases where 5.18
#   gives DBA/2J a call other than the reference, and the control should hold among the places that have none.
#
#   Measures. For each set, kind and genotype of step 13a: the number of places, the median number of reads that fit one
#   sequence better, the median number set aside for low mapping quality, the median share of reads that fit the variant, and
#   the share of places that 5.18 marks in_duplication. Then, for each set and kind, the shares of the three genotypes among
#   places with and without such a neighboring row.
#
# Reads:   UMHET3/variant_browser/dba2j_2008_reads_site_calls.tsv.gz (step 13a); data/local/founder_db/UMHET3_founder_variants_v5.18_mm10.sqlite
# Writes:  UMHET3/variant_browser/dba2j_2008_reads_exploratory.tsv and dba2j_2008_reads_exploratory_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I UMHET3/variant_browser/13b_why_predictions_missed.py
#
import collections, datetime, gzip, platform, sqlite3, statistics

# ---- Settings ----------------------------------------------------------------------------------------------------------------------------
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.18_mm10.sqlite"
CALLS = "UMHET3/variant_browser/dba2j_2008_reads_site_calls.tsv.gz"
NEAR = 30                                                                              # bases on each side of the row's position
GENOTYPES = ["homozygous variant", "heterozygous", "homozygous reference"]
TABLE, RUN_RECORD = "UMHET3/variant_browser/dba2j_2008_reads_exploratory.tsv", "UMHET3/variant_browser/dba2j_2008_reads_exploratory_run_info.txt"


def main():
    database = sqlite3.connect("file:%s?mode=ro" % DATABASE, uri=True); database.row_factory = sqlite3.Row

    # ---- Step 1: the places of step 13a, each with what 5.18 says around it ----
    places = []
    with gzip.open(CALLS, "rt", encoding="utf-8") as handle:
        columns = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            place = dict(zip(columns, line.rstrip("\n").split("\t")))
            for name in ("position", "reads_fit_variant", "reads_fit_reference", "reads_low_mapping_quality"): place[name] = int(place[name])
            own = place["id"]                                                          # a row of table variant, or "BXD<id>" of table bxd_variant (set G)
            if own.startswith("BXD"): place["in_duplication"] = database.execute("SELECT in_duplication FROM bxd_variant WHERE id = ?", (int(own[3:]),)).fetchone()[0]
            else: place["in_duplication"] = database.execute("SELECT in_duplication FROM variant WHERE id = ?", (int(own),)).fetchone()[0]
            near = database.execute("SELECT id, ref, call_D FROM variant WHERE chromosome = ? AND position BETWEEN ? AND ?", (place["chromosome"], place["position"] - NEAR, place["position"] + NEAR)).fetchall()
            place["other_allele_near"] = any(str(row["id"]) != own and row["call_D"] not in ("", row["ref"]) for row in near)
            places.append(place)

    # ---- Step 2: question 1, by set, kind and genotype ----
    lines = ["13b_why_predictions_missed.py, run %s on %s (Python %s)" % (datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), platform.node(), platform.python_version()),
             "EXPLORATORY: written after the results of step 13a were seen. It describes the %s places that step 13a scored; it tests nothing." % format(len(places), ","), "",
             "Question 1. Are the places called heterozygous in an inbred mouse duplicated stretches?",
             "%-4s %-6s %-21s %7s %12s %14s %14s %15s" % ("set", "kind", "genotype (step 13a)", "places", "median reads", "median low MQ", "median share v", "in_duplication")]
    groups = collections.defaultdict(list)
    for place in places: groups[(place["kind"], place["set"], place["genotype"])].append(place)
    with open(TABLE, "w", encoding="utf-8") as table:
        table.write("# Written by 13b_why_predictions_missed.py. EXPLORATORY: added after the results of step 13a were seen.\n")
        table.write("question\tset\tkind\tgroup\tplaces\tmedian_reads_fit_one_better\tmedian_reads_low_mapping_quality\tmedian_share_fit_variant\tshare_in_duplication\tshare_homozygous_variant\tshare_heterozygous\tshare_homozygous_reference\n")
        for (kind, name, genotype), group in sorted(groups.items(), key=lambda item: (item[0][0] != "SNP", item[0][1], (GENOTYPES + ["too few reads"]).index(item[0][2]))):
            if genotype == "too few reads": continue
            reads = [p["reads_fit_variant"] + p["reads_fit_reference"] for p in group]
            values = (len(group), statistics.median(reads), statistics.median(p["reads_low_mapping_quality"] for p in group),
                      statistics.median(p["reads_fit_variant"] / (p["reads_fit_variant"] + p["reads_fit_reference"]) for p in group), sum(1 for p in group if p["in_duplication"] == 1) / len(group))
            lines.append("%-4s %-6s %-21s %7d %12.0f %14.0f %14.2f %14.1f%%" % (name, kind, genotype, values[0], values[1], values[2], values[3], 100 * values[4]))
            table.write("1\t%s\t%s\t%s\t%d\t%.1f\t%.1f\t%.3f\t%.4f\t\t\t\n" % ((name, kind, genotype) + values))

        # ---- Step 3: question 2, by set and kind, with and without another allele of DBA/2J's near ----
        lines += ["", "Question 2. Does another allele of DBA/2J's at the same place explain the control indels called variant?",
                  "\"Another allele near\": another row of table variant within %d bases where 5.18 gives DBA/2J a call other than the reference, sure or in doubt." % NEAR,
                  "%-4s %-6s %-23s %7s | %11s %13s %11s" % ("set", "kind", "group", "scored", "hom variant", "heterozygous", "hom ref")]
        split = collections.defaultdict(collections.Counter)
        for place in places:
            if place["genotype"] != "too few reads": split[(place["kind"], place["set"], place["other_allele_near"])][place["genotype"]] += 1
        for (kind, name, flag), count in sorted(split.items(), key=lambda item: (item[0][0] != "SNP", item[0][1], item[0][2])):
            scored = sum(count.values()); shares = [count[g] / scored for g in GENOTYPES]
            label = "another allele near" if flag else "no other allele near"
            lines.append("%-4s %-6s %-23s %7d | %10.2f%% %12.2f%% %10.2f%%" % (name, kind, label, scored, 100 * shares[0], 100 * shares[1], 100 * shares[2]))
            table.write("2\t%s\t%s\t%s\t%d\t\t\t\t\t%.5f\t%.5f\t%.5f\n" % (name, kind, label, scored, shares[0], shares[1], shares[2]))
        control = [p for p in places if p["set"] == "F" and p["kind"] == "indel" and p["genotype"] == "homozygous variant"]
        lines += ["", "Of the %d control indels called homozygous variant, %d have another allele of DBA/2J's near." % (len(control), sum(1 for p in control if p["other_allele_near"]))]
    with open(RUN_RECORD, "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
