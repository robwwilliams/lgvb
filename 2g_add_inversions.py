#
# 2g_add_inversions.py - Step 2g of the UM-HET3 & BXD Variant Browser: the large inversions suspected in UM-HET3 mice
#
# Written by Claude (Opus 5.5) for Rob Williams, 9 December 2026. Rob: "In the UM-HET3 we discovered what we think are large
# inversion. They should be incorporated in SQLite in some way if possible."
#   - Source: Arends et al. 2026, Supplementary Table 8, "Regions with significant signs of recombination suppression likely to be
#     large inversions" (18 August 2025, RWW and DA). 13 regions, mm10 (GRCm38), each with the recombination fraction observed
#     in an 8-marker window and the fraction expected from the genetic map, and a chi-square on 1 df assuming 2,500 meioses.
#   - Mat: suppressed in the meioses of the mothers (CByB6F1/J), so BALB/cByJ (C) and C57BL/6J (B) may differ in orientation.
#     Pat: in the meioses of the fathers (C3D2F1/J), so C3H/HeJ (H) and DBA/2J (D) may. Which founder carries the inverted
#     order is not known from recombination alone.
#   - Added beside each region, from the database (none of it changes the region):
#       the long-read inversions of Ferraj et al. 2023 inside it (PAV calls, 50 bp to tens of kb: PAV does not call
#       megabase inversions, so their absence says nothing against the region);
#       the segmental duplications within 500 kb of each end (inversions often arise between inverted repeats);
#       the Vita and Soma loci of Arends et al. 2026 that overlap it;
#       how alike the two founders compared are inside it: the share of 100 kb bins in which they differ at 20 confident SNPs
#       or fewer (the rule of step 3), and their mean number of differing SNPs per bin. Where they are alike, a marker cannot
#       tell which of the two a mouse inherited, so a crossover there cannot be seen, and recombination looks suppressed
#       whether or not there is an inversion. A high share is a reason for caution, not a verdict.
#   - Table inversion of the database (written again on every run); the page shows the regions on the strip (step 3).
#
# Inputs (not in git):  data/local/Arends_Supplementary_Tables_10Apr2026/S_Table_8_Large_Inversions_in_UM-HET3_19Aug2025.xlsx;
#                       the database of steps 2 to 2f and 3
# Writes:               table inversion; inversions_run_info.txt (in git)
# Run from the top of the repository:   .venv/bin/python -I 2g_add_inversions.py     (needs openpyxl; 2 seconds)
#

import datetime, hashlib, sqlite3
import openpyxl

TABLE_8 = "data/local/Arends_Supplementary_Tables_10Apr2026/S_Table_8_Large_Inversions_in_UM-HET3_19Aug2025.xlsx"
DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.2_mm10.sqlite"
RUN_RECORD = "inversions_run_info.txt"
HEADER = ["Index", "Parental Type", "Chr", "Proximal_Mb", "Distal_Mb", "Size_Mb", "Rec Fraction (obs)", "Rec Fraction (exp)", "Chi 2", "P value", "Notes"]
DUPLICATION_REACH = 500000                                                             # bp on each side of each end
FOUNDERS_COMPARED = {"Mat": "C vs B (BALB/cByJ vs C57BL/6J), the maternal meioses", "Pat": "H vs D (C3H/HeJ vs DBA/2J), the paternal meioses"}


### Step 1: the 13 regions, as the table gives them
sheet = openpyxl.load_workbook(TABLE_8, data_only=True).worksheets[0]
rows, header_row = [], None
for values in sheet.iter_rows(values_only=True):
    cells = [value for value in values if value is not None]
    if cells[:len(HEADER) - 1] == HEADER[:-1]: header_row = [value for value in values]; continue
    if header_row and cells and str(cells[0]).isdigit() and len(cells) >= 10:
        record = {name: values[header_row.index(name)] for name in HEADER}
        rows.append(record)
assert len(rows) == 13, len(rows)
with open(TABLE_8, "rb") as handle: md5 = hashlib.md5(handle.read()).hexdigest()

### Step 2: what the database holds in and around each region
database = sqlite3.connect(DATABASE)
database.executescript("DROP TABLE IF EXISTS inversion; CREATE TABLE inversion (id INTEGER PRIMARY KEY, parental_type TEXT, founders_compared TEXT, chromosome TEXT,"
                       " proximal_mb REAL, distal_mb REAL, size_mb REAL, recombination_observed REAL, recombination_expected REAL, chi_square REAL, p_value REAL, note TEXT,"
                       " long_read_inversions INTEGER, largest_long_read_inversion INTEGER, duplications_at_proximal_end INTEGER, duplications_at_distal_end INTEGER,"
                       " vita_soma_loci TEXT, percent_bins_alike REAL, mean_snps_differing REAL, source TEXT)")
lines = []
for record in rows:
    chromosome, proximal, distal = str(record["Chr"]), float(record["Proximal_Mb"]), float(record["Distal_Mb"])
    start, end = int(round(proximal * 1e6)), int(round(distal * 1e6))
    inversions, largest = database.execute("SELECT COUNT(*), MAX(length) FROM structural_variant WHERE kind = 'INV' AND chromosome = ? AND end >= ? AND start <= ?", (chromosome, start, end)).fetchone()
    near = lambda at: database.execute("SELECT COUNT(*) FROM segmental_duplication WHERE chromosome = ? AND end >= ? AND start <= ?", (chromosome, at - DUPLICATION_REACH, at + DUPLICATION_REACH)).fetchone()[0]
    pair = "differ_CB" if record["Parental Type"] == "Mat" else "differ_HD"
    alike, differing = database.execute("SELECT ROUND(100.0 * SUM(%s <= 20) / COUNT(*), 1), ROUND(AVG(%s), 1) FROM haplotype_bin WHERE chromosome = ? AND start >= ? AND start < ? AND genotypes > 0" % (pair, pair), (chromosome, start, end)).fetchone()
    loci = ", ".join(name for name, in database.execute("SELECT name FROM locus WHERE chromosome = ? AND distal_mb >= ? AND proximal_mb <= ? ORDER BY proximal_mb", (chromosome, proximal, distal)))
    values = (int(record["Index"]), record["Parental Type"], FOUNDERS_COMPARED[record["Parental Type"]], chromosome, proximal, distal, round(distal - proximal, 2),
              float(record["Rec Fraction (obs)"]), float(record["Rec Fraction (exp)"]), float(record["Chi 2"]), float(record["P value"]), record["Notes"] or "",
              inversions, largest, near(start), near(end), loci, alike, differing, "Arends et al. 2026, Supplementary Table 8")
    database.execute("INSERT INTO inversion VALUES (%s)" % ", ".join("?" * len(values)), values)
    lines.append("%2d %s Chr %-2s %7.2f-%7.2f Mb  rec. %.4f obs / %.4f exp  P %.1e  long-read INV %d (largest %s bp)  SD near ends %d/%d  founders alike in %.0f%% of bins (mean %.0f SNPs differ)  loci: %s" % (
        values[0], values[1], chromosome, proximal, distal, values[7], values[8], values[10], inversions, largest or "-", values[14], values[15], alike, differing, loci or "none"))
database.execute("INSERT OR REPLACE INTO source VALUES ('large inversions from', 'Arends et al. 2026, Supplementary Table 8 (recombination suppression in UM-HET3; 13 regions, mm10)')")
database.commit()

with open(RUN_RECORD, "w", encoding="utf-8") as handle:
    handle.write("Run record of 2g_add_inversions.py\ndate: %s\nsource: %s (md5 %s)\n\n" % (datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), TABLE_8, md5))
    handle.write("\n".join(lines) + "\n")
    genome = database.execute("SELECT ROUND(100.0 * SUM(differ_CB <= 20) / COUNT(*)), ROUND(100.0 * SUM(differ_HD <= 20) / COUNT(*)) FROM haplotype_bin WHERE genotypes > 0").fetchone()
    handle.write("\nGenome-wide, for comparison: C and B alike in %.0f%% of bins, H and D in %.0f%%.\n" % genome)
print(open(RUN_RECORD, encoding="utf-8").read())
