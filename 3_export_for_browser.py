#
# 3_export_for_browser.py - Step 3 of the UM-HET3 founder variant database: effective haplotypes along the genome, and the files the viewer reads
#
# Written by Claude (Fable 5.2) for Rob Williams, 7 December 2026. Rob: "What I will do next is evaluate 'effective' haplotype and genotype
# contrasts at all Vita and Soma loci. Then every pair of loci tested for epistasis can have an empirically tweaked df-from 1 to 9."
#
#   - Effective haplotypes. The genome is cut into bins of BIN bp. In each bin, two founders are called alike if they differ at no more
#     than ALIKE_MAX confident SNPs. Founders that are alike share a haplotype there (groups, e.g. "C=B | H | D").
#   - Genotypes that can be told apart. A UM-HET3 mouse is CH, BH, CD or BD. If C and B are alike, CH = BH and CD = BD: two genotypes, 1 d.f.
#     If C = H and B = D, then BH = CD: three genotypes, 2 d.f. The count is 1 to 4; the degrees of freedom of the locus are the count minus 1.
#     This holds for a causal variant that follows the common pattern of its bin. A new mutation or an uncalled structural variant need not.
#   - A bin with fewer than MIN_RECORDS VCF records of any kind is "no data": the VCF holds variants only, so a bin in which all four founders
#     are alike cannot be told from a bin that was not sequenced without the read depth of each founder.
#   - The loci: Tables 1 and 2 of Arends et al. 2026 (sheets of Supplementary Table 1): chromosome, 1.5-LOD interval and peak, mm10.
#   - The page's files: for each locus, the bins of its interval, and its variants: every coding, splice-site and UTR variant of the interval, and
#     every variant of any kind within PEAK_WINDOW bp of the peak. The rest stays in the database.
#
# Inputs (not in git):  data/local/founder_db/UMHET3_founder_variants_v5.5_mm10.sqlite (steps 2 to 2k, 6c); Supplementary Table 1 of Arends et al. 2026
# Input (in git):       curator_notes.tsv, the Curator's Notes, loaded into the table curator_note of the database and onto the page;
#                       output/bxd_loci_named_draft.txt and output/gxd_loci_named_draft.txt, the draft loci of the BXD family (version 23, 11 December 2026,
#                       Rob: "Please produce a v23 with your BXD findings"): exploratory, from the ATHENA job bxd_loci_table; they go to the page only
# Input (not in git):   Supplementary Table 9 of Arends et al. 2026, for the page's LOD bands (version 22.5)
# Input (in git):       QTL/inputs/maps_full, Rob's BXD maps, for the page's BXD bands (version 22.6)
# Input (in git):       bxd_inversions.tsv, two BXD inversions from Rob's slides (version 23.2); with them, not in git: the BXD genotype file,
#                       the markers of Supplementary Table 7 and SEDEF's segmental duplications (data/local/beck_2025), for what is shown at each
# Writes (in git):      data/loci.js, data/genes.js (every gene's position and strand) and data/<locus>.js; loci_mm10.txt; effective_haplotypes_by_locus.txt
#                       bxd_loci_draft_mm10.txt, the draft BXD loci as one plain table for the package
#                       and, only with WRITE_TABLES, the tables curator_note, locus and haplotype_bin of the database (otherwise it is opened read-only and checked)
# Run from the top of the repository:   .venv/bin/python -I 3_export_for_browser.py
#

import csv, datetime, io, itertools, json, math, os, sqlite3, sys, warnings, zipfile
import openpyxl
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import browser_rows                                                                     # the page's rows, built as 5_serve.py builds them

DATABASE = "data/local/founder_db/UMHET3_founder_variants_v5.12_mm10.sqlite"                # 5.9: 5.7 (step 2m, tandem repeats) with new Curator's Notes (5.8, 5.9); 5.6 added only a table the page reads from data/aging.js
LOCUS_TABLES = "data/local/Arends_Supplementary_Tables_10Apr2026/S_Table_1_All_genes_in_loci_overview_Excel.xlsx"
LOD_TABLES = "data/local/Arends_Supplementary_Tables_10Apr2026/S_Table_9_Vita_mapping_results_18Aug2025.xlsx"   # LOD of every marker at every T-age (version 22.5)
BXD_MAPS = [("QTL/inputs/maps_full/qtl2_CD_meansF1_add_Progressive.txt.gz", "chow"),           # BXD bands (version 22.6): strain and F1 means by diet;
            ("QTL/inputs/maps_full/qtl2_HF_meansF1_add_Progressive.txt.gz", "high fat"),       # genotype x diet from individual BXD and F1 mice
            ("QTL/inputs/maps_full/qtl2_int_indF1_Progressive.txt.gz", "G×Diet")]
BXD_BIN = 200000                                                                       # the BXD maps have 21,057 markers: the largest value in each 200 kb keeps the page small
LOD_SHEETS = [("S_Table_9.1_Combined", "both sexes"), ("S_Table_9.2_Male", "males"), ("S_Table_9.3_Female", "females"), ("S.Table_9.4_Interaction", "G×Sex")]
BROWSER_FOLDER = "."
CURATOR_NOTES = "curator_notes.tsv"                         # Curator's Notes: kept here, in git, and loaded into the database
BXD_NAMED = "output/bxd_loci_named_draft.txt"                                          # version 23: the draft BXD lifespan loci, named by QTL/name_bxd_loci.R from the ATHENA job
GXD_NAMED = "output/gxd_loci_named_draft.txt"                                          #   bxd_loci_table (exploratory); and the genotype x diet loci of the same job
BXD_INVERSIONS = "bxd_inversions.tsv"                          # version 23.2: two inversions that segregate in the BXD family, from Rob's slides (in git)
BXD_GENOTYPES = "data/local/BXD_final_Genotypes_DGA_RWW_21Dec2025_based_on_v050423.xlsx"  # the BXD genotypes (not in git), for the crossovers across each inversion
CROSS_TABLE_7 = "data/local/Arends_Supplementary_Tables_10Apr2026/S_Table_7_R:qtl_v1_cross-object_for_mapping_18Aug2025.csvr"   # the UM-HET3 cross's markers (not in git)
DUPLICATION_ARCHIVE = "data/local/beck_2025/sedef_SD_annotations.zip"                  # SEDEF's segmental duplications (step 2d), for the strand of each copy (not in git)
DUPLICATION_FILE = "sedef_SD_annotations/GRCm39_sedef_noY.bed"
DUPLICATION_REACH = 300000                                                             # bp from each breakpoint in which a duplication is looked for
FLANK_OF_INVERSION = 300000                                                            # bp shown on each side of an inversion
BXD_LOCI = "bxd_loci_draft_mm10.txt"                            # written here from those two tables, for the package (until version 22.7 it was an input, of seven loci)
WRITE_TABLES = False                                                                   # False: the database is opened read-only, and its tables curator_note, locus and haplotype_bin are
                                                                                       #   checked against what this step would write. Database 5.2 has gone to colleagues, and this
                                                                                       #   step's inputs to those tables have not changed. True: the three tables are written again.
BIN = browser_rows.BIN
ALIKE_MAX = 20                                                                         # two founders are alike in a bin if they differ at no more confident SNPs than this
MIN_RECORDS = 3                                                                        # a bin with fewer VCF records than this is "no data"
PEAK_WINDOW = browser_rows.PEAK_WINDOW
LONGEST_ALLELE = browser_rows.LONGEST_ALLELE
FOUNDERS = "CBHD"
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]                               # CB, CH, CD, BH, BD, HD
DOMAINS = browser_rows.DOMAINS
FUNCTIONS = browser_rows.FUNCTIONS


# ---- Step 1. The loci of the paper ---------------------------------------------------------------------------------------------------------
FACT_COLUMNS = {                                                                       # Rob, 8 December 2026: "Yes, build the facts". Columns (0-based) of Supp. Table 1's sheets.
                                                                                       # Table 1's epistatic interactions (columns 36-37) are left out (Rob, 8 December 2026:
                                                                                       # "Any epistasis locus facts should be excluded"), until they are re-analyzed
    "Vita": [("Peak LOD", 6), ("Cauchy –logP", 7), ("T-ages from", 17), ("Peak T-age", 18), ("T-ages to", 19), ("Type and age of main effect", 40), ("Sex effects", 30),
             ("Variance at peak, males %", 25), ("Variance at peak, females %", 26), ("G×S at peak LOD", 31), ("Max G×S at any T-age", 32),
             ("Max N at peak", 21), ("Mean life (d)", 22), ("Max peak difference (d)", 27)],
    "Soma": [("Max –logP at any T-age", 6), ("High –logP at age window", 7), ("High T-age", 8), ("Sex effects", 9), ("Effect range (d/g)", 10), ("Actuarial range (d)", 12),
             ("Mass locus overlap", 31), ("Mass locus type", 32), ("Vita locus overlap", 34), ("Vita locus type and sex", 35)]}


def shownFact(value):                                                                  # as the table prints it: 860, 3.4, 6.84
    if value is None: return ""
    if isinstance(value, float): return ("%.2f" % value).rstrip("0").rstrip(".")
    return " ".join(str(value).split())


def readLoci():
    warnings.simplefilter("ignore")
    workbook = openpyxl.load_workbook(LOCUS_TABLES, read_only=True, data_only=True)
    loci = []
    for sheet, kind, name_at, chromosome_at, marker_at, snp_at in (("Table_1_Vita_Loci", "Vita", 5, 8, 14, 13), ("Table_2_Soma_Loci", "Soma", 5, 13, 18, 19)):
        for number, row in enumerate(workbook[sheet].iter_rows(values_only=True), 1):
            name = row[name_at]
            if not (isinstance(name, str) and name.strip().startswith(kind) and row[name_at - 1] is not None): continue
            marker = str(row[marker_at]).strip()
            chromosome = marker.split("_")[0]                                           # the marker names its chromosome; Table 2 lists Soma6a under Chr 5
            proximal, peak, distal = (float(row[chromosome_at + offset]) for offset in (1, 2, 3))
            loci.append({"name": name.strip(), "kind": kind, "chromosome": chromosome, "from": 0.0 if proximal < 0.001 else proximal, "peak": peak, "to": distal,
                         "marker": marker, "snp": str(row[snp_at]).strip(), "chromosome_in_table": str(row[chromosome_at]).strip(),
                         "facts": [[label, shownFact(row[at])] for label, at in FACT_COLUMNS[kind] if shownFact(row[at])],
                         "facts_source": "Arends et al. 2026, Supplementary Table 1, sheet %s, row %d" % (sheet, number)})
    return loci


def readNamedTable(path):
    with open(path, encoding="utf-8") as handle:
        lines = [line.rstrip("\n").split("\t") for line in handle if not line.startswith("#")]
    return [dict(zip(lines[0], values)) for values in lines[1:]]


# Version 23.1: how the BXD P values were made, for the page and the README (Rob, 11 December 2026: "it'd be nice to know exactly the
# permutation parameters that were used"). From the fork's scripts at commit 734bbab (qtl2_strainmeans.R, qtl2_permutations.R,
# cauchy_strainmeans.R, output/qtl2_means_N.txt), QTL/qtl2_individualsF1_perm.R and output/squirm/bxd_loci_table/thresholds.txt.
BXD_METHODS = [
    ["Trait and scan", "At each of 26 T-ages (20 to 770 days in 30-day steps) and for each diet, the trait is each BXD strain's mean age at death among its mice alive at T; a strain needs at least 3 such mice. "
     "Strains: chow 93 at T20, 86 at T500, 46 at T770; high fat 87 at T20, 71 at T500, 60 at T620, 14 at T770. Each T-age is scanned with R/qtl2 (scan1) as a linear mixed model with leave-one-chromosome-out kinship (REML), "
     "equal weights for strains, no covariates, at 21,057 markers. The value is -log10 P of the 1 d.f. test; LOD = chi-square / 4.605."],
    ["Permutations", "1,000 per diet, drawn in advance from seed 20261122 (qtl2_permutations.R of robwwilliams/BxDLifeSpan, commit 734bbab). The strain is the unit: each permutation gives every strain the whole set of T-age means of another strain, "
     "so the nesting of the survivorships is kept; strains keep their genotypes and kinship. Each permutation records the largest -log10 P over all markers at each T-age."],
    ["Genome-wide P at one T-age (the level)", "For a locus whose strongest value is v at T-age t: (1 + the number of permutations whose largest value at t is v or more) / 1,001. The smallest possible P is 0.001. "
     "Thresholds, median over T-ages: 5%, -log10 P 4.43 (LOD 3.69) on both diets; suggestive (P 0.63, one false positive expected per scan), 2.97 (LOD 2.32). This P is not corrected for the choice of T-age."],
    ["The caution: correction for the search over T-ages", "Two corrections from the same permutations. Any T-age: the largest value over all markers and all T-ages of the range (chow T20 to T770, high fat T20 to T620); 5% threshold 5.51 on chow, 5.48 on high fat (LOD 4.7). "
     "Cauchy: at each marker the P values of the T-ages of the range are combined into one (Liu & Xie 2020, as in Arends et al. 2026), and the locus's combined value is compared with the largest combined value of each permutation; 5% threshold 4.44 on chow, 4.41 on high fat. "
     "A locus that acts at few T-ages is diluted by the Cauchy combination."],
    ["With F1 hybrids", "The same scan and permutations with the means of the BXD x BXD F1 types added (additive model; 1,000 permutations of strains and F1 types; thresholds at one T-age 4.67 on chow and 4.59 on high fat)."],
    ["Genotype x diet loci", "The interaction map of individual BXD and F1 mice (covariates: vivarium, set-up age class, F1 class, diet and F1 class x diet). 750 permutations returned of 1,000 (seed 20261124 + chunk number; QTL/qtl2_individualsF1_perm.R, on ATHENA): "
     "every strain takes the genotypes and kinship of another strain of its epoch stratum, and every F1 type those of another of its class. 5% threshold at one T-age 6.39. These permutations move all of a strain's genetic effect, a stricter null than no interaction, so interaction P values lean high."],
    ["Replication in UM-HET3", "From the published results only (Arends et al. 2026): a Vita locus of Table 1 whose interval overlaps the BXD interval, and the largest LOD of Supplementary Table 9 (both sexes, males or females, any T-age) at a marker inside the BXD interval. "
     "UM-HET3 mice get C or B from the mother and H or D from the father, so B against D is never tested directly: the page says, from the founders' sequence in the 100 kb bin at the BXD peak, whether C carries D's haplotype (then C against B on the mother's side is the BXD contrast) "
     "or H carries B's haplotype (then H against D on the father's side is). The direction of the UM-HET3 effect is not compared. A rule of this browser, exploratory."]]
REPLICATION_UNDER_REVIEW = {                                                             # Rob Williams, on the call of 11 December 2026
    "Vita1a": "but probably not replicated: under review. Rob Williams, 11 December 2026: the Vita1a and Vita1b loci \"that we thought were replicated in the het3 are probably not replicated\"",
    "Vita1b": "but probably not replicated: under review. Rob Williams, 11 December 2026: the Vita1a and Vita1b loci \"that we thought were replicated in the het3 are probably not replicated\"; \"very weak evidence for Vita 1b\""}
SOME_SUPPORT_LOD = 3.0                                                                   # with no published locus, a UM-HET3 LOD of this or more inside the BXD interval is called "some support"


def readNamedTable(path):
    with open(path, encoding="utf-8") as handle:
        lines = [line.rstrip("\n").split("\t") for line in handle if not line.startswith("#")]
    return [dict(zip(lines[0], values)) for values in lines[1:]]


def readBxdLoci():
    """Draft loci of the BXD family, on the page only (version 23; Rob, 11 December 2026: "Please produce a v23 with your BXD findings").
    Every locus of the ATHENA job bxd_loci_table that reaches the suggestive level at one T-age or more in any map.
    Version 23.1 (Rob, the same day): the level and the P shown first are those of the strongest T-age, not corrected for the search
    over T-ages ("we kind of put our best foot forward, and then we point out the risks"); the Cauchy P follows as the caution. Kinds:
      BXD Vita               lifespan loci significant at one T-age (genome-wide P at or under 0.05); these have a proposed symbol
      BXD Vita, suggestive   lifespan loci suggestive at one T-age (P at or under 0.63)
      BXD Vita, other maps   lifespan loci above the suggestive level in the strain means, found in another map
      BXD Gxd                genotype x diet loci (interaction map of individual BXD and F1 mice)
    A locus's key on the page starts with BXD_, because a BXD locus that takes a UM-HET3 symbol has its own interval."""
    loci = []
    p = lambda text: "above 0.99" if text in ("1", "1.0") else text
    kindOf = {"significant at one T-age": "BXD Vita", "suggestive at one T-age": "BXD Vita, suggestive", "other maps only": "BXD Vita, other maps"}
    afterCauchy = {"significant": "still significant", "suggestive": "suggestive only", "not supported": "not supported", "no Cauchy P": "no Cauchy P"}
    for row in readNamedTable(BXD_NAMED):
        diet = row["diet"]
        name = "BXD_" + row["symbol"] if row["symbol"] else "BXD_%s_Chr%s_%dMb" % (diet.replace(" ", ""), row["chromosome"], round(float(row["peak_mb"])))
        basis = {"": "", "peak lies in this UM-HET3 locus": "its peak lies inside the UM-HET3 locus of that symbol", "new; found first on this chromosome": "a new symbol, the next free letter on this chromosome"}.get(row["symbol_basis"], row["symbol_basis"])
        caution = "Cauchy P = %s (%s); any T-age P = %s" % (p(row["p_cauchy"]), afterCauchy[row["level_cauchy"]], p(row["p_any_T"]))
        note = ("Draft BXD locus (exploratory; thresholds and names are not yet agreed). %s diet; the %s allele lives longer. Strongest at T%s: -log10 P %s (LOD %s), genome-wide P = %s at that T-age, %s. "
                "Caution, after correcting for the search over T-ages: %s. With F1 hybrids: P = %s at one T-age, Cauchy P = %s. The interval is the 1.5-LOD support interval at T%s." % (
                    diet.capitalize(), row["longer_lived_allele"], row["peak_T"], row["peak_minus_log10_p"], row["peak_lod"], p(row["p_one_T"]), row["level"], caution, p(row["p_one_T_with_F1"]), p(row["p_cauchy_with_F1"]), row["peak_T"]))
        facts = [["Level", row["level"]], ["Diet", diet], ["Longer-lived allele", row["longer_lived_allele"]], ["Strongest T-age", "T" + row["peak_T"]], ["-log10 P at the peak", row["peak_minus_log10_p"]], ["LOD at the peak", row["peak_lod"]],
                 ["Genome-wide P at that T-age", p(row["p_one_T"])], ["After the Cauchy correction over T-ages", "%s (P = %s)" % (afterCauchy[row["level_cauchy"]], p(row["p_cauchy"]))], ["P, any T-age", p(row["p_any_T"])],
                 ["With F1 hybrids: P at one T-age", p(row["p_one_T_with_F1"])], ["With F1 hybrids: Cauchy P", p(row["p_cauchy_with_F1"])],
                 ["Proposed symbol", (row["symbol"] + ": " + basis) if row["symbol"] else "none"], ["Maps it is found in", row["maps_found_in"]], ["Number in the job's table", row["number"]]]
        loci.append({"name": name, "kind": kindOf[row["level"]], "level": row["level"], "menu": "%s; −log10 P %s at T%s; P = %s" % (diet, row["peak_minus_log10_p"], row["peak_T"], p(row["p_one_T"])),
                     "symbol": row["symbol"], "diet": diet, "allele": row["longer_lived_allele"], "order": (float(row["p_one_T"]), -float(row["peak_minus_log10_p"])), "row": row, "facts": facts, "note": note})
    for row in readNamedTable(GXD_NAMED):
        name = "BXD_" + row["symbol"] if row["symbol"] else "BXD_GxDiet_Chr%s_%dMb" % (row["chromosome"], round(float(row["peak_mb"])))
        only = "interaction only (additive LOD %s, under 1.5)" % row["additive_lod"] if row["interaction_only"] == "TRUE" else "also additive (additive LOD %s)" % row["additive_lod"]
        overlap = "none" if row["overlaps_lifespan_locus_at_mb"] == "none" else "the lifespan locus at %.2f Mb" % float(row["overlaps_lifespan_locus_at_mb"])
        note = ("Draft BXD genotype x diet locus (exploratory; thresholds and names are not yet agreed). Strongest at T%s: -log10 P %s (LOD %s), genome-wide P = %s at that T-age, %s (interaction map of individual BXD and F1 mice). "
                "Caution, after correcting for the search over T-ages: Cauchy P = %s (%s); any T-age P = %s. It is %s. The interval is the 1.5-LOD support interval at T%s." % (
                    row["peak_T"], row["peak_minus_log10_p"], row["peak_lod"], p(row["p_one_T"]), row["level"], p(row["p_cauchy"]), afterCauchy[row["level_cauchy"]], p(row["p_any_T"]), only, row["peak_T"]))
        facts = [["Level", row["level"]], ["Strongest T-age", "T" + row["peak_T"]], ["-log10 P at the peak", row["peak_minus_log10_p"]], ["LOD at the peak", row["peak_lod"]], ["Genome-wide P at that T-age", p(row["p_one_T"])],
                 ["After the Cauchy correction over T-ages", "%s (P = %s)" % (afterCauchy[row["level_cauchy"]], p(row["p_cauchy"]))], ["P, any T-age", p(row["p_any_T"])],
                 ["Additive LOD at the peak", row["additive_lod"]], ["Interaction only", "yes" if row["interaction_only"] == "TRUE" else "no"],
                 ["Proposed symbol", row["symbol"] or "none"], ["Overlaps a lifespan locus", overlap], ["Number in the job's table", row["number"]]]
        loci.append({"name": name, "kind": "BXD Gxd", "level": row["level"], "menu": "−log10 P %s at T%s; P = %s" % (row["peak_minus_log10_p"], row["peak_T"], p(row["p_one_T"])), "symbol": row["symbol"],
                     "diet": "genotype x diet", "allele": "", "order": (float(row["p_one_T"]), -float(row["peak_minus_log10_p"])), "row": row, "facts": facts, "note": note})
    assert len({l["name"] for l in loci}) == len(loci), "two BXD loci share a key"
    order = ["BXD Vita", "BXD Vita, suggestive", "BXD Vita, other maps", "BXD Gxd"]
    loci.sort(key=lambda l: (order.index(l["kind"]),) + l["order"])                      # within a kind: by the P at one T-age
    return [{"name": l["name"], "kind": l["kind"], "level": l["level"], "menu": l["menu"], "chromosome": l["row"]["chromosome"], "from": float(l["row"]["proximal_mb"]), "peak": float(l["row"]["peak_mb"]),
             "to": float(l["row"]["distal_mb"]), "marker": "", "snp": "", "chromosome_in_table": l["row"]["chromosome"], "note": l["note"], "facts": l["facts"], "symbol": l["symbol"], "diet": l["diet"],
             "allele": l["allele"], "row": l["row"],
             "facts_source": "draft and exploratory: ATHENA job bxd_loci_table, named by QTL/name_bxd_loci.R, 11 December 2026. Genome-wide P values from permutations of strains; "
                             "the settings are under \"How the BXD P values were made\" in the summary table of all loci, and in the README"} for l in loci]


def readBxdInversions(database, bins):
    """Inversions that segregate in the BXD family (version 23.2; Rob, 11 December 2026: "Two slide of inversions that are segregating in the BXDs.
    Do you see any hints in our VG?", then "Yes, add as 23.2"). The breakpoints, genes and strain counts come from Rob's slides (bxd_inversions.tsv).
    Added here, from the database and the genotype files (none of it changes the breakpoints):
      the pair of segmental duplications at the two ends, and whether the two copies face opposite ways (inversions often arise between inverted repeats);
      the BXD crossovers across the inversion: a crossover inside an inversion, in a mouse with one copy of each order, leaves broken chromosomes, so
        crossovers are expected to be missing there. Expected = the crossovers per Mb of the whole chromosome in the BXD genotype file x the distance
        between the markers that flank the inversion; Poisson P of seeing none. Substrains (BXD73, 73a, 73b) are not independent, and a cold spot would look the same;
      how alike the four UM-HET3 founders are inside it (haplotype bins of step 3);
      the markers of the UM-HET3 cross (Supplementary Table 7) inside and around it;
      the long-read inversion calls of Ferraj et al. 2023 inside it (PAV does not call inversions this long, so none says nothing against it).
    Each inversion is a page entry of kind "BXD inversion": its interval is the inversion with FLANK_OF_INVERSION on each side, and its two "peaks"
    are its breakpoints, near each of which the page lists every variant."""
    with open(BXD_INVERSIONS, encoding="utf-8") as handle:
        rows = list(csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"))
    sheet = openpyxl.load_workbook(BXD_GENOTYPES, read_only=True).worksheets[0]       # the BXD genotypes: Chr, Locus, cM, Mb, then one column per strain
    header, markers = None, []
    for values in sheet.iter_rows(values_only=True):
        if header is None:
            if values[0] == "Chr": header = list(values)
            continue
        if values[3] is not None and str(values[0]) in {r["chromosome"] for r in rows}: markers.append(values)
    strains = [i for i, name in enumerate(header) if name and str(name).startswith("BXD") and "x" not in str(name).lower()[3:]]   # BXD strains, not F1s
    cross_markers = []                                                                 # the UM-HET3 cross: rows of markers are chr_position, chromosome, Mb
    with open(CROSS_TABLE_7, encoding="utf-8") as handle:
        for line in handle:
            fields = line.split(",", 3)
            if len(fields) > 2 and fields[1] in {r["chromosome"] for r in rows} and fields[2]: cross_markers.append((fields[1], float(fields[2])))
    with zipfile.ZipFile(DUPLICATION_ARCHIVE) as archive:                              # SEDEF's pairs, GRCm39, with the strand of each copy
        sedef = [line.rstrip("\n").split("\t") for line in io_lines(archive.open(DUPLICATION_FILE)) if line.startswith("chr")]
    inversions = []
    for row in rows:
        chromosome, proximal, distal = row["chromosome"], int(row["proximal_bp"]), int(row["distal_bp"])
        facts = [["Found by", "Rob Williams, slides of 11 December 2026: two DBA/2J assemblies (ours and v3 of another group) against mm10 and GRCm39"],
                 ["Breakpoints (mm10)", "%s to %s" % (format(proximal, ","), format(distal, ","))], ["Size", "%.2f Mb" % ((distal - proximal) / 1e6) if distal - proximal >= 1e6 else "%d kb" % round((distal - proximal) / 1000)],
                 ["Order", "DBA/2J inverted against C57BL/6J (the reference)"], ["Genes", row["genes"]],
                 ["BXD strains (of 152)", "%s normal (B6 order), %s heterozygous (young strains), %s inverted (D2 order)" % (row["strains_normal"], row["strains_heterozygous"], row["strains_inverted"])]]
        # the segmental duplications within REACH of each end, and their SEDEF pairing
        near = lambda at: database.execute("SELECT start, end, identity, grcm39_start, grcm39_end FROM segmental_duplication WHERE chromosome = ? AND end >= ? AND start <= ? AND end - start >= 10000",
                                           (chromosome, at - DUPLICATION_REACH, at + DUPLICATION_REACH)).fetchall()
        pairs = []
        for a in near(proximal):
            for b in near(distal):
                for f in sedef:
                    if f[0] == f[4] == "chr" + chromosome and int(f[1]) < a[4] and int(f[2]) > a[3] and int(f[5]) < b[4] and int(f[6]) > b[3]:
                        pairs.append((a, b, f[7], f[8], float(f[11])))
        if pairs:
            a, b, strand_a, strand_b, identity = max(pairs, key=lambda p: (p[0][1] - p[0][0]) + (p[1][1] - p[1][0]))
            facing = "opposite ways (inverted repeats)" if strand_a != strand_b else "the same way (direct repeats)"
            facts.append(["Segmental duplications at the ends", "one pair, %.1f%% identical, facing %s: %s to %s (%d kb) and %s to %s (%d kb), mm10. The breakpoints lie %s and %s bp from the copies' outer edges" % (
                100 * identity, facing, format(a[0], ","), format(a[1], ","), round((a[1] - a[0]) / 1000), format(b[0], ","), format(b[1], ","), round((b[1] - b[0]) / 1000),
                format(abs(proximal - a[0]), ","), format(min(abs(distal - b[1]), abs(distal - b[0])), ","))])
            ends = "It lies between a pair of segmental duplications, %.1f%% identical, that face %s" % (100 * identity, facing)
        else:
            facts.append(["Segmental duplications at the ends", "no pair within %d kb of both ends" % (DUPLICATION_REACH // 1000)])
            ends = "No pair of segmental duplications lies at its ends"
        # BXD crossovers across it
        on = sorted((m for m in markers if str(m[0]) == chromosome), key=lambda m: float(m[3]))
        before = [m for m in on if float(m[3]) * 1e6 < proximal][-1]; after = [m for m in on if float(m[3]) * 1e6 > distal][0]
        inside = [m for m in on if proximal <= float(m[3]) * 1e6 <= distal]
        total = 0; told = 0; across = []
        for i in strains:
            calls = [(float(m[3]), m[i]) for m in on if m[i] in ("B", "D")]
            total += sum(g1 != g2 for (_, g1), (_, g2) in zip(calls, calls[1:]))
            if before[i] in ("B", "D") and after[i] in ("B", "D"):
                told += 1
                if before[i] != after[i] or any(m[i] in ("B", "D") and m[i] != before[i] for m in inside): across.append(header[i])
        span = float(on[-1][3]) - float(on[0][3]); expected = (float(after[3]) - float(before[3])) * total / span
        crossing = "%d of %d BXD strains cross over it (about %.1f expected)" % (len(across), told, expected)
        facts.append(["BXD crossovers across it", "%d of %d strains (B or D at both flanking markers, %s at %.3f Mb and %s at %.3f Mb; %d markers inside). Expected about %.1f at the Chr %s average of %.2f per Mb; "
                      "Poisson P of none %s. Cold spots and substrains (BXD73, 73a, 73b) would also lower the count" % (
                          len(across), told, before[1], float(before[3]), after[1], float(after[3]), len(inside), expected, chromosome, total / span,
                          ("= %.1e" % math.exp(-expected)) if expected > 0 else "not defined") + ((": " + ", ".join(across)) if across else "")])
        # the four founders inside it
        inside_bins = [bins[key] for key in sorted(bins) if key[0] == chromosome and proximal <= key[1] * BIN + BIN // 2 <= distal and bins[key]["records"] >= MIN_RECORDS]
        alike = lambda pair: round(100 * sum(1 for b in inside_bins if b["differences"][PAIRS.index(pair)] <= ALIKE_MAX) / max(1, len(inside_bins)))
        cb, cd, bh, hd, bd = alike((0, 1)), alike((0, 3)), alike((1, 2)), alike((2, 3)), alike((1, 3))
        guess = []
        for founder, with_b, with_d in (("BALB/cByJ (C)", cb, cd), ("C3H/HeJ (H)", bh, hd)):
            if with_d >= 80 and with_b < 50: guess.append("%s shares D2's haplotype and probably its order" % founder)
            elif with_b >= 80 and with_d < 50: guess.append("%s shares B6's haplotype and probably its order" % founder)
            else: guess.append("%s matches neither well, so its order is unknown" % founder)
        facts.append(["UM-HET3 founders inside it", "of %d bins of %d kb with data, alike: C and B %d%%, C and D %d%%, H and B %d%%, H and D %d%%, B and D %d%%. %s. A shared haplotype suggests, but does not prove, a shared order" % (
            len(inside_bins), BIN // 1000, cb, cd, bh, hd, bd, "; ".join(guess))])
        here = sorted(mb for c, mb in cross_markers if c == chromosome)
        within = [mb for mb in here if proximal <= mb * 1e6 <= distal]; left = [mb for mb in here if mb * 1e6 < proximal]; right = [mb for mb in here if mb * 1e6 > distal]
        facts.append(["UM-HET3 cross markers (Supplementary Table 7)", "%d inside; the nearest are at %s and %s Mb%s" % (len(within), "%.2f" % left[-1] if left else "none", "%.2f" % right[0] if right else "none",
                      ", so a crossover inside cannot be placed and suppression cannot be tested" if not within else "")])
        calls, largest = database.execute("SELECT COUNT(*), MAX(length) FROM structural_variant WHERE kind = 'INV' AND chromosome = ? AND end >= ? AND start <= ?", (chromosome, proximal, distal)).fetchone()
        facts.append(["Long-read inversion calls inside (Ferraj et al. 2023)", "%d%s; PAV does not call inversions this long, so none says nothing against it" % (calls, " (largest %d bp)" % largest if calls else "")])
        name = row["name"]
        note = ("Inversion of DBA/2J against C57BL/6J, found by Rob Williams in two DBA/2J assemblies (slides of 11 December 2026); breakpoints at %s and %s (mm10). "
                "Each breakpoint is marked on the strip; the interval adds %.1f Mb on each side, and every variant is listed within %.2f Mb of a breakpoint. %s. %s." % (
                    format(proximal, ","), format(distal, ","), FLANK_OF_INVERSION / 1e6, PEAK_WINDOW / 1e6, ends, crossing))
        inversions.append({"name": name, "kind": "BXD inversion", "level": "", "chromosome": chromosome, "chromosome_in_table": chromosome,
                           "from": round((proximal - FLANK_OF_INVERSION) / 1e6, 3), "to": round((distal + FLANK_OF_INVERSION) / 1e6, 3), "peak": proximal / 1e6, "peaks": [proximal / 1e6, distal / 1e6],
                           "menu": "%s; %s; %s strains inverted" % (facts[2][1], row["genes_in_menu"], row["strains_inverted"]),
                           "marker": "", "snp": "", "note": note, "facts": facts, "symbol": "", "diet": "", "allele": "",
                           "facts_source": "Rob Williams, slides of 11 December 2026 (breakpoints, genes, strains); the rest from this browser's database and genotype files (version 23.2)"})
    return inversions


def io_lines(raw):                                                                     # lines of a file in a ZIP archive, as text
    return io.TextIOWrapper(raw, encoding="utf-8")


def umhet3Evidence(locus, paper_loci, peak_bin, lod_scan):
    """Version 23.1 (Rob, 11 December 2026: "add another column as to whether or not the locus is apparently replicated in the het3 based
    upon the Nature paper results ... particularly those where we know we have a strong B by D haplotype segregating").
    For one BXD lifespan locus: the published Vita loci that overlap it, the largest published UM-HET3 LOD inside it, which UM-HET3
    contrast carries B against D at its peak, and a verdict by the rule of BXD_METHODS. Returns facts and a sentence."""
    differ = lambda index: peak_bin["differences"][index] > ALIKE_MAX                   # PAIRS: CB, CH, CD, BH, BD, HD
    if peak_bin["records"] < MIN_RECORDS: contrast, testable, direct = "no sequence data at the peak", False, False
    elif not differ(4): contrast, testable, direct = "B6 and D2 are alike at the peak: no known difference to replicate", False, False
    else:
        mother = ("C carries D's haplotype: C against B is the BXD contrast" if not differ(2) else "C differs from both: B against a third haplotype") if differ(0) else "C = B: no contrast"
        father = ("H carries B's haplotype: H against D is the BXD contrast" if not differ(3) else "H differs from both: D against a third haplotype") if differ(5) else "H = D: no contrast"
        contrast = "mother's side, %s; father's side, %s" % (mother, father)
        testable, direct = differ(0) or differ(5), (differ(0) and not differ(2)) or (differ(5) and not differ(3))
    overlapping = [l for l in paper_loci if l["kind"] == "Vita" and l["chromosome"] == locus["chromosome"] and l["from"] <= locus["to"] and l["to"] >= locus["from"]]
    overlapping.sort(key=lambda l: abs(l["peak"] - locus["peak"]))
    described = ["%s (%g to %g Mb, peak %g Mb, published peak LOD %s; %s)" % (l["name"], l["from"], l["to"], l["peak"], dict(l["facts"]).get("Peak LOD", "?"),
                                                                              "holds the BXD peak" if l["from"] <= locus["peak"] <= l["to"] else "overlaps the BXD interval only") for l in overlapping]
    markers = lod_scan["chromosomes"].get(locus["chromosome"], [])
    inside = [m for m in markers if locus["from"] * 1e6 <= m[0] <= locus["to"] * 1e6]
    where = "inside the BXD interval"
    if not inside and markers:
        nearest = min(markers, key=lambda m: abs(m[0] - locus["peak"] * 1e6)); inside = [nearest]; where = "the nearest marker, %.1f Mb from the BXD peak; none lies inside the interval" % (abs(nearest[0] - locus["peak"] * 1e6) / 1e6)
    best = max(((m[2 + 2 * scan], lod_scan["scans"][scan], m[3 + 2 * scan], m[1]) for m in inside for scan in (0, 1, 2) if m[2 + 2 * scan] is not None), default=None)
    largest = "no UM-HET3 marker on this chromosome" if best is None else "LOD %.2f (%s, T%s, marker %s; %s; %d markers)" % (best[0], best[1], best[2], best[3], where, len(inside))
    if overlapping:
        first = overlapping[0]; published = "%s, published peak LOD %s" % (first["name"], dict(first["facts"]).get("Peak LOD", "?"))
        holds = "holds the BXD peak" if first["from"] <= locus["peak"] <= first["to"] else "overlaps the BXD interval only"
        if first["name"] in REPLICATION_UNDER_REVIEW: verdict = "Published as %s, %s" % (published, REPLICATION_UNDER_REVIEW[first["name"]])
        elif peak_bin["records"] >= MIN_RECORDS and not differ(4): verdict = "Unclear: %s %s, but B6 and D2 are alike at the BXD peak" % (published, holds)
        elif not testable: verdict = "Not testable at the BXD peak (there C = B and H = D in UM-HET3): %s %s" % (published, holds)
        else: verdict = "%s: %s (%s; %s)" % ("Apparently yes" if locus["level"] == "significant at one T-age" else "A published locus overlaps; the BXD locus is not significant", published, holds,
                                             "a direct B-against-D contrast" if direct else "an indirect contrast only")
    elif best is not None and best[0] >= SOME_SUPPORT_LOD: verdict = "No published locus; some support (largest LOD %.2f)" % best[0]
    else: verdict = "No: no published locus" + ("" if best is None else "; largest LOD %.2f" % best[0])
    facts = [["Replicated in UM-HET3? (published results)", verdict], ["UM-HET3 Vita loci that overlap", "; ".join(described) or "none"], ["Largest published UM-HET3 LOD", largest], ["UM-HET3 contrast at the BXD peak", contrast]]
    return facts, verdict


def readLodScan():                                                                     # Rob, 10 December 2026: "a track for the peak –logP at the top so that the user can visually
    """Each marker's largest LOD over the T-ages, and the T-age of it, in the four scans of Supplementary Table 9   # "see" the confidence interval"; LOD,
    (sexes combined, males, females, sex interaction), by chromosome and mm10 position: the page's LOD bands."""        # as the 1.5-LOD interval is in LOD units
    warnings.simplefilter("ignore")
    workbook = openpyxl.load_workbook(LOD_TABLES, read_only=True, data_only=True)
    best = {}
    for column, (sheet, label) in enumerate(LOD_SHEETS):
        rows = list(workbook[sheet].iter_rows(values_only=True))
        header = next(i for i, row in enumerate(rows) if row[4] == "T-age")
        markers = rows[header][5:]
        for row in rows[header + 1:]:
            if not isinstance(row[4], str) or not row[4].startswith(">"): continue
            t_age = int(row[4].strip("> "))
            for marker, value in zip(markers, row[5:]):
                if not marker or value is None: continue
                entry = best.setdefault(marker, [None] * (2 * len(LOD_SHEETS)))
                if entry[2 * column] is None or float(value) > entry[2 * column]: entry[2 * column], entry[2 * column + 1] = round(float(value), 2), t_age
    chromosomes = {}
    for marker, values in best.items():
        chromosome, position = marker.split("_")
        chromosomes.setdefault(chromosome, []).append([int(position), marker] + values)
    for markers in chromosomes.values(): markers.sort()
    print("LOD bands: %d markers from %s" % (len(best), os.path.basename(LOD_TABLES)))
    return {"source": "Arends et al. 2026, Supplementary Table 9 (LOD of each marker at each T-age; the largest is shown)", "scans": [label for sheet, label in LOD_SHEETS],
            "columns": ["position", "marker"] + [part + " " + label for sheet, label in LOD_SHEETS for part in ("LOD", "T-age")], "chromosomes": chromosomes}


def readBxdScan():                                                                     # Rob, 10 December 2026: "do the rough equivalent for the BXDs with the two diets and the GxDiet linkages"
    """The BXD maps of Rob's fork (copies in QTL/inputs/maps_full): signed -log10 P, positive where the D allele lives longer (for G×Diet,
    where D - B is larger on high fat). For each map and each bin of BXD_BIN bp, the value of largest size over markers and T-ages."""
    import gzip
    bins = {}
    for column, (path, label) in enumerate(BXD_MAPS):
        with gzip.open(path, "rt") as handle:
            header = handle.readline().rstrip("\n").split("\t"); t_ages = [int(t) for t in header[4:]]
            for line in handle:
                cells = line.rstrip("\n").split("\t")
                if len(cells) < 6: continue
                values = [float(v) if v not in ("", "NA") else 0.0 for v in cells[5:]]
                i = max(range(len(values)), key=lambda k: abs(values[k]))
                key = (cells[1], int(round(float(cells[4]) * 1e6)) // BXD_BIN)
                entry = bins.setdefault(key, [None] * (2 * len(BXD_MAPS)))
                if entry[2 * column] is None or abs(values[i]) > abs(entry[2 * column]): entry[2 * column], entry[2 * column + 1] = round(values[i], 2), t_ages[i]
    chromosomes = {}
    for (chromosome, bin_number), values in sorted(bins.items(), key=lambda item: (item[0][0], item[0][1])):
        chromosomes.setdefault(chromosome, []).append([bin_number * BXD_BIN] + values)
    print("BXD bands: %d bins of %d kb from %d maps" % (len(bins), BXD_BIN // 1000, len(BXD_MAPS)))
    return {"source": "Rob Williams's BXD maps (robwwilliams/BxDLifeSpan, commit 734bbab), R/qtl2 with LOCO kinship: chow and high fat from strain and F1 means, "
                      "G×Diet from individual BXD and F1 mice. Signed -log10 P, positive where the D allele lives longer (G×Diet: where D - B is larger on high fat)",
            "scans": [label for path, label in BXD_MAPS], "bin": BXD_BIN, "columns": ["start"] + [part + " " + label for path, label in BXD_MAPS for part in ("-log10 P", "T-age")],
            "chromosomes": chromosomes}


# ---- Step 1b. Curator's Notes -----------------------------------------------------------------------------------------------------------------
def curatorNotes(database):                                                            # the notes of curator_notes.tsv, by the page's id of each variant
    with open(CURATOR_NOTES, encoding="utf-8") as handle:
        lines = [line.rstrip("\n").split("\t") for line in handle if not line.startswith("#")]
    header, notes, rows = lines[0], {}, []
    for values in lines[1:]:
        note = dict(zip(header, values))
        kind, _, what = note["key"].partition(" ")
        if kind == "sv":
            found = database.execute("SELECT id FROM structural_variant WHERE pav_id = ?", (what,)).fetchone()
            page_id = "SV%d" % found[0] if found else None
        else:
            chromosome, position, alleles = what.split(":")
            ref, alt = alleles.split(">")
            found = database.execute("SELECT id FROM variant WHERE chromosome = ? AND position = ? AND ref = ? AND alt = ?", (chromosome, int(position), ref, alt)).fetchone()
            page_id = str(found[0]) if found else None
        assert page_id, "a Curator's Note names a variant that is not in the database: " + note["key"]
        notes[page_id] = [note["author"], note["date"], note["note"], note["source"]]
        rows.append((note["key"], page_id, note["author"], note["date"], note["note"], note["source"]))
    if WRITE_TABLES:
        database.executescript("DROP TABLE IF EXISTS curator_note; CREATE TABLE curator_note (id INTEGER PRIMARY KEY, key TEXT, page_id TEXT, author TEXT, date TEXT, note TEXT, source TEXT);")
        database.executemany("INSERT INTO curator_note VALUES (NULL, ?, ?, ?, ?, ?, ?)", rows)
        database.commit()
    else: assert database.execute("SELECT key, page_id, author, date, note, source FROM curator_note ORDER BY id").fetchall() == rows, "curator_notes.tsv has changed since the database's table was written"
    print("Curator's Notes: %d, all attached to variants" % len(rows))
    return notes


# ---- Step 2. Effective haplotypes in every bin of the genome -------------------------------------------------------------------------------
def groupsOf(differences):                                                             # founders joined when alike, e.g. [[0, 1], [2], [3]]
    group = list(range(4))
    for (one, two), differ in zip(PAIRS, differences):
        if differ <= ALIKE_MAX:
            old, new = group[two], group[one]
            group = [new if member == old else member for member in group]
    return [[founder for founder in range(4) if group[founder] == label] for label in sorted(set(group))]


def genotypesToldApart(groups):                                                        # among CH, BH, CD and BD
    of = {founder: index for index, members in enumerate(groups) for founder in members}
    return len({frozenset((of[mother], of[father])) for mother in (0, 1) for father in (2, 3)})


def haplotypeBins(database):
    records = dict((((chromosome, bin_number), n) for chromosome, bin_number, n in
                    database.execute("SELECT chromosome, position / ?, COUNT(*) FROM variant GROUP BY 1, 2", (BIN,))))
    by_pattern = {}
    for chromosome, bin_number, pattern, n in database.execute(
            "SELECT chromosome, position / ?, pattern, COUNT(*) FROM variant WHERE confident = 1 AND kind = 'SNP' GROUP BY 1, 2, 3", (BIN,)):
        by_pattern.setdefault((chromosome, bin_number), {})[pattern] = n
    bins = {}
    for key, n_records in records.items():
        patterns = by_pattern.get(key, {})
        differences = [sum(n for pattern, n in patterns.items() if pattern[one] != pattern[two]) for one, two in PAIRS]
        if n_records < MIN_RECORDS:
            bins[key] = {"records": n_records, "differences": differences, "groups": "no data", "genotypes": 0}
        else:
            groups = groupsOf(differences)
            bins[key] = {"records": n_records, "differences": differences, "groups": " | ".join("=".join(FOUNDERS[founder] for founder in members) for members in groups),
                         "genotypes": genotypesToldApart(groups)}
    return bins


# ---- Step 3. The files of the page -------------------------------------------------------------------------------------------------------
def export():
    database = sqlite3.connect(DATABASE) if WRITE_TABLES else sqlite3.connect("file:" + DATABASE + "?mode=ro", uri=True)
    assert database.execute("SELECT COUNT(*) FROM variant WHERE agrees_with_ensembl = 0").fetchone()[0] == 0     # no coding SNP's reference base differs from Ensembl
    notes = curatorNotes(database)
    loci = readLoci()                                                                  # the paper's loci: these alone go into the database and the two tables
    bxd_loci = readBxdLoci()
    lod_scan = readLodScan()
    bins = haplotypeBins(database)
    locus_rows = [(l["name"], l["kind"], l["chromosome"], l["from"], l["peak"], l["to"], l["marker"], l["snp"]) for l in loci]
    bin_rows = [(chromosome, bin_number * BIN, b["records"]) + tuple(b["differences"]) + (b["groups"], b["genotypes"]) for (chromosome, bin_number), b in sorted(bins.items())]
    if not WRITE_TABLES:                                                               # the database is left as it is: its tables must already hold what this step would write
        assert sorted(database.execute("SELECT * FROM locus").fetchall()) == sorted(locus_rows), "the database's locus table differs from the paper's loci read here"
        assert sorted(database.execute("SELECT * FROM haplotype_bin").fetchall()) == sorted(bin_rows), "the database's haplotype_bin table differs from the bins computed here"
        print("database opened read-only: its locus (%d), haplotype_bin (%d) and curator_note tables equal what this step would write" % (len(locus_rows), len(bin_rows)))
    else: database.executescript("DROP TABLE IF EXISTS locus; DROP TABLE IF EXISTS haplotype_bin;"
                           "CREATE TABLE locus (name TEXT PRIMARY KEY, kind TEXT, chromosome TEXT, proximal_mb REAL, peak_mb REAL, distal_mb REAL, marker TEXT, snp TEXT);"
                           "CREATE TABLE haplotype_bin (chromosome TEXT, start INTEGER, records INTEGER, differ_CB INTEGER, differ_CH INTEGER, differ_CD INTEGER,"
                           " differ_BH INTEGER, differ_BD INTEGER, differ_HD INTEGER, groups TEXT, genotypes INTEGER, PRIMARY KEY (chromosome, start));")
    if WRITE_TABLES:
        database.executemany("INSERT INTO locus VALUES (?, ?, ?, ?, ?, ?, ?, ?)", locus_rows)
        database.executemany("INSERT INTO haplotype_bin VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", bin_rows)
        database.commit()
    last_bin = {}
    for chromosome, bin_number in bins: last_bin[chromosome] = max(last_bin.get(chromosome, 0), bin_number)
    inversions = readBxdInversions(database, bins)                                     # version 23.2: the BXD inversions of Rob's slides

    os.makedirs(os.path.join(BROWSER_FOLDER, "data"), exist_ok=True)
    summary, index = [], []
    for locus in loci + bxd_loci + inversions:
        chromosome, start, end, peak = locus["chromosome"], int(locus["from"] * 1e6), int(locus["to"] * 1e6), int(locus["peak"] * 1e6)
        end = min(end, (last_bin[chromosome] + 1) * BIN)
        locus_bins = []
        for bin_number in range(start // BIN, (end - 1) // BIN + 1):
            b = bins.get((chromosome, bin_number), {"records": 0, "differences": [0] * 6, "groups": "no data", "genotypes": 0})
            locus_bins.append([bin_number * BIN, b["genotypes"], b["groups"]] + b["differences"])
        peaks = [int(round(mb * 1e6)) for mb in locus.get("peaks", [locus["peak"]])]    # an inversion has two: its breakpoints
        rows = browser_rows.rowsOf(database, chromosome, start, end, "domain IN ('Coding', 'Splice site', '5'' UTR', '3'' UTR')" + " OR position BETWEEN ? AND ?" * len(peaks),
                                  tuple(bound for at in peaks for bound in (at - PEAK_WINDOW, at + PEAK_WINDOW)))
        genes = set(row[10] for row in rows if row[10])
        at_peak = bins.get((chromosome, peak // BIN), {"groups": "no data", "genotypes": 0})
        with_data = [b for b in locus_bins if b[1] > 0]
        shares = [sum(1 for b in with_data if b[1] == n) / max(1, len(with_data)) for n in (1, 2, 3, 4)]
        mother = sum(1 for b in with_data if b[3] > ALIKE_MAX) / max(1, len(with_data))     # differ_CB
        father = sum(1 for b in with_data if b[8] > ALIKE_MAX) / max(1, len(with_data))     # differ_HD
        peak_differs = bins.get((chromosome, peak // BIN), {"differences": [0] * 6, "records": 0})     # version 23: does anything segregate in the BXD here? B6 and D2 are alike where they share a haplotype
        segregates = [["B6 and D2 at the peak", "no data" if peak_differs["records"] < MIN_RECORDS else "%s (%d SNPs differ)" % ("differ" if peak_differs["differences"][4] > ALIKE_MAX else "alike", peak_differs["differences"][4])],
                      ["Share of the interval where B6 and D2 differ", "%d%%" % round(100 * sum(1 for b in with_data if b[7] > ALIKE_MAX) / max(1, len(with_data)))]]
        if locus["kind"].startswith("BXD Vita"):                                        # version 23.1: the published UM-HET3 evidence at a BXD lifespan locus
            evidence, verdict = umhet3Evidence(locus, loci, peak_differs, lod_scan)
            locus["replicated"] = verdict; locus["note"] += " UM-HET3 (published results): " + verdict + "."
            locus["facts"][11:11] = evidence + segregates
        elif locus["kind"] == "BXD inversion": pass                                     # its own facts say how alike the founders are inside it
        elif locus["kind"].startswith("BXD"): locus["facts"][7:7] = segregates
        else:                                                                           # a locus of the paper: what the BXD family shows there (version 23.1), marked as this browser's
            locus["facts"] += [["BXD, this browser: " + label, value] for label, value in segregates]
            if locus["kind"] == "Vita":
                here = [b for b in bxd_loci if b["kind"].startswith("BXD Vita") and b["chromosome"] == chromosome and b["from"] <= locus["to"] and b["to"] >= locus["from"]]
                locus["facts"].append(["BXD, this browser: draft BXD lifespan loci that overlap (exploratory)", "; ".join(
                    "%s (%s, %s allele lives longer, peak %g Mb, %s, P = %s)" % (b["name"].replace("_", " "), b["diet"], b["allele"], b["peak"], b["level"], b["row"]["p_one_T"]) for b in here) or "none"])
        entry = dict({key: value for key, value in locus.items() if key != "row"}, rows=len(rows), bins=len(locus_bins), bins_with_data=len(with_data), groups_at_peak=at_peak["groups"], genotypes_at_peak=at_peak["genotypes"],
                     share_by_genotypes=[round(share, 3) for share in shares], share_mother_differs=round(mother, 3), share_father_differs=round(father, 3))
        index.append(entry)
        if not locus["kind"].startswith("BXD"): summary.append(entry)
        payload = dict(entry, bin=BIN, peak_window=PEAK_WINDOW, bin_columns=["start", "genotypes", "groups", "CB", "CH", "CD", "BH", "BD", "HD"], bin_rows=locus_bins,
                       genes=sorted(genes, key=str.lower), variants=rows)
        with open(os.path.join(BROWSER_FOLDER, "data", locus["name"] + ".js"), "w", encoding="utf-8") as handle:
            handle.write("UMHET3_VIEWER.addLocus(" + json.dumps(payload, ensure_ascii=False, separators=(",", ":")) + ");\n")
    facts = dict(database.execute("SELECT item, value FROM source").fetchall())
    founders = [list(row) for row in database.execute("SELECT code, strain, place_in_cross, sequence_from FROM founder")]
    with open(os.path.join(BROWSER_FOLDER, "data", "loci.js"), "w", encoding="utf-8") as handle:
        handle.write("UMHET3_VIEWER.setLoci(" + json.dumps({"assembly": facts["assembly"], "source": facts["variants from"], "gene_models": facts["gene models from"],
                     "confident": facts["confident call"], "exported": datetime.datetime.now().strftime("%Y-%m-%d"), "alike_max": ALIKE_MAX, "bin": BIN, "peak_window": PEAK_WINDOW,
                     "founders": founders, "variants": database.execute("SELECT COUNT(*) FROM variant").fetchone()[0], "domains": DOMAINS, "functions": FUNCTIONS, "loci": index,
                     "structural_variants": database.execute("SELECT COUNT(*) FROM structural_variant").fetchone()[0], "structural_source": facts.get("structural variants from", ""),
                     "database_version": facts.get("database version", "2"), "curator_notes": notes, "lod_scan": lod_scan, "bxd_scan": readBxdScan(), "bxd_methods": BXD_METHODS}, ensure_ascii=False, separators=(",", ":")) + ");\n")

    genes = {}                                                                        # every gene of the gene models, so that the page can go to a gene by name, or say where it lies
    for symbol, chromosome, start, end, strand in database.execute("SELECT symbol, chromosome, start, end, strand FROM gene ORDER BY chromosome, start"):
        genes.setdefault(chromosome, []).append([symbol, start, end, strand])     # the strand since version 22.2 (Rob, 9 December 2026), for the page's Strand column
    if database.execute("SELECT 1 FROM sqlite_master WHERE name = 'microsatellite'").fetchone():    # version 23.7 (database 5.4, step 2j): the MIT markers, "strand" MIT
        for name, chromosome, start, end in database.execute("SELECT name, mm10_chromosome, mm10_start, mm10_end FROM microsatellite WHERE status = 'placed' AND mm10_start IS NOT NULL"):
            genes.setdefault(chromosome, []).append([name, start, end, "MIT"])
        for chromosome in genes: genes[chromosome].sort(key=lambda gene: gene[1])
    with open(os.path.join(BROWSER_FOLDER, "data", "genes.js"), "w", encoding="utf-8") as handle:
        handle.write("UMHET3_VIEWER.setGenes(" + json.dumps(genes, ensure_ascii=False, separators=(",", ":")) + ");\n")

    with open(BXD_LOCI, "w", encoding="utf-8") as handle:                             # the draft BXD loci as one plain table, for the package
        handle.write("# Draft loci of the BXD family for lifespan, and for genotype x diet, mm10. DRAFT and exploratory: thresholds and names are not yet agreed.\n"
                     "# Written by 3_export_for_browser.py (version 23.1, %s) from %s and %s, which QTL/name_bxd_loci.R made from the\n"
                     "# ATHENA job bxd_loci_table (output/squirm/bxd_loci_table). level: from p_one_T, the genome-wide P at the strongest T-age (significant at or under 0.05,\n"
                     "# suggestive at or under 0.63), not corrected for the search over T-ages. p_any_T and p_cauchy are so corrected: the caution. The interval is the\n"
                     "# 1.5-LOD support interval at the strongest T-age. replicated_in_UMHET3: from the published results of Arends et al. 2026 only, by this browser's rule.\n" % (datetime.date.today().isoformat(), BXD_NAMED, GXD_NAMED))
        for title, text in BXD_METHODS: handle.write("# %s: %s\n" % (title, text))
        handle.write("locus\tkind\tproposed_symbol\tlevel\tdiet\tchromosome\tproximal_mb\tpeak_mb\tdistal_mb\tlonger_lived_allele\tstrongest_T\tpeak_minus_log10_p\tpeak_lod\tp_one_T\tp_any_T\tp_cauchy\tlevel_cauchy\t"
                     "p_one_T_with_F1\tp_cauchy_with_F1\treplicated_in_UMHET3\n")
        for l in bxd_loci:
            r = l["row"]
            handle.write("\t".join([l["name"], l["kind"], l["symbol"], l["level"], l["diet"], r["chromosome"], r["proximal_mb"], r["peak_mb"], r["distal_mb"], l["allele"], r["peak_T"], r["peak_minus_log10_p"], r["peak_lod"],
                                    r["p_one_T"], r["p_any_T"], r["p_cauchy"], r["level_cauchy"], r.get("p_one_T_with_F1", ""), r.get("p_cauchy_with_F1", ""), l.get("replicated", "not applicable")]) + "\n")
    with open(os.path.join(BROWSER_FOLDER, "loci_mm10.txt"), "w", encoding="utf-8") as handle:
        handle.write("# Vita and Soma loci of Arends et al. 2026 (Tables 1 and 2), mm10. The chromosome is that of the marker.\nlocus\tkind\tchromosome\tproximal_mb\tpeak_mb\tdistal_mb\tmarker\tsnp\n")
        for l in loci: handle.write("%s\t%s\t%s\t%g\t%g\t%g\t%s\t%s\n" % (l["name"], l["kind"], l["chromosome"], l["from"], l["peak"], l["to"], l["marker"], l["snp"]))
    blocks = {}                                                                         # step 2e's haplotype blocks (exploratory), into each locus's summary
    with open(os.path.join(BROWSER_FOLDER, "haplotype_block_summary.tsv"), encoding="utf-8") as handle:
        for row in csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"): blocks[(row["locus"], row["chain"])] = row
    for l in loci + bxd_loci + inversions:
        for chain in ("mellow", "sensitive"):
            row = blocks.get((l["name"], chain))
            if row: l["facts"].append(["Haplotype blocks, %s chain (exploratory)" % chain, "%s blocks, median %s kb; haplotypes %s ± %s; genotypes told apart %s ± %s; at the peak block %s" % (
                row["blocks"], row["median_kb"], row["haplotypes_mean"], row["haplotypes_sd"], row["genotypes_mean"], row["genotypes_sd"], row["peak_genotypes"])])
    with open(os.path.join(BROWSER_FOLDER, "locus_summary.tsv"), "w", encoding="utf-8") as handle:     # one fact per line, each with its source
        handle.write("# Locus summary of the UM-HET3 & BXD Variant Browser (estimates as published; epistatic interactions left out), copied by 3_export_for_browser.py: Vita and Soma loci from Arends et al. 2026, Supplementary Table 1;\n"
                     "# draft BXD loci (exploratory) from the ATHENA job bxd_loci_table, as bxd_loci_draft_mm10.txt lists them; BXD inversions (version 23.2) from Rob Williams's slides of 11 December 2026,\n"
                     "# with what this browser's database and genotype files show at each. Values as the tables print them.\nlocus\tkind\tfact\tvalue\tsource\n")
        for l in loci + bxd_loci + inversions:
            for label, value in l["facts"]: handle.write("%s\t%s\t%s\t%s\t%s\n" % (l["name"], l["kind"], label, value,
                "this browser (founder sequence; draft BXD loci, exploratory)" if label.startswith("BXD, this browser") else l["facts_source"]))
    with open(os.path.join(BROWSER_FOLDER, "effective_haplotypes_by_locus.txt"), "w", encoding="utf-8") as handle:
        handle.write("# Effective haplotypes at the Vita and Soma loci of Arends et al. 2026. Exploratory; made by 3_export_for_browser.py on %s.\n" % datetime.date.today().isoformat())
        handle.write("# Bins of %d kb; two founders are alike in a bin if they differ at no more than %d confident SNPs. C = BALB/cByJ, B = C57BL/6J (the reference), H = C3H/HeJ, D = DBA/2J.\n" % (BIN // 1000, ALIKE_MAX))
        handle.write("# genotypes: how many of CH, BH, CD and BD can be told apart (degrees of freedom = genotypes - 1). Shares are of the interval's bins that have data.\n")
        handle.write("locus\tchromosome\tproximal_mb\tpeak_mb\tdistal_mb\tgroups_at_peak\tgenotypes_at_peak\tshare_1\tshare_2\tshare_3\tshare_4\tshare_mother_differs\tshare_father_differs\tbins\tbins_no_data\n")
        for e in summary:
            handle.write("%s\t%s\t%g\t%g\t%g\t%s\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%.2f\t%d\t%d\n" % ((e["name"], e["chromosome"], e["from"], e["peak"], e["to"], e["groups_at_peak"], e["genotypes_at_peak"])
                         + tuple(e["share_by_genotypes"]) + (e["share_mother_differs"], e["share_father_differs"], e["bins"], e["bins"] - e["bins_with_data"])))
    mismatched = [l["name"] for l in loci if l["chromosome"] != l["chromosome_in_table"]]
    print("loci of the paper: %d; draft BXD loci: %d; chromosome in the table differs from the marker's at: %s" % (len(loci), len(bxd_loci), ", ".join(mismatched) or "none"))
    for entry in index:
        if entry["kind"].startswith("BXD"): print("  %-26s Chr %-2s %7.2f to %7.2f Mb: %5d variants; at the peak %s (%d genotypes told apart in UM-HET3)" % (
            entry["name"], entry["chromosome"], entry["from"], entry["to"], entry["rows"], entry["groups_at_peak"], entry["genotypes_at_peak"]))
    print(open(os.path.join(BROWSER_FOLDER, "effective_haplotypes_by_locus.txt"), encoding="utf-8").read())
    sizes = [os.path.getsize(os.path.join(BROWSER_FOLDER, "data", name)) for name in os.listdir(os.path.join(BROWSER_FOLDER, "data"))]
    print("page data: %d files, %.1f MB in all, largest %.1f MB" % (len(sizes), sum(sizes) / 1e6, max(sizes) / 1e6))


export()
