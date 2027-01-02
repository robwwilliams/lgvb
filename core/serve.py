#
# serve.py - The local program behind the Locus & Genome Variant Browser: it answers the page's questions from a family's SQLite database
#
# Written by Claude (Fable 5.2) for Rob Williams, 31 December 2026.
#
#   THE BASE VERSION. This folder, core in the repository lgvb, holds the one master copy of the page and its program for every family
#   of every species. Rob Williams, 1 January 2027: "To avoid future confusion the 'base version' of the LGVB should probably have a
#   generic name rather than a species tag." Until page 0.33 the master lay in the rat family's repository. A family is a folder of its
#   own (family.json, loci.tsv, traits.tsv and its database), named to this program in LGVB_FAMILY; a change to the page is made here, once.
#
#   What it does. It serves the page (index.html, beside this file) and these answers, all read from a family's
#   database (docs/LGVB_core_contract says what it must hold). It listens on this computer only (127.0.0.1). It writes only when the
#   page's Add loci asks it to (one line of loci.tsv and a trait's columns of traits.tsv, with copies kept in history/), and QC_report.txt.
#     /api/status                      what the database is, the family, the chromosomes, the strains, the loci and the traits
#   The loci are read from loci.tsv beside this file each time the page asks, so a locus added there shows after a reload of
#   the page. If there is no loci.tsv, the loci of the database are shown. The file's own first lines say how to add one.
#   Each locus comes with its shoulders (the page calls them QTL environs since page 0.10; Rob Williams, 1 January 2027: "Shoulders is
#   a nice term but will not be clear to many readers ... if we replace with QTL environ we will probably get the idea across a bit
#   more easily"; the code keeps the first name): on each side, the strains that are first to have another haplotype than at the
#   locus's edge, with the place of each switch. The page draws the locus with these shoulders, so that its edges show.
#   Rule (Fable 5.2, 31 December 2026, after Rob's remark that a locus of one pattern shows no strain that switches): a
#   shoulder runs out to where SHOULDER_STRAINS strains have switched, and no farther than SHOULDER_MOST_BP.
#   The traits are read from traits.tsv beside this file in the same way: values by strain, by which the page can order the
#   strains' rows. Its own first lines say how to add one.
#     /api/search?q=<text>             genes whose name begins with the text, and loci whose name holds it
#     /api/loci?chr=&from=&to=         the loci that share some of a stretch (positions in Mb): the page's "Also here" alert,
#                                      for a person's own program as for the page
#     /readme                          the READ_ME_FIRST text file of the package (the folder above this one), as plain text
#     /api/region?chr=&from=&to=       for a stretch of a chromosome (positions in bp): its genes, each strain's haplotype
#                                      segments, the patterns of the smallest map, the large variants and the variants;
#                                      with &variants=0, the stretch without its variants (what the tracks need for the
#                                      shoulders of a locus)
#   A stretch longer than EVERY_VARIANT_UP_TO gets only the variants that SnpEff rates HIGH, MODERATE or LOW, and the answer
#   says so. Nothing longer than LARGEST_REGION is answered.
#
#   One program for every family (1 January 2027). Rob Williams: "let make sure that in so far as possible our mouse and rat versions of the
#   interface and the code are isomorphic. We want to make it easy on future you to swap in any of 1000 species". Nothing of a family is
#   written here. A family is a folder with family.json (its name, genome, founders, letters, colors, and where its database is), loci.tsv,
#   traits.tsv and a database of the core's layout (docs/LGVB_core_contract). The folder is this program's own, or the one named in the
#   environment as LGVB_FAMILY. The program asks every database for the same column names (allele_1 is the first founder's allele); a
#   database whose columns bear its founders' names says which is which in family.json (columns). A table that a family lacks (large
#   variants, priors, read depth) is passed over.
#
#   Chr Y and the mitochondrial genome (31 December 2026, with database 0.2, which this program needs). The mitochondrial
#   genome is M in the database and Mt on the page; a chromosome typed as Mt, MT, chrM or M is M. Neither recombines, so
#   each is one pattern, and a locus there has no shoulders. /api/status says for each chromosome where its calls come from
#   and how it is inherited; /api/region says it for the stretch, gives each segment's number of calls, and lists the
#   strains whose letter in a pattern rests on the direction of the cross and not on calls (Mt, 12 strains).
#
#   Read depth (1 January 2027, with database 0.4, which this program needs). Table depth_deletion holds the stretches that the strains
#   with one haplotype lack (step 14), and depth_deletion_strain each strain's own depth across each. /api/region returns both, so that
#   the page can list a stretch as a large deletion and draw it as a gap on the row of each strain that lacks it.
#
#   Priors (1 January 2027, with database 0.3, which this program needs). Rob Williams, 1 January 2027: "The reference rat
#   genome is close enough to the B in BXH to use as a starting point, and ditto for Hao's SHR substrains. We can add them as
#   columns of genotype 'priors' and then see how many variants we can validate in HXB/BXH." A prior is a variant that two
#   sister substrains of SHR (SHR/NCrl and SHR/NHsd) both carry in long reads: not a call of the parent. /api/region gives
#   each variant's temporary ID, the allele of the prior, the verdict of the strains' own calls, and what the row rests on
#   (basis); it gives the large priors of the stretch (large_priors) and counts the priors in it. /api/status counts them
#   in the census. The counts of "known differences" still mean the rows that rest on the parents' own calls.
#
#   How a typed position is read (basePair, used for loci.tsv). A number with a decimal point is megabases: 17.136 is
#   17,136,000. A whole number of 1,000 or more is bases. A whole number under 1,000 is megabases too (17 is 17 Mb), with two
#   exceptions: 0 and 1 are the first base of a chromosome, and on a chromosome shorter than 1 Mb (Mt) every whole number is
#   bases. Until 31 December 2026 every number under 1,000 was megabases, which made a start of 1 into 1 Mb.
#
#   The check of a trait and its locus (1 January 2027; qc.py, beside this file). Rob Williams, 1 January 2027: "there needs to be an
#   almost obligator QC step to prevent newbies from making mistakes having to do with outliers, transforms, thresholds of
#   significance". /api/qc?locus=<name> gives the check of a locus's own trait at its peak; a POST to /api/qc checks values that
#   were pasted into the page. The page shows the check with every trait, and it cannot be turned off.
#   "python3 serve.py qc" runs the check for every locus of loci.tsv that names a trait and writes QC_report.txt beside
#   this file. Besides that report it writes only on request from the page's Add loci (page 0.43).
#   A locus says which test is fair for it in the optional column test of loci.tsv: cis, for a gene's own expression or protein
#   at the gene's own place (one test, chosen beforehand); anything else, or nothing, is a scan of the genome.
#
# Run:   LGVB_FAMILY=<the family's folder> python3 serve.py      then open the address it prints. Stop it with Control-C.
#        LGVB_FAMILY=<the family's folder> python3 serve.py qc   to write QC_report.txt and stop.
#        In a family's package the family's files lie beside this program, in the folder browser: there  python3 browser/serve.py  is enough.
#
import datetime, http.server, io, json, math, os, pathlib, re, shutil, sqlite3, sys, threading, urllib.error, urllib.parse, urllib.request, webbrowser, zipfile
from html import unescape

if sys.version_info < (3, 7): sys.exit("This program needs Python 3.7 or newer. You have %s." % sys.version.split()[0])

# ---- Settings ----------------------------------------------------------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)                                                                 # qc.py lies beside this file
import qc
PAGE_VERSION = "0.65, 2 January 2027"                                                    # of the page and this program: the core, whatever the family
FAMILY_FOLDER = os.path.abspath(os.environ.get("LGVB_FAMILY") or HERE)                   # the family's folder: family.json, loci.tsv, traits.tsv; by default this program's own folder
FAMILY_FILE = os.path.join(FAMILY_FOLDER, "family.json")


def readFamily():
    """The family's settings, read afresh, so that a word changed in family.json shows when the page is reloaded."""
    with open(FAMILY_FILE, encoding="utf-8") as handle: settings = json.load(handle)
    for key in ("trait_link", "gene_link", "expression_link", "expression_search_link"):                          # an address that the page makes into a link must be a web address (code review, 2 January 2027)
        if key in settings and not str(settings[key]).lower().startswith(("https://", "http://")): settings[key] = ""
    for entry in list(settings.get("founders", [])) + list(settings.get("other_haplotypes", [])):   # and a color must be a color
        if isinstance(entry, dict) and "color" in entry and not re.match(r"#[0-9A-Fa-f]{3,8}\Z", str(entry["color"])): entry["color"] = "#999999"
    return settings


FAMILY = readFamily()                                                                    # read once for what must not change while the program runs: the database, the port, the letters, the columns
DATABASES = FAMILY["databases"]                                                          # the first one found is used
FOLDERS = [folder if os.path.isabs(folder) else os.path.join(FAMILY_FOLDER, folder) for folder in FAMILY.get("database_folders", ["."])]
PORT = FAMILY.get("port", 8767)
LOCI_FILE = os.path.join(FAMILY_FOLDER, "loci.tsv")                                      # loci to show; anyone may add rows
LOCI_COLUMNS = ["name", "chromosome", "start", "end", "peak", "gene", "what", "source", "group", "trait", "test"]    # group, trait and test are optional: the heading of the locus in the summary table, the trait of traits.tsv to order the strains by, and the test that is fair for it (cis, or a scan of the genome)
QC_REPORT = os.path.join(FAMILY_FOLDER, "QC_report.txt")                                          # written by "serve.py qc": the check of every locus that names a trait
MOST_POSTED = 2_000_000                                                                  # bytes of a POST that are read: pasted values are far smaller
TRAITS_FILE = os.path.join(FAMILY_FOLDER, "traits.tsv")                                         # values by strain, to order the strains' rows by; anyone may add columns
# Page 0.40: one family, several sets of loci. Rob Williams, 1 January 2027: "'Summary table of all loci' could be followed with the set name, and possibly
# even a Change set and Add loci functions." The family's own folder holds the first set; family.json may name more folders under "sets", each with a
# loci.tsv (and its traits.tsv). The page asks to change the set, this program then reads the other folder's files, and the page loads again.
SET_FOLDERS = [FAMILY_FOLDER] + [folder for folder in (path if os.path.isabs(path) else os.path.normpath(os.path.join(FAMILY_FOLDER, path)) for path in FAMILY.get("sets", []))
                                 if os.path.exists(os.path.join(folder, "loci.tsv")) and os.path.abspath(folder) != FAMILY_FOLDER]
SET_FOLDER = FAMILY_FOLDER                                                               # the folder of the set in use


def useSet(index):
    """Change the set of loci and traits in use to another of the family's sets."""
    global SET_FOLDER, LOCI_FILE, QC_REPORT, TRAITS_FILE
    SET_FOLDER = SET_FOLDERS[index]
    LOCI_FILE, QC_REPORT, TRAITS_FILE = os.path.join(SET_FOLDER, "loci.tsv"), os.path.join(SET_FOLDER, "QC_report.txt"), os.path.join(SET_FOLDER, "traits.tsv")


SHOULDER_STRAINS = FAMILY.get("environs", {}).get("strains", 3)                          # a locus is drawn with its environs (first called shoulders): on each side out to where this many strains have switched haplotype
SHOULDER_MOST_BP = FAMILY.get("environs", {}).get("most_bp", 3_000_000)                  # and no farther than this from the locus's edge
SHOULDER_SEARCH_BP = FAMILY.get("environs", {}).get("search_bp", 30_000_000)             # how far the first switches are looked for, to be named in words
SIDES = FAMILY["sides"]                                                                  # which letters count as which founder's haplotype; a letter that is not here is left out of tests and of switches
FIRST, SECOND = FAMILY["founders"][0]["letter"], FAMILY["founders"][1]["letter"]         # the two founders' letters
LARGEST_REGION = 60_000_000
EVERY_VARIANT_UP_TO = 3_000_000
MOST_ROWS = 60000
# The columns asked of every database, by the core's names: allele_1 is the first founder's allele, allele_2 the second's; depth likewise; prior_2 is the prior for the second founder's haplotype.
VARIANT_COLUMNS = ["id", "position", "ref", "allele_1", "allele_2", "kind", "tier", "differs_from_reference", "effect", "impact", "gene", "between_genes", "protein_change", "coding_change", "depth_1", "depth_2", "quality", "transcript", "temporary_id", "prior_2", "family_verdict", "basis"]
LARGE_COLUMNS = ["id", "start", "end", "length", "type", "carries_1", "carries_2", "strains_carrying", "follows", "carriers_2", "carriers_1", "others_2", "others_1", "samples_supporting", "chromosome_2"]
LARGE_PRIOR_COLUMNS = ["temporary_id", "start", "end", "kind", "length", "verdict", "sites_inside", "depth_2", "depth_1", "gene", "between_genes"]   # table large_prior: what close relatives of a founder carry (long reads)
BASIS_CALLS, BASIS_CONFIRMED, BASIS_PRIOR = "calls of the parents", "prior, confirmed by the strains", "prior only"                                # column basis of table variant
DEPTH_COLUMNS = ["temporary_id", "start", "end", "length", "lost_in", "lost_bins", "bins", "sites", "strains_2", "strains_1", "depth_2", "depth_1", "depth_parent_2", "depth_parent_1", "parents", "strains_against", "long_read_share", "long_read_id", "gene", "between_genes"]   # table depth_deletion: stretches that one haplotype lacks, from the strains' read depth
GAIN_COLUMNS = ["temporary_id", "start", "end", "length", "gained_in", "gained_bins", "bins", "sites", "strains_2", "strains_1", "depth_2", "depth_1", "depth_parent_2", "depth_parent_1", "parents", "strains_against", "long_read_share", "long_read_id", "gene", "between_genes"]   # table depth_gain (page 0.58): stretches of which one haplotype carries more copies, from the strains' read depth
DEPTH_CONFIRMS = "depth confirms it"                                                                                                                # the verdict of table large_prior that confirms a deletion


def findDatabase():
    for folder in FOLDERS:
        for name in DATABASES:
            path = os.path.join(folder, name)
            if os.path.exists(path): return path
    sys.exit("No database found. Put %s in this folder: %s" % (DATABASES[0], os.path.normpath(FOLDERS[0])))   # the folder's own name, and no period after it: "families/bxd/.." read as the folder above (2 January 2027)


PATH = findDatabase()
TRAITS_PATH = next((os.path.join(folder, name) for folder in FOLDERS for name in FAMILY.get("traits_at_places", []) if os.path.exists(os.path.join(folder, name))), None)   # optional: every trait's LOD at every pattern (tables trait, trait_at_pattern, trait_value); without it the page says nothing of traits that map at a place
GENE_COUNTS, MOST_GENES_COUNTED = {}, 1500                                                 # differences between the founders inside each gene, counted once and kept; a stretch with more genes than this is drawn without them
HERE_FLOOR, HERE_MOST = 3.0, 200                                                         # the traits listed for a stretch: a LOD of this or more at one of its patterns; and at most this many, the highest first
TABLES = set()                                                                           # the tables this family's database has; filled at the first question


def has(db, table):
    """Whether the family's database has a table. Large variants, priors and read depth are a family's to have or not."""
    if not TABLES: TABLES.update(row[0] for row in db.execute("SELECT name FROM sqlite_master WHERE type = 'table'"))
    return table in TABLES


def asked(table, names):
    """The columns of a table by the core's names, each read from the column this family's database uses for it (family.json, columns)."""
    own = FAMILY.get("columns", {}).get(table, {})
    said = FAMILY.get("differs_values") or {}
    parts = []
    for name in names:
        if table == "variant" and name == "differs_from_reference" and any(key != value for key, value in said.items()):   # which founder differs from the reference: 1, 2 or both, whatever this database writes
            parts.append("CASE differs_from_reference " + " ".join("WHEN '%s' THEN '%s'" % (key.replace("'", "''"), value.replace("'", "''")) for key, value in said.items()) + ' ELSE differs_from_reference END AS "differs_from_reference"')
        else: parts.append('"%s" AS "%s"' % (own[name], name) if name in own else '"%s"' % name)
    return ", ".join(parts)


def connect(): return sqlite3.connect(pathlib.Path(os.path.abspath(PATH)).as_uri() + "?mode=ro", uri=True)   # abspath keeps a mapped drive's letter on Windows; resolve() would turn it into \\\\server\\share, which SQLite refuses (code review, 1 January 2027)


def chromosomeName(text):
    """A chromosome as typed (4, chr4, Chr X, Mt, chrM) as the database names it: 1 to 20, X, Y, and M for the mitochondrial genome."""
    name = text.strip()
    if name[:3].lower() == "chr": name = name[3:].strip()
    name = name.upper()
    return "M" if name in ("M", "MT") else name


def numberFrom(cell, commas=False):
    """The one reader of numbers typed by people. A comma is read only where it can mean one thing: between groups of three digits
    of a whole number, and only where commas are allowed (positions). 10,6 is refused, because it is 10.6 to half of Europe and 106
    to this program's first version, which read it so without a word. Infinity and not-a-number are refused too.
    (There were three readers of a number here, and they gave two answers. Dijkstra, by way of the reviewer: he had been under
    the impression that the purpose of a procedure was to be called.)"""
    cleaned = cell.strip().replace(" ", "")
    if "," in cleaned:
        if not commas or not re.match(r"^[-+]?\d{1,3}(,\d{3})+$", cleaned): raise ValueError("%s has a comma: write the decimal point as . and leave thousands unmarked" % cell)
        cleaned = cleaned.replace(",", "")
    value = float(cleaned)
    if not math.isfinite(value): raise ValueError("%s is not a finite number" % cell)
    return value, cleaned


def basePair(text, short=False):
    """A position as typed: 17136297, 17,136,297 or 17.136. A number with a decimal point is megabases, and so is a whole number
    under 1,000 (17 is 17 Mb), with two exceptions: 0 and 1 are the first base of a chromosome, and on a chromosome shorter
    than 1 Mb (short: the mitochondrial genome) every whole number is bases. 1,000 or more is always bases."""
    value, cleaned = numberFrom(text, commas=True)
    whole = "." not in cleaned and "e" not in cleaned.lower()
    if value >= 1000 or (whole and (short or value <= 1)): return max(1, int(round(value)))
    return int(round(value * 1e6))


def linesOf(text):
    """The lines of a table's text. Only a line feed or a carriage return ends a line: Python's splitlines() also cuts at seven other
    characters (a form feed, a vertical tab, the line separator U+2028 that text copied from the web or a PDF can hold), which broke a
    row in two (code review, 2 January 2027)."""
    lines = re.split(r"\r\n|\r|\n", text)
    return lines[:-1] if lines and lines[-1] == "" else lines


def isNote(line):
    """A line of loci.tsv or traits.tsv that is empty or a note. A spreadsheet that saves the file wraps a note that holds a quotation
    mark in quotation marks of its own, so a note may begin with "# as well as with #. (The files used to tell people, in
    quotation marks, to save them from a spreadsheet, and the quotation marks were what the spreadsheet broke them with.
    Documentation, too, is executed.)"""
    return not line.strip() or line.lstrip('\ufeff" \t').startswith("#")


def cellsOf(line):
    """The cells of a tab-separated line, each without the quotation marks a spreadsheet may have put round it."""
    cells = []
    for cell in line.rstrip("\r\n").split("\t"):
        cell = cell.strip()
        if len(cell) >= 2 and cell[0] == '"' and cell[-1] == '"': cell = cell[1:-1].replace('""', '"').strip()
        cells.append(cell)
    return cells


def naturalKey(name):
    """A name in the order a person expects: BXH2 before BXH10, and BXD24a after BXD24."""
    return [int(part) if part.isdigit() else part.upper() for part in re.split(r"(\d+)", name)]


def sendable(answer):
    """An answer as JSON for the page. A number that is not finite is refused here, with a message, and not sent as NaN, which a browser cannot read."""
    return json.dumps(answer, allow_nan=False).encode()


SHOULDERS = {}                                                                           # worked out once for each place and kept: the database does not change while the program runs


def shoulders(db, chromosome, start, end):
    """The shoulders of a locus. On each side: the strains that are first, on the way out, to have another haplotype than in the
    pattern at the locus's edge, each with the place where it is first seen switched (the end, facing the locus, of the pattern
    in which it differs), and the place to draw to: where SHOULDER_STRAINS strains have switched, at most SHOULDER_MOST_BP out."""
    key = (chromosome, start, end)
    if key in SHOULDERS: return SHOULDERS[key]
    patterns = db.execute("SELECT pattern, first_bp, last_bp FROM pattern WHERE chromosome = ? ORDER BY first_bp", (chromosome,)).fetchall()
    length = (db.execute("SELECT length FROM chromosome WHERE name = ?", (chromosome,)).fetchone() or [end])[0]
    inside = [at for at, pattern in enumerate(patterns) if pattern[2] >= start and pattern[1] <= end]
    answer = {"strains": SHOULDER_STRAINS, "most_bp": SHOULDER_MOST_BP, "start": max(1, start - SHOULDER_MOST_BP), "end": min(length, end + SHOULDER_MOST_BP), "proximal": [], "distal": []}
    if inside:                                                                           # on Chr Y and Mt, one pattern each, neither walk below takes a step: no strain switches, both lists stay empty
        calls = lambda at: {strain: SIDES.get(haplotype) for strain, haplotype in db.execute("SELECT strain, haplotype FROM pattern_call WHERE pattern = ?", (patterns[at][0],))}
        for name, step, edge in (("proximal", -1, inside[0]), ("distal", 1, inside[-1])):
            core, seen, at = calls(edge), {}, edge + step
            while 0 <= at < len(patterns) and len(seen) < SHOULDER_STRAINS:
                facing = patterns[at][2] if step < 0 else patterns[at][1]                      # the end of this pattern that faces the locus
                if abs(facing - (start if step < 0 else end)) > SHOULDER_SEARCH_BP: break
                there = calls(at)
                for strain in sorted(core):
                    if strain not in seen and core[strain] and there.get(strain) and there[strain] != core[strain]: seen[strain] = facing
                at += step
            answer[name] = [[strain, place] for strain, place in sorted(seen.items(), key=lambda item: (abs(item[1] - start), item[0]))][:SHOULDER_STRAINS]
            if len(answer[name]) == SHOULDER_STRAINS:                                      # the shoulder ends where the last of them switches, if that is nearer than the limit
                last = answer[name][-1][1]
                if step < 0: answer["start"] = max(answer["start"], min(last, start))
                else: answer["end"] = min(answer["end"], max(last, end))
    SHOULDERS[key] = answer
    return answer


GENE_NAMES = {}                                                                         # symbol -> [full name, other names], read once from the family's gene_names.tsv (made by make_gene_names.py)


def geneNames():
    """The names of the family's genes, by symbol: what a gene is called says what it does, which a symbol alone does not."""
    path = os.path.join(FAMILY_FOLDER, "gene_names.tsv")
    if not GENE_NAMES and os.path.exists(path):
        with open(path, encoding="utf-8-sig", errors="replace") as lines:
            for line in lines:
                if isNote(line): continue
                cells = line.rstrip("\r\n").split("\t")
                if len(cells) >= 2 and cells[0] != "symbol": GENE_NAMES[cells[0]] = [cells[1], cells[2] if len(cells) > 2 else ""]
    return GENE_NAMES


CIS_EFFECTS = {}                                                                        # symbol -> the gene's peak cis score, read once from the family's cis_eqtl.tsv
CIS_FIELDS = ("score", "difference", "higher", "strains", "tissue", "dataset", "record", "score_allowing_for_groups", "records", "records_with_cis_peak")


def plainNumber(text):
    """A number of a table the program made itself, or None."""
    try: value = float(text)
    except (TypeError, ValueError): return None
    return value if math.isfinite(value) else None


def cisEffects():
    """How much each gene's own expression differs between the two haplotypes at the gene, by symbol: the family's cis_eqtl.tsv, where it
    has one. Page 0.57. Rob Williams, 2 January 2027: "We do need to list all protein coding genes in our table is some way and perhaps
    we can give them peak cis-eQTL scores in any BXD tissue. It really does not matter of the cis effect is an artifact of hybridization due
    to a SNP or indel or the real deal. If, in addition, the cis additive effect has a D high allele we can assume it is likely to be real."
    A cis effect marks a variant at the gene that the list of sequence differences may not hold: a large one, or one the short reads missed."""
    path = os.path.join(FAMILY_FOLDER, "cis_eqtl.tsv")
    if not CIS_EFFECTS and os.path.exists(path):
        header = None
        with open(path, encoding="utf-8-sig", errors="replace") as lines:
            for line in lines:
                if isNote(line): continue
                cells = [cell.strip() for cell in line.rstrip("\r\n").split("\t")]
                if header is None: header = [cell.lower() for cell in cells]; continue
                row = dict(zip(header, cells))
                if not row.get("symbol"): continue
                kept = {field: row.get(field, "") for field in CIS_FIELDS}
                for field in ("score", "difference", "strains", "score_allowing_for_groups", "records", "records_with_cis_peak"): kept[field] = plainNumber(kept[field])
                CIS_EFFECTS[row["symbol"]] = kept
    return CIS_EFFECTS


CPG_SITES = {}                                                                          # chromosome -> the family's CpG sites there, in order
CPG_FIELDS = ("id", "position", "strand", "gene", "where", "mean_methylation", "with_age", "with_lifespan", "with_diet", "with_weight", "variant_at_site", "variant_sure", "variants_under_probe")


def cpgSites():
    """The CpG sites whose methylation was measured in the family, by chromosome: the family's cpg_sites.tsv, where it has one (LGVB v0.61).
    Rob Williams, 2 January 2027: "Would it make sense to add mouse CpG sites to our LGVB. I think Beni would greatly appreciate this addition."
    The page draws them as a row; a site that a variant changes is whole on one haplotype only, so its methylation must differ between them."""
    path = os.path.join(FAMILY_FOLDER, "cpg_sites.tsv")
    if not CPG_SITES and os.path.exists(path):
        header, found = None, {}
        with open(path, encoding="utf-8-sig", errors="replace") as lines:
            for line in lines:
                if isNote(line): continue
                cells = [cell.strip() for cell in line.rstrip("\r\n").split("\t")]
                if header is None: header = [cell.lower() for cell in cells]; continue
                row = dict(zip(header, cells))
                try: position = int(row.get("position", ""))
                except ValueError: continue
                if not row.get("id") or not row.get("chromosome"): continue
                found.setdefault(chromosomeName(row["chromosome"]), []).append([row["id"], position] + [row.get(field, "") for field in CPG_FIELDS[2:]])
        for chromosome, rows in found.items(): CPG_SITES[chromosome] = sorted(rows, key=lambda row: row[1])
    return CPG_SITES


def strainKey(name):
    """A strain's name as it is compared: HXB1, hxb-1, HXB1/Ipcv and BXH02 are all one strain."""
    key = name.split("/")[0].upper().replace("-", "").replace("_", "").replace(" ", "")
    letters, digits = key.rstrip("0123456789"), key[len(key.rstrip("0123456789")):]
    return letters + (str(int(digits)) if digits else "")


def readTraits(db):
    """The traits by which the page can order the strains: one column a trait in traits.tsv, one row a strain. Rows named "what"
    and "source" say what each trait is and where it comes from. Returns the traits and what was wrong with the file."""
    if not os.path.exists(TRAITS_FILE): return [], []
    strains = {strainKey(row[0]): row[0] for row in db.execute("SELECT name FROM strain WHERE kind <> 'parent'")}
    others = {strainKey(row[0]) for row in db.execute("SELECT name FROM strain WHERE kind = 'parent'")} | {strainKey(name) for name in FAMILY.get("not_strains", [])}
    traits, problems, unknown, columns = [], [], [], None                              # columns: for each cell after the first, the trait it belongs to and which of its fields
    try: content = linesOf(open(TRAITS_FILE, encoding="utf-8-sig", errors="replace").read())
    except OSError as error: return [], ["traits.tsv could not be opened (%s). If it is open in a spreadsheet, close it there and reload the page." % error]
    if any("\ufffd" in line for line in content): problems.append("traits.tsv is not saved as UTF-8: some letters could not be read and show as \ufffd. Save it as tab-delimited text in UTF-8.")
    if True:
        for number, line in enumerate(content, 1):
            if isNote(line): continue
            cells = cellsOf(line)
            if columns is None:
                if len(cells) < 2: problems.append("line %d: the first row must hold the word strain and then one name for each trait, with tabs between them" % number); break
                columns, by_name = [], {}
                for name in cells[1:]:                                                 # a column named "<trait> [SE]" or "<trait> [N]" holds that trait's standard errors or numbers of cases (page 0.5)
                    field = "se" if name.lower().endswith(" [se]") else "n" if name.lower().endswith(" [n]") else "values"
                    if not name: columns.append(None)
                    elif field == "values":
                        by_name[name.lower()] = {"name": name, "what": "", "source": "", "units": "", "keywords": "", "values": {}, "se": {}, "n": {}, "others": {}}
                        traits.append(by_name[name.lower()]); columns.append((by_name[name.lower()], "values"))
                    elif name[:name.rindex(" [")].strip().lower() in by_name: columns.append((by_name[name[:name.rindex(" [")].strip().lower()], field))
                    else: problems.append("line %d: the column %s comes before, or without, the column of its trait" % (number, name)); columns.append(None)
                continue
            first, rest = cells[0], cells[1:len(columns) + 1]
            if first.lower() in ("what", "source", "units", "keywords"):     # keywords (page 0.50): the words that mark a gene as named for the trait, such as copper                       # units: for the additive effect that the page prints at a locus (page 0.6)
                for column, cell in zip(columns, rest):
                    if column and column[1] == "values": column[0][first.lower()] = cell
                continue
            if strainKey(first) not in strains:
                if strainKey(first) not in others: unknown.append(first)
                else:                                                                  # a founder or an F1 (page 0.29): its values are kept beside the trait, so that the page can say whether they were measured; no test uses them
                    for column, cell in zip(columns, rest):
                        if column and column[1] == "values" and cell.lower() not in ("", "x", "na", "nan", "n/a", "-", "."):
                            try: column[0]["others"][first] = numberFrom(cell)[0]
                            except ValueError: pass
                continue
            for column, cell in zip(columns, rest):
                if column is None or cell.lower() in ("", "x", "na", "nan", "n/a", "-", "."): continue
                try: column[0][column[1]][strains[strainKey(first)]] = numberFrom(cell)[0]
                except ValueError as error: problems.append("line %d (%s, %s): %s" % (number, first, column[0]["name"], error if "comma" in str(error) or "finite" in str(error) else "%s is not a number" % cell))
    if unknown: problems.append("no strain of the family is named %s" % ", ".join(unknown[:12]) + (" and %d more" % (len(unknown) - 12) if len(unknown) > 12 else ""))
    return [trait for trait in traits if trait["values"]], problems


def readLoci(db):
    """The loci to show, and what was wrong with any row of loci.tsv. A row needs a name, and either a place (chromosome, start, end)
    or a gene. With a gene alone, the limits are those of the pattern or patterns that hold the gene."""
    keys = ("name", "chromosome", "start", "end", "peak", "what", "source")
    if not os.path.exists(LOCI_FILE):
        loci = [dict(zip(keys, row), gene="", group="", trait="", test="") for row in db.execute("SELECT name, chromosome, start, end, peak, what, source FROM locus")]
        for locus in loci: locus["shoulders"] = shoulders(db, locus["chromosome"], locus["start"], locus["end"])
        return loci, []
    loci, problems, header = [], [], None
    lengths = dict(db.execute("SELECT name, length FROM chromosome"))
    try: content = linesOf(open(LOCI_FILE, encoding="utf-8-sig", errors="replace").read())
    except OSError as error: return [], ["loci.tsv could not be opened (%s). If it is open in a spreadsheet, close it there and reload the page." % error]
    if any("\ufffd" in line for line in content): problems.append("loci.tsv is not saved as UTF-8: some letters could not be read and show as \ufffd. Save it as tab-delimited text in UTF-8.")
    named = {}                                                                         # the names seen, with the line of each: the page finds a locus by its name
    if True:
        for number, line in enumerate(content, 1):
            if isNote(line): continue
            cells = cellsOf(line)
            if header is None:
                header = [cell.lower() for cell in cells]
                if "name" not in header: problems.append("line %d: the first row must name the columns (%s), with tabs between them" % (number, ", ".join(LOCI_COLUMNS))); break
                continue
            row = dict(zip(header, cells))
            get = lambda key: row.get(key, "")
            try:
                if not get("name"): raise ValueError("no name")
                if get("name").lower() in named: raise ValueError("the name %s is already used on line %d: give each locus a name of its own" % (get("name"), named[get("name").lower()]))
                chromosome, start, end, peak = chromosomeName(get("chromosome")), None, None, None
                short = lengths.get(chromosome, 10 ** 9) < 1_000_000                       # the mitochondrial genome: whole numbers are bases
                if get("start") and get("end"): start, end = sorted((basePair(get("start"), short), basePair(get("end"), short)))
                if get("peak"): peak = basePair(get("peak"), short)
                if get("gene"):
                    found = db.execute("SELECT chromosome, start, end FROM gene WHERE symbol = ? COLLATE NOCASE ORDER BY end - start DESC", (get("gene"),)).fetchone()
                    if not found: raise ValueError("no gene named %s in the database" % get("gene"))
                    if start is None:
                        chromosome = found[0]
                        limits = db.execute("SELECT MIN(first_bp), MAX(last_bp) FROM pattern WHERE chromosome = ? AND last_bp >= ? AND first_bp <= ?", (found[0], found[1], found[2])).fetchone()
                        start, end = (limits[0], limits[1]) if limits[0] is not None else (found[1], found[2])
                    if peak is None and found[0] == chromosome: peak = (found[1] + found[2]) // 2
                if start is None: raise ValueError("give a start and an end, or a gene")
                if not chromosome: raise ValueError("no chromosome")
                if chromosome not in lengths: raise ValueError("there is no chromosome %s" % chromosome)
                if not 1 <= start < end: raise ValueError("the start (%s) must lie before the end (%s): a locus given by one marker needs a stretch round it, or the gene's name alone" % (format(start, ","), format(end, ",")))
                if end > lengths[chromosome]: raise ValueError("the end (%s) lies beyond the end of chromosome %s (%s)" % (format(end, ","), chromosome, format(lengths[chromosome], ",")))
                if end - start > LARGEST_REGION: raise ValueError("the locus is longer than %d Mb, the most the page can show" % (LARGEST_REGION // 1_000_000))
                named[get("name").lower()] = number
                loci.append({"name": get("name"), "chromosome": chromosome, "start": start, "end": end, "peak": peak if peak is not None else (start + end) // 2, "gene": get("gene"),
                             "what": get("what"), "source": get("source"), "group": get("group"), "trait": get("trait"), "test": "cis" if get("test").lower() == "cis" else "genome", "shoulders": shoulders(db, chromosome, start, end)})
            except (ValueError, OverflowError) as error:
                problems.append("line %d (%s): %s" % (number, get("name") or "no name", error))
    return loci, problems


CENSUS = {}                                                                            # counted at the first request and kept: the database does not change while the program runs


def census(db):
    """The numbers behind the page's top line: known differences by kind, all and those called in all four founder samples (tier 1).
    They count the rows that rest on the parents' own calls. The priors (database 0.3) are counted apart: the rows of the parents'
    calls that two SHR substrains carry too, the priors that are rows of their own (confirmed by the strains, or priors only, by
    the strains' verdict), and the large priors. Read from table variant_count, which step 3 fills."""
    if CENSUS: return CENSUS
    by_kind, impact, differs = {"SNP": [0, 0], "indel": [0, 0], "several bases": [0, 0]}, {}, {}
    priors = {"also_a_prior": 0, "confirmed": 0, "only": 0, "by_verdict": {}}
    for basis, kind, tier, rated, which, verdict, a_prior, count in db.execute("SELECT basis, kind, tier, impact, differs_from_reference, family_verdict, a_prior, variants FROM variant_count"):
        if basis == BASIS_CALLS:
            row = by_kind.setdefault(kind, [0, 0]); row[0] += count; row[1] += count if tier == 1 else 0
            if rated in ("HIGH", "MODERATE", "LOW"): impact[rated] = impact.get(rated, 0) + count
            which = (FAMILY.get("differs_values") or {}).get(which, which)          # 1, 2 or both
            differs[which] = differs.get(which, 0) + count
            if a_prior: priors["also_a_prior"] += count
        else:
            priors["confirmed" if basis == BASIS_CONFIRMED else "only"] += count
            priors["by_verdict"][verdict] = priors["by_verdict"].get(verdict, 0) + (count if basis == BASIS_PRIOR else 0)
    priors["large_by_kind"] = dict(db.execute("SELECT kind, COUNT(*) FROM large_prior GROUP BY kind")) if has(db, "large_prior") else {}
    priors["large_by_verdict"] = dict(db.execute("SELECT verdict, COUNT(*) FROM large_prior GROUP BY verdict")) if has(db, "large_prior") else {}
    if not (priors["also_a_prior"] or priors["confirmed"] or priors["only"] or priors["large_by_kind"]): priors = None      # a family without priors
    if priors: priors["large"], priors["large_confirmed"] = sum(priors["large_by_kind"].values()), priors["large_by_verdict"].get(DEPTH_CONFIRMS, 0)
    counted = {"kinds": by_kind, "total": [sum(row[0] for row in by_kind.values()), sum(row[1] for row in by_kind.values())], "impact": impact, "differs": differs, "priors": priors,
               "gains": dict(db.execute("SELECT gained_in, COUNT(*) FROM depth_gain GROUP BY gained_in")) if has(db, "depth_gain") else None,                        # 0.58: stretches with more copies on one haplotype
               "depth": dict(db.execute("SELECT lost_in, COUNT(*) FROM depth_deletion GROUP BY lost_in")) if has(db, "depth_deletion") else None,                    # 0.4: stretches that one haplotype lacks, by the haplotype
               "one_haplotype": [list(row) for row in db.execute("SELECT chromosome, COUNT(*), SUM(tier = 1) FROM variant WHERE chromosome IN (SELECT name FROM chromosome WHERE inheritance NOT IN ('autosome', 'X')) GROUP BY chromosome ORDER BY chromosome DESC")],   # Chr Y, then Mt: all, and tier 1
               "large": db.execute("SELECT COUNT(*) FROM structural_variant").fetchone()[0] if has(db, "structural_variant") else 0,
               "large_follow": db.execute("SELECT COUNT(*) FROM structural_variant WHERE follows IN (?, ?)", (FIRST, SECOND)).fetchone()[0] if has(db, "structural_variant") else 0}
    CENSUS.update(counted)                                                             # in one stroke: two requests at once must never find it half filled (code review, 1 January 2027)
    return CENSUS


def readmePath():
    """The READ_ME_FIRST file of the package, which lies in the folder above this one; None in the repository, which has none."""
    above = os.path.dirname(FAMILY_FOLDER)
    names = sorted(name for name in os.listdir(above) if name.startswith("READ_ME_FIRST") and name.endswith(".txt"))
    return os.path.join(above, names[-1]) if names else None


QC_PATTERNS, QC_KEPT = [], {}                                                             # the patterns with each founder's strains, and the checks already made: the database does not change while the program runs


def qcPatterns(db):
    """Every pattern of the genome with the strains that carry each founder's haplotype in it (the two founders of family.json)."""
    if QC_PATTERNS: return QC_PATTERNS
    with PATTERNS_LOCK:                                                                # two first requests at once must not both fill the list (code review, 2 January 2027)
        if QC_PATTERNS: return QC_PATTERNS
        return fillPatterns(db)


PATTERNS_LOCK, WRITE_LOCK = threading.Lock(), threading.Lock()                           # one at a time: filling the kept patterns; changing the set or writing its tables


def fillPatterns(db):
    first, second = FIRST, SECOND
    found = {}
    for pattern, chromosome, first_bp, last_bp in db.execute("SELECT pattern, chromosome, first_bp, last_bp FROM pattern ORDER BY pattern"):
        found[pattern] = {"pattern": pattern, "chromosome": chromosome, "first_bp": first_bp, "last_bp": last_bp, "first": [], "second": []}
    for pattern, strain, letter in db.execute("SELECT pattern, strain, haplotype FROM pattern_call"):
        side = SIDES.get(letter)
        if pattern in found and side in (first, second): found[pattern]["first" if side == first else "second"].append(strain)
    QC_PATTERNS.extend(found.values())
    return QC_PATTERNS


STRAIN_GROUPS = []                                                                       # what the groups are called, and each strain's group: worked out once


def strainGroups(db):
    """The groups of the family's strains, for the check (family.json, strain_groups): for the BXD family the epochs, by the number in a
    strain's name. Returns (what the groups are called, {strain: group}), or None for a family that names no groups."""
    setting = FAMILY.get("strain_groups")
    if not setting: return None
    if not STRAIN_GROUPS:
        mapping = {}
        for (name,) in db.execute("SELECT name FROM strain WHERE kind <> 'parent'"):
            digits = re.search(r"(\d+)", name)
            for group in setting.get("by_number", []) if digits else []:
                if group["from"] <= int(digits.group(1)) <= group["to"]: mapping[name] = group["name"]; break
        STRAIN_GROUPS.extend([setting.get("name") or "group", mapping])
    return tuple(STRAIN_GROUPS)


def qcAt(patterns, chromosome, bp):
    """The index of the pattern that holds a place, or of the nearest one on the chromosome; None if the chromosome has none."""
    best, apart = None, None
    for index, pattern in enumerate(patterns):
        if pattern["chromosome"] != chromosome: continue
        distance = 0 if pattern["first_bp"] <= bp <= pattern["last_bp"] else min(abs(pattern["first_bp"] - bp), abs(pattern["last_bp"] - bp))
        if apart is None or distance < apart: best, apart = index, distance
    return best


def qcCheck(db, trait, chromosome, bp, test):
    patterns = qcPatterns(db)
    at = qcAt(patterns, chromosome, bp)
    if at is None: return {"error": "There is no pattern on chromosome %s to test at." % chromosome}
    key = (trait["name"], tuple(sorted(trait["values"].items())), tuple(sorted((trait.get("se") or {}).items())), trait.get("units", ""), at, test)
    if key not in QC_KEPT:
        QC_KEPT[key] = qc.check(patterns, trait, at, test, (FIRST, SECOND), strainGroups(db))
        QC_KEPT[key]["cannot_see"] = qc.CANNOT_SEE
    return QC_KEPT[key]


def qcOfLocus(query):
    """The check of a locus's own trait at the locus's peak."""
    name = query.get("locus", [""])[0]
    db = connect()
    try:
        loci = [locus for locus in readLoci(db)[0] if locus["name"] == name]
        if not loci: return {"error": "There is no locus named %s." % name}
        locus = loci[0]
        traits = [trait for trait in readTraits(db)[0] if trait["name"].lower() == locus["trait"].lower()] if locus["trait"] else []
        if not traits: return {"none": "No trait is named for this locus, so there is nothing to check."}
        return qcCheck(db, traits[0], locus["chromosome"], locus["peak"], locus["test"])
    finally: db.close()


def qcOfPosted(payload):
    """The check of values sent by the page (pasted values): {"name", "values": {strain: value}, "se", "units", "chromosome", "bp", "test"}."""
    db = connect()
    try:
        strains = {strainKey(row[0]): row[0] for row in db.execute("SELECT name FROM strain WHERE kind <> 'parent'")}
        clean = lambda given: {strains[strainKey(name)]: float(value) for name, value in (given or {}).items() if strainKey(str(name)) in strains and isinstance(value, (int, float)) and value == value}
        trait = {"name": str(payload.get("name") or "Pasted values")[:200], "values": clean(payload.get("values")), "se": clean(payload.get("se")), "units": str(payload.get("units") or "")[:60]}
        return qcCheck(db, trait, chromosomeName(str(payload.get("chromosome", ""))), int(payload.get("bp", 0)), "cis" if payload.get("test") == "cis" else "genome")
    finally: db.close()


def writeQcReport():
    """The check of every locus of loci.tsv that names a trait, written to QC_report.txt beside this file, and printed."""
    db = connect()
    loci, problems = readLoci(db)
    traits = {trait["name"].lower(): trait for trait in readTraits(db)[0]}
    lines = ["QC_report.txt - the check of every locus that names a trait (written by the page's program: serve.py qc)", "%s; database %s; %s" % (datetime.datetime.now().strftime("%d %B %Y %H:%M").lstrip("0"), os.path.basename(PATH), FAMILY["family"]),
             "Each trait is one value a strain. LOD: simple regression of the values on the haplotype at the locus's peak, with no correction for kinship.", "The rules and the numbers that trip them are at the top of browser/qc.py.", qc.CANNOT_SEE, ""]
    sound = looked = 0
    for locus in sorted(loci, key=lambda item: item["name"]):
        if not locus["trait"]: lines += ["%s: no trait is named, so nothing was checked." % locus["name"], ""]; continue
        if locus["trait"].lower() not in traits: lines += ["%s: its trait, %s, is not a column of traits.tsv." % (locus["name"], locus["trait"]), ""]; continue
        result = qcCheck(db, traits[locus["trait"].lower()], locus["chromosome"], locus["peak"], locus["test"])
        if "error" in result: lines += ["%s: %s" % (locus["name"], result["error"]), ""]; continue
        sound += result.get("grade") == "sound"; looked += result.get("grade") != "sound"
        lines += qc.reportText("%s  |  trait: %s  |  test: %s" % (locus["name"], result["trait"], "the gene's own place (cis), one test" if locus["test"] == "cis" else "a scan of the genome"), result) + [""]
    lines.insert(6, "%d loci checked: %d with no warnings, %d with warnings.%s" % (sound + looked, sound, looked, (" Rows of loci.tsv that could not be read: " + "; ".join(problems)) if problems else "")); lines.insert(7, "")
    db.close()
    with open(QC_REPORT, "w", encoding="utf-8") as out: out.write("\n".join(lines) + "\n")
    print("\n".join(lines)); print("Written to %s" % QC_REPORT)


SET_KEYS = {"qtl set": "name", "made by": "made_by", "date": "date", "version": "version", "made with": "made_with", "open first": "open_first"}   # "# Open first: <name of a locus>" (page 0.51): the locus that the page shows when it is opened   # the notes at the top of loci.tsv that say what the set is: "# Made by: ..."
SET_FILES = ("loci.tsv", "traits.tsv", "QC_report.txt")                                 # the set's own files, which the page links to (/set/<name>)


def shortDate(text):
    """A date as the page writes it, day month year with no spaces and two digits for the day: 01Jan2027. Text that is no date comes back as it is."""
    found = re.search(r"(\d{1,2})\s*([A-Za-z]{3})[a-z]*\.?,?\s*(\d{4})", text or "")
    return "%02d%s%s" % (int(found.group(1)), found.group(2).capitalize(), found.group(3)) if found else (text or "").strip()


def setFacts(folder=None):
    """What the set of loci and traits says about itself in the notes at the top of loci.tsv: its name ("# QTL set: <name>"), who made it
    ("# Made by: ..."), when ("# Date: ..."), and if given its version and what made it. Rob Williams, 1 January 2027: "Is the QTL Set file
    linkable and does it have metadata on who made it and when?" A set without a date gets the day its loci.tsv was last saved."""
    folder = folder or SET_FOLDER; table = os.path.join(folder, "loci.tsv")
    facts = {"name": "", "made_by": "", "date": "", "version": "", "made_with": "", "open_first": "", "files": [name for name in SET_FILES if os.path.exists(os.path.join(folder, name))]}
    try:
        with open(table, encoding="utf-8-sig", errors="replace") as lines:
            rows = 0
            for line in lines:
                if not isNote(line): rows += 1; continue
                if rows: continue
                found = re.match(r'^"?#\s*([A-Za-z ]{3,12}):\s*(.+?)"?\s*$', line)
                if found and found.group(1).strip().lower() in SET_KEYS and not facts[SET_KEYS[found.group(1).strip().lower()]]: facts[SET_KEYS[found.group(1).strip().lower()]] = found.group(2).strip()[:200]
        facts["date_from"] = "the set's own note" if facts["date"] else "the day loci.tsv was last saved"
        facts["date"] = shortDate(facts["date"]) if facts["date"] else datetime.datetime.fromtimestamp(os.path.getmtime(table)).strftime("%d%b%Y")
        report, tables = os.path.join(folder, "QC_report.txt"), [os.path.join(folder, name) for name in ("loci.tsv", "traits.tsv") if os.path.exists(os.path.join(folder, name))]
        facts["report_older"] = bool(tables) and (not os.path.exists(report) or os.path.getmtime(report) < max(os.path.getmtime(path) for path in tables))   # page 0.45: the check was written before the tables last changed
        facts["rows"] = max(0, rows - 1)                                               # the lines that are not notes, less the line of column names
    except OSError: pass
    return facts


def setName(): return setFacts()["name"][:120]


def setArchive():
    """The set in use as one ZIP file, for the page's button Export this set: its tables as they are now, and the report of the check."""
    held, inside = io.BytesIO(), re.sub(r"[^A-Za-z0-9._-]+", "_", setName() or "set").strip("_") or "set"
    with zipfile.ZipFile(held, "w", zipfile.ZIP_DEFLATED) as bundle:
        for name in SET_FILES:
            if os.path.exists(os.path.join(SET_FOLDER, name)): bundle.write(os.path.join(SET_FOLDER, name), inside + "/" + name)
    return held.getvalue()


def connectTraits(): return sqlite3.connect(pathlib.Path(os.path.abspath(TRAITS_PATH)).as_uri() + "?mode=ro", uri=True)


def traitsHere(query):
    """The traits that map at a stretch: the records with a LOD of the floor or more at a pattern that overlaps it, each at its best pattern there,
    with its highest LOD anywhere beside it. The scores were made once, for every record at every pattern, by the family's build (a screen that points:
    no kinship); the whole check of a record is made when the reader orders the strains by it."""
    if not TRAITS_PATH: return {"none": True}
    chromosome = chromosomeName(query.get("chr", [""])[0])
    try: start, end = int(float(query.get("from", ["0"])[0])), int(float(query.get("to", ["0"])[0]))
    except ValueError: return {"error": "The stretch could not be read."}
    try: floor = max(0.0, float(query.get("floor", [str(HERE_FLOOR)])[0]))
    except ValueError: floor = HERE_FLOOR
    patterns = {pattern: (first, last) for pattern, first, last in connect().execute("SELECT pattern, first_bp, last_bp FROM pattern WHERE chromosome = ? AND last_bp >= ? AND first_bp <= ?", (chromosome, start, end))}
    beside = False
    if not patterns:                                                                   # LGVB v0.59: a stretch between two patterns has no pattern of its own, and a LOD does not vanish there: the pattern on each side answers
        for wanted, place in (("SELECT pattern, first_bp, last_bp FROM pattern WHERE chromosome = ? AND last_bp < ? ORDER BY last_bp DESC LIMIT 1", start),
                              ("SELECT pattern, first_bp, last_bp FROM pattern WHERE chromosome = ? AND first_bp > ? ORDER BY first_bp LIMIT 1", end)):
            for pattern, first, last in connect().execute(wanted, (chromosome, place)): patterns[pattern] = (first, last)
        beside = bool(patterns)
    db = connectTraits()
    info = dict(db.execute("SELECT key, value FROM build_info"))
    answer = {"floor": floor, "scored": int(info.get("records", 0)), "database": os.path.basename(TRAITS_PATH), "built": info.get("built", ""), "kept_from": float(info.get("keep_lod", 0)), "patterns": len(patterns), "beside": beside, "traits": [], "count": 0, "top_here": 0}
    if not patterns: return answer
    best = {}                                                                          # each trait at its best pattern of the stretch
    names = sorted(patterns)
    for at in range(0, len(names), 900):
        part = names[at:at + 900]
        for row in db.execute("SELECT trait, pattern, lod, strains, strains_1, strains_2, mean_1, mean_2 FROM trait_at_pattern WHERE pattern IN (%s) AND lod >= ?" % ",".join("?" * len(part)), part + [floor]):
            if row[0] not in best or row[2] > best[row[0]][2]: best[row[0]] = row
    ranked = sorted(best.values(), key=lambda row: -row[2])
    answer["count"] = len(ranked)
    kind_of_record = "class" if "class" in {row[1] for row in db.execute("PRAGMA table_info(trait)")} else "''"   # LGVB v0.61: the table's own word for a record that is a cofactor and not a measured trait
    about = {}
    for at in range(0, len(ranked), 900):
        part = [row[0] for row in ranked[at:at + 900]]
        for row in db.execute("SELECT trait, record, description, study, pubmed_id, first_author, year, sound, scale, strains, best_lod, best_chromosome, best_from_bp, best_to_bp, guide_lod_05, %s FROM trait WHERE trait IN (%s)" % (kind_of_record, ",".join("?" * len(part))), part): about[row[0]] = row
    for trait, pattern, lod, used, n_1, n_2, mean_1, mean_2 in ranked:
        _t, record, description, study, pubmed_id, first_author, year, sound, scale, strains, best_lod, best_chromosome, best_from, best_to, guide, record_class = about[trait]
        top_here = best_chromosome == chromosome and best_to >= start - qc.NEAR and best_from <= end + qc.NEAR and lod >= best_lod - qc.ELSEWHERE     # by the check's own rule for "the trait's highest LOD is here"
        answer["top_here"] += int(top_here)
        if len(answer["traits"]) < HERE_MOST:
            answer["traits"].append({"trait": trait, "record": record, "description": description, "study": study, "pubmed_id": pubmed_id, "first_author": first_author, "year": year, "sound": sound, "scale": scale, "strains": strains,
                                     "lod": lod, "from_bp": patterns[pattern][0], "to_bp": patterns[pattern][1], "strains_1": n_1, "strains_2": n_2, "mean_1": mean_1, "mean_2": mean_2,
                                     "best_lod": best_lod, "best_chromosome": best_chromosome, "best_from_bp": best_from, "best_to_bp": best_to, "top_here": top_here, "guide": guide, "class": record_class or ""})
    return answer


def traitValues(query):
    """The strain values of one record of the database of traits at places, for the page to order the strains by."""
    if not TRAITS_PATH: return {"error": "This family has no database of traits."}
    name = query.get("trait", [""])[0]
    db = connectTraits()
    about = db.execute("SELECT record, description, study, first_author, year FROM trait WHERE trait = ?", (name,)).fetchone()
    if not about: return {"error": "No record is named %s." % name[:40]}
    rows = db.execute("SELECT strain, value, se FROM trait_value WHERE trait = ?", (name,)).fetchall()
    return {"trait": name, "record": about[0], "description": about[1], "study": about[2], "first_author": about[3], "year": about[4],
            "values": {strain: value for strain, value, _se in rows}, "se": {strain: se for strain, _value, se in rows if se is not None}}


def status():
    db = connect()
    answer = {key: value for key, value in readFamily().items() if not key.startswith("_") and key not in ("columns", "differs_values", "databases", "database_folders", "traits_at_places")}
    if TRAITS_PATH:
        info = dict(connectTraits().execute("SELECT key, value FROM build_info"))
        answer["traits_at_places"] = {"database": os.path.basename(TRAITS_PATH), "records": int(info.get("records", 0)), "built": info.get("built", ""), "floor": HERE_FLOOR}
    answer["page_version"] = PAGE_VERSION
    answer["cpg_sites"] = sum(len(rows) for rows in cpgSites().values())                # LGVB v0.61: how many CpG sites the family lists (cpg_sites.tsv)
    answer["cis_genes"] = len(cisEffects())                                            # page 0.57: how many genes of the family have a peak cis score (cis_eqtl.tsv)
    answer["can_import"] = canImport()                                                 # page 0.43: whether the box Add loci can read a record from GeneNetwork, and whether the set's tables can be written
    answer["set_writable"] = os.path.exists(LOCI_FILE) and os.access(LOCI_FILE, os.W_OK) and os.access(SET_FOLDER, os.W_OK)
    answer["haplotypes"] = [{"letter": founder["letter"], "parent": founder["name"], "color": founder["color"]} for founder in answer["founders"]] + [
        {"letter": other["letter"], "parent": other["meaning"], "color": other["color"]} for other in answer.get("other_haplotypes", [])]   # every letter a strain's row can show, with its color: the founders' first
    answer["database"] = os.path.basename(PATH)
    answer["has_hotspots"] = has(db, "hotspot")
    answer["source"] = dict(db.execute("SELECT item, value FROM source"))
    answer["chromosomes"] = [list(row) for row in db.execute("SELECT name, length, calls_from, inheritance FROM chromosome WHERE name IN (SELECT DISTINCT chromosome FROM haplotype_segment)")]   # name, length, where its calls come from, how it is inherited
    answer["chromosomes"].sort(key=lambda row: (not row[0].isdigit(), int(row[0]) if row[0].isdigit() else ["X", "Y", "M"].index(row[0]) if row[0] in ("X", "Y", "M") else 9, row[0]))   # 1 to 20, X, Y, Mt
    answer["strains"] = [list(row) for row in db.execute("SELECT name, kind FROM strain WHERE kind <> 'parent'")]
    answer["strains"].sort(key=lambda row: naturalKey(row[0]))
    answer["loci"], answer["loci_problems"] = readLoci(db)
    answer["loci_file"] = os.path.basename(LOCI_FILE) if os.path.exists(LOCI_FILE) else ""
    answer["qtl_set"] = setName(); answer["qtl_set_facts"] = setFacts()
    answer["sets"] = [dict(setFacts(folder), index=index, current=folder == SET_FOLDER) for index, folder in enumerate(SET_FOLDERS)]   # every set of the family that this program can show
    answer["traits"], answer["traits_problems"] = readTraits(db)
    answer["traits_file"] = os.path.basename(TRAITS_FILE) if os.path.exists(TRAITS_FILE) else ""
    known = {trait["name"].lower() for trait in answer["traits"]}
    answer["loci_problems"] += ["%s: its trait, %s, is not a column of traits.tsv" % (locus["name"], locus["trait"]) for locus in answer["loci"] if locus["trait"] and locus["trait"].lower() not in known]
    answer["census"] = census(db)
    answer["counts"] = {table: db.execute("SELECT COUNT(*) FROM %s" % table).fetchone()[0] if has(db, table) else 0 for table in ("pattern", "haplotype_segment", "structural_variant", "gene", "large_prior")}
    answer["counts"]["variant"] = db.execute("SELECT SUM(variants) FROM variant_count").fetchone()[0]          # every row: the parents' calls, then the priors that are rows of their own
    answer["counts"]["snp"] = answer["census"]["kinds"]["SNP"][0]                                                  # SNPs among the parents' calls
    answer["readme"] = os.path.basename(readmePath() or "")
    answer["limits"] = {"largest_region": LARGEST_REGION, "every_variant_up_to": EVERY_VARIANT_UP_TO, "most_rows": MOST_ROWS}
    db.close()
    return answer


def lociIn(query):
    """The loci that share some of a stretch given in Mb, in order along the chromosome."""
    chromosome = chromosomeName(query.get("chr", [""])[0])
    try: low, high = float(query.get("from", ["0"])[0]) * 1e6, float(query.get("to", ["1e9"])[0]) * 1e6
    except ValueError: return {"error": "from and to must be numbers, in Mb."}
    if not (math.isfinite(low) and math.isfinite(high)): return {"error": "from and to must be numbers, in Mb."}
    db = connect()
    loci = [locus for locus in readLoci(db)[0] if locus["chromosome"] == chromosome and locus["start"] < high and locus["end"] > low]
    db.close()
    return {"chromosome": chromosome, "from_mb": low / 1e6, "to_mb": high / 1e6, "loci": sorted(loci, key=lambda locus: locus["start"])}


def search(query):
    text = query.get("q", [""])[0].strip()
    if not text: return {"genes": [], "loci": []}
    db = connect()
    genes = [dict(zip(("symbol", "chromosome", "start", "end", "strand"), row)) for row in
             db.execute("SELECT symbol, chromosome, start, end, strand FROM gene WHERE symbol LIKE ? ESCAPE '\\' ORDER BY (symbol = ?) DESC, LENGTH(symbol), symbol LIMIT 20", (text.replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_") + "%", text))]
    loci = [locus for locus in readLoci(db)[0] if text.lower() in locus["name"].lower()]
    variants = variantById(db, text.lower()) if query.get("ids", [""])[0] and re.match(r"^[A-Za-z]{2}[0-9]{4,}$", text) else []   # LGVB v0.60: an ID, when the reader has pressed Search (not while typing: the rs numbers have no index)
    db.close()
    return {"genes": genes, "loci": loci, "variants": variants}


def columnsOf(db, table): return {row[1] for row in db.execute('PRAGMA table_info("%s")' % table)} if has(db, table) else set()


def withOwnId(db, table, names):
    """The columns asked of a table, with own_id after them where this family's database has that column (LGVB v0.60): an ID that the makers of the
    database gave a row that has no public ID."""
    return names + (["own_id"] if "own_id" in columnsOf(db, table) else [])


def variantById(db, wanted):
    """Where a variant with this ID lies: an ID of the database's own (column own_id of variant, depth_deletion or depth_gain), or an rs number."""
    found, held = [], columnsOf(db, "variant")
    if "own_id" in held:
        found = [{"id": wanted, "chromosome": row[0], "start": row[1], "end": row[1], "kind": row[2]} for row in db.execute("SELECT chromosome, position, kind FROM variant WHERE own_id = ? LIMIT 1", (wanted,))]
    for table, kind in (("depth_deletion", "DEL"), ("depth_gain", "DUP")):
        if not found and "own_id" in columnsOf(db, table):
            found = [{"id": wanted, "chromosome": row[0], "start": row[1], "end": row[2], "kind": kind} for row in db.execute('SELECT chromosome, start, end FROM "%s" WHERE own_id = ? LIMIT 1' % table, (wanted,))]
    if not found and "rsid" in held and wanted.startswith("rs"):                          # a cell may hold two rs numbers with a comma between them
        found = [{"id": wanted, "chromosome": row[0], "start": row[1], "end": row[1], "kind": row[2]} for row in db.execute("SELECT chromosome, position, kind FROM variant WHERE rsid = ? OR rsid LIKE ? OR rsid LIKE ? LIMIT 1", (wanted, wanted + ",%", "%," + wanted))]
    return found


def region(query, every=False):
    chromosome = chromosomeName(query.get("chr", [""])[0])
    try: start, end = int(float(query.get("from", ["0"])[0])), int(float(query.get("to", ["0"])[0]))
    except (ValueError, OverflowError): return {"error": "The positions must be numbers."}
    db = connect()
    length = db.execute("SELECT length, calls_from, inheritance FROM chromosome WHERE name = ?", (chromosome,)).fetchone()
    if not length: db.close(); return {"error": "There is no chromosome %s in this database." % chromosome}
    start, end = max(1, start), min(end, length[0])
    if end <= start: db.close(); return {"error": "The stretch is empty."}
    if end - start > LARGEST_REGION: db.close(); return {"error": "The stretch is longer than %d Mb. Please ask for less." % (LARGEST_REGION // 1_000_000)}
    answer = {"chromosome": chromosome, "from": start, "to": end, "length": length[0], "calls_from": length[1], "inheritance": length[2]}
    answer["genes"] = [list(row) for row in db.execute("SELECT symbol, start, end, strand, coding FROM gene WHERE chromosome = ? AND end >= ? AND start <= ? ORDER BY start", (chromosome, start, end))]
    known = geneNames()                                                                # page 0.50: the full name and other names of each gene of the stretch, where the family has gene_names.tsv
    answer["gene_names"] = {gene[0]: known[gene[0]] for gene in answer["genes"] if gene[0] in known}
    answer["cpg_sites"], answer["cpg_columns"] = [row for row in cpgSites().get(chromosome, []) if start <= row[1] <= end], list(CPG_FIELDS)   # LGVB v0.61: the CpG sites of the stretch
    tested = cisEffects()                                                               # page 0.57: the peak cis score of each gene of the stretch, where the family has cis_eqtl.tsv
    answer["gene_cis"] = {gene[0]: tested[gene[0]] for gene in answer["genes"] if gene[0] in tested}
    if has(db, "hotspot"):                                                             # page 0.21, optional table: the places where meiotic breaks are made (start, end, strength, share of hotspots that are weaker)
        answer["hotspots"] = [list(row) for row in db.execute("SELECT start_bp, end_bp, strength, stronger_than FROM hotspot WHERE chromosome = ? AND end_bp >= ? AND start_bp <= ? ORDER BY start_bp", (chromosome, start, end))]
    if len(answer["genes"]) <= MOST_GENES_COUNTED:                                     # page 0.19: each gene with the number of differences between the founders inside it (priors that the strains do not confirm are not counted), for the color of its bar
        for gene in answer["genes"]:
            key = (chromosome, gene[1], gene[2])
            if key not in GENE_COUNTS: GENE_COUNTS[key] = tuple(count or 0 for count in db.execute("SELECT COUNT(*), SUM(tier = 1) FROM variant WHERE chromosome = ? AND position BETWEEN ? AND ? AND basis <> ?", (chromosome, gene[1], gene[2], BASIS_PRIOR)).fetchone())
            gene.extend(GENE_COUNTS[key])                                                # all the differences inside the gene, then the sure ones (page 0.50: a gene with none is listed and says so)
    answer["segments"] = [list(row) for row in db.execute("SELECT strain, haplotype, start_bp, end_bp, previous_end_bp, next_start_bp, calls FROM haplotype_segment WHERE chromosome = ? AND end_bp >= ? AND start_bp <= ? ORDER BY strain, start_bp", (chromosome, start, end))]   # calls is 0 where the letter rests on the direction of the cross
    answer["patterns"] = [list(row) for row in db.execute("SELECT pattern, marker_bp, first_bp, last_bp, weight_anchors FROM pattern WHERE chromosome = ? AND last_bp >= ? AND first_bp <= ? ORDER BY first_bp", (chromosome, start, end))]
    # the strains whose letter in a pattern does not rest on their own calls: pattern, strain, what it rests on (none on Chr 1 to 20, X and Y)
    answer["basis"] = [list(row) for row in db.execute("SELECT c.pattern, c.strain, c.basis FROM pattern p JOIN pattern_call c ON c.pattern = p.pattern WHERE p.chromosome = ? AND p.last_bp >= ? AND p.first_bp <= ? AND c.basis <> 'calls' ORDER BY c.pattern, c.rowid", (chromosome, start, end))]
    # a large variant is listed from each of its ends, sometimes with start after end, and a joint to another chromosome (TRA) has no end here
    answer["structural_variants"] = [list(row) for row in db.execute("SELECT %s FROM structural_variant WHERE chromosome = ? AND MIN(start, CASE WHEN type = 'TRA' OR end IS NULL THEN start ELSE end END) <= ? "
                                                                     "AND MAX(start, CASE WHEN type = 'TRA' OR end IS NULL THEN start ELSE end END) >= ? ORDER BY start" % asked("structural_variant", LARGE_COLUMNS), (chromosome, end, start))] if has(db, "structural_variant") else []
    answer["large_columns"] = LARGE_COLUMNS
    # the stretches that the strains with one haplotype lack (read depth, step 14), and each strain's own depth across each: for the tracks too, so before the early return
    answer["depth_deletions"] = [list(row) for row in db.execute("SELECT %s FROM depth_deletion WHERE chromosome = ? AND start <= ? AND end >= ? ORDER BY start" % asked("depth_deletion", withOwnId(db, "depth_deletion", DEPTH_COLUMNS)), (chromosome, end, start))] if has(db, "depth_deletion") else []
    answer["depth_columns"], answer["depth_strains"] = withOwnId(db, "depth_deletion", DEPTH_COLUMNS), {}
    for row in answer["depth_deletions"]:
        answer["depth_strains"][row[0]] = {strain: [letter, depth] for strain, letter, depth in db.execute("SELECT strain, haplotype, depth FROM depth_deletion_strain WHERE temporary_id = ?", (row[0],))}
    # page 0.58: the stretches of which the strains with one haplotype carry more copies (read depth), and each strain's own depth across each
    answer["depth_gains"] = [list(row) for row in db.execute("SELECT %s FROM depth_gain WHERE chromosome = ? AND start <= ? AND end >= ? ORDER BY start" % asked("depth_gain", withOwnId(db, "depth_gain", GAIN_COLUMNS)), (chromosome, end, start))] if has(db, "depth_gain") else []
    answer["gain_columns"], answer["gain_strains"] = withOwnId(db, "depth_gain", GAIN_COLUMNS), {}
    for row in answer["depth_gains"]:
        answer["gain_strains"][row[0]] = {strain: [letter, depth] for strain, letter, depth in db.execute("SELECT strain, haplotype, depth FROM depth_gain_strain WHERE temporary_id = ?", (row[0],))}
    if query.get("variants", ["1"])[0] == "0":                                         # the stretch for the tracks alone: the shoulders of a locus
        answer.update({"structural_variants": [], "variants": [], "variant_columns": VARIANT_COLUMNS, "narrowed": False, "variants_in_stretch": 0, "without_variants": True, "large_priors": [], "large_prior_columns": LARGE_PRIOR_COLUMNS})
        db.close()
        return answer
    # LGVB v0.64 (Rob Williams, 2 January 2027: "How do I see ALL variants. I thought I was seeing all variants."): a long stretch still comes with the rated variants
    # first, so that it opens fast, but the page can now ask for every variant of it with all=1 (the reader chose Every variant); the list stops at MOST_ROWS
    narrowed = end - start > EVERY_VARIANT_UP_TO and not every and query.get("all", ["0"])[0] != "1"                         # a locus packet takes every variant, whatever the length
    where = "chromosome = ? AND position BETWEEN ? AND ?" + (" AND impact IN ('HIGH', 'MODERATE', 'LOW')" if narrowed else "")
    most = PACKET_MOST_ROWS if every else MOST_ROWS
    by_basis = dict(db.execute("SELECT basis, COUNT(*) FROM variant WHERE chromosome = ? AND position BETWEEN ? AND ? GROUP BY basis", (chromosome, start, end)))
    answer["variants_in_stretch"] = by_basis.get(BASIS_CALLS, 0)                       # the known differences: the rows that rest on the parents' own calls
    # the large priors that share some of the stretch (an insertion has its end at its start)
    answer["large_priors"] = [list(row) for row in db.execute("SELECT %s FROM large_prior WHERE chromosome = ? AND start <= ? AND MAX(start, end) >= ? ORDER BY start" % asked("large_prior", LARGE_PRIOR_COLUMNS), (chromosome, end, start))] if has(db, "large_prior") else []
    answer["large_prior_columns"] = LARGE_PRIOR_COLUMNS
    confirms = LARGE_PRIOR_COLUMNS.index("verdict")
    answer["priors_in_stretch"] = {"confirmed": by_basis.get(BASIS_CONFIRMED, 0), "only": by_basis.get(BASIS_PRIOR, 0), "large": len(answer["large_priors"]), "large_confirmed": sum(1 for row in answer["large_priors"] if row[confirms] == DEPTH_CONFIRMS)}
    variant_columns = VARIANT_COLUMNS + [name for name in ("rsid", "own_id") if name in {row[1] for row in db.execute("PRAGMA table_info(variant)")}]   # page 0.48: the rs ID, where this family's database has the column
    answer["variants"] = [list(row) for row in db.execute("SELECT %s FROM variant WHERE %s ORDER BY position LIMIT %d" % (asked("variant", variant_columns), where, most), (chromosome, start, end))]
    answer["variant_columns"], answer["narrowed"] = variant_columns, narrowed
    db.close()
    return answer


PACKET_FORMAT, PACKET_VERSION = "LGVB locus packet", "1.5"
PACKET_MARGIN, PACKET_MOST_MARGIN, PACKET_MOST_ROWS = 500_000, 5_000_000, 400_000           # the margin on each side of the locus, the most that may be asked for, and the most variants


def locusPacket(query):
    """Everything this browser holds about one locus, in one answer: the packet that a tool takes to go on from the locus to the gene.
    Rob Williams, 1 January 2027: "When we export a locus we will be exporting it to a tool like the LGD for dissection. I wonder if we want
    to make that connect explicit and if so, what does LGD need from LGVB?" What the Locus-Gene Dissector needs of this browser: where the
    locus is and who says so; the trait, with its values, the parents and the whole check; the scan across the stretch (the LOD at every
    strain distribution pattern, every strain's haplotype there, the crossovers); the genes and every variant; the other traits that map
    there. All of it with a margin on each side, marked as margin, because a cause can lie beyond the limits of a locus. The packet also
    says what it does NOT hold, so that nothing looks finished that is not. /api/locus_packet?locus=<name>[&margin=<bp>]"""
    name = query.get("locus", [""])[0]
    try: margin = min(PACKET_MOST_MARGIN, max(0, int(float(query.get("margin", [str(PACKET_MARGIN)])[0]))))
    except ValueError: margin = PACKET_MARGIN
    db = connect()
    try:
        loci = [locus for locus in readLoci(db)[0] if locus["name"] == name]
        if not loci: return {"error": "There is no locus named %s." % name}
        locus = loci[0]; chromosome = locus["chromosome"]
        traits = [trait for trait in readTraits(db)[0] if trait["name"].lower() == locus["trait"].lower()] if locus["trait"] else []
        trait = traits[0] if traits else None
        length = db.execute("SELECT length FROM chromosome WHERE name = ?", (chromosome,)).fetchone()[0]
        start, end = max(1, locus["start"] - margin), min(length, locus["end"] + margin)
        zone = lambda first, last: "locus" if last >= locus["start"] and first <= locus["end"] else "proximal margin" if last < locus["start"] else "distal margin"
        letters = {}                                                                   # every strain's haplotype at each pattern of the stretch
        for pattern, strain, letter in db.execute("SELECT c.pattern, c.strain, c.haplotype FROM pattern p JOIN pattern_call c ON c.pattern = p.pattern WHERE p.chromosome = ? AND p.last_bp >= ? AND p.first_bp <= ?", (chromosome, start, end)):
            letters.setdefault(pattern, {})[strain] = letter
        scan = []
        for pattern, first_bp, last_bp in db.execute("SELECT pattern, first_bp, last_bp FROM pattern WHERE chromosome = ? AND last_bp >= ? AND first_bp <= ? ORDER BY first_bp", (chromosome, start, end)):
            row = {"pattern": pattern, "first_bp": first_bp, "last_bp": last_bp, "zone": zone(first_bp, last_bp), "haplotypes": letters.get(pattern, {})}
            if trait:
                groups = [[trait["values"][strain] for strain, letter in row["haplotypes"].items() if SIDES.get(letter) == side and strain in trait["values"]] for side in (FIRST, SECOND)]
                score = qc.lodOf(groups[0], groups[1])
                row["trait_at_pattern"] = None if not score else {"strains": score["n"], "strains_first": score["n_first"], "strains_second": score["n_second"], "mean_first": score["mean_first"], "mean_second": score["mean_second"],
                                                                  "share_of_variance": round(score["r2"], 6), "perfect_fit": bool(score["perfect"]), "lod": None if score["perfect"] else round(score["lod"], 4)}
            scan.append(row)
        source, build = dict(db.execute("SELECT item, value FROM source")), [list(row) for row in db.execute("SELECT step, ran_at, what, rows FROM build_info")] if has(db, "build_info") else []
    finally: db.close()
    stretch = region({"chr": [chromosome], "from": [str(start)], "to": [str(end)]}, every=True)
    if "error" in stretch: return stretch
    family = readFamily()
    packet = {
        "format": PACKET_FORMAT, "format_version": PACKET_VERSION,
        "what_this_is": "Everything the Locus & Genome Variant Browser holds about one locus, for a tool that goes on from the locus to the gene, such as the Locus-Gene Dissector. Positions are base pairs on the assembly named under family. Each item says whether it lies in the locus or in a margin.",
        "made": datetime.datetime.now().strftime("%d%b%Y %H:%M"), "page_version": PAGE_VERSION, "database": os.path.basename(PATH), "database_source": source, "database_build": build,
        "family": {key: family.get(key) for key in ("family", "species", "species_latin", "assembly", "assembly_long", "founders", "other_haplotypes", "sides", "reference")},
        "set": setFacts(),
        "locus": dict({key: value for key, value in locus.items() if key != "shoulders"}, length_bp=locus["end"] - locus["start"]),
        "stretch": {"chromosome": chromosome, "from": start, "to": end, "margin_bp": margin, "why_a_margin": "A variant outside the limits of a locus can act on a gene inside them, and each limit rests on few strains. Below about 500 kb, position does not exclude a candidate."},
        "trait": trait,
        "check_of_the_trait": qcOfLocus({"locus": [name]}) if trait else None,
        "scan": {"what": "One row a strain distribution pattern of the stretch, in order: every strain's haplotype letter there, and the trait's LOD (strain means, the first founder's strains against the second's, no correction for kinship).", "first": FIRST, "second": SECOND, "patterns": scan},
        "haplotype_segments": {"columns": ["strain", "haplotype", "start_bp", "end_bp", "previous_end_bp", "next_start_bp", "calls"], "what": "A crossover of a strain lies between end_bp of one of its segments and next_start_bp.", "rows": stretch["segments"]},
        "gene_names": stretch.get("gene_names", {}), "gene_cis": stretch.get("gene_cis", {}), "gene_sure_differences": {gene[0]: gene[6] for gene in stretch["genes"] if len(gene) > 6},   # packet 1.1: what each gene is called, and the sure differences inside it
        "genes": {"columns": ["symbol", "start", "end", "strand", "coding", "differences_inside", "zone"], "rows": [gene[:6] + [zone(gene[1], gene[2])] if len(gene) >= 6 else gene[:5] + [None, zone(gene[1], gene[2])] for gene in stretch["genes"]]},
        "variants": {"columns": stretch["variant_columns"] + ["zone"], "complete": len(stretch["variants"]) < PACKET_MOST_ROWS, "rows": [row + [zone(row[1], row[1])] for row in stretch["variants"]]},
        "large_variants": {"columns": stretch["large_columns"], "rows": stretch["structural_variants"]} if stretch["structural_variants"] else None,
        "large_priors": {"columns": stretch["large_prior_columns"], "rows": stretch["large_priors"]} if stretch.get("large_priors") else None,
        "stretches_lacked_by_one_haplotype": {"columns": stretch["depth_columns"], "rows": stretch["depth_deletions"], "strains": stretch["depth_strains"]} if stretch["depth_deletions"] else None,
        "stretches_with_more_copies_on_one_haplotype": {"columns": stretch["gain_columns"], "rows": stretch["depth_gains"], "strains": stretch["gain_strains"]} if stretch.get("depth_gains") else None,   # packet 1.3
        "hotspots": {"columns": ["start_bp", "end_bp", "strength", "stronger_than"], "rows": stretch["hotspots"]} if stretch.get("hotspots") else None,
        "cpg_sites": {"columns": stretch["cpg_columns"], "rows": stretch["cpg_sites"]} if stretch.get("cpg_sites") else None,   # packet 1.5
        "other_traits_at_the_stretch": traitsHere({"chr": [chromosome], "from": [str(start)], "to": [str(end)], "floor": ["2"]}) if TRAITS_PATH else None,
        "not_in_this_packet": ["the expression of each gene: tissue, age, cell type, and local effects on expression (cis-eQTL)", "regulatory DNA: open chromatin, enhancer marks, contact domains",
                               "what the same place does in people: GWAS, eQTL, Mendelian disorders at the orthologs", "engineered alleles and the literature on each gene",
                               "a mapping with a mixed model: every LOD here is a quick one from strain means"],
        "what_to_send_back": "A table with one row a gene (symbol, rank, score, and the evidence in a sentence), and notes keyed to a variant's id or place. The browser can then show them at the locus.",
    }
    return packet


# ---- A trait from GeneNetwork, mapped and added to the set (page 0.43) -------------------------------------------------------------------
# Rob Williams, 1 January 2027, on the box Add loci: "Should we, can we import from GN? What would require using the API perhaps."
# A published record needs no API and no login: its public page holds the values by strain. The program reads that one page, maps the
# trait on the strain distribution patterns with the check's own LOD, and offers the loci it finds. Only when the user presses
# "Add to this set" does the program write: one line in loci.tsv and the trait's columns in traits.tsv, after a copy of each table as
# it was has been put in the set's folder history/. A record that needs a login gives no values here: that takes GeneNetwork's API
# with the user's own token, which this program does not hold.
GN_LINK = str(FAMILY.get("trait_link", ""))                                             # the address of a trait's public page, with {record} where the record's number goes
GN_HOST = "https://genenetwork.org/"                                                    # the one place this program ever reads from
GN_NAME = re.compile(r"[A-Za-z0-9._-]{1,60}\Z")                                        # \Z, not $: $ also matches before a last line feed (code review, 2 January 2027)
GN_CLIENT = "LGVB (Locus and Genome Variant Browser; a local program that reads one trait page)"
GN_MOST = 20_000_000                                                                    # bytes of a page that are read
GN_KEPT = {}                                                                            # the records read in this run, by number: what "Add to this set" adds
IMPORT_DROP, IMPORT_PEAKS, IMPORT_LEAST = 1.5, 3, 3.0                                   # a locus ends where the LOD has fallen this far; at most this many loci are offered; beside the highest, only those with this LOD or more
IMPORT_GROUP = "Added from GeneNetwork"


def canImport(): return GN_LINK.startswith(GN_HOST) and "{record}" in GN_LINK


def tidy(text): return re.sub(r"\s+", " ", str(text)).strip()


def gnRecord(db, typed):
    """One record of the family's phenotypes in GeneNetwork, read from its public page: the values of the family's strains, their
    standard errors and numbers of cases where the page has them, the parents and F1 hybrids beside, and what the record says it is.
    Raises ValueError, with words for the user, when the record cannot be read."""
    if not canImport(): raise ValueError("This family's settings name no GeneNetwork page for a trait (trait_link in family.json), so nothing can be read from GeneNetwork.")
    found = re.search(r"trait_id=([^&\s]+)", typed)
    record = urllib.parse.unquote(found.group(1)) if found else re.sub(r"^[A-Za-z]+_", "", typed.strip())   # 18435, BXD_18435, or the address of the record's page
    if not GN_NAME.match(record): raise ValueError("Give the number of a record, for example 18435.")
    address = GN_LINK.replace("{record}", urllib.parse.quote(record))
    try:
        reply = urllib.request.urlopen(urllib.request.Request(address, headers={"User-Agent": GN_CLIENT}), timeout=40)
        if not reply.geturl().startswith(GN_HOST): raise ValueError("GeneNetwork sent the request for record %s on to another address, which this program does not read." % record)
        text = reply.read(GN_MOST).decode("utf-8", errors="replace")
    except ValueError: raise
    except urllib.error.HTTPError as problem:                                           # GeneNetwork answered, and has no page for this record
        raise ValueError("GeneNetwork has no public page for record %s (it answered with error %d). Check the record's number." % (record, problem.code))
    except Exception as problem:
        raise ValueError("GeneNetwork could not be reached for record %s (%s). Check the network." % (record, type(problem).__name__))
    try:
        data = json.JSONDecoder().raw_decode(text[text.index("js_data = ") + len("js_data = "):])[0]
        samples = [sample for group in data["sample_lists"] for sample in group if isinstance(sample, dict)]
    except (ValueError, KeyError, TypeError): samples = []
    def number(cell):                                                                   # GeneNetwork gives some standard errors and numbers of cases as text
        try: value = float(cell)
        except (TypeError, ValueError): return None
        return value if math.isfinite(value) else None
    strains = {strainKey(row[0]): row[0] for row in db.execute("SELECT name FROM strain WHERE kind <> 'parent'")}
    beside = {name.lower(): name for name in [row[0] for row in db.execute("SELECT name FROM strain WHERE kind = 'parent'")] + list(FAMILY.get("not_strains", []))}
    trait = {"values": {}, "se": {}, "n": {}, "others": {}, "others_se": {}, "others_n": {}}
    left_out = []
    for sample in samples:
        name, value = str(sample.get("name", "")).strip(), number(sample.get("value"))
        if value is None: continue
        if name.lower() in beside: own, prefix = beside[name.lower()], "others_"       # a parent or an F1: kept beside the trait, used in no test
        elif strainKey(name) in strains: own, prefix = strains[strainKey(name)], ""
        else: left_out.append(name); continue
        trait["others" if prefix else "values"][own] = value
        for field, key in (("se", "variance"), ("n", "num_cases")):                     # GeneNetwork's field "variance" holds the standard error of a strain's mean
            if number(sample.get(key)) is not None: trait[prefix + field][own] = number(sample.get(key))
    if not trait["values"]:
        raise ValueError("GeneNetwork's page for record %s gave no values for the strains of this family. A record that needs a login cannot be read this way. "
                         "For such a record, paste its values under \"Order strains by\", or add the trait to traits.tsv by hand." % record)
    plain = re.sub(r"\s+", " ", unescape(re.sub(r"<[^>]+>", " ", re.sub(r"(?s)<script.*?</script>|<style.*?</style>", " ", text))))
    phenotype, pubmed = re.search(r" Phenotype (.+?) Authors ", plain), re.search(r"list_uids=(\d+)", text)
    what = tidy(phenotype.group(1))[:600] if phenotype else ""
    units = re.search(r"\[([^\[\]]{1,40})\]\s*$", what)
    data_set = re.search(r"dataset=([A-Za-z0-9_.-]+)", GN_LINK)
    data_set = data_set.group(1) if data_set else ""
    prefix = data_set[:-len("Publish")] if data_set.endswith("Publish") else data_set
    trait.update(record=record, name=(prefix + "_" if prefix else "") + record, what=what, units=units.group(1).strip() if units else "", page=address, left_out=left_out,
                 source="GeneNetwork, %s, record %s" % (data_set or "a record", record) + ("; PMID %s" % pubmed.group(1) if pubmed else ""))
    return trait


def gnPeaks(db, trait):
    """The loci of a trait: on each chromosome the pattern with the highest LOD (the check's own LOD, from strain means), with the
    stretch round it in which the LOD stays within IMPORT_DROP of that height. Returned: the highest locus of the genome, and up to
    IMPORT_PEAKS in all of those with a LOD of IMPORT_LEAST or more. One locus a chromosome."""
    patterns, value_of = qcPatterns(db), trait["values"]
    scores = [qc.lodOf([value_of[name] for name in pattern["first"] if name in value_of], [value_of[name] for name in pattern["second"] if name in value_of]) for pattern in patterns]
    along = {}
    for index, pattern in enumerate(patterns): along.setdefault(pattern["chromosome"], []).append(index)
    peaks = []
    for chromosome, members in along.items():
        members.sort(key=lambda index: patterns[index]["first_bp"])
        scored = [place for place, index in enumerate(members) if scores[index]]
        if not scored: continue
        top = max(scored, key=lambda place: scores[members[place]]["lod"])
        floor, low, high = scores[members[top]]["lod"] - IMPORT_DROP, top, top
        within = lambda place: scores[members[place]] is None or scores[members[place]]["lod"] >= floor   # a pattern that cannot be scored does not end a locus
        while low > 0 and within(low - 1): low -= 1
        while high < len(members) - 1 and within(high + 1): high += 1
        while scores[members[low]] is None: low += 1
        while scores[members[high]] is None: high -= 1
        best, score = patterns[members[top]], scores[members[top]]
        start, end, peak = max(1, patterns[members[low]]["first_bp"]), patterns[members[high]]["last_bp"], (best["first_bp"] + best["last_bp"]) // 2
        cut = end - start > LARGEST_REGION                                               # longer than the page can show: the part round the peak is kept
        if cut: start, end = max(start, peak - LARGEST_REGION // 2 + 1), min(end, peak + LARGEST_REGION // 2 - 1)
        if end <= start: continue
        peaks.append({"chromosome": chromosome, "start": start, "end": end, "peak": min(max(peak, start), end), "lod": score["lod"], "perfect": score["perfect"], "cut": cut,
                      "strains": score["n"], "n_first": score["n_first"], "n_second": score["n_second"], "mean_first": score["mean_first"], "mean_second": score["mean_second"]})
    peaks.sort(key=lambda peak: -peak["lod"])
    return [peak for place, peak in enumerate(peaks[:IMPORT_PEAKS]) if place == 0 or peak["lod"] >= IMPORT_LEAST]


def gnImport(query):
    """A record of GeneNetwork read and mapped, for the box Add loci: what the trait is, the loci found, and the check of the trait
    at the highest of them. Nothing is written."""
    db = connect()
    try:
        trait = gnRecord(db, query.get("record", [""])[0])
        if len(trait["values"]) < 2 * qc.MIN_GROUP + 1: raise ValueError("Only %d strains of this family have a value in record %s. This is too few to map." % (len(trait["values"]), trait["record"]))
        peaks = gnPeaks(db, trait)
        if not peaks: raise ValueError("No pattern has %d strains with a value on each side, so record %s cannot be mapped." % (qc.MIN_GROUP, trait["record"]))
        check = qcCheck(db, trait, peaks[0]["chromosome"], peaks[0]["peak"], "genome")
        if len(GN_KEPT) >= 20: GN_KEPT.clear()
        GN_KEPT[trait["record"]] = trait
        in_set = any(known["name"].lower() == trait["name"].lower() for known in readTraits(db)[0])
        return {"record": trait["record"], "name": trait["name"], "what": trait["what"], "units": trait["units"], "source": trait["source"], "page": trait["page"],
                "strains": len(trait["values"]), "with_se": len(trait["se"]), "with_n": len(trait["n"]), "others": trait["others"], "left_out": len(trait["left_out"]),
                "peaks": peaks, "check": {"grade": check.get("grade"), "flags": check.get("flags", []), "thresholds": check.get("thresholds")},
                "in_set": in_set, "set": setName(), "drop": IMPORT_DROP}
    except ValueError as problem: return {"error": str(problem)}
    finally: db.close()


def tableLines(path, first_lines):
    """A set's table as lines, with whether the file begins with a byte-order mark and which line ending it uses. A table that is not
    there yet begins with first_lines."""
    if not os.path.exists(path): return list(first_lines), False, "\n"
    with open(path, "rb") as table: raw = table.read()
    try: text = raw.decode("utf-8-sig")
    except UnicodeDecodeError: raise ValueError("%s is not saved as UTF-8, so the program will not write into it. Save it as tab-delimited text in UTF-8." % os.path.basename(path))
    return linesOf(text), raw.startswith(b"\xef\xbb\xbf"), "\r\n" if "\r\n" in text else "\n"


def writeTable(path, lines, mark, ending):
    """Writes a set's table whole, beside the old one, and then puts it in the old one's place."""
    with open(path + ".writing", "w", encoding="utf-8-sig" if mark else "utf-8", newline="") as out: out.write(ending.join(lines) + ending)
    os.replace(path + ".writing", path)


def withTrait(lines, trait):
    """The lines of traits.tsv with the trait's columns added at the right: its values, and its standard errors and numbers of cases
    where the record has them. None if a column of that name is there already."""
    start = next((place for place, line in enumerate(lines) if not isNote(line)), None)
    if start is None: lines.append("strain"); start = len(lines) - 1
    width = len(lines[start].rstrip("\r\n").split("\t"))
    if trait["name"].lower() in [cell.lower() for cell in cellsOf(lines[start])[1:]]: return None
    fields = ["values"] + [field for field in ("se", "n") if trait[field]]
    text = lambda value: "" if value is None else format(value, ".10g")
    family = {strainKey(name): name for name in trait["values"]}
    others = {name.lower(): name for name in trait["others"]}
    def added(line, cells):                                                             # the line as it is, made as wide as the first row, with the new cells after it
        old = line.rstrip("\r\n").split("\t")
        return "\t".join(old[:width] + [""] * (width - len(old)) + cells + old[width:])
    out, seen, said = lines[:start], set(), set()
    out.append(added(lines[start], [trait["name"]] + [trait["name"] + (" [SE]" if field == "se" else " [N]") for field in fields[1:]]))
    facts = {"what": trait["what"], "source": trait["source"], "units": trait["units"]}
    for line in lines[start + 1:]:
        if isNote(line): out.append(line); continue
        first = cellsOf(line)[0]
        if first.lower() in facts: said.add(first.lower()); out.append(added(line, [tidy(facts[first.lower()])] + [""] * (len(fields) - 1)))
        elif first.lower() in others:
            name = others[first.lower()]; seen.add(name)
            out.append(added(line, [text(trait["others"].get(name))] + [text(trait["others_" + field].get(name)) for field in fields[1:]]))
        elif strainKey(first) in family:
            name = family[strainKey(first)]; seen.add(name)
            out.append(added(line, [text(trait["values"].get(name))] + [text(trait[field].get(name)) for field in fields[1:]]))
        else: out.append(added(line, [""] * len(fields)))
    missing = [label for label in ("what", "source", "units") if label not in said and facts[label]]   # a table without these rows gets them, under the first row
    head = len(lines[:start]) + 1
    out[head:head] = ["\t".join([label] + [""] * (width - 1) + [tidy(facts[label])] + [""] * (len(fields) - 1)) for label in missing]
    for name in sorted(trait["values"], key=naturalKey):                                 # strains and parents that the table did not have yet
        if name not in seen: out.append("\t".join([name] + [""] * (width - 1) + [text(trait["values"][name])] + [text(trait[field].get(name)) for field in fields[1:]]))
    for name in trait["others"]:
        if name not in seen: out.append("\t".join([name] + [""] * (width - 1) + [text(trait["others"][name])] + [text(trait["others_" + field].get(name)) for field in fields[1:]]))
    return out


def addImported(payload):
    """Adds a locus of a record read from GeneNetwork to the set in use: one line of loci.tsv, and the trait's columns in traits.tsv if
    they are not there yet. A copy of each table as it was is kept in the set's folder history/."""
    trait = GN_KEPT.get(str(payload.get("record", "")))
    if not trait: return {"error": "Read the record again first (Read and map), then add the locus."}
    name = tidy(payload.get("name", ""))[:120]
    by = re.sub(r"[^A-Za-z0-9 .-]", "", str(payload.get("by", "")))[:12].strip()          # page 0.48: the initials kept by the page, so that an added locus says who added it and when
    if not name: return {"error": "Give the locus a name."}
    if name[0] in "#\"'": return {"error": "A locus's name cannot begin with # or a quotation mark: such a line of loci.tsv is read as a note, or without its marks."}
    if payload.get("set") is not None and str(payload.get("set")) != setName():
        return {"error": "This page shows another set than the one now in use (it was changed in another tab). Reload the page, then add the locus."}
    if not os.path.exists(LOCI_FILE): return {"error": "This set has no loci.tsv to add a line to."}
    db = connect()
    try:
        if any(locus["name"].lower() == name.lower() for locus in readLoci(db)[0]): return {"error": "A locus named %s is in the set already. Give this one a name of its own." % name}
        lengths = dict(db.execute("SELECT name, length FROM chromosome"))
        chromosome = chromosomeName(str(payload.get("chromosome", "")))
        try: start, end, peak = int(payload.get("start")), int(payload.get("end")), int(payload.get("peak"))
        except (TypeError, ValueError): return {"error": "The locus has no place."}
        if chromosome not in lengths or not 1 <= start < end <= lengths[chromosome] or not start <= peak <= end or end - start > LARGEST_REGION: return {"error": "The place of the locus is not on chromosome %s of this genome." % chromosome}
    finally: db.close()
    try:
        loci_lines, loci_mark, loci_ending = tableLines(LOCI_FILE, [])
        trait_lines, trait_mark, trait_ending = tableLines(TRAITS_FILE, ["# traits.tsv - values by strain. One row a strain, one column a trait, with a TAB between columns (tab-delimited text in UTF-8).", "strain"])
    except ValueError as problem: return {"error": str(problem)}
    header = next((cellsOf(line) for line in loci_lines if not isNote(line)), None)
    if not header or "name" not in [cell.lower() for cell in header]: return {"error": "The first row of loci.tsv does not name its columns, so the program cannot tell where to write."}
    if "trait" not in [cell.lower() for cell in header]: return {"error": "loci.tsv has no column named trait, so the new locus could not say which trait is its own. Add the word trait as a column to its first row, then add the locus."}
    row = {"name": name, "chromosome": chromosome, "start": str(start), "end": str(end), "peak": str(peak), "what": tidy(trait["what"]), "source": trait["source"] + "; added %s" % datetime.datetime.now().strftime("%d%b%Y") + (" by %s" % by if by else ""), "group": IMPORT_GROUP, "trait": trait["name"]}
    with_trait = withTrait(trait_lines, trait)
    wrote_traits, stamp = False, ""
    try:
        history = os.path.join(SET_FOLDER, "history"); os.makedirs(history, exist_ok=True)
        stamp, again = datetime.datetime.now().strftime("%Y%m%d_%H%M%S"), 1
        while any(os.path.exists(os.path.join(history, "%s_before_%s.tsv" % (table, stamp))) for table in ("loci", "traits")):   # a copy is never written over: a second addition in the same second gets a stamp of its own
            again += 1; stamp = stamp.split("-")[0] + "-%d" % again
        for path in (LOCI_FILE, TRAITS_FILE):                                            # the tables as they were, before anything is written
            if os.path.exists(path): shutil.copy2(path, os.path.join(history, "%s_before_%s.tsv" % (os.path.basename(path)[:-4], stamp)))
        if with_trait is not None: writeTable(TRAITS_FILE, with_trait, trait_mark, trait_ending); wrote_traits = True
        writeTable(LOCI_FILE, loci_lines + ["\t".join(row.get(cell.lower(), "") for cell in header)], loci_mark, loci_ending)
    except OSError as problem:                                                          # nothing is left half done (code review, 2 January 2027)
        for path in (LOCI_FILE, TRAITS_FILE):
            try: os.remove(path + ".writing")
            except OSError: pass
        state = ""
        if wrote_traits:                                                                # traits.tsv was written and loci.tsv was not: put traits.tsv back as it was
            before = os.path.join(SET_FOLDER, "history", "traits_before_%s.tsv" % stamp)
            try:
                if os.path.exists(before): shutil.copy2(before, TRAITS_FILE)
                else: os.remove(TRAITS_FILE)
                state = " traits.tsv was put back as it was."
            except OSError: state = " traits.tsv now holds the trait's columns, but loci.tsv does not hold the locus. Try again: the columns will be left as they are."
        return {"error": "The set's tables could not be written (%s). If one is open in a spreadsheet, close it there and try again.%s" % (problem, state)}
    return {"added": name, "trait": trait["name"], "columns_added": with_trait is not None, "history": "history/*_before_%s.tsv" % stamp}


def ownName(host):
    """Whether a request's Host header names this computer: 127.0.0.1, localhost, or any name that ends in .localhost (rat.localhost),
    on this program's port. Any other name means that another site's page, pointed at this computer by a trick of the name service,
    is asking; it is refused. (Rob Williams, 1 January 2027, on names like rat.localhost: "useful for us and users like me flipping
    between ports".)"""
    name, _colon, port = (host or "").strip().lower().rpartition(":")
    if not name: name, port = port, ""
    return (name in ("127.0.0.1", "localhost") or name.endswith(".localhost")) and port in ("", str(PORT))


class Handler(http.server.BaseHTTPRequestHandler):
    def do_GET(self):
        if not ownName(self.headers.get("Host")): self.send_error(403, "This program answers only to this computer's own names."); return
        parts = urllib.parse.urlparse(self.path)
        query = urllib.parse.parse_qs(parts.query)
        # A page of another site may not make this program work or read a record (code review, 2 January 2027). A browser says where a request comes from in
        # Sec-Fetch-Site. A person who follows a link to one of the set's files from elsewhere is let through (mode navigate); nothing else from another site is.
        if parts.path.startswith(("/api/", "/set/")) and self.headers.get("Sec-Fetch-Site") in ("cross-site", "same-site") and (self.headers.get("Sec-Fetch-Mode") != "navigate" or parts.path.startswith("/api/")):
            self.send_error(403, "This program takes such requests only from its own page."); return
        try:
            if parts.path in ("/", "/index.html"):
                with open(os.path.join(HERE, "index.html"), "rb") as page: body, kind = page.read(), "text/html; charset=utf-8"
            elif parts.path.startswith("/fonts/") and re.match(r"^[A-Za-z0-9_-]+\.woff2$", parts.path[7:]) and os.path.exists(os.path.join(HERE, "fonts", parts.path[7:])):
                with open(os.path.join(HERE, "fonts", parts.path[7:]), "rb") as font: body, kind = font.read(), "font/woff2"   # LGVB v0.63: the page's font for numbers lies beside the program, so nothing is fetched from outside
            elif parts.path == "/api/status": body, kind = sendable(status()), "application/json"
            elif parts.path == "/api/search": body, kind = sendable(search(query)), "application/json"
            elif parts.path == "/api/region": body, kind = sendable(region(query)), "application/json"
            elif parts.path == "/api/loci": body, kind = sendable(lociIn(query)), "application/json"
            elif parts.path == "/api/qc": body, kind = sendable(qcOfLocus(query)), "application/json"
            elif parts.path == "/api/gn_record": body, kind = sendable(gnImport(query)), "application/json"
            elif parts.path == "/api/locus_packet": body, kind = sendable(locusPacket(query)), "application/json"
            elif parts.path == "/api/traits_here": body, kind = sendable(traitsHere(query)), "application/json"
            elif parts.path == "/api/trait_values": body, kind = sendable(traitValues(query)), "application/json"
            elif parts.path == "/set/export.zip": body, kind = setArchive(), "application/zip"   # page 0.45
            elif parts.path.startswith("/set/") and parts.path[5:] in SET_FILES and os.path.exists(os.path.join(SET_FOLDER, parts.path[5:])):   # the set's own files, to read or to save
                kind = "text/plain; charset=utf-8"
                with open(os.path.join(SET_FOLDER, parts.path[5:]), "rb") as text: body = text.read()
            elif parts.path == "/readme":
                path, kind = readmePath(), "text/plain; charset=utf-8"
                if path:
                    with open(path, "rb") as text: body = text.read()
                else: body = ("There is no READ_ME_FIRST file beside this program. It comes with a family's package, "
                              "where it lies in the folder above browser/. In the repository, read README.md.\n").encode()
            else: self.send_error(404); return
        except Exception as error:                                                     # the page shows the message; the program goes on
            body, kind = json.dumps({"error": "The program met a problem: %s" % error}).encode(), "application/json"
        self.send_response(200); self.send_header("Content-Type", kind); self.send_header("Content-Length", str(len(body))); self.send_header("Cache-Control", "no-store")
        self.send_header("X-Frame-Options", "DENY"); self.end_headers()                 # the page is not to be shown inside another site's page
        self.wfile.write(body)

    def do_POST(self):                                                                 # values pasted into the page, to be checked: nothing is kept
        if not ownName(self.headers.get("Host")): self.send_error(403, "This program answers only to this computer's own names."); return
        try:
            asked_for = urllib.parse.urlparse(self.path).path
            if asked_for not in ("/api/qc", "/api/use_set", "/api/add_locus"): self.send_error(404); return
            origin = self.headers.get("Origin")                                         # page 0.43: the program now writes on request, so a request must come from its own page. A page of another site names itself in Origin, and cannot send this content type without asking first.
            if not (self.headers.get("Content-Type") or "").lower().startswith("application/json") or (origin and not ownName(urllib.parse.urlparse(origin).netloc)):
                self.send_error(403, "This program takes such requests only from its own page."); return
            length = int(self.headers.get("Content-Length") or 0)
            if length > MOST_POSTED: self.send_error(413); return
            posted = json.loads(self.rfile.read(length).decode("utf-8"))
            if asked_for == "/api/use_set":                                            # the page asks for another of the family's sets; nothing is written
                index = int(posted.get("index", -1))
                if not 0 <= index < len(SET_FOLDERS): body = json.dumps({"error": "There is no such set."}).encode()
                else:
                    with WRITE_LOCK: useSet(index); body = sendable({"set": setFacts()})
            elif asked_for == "/api/add_locus":
                with WRITE_LOCK: body = sendable(addImported(posted))   # one line into loci.tsv and the trait's columns into traits.tsv, with copies kept
            else: body = sendable(qcOfPosted(posted))
        except Exception as error: body = json.dumps({"error": "The program met a problem: %s" % error}).encode()
        self.send_response(200); self.send_header("Content-Type", "application/json"); self.send_header("Content-Length", str(len(body))); self.send_header("Cache-Control", "no-store"); self.end_headers()
        self.wfile.write(body)

    def log_message(self, *arguments): pass


if __name__ == "__main__":
    if "qc" in sys.argv[1:]: writeQcReport(); sys.exit(0)
    print("Locus & Genome Variant Browser, %s family: reading %s" % (FAMILY["family"], PATH))
    address = "http://127.0.0.1:%d" % PORT
    open_page = "open" in sys.argv[1:]                                                 # the starter files pass this word, so that the page opens by itself
    class Server(http.server.ThreadingHTTPServer): allow_reuse_address = os.name != "nt"   # on Windows that setting would let two programs share one port
    try:
        server = Server(("127.0.0.1", PORT), Handler)
    except OSError:                                                                    # the port is taken: by this same version (then just open the page), or by something else (then say so)
        try: holder = json.load(urllib.request.urlopen(address + "/api/status", timeout=5))
        except Exception: holder = {}
        if holder.get("database") == os.path.basename(PATH) and holder.get("page_version") == PAGE_VERSION:
            print("This program is running already. The page is at %s" % address, flush=True)
            if open_page: webbrowser.open(address)
            sys.exit(0)
        sys.exit("Port %d is in use by %s. Close that program's window first, then start this one again." % (PORT, "an older version of this program (page %s, %s)" % (holder.get("page_version"), holder.get("database")) if holder.get("database") else "another program"))
    print("The page is at %s  (it runs on this computer only). To stop: close this window, or press Control-C." % address, flush=True)
    if open_page: webbrowser.open(address)
    try: server.serve_forever()
    except KeyboardInterrupt: print("Stopped.")
