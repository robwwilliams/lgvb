#
# 2l_add_aging_genes.py - Step 2l of the UM-HET3 & BXD Variant Browser: database version 5.6, with the mouse genes that the Human Ageing
# Genomic Resources (HAGR) tie to aging, directly or through their orthologs, and the same list for the page (data/aging.js)
#
# Written by Claude (Opus 5.5) for Rob Williams, 13 December 2026. Rob: Supplementary Table 1 of Arends et al. 2026 "lists which genes have
# been tagged by other researchers as potentially involved in aging in other species (from JP de Magalhaes' online resources). I guess we could
# add this as an optional table that the program would load automatically for this 'lifespan' focused VB"; then "Yes, build it now".
#   - Resources (HAGR, genomics.senescence.info, downloaded 13 December 2026; byte-identical to the copies of 11 December):
#       GenAge model organisms, build 21 (28 Aug 2023): genes that change lifespan when manipulated, by species
#       GenAge human, build 21 (28 Aug 2023): candidate human aging genes
#       LongevityMap, build 3 (24 Jun 2017): human genetic association studies of longevity (significant and non-significant)
#       GenDR, build 4 (24 Jun 2017): genes whose manipulation changes the response to dietary restriction, by species
#       CellAge, build 3 (23 Apr 2023): human genes that induce or inhibit cellular senescence
#     DrugAge (build 5) lists compounds, not genes, and is left out. HAGR is CC BY 3.0: cite de Magalhaes et al. (2024) Nucleic Acids
#     Research 52(D1).
#   - Mouse genes: a mouse entry is taken as it is. A human, worm, fly or budding-yeast entry goes to its mouse orthologs in the Alliance of
#     Genome Resources' combined orthology (release 9.0.0, stringent filter; ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz), keeping pairs that are best
#     scoring in at least one direction. Fission yeast (S. pombe) and other species are not in that file, and their entries are left out.
#     Genes are matched by symbol within a species (case-insensitive); mouse symbols are then matched to the gene table (Ensembl 102).
#   - Writes table aging_gene (one row per mouse gene and entry) and copies v5.5 to v5.6 (both assemblies; database version 5.6).
#   - Writes data/aging.js for the page (mouse symbol -> its entries), and aging_genes_run_info.txt.
#
# Inputs (not in git): data/local/hagr_2026-12-13/*.zip; data/local/alliance_orthology_2026-12-13/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz;
#                      data/local/founder_db/UMHET3_founder_variants_v5.5_{mm10,mm39}.sqlite
# Writes (not in git): data/local/founder_db/UMHET3_founder_variants_v5.6_{mm10,mm39}.sqlite
# Writes (in git):     data/aging.js, aging_genes_run_info.txt
# Run from the top of the repository:   .venv/bin/python -I 2l_add_aging_genes.py      (a minute or two)
#
import collections, csv, datetime, gzip, hashlib, io, json, platform, shutil, sqlite3, zipfile

HAGR = "data/local/hagr_2026-12-13/"
ALLIANCE = "data/local/alliance_orthology_2026-12-13/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz"
FROM = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.5_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.5_mm39.sqlite"}
TO = {"mm10": "data/local/founder_db/UMHET3_founder_variants_v5.6_mm10.sqlite", "mm39": "data/local/founder_db/UMHET3_founder_variants_v5.6_mm39.sqlite"}
PAGE_DATA = "data/aging.js"
RECORD = "aging_genes_run_info.txt"
SPECIES = {"Mus musculus": "mouse", "Homo sapiens": "human", "Caenorhabditis elegans": "worm", "Drosophila melanogaster": "fly",
           "Saccharomyces cerevisiae": "yeast"}                                         # the species the orthology reaches; others are left out
RESOURCES = {"GenAge model organisms": ("genes_models_genes.zip", "21", "2023-08-28"), "GenAge human": ("genes_human_genes.zip", "21", "2023-08-28"),
             "LongevityMap": ("longevity_longevity_genes.zip", "3", "2017-06-24"), "GenDR": ("diet_dataset.zip", "4", "2017-06-24"),
             "CellAge": ("cells_cellAge.zip", "3", "2023-04-23")}


def table(zip_name, inner, delimiter=","):
    with zipfile.ZipFile(HAGR + zip_name) as z:
        text = z.read(inner).decode("utf-8", "replace")
    return list(csv.DictReader(io.StringIO(text), delimiter=delimiter))


# ---- Step 1: every entry, as (resource, species, symbol, detail, reference)
entries = []
for r in table("genes_models_genes.zip", "genage_models.csv"):
    entries.append(("GenAge model organisms", r["organism"].strip(), r["symbol"].strip(), "; ".join(x for x in (r["lifespan effect"].strip() + " lifespan" if r["lifespan effect"].strip() else "", r["longevity influence"].strip()) if x), "GenAge " + r["GenAge ID"]))
for r in table("genes_human_genes.zip", "genage_human.csv"):
    entries.append(("GenAge human", "Homo sapiens", r["symbol"].strip(), "evidence: " + r["why"].strip(), "GenAge " + r["GenAge ID"]))
for r in table("longevity_longevity_genes.zip", "longevity.csv"):
    for symbol in r["Gene(s)"].replace(";", ",").split(","):
        if symbol.strip(): entries.append(("LongevityMap", "Homo sapiens", symbol.strip(), r["Association"].strip() + " association (" + r["Population"].strip() + ")", "PMID " + r["PubMed"].strip()))
for r in table("diet_dataset.zip", "gendr_manipulations.csv"):
    entries.append(("GenDR", r["species"].strip(), r["gene symbol"].strip(), "changes the response to dietary restriction", "GenDR " + r["GenDR ID"]))
for r in table("cells_cellAge.zip", "cellage3.tsv", "\t"):
    entries.append(("CellAge", "Homo sapiens", r["Gene symbol"].strip(), r["Senescence Effect"].strip().lower() + " senescence (" + r["Type of senescence"].strip() + ")", "PMID " + r["Reference"].strip()))

# ---- Step 2: mouse orthologs from the Alliance (best scoring in at least one direction)
orthologs = collections.defaultdict(set)                                                 # (species, lower symbol) -> mouse symbols
with gzip.open(ALLIANCE, "rt", encoding="utf-8") as handle:
    rows = (line for line in handle if not line.startswith("#"))
    for r in csv.DictReader(rows, delimiter="\t"):
        if "Yes" not in (r["IsBestScore"], r["IsBestRevScore"]): continue
        one, two = (r["Gene1SpeciesName"], r["Gene1Symbol"]), (r["Gene2SpeciesName"], r["Gene2Symbol"])
        if one[0] == "Mus musculus" and two[0] in SPECIES and two[0] != "Mus musculus": orthologs[(two[0], two[1].lower())].add(one[1])
        if two[0] == "Mus musculus" and one[0] in SPECIES and one[0] != "Mus musculus": orthologs[(one[0], one[1].lower())].add(two[1])

rows, unmatched = [], collections.Counter()
for resource, species, symbol, detail, reference in entries:
    if species not in SPECIES: unmatched[(resource, "species not covered: " + species)] += 1; continue
    mice = [symbol] if species == "Mus musculus" else sorted(orthologs.get((species, symbol.lower()), []))
    if not mice: unmatched[(resource, "no mouse ortholog: " + SPECIES[species])] += 1; continue
    for mouse in mice:
        rows.append((mouse, resource, RESOURCES[resource][1], RESOURCES[resource][2], SPECIES[species], symbol, "direct" if species == "Mus musculus" else "Alliance ortholog", detail, reference))

# ---- Step 3: the database, version 5.6 (mouse symbols matched to the gene table)
started = datetime.datetime.now()
kept_by_assembly = {}
for assembly in ("mm10", "mm39"):
    shutil.copyfile(FROM[assembly], TO[assembly])
    database = sqlite3.connect(TO[assembly])
    assert dict(database.execute("SELECT item, value FROM source"))["database version"] == "5.5", FROM[assembly]
    known = {s.lower(): s for (s,) in database.execute("SELECT DISTINCT symbol FROM gene")}
    kept = [(known[r[0].lower()],) + r[1:] for r in rows if r[0].lower() in known]
    kept_by_assembly[assembly] = kept
    database.execute("DROP TABLE IF EXISTS aging_gene")
    database.execute("""CREATE TABLE aging_gene (symbol TEXT NOT NULL, resource TEXT NOT NULL, build TEXT, released TEXT, source_species TEXT,
                        source_symbol TEXT, via TEXT, detail TEXT, reference TEXT)""")
    database.executemany("INSERT INTO aging_gene VALUES (?,?,?,?,?,?,?,?,?)", sorted(set(kept)))
    database.execute("CREATE INDEX aging_gene_by_symbol ON aging_gene (symbol)")
    database.execute("UPDATE source SET value = '5.6' WHERE item = 'database version'")
    database.execute("UPDATE source SET value = ? WHERE item = 'database name'", ("v5.6_" + assembly,))
    database.executemany("INSERT OR REPLACE INTO source VALUES (?, ?)", [
        ("aging genes", "table aging_gene: mouse genes tied to aging by the Human Ageing Genomic Resources (genomics.senescence.info; CC BY 3.0; cite de Magalhaes et al. 2024, "
                        "Nucleic Acids Research 52(D1)): GenAge model organisms and human, build 21; LongevityMap, build 3; GenDR, build 4; CellAge, build 3; downloaded "
                        "13 December 2026. Other species through the Alliance of Genome Resources' combined orthology, release 9.0.0, stringent, best scoring in either direction."),
        ("aging genes added", started.strftime("%Y-%m-%d %H:%M"))])
    database.commit(); database.close()

# ---- Step 4: the page's copy (the page is on mm10, so its gene names), and the record
kept = kept_by_assembly["mm10"]
page = collections.defaultdict(list)
for mouse, resource, build, released, species, symbol, via, detail, reference in sorted(set(kept)):
    page[mouse].append([resource, species, symbol, detail, reference])
info = {"sources": {name: {"build": b, "released": d} for name, (_, b, d) in RESOURCES.items()}, "downloaded": "2026-12-13",
        "citation": "de Magalhaes JP et al. (2024) Human Ageing Genomic Resources: updates on key databases in ageing research. Nucleic Acids Research 52(D1). CC BY 3.0.",
        "orthology": "Alliance of Genome Resources, combined orthology release 9.0.0 (stringent; best scoring in either direction)", "genes": page}
with open(PAGE_DATA, "w", encoding="utf-8") as out:
    out.write("UMHET3_VIEWER.setAging(" + json.dumps(info, ensure_ascii=False, separators=(",", ":")) + ");\n")
per_resource = collections.Counter(r[1] for r in set(kept))
genes_per_resource = {name: len({r[0] for r in kept if r[1] == name}) for name in RESOURCES}
lines = ["Step 2l of the UM-HET3 & BXD Variant Browser: aging genes (HAGR), database 5.6. " + started.strftime("%d %B %Y %H:%M") + ", Python " + platform.python_version(),
         "Entries read: %d; rows kept: %d, for %d mouse genes." % (len(entries), len(set(kept)), len(page))]
lines += ["  %-24s %5d rows, %5d mouse genes" % (name, per_resource[name], genes_per_resource[name]) for name in RESOURCES]
lines += ["Left out:"] + ["  %-24s %s: %d" % (resource, why, n) for (resource, why), n in sorted(unmatched.items())]
lines += ["Inputs (SHA-256):"] + ["  %s %s" % (hashlib.sha256(open(HAGR + f, "rb").read()).hexdigest(), f) for f, _, _ in RESOURCES.values()]
open(RECORD, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
