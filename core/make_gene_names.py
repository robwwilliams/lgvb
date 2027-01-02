#!/usr/bin/env python3
# make_gene_names.py - Write gene_names.tsv for a family: the full name and the other names of every gene of the family's database.
#
# Why. Rob Williams, 1 January 2027, on a locus for copper in the brain whose table of variants had no row for the two copper
# importers that lie in it (Slc31a1 and Slc31a2, in a stretch where the founders hardly differ): "I would have blythely sailed by
# these red hot candidates had I not asked you my question ... we need to be sure to list all genes in a region, even those without
# known variants." A symbol alone does not say what a gene does. Slc31a1's other names do: "high affinity copper uptake protein 1",
# "copper transporter 1". With this table the page lists every gene of a locus with its names, and marks the genes whose names hold
# a word of the trait.
#
# Model: none. For each gene symbol of the family's database, the row of NCBI Gene's table gene_info with the same symbol gives
#   name         the full name (from the nomenclature authority where it gives one, else NCBI's description)
#   other_names  the synonyms and the other designations, each once, without the full name itself
# A symbol that NCBI's table does not have is left out: the page then shows the symbol alone.
#
# Input:  the species' gene_info file from NCBI Gene, as downloaded (gzip or plain):
#         https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Mus_musculus.gene_info.gz (or Rattus_norvegicus, and so on)
# Output: gene_names.tsv in the family's folder (beside family.json), read by serve.py when it starts.
# Run:    LGVB_FAMILY=<the family's folder> python3 make_gene_names.py <path to the gene_info file>
#
# Written by Claude (Fable 5.2) for Rob Williams, 1 January 2027.
import datetime, gzip, os, sys

# ---- Settings ----------------------------------------------------------------------------------------------------------------------------
MOST_OTHER = 600                                                                        # letters of other names kept for one gene: enough for every designation of nearly all genes


def main():
    if len(sys.argv) != 2: sys.exit("Give the path of the species' gene_info file from NCBI Gene. See the top of this file.")
    source = sys.argv[1]
    import serve                                                                        # the family's own settings and database, found as the page's program finds them
    db = serve.connect()
    symbols = {row[0] for row in db.execute("SELECT DISTINCT symbol FROM gene") if row[0]}
    db.close()

    # Step 1. Read NCBI's table: one row a gene
    opener = gzip.open if source.endswith(".gz") else open
    found, columns = {}, None
    with opener(source, "rt", encoding="utf-8", errors="replace") as lines:
        for line in lines:
            cells = line.rstrip("\n").split("\t")
            if columns is None:
                columns = {name.lstrip("#"): place for place, name in enumerate(cells)}
                for needed in ("Symbol", "Synonyms", "description", "Full_name_from_nomenclature_authority", "Other_designations"):
                    if needed not in columns: sys.exit("This does not look like a gene_info file of NCBI Gene: it has no column %s." % needed)
                continue
            symbol = cells[columns["Symbol"]]
            if symbol not in symbols or symbol in found: continue
            cell = lambda name: "" if cells[columns[name]] == "-" else cells[columns[name]].replace("\t", " ").strip()
            name = cell("Full_name_from_nomenclature_authority") or cell("description")
            others, seen = [], {name.lower(), symbol.lower()}
            for other in cell("Synonyms").split("|") + cell("Other_designations").split("|"):
                other = other.strip()
                if other and other.lower() not in seen: seen.add(other.lower()); others.append(other)
            text = "; ".join(others)
            if len(text) > MOST_OTHER: text = text[:MOST_OTHER].rsplit("; ", 1)[0] + "; ..."
            found[symbol] = (name, text)

    # Step 2. Write the family's table
    target = os.path.join(serve.FAMILY_FOLDER, "gene_names.tsv")
    with open(target, "w", encoding="utf-8") as out:
        out.write("# gene_names.tsv - the full name and the other names of each gene of this family's database, for the page's list of the genes of a locus.\n")
        out.write("# From NCBI Gene's table %s (public; https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/), by make_gene_names.py, %s.\n" % (os.path.basename(source), datetime.date.today().strftime("%d%b%Y")))
        out.write("# %d of the database's %d gene symbols are in NCBI's table; the others have no row here.\n" % (len(found), len(symbols)))
        out.write("symbol\tname\tother_names\n")
        for symbol in sorted(found): out.write("%s\t%s\t%s\n" % (symbol, found[symbol][0], found[symbol][1]))
    print("Written: %s (%d genes of %d in the database; %.1f MB)" % (target, len(found), len(symbols), os.path.getsize(target) / 1e6))


if __name__ == "__main__": main()
