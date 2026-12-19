#
# 5_serve.py - Step 5 of the UM-HET3 & BXD Variant Browser: the page with the database behind it
#
# Written by Claude (Fable 5.2) for Rob Williams, 7 December 2026. Rob: "yes do build the DB-back version on Metis."
#   - The page alone holds 66 loci, and away from a peak only their coding, splice-site and UTR variants. The database holds
#     all 10.6 million variants of the genome. This program serves the page and answers its questions from the database, so
#     that the page can list every variant of any gene or region.
#   - It answers two questions, and only reads:
#       /api/status                            is the database there, and what does it hold
#       /api/region?chr=4&from=...&to=...      the variants and the 100 kb bins of a region (bp), as the page's own rows
#       /api/variant?id=rs13476227             where a variant lies, by its rs number or a structural variant's archive ID (database 5.2)
#       /api/search?q=vita2                    loci (both crosses) whose name holds the words, and genes whose symbol starts with them (version 23.11)
#       /api/loci?chr=2&from=110&to=131        every locus of the page, of either cross, that shares some of a stretch, in Mb (version 23.11: the "Also here"
#                                              alert, for agents as for the page)
#   - It listens on this computer only (127.0.0.1), opens the database read-only, and serves no file outside the page's
#     folder, nor the database file itself. It is meant for one person's computer, not for the open internet.
#   - A check at the start: the rows it builds around the peak of one locus must equal the rows that 3_export_for_browser.py
#     wrote for the page. The two scripts build rows in the same way, and this keeps them from drifting apart.
# Needs Python 3 and nothing else, and browser_rows.py beside it.
#
# Inputs:  the database of step 2 on mm10 (UMHET3_founder_variants_v5.5_mm10.sqlite), with the tables locus and haplotype_bin of step 3.
#          The page is on mm10, so the database on GRCm39 (..._v5.5_mm39.sqlite, step 6) is not for this program: it is for SQL;
#          the page: index.html and data/ (the repository), or UMHET3_BXD_Variant_Browser.html (the package)
# Run:     python3 5_serve.py        then open http://127.0.0.1:8765/
#          In the package:  python3 code/5_serve.py          with the database in the package's folder
#

import functools, http.server, json, os, pathlib, sqlite3, sys, urllib.parse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import browser_rows                                                                     # the page's rows, built as 3_export_for_browser.py builds them

HERE = os.path.dirname(os.path.abspath(__file__))
PAGE_PLACES = [(HERE, "index.html"),                                                   # the repository
               (os.path.dirname(HERE), "LGVB_Mouse_UMHET3_BXD.html"),                # the package, where this file is in code/ (version 23.38 on)
               (os.path.dirname(HERE), "UMHET3_BXD_Variant_Browser.html")]          # packages before version 23.38
DATABASE_NAMES = ["UMHET3_founder_variants_v5.14_mm10.sqlite",                        # the page is on mm10, so it reads the database on mm10
                  "UMHET3_founder_variants_v5.13_mm10.sqlite",                        # version 5.13, whose BXD repeats have a wrong unit length at 12.7% of rows (step 2q)
                  "UMHET3_founder_variants_v5.12_mm10.sqlite",                        # version 5.12, without the readability of each bin (step 2p)
                  "UMHET3_founder_variants_v5.11_mm10.sqlite",                        # version 5.11, without the BXD STRs on the gene models
                  "UMHET3_founder_variants_v5.10_mm10.sqlite",                        # version 5.10, whose bxd_str column bxd_specific was named neither_parent
                  "UMHET3_founder_variants_v5.9_mm10.sqlite",                         # version 5.9, without the BXD STRs of Maksimov et al. 2023
                  "UMHET3_founder_variants_v5.8_mm10.sqlite",                         # version 5.8, without the notes on n-Tr20, Gabra2 and Comt
                  "UMHET3_founder_variants_v5.7_mm10.sqlite",                         # version 5.7, without the Curator's Note on Msh3
                  "UMHET3_founder_variants_v5.6_mm10.sqlite",                         # version 5.6, without the tandem repeats (step 2m)
                  "UMHET3_founder_variants_v5.5_mm10.sqlite",                         # version 5.5, without the aging genes
                  "UMHET3_founder_variants_v5.4_mm10.sqlite",                         # version 5.4, without the BXD colony's C57BL/6J column
                  "UMHET3_founder_variants_v5.3_mm10.sqlite",                         # version 5.3, without the MIT microsatellites
                  "UMHET3_founder_variants_v5.2_mm10.sqlite",                         # version 5.2, without the C57BL/6J-private and GRCm39 flags
                  "UMHET3_founder_variants_v5.1_mm10.sqlite",                         # version 5.1, without rs numbers and inversions
                  "UMHET3_founder_variants_mm10.sqlite"]                               # the same file under the name it had before 9 December 2026
OTHER_ASSEMBLY = "UMHET3_founder_variants_v5.14_mm39.sqlite"                            # the same database on GRCm39 (step 6): for SQL, not for this page
DATABASE_PLACES = [os.path.join(HERE, "data", "local", "founder_db"),       # the repository
                   os.path.dirname(HERE), HERE, os.path.dirname(os.path.dirname(HERE))]  # the package's folder, code/, and the folder above the package
ADDRESS, PORT = "127.0.0.1", 8765
LARGEST_REGION = 100000000                                                             # bp; a region larger than EVERY_VARIANT_UP_TO lists coding, splice-site and UTR variants only, as a locus does
EVERY_VARIANT_UP_TO = 5000000                                                         # bp; the page's table is the limit, not the database (version 22.6; before, regions stopped at 5 Mb)
CHROMOSOMES = [str(number) for number in range(1, 20)] + ["X"]
BIN = browser_rows.BIN
PEAK_WINDOW = browser_rows.PEAK_WINDOW


# ---- The two questions ------------------------------------------------------------------------------------------------------------------------
def openDatabase(path):
    return sqlite3.connect(pathlib.Path(path).resolve().as_uri() + "?mode=ro", uri=True)       # read-only; as_uri writes the path as SQLite wants it on any system


def status(path):
    database = openDatabase(path)
    facts = dict(database.execute("SELECT item, value FROM source").fetchall())
    return {"database": os.path.basename(path), "assembly": facts.get("assembly", ""), "variants": database.execute("SELECT MAX(id) FROM variant").fetchone()[0],
            "structural_variants": database.execute("SELECT COUNT(*) FROM structural_variant").fetchone()[0] if database.execute("SELECT COUNT(*) FROM sqlite_master WHERE name = 'structural_variant'").fetchone()[0] else 0,
            "database_version": facts.get("database version", "2"),
            "genes": database.execute("SELECT COUNT(*) FROM gene").fetchone()[0], "largest_region": LARGEST_REGION, "every_variant_up_to": EVERY_VARIANT_UP_TO, "bin": BIN}


def region(path, chromosome, start, end):
    database = openDatabase(path)
    narrowed = end - start > EVERY_VARIANT_UP_TO
    variants = browser_rows.rowsOf(database, chromosome, start, end, "domain IN ('Coding', 'Splice site', '5'' UTR', '3'' UTR')" if narrowed else "")   # every short-read variant (or, in a large region,
                                                                                       # the coding, splice-site and UTR ones), and every structural variant that touches the region
    known = {bin_start: [bin_start, genotypes, groups, cb, ch, cd, bh, bd, hd] for bin_start, cb, ch, cd, bh, bd, hd, groups, genotypes in database.execute(
        "SELECT start, differ_CB, differ_CH, differ_CD, differ_BH, differ_BD, differ_HD, groups, genotypes FROM haplotype_bin WHERE chromosome = ? AND start BETWEEN ? AND ?",
        (chromosome, start // BIN * BIN, end // BIN * BIN))}
    bins = [known.get(bin_start, [bin_start, 0, "no data", 0, 0, 0, 0, 0, 0]) for bin_start in range(start // BIN * BIN, end // BIN * BIN + 1, BIN)]
    with_data = [one for one in bins if one[1] > 0]
    shares = [round(sum(1 for one in with_data if one[1] == n) / max(1, len(with_data)), 3) for n in (1, 2, 3, 4)]
    genes = [list(gene) for gene in database.execute("SELECT symbol, start, end FROM gene WHERE chromosome = ? AND end >= ? AND start <= ? ORDER BY start", (chromosome, start, end))]
    return {"chromosome": chromosome, "from": start, "to": end, "bin": BIN, "bin_rows": bins, "share_by_genotypes": shares, "variants": variants, "genes_in_region": genes, "narrowed": narrowed, "every_variant_up_to": EVERY_VARIANT_UP_TO}


def variantPlaces(path, name):                                                          # [chromosome, start, end] of each variant with this ID
    database = openDatabase(path)
    if name.startswith("rs"):
        if "rsid" not in {row[1] for row in database.execute("PRAGMA table_info(variant)")}: return {"error": "This database has no rs numbers: they came with database version 5.2."}
        places = database.execute("SELECT chromosome, position, position FROM variant WHERE rsid = ?", (name,)).fetchall()
        if not places:                                                                  # a record with two rs numbers holds them as "rs1,rs2"
            places = database.execute("SELECT chromosome, position, position FROM variant WHERE rsid LIKE ? OR rsid LIKE ?", (name + ",%", "%," + name + "%")).fetchall()
            places = [p for p in places if name in database.execute("SELECT rsid FROM variant WHERE chromosome = ? AND position = ?", p[:2]).fetchone()[0].split(",")]
    else:
        if "archive_id" not in {row[1] for row in database.execute("PRAGMA table_info(structural_variant)")}: return {"error": "This database has no archive IDs: they came with database version 5.2."}
        places = database.execute("SELECT chromosome, start, end FROM structural_variant WHERE archive_id = ?", (name,)).fetchall()
    return {"id": name, "places": [list(p) for p in places]}


# ---- Loci and genes as the page holds them (version 23.11): read from the page's own data, so the program and the page cannot disagree
PAGE_DATA = {}

def pageData(call):                                                                     # the object given to UMHET3_VIEWER.setLoci or .setGenes, from data/ or the one-file page
    if call in PAGE_DATA: return PAGE_DATA[call]
    folder, page_name = next(((folder, name) for folder, name in PAGE_PLACES if os.path.exists(os.path.join(folder, name))), (None, None))
    places = [os.path.join(folder, "data", "loci.js" if call == "setLoci" else "genes.js"), os.path.join(folder, page_name)]
    for place in places:
        if not os.path.exists(place): continue
        text = pathlib.Path(place).read_text(encoding="utf-8")
        at = text.find("UMHET3_VIEWER." + call + "(")
        if at < 0: continue
        PAGE_DATA[call] = json.JSONDecoder().raw_decode(text, at + len("UMHET3_VIEWER." + call + "("))[0]
        return PAGE_DATA[call]
    raise ValueError("the page's %s data were not found" % call)

def squash(text): return "".join(str(text).lower().replace("_", " ").split())

def locusFacts(entry):                                                                  # what an agent needs about a locus, in plain fields
    return {"name": entry["name"], "cross": "BXD" if entry["kind"].startswith("BXD") else "UM-HET3", "kind": entry["kind"], "chromosome": entry["chromosome"],
            "from_mb": entry["from"], "to_mb": entry["to"], "peak_mb": entry.get("peak"), "peaks_mb": entry.get("peaks"), "menu": entry.get("menu", "")}

def search(words):
    key, loci = squash(words), pageData("setLoci")["loci"]
    found = [locusFacts(entry) for entry in loci if key and key in squash(entry["name"])][:20]
    genes = []
    for chromosome, rows in pageData("setGenes").items():
        genes += [{"symbol": row[0], "chromosome": chromosome, "start": row[1], "end": row[2], "strand": row[3]} for row in rows if key and row[0].lower().startswith(words.strip().lower())]
    genes.sort(key=lambda gene: (len(gene["symbol"]), gene["symbol"]))
    return {"query": words, "loci": found, "genes": genes[:20]}

def lociIn(chromosome, low, high):
    loci = pageData("setLoci")["loci"]
    return {"chromosome": chromosome, "from_mb": low, "to_mb": high,
            "loci": [dict(locusFacts(entry), shared_mb=round(min(high, entry["to"]) - max(low, entry["from"]), 3)) for entry in sorted(loci, key=lambda e: e["from"])
                     if entry["chromosome"] == chromosome and entry["from"] < high and entry["to"] > low]}


def answer(path, question, asked):                                                     # the reply to one /api/ request: a status code and what to send
    if question == "status": return 200, status(path)
    if question == "search":
        words = asked.get("q", [""])[0].strip()
        if not words: return 400, {"error": "Ask with q: a gene symbol or part of a locus name, such as q=Vita2 or q=Mtor."}
        return 200, search(words)
    if question == "loci":
        chromosome = asked.get("chr", [""])[0].upper().replace("CHR", "")
        try: low, high = float(asked.get("from", [""])[0]), float(asked.get("to", [""])[0])
        except ValueError: return 400, {"error": "A stretch needs 'from' and 'to' in Mb, such as chr=2&from=110&to=131."}
        if chromosome not in CHROMOSOMES: return 400, {"error": "There is no chromosome '%s' here: the database has 1 to 19 and X." % chromosome}
        return 200, lociIn(chromosome, min(low, high), max(low, high))
    if question == "region":
        chromosome = asked.get("chr", [""])[0].upper().replace("CHR", "")
        try: start, end = int(asked.get("from", [""])[0]), int(asked.get("to", [""])[0])
        except ValueError: return 400, {"error": "A region needs whole numbers of base pairs in 'from' and 'to'."}
        if chromosome not in CHROMOSOMES: return 400, {"error": "There is no chromosome '%s' here: the database has 1 to 19 and X." % chromosome}
        start = max(0, start)
        if end < start: return 400, {"error": "The region ends before it starts."}
        if end - start > LARGEST_REGION: return 400, {"error": "A region can be at most %g Mb; this one is %.2f Mb." % (LARGEST_REGION / 1e6, (end - start) / 1e6)}
        return 200, region(path, chromosome, start, end)
    if question == "variant":
        name = asked.get("id", [""])[0].strip().lower()
        if not (name[:2] == "rs" and name[2:].isdigit()) and not (name[:3] in ("esv", "nsv") and name[3:].isdigit()): return 400, {"error": "An ID here is an rs number or an archive ID (esv..., nsv...)."}
        return 200, variantPlaces(path, name)
    return 404, {"error": "Not a question this program answers."}


# ---- The check at the start: the same rows as the page's own data -----------------------------------------------------------------------------
def sameRowsAsThePage(path, folder):
    data_file = os.path.join(folder, "data", "Vita1a.js")
    if not os.path.exists(data_file): return "skipped here: it compares with the page's separate data files, which only the repository has"
    with open(data_file, encoding="utf-8") as handle: locus = json.loads(handle.read().strip()[len("UMHET3_VIEWER.addLocus("):-2])
    low, high = int(locus["peak"] * 1e6) - PEAK_WINDOW, int(locus["peak"] * 1e6) + PEAK_WINDOW
    low = max(low, int(locus["from"] * 1e6))
    on_the_page = sorted((row for row in locus["variants"] if low <= row[1] <= high), key=browser_rows.sortKey)
    from_here = [row for row in json.loads(json.dumps(region(path, locus["chromosome"], low, high)["variants"])) if low <= row[1] <= high]
    if on_the_page != from_here: raise SystemExit("STOPPED: the rows built here around the peak of Vita1a differ from the page's (%d against %d rows). Run step 3 again, or bring this script in line with it." % (len(from_here), len(on_the_page)))
    return "passed: %d rows around the peak of Vita1a equal the page's" % len(from_here)


# ---- The server ---------------------------------------------------------------------------------------------------------------------------------
class Handler(http.server.SimpleHTTPRequestHandler):
    database_path, page_name = None, None

    def do_GET(self):
        address = urllib.parse.urlsplit(self.path)
        if address.path.startswith("/api/"):
            try: code, reply = answer(self.database_path, address.path[len("/api/"):], urllib.parse.parse_qs(address.query))
            except Exception as problem: code, reply = 500, {"error": "The database could not answer: %s" % problem}
            body = json.dumps(reply, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
            self.send_response(code); self.send_header("Content-Type", "application/json; charset=utf-8"); self.send_header("Content-Length", str(len(body))); self.end_headers()
            self.wfile.write(body)
        elif ".sqlite" in address.path.lower():
            self.send_error(404, "The database itself is not served")                    # in the package it lies in the page's folder
        elif address.path == "/" and self.page_name != "index.html":
            self.send_response(302); self.send_header("Location", "/" + self.page_name); self.end_headers()
        else:
            super().do_GET()

    def end_headers(self):
        self.send_header("Cache-Control", "no-store")                                    # a reload always shows the newest page and data
        super().end_headers()

    def list_directory(self, path):
        self.send_error(404, "No listing of folders"); return None

    def log_message(self, format, *arguments):
        pass                                                                           # quiet: nothing is recorded about what is looked at


def serve():
    folder, page_name = next(((folder, name) for folder, name in PAGE_PLACES if os.path.exists(os.path.join(folder, name))), (None, None))
    if folder is None: raise SystemExit("The page was not found beside this script: looked for " + " and ".join(os.path.join(folder, name) for folder, name in PAGE_PLACES))
    path = next((os.path.abspath(os.path.join(place, name)) for name in DATABASE_NAMES for place in DATABASE_PLACES if os.path.exists(os.path.join(place, name))), None)
    if path is None:
        other = any(os.path.exists(os.path.join(place, OTHER_ASSEMBLY)) for place in DATABASE_PLACES)
        raise SystemExit("The database %s was not found. Put it in %s%s" % (DATABASE_NAMES[0], os.path.abspath(DATABASE_PLACES[1] if page_name != "index.html" else DATABASE_PLACES[0]),
                         "\n%s is here, but this page is on mm10 and needs the mm10 file. The GRCm39 file is for SQL." % OTHER_ASSEMBLY if other else ""))
    facts = status(path)
    if not facts["assembly"].startswith("mm10"): raise SystemExit("STOPPED: %s is on %s, and this page is on mm10." % (os.path.basename(path), facts["assembly"]))
    print("page:      %s" % os.path.join(folder, page_name))
    print("database:  %s (%s; %s variants; %s genes)" % (path, facts["assembly"], format(facts["variants"], ","), format(facts["genes"], ",")))
    print("check:     %s" % sameRowsAsThePage(path, folder))
    Handler.database_path, Handler.page_name = path, page_name
    try: server = http.server.ThreadingHTTPServer((ADDRESS, PORT), functools.partial(Handler, directory=folder))
    except OSError as problem: raise SystemExit("Could not listen on http://%s:%d/ (%s). If the Variant Browser is already running, just open that address." % (ADDRESS, PORT, problem))
    print("open:      http://%s:%d/      (this computer only; stop with Ctrl-C)" % (ADDRESS, PORT)); sys.stdout.flush()
    try: server.serve_forever()
    except KeyboardInterrupt: print("\nstopped")


if __name__ == "__main__":
    serve()
