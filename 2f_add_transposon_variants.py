#
# 2f_add_transposon_variants.py - Step 2f of the UM-HET3 & BXD Variant Browser: transposable-element variants of C3H/HeJ and DBA/2J
#
# Written by Claude (Opus 5.5) for Rob Williams, 8 December 2026 (Rob: "We need to add all of these elements"; "Go ahead and run it").
#   - Source: Nellaker et al. 2012, Genome Biology 13:R45 (doi 10.1186/gb-2012-13-6-r45), CC BY 2.0, Additional file 13: one table
#     per family, calls for 18 strains on NCBIM37 (mm9). INS: the strain carries an element the reference lacks (a point); DEL: the
#     strain lacks an element of the reference (its span). Their BALB/c is BALB/cJ, so only C3H/HeJ and DBA/2J are used.
#   - Moved to mm10 with UCSC's mm9ToMm10 chain (step 2b's reader). Each call is matched to our structural variants carried by the
#     same strain: within 300 bp, or overlapping. Table transposon_variant holds every call, with the PAV ID it matches, if any.
#
# Inputs (not in git): data/local/nellaker_2012/bed_files/*.tab, data/local/ucsc_liftover/mm9ToMm10.over.chain.gz, the database
# Writes: table transposon_variant; transposon_variants_run_info.txt (in git)
# Run from the top of the repository:   .venv/bin/python -I 2f_add_transposon_variants.py
#
import bisect, collections, csv, glob, importlib.util, sqlite3

spec = importlib.util.spec_from_file_location("step2b", "2b_add_structural_variants.py"); sv = importlib.util.module_from_spec(spec); spec.loader.exec_module(sv)
sv.CHAIN = "data/local/ucsc_liftover/mm9ToMm10.over.chain.gz"
WINDOW = 300


def build():
    chains = sv.readChains(); database = sqlite3.connect(sv.DATABASE); counts = collections.Counter()
    svs = collections.defaultdict(list)
    for c, st, en, h, d, pav in database.execute("SELECT chromosome, start, end, call_H, call_D, pav_id FROM structural_variant"): svs[c].append((st, en, h, d, pav))
    for c in svs: svs[c].sort()
    starts = {c: [x[0] for x in v] for c, v in svs.items()}
    rows = []
    for path in sorted(glob.glob("data/local/nellaker_2012/bed_files/*.tab")):
        family = path.split("/")[-1].split(".")[0]
        for r in csv.DictReader(open(path), delimiter="\t"):
            for strain, column, index in (("H", "C3H", 2), ("D", "DBA", 3)):
                call = r[column]
                if call not in ("INS", "DEL"): continue
                one = sv.liftPoint(chains, r["chrm"].replace("chr", ""), int(r["start"]) + 1); two = sv.liftPoint(chains, r["chrm"].replace("chr", ""), int(r["stop"]) + 1)
                if not one or not two or one[0] != two[0]: counts["not moved to mm10"] += 1; continue
                c, start, end = one[0], min(one[1], two[1]), max(one[1], two[1])
                near = svs.get(c, [])[max(0, bisect.bisect_left(starts.get(c, []), start - WINDOW) - 20):bisect.bisect_right(starts.get(c, []), end + WINDOW)]
                match = next((x[4] for x in near if x[index] == "1" and (abs(x[0] - start) <= WINDOW or (x[0] <= end and x[1] >= start))), None)
                rows.append((c, start, end, strain, call, family, r["ori"], match))
                counts["%s %s: %s" % (column, call, "matches a structural variant" if match else "not in our structural variants")] += 1
    database.executescript("DROP TABLE IF EXISTS transposon_variant; CREATE TABLE transposon_variant (id INTEGER PRIMARY KEY, chromosome TEXT, start INTEGER, end INTEGER,"
                           " founder TEXT, call TEXT, family TEXT, orientation TEXT, pav_id TEXT); CREATE INDEX te_by_start ON transposon_variant (chromosome, start);")
    database.executemany("INSERT INTO transposon_variant VALUES (NULL, ?, ?, ?, ?, ?, ?, ?, ?)", rows)
    database.execute("DELETE FROM source WHERE item = 'transposon variants from'")
    database.execute("INSERT INTO source VALUES ('transposon variants from', 'Nellaker et al. 2012, Genome Biology 13:R45, CC BY 2.0 (C3H/HeJ and DBA/2J)')"); database.commit()
    with open("transposon_variants_run_info.txt", "w") as out:
        out.write("Run record of 2f_add_transposon_variants.py\nsource: Nellaker et al. 2012, Genome Biology 13:R45, doi 10.1186/gb-2012-13-6-r45, CC BY 2.0\nmatch: same strain, within %d bp or overlapping\n\n" % WINDOW)
        for k in sorted(counts): out.write("%-60s %d\n" % (k, counts[k]))
    print(open("transposon_variants_run_info.txt").read())


if __name__ == "__main__": build()
