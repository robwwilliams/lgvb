#
# browser_rows.py - The rows of the UM-HET3 & BXD variant browser's table, built in one place
#
# Written by Claude (Fable 5.2 and Opus 5.5) for Rob Williams, December 2026. 3_export_for_browser.py (the page's own data) and
# 5_serve.py (the database behind the page) both build their rows here, so the two always agree. Python's standard library only.
#
# A row is a list. Short-read variants (table variant) and structural variants (table structural_variant) share its first 18 places:
#   0 id ("SV" and a number for a structural variant), 1 position (mm10), 2 reference allele, 3 other allele, 4 kind (0 SNP, 1 indel,
#   2 structural variant), 5-7 the calls of BALB/cByJ, C3H/HeJ and DBA/2J (C57BL/6J is the reference), 8 confident, 9 pattern,
#   10 gene, 11 transcript (the number of its ENSMUST name), 12 exon, 13 domain, 14 function (indexes of DOMAINS and FUNCTIONS),
#   15 details, 16 C57BL/6NJ carries the other allele, 17 flags in words: for a short-read variant, the structural deletion of a
#   founder it lies in; for any row (database version 5), a segmental duplication of the reference and C3H's or D2's copy number,
#   18 phyloP (a structural variant: the highest within its span), 19 SIFT ("0.01 deleterious"), both empty when there is none.
# A structural variant adds: 20 end, 21 type (DEL, INS, INV), 22 length, 23 the callset's ID (PAV), 24 the archive ID (nsv, esv) of a
# matching archived variant, or "" (database version 5.2). A short-read variant adds: 20 its rs numbers, or "" (database version 5.2).
# Database 5.7 (step 2m) adds a last place to every row: a short-read variant's 21 and a structural variant's 25, its tandem repeat as
# "motif|unit|copies|class" (e.g. "AC|CA|15|STR"), or "". The motif is the repeat's first spelling in alphabetical order, for searching.
# The scores come from step 2c; with a database that lacks them (version 3 or older) the two places stay empty.
# Database 5.17 (step 2w): the alleles that the sequenced BXD strains place on DBA/2J and that the founders' callset lacks (table
# bxd_variant) are rows of their own, shaped as a short-read variant's, with "BXD" and a number as id and the calls of BALB/cByJ and
# C3H/HeJ blank. And a row's flags say what the strains found: that they set DBA/2J's call, or that they do not bear a doubtful call out.
# Database 5.18 (steps 2y and 2z; Rob Williams, 29 December 2026): the variants the strains added are ordinary rows of variant now, with
# their database id, and say in their flags that the founders' callset lacks them. Only what is left in bxd_variant keeps a "BXD" id:
# an allele that writes listed rows differently, one that contradicts a sure call, or one that could not be compared (column class).
#

BIN = 100000                                                                           # bp
PEAK_WINDOW = 250000                                                                   # bp on each side of a peak in which every variant is listed
LONGEST_ALLELE = 24                                                                    # longer alleles are cut short on the page (the database has them whole)
DOMAINS = ["Coding", "Splice site", "5' UTR", "3' UTR", "Noncoding exon", "Intron", "Intergenic", "Promoter"]   # Promoter: BXD STRs (step 2o), added last
FUNCTIONS = ["", "Nonsynonymous", "Synonymous", "Stop gained", "Stop lost", "Start lost", "Frameshift", "In-frame insertion", "In-frame deletion",
             "Splice donor", "Splice acceptor", "Coding, effect not worked out",
             "Transcript deleted", "Coding deletion", "Coding insertion", "Exons inverted", "Splice site disrupted"]          # the last five: structural variants
STRUCTURAL_ONLY = {"5' UTR", "3' UTR", "Noncoding exon", "Intron", "Intergenic"}       # a structural variant's function that is really its domain
VARIANT_COLUMNS = "id, position, ref, alt, kind, call_C, call_H, call_D, confident, pattern, b6nj_differs_from_reference, symbol, transcript, exon, domain, function, detail, %s, %s, %s"
SV_COLUMNS = "id, start, end, kind, length, call_C, call_H, call_D, call_6NJ, confident, pattern, symbol, transcript, exon, domain, function, detail, pav_id, %s, %s"


def scoreColumns(database):                                                             # the score columns of this database, or NULL in their place
    variant = {row[1] for row in database.execute("PRAGMA table_info(variant)")}
    structural = {row[1] for row in database.execute("PRAGMA table_info(structural_variant)")}
    return (VARIANT_COLUMNS % tuple(name if name in variant else "NULL" for name in ("phylop", "sift", "rsid")),
            SV_COLUMNS % tuple(name if name in structural else "NULL" for name in ("phylop_max", "archive_id")))
FOUNDER_SHORT = ["CBy", "C3H", "D2"]


def shortened(allele):
    return allele if len(allele) <= LONGEST_ALLELE else "%s… (%d bp)" % (allele[:12], len(allele.split("/")[0]))


def shownCall(call, ref, indel):                                                       # what the page prints for a founder: a base, or for an indel "ref", "+3", "-5"
    if not indel or call == "": return call
    unsure = call.endswith("?")
    tokens = ["ref" if allele == ref else "%+d" % (len(allele) - len(ref)) if len(allele) != len(ref) else "sub" for allele in call.rstrip("?").split("/")]
    return "/".join(tokens) + ("?" if unsure else "")


def pageRow(record):                                                                   # a short-read variant
    variant, position, ref, alt, kind, c, h, d, confident, pattern, b6nj, symbol, transcript, exon, domain, function, detail, phylop, sift, rsid = record
    indel = kind == "indel"
    return [variant, position, shortened(ref), shortened(alt), int(indel), shownCall(c, ref, indel), shownCall(h, ref, indel), shownCall(d, ref, indel), confident, pattern or "",
            symbol or "", int(transcript[7:]) if transcript else 0, exon or 0, DOMAINS.index(domain), FUNCTIONS.index(function), detail or "", b6nj, "",
            None if phylop is None else round(phylop, 2), sift or "", rsid or "", ""]


def svRow(record):                                                                     # a structural variant
    sv, start, end, kind, length, c, h, d, nj, confident, pattern, symbol, transcript, exon, domain, function, detail, pav_id, phylop, archive_id = record
    word = {"DEL": "del", "INS": "ins", "INV": "inv"}[kind]
    call = lambda value: word if value == "1" else "ref" if value == "0" else ""
    size = format(length, ",") + " bp"
    ref, alt = {"DEL": (size, "–"), "INS": ("–", size), "INV": (size, "inverted")}[kind]
    return ["SV%d" % sv, start, ref, alt, 2, call(c), call(h), call(d), confident, pattern or "", symbol or "", int(transcript[7:]) if transcript else 0, exon or 0,
            DOMAINS.index(domain), 0 if function in STRUCTURAL_ONLY else FUNCTIONS.index(function), detail or "", int(nj == "1"), "",
            None if phylop is None else round(phylop, 2), "", end, kind, length, pav_id, archive_id or "", ""]


def sortKey(row): return (row[1], 0 if row[4] < 2 else 1, str(row[0]))


def rowsOf(database, chromosome, start, end, variant_condition="", condition_values=()):
    """The rows of a region: the short-read variants (narrowed by variant_condition, if given), every structural variant that
    touches the region, and for each short-read variant the founders' structural deletions it lies in."""
    variant_columns, sv_columns = scoreColumns(database)
    rows = [pageRow(record) for record in database.execute("SELECT " + variant_columns + " FROM variant WHERE chromosome = ? AND position BETWEEN ? AND ?" +
                                                             (" AND (" + variant_condition + ")" if variant_condition else ""), (chromosome, start, end) + tuple(condition_values))]
    own_words, in_repeat = {}, {}                                                       # what a row of bxd_variant says of itself (put before its other flags at the end), and the BXD repeat it lies in
    if database.execute("SELECT 1 FROM sqlite_master WHERE name = 'bxd_variant'").fetchone():        # database 5.17 (step 2w)
        classed = "class, rewrites_variant_ids" if "class" in [row[1] for row in database.execute("PRAGMA table_info(bxd_variant)")] else "NULL, NULL"      # database 5.18 (step 2z)
        for (number, position, ref, alt, kind, symbol, transcript, exon, domain, function, detail, phylop, sift, rsid, unit, copies, motif, repeat, d_samples, d_homozygous, b_samples, b_reference,
             library_1, library_2, near, in_str, row_class, rewrites) in database.execute(
                "SELECT id, position, ref, alt, kind, symbol, transcript, exon, domain, function, detail, phylop, sift, rsid, repeat_unit, repeat_copies, repeat_motif, repeat_class, d_samples, d_homozygous, "
                "b_samples, b_reference, dba2j_library_1, dba2j_library_2, near_variant_id, bxd_str_id, " + classed + " FROM bxd_variant WHERE chromosome = ? AND position BETWEEN ? AND ?" +
                (" AND (" + variant_condition + ")" if variant_condition else ""), (chromosome, start, end) + tuple(condition_values)):
            indel = kind == "indel"
            row = ["BXD%d" % number, position, shortened(ref), shortened(alt), int(indel), "", "", shownCall(alt, ref, indel), 1, "", symbol or "", int(transcript[7:]) if transcript else 0, exon or 0,
                   DOMAINS.index(domain), FUNCTIONS.index(function), detail or "", 0, "", None if phylop is None else round(phylop, 2), sift or "", rsid or "",
                   "%s|%s|%d|%s" % (motif, unit, copies, repeat) if repeat else ""]
            said = ["found in the sequenced BXD strains, not in the founders' callset: homozygous in %d of %d BXD samples with the D haplotype here, and the reference in %d of %d with the B haplotype "
                    "(Sasani et al. 2022). Only C57BL/6J and DBA/2J are known, so CBy and C3H are blank" % (d_homozygous, d_samples, b_reference, b_samples),
                    "the two DBA/2J libraries of that study: %s, %s" % (library_1, library_2)]
            if row_class:                                                              # database 5.18: what is left in bxd_variant, by class
                carried = "homozygous in %d of %d BXD samples with the D haplotype here, and the reference in %d of %d with the B haplotype (Sasani et al. 2022)" % (d_homozygous, d_samples, b_reference, b_samples)
                said = [{"written differently": "another way to write a change that is already listed (row%s %s): the sequenced BXD strains carry it written like this, %s. The same sequence, so it is not counted as a variant of its own" % (
                             "s" if "," in (rewrites or "") else "", (rewrites or "").replace(",", ", "), carried),
                         "differs from a sure call": "the sequenced BXD strains carry this allele, %s; but within 10 bp the founders' callset is sure of a different one for DBA/2J. One of the two is wrong: not settled, and not counted" % carried,
                         "not compared": "found in the sequenced BXD strains, %s; too many alleles lie at this place to compare it with the founders' callset, so it is not counted" % carried}[row_class],
                        "the two DBA/2J libraries of that study: %s, %s" % (library_1, library_2)]
                row[8] = 0                                                              # kept apart and not counted: not a confident variant in either view
            elif near: said.append("within 10 bp of an indel already listed for DBA/2J: probably the same change, written as the strains carry it")
            if repeat: said.append("changes a tandem repeat of %s, %d copies in GRCm39" % (unit, copies))
            rows.append(row); own_words[row[0]] = "; ".join(said)
            if in_str: in_repeat[row[0]] = in_str
    svs = [svRow(record) for record in database.execute("SELECT " + sv_columns + " FROM structural_variant WHERE chromosome = ? AND start <= ? AND end >= ?", (chromosome, end, start))]
    deletions = [(row[1], row[20], row[22], [FOUNDER_SHORT[i] for i, call in enumerate(row[5:8]) if call == "del"]) for row in svs if row[21] == "DEL"]
    for row in rows:
        inside = ["a %s bp deletion in %s" % (format(length, ","), " and ".join(who)) for first, last, length, who in deletions if who and first <= row[1] <= last]
        if inside: row[17] = "inside " + "; ".join(inside)
    if database.execute("SELECT 1 FROM sqlite_master WHERE name = 'copy_number'").fetchone():          # step 2d's layers (database version 5)
        duplications = database.execute("SELECT start, end, identity FROM segmental_duplication WHERE chromosome = ? AND start <= ? AND end >= ?", (chromosome, end, start)).fetchall()
        runs = database.execute("SELECT start, end, founder, mean_copies FROM copy_number WHERE chromosome = ? AND start <= ? AND end >= ?", (chromosome, end, start)).fetchall()
        for row in rows + svs:
            first, last = row[1], row[20] if row[4] == 2 else row[1]
            said = [row[17]] if row[17] else []
            identity = max([i for s, e, i in duplications if s <= last and e >= first], default=None)
            if identity is not None: said.append("in a segmental duplication of the reference (%d%% identity): short-read calls less reliable" % int(100 * identity))
            copies = ["%s %.1f" % ({"H": "C3H", "D": "D2"}[who], value) for s, e, who, value in runs if s <= last and e >= first]
            if copies: said.append("copy number " + ", ".join(copies) + " (2 is normal)")
            row[17] = "; ".join(said)
    if database.execute("SELECT 1 FROM sqlite_master WHERE name = 'transposon_variant'").fetchone():    # step 2f: the family of a structural variant that is a transposon
        families = {}
        for pav, family, founder in database.execute("SELECT pav_id, family, founder FROM transposon_variant WHERE chromosome = ? AND start <= ? AND end >= ? AND pav_id IS NOT NULL", (chromosome, end + 1000, start - 1000)):
            families.setdefault(pav, set()).add(family)
        for row in svs:
            if row[23] in families: row[17] = "; ".join([x for x in [row[17], "transposon: " + ", ".join(sorted(families[row[23]])) + " (Nellaker et al. 2012)"] if x])
    variant_columns_now = [column[1] for column in database.execute("PRAGMA table_info(variant)")]
    if "grcm39_differs" in variant_columns_now:                                         # database 5.3 (steps 6 and 6c): GRCm39 carries other bases here; 5.5 (step 2k): the BXD colony's C57BL/6J
        colony_column = "bxd_colony_c57bl6j" if "bxd_colony_c57bl6j" in variant_columns_now else "NULL"
        flagged = {variant: (differs, base, source, colony) for variant, differs, base, source, colony in database.execute(
            "SELECT id, grcm39_differs, grcm39_base, grcm39_source, %s FROM variant WHERE chromosome = ? AND position BETWEEN ? AND ? AND (grcm39_differs = 1 OR %s IS NOT NULL)" % (colony_column, colony_column),
            (chromosome, start, end))}
        for row in rows:
            if row[0] not in flagged: continue
            differs, base, source, colony = flagged[row[0]]
            said = []
            if differs:
                where = "Broad's C57BL/6J contigs" if "AEKQ02" in (source or "") else (source or "").split(": ")[-1]
                said.append("GRCm39 carries %s here, not mm10's %s (GRCm39 took this stretch from %s, %s)" % (base, row[2], where, (source or "").split(":")[0]))
            if colony == "mm10's base": said.append("the BXD colony's C57BL/6J carries mm10's base: a mutation of the C57BL/6J lineage")
            elif colony == "other base": said.append("the BXD colony's C57BL/6J carries the other base: mm10's base is private to the reference mouse, or an error of mm10")
            elif colony == "unclear": said.append("the BXD colony's C57BL/6J: unclear call")
            row[17] = "; ".join([x for x in [row[17]] + said if x])
    if "repeat_class" in variant_columns_now:                                         # database 5.7 (step 2m): tandem repeats, for the page's Type and Motif filters
        words = {"STR": "an STR (short tandem repeat: a unit of 1 to 6 bp)", "VNTR": "a VNTR (variable number tandem repeat: a unit of 7 bp or more)"}   # the terms of Maksimov et al. 2023 (Rob, 13 Dec 2026)
        repeats = {variant: (unit, copies, motif, kind) for variant, unit, copies, motif, kind in database.execute(
            "SELECT id, repeat_unit, repeat_copies, repeat_motif, repeat_class FROM variant WHERE chromosome = ? AND position BETWEEN ? AND ? AND repeat_class IS NOT NULL", (chromosome, start, end))}
        for row in rows:
            if row[0] not in repeats: continue
            unit, copies, motif, kind = repeats[row[0]]
            row[21] = "%s|%s|%d|%s" % (motif, unit, copies, kind)
            row[17] = "; ".join([x for x in [row[17], "changes a tandem repeat of %s, %d copies in GRCm39: %s" % (unit, copies, words[kind])] if x])
        sv_repeats = {"SV%d" % sv: (motif, copies, kind) for sv, motif, copies, kind in database.execute(
            "SELECT id, repeat_motif, repeat_copies, repeat_class FROM structural_variant WHERE chromosome = ? AND start <= ? AND end >= ? AND repeat_class IS NOT NULL", (chromosome, end, start))}
        for row in svs:
            if row[0] not in sv_repeats: continue
            motif, copies, kind = sv_repeats[row[0]]
            row[25] = "%s|%s|%d|%s" % (motif, motif, copies or 0, kind)
            row[17] = "; ".join([x for x in [row[17], "tandem repeat of %s, about %d copies: %s" % (motif, copies or 0, words[kind])] if x])
    if "umhet3_marker" in variant_columns_now:                                          # database 5.15 (step 2r): the founder calls against UM-HET3 animals themselves
        names = {"C": "BALB/cByJ", "H": "C3H/HeJ", "D": "DBA/2J"}
        from_strains = "call_d_source" if "call_d_source" in variant_columns_now else "NULL"       # database 5.17: a DBA/2J call set by the BXD strains is not one filled from the Mouse Genomes Project
        checked = {variant: (filled, marker, judged, discordant, source) for variant, filled, marker, judged, discordant, source in database.execute(
            "SELECT id, filled_founders, umhet3_marker, umhet3_mice_judged, umhet3_discordant, %s FROM variant WHERE chromosome = ? AND position BETWEEN ? AND ? "
            "AND (filled_founders IS NOT NULL OR umhet3_marker IN ('fails', 'masked region'))" % from_strains, (chromosome, start, end))}
        for row in rows:
            if row[0] not in checked: continue
            filled, marker, judged, discordant, source = checked[row[0]]
            said = []
            if filled and source == "BXD strains": filled = "+".join(f for f in filled.split("+") if f != "D")
            if filled: said.append("call of %s filled from the Mouse Genomes Project at a marker that fits 132 UM-HET3 mice" % " and ".join(names[f] for f in filled.split("+")))
            if marker == "fails": said.append("fails in UM-HET3 mice: at odds with the neighboring haplotype in %d%% of %d mice" % (round(100 * (discordant or 0)), judged or 0))
            elif marker == "masked region": said.append("in a region where haplotype calls of UM-HET3 mice are unreliable")
            row[17] = "; ".join([x for x in [row[17]] + said if x])
        long_reads = {"SV%d" % sv: (status, reads) for sv, status, reads in database.execute(
            "SELECT id, long_read_status, long_reads FROM structural_variant WHERE chromosome = ? AND start <= ? AND end >= ? AND long_read_status IS NOT NULL "
            "AND long_read_status != 'no read'", (chromosome, end, start))}
        for row in svs:
            if row[0] not in long_reads: continue
            status, reads = long_reads[row[0]]
            row[17] = "; ".join([x for x in [row[17], "long reads of UM-HET3 animals: %s (reads with the variant/with the reference, by founder: %s)" % (status, reads)] if x])
    if "bxd_strains" in variant_columns_now:                                           # database 5.17 (steps 2u to 2w): what the sequenced BXD strains say about DBA/2J's allele
        counted, words = "homozygous in %d of %d BXD samples with the D haplotype here, and the reference in %d of %d with the B haplotype", {}
        plain = {"neither": "neither the strains with the D haplotype here nor those with B carry it", "mixed reads": "heterozygous in most strains of both haplotypes, as reads from two copies piled together are",
                 "both": "the strains with the B haplotype carry it too, so it is not a difference between B and D", "B": "it is the strains with the B haplotype that carry it",
                 "not in the BXD file": "it is not among the calls of the sequenced BXD strains", "unclear": "it does not follow the haplotypes clearly",
                 "too few strains": "too few strains have a known haplotype and a call here", "another allele here is on D": "another allele at this place follows the D haplotype",
                 "an indel within 10 bp is on D": "an indel within 10 bp follows the D haplotype: probably this change, written otherwise",
                 "D, with heterozygous calls": "it follows the D haplotype, with some heterozygous calls", "D only, mostly heterozygous calls": "only strains with the D haplotype show it, mostly as heterozygous calls"}
        libraries = "dba2j_library_1, dba2j_library_2" if "in_callset" in variant_columns_now else "NULL, NULL"      # database 5.18 (step 2z)
        for variant, verdict, d_samples, d_homozygous, b_samples, b_reference, source, before, call_d, call_b, library_1, library_2 in database.execute(
                "SELECT id, bxd_strains, bxd_d_samples, bxd_d_homozygous, bxd_b_samples, bxd_b_reference, call_d_source, call_before_fill, call_D, call_B, " + libraries + " FROM variant "
                "WHERE chromosome = ? AND position BETWEEN ? AND ? AND bxd_strains IS NOT NULL AND (call_d_source IS NOT NULL OR bxd_strains <> 'D')", (chromosome, start, end)):
            sure_d = call_d != "" and "?" not in call_d and "/" not in call_d
            if source == "BXD strains":
                was = [part[2:] for part in (before or "").split("; ") if part.startswith("D:")]
                said = "call of DBA/2J set by the sequenced BXD strains (Sasani et al. 2022)%s%s" % (": " + counted % (d_homozygous, d_samples, b_reference, b_samples) if d_samples is not None else "",
                                                                                                    "; the founders' callset had: %s" % was[0] if was else "")
                if was and was[0] == "not in the callset":                             # database 5.18: a variant the strains added, now a row of variant
                    said = ("found in the sequenced BXD strains, not in the founders' callset: " + counted % (d_homozygous, d_samples, b_reference, b_samples) + " (Sasani et al. 2022); the two DBA/2J libraries of that study: %s, %s. "
                            "BALB/cByJ and C3H/HeJ have not been read at this place, so CBy and C3H are blank") % (library_1, library_2)
            elif sure_d and (call_d == call_b or verdict not in ("neither", "mixed reads", "both", "B")): continue     # a sure call: said only where the strains do not bear a difference out
            elif call_d == "" and verdict in ("not in the BXD file", "neither"): continue                                # no call, and nothing found: nothing to say
            else: said = "the sequenced BXD strains (Sasani et al. 2022) on DBA/2J's allele: %s" % plain[verdict]
            words[variant] = said
        for row in rows:
            if row[0] in words: row[17] = "; ".join([x for x in [row[17], words[row[0]]] if x])
    if "bxd_str_id" in variant_columns_now:                                            # database 5.10 (step 2n): the BXD STR genotypes of Maksimov et al. 2023
        linked = {variant: rest for variant, *rest in database.execute(
            "SELECT v.id, s.motif, s.c57bl6j_copies, s.dba2j_copies, s.called, s.lengths, s.bxd_specific, s.eva_ss FROM variant v JOIN bxd_str s ON s.id = v.bxd_str_id "
            "WHERE v.chromosome = ? AND v.position BETWEEN ? AND ? AND v.bxd_str_id IS NOT NULL", (chromosome, start, end))}
        for row in rows:
            if row[0] not in linked: continue
            motif, b6, d2, called, lengths, neither, ss = linked[row[0]]
            parents = "C57BL/6J %s copies, DBA/2J %s" % ("?" if b6 is None else b6, "?" if d2 is None else d2)
            said = "a BXD STR (Maksimov et al. 2023, EVA %s): repeat of %s; %s; %d lengths among %d samples called (the founders C57BL/6J and DBA/2J, and 152 BXD strains)" % (ss, motif, parents, lengths, called)
            if neither: said += "; %d BXD %s a BXD-specific allele (a length neither founder carries)" % (neither, "strain carries" if neither == 1 else "strains carry")
            row[17] = "; ".join([x for x in [row[17], said] if x])
    columns_of_str = {column[1] for column in database.execute("PRAGMA table_info(bxd_str)")} if "bxd_str_id" in variant_columns_now else set()
    if "region" in columns_of_str:                                                     # database 5.12 (step 2o): the BXD STRs at which the founders differ and that no
                                                                                       #   founder variant (short or structural) holds, as rows of their own
        sv_spans = [(row[1], row[20]) for row in svs]
        for sid, s0, e0, motif, period, b6, d2, called, lengths, specific, ss, symbol, transcript, region, effect, support, shared in database.execute(
                "SELECT id, start, end, motif, period, c57bl6j_copies, dba2j_copies, called, lengths, bxd_specific, eva_ss, symbol, transcript, region, effect, "
                "exon_support, coding_transcripts FROM bxd_str WHERE chromosome = ? AND start BETWEEN ? AND ? AND c57bl6j_copies <> dba2j_copies "
                "AND id NOT IN (SELECT bxd_str_id FROM variant WHERE bxd_str_id IS NOT NULL AND chromosome = ? AND position BETWEEN ? AND ?)" +
                (" AND (" + variant_condition.replace("domain IN (", "region IN ('Promoter', ").replace("position BETWEEN", "start BETWEEN") + ")" if variant_condition else ""),
                (chromosome, start, end, chromosome, start - 1000, end + 1000) + (tuple(condition_values) if variant_condition else ())):   # a narrowed list: the same
                                                                                       #   condition as the short-read variants', with Promoter beside the exons
            if any(a <= e0 + 10 and b >= s0 - 10 for a, b in sv_spans): continue       # held by a structural variant already
            change = (d2 - b6) * period
            said = ["a BXD STR (Maksimov et al. 2023, EVA %s) not in the founders' callset: only C57BL/6J and DBA/2J are genotyped, so CBy and C3H are blank" % ss,
                    "C57BL/6J %d copies of %s, DBA/2J %d; %d lengths among %d samples called (the founders C57BL/6J and DBA/2J, and 152 BXD strains)" % (b6, motif, d2, lengths, called)]
            if specific: said.append("%d BXD %s a BXD-specific allele (a length neither founder carries)" % (specific, "strain carries" if specific == 1 else "strains carry"))
            if region == "Coding": said.append("is this really a coding exon? support: %s (%s); %s of the gene's coding transcripts include it" % (
                support, {"CCDS": "in the Consensus CDS set", "TSL1": "transcript support level 1", "TSL2": "transcript support level 2", "weak": "transcript support level 3 to 5 or none, or an incomplete model"}[support], shared))
            unit = "(%s)" % motif
            str_row = ["STR%d" % sid, s0, "%s%d" % (unit, b6), "%s%d" % (unit, d2), 1, "", "", "%+d" % change, 1, "", symbol or "", int(transcript[7:]) if transcript else 0, 0,
                       DOMAINS.index(region), FUNCTIONS.index(effect) if effect else 0, "%s%d to %s%d, %+d bp (DBA/2J against C57BL/6J)" % (unit, b6, unit, d2, change), 0,
                       "; ".join(said), None, "", "", "%s|%s|%d|%s" % (motif, motif, b6, "STR" if period <= 6 else "VNTR")]
            rows.append(str_row)
            rows = [row for row in rows if in_repeat.get(row[0]) != sid]               # the repeat has its own row, so an allele of bxd_variant inside it is not listed twice (database 5.17)
    for row in rows:                                                                   # a row of bxd_variant: its own words first
        if row[0] in own_words: row[17] = "; ".join([x for x in [own_words[row[0]], row[17]] if x])
    return sorted(rows + svs, key=sortKey)
