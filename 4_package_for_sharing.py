#
# 4_package_for_sharing.py - Step 4 of the UM-HET3 & BXD Variant Browser: one ZIP that can be sent by e-mail
#
# Written by Claude (Fable 5.2) for Rob Williams, 7 December 2026, after Gmail refused the first package ("This message was blocked because
# its content presents a potential security issue"). Gmail blocks attachments that hold .js files, also inside a ZIP.
#   - The page in the repository is index.html. It loads data/loci.js, and one data/<locus>.js when a locus is chosen.
#   - The package holds the same page as one file with the data inside it:
#       each locus as a block of JSON (<script type="application/json" id="data-<locus>">), which the page reads when that locus is chosen;
#       the list of loci as the page's last script, in place of <script src="data/loci.js">, and the list of genes in place of <script src="data/genes.js">.
#   - With the page go the README, the two tables, the run record of the database, and the code (in code/).
#   - Check: no file of the package has an extension that Gmail blocks.
#
# Inputs (in git):      index.html, data/*.js, README.md, the tables and the scripts
# Writes (not in git):  data/local/share/<PACKAGE>.zip
# Run from the top of the repository:   python3 4_package_for_sharing.py
#

import json, os, zipfile

BROWSER_FOLDER = "."
SHARE = "data/local/share"
PACKAGE = "LGVB_Mouse_UMHET3_BXD_13Dec2026_v23.46"                                 # Rob's convention: topic, date as DDMonYYYY, version
ONE_FILE_PAGE = "LGVB_Mouse_UMHET3_BXD.html"                                         # version 23.38: LGVB, the Locus & Genome Variant Browser (Rob)
README_IN_PACKAGE = "README_" + PACKAGE.rsplit("_", 1)[1] + ".md"                    # README_v11.md: the version in the name, as Rob names his copies
BESIDE_THE_PAGE = ["START_HERE.txt", "README.md", "curator_notes.tsv", "curated_structural_variants.tsv", "locus_summary.tsv", "haplotype_blocks.tsv", "haplotype_block_summary.tsv", "loci_mm10.txt", "bxd_loci_draft_mm10.txt", "bxd_inversions.tsv", "effective_haplotypes_by_locus.txt", "build_run_info.txt",
                   "structural_variants_run_info.txt", "impact_scores_run_info.txt", "copy_number_run_info.txt", "figures_run_info.txt", "transposon_variants_run_info.txt", "grcm39_lift_run_info.txt", "grcm39_lift_checks_run_info.txt",
                   "inversions_run_info.txt", "variant_ids_run_info.txt", "b6j_private_run_info.txt", "grcm39_sources_run_info.txt", "mit_microsatellites_run_info.txt", "colony_c57bl6j_run_info.txt", "tandem_repeats_run_info.txt", "bxd_strs_run_info.txt", "bxd_str_annotation_run_info.txt", "aging_genes_run_info.txt"]   # version 23.8: the run records of steps 2g-2j and 6c
CODE = ["1_filter_vcf.sh", "filter_vcf.awk", "2_build_database.py", "2b_add_structural_variants.py", "2c_add_impact_scores.py", "2d_add_copy_number_and_duplications.py", "2e_haplotype_blocks.py", "2f_add_transposon_variants.py", "2g_add_inversions.py", "2h_add_variant_ids.py", "2i_flag_b6j_private.py", "2j_add_mit_microsatellites.py", "2k_add_colony_c57bl6j.py", "2l_add_aging_genes.py", "2m_add_tandem_repeats.py", "2n_add_bxd_strs.py", "2o_annotate_bxd_strs.py",
        "6_lift_to_grcm39.py", "6b_check_grcm39_lift.py", "6c_grcm39_sources.py", "3_export_for_browser.py", "3b_cut_locus_figures.py", "4_package_for_sharing.py", "5_serve.py",
        "browser_rows.py"]
LOCI_TAG = '<script src="data/loci.js"></script>'
GENES_TAG = '<script src="data/genes.js"></script>'
# "File types blocked by Gmail", support.google.com/mail/answer/6590, read 7 December 2026
BLOCKED_BY_GMAIL = (".ade .adp .apk .appx .appxbundle .bat .cab .chm .cmd .com .cpl .diagcab .diagcfg .diagpkg .dll .dmg .ex .ex_ .exe .hta .img .ins .iso .isp .jar "
                    ".jnlp .js .jse .lib .lnk .mde .mjs .msc .msi .msix .msixbundle .msp .mst .nsh .pif .ps1 .scr .sct .shb .sys .vb .vbe .vbs .vhd .vxd .wsc .wsf .wsh .xll").split()


def read(name):
    with open(os.path.join(BROWSER_FOLDER, name), encoding="utf-8") as handle: return handle.read()

def jsonInsideCall(text, call):                                                        # 'UMHET3_VIEWER.addLocus({...});' gives '{...}'
    text = text.strip()
    assert text.startswith(call + "(") and text.endswith(");"), call
    return text[len(call) + 1:-2]

def safeInsideHtml(json_text):                                                         # "</" would end a script block early; "<\/" is the same JSON
    return json_text.replace("</", "<\\/")


### Step 1: the list of loci, and the data of each locus
loci_json = jsonInsideCall(read("data/loci.js"), "UMHET3_VIEWER.setLoci")
locus_names = [locus["name"] for locus in json.loads(loci_json)["loci"]]
blocks = []
for name in locus_names:
    locus_json = jsonInsideCall(read("data/%s.js" % name), "UMHET3_VIEWER.addLocus")
    assert json.loads(locus_json)["name"] == name
    blocks.append('<script type="application/json" id="data-%s">%s</script>' % (name, safeInsideHtml(locus_json)))

### Step 2: the page as one file
page = read("index.html")
assert page.count(LOCI_TAG) == 1 and page.count(GENES_TAG) == 1
README_LINK = 'var README_FILE = "README.md";'
assert page.count(README_LINK) == 1
page = page.replace(README_LINK, 'var README_FILE = "%s";' % README_IN_PACKAGE)                   # the README beside the page is named by its version
page = page.replace(GENES_TAG, "<script>" + safeInsideHtml(read("data/genes.js").strip()) + "</script>")
AGING_TAG = '<script src="data/aging.js"></script>'                                                     # version 23.12: HAGR aging genes, inside the page too
assert AGING_TAG in page
page = page.replace(AGING_TAG, "<script>" + safeInsideHtml(read("data/aging.js").strip()) + "</script>")           # the list of every gene, inside the page too
one_file_page = page.replace(LOCI_TAG, "\n".join(blocks) + "\n<script>UMHET3_VIEWER.setLoci(" + safeInsideHtml(loci_json) + ");</script>")

### Step 3: the ZIP
os.makedirs(SHARE, exist_ok=True)
archive = os.path.join(SHARE, PACKAGE + ".zip")
with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as package:
    package.writestr(PACKAGE + "/" + ONE_FILE_PAGE, one_file_page)
    for name in BESIDE_THE_PAGE: package.write(os.path.join(BROWSER_FOLDER, name), PACKAGE + "/" + (README_IN_PACKAGE if name == "README.md" else name))
    for name in CODE: package.write(os.path.join(BROWSER_FOLDER, name), PACKAGE + "/code/" + name)
    for name in sorted(os.listdir(os.path.join(BROWSER_FOLDER, "figures"))):           # the panels of each Vita locus (step 3b), beside the page
        package.write(os.path.join(BROWSER_FOLDER, "figures", name), PACKAGE + "/figures/" + name)

### Step 4: the checks
with open(os.path.join(BROWSER_FOLDER, "START_HERE.txt"), encoding="utf-8") as handle: steps = handle.read()
assert ONE_FILE_PAGE in steps and README_IN_PACKAGE in steps, "START_HERE.txt must name " + ONE_FILE_PAGE + " and " + README_IN_PACKAGE
with zipfile.ZipFile(archive) as package:
    assert package.testzip() is None
    names = package.namelist()
    blocked = [name for name in names if os.path.splitext(name)[1].lower() in BLOCKED_BY_GMAIL]
    assert not blocked, blocked
    kept = json.loads(package.read(PACKAGE + "/" + ONE_FILE_PAGE).decode("utf-8").split('id="data-%s">' % locus_names[-1], 1)[1].split("</script>", 1)[0])
    assert kept == json.loads(jsonInsideCall(read("data/%s.js" % locus_names[-1]), "UMHET3_VIEWER.addLocus"))      # the last locus comes back out of the page unchanged
print("%s: %d loci in %s (%.1f MB); %d files, none of a type Gmail blocks; %.1f MB zipped" %
      (archive, len(locus_names), ONE_FILE_PAGE, len(one_file_page.encode("utf-8")) / 1e6, len(names), os.path.getsize(archive) / 1e6))
