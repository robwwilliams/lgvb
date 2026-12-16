#
# 3b_cut_locus_figures.py - Step 3b of the UM-HET3 & BXD Variant Browser: the panels of each Vita locus, cut from three Extended Data figures
#
# Written by Claude (Opus 5.5) for Rob Williams, 8 December 2026. Rob: "There are three extended figures that can be 'cut apart' by locus",
# and "Yes, cut them."
#   - Source: Arends et al. 2026, Nature 654:437 (doi 10.1038/s41586-026-10407-9), CC BY 4.0, as published: papers/Arends_2026_Nature_VitaSomaLoci.pdf,
#     pages 25 to 27, Extended Data Figs 2 (actuarial effects of genotypes), 3 (of haplotypes) and 4 (mortality rate differences by parent of origin).
#   - Blocks meet just above the next locus's panel titles, and the panel letters are left out of the cut panels: a letter sits level with
#     the axis titles of the block above it, so an edge at the letter cut those titles off (52 of 86 panels lost some in version 18.2).
#   - Each page is a grid: three columns of loci, one block of panels per locus. Each block starts with a bold panel letter (a, b, ...,
#     ab; on Fig. 3 two rows, p1 and p2) beside panels titled with the locus's name (real text in the PDF). A block runs from its letter
#     down to the next block's letter in the same column, and across to the next column's letters. The last block of a column is as tall
#     as the column's other blocks.
#   - Each block is saved twice: as a PNG at 200 dpi (figures/<locus>_ED<n>.png), the page's thumbnail, and as an SVG (.svg), shown when
#     the thumbnail is clicked, sharp at any size (Rob: "Do we want to have the full size images be svgs so that they do not pixelate?").
#     For the SVG, a copy of the page loses every word that touches the area outside the block and every drawing that lies wholly in
#     it (PyMuPDF's redaction), and is cropped to the block; without that, each SVG would carry the whole page (2 to 5 MB). Drawings that
#     only reach outside are kept: a confidence band can run past its panel, hidden by the panel's clip (Vita1a Males, D, Fig. 3).
#   - D is drawn darker than published, #94652b in place of the pale tans #deb887, #deb8a0 (Fig. 3) and #d5ae81 (Fig. 4), which can
#     hardly be seen on screen (Rob, 8 December 2026: "the D haplotype lines and error bands are WAY to subtle"; "Your darker is fine").
#   - Fig. 4's black frames, ticks and zero lines are thinned from 0.665 to 0.2 pt, nearer Figs 2 and 3 (0.1 to 0.3 pt); its type is
#     left as published, as each glyph's place is fixed in the SVG (Rob: "too heavy compared to the other two figure types").
#   - The PNG thumbnails are drawn from the SVGs (cairosvg), so they show the same colors.
#
# Inputs (in git):  papers/Arends_2026_Nature_VitaSomaLoci.pdf
# Writes (in git):  figures/*.png, and figures_run_info.txt
# Run from the top of the repository:   DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib .venv/bin/python -I 3b_cut_locus_figures.py
#                                       (needs pymupdf, and cairosvg with the cairo library)
#

import os, re, statistics, collections, platform
import fitz, cairosvg

PAPER = "papers/Arends_2026_Nature_VitaSomaLoci.pdf"
FOLDER = "figures"
RUN_RECORD = "figures_run_info.txt"
FIGURES = {2: 25, 3: 26, 4: 27}                                                       # Extended Data figure: page of the PDF
DPI, MARGIN = 200, 2                                                                  # points of white kept around a block
LETTER = re.compile(r"^[a-z]{1,2}[12]?$")                                               # panel letters: a, b, ..., ab, p1, p2
LOCUS = re.compile(r"\b(Vita[0-9X]+[a-z])\b")
DARKER_D, PALE_D = "#94652b", ("#deb887", "#deb8a0", "#d5ae81")


def spans(page):
    for block in page.get_text("dict")["blocks"]:
        for line in block.get("lines", []):
            for span in line["spans"]: yield span


def blocks(page):                                                                      # locus: its rectangle on the page, from the panel letters
    titles = [(LOCUS.search(s["text"]).group(1), fitz.Rect(s["bbox"])) for s in spans(page) if "Bold" in s["font"] and LOCUS.search(s["text"])]
    letters = [fitz.Rect(s["bbox"]) for s in spans(page) if "Bold" in s["font"] and LETTER.match(s["text"].strip()) and s["size"] < 6]       # not the journal's own bold text
    corner = {}                                                                        # locus: the top-left corner of its block
    for letter in letters:                                                             # a letter belongs to the nearest title to its right, at about its height
        near = [(title.x0 - letter.x0, locus) for locus, title in titles if 0 < title.x0 - letter.x0 < 90 and abs(title.y0 - letter.y0) < 12]
        if not near: continue
        locus = min(near)[1]
        x, y = corner.get(locus, (letter.x0, letter.y0))
        corner[locus] = (min(x, letter.x0), min(y, letter.y0))
    first_title = {}
    for locus, title in titles: first_title[locus] = (min(first_title.get(locus, (title.x0, title.y0))[0], title.x0), min(first_title.get(locus, (title.x0, title.y0))[1], title.y0))
    dx = statistics.median(first_title[l][0] - corner[l][0] for l in corner); dy = statistics.median(first_title[l][1] - corner[l][1] for l in corner)
    for locus in set(first_title) - set(corner):                                       # titles but no letter as text (Vita6a on Fig. 3): the page's usual offset
        corner[locus] = (first_title[locus][0] - dx, first_title[locus][1] - dy)
    for locus in corner:                                                               # blocks meet at the titles: a letter sits level with the axis titles of the block above
        corner[locus] = (corner[locus][0], first_title[locus][1])
    body = [fitz.Rect(s["bbox"]) for s in spans(page) if s["size"] >= 6]                 # the paper's own text: no block runs into it
    edges = []
    for x in sorted(x for x, _ in corner.values()):
        if not edges or x - edges[-1] > page.rect.width / 6: edges.append(x)
    by_column = collections.defaultdict(list)
    for locus, (x, y) in corner.items():
        by_column[max(i for i, edge in enumerate(edges) if x >= edge - 2)].append((y, locus))
    cut = {}
    for column, entries in by_column.items():
        entries.sort()
        left = edges[column] - MARGIN
        right = edges[column + 1] - MARGIN if column + 1 < len(edges) else page.rect.width - 15
        heights = [entries[i + 1][0] - entries[i][0] for i in range(len(entries) - 1)]
        for i, (y, locus) in enumerate(entries):
            bottom = entries[i + 1][0] - 0.5 if i + 1 < len(entries) else y + statistics.median(heights) - 0.5   # the axis titles end about 2.5 points above the next titles
            below = [r.y0 for r in body if r.y0 > y + 5 and r.x1 > left and r.x0 < right]
            cut[locus] = fitz.Rect(left, y - 1, right, min([bottom, page.rect.height - 25] + [b - MARGIN for b in below]))
    words = [fitz.Rect(s["bbox"]) for s in spans(page) if s["text"].strip() and not LOCUS.search(s["text"])
             and not ("Bold" in s["font"] and (LETTER.match(s["text"].strip()) or s["text"].strip() in ("L1", "L2")))]   # not the next block's letter or titles
    for locus, rect in cut.items():                                                    # a block reaches down to the words that begin inside it: on Fig. 3 the
        ends = [w.y1 for w in words if rect.y0 <= w.y0 < rect.y1 and w.x0 >= rect.x0 - 1 and w.x1 <= rect.x1 + 1]   # axis titles overlap the next titles in height
        if ends: rect.y1 = max(rect.y1, max(ends) + 0.3)
        starts = [w.y0 for w in words if w.y0 < rect.y0 < w.y1 - 0.5 and w.x0 >= rect.x0 - 1 and w.x1 <= rect.x1 + 1]   # and up to a word that crosses its top:
        if starts: rect.y0 = min(rect.y0, min(starts) - 0.3)                           # Fig. 4's y-axis label rises above its panels
    return cut


def svgOf(document, number, rect):                                                    # the block alone, as SVG
    copy = fitz.open(); copy.insert_pdf(document, from_page=number - 1, to_page=number - 1); page = copy[0]
    width, height = page.rect.width, page.rect.height
    for outside in (fitz.Rect(0, 0, width, rect.y0), fitz.Rect(0, rect.y1, width, height), fitz.Rect(0, rect.y0, rect.x0, rect.y1), fitz.Rect(rect.x1, rect.y0, width, rect.y1)):
        if not outside.is_empty: page.add_redact_annot(outside, fill=False)
    page.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE, graphics=fitz.PDF_REDACT_LINE_ART_REMOVE_IF_COVERED, text=fitz.PDF_REDACT_TEXT_REMOVE)
    page.set_cropbox(rect)
    svg = page.get_svg_image(text_as_path=False)
    for pale in PALE_D: svg = svg.replace(pale, DARKER_D)
    svg = re.sub(r'(<text [^>]*font-weight="bold"[^>]*>)(.*?)(</text>)', lambda m: m.group(1) + re.sub(r'<tspan [^>]*>\s*(?:[a-z]{1,2}[12]?|L[12])\s*</tspan>', "", m.group(2)) + m.group(3),
                 svg, flags=re.S)                                                      # the panel letters (a, b1, L2), taken out of the SVG: deleting them in the PDF
                                                                                       # took the "%]" of the y-axis label beside them
    if number == FIGURES[4]:                                                           # Fig. 4's black lines (0.665 pt) are 2 to 7 times Fig. 2's; thinned to match its look
        svg = re.sub(r'stroke-width="\.665"([^>]*stroke="#000000")', r'stroke-width=".2"\1', svg)
    longest = 1.2 * max(rect.width, rect.height)                                      # the journal page's own rules cross many blocks: no straight line in a block is this long
    svg = re.sub(r'<path [^>]*d="M0 0[HV](-?[0-9.]+)"/>\n?', lambda m: "" if abs(float(m.group(1))) > longest else m.group(0), svg)
    svg = svg                                                                           # opened alone, it fills the window at its own proportions (Rob: "they are tiny")
    return re.sub(r'<svg ([^>]*?)width="[0-9.]+" height="[0-9.]+"', r'<svg \1width="100%" height="100%" preserveAspectRatio="xMidYMin meet"', svg, count=1)


def build():
    os.makedirs(FOLDER, exist_ok=True)
    document = fitz.open(PAPER)
    lines = ["Run record of 3b_cut_locus_figures.py", "source: Arends et al. 2026, Nature 654:437, Extended Data Figs 2-4, CC BY 4.0 (" + PAPER + ")",
             "python: %s, pymupdf %s, on %s" % (platform.python_version(), fitz.VersionBind, platform.platform()), "dpi: %d" % DPI, ""]
    for figure, number in FIGURES.items():
        page = document[number - 1]
        assert ("Extended Data Fig. %d |" % figure) in page.get_text(), (figure, number)
        cut = blocks(page)
        for locus, rect in sorted(cut.items()):
            svg = svgOf(document, number, rect)
            with open(os.path.join(FOLDER, "%s_ED%d.svg" % (locus, figure)), "w", encoding="utf-8") as handle: handle.write(svg)
            cairosvg.svg2png(bytestring=svg.encode("utf-8"), write_to=os.path.join(FOLDER, "%s_ED%d.png" % (locus, figure)),
                             output_width=round(rect.width * DPI / 72), background_color="white")
        lines.append("Extended Data Fig. %d (page %d): %d loci cut: %s" % (figure, number, len(cut), " ".join(sorted(cut, key=lambda name: (len(name), name)))))
    with open(RUN_RECORD, "w", encoding="utf-8") as handle: handle.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__": build()
