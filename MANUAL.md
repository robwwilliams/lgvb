# Locus & Genome Variant Browser (LGVB): Mouse UM-HET3 and BXD Families

**Version 23.46 of 13Dec2026.** Written by Fable 5.2 and Opus 5.5 for Rob Williams (labwilliams@gmail.com). Please treat data here as claims to validate prior to publication: the section *Checks you can run yourself*, below, gives some recommended methods to verify variants.

## Quick start

`START_HERE.txt`, in the package, has these steps in plain text.

**A. The quick way: nothing to install.**

1. Unzip the package.
2. Double-click `LGVB_Mouse_UMHET3_BXD.html`.

The page opens in your browser and covers 94 loci: the 59 of UM-HET3 mice and 35 draft loci of the BXD family. Nothing leaves your computer.

**B. The full way: every variant of any gene or region.** This needs the database, which is too large for e-mail (`UMHET3_founder_variants_sqlite_12Dec2026_v5.5_mm10.zip`, 589 MB; Rob sends a link), and Python 3.

1. Unzip the database. You get one file, `UMHET3_founder_variants_v5.12_mm10.sqlite`.
2. Move that file into the package's folder, beside `LGVB_Mouse_UMHET3_BXD.html`.
3. Open Terminal. On a Mac it is in Applications, Utilities.
4. Type `cd` and a space, drag the package's folder onto the Terminal window, and press Return.
5. Type `python3 code/5_serve.py` and press Return. After a few seconds it prints four lines; the last begins `open:      http://127.0.0.1:8765/`.
6. Open `http://127.0.0.1:8765/` in your browser. The line under the page's title should end "The database is behind this page ...".
7. To stop, press Ctrl-C in the Terminal window, or close it.

If the program stops while the page is open, the page cannot fetch new loci or genes. It then says so in a red box under the Selection tools; start the program again and click **Go**.

- **Python 3 on a Mac:** the first time, macOS may offer to install its "command line developer tools". Accept, wait, and repeat step 5.
- **On Windows:** install Python 3 from python.org and type `py code\5_serve.py` in step 5. This has not been tested on Windows.
- **If step 5 says the database was not found,** check step 2. **If it says it could not listen,** the Variant Browser is already running: go to step 6.

## What it is

A UM-HET3 mouse gets one chromosome from its mother, BALB/cByJ (Cby or C) or C57BL/6J (B6 or B), and one from its father, C3H/HeJ (C3H or H) or DBA/2J (D2 or D). This package shows which founders carry which alleles at the 29 *Vita* and 30 *Soma* loci of Arends et al. 2026 (*Nature* 654:437), using the founder sequence of that paper's Supplementary Table 17.

It is meant to answer two questions at each locus:

- **Which variants could be causal?** The table lists each variant with its gene, exon, amino-acid change and the allele of each founder.
- **How many haplotypes really segregate?** Where two founders share a haplotype, fewer than four genotypes can be told apart, and a test at that place has fewer degrees of freedom.

A second view, chosen in the Family menu, shows the same loci as the BXD family sees them: only C57BL/6J and DBA/2J, and only what differs between them.

## To open it

Unzip the package and double-click `LGVB_Mouse_UMHET3_BXD.html`.

- **Nothing to install.** The page and its data are one file. It needs no server and no internet connection. Only the transcript links go out, to Ensembl's archive.
- **Nothing leaves your computer.**
- **Tested** in Firefox (opened from the file) and in a Chromium browser (through a local server): all 66 loci open in both views. Not yet tested in Safari.
- **In the repository** the same page is `index.html`, with its data in `data/`.

## Reading the page

### The strip

The strip at the top covers the locus's 1.5-LOD interval, cut into bins of 100 kb.

- **UM-HET3 LOD, four thin bands** (version 22.5): the LOD of the UM-HET3 scans of Arends et al. 2026 (Supplementary Table 9), for both sexes, males, females and the sex interaction (G×Sex). Each marker's value is its largest LOD over the 72 T-ages, the same measure as Table 1's Peak LOD. Blue runs from near white (0) to dark navy (8 or more) on one scale for every locus, so loci can be compared by eye. Between markers, about 3 Mb apart, the color is blended in a straight line; ticks under the bands mark the markers. Point at a band to read the four values the colors show at that place, and the one or two markers they come from, with each marker's LODs and T-ages (version 22.7). Table 9 gives LOD only at markers, so a value between two markers is a straight-line estimate for display, not a new scan. The bands show whether a peak is a narrow spike or a broad plateau. They show the scans as published, genotypes and all. Over the bands, the values also appear beside the cursor (version 22.6).
- **BXD bands, in the BXD view** (version 22.6): three thin bands from Rob Williams's BXD maps (robwwilliams/BxDLifeSpan): chow and high fat (strain and F1 means) and genotype × diet (G×Diet, individual BXD and F1 mice). The color is the size of the signed −log10 *P*, the largest over markers and T-ages in each 200 kb, on the same blue scale; pointing at a band gives the sign (which allele lives longer; for G×Diet, on which diet D − B is larger). Where a 200 kb bin has no BXD marker, because B6 and D2 are alike there, it takes the nearest marker's value within 2 Mb.
- **Four rows, one per founder.** Founders drawn in the same color in a bin share a haplotype there. Two founders share a haplotype if they differ at no more than 20 confident SNPs in the bin.
- **Mother's alleles differ, Father's alleles differ.** The darker the bin, the more SNPs differ between C and B (mother) or between H and D (father).
- **Genotypes told apart.** How many of the four genotypes (CH, BH, CD, BD) can be told apart in the bin: 1 (pale) to 4 (dark). The degrees of freedom of a test there are that number minus 1.
- **The triangle** marks the peak. Point at a bin to read it; click to list the megabase around it, or drag across the strip to list any stretch of it (version 23.3).
- **The ruler** (version 23.3), along the bottom, follows the zoom. Long, labeled ticks fall on a 1, 2, 5 × 10ⁿ ladder at least 200 pixels apart, short ticks at a tenth, fifth or half of that, after the rule of JBrowse 2. Across 5 Mb on a wide screen that gives a long tick at each whole Mb and a short one every 100 kb. Labels are in Mb with only the decimals the step needs, and in bp with commas once the step is below 1 kb.
- **A blank bin** has fewer than three variant records. All four founders may be alike there, or the place may not have been sequenced well.

The founder colors are those of Fig. 2f of the paper: C teal, B purple, H magenta, D orange.

### The window and the detail strip (version 23.3)

*Mb, from and to* set the window: the stretch the table lists, framed on the strip.

- **Typing.** Each box takes Mb (148.35) or bp (148350000); a number over 1,000 is read as bp. The table follows as you type. The arrows step by about a tenth of the window.
- **Go, or Enter in a box,** acts on the box changed last: the gene box, or the window. For the window it lists every variant: from the page near a peak, else from the database behind the page, which sends the window with some of each side. Before version 23.3, Go read only the gene box, so after a window was typed it went back to the gene.
- **The gene box** also takes a region in bp with commas, as JBrowse writes it (`4:148,348,611..148,358,611`), or in kb (`4:148348-148358 kb`). A region the page already holds becomes the window.
- **The detail strip** appears under the strip when the window is less than 80% of the locus. It draws the window, at least 100 bp wide, with its own ruler:
  - **Genes**, in two lanes, with an arrow for the strand; the gene gone to in gold.
  - **A row for each founder,** with a tick for each variant the table lists where that founder's allele differs from B6, the reference, in the founder's color; gray where the call is uncertain. Founders that share a haplotype have the same ticks. B6's row is empty, except that at base level it shows the reference base. Structural variants are pale bars under the SNPs.
  - **At base level** (9 pixels or more per base) the bases of SNPs are written in the boxes.
  - **Point** at a tick to read the variant; **click** to find its row in the table. **Drag** across either strip to zoom; the buttons move by half the window, show its middle third, or three times as much.
- **The detail strip shows what the table lists,** filters and all. Where the page holds only coding, splice-site and UTR variants, its heading says so.

### The table

| Column | What it holds |
|---|---|
| (left-most) | The row's number in the table, and a box to pick the row: see *Picking rows*, below |
| Chr, Mb | Position on mm10, in megabases to six decimals, which is exact to the base pair |
| Variant ID | A short variant's rs number, from the European Variation Archive (EVA), linked to EVA's page. A structural variant's archive ID (esv..., nsv...) where an archived variant of the same type lies at the same place, linked to Ensembl's archive; otherwise, in gray, its ID in the long-read callset of Ferraj et al. 2023, which names the GRCm39 position, type and length. Empty where EVA has no variant with the same alleles. Database version 5.2 |
| Type | SNP or indel |
| Gene, Transcript, Exon | From Ensembl release 102. The transcript links to Ensembl's GRCm38 archive |
| Strand | Hidden at first. The strand of the gene, + or −, which its transcripts share. In a long region it tells at a glance which way each gene reads |
| Domain | Coding, Splice site, 5' UTR, 3' UTR, Noncoding exon, Intron or Intergenic |
| Function | Nonsynonymous, Synonymous, Stop gained, Stop lost, Start lost, Frameshift, In-frame insertion or deletion, Splice donor or acceptor |
| Seq Specs | Amino-acid change, codon change (the changed base in capitals) and residue number: `I → V, Ata → Gta, 247` |
| CBy, B6, C3H, D2 | The allele of each founder. An indel is shown as `ref`, or as the bases gained or lost: `+3`, `-5` |
| Pattern | Which founders carry the other allele: "DBA/2J alone", "C=H \| B=D" |
| Alleles differ | Hidden at first. The pairs of founders whose alleles differ: C vs B (the mother's contrast in UM-HET3), H vs D (the father's), B vs D (the BXD family's) |
| Flags | Automatic remarks: why a call is uncertain ("heterozygous in D2", "few reads in CBy"); C57BL/6NJ carries another allele than the reference |
| Notes | Yours. Click and type. Notes are saved in your own browser as you type, and go into the CSV. They are not shared with anyone |
| Index | The variant's number among all 10,614,401 variants of the database (`variant.id`) |

- **Hidden columns.** Position (bp), Reference, Other allele and Strand are hidden at first. "Choose and order columns" turns any column on or off.
- **Column order.** The founders' genotypes come before the long text, so they stay in view: Seq Specs, Flags, Curator's note and Notes are at the right. In "Choose and order columns", read down the left column, then the right: that is the table's order from left to right. ↑ moves a column left and ↓ right; "Default columns and order" puts both back. The choice is kept in your browser.
- **Long cells.** Seq Specs, Flags and Curator's note show about 30 characters, then "…". Hover to read the whole text; click the cell to open it in place, where its text can be selected and copied, and click again to close it. Export to CSV always has the whole text.
- **Which variants are listed.** Along the whole interval: coding, splice-site and UTR variants. Within 0.25 Mb of the peak: every variant. The database holds all of them.
- **Cell colors.** Pale gray is the same allele as B6, blue is the other allele, sand is a third allele. "Color cells by base" colors A, C, G and T instead. Both sets were checked under three simulated kinds of color blindness.
- **Uncertain calls.** A row with an uncertain call is hidden, with one exception: coding indels and stop codons gained or lost are shown, in gray, because real ones often fail the rule (see *Limits*, below). Flags says why each is uncertain. "Uncertain calls" can show all such rows or hide all.

### Going to a gene

Type a gene's symbol in "Go to a gene" and press Enter, or click Go. The page finds the gene in any of its loci, switches to that locus, and lists the gene and 0.1 Mb on each side. A small menu beside the box changes that flank, from 0 to 1 Mb. It works the same in the UM-HET3 and the BXD view. Capitals do not matter.

- **A line above the table says what was found:** where the gene is, which loci hold it, and what is listed.
- **The gene's own rows are marked** in the Gene column, and the page scrolls to them. The rows around them belong to its neighbors within the flank. "List only those" hides the neighbors.
- **Which locus.** If several loci hold the gene, the page takes one that lists every variant there (within 0.25 Mb of its peak) if there is one. So *Atp6v1h* opens in the draft BXD locus on Chr 1, with all 1,212 variants around it, in either view.
- **Away from a peak, only coding, splice-site and UTR variants are listed.** *Mtor*, for example, opens in *Vita4b* with 115 such variants (97 of them differ between B6 and D2). Its introns and flanks are in the database, not on the page.
- **A gene outside every locus** is not on this page. The page says where it lies. All 53,795 genes of Ensembl release 102 are known to it by name.
- **Reset** puts every filter back to how the page opens. The family, the locus, the columns, your notes and your picked rows stay.
- **An rs number or archive ID works in the same box:** type `rs32645812` (the peak marker of *Vita1b*) or `esv951675` (a 1.3 kb deletion in *Col19a1* carried by C3H/HeJ and DBA/2J) and press Enter. The page goes to the variant, picks its row and scrolls to it. Without the database behind the page, it finds only the variants of the loci it holds.

### Picking rows

The left-most column numbers the rows and holds a box for each.

- **Click a box** to pick that row alone; click it again to clear it.
- **Drag down (or up) the boxes** to pick a run of rows in one sweep.
- **Hold Command** (Ctrl on Windows) to add to the rows already picked: Command-click adds or removes one row, Command-drag adds a run. So separate runs can be gathered.
- **Shift-click** picks every row from the last one clicked.
- **The box in the header** picks every row listed, or clears them.
- Picked rows are highlighted in yellow. "Only picked rows" hides the rest, and "Clear picks" clears them all. The count beside it says how many are picked in the table and in all.
- Picks are kept in your browser, like notes, and survive sorting, filters and reloading. The CSV gains a first column, Picked.

### With the database behind the page

The page alone holds the 94 loci, and away from a peak only their coding, splice-site and UTR variants. The database holds all 10,614,401 variants. A small program, `5_serve.py`, puts the database behind the page. The line under the title then says so, and "Go to a gene" works differently:

- **Any gene, anywhere in the genome,** with every variant in it and in the flank: introns and intergenic variants too. *Mtor* with 0.1 Mb on each side then lists 2,690 variants, 692 of them in *Mtor* itself (3,690 in all with uncertain calls shown); the page alone lists 115 there.
- **Any region,** typed in the same box as `4:148.3-148.7` (chromosome, then Mb), up to 100 Mb. A region of 5 Mb or less lists every variant; a larger one, such as `1:0-40`, lists coding, splice-site and UTR variants and every structural variant, as a locus does (version 22.6).
- **The strip, both views, the filters, notes and CSV** work on a gene or region as on a locus. "Variants listed" can still narrow the table to coding, splice-site and UTR variants.
- **The 94 loci stay as they are.** Choose one in the Locus menu to leave the region.

To start it:

- **In the repository:** double-click `start_browser.command`, or run `python3 UMHET3/variant_browser/5_serve.py`, and open `http://127.0.0.1:8765/`.
- **From the package:** put `UMHET3_founder_variants_v5.12_mm10.sqlite` in the package's folder, run `python3 code/5_serve.py`, and open the same address.
- **It needs Python 3 and nothing else.** Macs and Linux usually have it; Windows does not.

What the program does and does not do:

- **It only reads.** It opens the database read-only and changes nothing.
- **It listens on your own computer only** (127.0.0.1), and serves no file outside the page's folder. It is written for one person's computer, not for the open internet. To host it for others, someone who runs web servers should review it first.
- **It records nothing** about what is looked at.
- **It checks itself at the start:** the rows it builds around the peak of *Vita1a* must equal the rows in the page's own data, or it stops.

Checked on 7 December 2026: for all 66 loci, the program's rows and bins around the peak equal the page's own; and with only coding, splice-site and UTR variants listed and uncertain calls hidden, *Mtor* shows 115 variants in both modes.

### Structural variants, from long reads

Version 12 adds 91,031 structural variants (50 bp or more): 49,056 insertions, 41,907 deletions and 68 inversions that BALB/cByJ, C3H/HeJ or DBA/2J carry.

- **Source, with thanks:** Ferraj et al. 2023, *Cell Genomics* 3:100291 ([doi:10.1016/j.xgen.2023.100291](https://doi.org/10.1016/j.xgen.2023.100291)), from Christine Beck's lab. They assembled 20 inbred strains from PacBio long reads, including BALB/cByJ, C3H/HeJ, DBA/2J and C57BL/6NJ, and called structural variants against GRCm39 with PAV. The callset is on Zenodo, record 7644286 ([doi:10.5281/zenodo.7644286](https://doi.org/10.5281/zenodo.7644286)), under CC BY 4.0.
- **Moved to mm10** with UCSC's chain file (`mm39ToMm10.over.chain.gz`). 1,008 of the 92,039 founders' variants (1.1%) could not be moved cleanly and are left out. Ten deletions drawn across the genome land where Ensembl's own assembly map puts them.
- **On the page** they are green rows: Type says deletion, insertion or inversion; the founder columns say `del`, `ins`, `inv` or `ref`; Seq Specs gives the length, the intron, and a tandem repeat when the sequence is one. They are listed along the whole interval, whatever their domain. Type can show them alone, or one kind of them (version 23.5): deletions, insertions, inversions (68 in the database, 67 confident), or transposons (those Nellåker et al. 2012 also found). To find every inversion on a chromosome, type it into the gene box in two halves, as `1:0-100` and `1:100-200`, and choose *SVs: inversions*: a region over 5 Mb lists coding, splice-site and UTR variants and every structural variant.
- **On the strip** a band of ticks marks them, red where one touches an exon or splice site.
- **Short-read rows inside a founder's deletion** say so in Flags, for example "inside a 4,946 bp deletion in CBy and C3H": there the short reads of that founder have nothing to align to.
- **Genotypes** come from one assembled haplotype per strain. A blank cell means that strain's assembly has a gap there.
- **Checked:** the four variants of David Ashbrook's *Atp6v1h* spreadsheet, and three of Flavia Villani's independent DBA/2J calls (214 bp, 3,224 bp and 473 bp), land on the same mm10 positions. C3H/HeJ carries an 8,645 bp insertion in intron 1 of *Pde6b* with identical 535 bp ends, as expected of the Xmv-28 provirus of the rd1 allele (Bowes et al. 1993).
- **Added by hand:** structural variants published elsewhere but missing from the callset, from `curated_structural_variants.tsv`. So far one: a deletion of about 69 kb in C3H/HeJ and DBA/2J that removes *Gal3st2b* (chr1:93.89–93.96 Mb), from Supplementary Figure 4C of Francoeur et al. 2025, with a Curator's Note. Its ID begins `Francoeur2025` in place of a PAV ID, and BALB/cByJ's cell is blank: not studied.

### Copy number and segmental duplications

Version 15 adds two layers from Francoeur et al. 2025 (Christine Beck's lab), whose data are on Zenodo, record 15723435 ([doi:10.5281/zenodo.15723435](https://doi.org/10.5281/zenodo.15723435)), under CC BY 4.0. Both are on GRCm39, moved to mm10 as the structural variants are, and both show in Flags, on any row. In the database: the tables `copy_number` and `segmental_duplication`, and the column `variant.in_duplication`.

- **Segmental duplications of the reference:** stretches of 1 kb or more present in two or more copies at 90% identity or more (SEDEF, on GRCm39), joined into 9,091 regions that cover 141.8 Mb of mm10. Flags says "in a segmental duplication of the reference (98% identity): short-read calls less reliable". Short reads from near-identical copies can be piled onto one place, and in an inbred strain that mix looks like a heterozygous call.
- **An exploratory count, made after seeing the layer:** 6.4% of SNPs (534,817) lie in these regions. Of those, 73% are uncertain, against 15% outside them, and 45% have a heterozygous call in some founder, against 6%. For indels the difference is small (85% uncertain against 75%), as most uncertain indels lie in runs of a single base.
- **Copy number of C3H/HeJ and DBA/2J:** QuicK-mer2 estimates from short reads (the Sanger Mouse Genomes Project's, Lilue et al. 2018), in windows of about 1 kb. A window is a deletion below 1.3 copies and a duplication above 2.7, the authors' cutoffs; 2 is normal. Neighboring windows of the same state are joined into runs, and runs of 3 windows or more are kept (our choice). Flags says, for example, "copy number C3H 0.3, D2 0.3 (2 is normal)". BALB/cByJ was not studied.
- **Read low copy number with care.** C3H/HeJ has 8,241 low runs (69 Mb) and DBA/2J 8,773 (75 Mb), far more than their deletions. The counts use k-mers that are unique in the reference, so a stretch where a strain's sequence differs much from C57BL/6J's also comes out low. A deletion seen by long reads and by low copy number together is well supported; low copy number alone is a hint.
- **Checked:** the *Gal3st2b* deletion, added by hand from the same paper's figure, reads 0.3 copies in both strains.

### Impact scores: phyloP and SIFT

Rob asked for "some new-wave impact score for variants". Versions 13 and 14 add two classic scores as a first layer.

- **phyloP** (column phyloP): conservation among 60 vertebrates, from UCSC for mm10 (`mm10.60way.phyloP60way.bw`; Pollard et al. 2010, *Genome Res* 20:110, [doi:10.1101/gr.097857.109](https://doi.org/10.1101/gr.097857.109)). Positive where a base changed more slowly than neutral DNA over evolution, negative where faster. 2 or more is shown in bold.
  - A SNP takes the value at its base; an indel the mean over the reference bases it changes; a structural variant the highest value within its span (an insertion: the two bases beside it).
  - 7,961,134 of the 10,614,401 short-read variants have a value; the rest lie where the 60 genomes do not align. 60,084 score 2 or more.
  - **Function** now offers "Conserved base (phyloP 2 or more)".
  - **Checked** against UCSC's own phyloP track at 1,500 bases on five chromosomes: correlation 0.9999, median difference 0.035, and 1,498 of the 1,500 on the same side of 2. The downloadable file and the browser's track are two 2014 runs of the same calculation, about 1% apart.
- **SIFT** (column SIFT): whether an amino-acid change is tolerated, judged from how the residue varies among related proteins (Vaser et al. 2016, *Nat Protoc* 11:1, [doi:10.1038/nprot.2015.123](https://doi.org/10.1038/nprot.2015.123)). 0 to 1; 0.05 or less is deleterious, shaded red. "Low confidence" means too few related proteins.
  - From Ensembl release 102, the release of our gene models, read from Ensembl's VEP cache for mouse (`mus_musculus_vep_102_GRCm38`, 1.4 GB, checksum checked) by a short Perl program, since the cache is in Perl's own format.
  - 27,101 of the 28,265 missense variants are scored; 5,569 are deleterious, and 5,908 scores are low confidence. A change gets no score where Ensembl's protein has another amino acid at that residue (297 changes, 1%), where the transcript has no SIFT matrix, or where Ensembl made no prediction.
  - **Function** offers "Deleterious by SIFT (0.05 or less)". In *Vita1a* it lists 13 changes, most of them in *Rp1*.
  - **Checked** against Ensembl's current online annotation for six well-known changes: all six fall on the same side (tolerated or deleterious). The scores differ a little, because Ensembl has rerun SIFT since release 102. The known loss-of-function changes, *Tlr4* P712H, *Tyrp1* C110Y and the *Tyr* albino change, are all deleterious; *Atp6v1h* I247V is tolerated (0.20).
- **Not "AlphaSNP":** no tool has that name. AlphaMissense, the best-known new missense score, covers human proteins only. Newer scores that do cover mouse are listed under *Not built yet*, below.

### Locus summary

Under each *Vita* and *Soma* locus's title, "Locus summary and figures" opens (and folds away again; the page remembers which) its published estimates: for a *Vita* locus, its peak LOD, the T-ages at which it acts (from, peak, to), the type and age of its main effect, its sex effects, the variance it explains in males and in females, G×S, and more; for a *Soma* locus, its highest –logP, the T-age of its highest effect, sex effects, effect range, and the *Vita* and mass loci it overlaps. They are copied, as printed, from Tables 1 and 2 of Arends et al. 2026 (sheets of Supplementary Table 1), and each line names its sheet and row. "Summary table of all loci", under the title, opens one table per kind of locus; a locus's name goes to it. The draft BXD loci keep theirs in their italic note. All are in `locus_summary.tsv`, one estimate per line with its source.

**Left out:** Table 1's epistatic interactions (its columns of interacting loci in males and in females), until they are re-analyzed. The *Soma* loci of Table 2 may change too, once their analysis is reviewed.

### Figures of each *Vita* locus

Under the facts of each *Vita* locus are its panels of three Extended Data figures of Arends et al. 2026 (CC BY 4.0): Fig. 2, the actuarial effects of the four genotypes over truncation ages (combined, females, males); Fig. 3, the same for the maternal (C against B) and paternal (H against D) haplotypes; and Fig. 4, mortality rate differences by parent of origin over age, in females and males. Click a panel to open it full size, as SVG: sharp at any size, with its text as text. Step 3b cuts them from the published PDF (`papers/Arends_2026_Nature_VitaSomaLoci.pdf`, pages 25 to 27), finding each locus's block by its panel letter and titles, which are text in the PDF; they are in `figures/`, each as a PNG for the thumbnail (2.6 MB in all) and an SVG for full size (17 MB in all; each SVG keeps only its own block's drawings and words, so none is over 240 kB). Fig. 4 has no panel for *VitaXa*. *Soma* loci are not in these figures.

- **Fig. 4 is lightened:** its black frames, ticks and zero lines are thinned from 0.665 to 0.2 points, nearer Figs 2 and 3; its type is as published. Its y-axis label, which rises above its panels, is whole.
- **D is drawn darker than published:** #94652b in place of the pale tans, which can hardly be seen on screen (Rob: "Your darker is fine").
- **The panel letters** (a, b1, ...) are left out; each panel is named by its titles.
- **Checked by the program, for all 86:** every panel title and axis title of the locus is there, no title of a neighboring locus is, and lines and bands that run past a panel's edge, hidden by its clip as in print, are kept.

### Haplotype blocks (exploratory)

Where founders share a haplotype, fewer genotypes can be told apart, and this changes along a locus. Step 2e (`2e_haplotype_blocks.py`) follows it variant by variant.

- **The model.** A hidden Markov chain walks along each locus. Its hidden state is one of the 15 ways to split C, B, H and D into groups; where the grouping changes, a block ends.
- **Variants used:** confident SNPs, indels and long-read structural variants, minus those in the reference's segmental duplications. Runs of one pattern are taken together.
- **The Occam penalty.** Each grouping spreads its probability over only the variant patterns it allows (1, 4 or 14). "All four distinct" allows every pattern, so it pays for that, and wins only where the variants demand it.
- **Mismatches.** A variant that disagrees with the current grouping is allowed as a mismatch, so a few de novo mutations do not break a block.
- **Two chains,** so the reader can choose the smoothing: *sensitive* (mismatch rate 2%, cost of a new block 1 in 1,000) and *mellow* (5%, 1 in a million).
- **Per block:** distinct haplotypes (1–4); genotypes told apart in UM-HET3 (the mother's C vs B times the father's H vs D, 1–4); and the effective number of haplotypes, 1/Σf² with each founder weighing ¼.
- **Per locus:** the number of blocks, their median length, the mean ± SD of each measure weighted by block length, and the values at the peak block. They appear in each locus's summary and in the summary table.

For *Vita1a*:

| Chain | Blocks | Median length | Haplotypes | Genotypes told apart | At the peak block |
|---|---|---|---|---|---|
| mellow | 140 | 20 kb | 2.29 ± 0.49 | 2.21 ± 0.66 | 2 |
| sensitive | 290 | 7 kb | 2.69 ± 0.50 | 2.97 ± 1.03 | 2 |

Its commonest blocks are C=B | H | D, C=B=H | D and C=B | H=D. Even a small locus is a patchwork, and the degrees of freedom of a test at its peak (2 genotypes told apart, so 1) differ from those of the locus as a whole.

- **Files:** `haplotype_blocks.tsv`, one row per block (61,388 in all), with its ends, grouping, the three measures, and its counts of variants and mismatches; `haplotype_block_summary.tsv`, the numbers per locus.
- **Still to do:** a colored band of blocks on the strip, with a choice of chain; a check against the C57BL/6J and C57BL/6NJ pair, which should be one haplotype almost everywhere; and a sweep of the two chain settings, to see how stable the block counts are.

### Curator's Notes

A Curator's note (CN) is a note about one variant that is kept in the database, with its author, date and source. It shows in the lavender column "Curator's note"; pointing at it shows the source.

- **Where they live:** `curator_notes.tsv`, one note per line, which step 3 loads into the table `curator_note` and onto the page. Adding a note is adding a line; it survives every rebuild.
- **The first 16 notes** (by Claude, 7 December 2026) cover the *Atp6v1h* repeat expansion and its neighbors, Flavia Villani's DBA/2J calls, the *Pde6b* provirus, and classic mutations that act as landmarks: *Tyr* albino, *Tyrp1* brown, *Pde6b* rd1, *Tlr4* Lps-d, *Gpnmb* R150X, *Ahr* A375V and the *Hc* deletion, each with its paper.
- **Your own Notes** (the column beside it) stay in your browser. To make one permanent, send it to Rob for `curator_notes.tsv`.

### The BXD view

Rob asked for "a pull down at the top" so that the reader can "quickly see what segregrate in the BXD." The Family menu, first on the page, switches between UM-HET3 (four founders) and BXD (B6 and D2 only). An address that ends in `?cross=bxd` opens in the BXD view.

- **The table** lists only the variants at which B6 and D2 differ, with only those two allele columns. Pattern and Alleles differ still say how UM-HET3 sees the same variant: "DBA/2J alone" is seen by the father's contrast too, "C57BL/6J alone" by the mother's.
- **The strip** has two rows. D2 is drawn in orange where it differs from B6 and in B6's purple where the two are alike (20 or fewer SNPs differ in the bin). Where they are alike, little or nothing in this file segregates in the BXD. A BXD locus there would need a variant that the file lacks, such as a structural variant or a new mutation.
- **Confident calls** are judged on DBA/2J alone in this view, so it lists some variants that the UM-HET3 view hides because BALB/cByJ or C3H/HeJ is uncertain. Their Pattern reads "CBy or C3H uncertain".
- **The Locus menu has eight groups** (version 23.2): UM-HET3 *Vita* loci, UM-HET3 *Soma* loci, and for the BXD family *Vita* loci significant at one T-age, lifespan loci suggestive at one T-age, lifespan loci found in other maps only, *Gxd* loci (genotype × diet), *Soma* loci and inversions. The groups of the cross in view come first. There are no BXD *Soma* loci yet.
- **Thirty-five draft loci of the BXD family** (versions 23 and 23.1; exploratory). They are every locus that reaches the suggestive level at one T-age or more, in any map, in the permutations of Rob's BXD maps (ATHENA job `bxd_loci_table`; `output/squirm/bxd_loci_table/` and `notes/Note_BXD_Loci_Table_Draft_11Dec2026_v1` in the repository). Thresholds and names are not yet agreed: the list is here so that they can be settled.
  - **The level is that of the strongest T-age** (version 23.1). Rob, 11 December 2026: the P values shown first "should just be the point-wise Cauchy uncorrected p-values from your permutation ... we kind of put our best foot forward, and then we point out the risks". So the menu, the line under a locus's title and the first columns of the summary table give the −log10 *P* at the strongest T-age, its LOD, and the genome-wide *P* at that T-age. Significant at one T-age: *P* at or under 0.05. Suggestive: at or under 0.63 (Lander & Kruglyak 1995).
  - **The caution follows:** the same locus after correcting for the search over T-ages, by the Cauchy combination and by the largest value at any T-age, and with the F1 hybrids added. In version 23 the Cauchy *P* set the level.
  - **Lifespan loci:** 26. Five are significant at one T-age and carry a proposed symbol: *Vita1a* (chow, *P* = 0.002), *Vita1b* (high fat, 0.017), *Vita1e* (high fat, 0.024), *Vita2c* (high fat, 0.027) and *Vita9b* (chow, 0.042). After the Cauchy correction only *Vita1a* stays significant (*P* = 0.02); the other four are suggestive only. Ten more are suggestive at one T-age; eleven are above that level in the strain means and were found in another map.
  - **Genotype × diet loci:** 9, from the interaction map of individual BXD and F1 mice. None is significant at one T-age; eight are suggestive. Two on Chr 11 keep a proposed symbol (*Gxd11a*, *Gxd11b*).
  - **Replicated in UM-HET3?** (version 23.1; Rob: "add another column as to whether or not the locus is apparently replicated in the het3 based upon the Nature paper results"). For each BXD lifespan locus: the published *Vita* loci that overlap it, the largest published LOD inside it (Supplementary Table 9), and which UM-HET3 contrast carries B against D at its peak. Of the five: *Vita2c* apparently yes (an indirect contrast only); *Vita1e* no; *Vita9b* unclear, because B6 and D2 are alike at the BXD peak; *Vita1a* and *Vita1b* were published, but Rob regards them as probably not replicated and they are under review. The direction of effect is not compared. Each UM-HET3 *Vita* locus's summary lists in turn the draft BXD loci that overlap it and how much of its interval segregates in the BXD.
  - **Names are proposals.** A BXD locus whose peak lies inside a UM-HET3 *Vita* locus takes that symbol; otherwise the next free letter on its chromosome (*Vita1e*). The UM-HET3 intervals cover about 37% of the genome, so a shared symbol can arise by chance. On the page a BXD locus's key starts with `BXD_`, because its interval is its own. Loci without a symbol are keyed by diet, chromosome and peak.
  - **Every interval is a 1.5-LOD support interval** at the locus's strongest T-age.
  - **Do B6 and D2 differ there?** The summary table says for each locus whether the two parents differ at the peak, and in what share of the interval. Three loci have a peak where the parents are alike in the short-read data: *Vita9b* (1 SNP in the peak's 100 kb), and the high-fat loci on Chr 10 at 40 and 60 Mb, whose intervals are alike almost throughout. A locus there needs a variant these data do not show, or is a false positive.
  - **The list as a table** is `bxd_loci_draft_mm10.txt`, written by `3_export_for_browser.py`.
- **BXD inversions** (version 23.2). Two inversions of DBA/2J against C57BL/6J (the reference), from Rob Williams's slides of 11 December 2026: dot plots of two DBA/2J assemblies (ours, and v3 of another group) against mm10 and GRCm39, and the 152 BXD strains by their order at each. Breakpoints, genes and strain counts are in `bxd_inversions.tsv`.
  - **Chr 3, 28,849,036 to 31,719,001 (2.87 Mb, mm10):** 21 genes, among them *Mecom*, *Prkci* and *Skil*. Strains: 71 normal, 5 heterozygous, 76 inverted.
  - **Chr 6, 132,799,312 to 132,987,566 (188 kb):** nine bitter taste receptors (*Tas2r*). Strains: 69 normal, 4 heterozygous, 79 inverted.
  - **What `3_export_for_browser.py` adds at each, from this browser's files:**
    - the pair of segmental duplications at the two ends (SEDEF, Francoeur et al. 2025) and whether its copies face opposite ways. Both inversions lie between such an inverted pair (97.6% and 98.3% identical), the usual origin of inversions;
    - the BXD crossovers across it, from the BXD genotype file of 21 December 2025: none of 189 strains crosses the Chr 3 inversion, where about 13 are expected at the chromosome's average rate (Poisson *P* = 2 × 10⁻⁶). The Chr 6 inversion is too short for this test (about 1 expected). Cold spots and substrains would also lower the count;
    - how alike the four UM-HET3 founders are inside it. On Chr 3, BALB/cByJ shares B6's haplotype and C3H/HeJ matches neither; on Chr 6, both share D2's haplotype, so probably its order. A shared haplotype suggests, but does not prove, a shared order;
    - the UM-HET3 family's markers (Supplementary Table 7): none lies inside either inversion, so suppression in UM-HET3 cannot be tested with them;
    - long-read inversion calls (Ferraj et al. 2023): none, but PAV does not call inversions this long.
- **How the BXD *P* values were made** (also on the page, above the BXD tables in "Summary table of all loci"):
  - **Trait and scan.** At each of 26 T-ages (20 to 770 days in 30-day steps) and for each diet, the trait is each BXD strain's mean age at death among its mice alive at T; a strain needs at least 3 such mice. Strains: chow 93 at T20, 86 at T500, 46 at T770; high fat 87 at T20, 71 at T500, 60 at T620, 14 at T770. Each T-age is scanned with R/qtl2 (scan1) as a linear mixed model with leave-one-chromosome-out kinship (REML), equal weights for strains, no covariates, at 21,057 markers. The value is −log10 P of the 1 d.f. test; LOD = chi-square / 4.605.
  - **Permutations.** 1,000 per diet, drawn in advance from seed 20261122 (qtl2_permutations.R of robwwilliams/BxDLifeSpan, commit 734bbab). The strain is the unit: each permutation gives every strain the whole set of T-age means of another strain, so the nesting of the survivorships is kept; strains keep their genotypes and kinship. Each permutation records the largest −log10 P over all markers at each T-age.
  - **Genome-wide P at one T-age (the level).** For a locus whose strongest value is v at T-age t: (1 + the number of permutations whose largest value at t is v or more) / 1,001. The smallest possible P is 0.001. Thresholds, median over T-ages: 5%, −log10 P 4.43 (LOD 3.69) on both diets; suggestive (P 0.63, one false positive expected per scan), 2.97 (LOD 2.32). This P is not corrected for the choice of T-age.
  - **The caution: correction for the search over T-ages.** Two corrections from the same permutations. Any T-age: the largest value over all markers and all T-ages of the range (chow T20 to T770, high fat T20 to T620); 5% threshold 5.51 on chow, 5.48 on high fat (LOD 4.7). Cauchy: at each marker the P values of the T-ages of the range are combined into one (Liu & Xie 2020, as in Arends et al. 2026), and the locus's combined value is compared with the largest combined value of each permutation; 5% threshold 4.44 on chow, 4.41 on high fat. A locus that acts at few T-ages is diluted by the Cauchy combination.
  - **With F1 hybrids.** The same scan and permutations with the means of the BXD x BXD F1 types added (additive model; 1,000 permutations of strains and F1 types; thresholds at one T-age 4.67 on chow and 4.59 on high fat).
  - **Genotype x diet loci.** The interaction map of individual BXD and F1 mice (covariates: vivarium, set-up age class, F1 class, diet and F1 class x diet). 750 permutations returned of 1,000 (seed 20261124 + chunk number; QTL/qtl2_individualsF1_perm.R, on ATHENA): every strain takes the genotypes and kinship of another strain of its epoch stratum, and every F1 type those of another of its class. 5% threshold at one T-age 6.39. These permutations move all of a strain's genetic effect, a stricter null than no interaction, so interaction P values lean high.
  - **Replication in UM-HET3.** From the published results only (Arends et al. 2026): a Vita locus of Table 1 whose interval overlaps the BXD interval, and the largest LOD of Supplementary Table 9 (both sexes, males or females, any T-age) at a marker inside the BXD interval. UM-HET3 mice get C or B from the mother and H or D from the father, so B against D is never tested directly: the page says, from the founders' sequence in the 100 kb bin at the BXD peak, whether C carries D's haplotype (then C against B on the mother's side is the BXD contrast) or H carries B's haplotype (then H against D on the father's side is). The direction of the UM-HET3 effect is not compared. A rule of this browser, exploratory.
  - **They work in both views.** The UM-HET3 view shows how the UM-HET3 family would see a BXD locus.
- **Checked:** the number of rows at seven loci (*Vita1a* 144, *Vita10a* 1,243, *Soma12a* 245, *VitaXa* 86, and the draft BXD loci on Chr 1 at 5 Mb 187, Chr 9 1,016 and Chr 15 59, with uncertain calls hidden) equals a count made straight from the database.

### DBA/2J's alleles, settled by the BXD strains (steps 2u to 2w, database 5.17)

**The problem.** Until version 5.16 every DBA/2J allele in this database rested on one DBA/2J sample. Where the caller gave that sample two alleles, or too few reads, the call was left in doubt. That was 1.52 million of the 7.14 million variants at which DBA/2J seemed to differ from C57BL/6J: 0.96 million short indels and 0.56 million SNPs. An inbred mouse cannot be heterozygous, so a two-allele call says only that something went wrong. It cannot say what.

**The idea** is Rob Williams's (28 December 2026): "We do NOT need an official DBA/2J to resolve most of these ambiguities. We just need to use the Sasani short read calls for 150 BXD strains at 37x coverage. That equals about 150 times 18x coverage for D haplotypes."

- Every BXD strain is inbred from C57BL/6J and DBA/2J. At any place it carries the B haplotype or the D haplotype, on both chromosomes.
- So a variant that DBA/2J carried when the family was founded is homozygous in the strains with the D haplotype there, and absent from the strains with B.
- Noise does not follow the haplotypes. Reads piled up from two copies of a duplicated stretch look heterozygous in strains of both kinds, and a caller's slip in one sample shows up in no strain.
- One more DBA/2J sample could not tell a real variant from noise. About 75 strains with D and 75 with B can.

**The data.** The joint GATK calls of Sasani et al. 2022 (ENA analysis ERZ2440686, on mm10): 153 BXD samples, and two libraries each of C57BL/6J and DBA/2J. The reads are 10x Genomics linked reads. Step 2u fetches the file (33 GB) and checks it against ENA's MD5. The file is a chain of small compressed blocks that each carry a checksum, so step 2u also checks every block and fetches a damaged one again: our first download had 50 damaged blocks among 2.3 million.

**The method** (step 2v; the plan was committed before the run).

1. **Each sample's haplotype** in each 100 kb bin, read from the anchors: the SNPs at which the database was already sure that D differs from B. Of those 5.11 million, 4.79 million are in the BXD calls. A sample is D in a bin if at least 95% of its anchor calls there are homozygous for D's base, and B if at least 95% are the reference; it needs 10 anchor calls. A bin with fewer anchors, where B and D share a haplotype, takes the haplotype of its neighbors if the nearest judged bins on both sides agree and the gap is 10 Mb or less.
2. **Each allele's verdict,** from the samples with a known haplotype at that place and a call on 5 or more reads. At least 20 samples of each haplotype are needed.

| Verdict | Rule |
|---|---|
| D | homozygous in at least 90% of the samples with D, and the reference in at least 90% of those with B |
| D, with heterozygous calls | carried (homozygous or heterozygous) by at least 90% of the samples with D, more often homozygous; the reference in at least 90% of those with B |
| D only, mostly heterozygous calls | the same, but more often heterozygous: on the D haplotype alone, yet not a plain allele |
| neither | the reference in at least 90% of both groups: a few strains carry it, or none |
| mixed reads | heterozygous in half or more of all these samples: copies collapsed together |
| both | homozygous in at least 90% of both groups: not a difference between B and D |
| B | the reverse of D |
| unclear | anything else |
| too few strains | fewer than 20 samples of one haplotype have a call |

3. **Each row of the database** takes the verdict of the allele DBA/2J is called with. Three more words appear only for rows: "not in the BXD file", "another allele here is on D", and "an indel within 10 bp is on D".

The two DBA/2J libraries of the BXD calls take no part in any verdict.

**The controls,** fixed before the run.

- **Positive:** of the 5.11 million SNPs at which the database was sure that D differs from B, 92.0% come out "D" and 6.2% are not in the BXD file, which keeps only the calls that passed GATK's filter. Only 0.05% come out "neither", "mixed reads" or "both".
- **Negative:** of the 2.64 million SNPs at which the database is sure that D has the reference, 0.01% come out on D.

**What the strains say about the doubtful calls.**

| Rows in version 5.16 | Count | On D | Not in the BXD file | Unclear | Refuted |
|---|---|---|---|---|---|
| SNPs with two alleles in DBA/2J | 440,058 | 4% | 90% | 3.5% | 0.8% |
| SNPs with a thin call (under 5 reads) | 119,059 | 25% | 66% | 5% | 0.1% |
| Short indels with two alleles in DBA/2J | 949,728 | 32% | 25% | 24% | 1.4% |

"On D" joins the three D verdicts and "another allele here is on D". "Refuted" joins "neither", "mixed reads" and "both". The rest of each row is "too few strains" or, for indels, "an indel within 10 bp is on D". So most of the doubtful SNPs are not real, and a third of the doubtful indels are.

**What version 5.17 holds** (step 2w).

- **A verdict for every SNP and short indel:** `variant.bxd_strains`, with the counts behind it in `bxd_d_samples`, `bxd_d_homozygous`, `bxd_d_heterozygous`, `bxd_b_samples` and `bxd_b_reference`.
- **DBA/2J's call made sure in 300,153 rows** (43,325 SNPs and 256,828 short indels), where an allele of the row has the strict verdict "D". Such a row has `call_d_source = 'BXD strains'`, D in `filled_founders`, and the old call in `call_before_fill`. No other verdict changes a call.
  - A sure reference call for DBA/2J was overturned only where the two DBA/2J libraries of the BXD calls carry the allele too: 4,230 rows changed, 229 left as they were. This guards against changes in DBA/2J since the family was founded.
- **A new table, `bxd_variant`:** 284,003 alleles with the verdict "D" that no row of `variant` holds.
  - 109,255 SNPs and 112,306 short indels are new. Another 62,442 indels lie within 10 bp of an indel already listed for DBA/2J. They are probably the same change, written as the strains carry it; they are kept, marked (`near_variant_id`) and not counted as new.
  - Only C57BL/6J and DBA/2J are known at these places. The founders' callset has nothing there, so BALB/cByJ and C3H/HeJ are blank, and the rows count for the BXD family, not for UM-HET3.
  - Each row has the annotation the rows of `variant` have: effect on the gene, phyloP, SIFT, segmental duplication, rs numbers, tandem repeat, and its place on GRCm39. Among them are 78 missense changes (9 with SIFT 0.05 or less), 136 frameshifts, 50 in-frame indels and 27 splice-site changes. 44% already have an rs number, which is independent support.
- **The check.** The new rows are annotated by the code of the steps that annotated the database. Before anything is written, that code must give back what the database holds for 2,800 rows already in it, chosen by a fixed seed: among them 500 missense changes, 500 repeat indels and 300 rows where GRCm39 holds mm10 on the opposite strand. It did, on all 21 columns.

**What it does to the counts** of variants at which DBA/2J differs from C57BL/6J with a sure call:

| | Version 5.16 | Version 5.17 |
|---|---|---|
| SNPs | 5,110,376 | 5,262,956 |
| Short indels | 457,594 | 826,728 |
| With the large variants | 5,626,552 | 6,148,266 |

For UM-HET3 the confident count rises too, by 14,837 SNPs and 94,468 short indels: rows where DBA/2J was the only founder in doubt.

**In the browser** (version 23.57, which Rob shares with the database; the page in this repository is older). A row whose DBA/2J call was set by the strains says so in its Flags, with the counts and the old call. A doubtful row says what the strains found. The new variants are rows of their own, with BALB/cByJ and C3H/HeJ blank; *Type: BXD variants new to the database* lists them.

**Limits.**

- **Tandem repeats.** The rule judges one allele at a time, and in a repeat the strains often carry the change in more than one length. Half of even the sure indels inside tandem repeats come out "unclear", against 5.5% outside them. A rule that asks only whether the strains with D differ from those with B would settle many more; it is not built.
- **Where B and D share a haplotype for more than 10 Mb,** there are no anchors to say which strains carry D, and the verdict is "too few strains". Much of Chr X is like this: it has 30,000 anchors in 171 Mb.
- **"Not in the BXD file" is strong evidence but not proof.** 6.2% of the SNPs the database was sure of are absent from it too.
- **Only variants that were in DBA/2J when the family was founded** are found this way. A mutation that arose later in one strain or one group of strains is carried by few samples and comes out "neither". Those epoch-specific variants need their own rule.
- **"Within 10 bp" is weak.** 4.2% of the indels at which DBA/2J is surely the reference get that word too. It changes no call.
- **A sure call the strains do not bear out is left as it is,** with the verdict beside it.
- **The linked reads' barcodes are not used here.** They could tell two copies of a duplicated stretch apart where a strain looks heterozygous.

### The strains' variants join the main table (steps 2x to 2z, database 5.18)

Rob Williams, 29 December 2026: "Given the evident lack of an epoch effect I think we can merge these 'BXD' variants into the main DBA/2J founder database." And of keeping them in a table of their own: "Let's NOT make the distinction for any variant NOT regarded as unique to BXDs: epoch-type."

**Why they are DBA/2J's own.** Two checks, both on the variants that version 5.17 kept in `bxd_variant`.

- **Every epoch carries them alike** (step 2x). The family was made in epochs, each from fresh C57BL/6J and DBA/2J mice. A variant that arose in the DBA/2J colony between two crosses would be missing from the early strains. Among the samples with the D haplotype at a place, the new SNPs are homozygous in 98.30% of those of epochs 1 and 2 (32 samples) and in 98.30% of the later ones (121 samples); the new indels in 97.89% and 97.90%. None is missing from the early epochs.
- **The Sanger DBA/2J mouse has them too** (step 10). At 200 of the new SNPs on Chr 19, 92% of its reads show the variant. At 200 of the new indels its reads were mostly placed without the gap, but 84% fit the variant when compared with both sequences.

**Sorted by sequence first** (step 2y). Two callers can cut one small change into different pieces: bcftools may write an insertion where GATK writes a SNP beside a shorter indel. So at each place the callset's alleles for DBA/2J and the strains' alleles were written out as sequences and compared. Each of the 284,003 rows of `bxd_variant` got a class:

| Class | Rows | What it means | Where it is in 5.18 |
|---|---|---|---|
| adds | 153,939 | no unmatched allele of the callset lies within 10 bp | `variant` |
| replaces a doubtful call | 51,819 | its sequence differs from a doubtful call of the callset beside it (two alleles, or few reads) | `variant` |
| written differently | 20,491 | the same sequence as rows the callset lists, cut another way | `bxd_variant`, with those rows in `rewrites_variant_ids` |
| differs from a sure call | 55,123 | it contradicts a call the callset was sure of within 10 bp; one of the two is wrong | `bxd_variant` |
| not compared | 2,631 | too many alleles at the place to compare | `bxd_variant` |

The check of the comparison: 498 indels of the callset inside tandem repeats, moved one repeat unit to the right, were all found to be the same change; made one base longer, all were found to differ.

**What version 5.18 holds** (step 2z).

- **205,758 more rows of `variant`** (88,964 SNPs and 116,794 short indels), with `in_callset = 0`. Every other row has `in_callset = 1`.
  - DBA/2J's call is the variant and C57BL/6J's the reference. `bxd_strains` is "D", with the strains' counts; `call_d_source` is "BXD strains"; `call_before_fill` is "D:not in the callset".
  - **BALB/cByJ and C3H/HeJ have no call.** Nobody has read them at these places: the callset's silence there is no evidence, since the reads that hid the variant in DBA/2J would hide it in them. So `confident` is 0 and `pattern` is empty. The rows count for the BXD family, which asks for DBA/2J's call alone, and will count for UM-HET3 once those two founders are read there.
  - GATK's calls for the two DBA/2J and the two C57BL/6J libraries of Sasani et al. 2022 are in `dba2j_library_1`, `dba2j_library_2`, `c57bl6j_library_1` and `c57bl6j_library_2`.
- **`bxd_variant` keeps 78,245 alleles** that are not rows of `variant`, each with its `class`. None is counted as a variant.
- **The haplotype bins count only the callset's rows** (`in_callset = 1`). A variant from the strains says nothing of how well BALB/cByJ and C3H/HeJ were read in a bin. With that, no bin differs from version 5.17.

**What it does to the counts** of variants at which DBA/2J differs from C57BL/6J with a sure call:

| | Version 5.17 | Version 5.18 |
|---|---|---|
| SNPs | 5,262,956 | 5,242,665 |
| Short indels | 826,728 | 831,216 |
| With the large variants | 6,148,266 | 6,132,463 |

The total falls by 15,803: version 5.17 counted alleles that turn out to rewrite a listed change or to contradict a sure call, and did not count indels beside a listed indel that turn out to differ from it in sequence.

**In the browser.** The merged variants are ordinary rows; their Flags say "found in the sequenced BXD strains, not in the founders' callset". The alleles kept apart still show, dimmed and in blue, when uncertain calls are shown, and say why they are apart. *Type: DBA/2J variants found in the sequenced BXD strains* lists both.

**Limits.**

- **The 55,123 alleles that differ from a sure call are not settled.** The strains carry them, yet the callset was sure of another sequence at the same place. Reads that neither side used can settle them: the DBA/2J reads of Wang et al. 2016.
- **The comparison is local.** Alleles are compared in clusters chained at 10 bp. Two descriptions of one change that lie farther apart are not recognized as the same.
- **The table `consequence`** (one row per transcript a variant touches) has no rows for the merged variants. Their main effect is in `variant` itself.

### DBA/2J's calls settled by a second DBA/2J sample, the reads of 2008 (steps 13 to 13c and 2zd, database 5.20)

Rob Williams, 29 December 2026: "we can use the 100x coverage in Wang et al. 2016 to independently validate and perhaps extend our DBA/2J sequence". On 30 December 2026, asked whether to score every doubtful place with these reads and build database 5.20 from the result: "Yes, build 5.20".

- **The sample.** Two F224 females of the DBA/2J foundation stock of The Jackson Laboratory, born in 2008 and sequenced at the University of Tennessee Health Science (Wang et al. 2016; SRA009489). The 16 Illumina runs (1.61 billion reads, 87% placed, about 51 times the genome) were placed on GRCm38 with minimap2 (step 13). They are a third source for DBA/2J's alleles: not the Sanger sample of the founders' callset, and not a BXD strain. The SOLiD reads of the same animals are not used yet.
- **The comparison (step 13c).** At each place every read is compared with every sequence the database could mean there: the reference; the reference with DBA/2J's neighboring alleles put in; each of these without and with the allele in question; and each with every other allele listed at the same place. A read counts for the allele if every sequence it fits best holds the allele, against it if none does, and for neither otherwise. The verdict follows from the counts by a likelihood rule: *homozygous for the allele*, *two alleles*, *not carried*, or *another allele*. A place needs 8 reads that tell.
- **Why not two sequences.** A first pass (step 13a, 64,000 places, plan and predictions committed first) compared each read with the reference and with the reference holding the allele. It showed that the merge of database 5.18 holds, and step 13b showed where two sequences fail: one indel allele cannot be told from another at the same place. Limited to two sequences, step 13c gives step 13a's counts exactly (64,000 places, none differs).

**What the reads show** (2,011,290 alleles; shares are of the alleles with enough reads):

| What database 5.19 said of DBA/2J | SNPs scored | Homozygous for the allele | Short indels scored | Homozygous for the allele |
|---|---|---|---|---|
| Sure in the Sanger sample (the yardstick) | 4,000 | 99.4% | 4,000 | 91.8%; 99.7% of those alone |
| Surely the reference (the control) | 4,000 | 0.0% | 4,000 | 0.4% |
| Made sure by the BXD strains | 43,325 | 93.9% | 256,828 | 97.8% |
| Added from the BXD strains | 88,964 | 96.0% | 116,794 | 93.4% |
| In doubt: two alleles | 430,166 | 8.8% | 716,123 | 38.7% |
| In doubt: few reads | 92,041 | 64.8% | 5,175 | 71.6% |
| In doubt: no call | 63,073 | 19.4% | 14,593 | 29.6% |
| Kept apart: differs from a sure call | 18,202 | 81.1% | 36,921 | 23.7% |

An allele is *alone* if no other allele that DBA/2J may carry lies within 30 bases.

- **The variants taken from the strains are DBA/2J's.** Of the 451,512 calls from the strains that these reads could judge, 96.4% are homozygous in this third sample and 1.6% are not carried.
- **Most two-allele SNPs are not SNPs.** 53.6% show two alleles again in a second inbred sample, and 43% of those lie in known segmental duplications; 35.9% are not carried. Only 8.8% are homozygous.
- **Two-allele indels split four ways:** 38.7% are homozygous for the listed allele, 24.8% show two alleles again, 20.1% are not carried, and 14.3% are another allele listed at the place. The first pass, with two sequences, had put 67.6% as homozygous: the difference is what the other alleles and the neighbors explain.
- **The founders' callset lists some indels more than once.** Of the yardstick indels with another DBA/2J allele within 30 bases, 84% are homozygous, against 99.7% of those alone. Looked at one by one, the others are one change written two or three times in different words, each "sure": an insertion and the same insertion with one base different, two bases apart; one extra A written as an insertion, as a SNP and as a second insertion. Put in together they describe more than the reads show. This database does not yet clean them.

**What database 5.20 changes** (step 2zd). The rule was written in the header of step 13c and committed before the full pass.

| Change | Rows | Condition |
|---|---|---|
| A doubtful call becomes a sure call of an allele | 292,812 (48,758 SNPs, 244,054 short indels) | The reads are homozygous for the allele; the BXD strains did not test it and find it absent from D; no allele that cannot be there with it stays sure; the reads do not need a sure neighbor left out |
| A doubtful reference call becomes sure | 12,578 | Every alternate allele of the row is *not carried*, and the strains place none on D |
| An allele of the strains that was kept apart becomes a row of `variant` | 13,317 (8,895 SNPs, 4,422 short indels) | The reads are homozygous for it, with the same conditions |
| A sure call of the callset is withdrawn | 5,370 | The reads fit another allele at the place, that allele is made sure or moved in, and the strains do not bear the call out |

- **Counts.** DBA/2J surely differs from C57BL/6J at 6,374,640 SNPs and short indels (6,073,881 in version 5.19), and 8,017,810 variants are confident for all four founders (7,940,602).
- **Left as they were.** Calls from the strains, whatever the reads show (153 strains outweigh one sample). Two-allele calls that the reads show as *not carried* (128,282 SNPs and 131,122 short indels): they stay in doubt, with the verdict in `dba2j_2008_reads`. And 16,284 alleles that are homozygous in the reads but fail a condition above.
- **Predictions.** The yardstick and the control held (SNPs 99.4% and 99.85%; indels 99.7% of those alone and 98.8%). One prediction did not: SNPs made sure by the strains were predicted at 95% or more homozygous and came to 93.9% (97.9% of those alone).
- **One change after results.** The first build withdrew 150 calls of the callset that the strains themselves bear out; a guard was added and the database built again, with 168 fewer calls withdrawn and 154 fewer set. The header of step 2zd says so.
- **Limits.** These are two animals read together to about 51 times the genome: about 29% of the SNPs from the strains have too few reads to judge. 274 of the settled calls lie where more than 150 reads pile up. BALB/cByJ and C3H/HeJ have not been read this way, so most of the newly sure DBA/2J calls do not yet make a row confident for all four founders.

**In SQL.** `variant.dba2j_2008_reads` is the verdict for the leading allele of a row, with `dba2j_2008_allele`, `dba2j_2008_with` and `dba2j_2008_without` (reads with and without it); `bxd_variant` has the same four columns. Table `dba2j_2008_allele` has one row per allele scored (2,011,290), with every count and `change_made`. `call_d_source` is `2008 reads` where a call was set and `2008 reads: another allele` where one was withdrawn; `call_before_fill` keeps the old call.

```sql
SELECT symbol, chromosome, position, ref, alt, call_before_fill, dba2j_2008_with, dba2j_2008_without FROM variant
WHERE call_d_source = '2008 reads' AND call_D <> call_B AND function IN ('Frameshift', 'Stop gained') ORDER BY chromosome + 0, position;
```

## What is in the package

| File | What it is |
|---|---|
| `LGVB_Mouse_UMHET3_BXD.html` | The page with its data inside it: one file of HTML and plain JavaScript, with no libraries (55 MB) |
| `START_HERE.txt` | The steps to run it, in plain text |
| `README_v14.2.md` | This file, named for its version (`README.md` in the repository) |
| `curator_notes.tsv` | The Curator's Notes, one per line |
| `figures/` | The panels of each *Vita* locus in Extended Data Figs 2 to 4, as PNG files |
| `locus_summary.tsv` | The summary of each locus, one estimate per line, with the sheet and row it comes from |
| `curated_structural_variants.tsv` | Structural variants added by hand, with their sources |
| `loci_mm10.txt` | The 59 loci of the paper: chromosome, interval, peak and marker (mm10) |
| `bxd_inversions.tsv` | The two BXD inversions of version 23.2: breakpoints, genes and strain counts, from Rob's slides of 11 December 2026 |
| `bxd_loci_draft_mm10.txt` | The 35 draft loci of the BXD family (version 23.1): level, diet, interval, longer-lived allele, genome-wide P values, replication in UM-HET3, and the permutation settings |
| `effective_haplotypes_by_locus.txt` | For each locus: the founders that are alike at the peak, and the share of the interval with 1, 2, 3 or 4 genotypes told apart |
| `build_run_info.txt` | The run record of step 2: sources, settings and counts |
| `structural_variants_run_info.txt` | The run record of step 2b: the structural variants kept, moved and left out |
| `impact_scores_run_info.txt` | The run record of step 2c: phyloP and SIFT |
| `code/1_filter_vcf.sh`, `code/filter_vcf.awk` | Step 1: the VCF records in which BALB/cByJ, C3H/HeJ or DBA/2J departs from the reference |
| `code/2_build_database.py` | Step 2: the SQLite database, with each variant's effect on the gene |
| `code/2b_add_structural_variants.py` | Step 2b: the structural variants, moved to mm10, with their effect on genes |
| `code/2c_add_impact_scores.py` | Step 2c: phyloP and SIFT for each variant |
| `code/2d_add_copy_number_and_duplications.py` | Step 2d: copy number of C3H/HeJ and DBA/2J, and the reference's segmental duplications |
| `code/3_export_for_browser.py` | Step 3: effective haplotypes per 100 kb, and the page's data |
| `code/4_package_for_sharing.py` | Step 4: this package |
| `code/5_serve.py` | Step 5: the program that puts the database behind the page |
| `code/6_lift_to_grcm39.py`, `code/6b_check_grcm39_lift.py` | Steps 6 and 6b: the database on GRCm39, and two outside checks of it |
| `grcm39_lift_run_info.txt`, `grcm39_lift_checks_run_info.txt` | The run records of steps 6 and 6b: what moved, what did not and why, and the checks |
| `code/browser_rows.py` | The page's rows, built in one place for steps 3 and 5 |

- **Why one file.** In the repository the page is `index.html` and its data are 68 JavaScript files in `data/`. Gmail refuses any attachment that holds `.js` files, also inside a ZIP. So the package carries the data inside the page, and holds no file of a type that Gmail blocks.
- **The database is not in this package.** It is 2.3 GB (589 MB zipped), too large for e-mail or GitHub. Ask Rob for `UMHET3_founder_variants_sqlite_12Dec2026_v5.5_mm10.zip`, or rebuild it (below). This is database version 5.2 on mm10, the assembly of the page. The same database on GRCm39 is `UMHET3_founder_variants_sqlite_09Dec2026_v5.2_mm39.zip`, for work in SQL (see *The database on GRCm39*). Without the database the page works as described above, on its 66 loci.

## Where the data come from

- **Variants:** Supplementary Table 17 of Arends et al. 2026: one VCF per chromosome (1 to 19 and X), GRCm38 (mm10). The VCF's header records how: bcftools 1.9, `mpileup` with reads of mapping quality 30 or more, then `call`, keeping sites with QUAL >= 30 and a read depth over 10. SNPs and short indels only; no structural variants.
- **Samples in the VCF, and where their reads come from:**
  - **BALB/cByJ:** short reads from Beierle et al. 2022 (Camron Bryant's lab), a reduced complexity cross of BALB/cJ and BALB/cByJ. Arends et al. cite this paper for them.
  - **C57BL/6NJ, C3H/HeJ and DBA/2J:** short reads from the Sanger Mouse Genomes Project (Keane et al. 2011), release REL-1604, which the VCF's header names.
- **B6 is the reference.** The B6 founder of UM-HET3 is C57BL/6J, and the reference genome is C57BL/6J. So B6's allele is the reference allele at every site. The sequenced C57BL/6NJ is a substrain; it is kept only as a check (`call_6NJ` in the database).
- **DBA/2J's calls start from the Sanger sample.** From database 5.17 they are checked against the sequenced BXD strains (Sasani et al. 2022), which settle the doubtful ones and add variants the callset lacks (rows of the main table from 5.18): see *DBA/2J's alleles, settled by the BXD strains* and *The strains' variants join the main table*. The UTHSC sequencing of DBA/2J (Wang et al. 2010 and 2016) is not used; see *References*, below.
- **Gene models:** Ensembl release 102, the last for GRCm38.
- **Structural variants:** Ferraj et al. 2023 (Christine Beck's lab), Zenodo record 7644286, CC BY 4.0, called with PAV (Ebert et al. 2021) on GRCm39 and moved to mm10 with UCSC's chain file `mm39ToMm10.over.chain.gz`; see *Structural variants, from long reads*, above.
- **Impact scores:** phyloP from UCSC (Pollard et al. 2010) and SIFT from Ensembl release 102 (Vaser et al. 2016); see *Impact scores: phyloP and SIFT*, above.
- **Loci:** Tables 1 and 2 of the paper (sheets of Supplementary Table 1).
- **Full citations** are in *References*, below.

**Words used:**

- **Confident call:** homozygous, with at least 5 reads. A confident site has confident calls in BALB/cByJ, C3H/HeJ and DBA/2J, and no heterozygous call in C57BL/6NJ.
- **Pattern, in the database:** the alleles of C, B, H and D, numbered from C's. `0010` is C3H/HeJ alone; `0011` is C=B against H=D; `0100` is C57BL/6J alone.

## Checks you can run yourself

**1. Two records in the raw VCF.** In the folder of Supplementary Table 17:

```bash
gzip -dc Founders.snps.1.vcf.gz | awk -F'\t' '$2 == 4346546 || $2 == 5124338' | cut -f 2,4,5,10-13
```

It should print (position, reference, other allele, then BALB/cByJ, C57BL/6NJ, C3H/HeJ, DBA/2J):

```text
4346546	T	C	0/0:0,93,255:31	0/0:0,172,255:57	1/1:255,187,0:62	0/0:0,151,255:50
5124338	A	G	1/1:255,84,0:28	0/0:0,157,255:52	1/1:255,169,0:56	0/0:0,141,255:47
```

On the page, locus *Vita1a*, these are:

- ***Rp1* S1448G** (Index 11259): C3H/HeJ alone carries the other allele. The other four missense variants of that exon (4,346,741; 4,347,070; 4,347,074; 4,347,080) are the same.
- ***Atp6v1h* I247V** (Index 17755): BALB/cByJ and C3H/HeJ carry G (valine); B6 and DBA/2J carry A (isoleucine). The BXD family cannot see it.

**2. The counts add up.**

| | Records |
|---|---|
| In the 20 VCF files | 10,637,221 |
| Dropped: only C57BL/6NJ departs from the reference | 17,304 |
| Dropped: no founder carries another allele | 5,516 |
| In the database | 10,614,401 |

**3. Textbook variants come out where they should.** None of these was used to build anything.

| Gene | Known variant | Position (mm10) | Carried by, in the database |
|---|---|---|---|
| *Tyr* | C103S, albino | Chr 7: 87,493,043 | BALB/cByJ alone |
| *Tyrp1* | C110Y and R326H, brown | Chr 4: 80,835,402 and 80,844,854 | BALB/cByJ and DBA/2J |
| *Pde6b* | Y347X, retinal degeneration (rd1) | Chr 5: 108,421,265 | C3H/HeJ alone |
| *Tlr4* | P712H, no response to endotoxin | Chr 4: 66,841,106 | C3H/HeJ alone |
| *Gpnmb* | R150X, pigmentary glaucoma | Chr 6: 49,045,385 | DBA/2J alone |
| *Ahr* | A375V | Chr 12: 35,506,263 | DBA/2J alone |
| *Hc* | 2 bp deletion, no complement C5 | Chr 2: 35,043,207 | DBA/2J, but called heterozygous (15 reads), so marked uncertain |

The *Hc* row is a warning: see *Limits*, below.

**4. The reference agrees with Ensembl.** At all 68,431 coding SNPs the reference base of the VCF is the base in Ensembl's coding sequence. None disagrees. All 66,969 coding transcripts fit their Ensembl sequence.

**5. Not yet done: a comparison with Ensembl VEP.** The effects on genes come from a small annotator in `2_build_database.py`, not from VEP or SnpEff. Running a few hundred rows through VEP on Ensembl's GRCm38 archive would be a good independent test.

## Results so far (exploratory)

At the peak bin of the 59 loci, the number of genotypes that can be told apart is:

| Genotypes told apart | Degrees of freedom | Loci |
|---|---|---|
| 4 | 3 | 8 |
| 3 | 2 | 2 |
| 2 | 1 | 42 |
| 1 | 0 | 7 |

- **These depend on the rule** (bins of 100 kb; alike at 20 SNPs or fewer), which is a first choice and has not been tuned.
- **A peak is not a point.** The intervals are wide, and the founders often differ elsewhere in an interval whose peak bin looks uniform. `effective_haplotypes_by_locus.txt` gives the shares along each interval.
- **One genotype at a peak does not mean no effect.** A causal variant need not follow its bin (see Limits).

## To rebuild the database

The scripts are written to run from the top folder of Rob's repository, `robwwilliams/bxd_mortality_rates_2026` on GitHub, which is private: ask him for access. Without it, make the same layout by hand: the scripts in `UMHET3/variant_browser/`, and these inputs in `data/local/`:

- `Arends_Supplementary_Table_17_Founder_sequence_variants_18Aug2025.zip` (629 MB);
- `ensembl_102/Mus_musculus.GRCm38.102.gtf.gz` and `ensembl_102/Mus_musculus.GRCm38.cds.all.fa.gz`, from Ensembl release 102;
- `Arends_Supplementary_Tables_10Apr2026/S_Table_1_All_genes_in_loci_overview_Excel.xlsx`;
- `beck_2023/merged_SV_VCF.zip` (123 MB, Zenodo record 7644286) and `ucsc_liftover/mm39ToMm10.over.chain.gz` (51 kB, UCSC);
- `beck_2025/QuicKmer2_bed.zip` (171 MB) and `beck_2025/sedef_SD_annotations.zip` (160 MB), Zenodo record 15723435;
- `ucsc_phylop/mm10.60way.phyloP60way.bw` (5.9 GB, UCSC) and `ensembl_102/vep/mus_musculus_vep_102_GRCm38.tar.gz` (1.4 GB, Ensembl).

| Step | Command | Time on an Apple M-series Mac |
|---|---|---|
| 1 | `sh UMHET3/variant_browser/1_filter_vcf.sh` | 3 minutes |
| 2 | `python3 UMHET3/variant_browser/2_build_database.py` | 1.3 minutes |
| 2b | `python3 UMHET3/variant_browser/2b_add_structural_variants.py` | 15 seconds |
| 2c | `python3 UMHET3/variant_browser/2c_add_impact_scores.py` (needs `numpy`; SIFT also needs `perl`) | 1 minute |
| 2d | `python3 UMHET3/variant_browser/2d_add_copy_number_and_duplications.py` | 20 seconds |
| 2f | `.venv/bin/python -I UMHET3/variant_browser/2f_add_transposon_variants.py` | 10 seconds |
| 2g | `.venv/bin/python -I UMHET3/variant_browser/2g_add_inversions.py` (needs `openpyxl`) | 2 seconds |
| 2h | `.venv/bin/python -I UMHET3/variant_browser/2h_add_variant_ids.py` (needs `eva_release_9/10090_GCA_000001635.6_current_ids.vcf.gz`, 1.1 GB, and `ensembl_102/variation/mus_musculus_structural_variations.vcf.gz`, 28 MB) | 3.3 minutes |
| 2j | `.venv/bin/python -I UMHET3/variant_browser/2j_add_mit_microsatellites.py` (copies v5.3 to v5.4; needs numpy, `mgi/MRK_List2.rpt` and `mgi/PRB_PrimerSeq.rpt` from MGI, and `mm39.2bit`) | 5 minutes |
| 2k | `.venv/bin/python -I UMHET3/variant_browser/2k_add_colony_c57bl6j.py` (copies v5.4 to v5.5; reads `QTL/sub_epochs/input/deep_calls.tsv`) | 10 seconds |
| 2l | `.venv/bin/python -I UMHET3/variant_browser/2l_add_aging_genes.py` (copies v5.5 to v5.6; needs the HAGR downloads and the Alliance orthology file) | 1 minute |
| 2m | `.venv/bin/python -I UMHET3/variant_browser/2m_add_tandem_repeats.py` (copies v5.6 to v5.7; needs `mm39.2bit`) | 35 seconds |
| 2n | `.venv/bin/python -I UMHET3/variant_browser/2n_add_bxd_strs.py` (copies v5.9 to v5.11; needs the two EVA PRJEB61080 files, 4.2 GB and 1 MB) | 30 seconds |
| 2o | `.venv/bin/python -I UMHET3/variant_browser/2o_annotate_bxd_strs.py` (copies v5.11 to v5.12; reads the Ensembl 102 GTF) | 20 seconds |
| 11 | `.venv/bin/python -I UMHET3/variant_browser/11_fetch_dba2j_2008_reads.py` (the 2008 DBA/2J reads from ENA to an external disk: 135 GB of Illumina reads, 313 GB of SOLiD reads; checks every piece and every file's MD5) | hours |
| 13 | `nice -n 10 .venv/bin/python -I UMHET3/variant_browser/13_align_dba2j_2008_reads.py` (the 16 Illumina runs placed on GRCm38 with minimap2; needs `minimap2` and `samtools`) | about a day |
| 13a, 13b | `13a_score_2008_reads.py` (64,000 sampled places, two sequences; plan and predictions first) and `13b_why_predictions_missed.py` (exploratory) | 5 minutes |
| 13c | `nice -n 10 .venv/bin/python -I UMHET3/variant_browser/13c_score_every_doubtful_place.py` (every doubtful or strain-derived allele, every listed sequence; needs `pysam` and `edlib`) | 49 minutes on 8 processes |
| 2zd | `nice -n 10 .venv/bin/python -I UMHET3/variant_browser/2zd_settle_with_2008_reads.py` (copies v5.19 to v5.20 on both assemblies and applies the rule), then step 3 with `WRITE_TABLES = True`, 2s, 2p, 2e, 2zc and step 3 with `WRITE_TABLES = False` | 2 minutes, then 5 |
| 2i | `.venv/bin/python -I UMHET3/variant_browser/2i_flag_b6j_private.py` (copies v5.2_mm10 to v5.3_mm10) | 10 seconds |
| 3b | `DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib .venv/bin/python -I UMHET3/variant_browser/3b_cut_locus_figures.py` (needs `pymupdf` and `cairosvg`) | 2 seconds |
| 3 | `python3 UMHET3/variant_browser/3_export_for_browser.py` (needs `openpyxl`) | 16 seconds |
| 4 | `python3 UMHET3/variant_browser/4_package_for_sharing.py` | 2 seconds |
| 5 | `python3 UMHET3/variant_browser/5_serve.py` | runs until stopped |
| 6 | `python3 UMHET3/variant_browser/6_lift_to_grcm39.py` (needs `numpy`, `ucsc_liftover/mm10ToMm39.over.chain.gz`, 25 kB, and `ucsc_genome/mm39.2bit`, 714 MB, both from UCSC) | 1 minute |
| 6b | `python3 UMHET3/variant_browser/6b_check_grcm39_lift.py` (needs the internet) | 15 seconds |
| 6c | `.venv/bin/python -I UMHET3/variant_browser/6c_grcm39_sources.py` (needs the internet once, for UCSC's gold track) | 30 seconds |

Steps 1, 2, 2b, 2d, 4 and 5 need only awk, unzip and Python's standard library. Step 2c needs numpy, and the Perl that comes with macOS and Linux.

## The database

Two SQLite files hold the same database on two assemblies. Both are database version 5.5, and each name ends in its assembly. Version 5.2 added rs numbers, archive IDs of structural variants and the large inversions to version 5.1. Version 5.3 (12 December 2026) adds the C57BL/6J-private flag and the GRCm39 columns of the next section, and the GRCm39 file now keeps the 2,280 variants where GRCm39's base is not C57BL/6J's. Version 5.4 (12 December 2026) adds the tables `microsatellite` and `b6j_private_bxd_marker`. Version 5.5 (the same day) adds `bxd_colony_c57bl6j`, which corrects the reading of `b6j_private`; nothing else changed.

| File | Assembly | Used by |
|---|---|---|
| `UMHET3_founder_variants_v5.12_mm10.sqlite` | mm10 (GRCm38) | The page, `5_serve.py`, and SQL |
| `UMHET3_founder_variants_v5.12_mm39.sqlite` | mm39 (GRCm39) | SQL, and new data aligned to GRCm39 |

Version 5.1 of the mm10 file is the one shared on 8 December 2026 as `UMHET3_founder_variants_mm10.sqlite` (md5 `1cf54fb6809601f53db096339bc29e99`); `5_serve.py` still reads it, without the IDs. The table below describes it; the GRCm39 file is described after the examples.

| Table | Rows | One row per |
|---|---|---|
| `variant` | 10,614,401 | VCF record: position, the call and read depth of each founder, `confident`, `pattern`, `phylop`, `sift_score` and `sift`, the most severe effect on a gene, `rsid` (EVA's rs numbers, comma-separated in the 6,246 records that have two), and (version 5.3) `b6j_private`, `grcm39_differs`, `grcm39_base` and `grcm39_source` |
| `consequence` | 645,577 | Variant and transcript, for exons and splice sites |
| `gene` | 53,795 | Gene of Ensembl 102 |
| `haplotype_bin` | 25,589 | 100 kb bin: how many SNPs differ between each pair of founders, the groups, and the genotypes told apart |
| `structural_variant` | 91,031 | Structural variant: mm10 start and end, type, length, the callset's ID and GRCm39 position, each founder's genotype, `pattern`, `phylop_max` and `phylop_mean`, tandem repeat, sequence, and the most severe effect on a gene |
| `inversion` | 13 | Region of Supplementary Table 8 of Arends et al. 2026 where recombination is suppressed in one parent of UM-HET3 mice: the founders compared, recombination observed and expected, long-read inversions and segmental duplications near its ends, the loci it overlaps, how alike the two founders are (step 2g) |
| `microsatellite` | 6,504 | MIT (Whitehead) microsatellite marker of MGI (version 5.4): name, MGI ID, cM, placement on GRCm39 and mm10, primers, product sizes, repeat motif, the founders' variants inside (see below) |
| `b6j_private_bxd_marker` | 221 | C57BL/6J-private BXD marker: whether every BXD B haplotype carries the C57BL/6J base, by epoch (version 5.4; ATHENA job `bxd_j_private_markers`, exploratory) |
| `curator_note` | 16 | Curator's note: the variant, author, date, text and source |
| `locus` | 59 | *Vita* or *Soma* locus |
| `founder`, `source` | | The four founders, and where everything came from |

From the command line:

```bash
sqlite3 -header -column UMHET3_founder_variants_v5.7_mm10.sqlite "SELECT id, position, call_C, call_B, call_H, call_D, pattern, detail FROM variant WHERE symbol = 'Rp1' AND function = 'Nonsynonymous' AND confident = 1"
```

From R:

```r
library(DBI)
db <- dbConnect(RSQLite::SQLite(), "UMHET3_founder_variants_v5.7_mm10.sqlite")
dbGetQuery(db, "SELECT chromosome, start, groups, genotypes FROM haplotype_bin WHERE chromosome = '1' AND start < 8000000")
```

### MIT microsatellite markers (step 2j, database 5.4)

Rob: "We should add all of the old Whitehead Lander MIT microsatellite markers into our SQLite if they are not already there as MIT markers. Williams et al. 2001 in Genome Biology had the key ones for RI strains."

- **Source.** MGI's public reports `MRK_List2.rpt` and `PRB_PrimerSeq.rpt` (12 December 2026): 6,504 markers named D<chromosome>Mit<number>, with MGI ID, cM and, for 6,402, a primer pair and product size. MGI gives no genome coordinates for them.
- **Placement.** Each primer pair is run against GRCm39 by in-silico PCR.
  - **Exact pairs:** exact matches on facing strands, amplicon at most 2 kb.
  - **Rescue:** where only one primer matches exactly, its partner is sought within 2 kb with up to 2 mismatches; 461 markers are placed this way, and `status_reason` says so.
  - **mm10:** the amplicon is moved to mm10 with UCSC's chain file.
- **Result.**
  - 5,778 placed (89%), 60 ambiguous (amplified in 2 or more places), 666 unplaced. `status_reason` gives why: 102 have no primer pair at MGI, 432 have one primer matching with no near partner, 36 have a repetitive primer.
  - **Check:** the reference amplicon is within 20 bp of MGI's product size for 99% of placed markers. MGI's size is that of the strain the primers were designed in. A large difference (for example *D1Mit426*, 640 bp against 121) marks a doubtful placement.
  - **The repeat:** in 5,596 placed amplicons the longest perfect tandem repeat has a 2 bp unit (CA or TG).
- **The founders inside each amplicon** (mm10 database): the number of variants and of indels, and which founder contrasts the confident calls show.
  - **860 placed markers** show a confident B/D difference.
  - **Few confident calls:** short reads call length variants in long repeats poorly, so most indels in microsatellites are uncertain. Of the 41 placed markers of the curated BXD genotype file, only 7 show a confident B/D difference, although all segregate in the BXD. Treat "no contrast" as "not called", not "alike".
- **On the page:** type a marker's name (D3Mit189) in the gene box. Markers are drawn in blue in the detail strip, labeled "MIT marker".
- **Not yet:** the Williams et al. 2001 marker set (about 1,600 markers typed in the RI sets) as a flag. Its genotypes are in the paper's additional data files.
- **Run record:** `mit_microsatellites_run_info.txt`.

### C57BL/6J-private variants and GRCm39 (steps 2i, 6, 6c and 2k, databases 5.3 and 5.5)

Andrea Guarracino found BXD markers where GRCm39 carries DBA/2J's base and mm10 C57BL/6J's (12 December 2026). Rob: "Add 1. a flag variable for 'controversial variant'. 2. Add a Note on controversial variant", and "are we adding fields to the SQLite to note these likely de novos".

**A caution first (corrected in version 5.5).** These founders' sequence does not include C57BL/6J: its allele is taken to be mm10's. So "C57BL/6J alone" here means "no sequenced founder carries mm10's base". That covers three kinds of site:
- mutations of the C57BL/6J lineage;
- bases private to the one mouse sequenced for mm10;
- errors of mm10.

The C57BL/6J of the BXD project itself, sequenced with the BXD strains (Sasani et al. 2022), tells the first from the other two.

- **`b6j_private`** (step 2i): 1 where no sequenced founder carries mm10's base. The pattern is "C57BL/6J alone", and C57BL/6NJ carries DBA/2J's allele.
  - **How many:** 8,238 variants (6,011 SNPs, 2,227 indels).
  - **Not the same as "C57BL/6J alone":** the other 2.0 million variants with that pattern are carried by C57BL/6NJ too.
- **`bxd_colony_c57bl6j`** (step 2k, version 5.5): at the 6,011 SNPs, the base the BXD colony's C57BL/6J carries (both libraries homozygous, 3 or more reads):
  - "mm10's base" at 1,914: mutations of the C57BL/6J lineage that the BXD's B parents carried;
  - "other base" at 2,669: mm10's base is private to the reference mouse, or an error;
  - "unclear" at 302; no record at 1,126.
- **`grcm39_differs`, `grcm39_base`** (step 6): 1, and GRCm39's bases, where GRCm39 carries other bases than mm10's. `ref` is mm10's allele in both files. That is 2,280 variants; 1,680 of them are `b6j_private` SNPs.
  - **GRCm39 legitimately corrected mm10 at most of these.** Of the 1,680, the colony's C57BL/6J carries GRCm39's base at 1,129. There mm10's base was private to the reference mouse, or an error.
  - **At 276, GRCm39 replaced a real C57BL/6J base.** The colony carries mm10's base there. Nearly all lie in stretches GRCm39 took from whole-genome-shotgun contigs of a C57BL/6J female sequenced at the Broad Institute about 2010 (project AEKQ02; Gnerre et al. 2011, PMID 21187386), which lacked these mutations. Andrea's 21 BXD markers are of this kind. In the BXD family such mutations mark the epochs of the B parents (`notes/Note_BXD_J_private_markers_12Dec2026.md`); compare *Gabra2*, fixed between 1976 and 1991 (Mulligan et al. 2019, [doi:10.3389/fgene.2019.00188](https://doi.org/10.3389/fgene.2019.00188)).
- **`grcm39_source`** (step 6c): the GRCm39 component holding the site, from UCSC's gold track. Of the 1,680, 785 lie in Broad's contigs (AEKQ02) and 314 in other non-clone sequence. Those kinds of sequence make up 0.15% of GRCm39.
- **On the page,** Flags gives both facts. For example: "GRCm39 carries G here, not mm10's A (GRCm39 took this stretch from Broad's C57BL/6J contigs, AEKQ02090785.1); the BXD colony's C57BL/6J carries mm10's base: a mutation of the C57BL/6J lineage".
- **For anyone comparing B and D on GRCm39:** take neither assembly's base as the B allele without checking. Where `bxd_colony_c57bl6j` is known, it gives the B parents' base.
- **Run records:** `b6j_private_run_info.txt`, `grcm39_sources_run_info.txt` and `colony_c57bl6j_run_info.txt`.

### Variant IDs (step 2h, database 5.2)

- **rs numbers** come from the European Variation Archive (EVA), which has kept mouse rs numbers since dbSNP stopped taking non-human variants in 2017: release 9, GRCm38.p4, current IDs (1.1 GB, md5 checked). A variant takes an rs number when EVA has the same position, reference allele and other allele; indels written with different padding are compared in their shortest form.
  - SNPs: 7,836,021 of 8,404,813 (93.2%) have one; of confident calls, 96.7%.
  - Indels: 1,251,055 of 2,209,588 (56.6%); of confident calls, 84.4%. At another 237,472 indels EVA knows the position but writes other alleles, often the same event placed elsewhere in a repeat. Those get no rs number.
  - **A check against the paper:** 58 of the 59 peak markers of Arends et al. 2026 (Tables 1 and 2) have the rs number the paper gives. The one that differs is the paper's: it gives *Soma1a*'s marker 1_3010272 the rs number of *Vita1a*'s marker 1_3010274, 2 bp away (rs31443144); EVA's rs number for 1_3010272 is rs31719101.
- **Archive IDs of structural variants** (column `archive_id` of `structural_variant`) come from Ensembl release 102's list of mouse structural variants in dbVar and DGVa. The ID is the variant region's (nsv..., esv...). A deletion or inversion matches one of the same type that overlaps it by half of the longer of the two; an insertion matches a precise archived insertion (or mobile-element insertion) within 100 bp. 22,471 of 41,908 deletions, 14,629 of 49,056 insertions and 33 of 68 inversions have one. The archive does not say here which strain carried it, so a match names the same event, not proof that the same founder carries it.
- The run record is `variant_ids_run_info.txt`.

### The database on GRCm39 (v5.3_mm39)

Step 6, `6_lift_to_grcm39.py`, makes it from the mm10 file and the GRCm39 genome in about a minute. It never changes the mm10 file.

- **Same tables, same row ids.** Every position is on GRCm39, and each table keeps its mm10 position in columns named `mm10_...`. So either file converts to the other: `SELECT chromosome, position, mm10_position FROM variant WHERE id = 17755` gives 1, 5194561 and 5124338.
- **How positions were moved.**
  - Short variants, genes, transposon variants and loci move with UCSC's chain file `mm10ToMm39.over.chain.gz`. A short variant is kept only if it maps back to the same mm10 position with the chain file of the other direction.
  - Structural variants, copy number and segmental duplications were called on GRCm39 by their authors. They take those coordinates back, so nothing is lifted twice.
  - Every reference allele is then compared with the GRCm39 sequence (UCSC's `mm39.2bit`). Where they differ, the row is kept and flagged `grcm39_differs` (version 5.3; until 5.2 it went to `not_lifted`).
  - Haplotype bins are counted again from the moved variants, in 100 kb bins of GRCm39.
- **What moved.** 10,612,240 of 10,614,401 short variants (99.98%), 53,739 of 53,795 genes, all 91,032 structural variants, 27,482 of 27,487 transposon variants and all 59 loci. The table `not_lifted` lists the rest, each with its mm10 position and the reason.
- **Proximal Chr 14 is turned around.** GRCm39 holds mm10's Chr 14 from 3.0 to 19.4 Mb (16.4 Mb) on the opposite strand.
  - 88,441 SNPs there have their alleles written on that strand: A as T, C as G.
  - 16,826 indels there are written again from the GRCm39 sequence (17,037 in the genome). VCF writes an indel from the base on its left, and on the other strand that is another base. So each is turned to that strand, then left-aligned on GRCm39, as a VCF writes it.
  - In 10 places two rows now share position and alleles. Each pair is one insertion that the caller wrote twice in mm10, at neighboring positions in a repeat; both rows are in the mm10 file too. Both are kept, so row ids stay those of the mm10 file.
  - No *Vita* or *Soma* locus lies in this stretch. The nearest, *Soma14a*, begins at 20.7 Mb.
- **At 2,280 variants GRCm39 carries another base than mm10's.** Until version 5.2 these were dropped as "GRCm39 corrected mm10". That is right for most of them, but not all: at 276 the BXD colony's C57BL/6J carries mm10's base, so GRCm39 replaced a real C57BL/6J base. Since version 5.3 all are kept, flagged (see *C57BL/6J-private variants and GRCm39*).
- **Checks.** The run records are `grcm39_lift_run_info.txt` (step 6) and `grcm39_lift_checks_run_info.txt` (step 6b, which anyone can run again).
  - **The whole GRCm39 sequence:** every reference allele equals it except the 2,280 flagged `grcm39_differs` (10,609,960 of 10,612,240).
  - **UCSC's sequence service, in seven windows of 20 kb (step 6b, a second reader of the genome):** all 683 reference alleles equal the sequence, among them 339 SNPs and 53 rewritten indels in the turned stretch of Chr 14.
  - **The deleted bases of Ferraj's deletions are GRCm39 sequence, from long reads:** all 75,000 short variants that lie inside one have a reference allele equal to them.
  - **Ensembl's current gene set on GRCm39, 1,000 genes:** Ensembl still holds 917 of them. All 917 overlap our position, 562 with the same start and end, and the strand agrees in 916. The rest differ at an end, as expected where a gene model was revised after release 102.
  - **Each structural variant's mm10 start,** moved by step 6, lands on its own GRCm39 start in 91,009 of 91,032.
- **Limits.**
  - **Variants that GRCm39 itself would add are missing.** Where GRCm39 changed a base of mm10 and all four founders carry mm10's base, GRCm39 differs from every founder there. Those sites were never in the VCF, which was called on mm10. Only calling the founders' reads on GRCm39 finds them.
  - **Gene models are still those of Ensembl release 102,** made on mm10. Each gene's start and end were moved; consequences, SIFT and phyloP are as computed on mm10.
  - **The page reads the mm10 file only.** `5_serve.py` stops with a message if it finds only the GRCm39 file.

## For GeneNetwork

- **The page is static.** In the repository each locus is a file in `data/` that calls `UMHET3_VIEWER.addLocus({...})` with the bins and the variant rows; in the package the same data sit inside the page as blocks of JSON. The order of a row's fields is given at the top of the script in `index.html` and in `3_export_for_browser.py`.
- **`5_serve.py` is a small model of a service.** It answers two questions from the SQLite file, `/api/status` and `/api/region?chr=4&from=148348000&to=148658000`, and returns rows in the page's own format. The page uses it when it is there, and its own data when it is not. A hosted version (the GeneNetwork Variant Browser reading this SQLite file, or Datasette) would give everyone one address, and could let people share notes.
- **The founder is BALB/cByJ,** not the BALB/cJ of the GeneNetwork Variant Browser.

## Limits

- **Indels are mostly marked uncertain.** 81% of SNPs pass the confident rule, but only 25% of indels do. Of the indels that fail, 97% have a heterozygous call in some founder. Many of those lie in runs of a single base, where calls are unreliable, but real indels fail too: only 190 of 561 frameshifts pass, and the known 2 bp deletion in *Hc* of DBA/2J is one that fails. So an uncertain row is not a false row, and not a true one either: the page shows uncertain coding indels and stop codons in gray (1,825 rows over the 59 loci) for a person to judge. Set "Uncertain calls" to "show all" to see the uncertain rows of other kinds.
- **Structural variants come from another source** than the short-read variants: long-read assemblies, one haplotype per strain. They start at 50 bp, so shorter indels come from the short reads alone. 1.1% of them could not be moved to mm10.
- **"All four alike" needs read depth to confirm.** The VCF holds variants only, so a bin with no variants may be shared by all four founders or may not have been sequenced well.
- **A causal variant need not follow its bin.** A new mutation or a structural variant can differ between founders that share the haplotype around it.
- **C57BL/6J against C57BL/6NJ.** At 15,793 sites C57BL/6NJ carries another allele than the reference; those rows are flagged. Where BALB/cByJ, C3H/HeJ and DBA/2J carry that allele too (8,264 confident sites), the variant is private to C57BL/6J or is an error in the reference.
- **The BXD view starts from the founders' file.** From database 5.17 the sequenced BXD strains settle DBA/2J's doubtful calls and add the variants on D that the file lacks. Mutations that arose within the BXD family after it was founded (Sasani et al. 2022) are still not shown. The strip's counts use SNPs that are confident in all the sequenced founders, so they can be a little lower than the table's.
- **One transcript is shown per variant:** the one with the most severe effect, then a CCDS transcript, then the longest coding sequence. The `consequence` table has the others.
- **The database on GRCm39 has limits of its own,** listed under *The database on GRCm39*: gene models made on mm10, and no variants at bases that GRCm39 corrected.
- **The Index changes** if the database is rebuilt with other filters. Quote chromosome and position with it.

## Not built yet

- The BXD family's definitive loci: the thresholds, levels and names of the 35 draft loci are still to be agreed. A GRCm39 edition of the page.
- Newer impact scores: ESM, a protein language model, for missense changes; GPN-Star (GRCm39) or AlphaGenome (mm10, API key, non-commercial) for short lists of noncoding candidates. None of them scores structural variants in mouse.
- For the database on GRCm39: gene models made on GRCm39 (a later Ensembl release), and a page that reads it.
- Telomere-to-telomere genomes of the four founders, and the CBHD pangenome. The design allows one database file per assembly.
- Read depth per founder.
- Notes shared between people.
- A check against VEP.

## References

### Sequence of the founders

- **Arends D, Ashbrook DG, Roy S, … Miller RA, Williams RW (2026).** Dynamics of genetic and somatic trade-offs in ageing and mortality. *Nature* 654:437. [doi:10.1038/s41586-026-10407-9](https://doi.org/10.1038/s41586-026-10407-9). The founders' VCF (Supplementary Table 17) and the loci.
- **Keane TM, Goodstadt L, Danecek P, et al. (2011).** Mouse genomic variation and its effect on phenotypes and gene regulation. *Nature* 477:289–294. [doi:10.1038/nature10413](https://doi.org/10.1038/nature10413). The Sanger Mouse Genomes Project: the reads of C57BL/6NJ, C3H/HeJ and DBA/2J.
- **Lilue J, Doran AG, Fiddes IT, et al., Keane TM (2018).** Sixteen diverse laboratory mouse reference genomes define strain-specific haplotypes and novel functional loci. *Nat Genet* 50:1574–1583. [doi:10.1038/s41588-018-0223-8](https://doi.org/10.1038/s41588-018-0223-8). The short reads behind the copy number of C3H/HeJ and DBA/2J, as cited by Francoeur et al.
- **Beierle JA, Yao EJ, Goldstein SI, et al., Bryant CD (2022).** Genetic basis of thermal nociceptive sensitivity and brain weight in a BALB/c reduced complexity cross. *Mol Pain* 18:17448069221079540. [doi:10.1177/17448069221079540](https://doi.org/10.1177/17448069221079540). The reads of BALB/cByJ, as cited by Arends et al.
- **Ferraj A, Audano PA, Balachandran P, et al., Beck CR (2023).** Resolution of structural variation in diverse mouse genomes reveals chromatin remodeling due to transposable elements. *Cell Genomics* 3:100291. [doi:10.1016/j.xgen.2023.100291](https://doi.org/10.1016/j.xgen.2023.100291). The structural variants, from long-read assemblies; callset on Zenodo, record 7644286 ([doi:10.5281/zenodo.7644286](https://doi.org/10.5281/zenodo.7644286)), CC BY 4.0.
- **Francoeur ER, Audano PA, Ferraj A, Balachandran P, Beck CR (2025).** Segmental duplication-mediated rearrangements alter the landscape of mouse genomes. *bioRxiv* preprint, version 1. [doi:10.1101/2025.07.18.665526](https://doi.org/10.1101/2025.07.18.665526). The copy number of C3H/HeJ and DBA/2J and the reference's segmental duplications, from Zenodo record 15723435 ([doi:10.5281/zenodo.15723435](https://doi.org/10.5281/zenodo.15723435)), CC BY 4.0; and the *Gal3st2b* deletion, from its Supplementary Figure 4C.
- **Nellåker C, Keane TM, Yalcin B, et al. (2012).** The genomic landscape shaped by selection on transposable elements across 18 mouse strains. *Genome Biology* 13:R45. [doi:10.1186/gb-2012-13-6-r45](https://doi.org/10.1186/gb-2012-13-6-r45). The transposable-element variants of C3H/HeJ and DBA/2J (Additional file 13), CC BY 2.0.

### Reference genome and gene models

- **Church DM, Goodstadt L, Hillier LW, et al. (2009).** Lineage-specific biology revealed by a finished genome assembly of the mouse. *PLoS Biol* 7:e1000112. [doi:10.1371/journal.pbio.1000112](https://doi.org/10.1371/journal.pbio.1000112). The C57BL/6J reference genome.
- **Howe KL, Achuthan P, Allen J, et al. (2021).** Ensembl 2021. *Nucleic Acids Res* 49:D884–D891. [doi:10.1093/nar/gkaa942](https://doi.org/10.1093/nar/gkaa942). Ensembl release 102, the gene models and SIFT scores used here.

### Methods and scores

- **Danecek P, Bonfield JK, Liddle J, et al. (2021).** Twelve years of SAMtools and BCFtools. *GigaScience* 10:giab008. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008). bcftools, which called the founders' variants.
- **Ebert P, Audano PA, Zhu Q, et al. (2021).** Haplotype-resolved diverse human genomes and integrated analysis of structural variation. *Science* 372:eabf7117. [doi:10.1126/science.abf7117](https://doi.org/10.1126/science.abf7117). PAV, which called the structural variants.
- **Pollard KS, Hubisz MJ, Rosenbloom KR, Siepel A (2010).** Detection of nonneutral substitution rates on mammalian phylogenies. *Genome Res* 20:110–121. [doi:10.1101/gr.097857.109](https://doi.org/10.1101/gr.097857.109). phyloP.
- **Vaser R, Adusumalli S, Leng SN, Sikic M, Ng PC (2016).** SIFT missense predictions for genomes. *Nat Protoc* 11:1–9. [doi:10.1038/nprot.2015.123](https://doi.org/10.1038/nprot.2015.123). SIFT.
- **UCSC Genome Browser downloads** (hgdownload.soe.ucsc.edu): the chain file `mm39ToMm10.over.chain.gz` and the phyloP track `mm10.60way.phyloP60way.bw`.

### Cited in the Curator's Notes

- **Anderson MG, Smith RS, Hawes NL, et al. (2002).** Mutations in genes encoding melanosomal proteins cause pigmentary glaucoma in DBA/2J mice. *Nat Genet* 30:81–85. [doi:10.1038/ng794](https://doi.org/10.1038/ng794).
- **Bowes C, Li T, Frankel WN, et al. (1993).** Localization of a retroviral element within the rd gene coding for the beta subunit of cGMP phosphodiesterase. *Proc Natl Acad Sci USA* 90:2955–2959. [doi:10.1073/pnas.90.7.2955](https://doi.org/10.1073/pnas.90.7.2955).
- **Ema M, Ohe N, Suzuki M, et al. (1994).** Dioxin binding activities of polymorphic forms of mouse and human arylhydrocarbon receptors. *J Biol Chem* 269:27337–27343. [PMID 7961644](https://pubmed.ncbi.nlm.nih.gov/7961644/).
- **Poltorak A, He X, Smirnova I, et al. (1998).** Defective LPS signaling in C3H/HeJ and C57BL/10ScCr mice: mutations in *Tlr4* gene. *Science* 282:2085–2088. [doi:10.1126/science.282.5396.2085](https://doi.org/10.1126/science.282.5396.2085).
- **Shibahara S, Okinaga S, Tomita Y, et al. (1990).** A point mutation in the tyrosinase gene of BALB/c albino mouse causing the cysteine→serine substitution at position 85. *Eur J Biochem* 189:455–461. [doi:10.1111/j.1432-1033.1990.tb15510.x](https://doi.org/10.1111/j.1432-1033.1990.tb15510.x).
- **Wetsel RA, Fleischer DT, Haviland DL (1990).** Deficiency of the murine fifth complement component (C5). A 2-base pair gene deletion in a 5'-exon. *J Biol Chem* 265:2435–2440. [PMID 2303408](https://pubmed.ncbi.nlm.nih.gov/2303408/).
- **Yokoyama T, Silversides DW, Waymire KG, et al. (1990).** Conserved cysteine to serine mutation in tyrosinase is responsible for the classical albino mutation in laboratory mice. *Nucleic Acids Res* 18:7293–7298. [doi:10.1093/nar/18.24.7293](https://doi.org/10.1093/nar/18.24.7293).

### Related sequence

- **Wang X, Agarwala R, Capra JA, et al., Williams RW (2010).** High-throughput sequencing of the DBA/2J mouse genome. *BMC Bioinformatics* 11(Suppl 4):O7. [biomedcentral.com/1471-2105/11/S4/O7](http://www.biomedcentral.com/1471-2105/11/S4/O7). The DBA/2J genome of the University of Tennessee Health Science, from SOLiD and Illumina reads. From database 5.20 its Illumina reads (SRA009489) settle DBA/2J's doubtful calls; the SOLiD reads are not used yet.
- **Wang X, Pandey AK, Mulligan MK, et al., Williams RW (2016).** Joint mouse–human phenome-wide association to test gene function and disease risk. *Nat Commun* 7:10464. [doi:10.1038/ncomms10464](https://doi.org/10.1038/ncomms10464). The DBA/2J variants behind the BXD family's ~5 million segregating sequence variants.
- **Sasani TA, Ashbrook DG, Beichman AC, et al. (2022).** A natural mutator allele shapes mutation spectrum variation in mice. *Nature* 605:497–502. [doi:10.1038/s41586-022-04701-5](https://doi.org/10.1038/s41586-022-04701-5). Whole genomes of the BXD strains, with the new mutations that arose in each; a future source for the BXD view.

## Versions

- **Database 5.20, 30 December 2026** (with page version 23.69, which is not in this repository). DBA/2J's doubtful calls settled by a second DBA/2J sample: see *DBA/2J's calls settled by a second DBA/2J sample*. Rob Williams, 30 December 2026: "Yes, build 5.20". 292,812 doubtful calls became sure calls of an allele, 12,578 doubtful reference calls became sure, 13,317 alleles of the strains that had been kept apart became rows of `variant`, and 5,370 calls of the callset were withdrawn. New: table `dba2j_2008_allele`, and columns `dba2j_2008_reads`, `dba2j_2008_allele`, `dba2j_2008_with` and `dba2j_2008_without` in `variant` and `bxd_variant`. Confident for all four founders: 8,017,810 variants; DBA/2J surely differs from C57BL/6J at 6,374,640 SNPs and short indels.
- **Database 5.18, 29 December 2026** (with page version 23.58, which is not in this repository). The DBA/2J variants that the sequenced BXD strains added are rows of the main table: see *The strains' variants join the main table*. Rob Williams, 29 December 2026: "Given the evident lack of an epoch effect I think we can merge these 'BXD' variants into the main DBA/2J founder database." 205,758 variants moved into `variant` (`in_callset = 0`) after a comparison of sequences; 78,245 alleles stay apart. Confident variants between C57BL/6J and DBA/2J: 6.13 million.
- **Database 5.17, 28 December 2026** (with page version 23.57, which is not in this repository). The sequenced BXD strains settle DBA/2J's alleles: see *DBA/2J's alleles, settled by the BXD strains*. DBA/2J's call made sure in 300,153 rows; 109,255 SNPs and 112,306 short indels added that the founders' callset lacks; confident variants between C57BL/6J and DBA/2J rise from 5.63 to 6.15 million. The design is Rob Williams's.
- **Version 23.46, 13 December 2026; database 5.12.** The BXD STRs on the gene models, and the new ones as rows of their own (Rob: "how many will impact coding sequence or splice sites or promoter sequence? Those are the ones to highlight in some different color ... we should probably have some quality metric for Is this Really a Coding Exon?").
  - **Step 2o** places every BXD repeat on Ensembl 102. Its region is coding, splice site (within 8 bp of intron beside an internal exon boundary), 5' or 3' UTR, noncoding exon, promoter (within 1 kb upstream of a basic transcript's start), intron or intergenic. For a coding repeat it adds:
    - **the effect:** in-frame or frameshift, from DBA/2J's length against C57BL/6J's;
    - **`exon_support`,** "is this really a coding exon?": CCDS (the Consensus CDS set, agreed by NCBI, Ensembl, UCSC and the Sanger Institute); else transcript support level 1 or 2; else weak (TSL 3 to 5, or an incomplete model);
    - **`coding_transcripts`,** how many of the gene's coding transcripts include the exon.
  - **The repeats new to the database.** Of the 2,155 where the founders differ but no founder short variant lies, 32 lie in a founder structural variant, leaving 2,123. By region: coding 5, splice site 2, promoter 46, 3' UTR 29, noncoding exon 35, intron 993, intergenic 1,013.
    - **The coding five:** *Adgrb2* (GAG)6→5, in-frame, CCDS, 7 of 7 transcripts; *Folh1* (ATTGATTG)3→5, frameshift, CCDS, 2 of 2; *Myo19* 30 bp unit 9→4 copies, in-frame 150 bp, CCDS, 1 of 2; *Sbp* 15 bp unit 3→4, in-frame, CCDS, 5 of 7; *Gm10959* (AAAC)3→4, frameshift, weak, 1 of 1.
    - **The splice two:** *Junos* and *Eml6*.
    - **Check the reads** before believing a frameshift in a CCDS exon: these are GangSTR calls on short reads.
  - **On the page** they are rows of their own, with "STR" IDs: blue, and peach when they touch a coding exon, a splice site or a promoter. Only C57BL/6J and DBA/2J are genotyped, so CBy and C3H are blank. Type has a new choice, *BXD tandem repeats new to the database*, and Domain a new category, Promoter.
- **Version 23.45, 13 December 2026; database 5.11.** Words (Rob: "By founder alleles we mean BXD-strain specific alleles. Founder is a term we restrict mainly to the core inbred strains"). C57BL/6J and DBA/2J are the BXD family's founders, not its "parents", and a length seen only in BXD strains is a **BXD-specific allele**. The column `bxd_str.neither_parent` is now `bxd_specific`, and the Flags say "a BXD-specific allele (a length neither founder carries)". Database 5.11 replaces 5.10, and Andrea's package is now `BXD_STRs_Maksimov2023_13Dec2026_v2.zip`; nothing else changed.
- **Version 23.44, 13 December 2026; database 5.10.** The STR genotypes of the BXD family from Rob's paper (Maksimov et al. 2023, *Genome Research* 33:689; EVA PRJEB61080), step 2n. Rob: "These are BXD specific variants. They belong in our pangenome graph of the BXDs and Andrea will want them."
  - **The data:** GangSTR calls for C57BL/6J, DBA/2J and 152 BXD samples at the 76,867 repeats that vary (units of 2–6 bp, STRs, and 7 bp or more, VNTRs; no homopolymers).
    - C57BL/6J and DBA/2J differ at 26,161 of them.
    - At 5,061, some BXD strain carries a BXD-specific allele, a homozygous length that neither founder has: candidate new mutations, by a simpler test than the paper's haplotype-aware count.
  - **Tables** `bxd_str` (one row per repeat, with each sample's copy number) and `bxd_str_sample`.
  - **The link to the founders:** 55,087 founder indels lie in one of these repeats (column `variant.bxd_str_id`). Their Flags give the BXD copy numbers, and Type has a new choice, *Tandem repeats that vary in the BXD family*.
  - **The same repeats on their own,** for the BXD pangenome and for Andrea: `BXD_STRs_Maksimov2023_13Dec2026_v1.zip` (11 MB) holds a small SQLite, a tab-separated table with one column per sample, and a README.
  - **A warning kept with the data:** the samples labeled BXD77 and BXD68 are BXD75 and BXD34 by genotype.
- **Version 23.43, 13 December 2026; database 5.9.** Errors of omission in recent papers (Rob: "we should fix all the errors of omission that we can find in recent BXD papers"). Three published C57BL/6J variants were already in the callset but unlabeled; each now has a Curator's Note:
  - **n-Tr20** (Ishimura et al. 2014): `chr1:173,390,379 T>C`, base 51 of the brain-specific tRNA-Arg-UCU (absent from Ensembl 102's gene models). C57BL/6J alone carries T. It lies in Qrr1 and *Vita1d*.
  - ***Gabra2*** (Mulligan et al. 2019): `chr5:71,014,638 TAAA>TAAAA`, the single-base deletion beside a splice acceptor, present only in C57BL/6J. It lies in *Vita5a*.
  - **The *Comt* B2 SINE** (Li et al. 2010; Kember et al. 2010): `chr16-18226058-DEL-237`, 237 bp in the 3' UTR, carried by C57BL/6J and BALB/cByJ (pattern C=B | H=D). It segregates in the BXD family but not among UM-HET3 mice.
  - **Database 5.9** is 5.8 with these three notes (table `curator_note`, both assemblies).
- **Version 23.42, 13 December 2026; database 5.8.** A question for students that checks a paper against the browser (Rob: "can you put your finger on the variants that the authors describe in this paper?"): **Extra credit: can you put your finger on the variants of a published paper?** It searches *Msh3* for Maksimov et al. 2023.
  - **What matches.** In the BXD view, Function Nonsynonymous lists exactly the paper's four *Msh3* missense variants, rs48140189 among them. The three synonymous variants, *Atg10*'s in-frame insertion rs230013535 and *Zcchc9*'s stop-lost are all present.
  - **What doesn't.** The paper's two *Cmya5* frameshifts and its *Msh3* splice variant are not in the founders' callset. Students are asked why two sources can disagree, and how they would check.
  - **Database 5.8** is 5.7 with the Curator's Note on *Msh3*'s IAPLTR2a (table `curator_note`, both assemblies); nothing else changed.
- **Version 23.41, 13 December 2026.** Tandem repeats named as in Rob's paper on STR mutation in the BXD family (Maksimov et al. 2023, *Genome Research* 33:689): **STRs** (short tandem repeats, units of 1 to 6 bp) and **VNTRs** (variable number tandem repeats, units of 7 bp or more), without "microsatellite" and "minisatellite", whose boundary varies by author. The split is unchanged and matches that paper's reference set of mm10 repeats.
  - A Curator's Note on `chr13-92484545-DEL-387` in *Msh3*: it is the 387 bp IAPLTR2a retrotransposon of C57BL/6J that the paper found, in the nonsense-mediated-decay transcript ENSMUST00000190393. C57BL/6J and C3H/HeJ carry it; BALB/cByJ and DBA/2J lack it. *Msh3* lies under that paper's Chr 13 locus for STR expansions (79.7-93.4 Mb) and inside *Vita13a* and *Soma13b* (exploratory: no link to lifespan is tested).
- **Version 23.40, 13 December 2026.** Both buttons read **Go** (Rob: "both tabs should read Go for consistency"). Each is joined to its own box, the search box or the Mb boxes, and acts on that box alone, so one word serves both.
- **Version 23.39, 13 December 2026.** On a phone the version beside the title no longer splits across two lines (Rob's screenshot: "version" on one line, "23.37" on the next).
- **Version 23.38, 13 December 2026.** The acronym is **LGVB** (Locus & Genome Variant Browser), and the files carry it: the package is `LGVB_Mouse_UMHET3_BXD_13Dec2026_v23.38.zip` and the page inside it `LGVB_Mouse_UMHET3_BXD.html`. `5_serve.py` still finds the page of an older package. The databases keep their names (`UMHET3_founder_variants_v5.12_mm10.sqlite`), and so does this folder of the repository (`UMHET3/variant_browser`), since many scripts and notes point to it.
- **Version 23.37, 13 December 2026.** A new name (Rob: "VB is unsearchable and 'variant browser' is too generic. What we are building is a generic 'Locus & Genome Variant Browser' in bold and then a colon followed by the species and families"). The title is now **Locus & Genome Variant Browser**: Mouse UM-HET3 and BXD Families, on the page, in the browser tab and here. The species and families follow the colon, so other species can join later. The package and file names keep the old form until the acronym is settled.
- **Version 23.36, 13 December 2026.** The line under the title, consistent (Rob: "consistent in capitalization and colors"; "add a colon and the Name of the database that is or is not connected"). Four links in one style, sentence case and link blue: *Start here · Read me · Sources and credits · Database connected: UMHET3_founder_variants_v5.7_mm10*. Opened without its database, the last one reads *Database not connected: the page holds part of UMHET3_founder_variants_v5.7_mm10*. A click on either says what it means in the answer panel. The separate "Database v5.7_mm10 (GRCm38)" is gone, since the link names it. (Version 23.35 was an intermediate step.)
- **Version 23.34, 13 December 2026.** Less clutter at the top (Rob: "We want to declutter if we can"): the sentence on the database behind the page is now two green words, *database connected*, with the sentence in their hover; the version is no longer repeated in the line under the title.
- **Version 23.33, 13 December 2026.** The version beside the page title, in small gray type ("version 23.33"); pointing at it gives the date (Rob).
- **Version 23.32, 13 December 2026.** The Mb boxes round what the page fills in to 1,000 bp (Rob: "lets round the boundaries ... to the broader 1000 bp by default. The user can of course enter to the bp if they want"). Rounding is outward, so nothing at the edges drops out: *Vita2b*'s 110.880805 to 130.883989 opens as 110.880 to 130.884, still with every one of its variants. The same holds after a gene search, zooming, panning or dragging on the strip. What a reader types is kept to the base. Examples now use one decimal (148.3).
- **Version 23.31, 13 December 2026.** Megabases explained, and ranges at one precision (Rob).
  - **Megabases:** the line at the top now says positions are in megabases (Mb: millions of DNA bases) on mm10 ("Not everyone will know what an Mb [is]"). The range boxes are labeled *Megabases (Mb), from and to*.
  - **Ranges:** both ends of a range carry the same decimals ("Chr 4: 148 to 148.9 Mb ... should ideally be 148.0 to 148.9"). This applies on the locus line, in the Locus menu, the alerts, the browse lanes, the messages and the boxes themselves.
- **Version 23.30, 13 December 2026.** "Family", not "cross" (Rob: "we want all users to think of a cross as the more familiar idea of a family ... This emphasizes the human equivalent"). The first menu is now **Family**: the UM-HET3 family and the BXD family.
  - **UM-HET3**, in Rob's words, "is an enormous full sibship (all animals are genetically full brothers and sisters) with the same genetic parents".
  - **The BXDs** "are an odder family—a family in which each offspring is a large number of monozygotic twins, triplets, quadruplets, quintuplets...".
  - Both descriptions are in the hovers of the menu and of the words UM-HET3 and BXD.
- **Version 23.29, 13 December 2026.** One button per box (Rob: "How do we bind the Go button clearly to either or function? What happens if the functions are in conflict?"). Until now Go acted on whichever box had been typed in last, the search box or *Mb, from and to*, and nothing said which.
  - **Go**, joined to the search box, only searches. **Show**, joined to the Mb boxes, only shows their stretch; Enter in either Mb box does the same.
  - **No conflict:** the page shows one stretch at a time, the last asked for, and both boxes then describe it. A search fills in the Mb boxes with the gene's stretch; Show clears any text left unsearched in the search box, and the message says so.
- **Version 23.28, 13 December 2026.** The table, after Rob's test drive.
  - **Colored bases by default** (Rob: "most users will like the colored base pair display better as a default"). The switch now sits just above the strain columns: **A C G T** colors each cell by its base, **same as B6?** by whether it matches C57BL/6J, the reference. The column heads stay strain names (CBy, B6, C3H, D2): the cells are each strain's own sequence.
  - **An off button on every column head:** point at a head and click its ×. The message box names the hidden column and offers **Show it again**; any hidden column comes back with *Choose and order columns*.
  - **Picked rows:** a pop-up at the bottom left counts them and offers **Export to a text file** (tab-separated, with the columns shown), also by the shortcut Option-E (Alt-E on Windows and Linux). **Export to CSV** follows the picks too (Rob: "if the user selects a subset then only those are exported"): with rows picked it saves only them, and says so on the button; with none, every row listed.
- **Version 23.27, 13 December 2026; database 5.7.** Finer kinds of variant (Rob: "Indels are listed in our pulldown. But don't we have finer granularity. Can I search for CA or CAG VTRs or LINEs or SINEs").
  - **Type** adds: transposons by family (SINEs such as B1 and B2; LINEs such as L1; LTR retrotransposons such as IAP, MaLR, ETn, MuLV and VL30; from Nellaker et al. 2012, step 2f), and tandem repeats: microsatellites (STRs, units of 1 to 6 bp) and minisatellites (VNTRs, units of 7 bp or more), among both short indels and structural variants.
  - **Repeat motif**, a new box beside Type: type a unit such as CA or CAG. Every way of writing a repeat counts (CA finds AC, TG and GT: one repeat read from another start or the other strand).
  - **Flags** say it in words: "changes a tandem repeat of CA, 15 copies in GRCm39: a microsatellite (STR, short tandem repeat)".
  - **Database 5.7 (step 2m).** A short indel changes a tandem repeat when the stretch it gains or loses is whole copies of a unit and the reference carries that unit in tandem where the indel sits: at least 6 copies for a 1 bp unit, 4 for 2 bp, 3 for 3 to 6 bp (a microsatellite, STR), or 2 for a unit of 7 bp or more (a minisatellite, VNTR). New columns of `variant`: `repeat_unit`, `repeat_copies` (counted on GRCm39, the only genome on disk), `repeat_motif` (the first spelling in alphabetical order), `repeat_class`; of `structural_variant`: `repeat_motif`, `repeat_class`, for the tandem repeats step 2b called. Of 2,208,768 short indels, 764,546 change a microsatellite and 16,311 a minisatellite; CA repeats (motif AC) are 172,868 of them and CAG repeats (motif AGC) 1,572. See `tandem_repeats_run_info.txt`.
  - On the page itself (opened from the file, without the database), the whole interval lists only coding, splice-site and UTR variants and the structural variants, so most repeats appear only near the peak; with the database behind the page, a region or gene lists them all.
- **Version 23.26, 13 December 2026.** Every action shows that it happened (Rob: "We need to make sure that an action either generated a visible response or an error message"): Whole interval, Peak ± 0.25 Mb and Reset say what they did, with the new count, and flash; an error anywhere in the page is shown in the message box.
- **Version 23.25, 13 December 2026.** The green aging badges are clickable (Rob: "Nothing happens when I click on the green tags"): a click lists the gene's HAGR entries in the answer panel, each linked to its source (GenAge human and model-organism pages, GenDR by number, PubMed for LongevityMap and CellAge).
- **Version 23.24, 13 December 2026.** Tour step 7 and the search question say "and press Enter or click Go" (Rob).
- **Version 23.23, 13 December 2026.** Rob's corrections: a locus is a stretch of DNA containing variants that contribute to differences in lifespan and mortality risk, so the C=B | H=D variants "cannot contribute to differences in lifespan among UM-HET3 mice, although other variants in the same locus may" (not "cannot cause a locus"). The pattern notation is explained in the answer and in a hover on the Pattern menu: = means "carry the same base", and | separates the mother's pair from the father's.
- **Version 23.22, 13 December 2026.** The question "Can a variant be invisible in this cross?" rewritten along Rob's lines as "Do the same DNA differences modulate lifespan in mouse and human families?": answered at once (usually not precisely the same differences, but often the same genes and networks), told in haplotypes rather than founder strain names, with the family analogy and a link to GenAge. The locus summary still opens collapsed; the page remembers if a reader opens it.
- **Version 23.21, 13 December 2026.** Locus notes in roman, not italic, apart from the locus names in them (Rob: italics are not needed "unless we let the reader know why"). Locus names written as Rob writes them in text, "Chr 2" and "136 Mb" (BXD highfat Chr 2 136 Mb); the names in the data keep their form, and typed names match either way.
- **Version 23.20, 13 December 2026.** No black window frame on the strip when the table lists the whole interval (Rob: "the frame and color bars are off a tiny bit on the left side"). The interval's ends fall inside the first and last bins, so the frame sat a few pixels inside the bars; it is now drawn only for a narrower window.
- **Version 23.19, 13 December 2026.** The hover card on the strip opens to the left of the cursor (Rob), so the answer panel at the bottom right no longer hides it; where there is no room on the left it opens to the right, and where it fits on neither side it hugs the left edge of the window.
- **Version 23.18, 13 December 2026.** The founders hover names the parents as F1 hybrids (Rob): the F1 mother (CB-type) gives C or B, the F1 father (HD-type) gives H or D, segment by segment.
- **Version 23.17, 13 December 2026.** Every acronym written out for newcomers, hovers included (Rob: "Explain all acronyms even in the hovers"): UM-HET3, BXD, LOD, QTL, SNP, indel, SV, Mb, mm10, GRCm38, Chr, DNA, SIFT, phyloP, HAGR and its databases, CC BY. New words to know: UM-HET3, Mb, BXD, HAGR. G×Sex redefined in Rob's terms: males and females differ at almost every locus; the × marks an interaction surprise, effects that differ in an antagonistic, non-linear (unexpected) way, as at Vita2b. Table hovers spell out bp, kb, UTR, PAV, dbVar, DGVa and GRCm39. T-age, in Rob's words: T stands for truncation age, the youngest age allowed in a survival analysis.
- **Version 23.16, 13 December 2026.** Tour step 7 names the blue Go button (Rob).
- **Version 23.15, 13 December 2026.** Tour step 4 and the question on parents corrected (Rob: the whole chromosome is not inherited from a BALB/cByJ or C57BL/6J mother): each mouse inherits unique segments from its mother's egg (C or B founder) and its father's sperm (H or D founder), and the founders share many segments. Step 4 ends with Rob's question: why is the B6 purple stripe uninterrupted?
- **Version 23.14, 13 December 2026.** The answer to "What am I looking at?" in Rob's words, with a line telling the reader to scroll down to the colored strip.
- **Version 23.13, 13 December 2026.** For newcomers, after Rob test-drove the student version: the answer to a question jumped out of sight when the page scrolled to the part it explains ("the screen just changed position to a TOTALLY intimidating and hyperdense view"), and "we need to ease them into the complexity. Maybe a 60 second video".
  - **Answers float.** The answer to a question now sits in a panel pinned to the bottom right of the window, so it stays in view whatever the page scrolls to; × closes it.
  - **Take the one-minute tour** (first button under "New here?"): eight steps, each lighting up one part of the page and dimming the rest: the locus line, the LOD bands, the founder rows, the mother's and father's rows, genotypes and structural variants, the table, the search box, and the questions. Back and Next move between steps. A tour in the page, rather than a video, stays true to the page as it changes.
- **Version 23.12, 13 December 2026; database 5.6.** Genes tied to aging by the Human Ageing Genomic Resources of João Pedro de Magalhães (HAGR, genomics.senescence.info; CC BY 3.0, cite de Magalhães et al. 2024, *Nucleic Acids Research* 52(D1)). Rob: Supplementary Table 1 of Arends et al. 2026 "lists which genes have been tagged by other researchers as potentially involved in aging in other species"; "we could add this as an optional table that the program would load automatically for this 'lifespan' focused VB".
  - **Resources:** GenAge model organisms and human (build 21), LongevityMap (build 3), GenDR (build 4) and CellAge (build 3), downloaded 13 December 2026. DrugAge lists compounds, not genes, and is left out.
  - **Mouse genes:** a mouse entry is taken as it is; a human, worm, fly or budding-yeast entry goes to its mouse orthologs in the Alliance of Genome Resources' combined orthology (release 9.0.0, stringent, best scoring in either direction). 3,338 mouse genes in all; fission yeast and a few other species are left out (`aging_genes_run_info.txt`).
  - **On the page:** a badge after the gene's name, dark green if the gene (or an ortholog) is in GenAge, light green for the other resources only; point at it for the entries. Function has two new choices: *In a gene of GenAge (HAGR)* and *In any aging-related gene (HAGR)*. The list is `data/aging.js`, built by step `2l_add_aging_genes.py`.
  - **Database 5.6** adds the same list as table `aging_gene` (symbol, resource, build, release date, source species and symbol, via, detail, reference). The browser does not need it; it is for SQL.
- **Version 23.11, 13 December 2026.** Stage 1 of an agent-ready browser (`notes/Plan_VB_Agent_Ready_13Dec2026_v1.1.md` in the repository), for newcomers as well as experts. Rob: "Imagine a VB that has to support 1000 QTLs. The pull-down then will fail"; "if I am looking around the Vita2b locus I want to know if there is any signal there in the BXDs almost as an ALERT"; and of a search box, "That will work for a domain expert, but how about for a newbie?"
  - **New here? Start with a question.** Seven questions above the Selection tools (open on a first visit). Each sets the page, says what to look at and what to try next, and flashes the place to look; words such as LOD, T-age, founders and haplotype show their meaning on hover. The question on the BXD family comes last, as extra credit.
  - **One search box.** The gene box also takes a locus name (Vita2b, BXD Vita1a), and its suggestions list loci before genes.
  - **An alert under the locus line.** It names every locus of the other cross that overlaps the one in view ("BXD signal here too"), and loci of the same cross ("Also here"), with how many Mb they share. A click goes there, switching the cross.
  - **Browse all loci by chromosome.** Under the locus title: every locus of a chromosome, of both crosses, as bars to scale.
  - **Two questions `5_serve.py` now answers, for agents as for the page:** `/api/search?q=` (loci and genes) and `/api/loci?chr=&from=&to=` (loci overlapping a stretch, in Mb).
- **Version 23.10, 13 December 2026.** The card over the bands follows the row under the cursor (Rob: "humans would expect to see changes in the hover box when they change from one row to the next ... I wanted to see the linkage score flip or change in some way between rows"). Under the place, a line names the row: a small map of the rows with this one in red, the row's name on a chip in the color its LOD has on the strip, and its LOD here and at the nearest marker. In every line of the card, that row's values are marked and the others dimmed; the card's left edge takes the same color. On the strip, the row is outlined and its label turns bold red. The BXD bands (chow, high fat, G×Diet) do the same. The database is unchanged (5.5).
- **Version 23.9, 12 December 2026; database 5.5.** A correction. The founders' sequence does not include C57BL/6J, so `b6j_private` also marks bases private to the mouse sequenced for mm10 and errors of mm10. The new column `bxd_colony_c57bl6j` gives the base the BXD colony's own C57BL/6J carries (Sasani et al. 2022). Of the 1,680 sites where GRCm39 differs, GRCm39 corrected mm10 at 1,129 and replaced a real C57BL/6J base at 276. Flags now says "not mm10's" rather than "not C57BL/6J's", and adds the colony's base.
- **Version 23.8, 12 December 2026.** The package now holds the code of every build step (2g, 2h, 2i, 2j and 6c were missing from `code/`) and their run records. Page and databases (5.4) unchanged.
- **Version 23.7, 12 December 2026; database 5.4.** The MIT (Whitehead) microsatellite markers of MGI, placed on GRCm39 and mm10 by in-silico PCR (5,778 of 6,504), in a new table `microsatellite` and on the page (Rob: "We should add all of the old Whitehead Lander MIT microsatellite markers into our SQLite"). The table `b6j_private_bxd_marker` holds the ATHENA verdicts for the 221 C57BL/6J-private BXD markers. See *MIT microsatellite markers*.
- **Version 23.6, 12 December 2026; database 5.3.** C57BL/6J-private variants and GRCm39's differing bases, flagged in both databases and in Flags on the page (Rob: "are we adding fields to the SQLite to note these likely de novos", then "Yes, add them"). The GRCm39 database keeps the 2,280 variants it used to drop. See *C57BL/6J-private variants and GRCm39*.
- **Version 23.5, 12 December 2026.** Pointing at the LOD bands shows a card (Rob: the statistic "needs a row label to the far left"; the cursor's place as "almost a grand header row with bold text and perhaps even dark red"; and the "ID of the closest single marker"). The header gives the place in dark red, in Mb to about one pixel; each row has a label (LOD here, Nearest marker, Proximal and Distal marker, LOD at T-age); the BXD bands' card labels each value −log10 *P*. The Type menu now picks one kind of structural variant: deletions, insertions, inversions or transposons (Rob: "Yesterday I want to find any inversions after our discussion with Andrea").
- **Version 23.4, 12 December 2026.** The UM-HET3 view opens on *Vita2b* instead of *Vita1a* (Rob: "Let's set the default locus to a locus that is not complete genotyping error. How about default for UM-HET3 being the impressive Vita2b."). The BXD view still opens on its strongest draft locus, BXD *Vita1a*. Nothing else changed.
- **Version 23.3, 12 December 2026.** Rob tested the zoom: "We need more tick marks on our Mb x axix scale... Here I am stress-testing Zoom a bit by drilling down to Mtor. No x axis at all. But position if primary!!!", and found that Go after a typed window did nothing ("It is as if the Go function only applies to its left field"). Then: "Do the easy stuff now... Do anything large that is not crazy large." A ruler that follows the zoom on every strip (the old one drew ticks at whole Mb only, so a region under 1 Mb had none); Go and Enter act on the window; positions in bp; drag to zoom; and a detail strip of the window down to base level. See *The window and the detail strip*. The data and the database are unchanged.
- **Version 23.2, 11 December 2026.** Two inversions that segregate in the BXD family, DBA/2J against C57BL/6J, found by Rob in two DBA/2J assemblies (Rob: "Two slide of inversions that are segregating in the BXDs. Do you see any hints in our VG?", then "Yes, add as 23.2"). They form a new menu group; see *BXD inversions* above. Each breakpoint is marked on the strip, and every variant is listed within 0.25 Mb of either breakpoint. The database is unchanged (version 5.2): the inversions are in `bxd_inversions.tsv` and on the page, and the `inversion` table still holds only Supplementary Table 8.
- **Version 23.1, 11 December 2026.** The level of a draft BXD locus is now that of its strongest T-age, from the permutation at that T-age; the Cauchy and any-T-age corrections follow as the caution (Rob: "we kind of put our best foot forward, and then we point out the risks"). Five lifespan loci are significant at one T-age and ten more are suggestive. The permutation settings are on the page and in this README (Rob: "it'd be nice to know exactly the permutation parameters"). New columns: whether each BXD lifespan locus is apparently replicated in UM-HET3, from the published results, and for each UM-HET3 *Vita* locus the draft BXD loci that overlap it. All exploratory. mm10 only; database 5.2 unchanged.
- **Version 23, 11 December 2026.** The BXD findings (Rob: "Please produce a v23 with your BXD findings"): 35 draft loci of the BXD family in place of seven, from the permutations run on ATHENA. 26 lifespan loci (one significant, four suggestive, 21 at one T-age only) and 9 genotype × diet loci (two suggestive), each with its level and three genome-wide P values in the menu, under the title and in the summary table. The summary table also says whether B6 and D2 differ at each peak and along each interval. All of it is exploratory. `3_export_for_browser.py` now opens the database read-only and checks its three tables instead of writing them again, so database 5.2 is unchanged. mm10 only.
- **Version 22.7, 10 December 2026.** Over the UM-HET3 bands, the hover gives the value the color shows at the cursor, which changes as the cursor moves, and the two markers it is blended from (Rob: "I do not see the LOD score changing as the position changes"). Before, it gave only the nearest marker's values, which stay the same for several megabases where markers are far apart (on Chr 1, 7.97 to 24.04 Mb has none).
- **Version 22.6, 10 December 2026.** Three BXD bands in the BXD view: chow, high fat and G×Diet, from Rob's BXD maps (Rob: "Might as well do the rough equivalent for the BXDs with the two diets and the GxDiet linkages"); the export reads them from `QTL/inputs/maps_full` into `data/loci.js` (`bxd_scan`, bins of 200 kb). Over any band, the values appear beside the cursor as well as under the strip (Rob: "Hover on the linkage score bands does not work for me in Firefox"). Regions up to 100 Mb (Rob: "I also expected to be able to enter: N:proxMb-distMb and then get a large chunk of a chromosome"): over 5 Mb, `5_serve.py` lists coding, splice-site and UTR variants and every structural variant. Mb labels on the strip stay at least 42 px apart.
- **Version 22.5, 10 December 2026.** Four thin LOD bands at the top of the strip, from Supplementary Table 9 of Arends et al. 2026: both sexes, males, females and G×Sex (Rob: "a track for the peak –logP at the top so that the user can visually 'see' the confidence interval"; "the three thin band idea is cool ... Could even have a fourth line for GxSex"). LOD rather than –logP: the 1.5-LOD interval is in LOD units, and Table 1's Cauchy –logP cannot be rebuilt from Table 9. `3_export_for_browser.py` reads Table 9 into `data/loci.js` (`lod_scan`), so the shared package carries it without change.
- **Version 22.4, 10 December 2026.** Links to Ensembl that work again. Ensembl has retired its last mm10 release (Ensembl 102, nov2020.archive.ensembl.org), whose pages now open only Ensembl's help page on archives (Rob: "The Transcript links to ENSMUST... do not work for me"). A transcript now opens Ensembl's stable-ID address, `www.ensembl.org/id/ENSMUST...`, which shows the transcript in the current release (GRCm39); the ID is the same as in Ensembl 102. A structural variant's archive ID (nsv, esv) opens its page in Ensembl 116 (jun2026.archive.ensembl.org, GRCm39), since the current release has no such pages. Positions on those pages are GRCm39, not this page's mm10.
- **Version 22.3, 9 December 2026.** Three things Rob asked for.
  - **A Variant ID column,** on at first: rs numbers from the European Variation Archive for 93% of SNPs and 57% of indels, and archive IDs (nsv, esv) for 37,133 structural variants, from database version 5.2 (step 2h). Rob: "we do not have the rs identifiers for SNPs. That is almost obligatory in a variant browser."
  - **Going to a variant by ID:** an rs number or archive ID typed in the gene box goes to the variant and picks its row. With the database behind the page, `5_serve.py` answers a third question, `/api/variant?id=`.
  - **Picking rows** in a new left-most column: click, drag down the boxes, Command to add, Shift for a run; "Only picked rows"; a Picked column in the CSV. Rob: "a far left index field with a check box that lets the user select a bunch of rows (quickly if possible by a swipe) and highlight them. Continuous and discontinuous with a command key to accumulate selections."
  - **Database version 5.2** on mm10 and GRCm39: version 5.1 with `variant.rsid`, `structural_variant.archive_id` and the table `inversion` (step 2g, Supplementary Table 8 of Arends et al. 2026). `5_serve.py` reads 5.2, or 5.1 without the IDs.
- **Version 22.2, 9 December 2026.** A Strand column (+ or −), hidden at first, beside Transcript (Rob: "an optional (default off) strand column for genes and transcripts"). `data/genes.js` now carries each gene's strand from the database's `gene` table. A choice of columns saved by an earlier version is kept, and the new column takes its default place.
- **Version 22.1, 9 December 2026.** The database on GRCm39 is checked against the whole GRCm39 sequence (UCSC's `mm39.2bit`). 2,280 "variants" at bases that GRCm39 corrected are moved to `not_lifted`, and the 17,037 indels on the turned strand of proximal Chr 14 are written again from the sequence and kept. 10,609,960 short variants are now on GRCm39 (99.96%). The mm10 file is unchanged.
- **Version 22, 9 December 2026.** The database in two assemblies, each named for its assembly (Rob: "we should rename the DB with mm39 included and probably rename 5.1 as mm10"): `UMHET3_founder_variants_v5.1_mm10.sqlite`, the file of version 21 under a new name, and `UMHET3_founder_variants_v5.1_mm39.sqlite`, the same tables on GRCm39 (step 6, `6_lift_to_grcm39.py`; outside checks in step 6b). The line under the page's title now names the database and its assembly: "Database v5.1_mm10 (GRCm38)". `5_serve.py` finds the mm10 file under its new name or its old one. The page stays on mm10, and nothing in the mm10 database changed.
- **Version 21.1, 8 December 2026.** Nellåker et al. 2012 credited in the References and on the page.
- **Version 21, 8 December 2026.** Transposable-element variants of C3H/HeJ and DBA/2J from Nellåker et al. 2012 (*Genome Biology* 13:R45, doi:10.1186/gb-2012-13-6-r45, CC BY 2.0), moved from mm9 to mm10 (step 2f, table `transposon_variant`). Of 27,487 calls, 85% match one of our structural variants carried by the same strain, within 300 bp or overlapping; those structural variants now name their transposon family in Flags. The 4,028 that match none are in the table, not yet on the page. Database version 5.1.
- **Version 20.1, 8 December 2026.** A README section on the haplotype blocks.
- **Version 20, 8 December 2026.** Haplotype blocks, variant by variant (exploratory; step 2e, `2e_haplotype_blocks.py`): a hidden Markov chain over the 15 ways to split C, B, H and D into groups finds where the founders' grouping changes along each locus, in a sensitive and a mellow chain. Each locus's summary gives, for both chains, its number of blocks, their median length, the mean ± SD (weighted by length) of distinct haplotypes and of genotypes told apart, and the value at the peak block. All blocks are in `haplotype_blocks.tsv`; the summaries in `haplotype_block_summary.tsv`. A band on the strip is still to come.
- **Version 19.2, 8 December 2026.** The line under the title is short: what the page shows, the assembly, the version, and links to START_HERE, this README and a new "Sources and credits" section at the foot of the page, which credits every source with its DOI (Rob: "This text at the top ... is a bit of a hodgepodge").
- **Version 19.1, 8 December 2026.** "Locus facts" is now "Locus summary": the values are estimates. Table 1's epistatic interactions are left out until they are re-analyzed (Rob: "Any epistasis locus facts should be excluded"). The summary table has a header that can be read.
- **Version 19, 8 December 2026.** At Rob's word: a locus's facts and figures fold away under one line, so the strip and the table stay close; Fig. 4's heavy frames and ticks are thinned toward Figs 2 and 3, and its y-axis label is whole; Seen by is now Alleles differ (C vs B, H vs D, B vs D) and is hidden at first, as is Position; Mb and Position headers give their units (mm10) on a second line; the figures' credit has a line of its own. Saved column choices start over once.
- **Version 18.3, 8 December 2026.** Panels put right, after Rob found the D band missing from *Vita1a* Males: lines and bands that run past their panel were being dropped (20 panels), and the axis titles at the foot of a block were cut off (52 panels). D is darker, the thumbnails are drawn from the SVGs, and the page's own rules and panel letters are left out.
- **Version 18.2, 8 December 2026.** A panel opened full size fills the window at its own proportions; it had opened at its printed size, a few centimeters wide (Rob: "When I open the panels in Firefox they are tiny").
- **Version 18.1, 8 December 2026.** Full-size panels are SVG, so they stay sharp when enlarged (Rob: "Do we want to have the full size images be svgs so that they do not pixelate?"). Every SVG was checked to keep all the panel titles its locus has in the published page.
- **Version 18, 8 December 2026.** The panels of each *Vita* locus in Extended Data Figs 2 to 4, under its facts, at Rob's word ("Yes, cut them"); step 3b cuts them from the published PDF. The package grows by 2.6 MB.
- **Version 17, 8 December 2026.** Locus facts, at Rob's word ("Yes, build the facts"): a line under each locus's title, and a table of all loci, from Arends et al. 2026, Supplementary Table 1 (step 3 copies them, with their sources, to `locus_facts.tsv`). Nothing in the database changed.
- **Version 16.3, 8 December 2026.** One name throughout: the UM-HET3 & BXD Variant Browser. Its folder is now `UMHET3/variant_browser` (it was `UMHET3/haplotype_viewer`, from its first days), and step 3, the shared row code and the double-click starter are now `3_export_for_browser.py`, `browser_rows.py` and `start_browser.command`. Run records made before this version name the old folder. Nothing in the page or the database changed.
- **Version 16.2, 8 December 2026.** Back to two columns in "Choose and order columns", at Rob's word (one long column ran over the controls), but now filled top to bottom: Chr at the top left, down the left column, then down the right.
- **Version 16.1, 8 December 2026.** The list in "Choose and order columns" is one column, top to bottom in the table's order (Chr first), as Rob asked; it had filled two columns row by row. It scrolls if taller than the window.
- **Version 16, 8 December 2026.** The table makes room for the founders, as Rob asked: Details is now Seq Specs, the long-text columns follow the genotypes, long cells are cut short and open on a click, and columns can be reordered. Saved column choices start over once. Nothing in the database changed.
- **Version 15, 8 December 2026.** Two layers from Francoeur et al. 2025 (Christine Beck's lab), in Flags: the reference's segmental duplications, and the copy number of C3H/HeJ and DBA/2J (step 2d). The *Gal3st2b* deletion of C3H/HeJ and DBA/2J, added by hand from the same paper, with a Curator's Note. Steps 2b and 2c no longer run when another script borrows their functions. Database version 5.
- **Version 14.2, 8 December 2026.** A References section that credits the sources of the sequence: Arends et al. 2026, the Sanger Mouse Genomes Project (Keane et al. 2011) for C57BL/6NJ, C3H/HeJ and DBA/2J, Beierle et al. 2022 for BALB/cByJ, and Ferraj et al. 2023 for the structural variants. *Where the data come from* now says where each founder's reads come from; it had called BALB/cByJ "sequenced for the paper". Nothing in the page or the database changed.
- **Version 14.1, 7 December 2026.** Rob's lead for the README, and no longer labeled exploratory. Links to other sections of the README are now plain section names, which read the same in every Markdown reader.
- **Version 14, 7 December 2026.** SIFT for missense variants (Ensembl release 102). Database version 4.
- **Version 13, 7 December 2026.** phyloP for every variant (60 vertebrates, UCSC). SIFT follows in version 14.
- **Version 12, 7 December 2026.** 91,031 structural variants from long reads (Ferraj et al. 2023, Christine Beck's lab), and Curator's Notes kept in the database. Database version 3.
- **Version 11, 7 December 2026.** The page is renamed the UM-HET3 & BXD Variant Browser (and the package with it). *Vita* and *Soma* are in italics, except in the Locus menu, which the browser draws itself. Messages now appear under the controls, and if a locus cannot be loaded the page says why: most often, its program has stopped. Go with an empty box goes to the locus the menu shows.
- **Version 10, 7 December 2026.** `START_HERE.txt` and a Quick start, with the steps to run the page with or without the database. Nothing in the page changed.
- **Version 9, 7 December 2026.** The database behind the page (`5_serve.py`): every variant of any gene or region. The flank of a gene can be chosen, the gene's own rows are marked and can be listed alone, and a jump to a gene can no longer be undone by a second Enter.
- **Version 8, 7 December 2026.** Go to a gene by name (Enter or Go), a Reset button, and the Locus menu in four groups, with the BXD loci as BXD *Vita* and BXD *Soma*.
- **Version 7, 7 December 2026.** Seven draft loci of the BXD family in the Locus menu.
- **Version 6, 7 December 2026.** The BXD view: a Cross menu that shows only B6 and D2, and only the variants at which they differ.
- **Version 5, 7 December 2026.** The README no longer calls the repository public: it is private. Nothing else changed.
- **Version 4, 7 December 2026.** The package holds the page and its data as one file, so that it can go by Gmail. Nothing else changed.
- **Version 3, 7 December 2026.** Uncertain coding indels and stop codons are shown by default, in gray, and Flags says why a call is uncertain. Only the page changed; the database and the page's data are those of version 2.
- **Version 2, 7 December 2026.** B6 is C57BL/6J, the reference, with C57BL/6NJ kept as a check. Short founder names, positions in Mb, a header that stays in view, columns that can be hidden, a Notes column that can be written in, and the founder colors of the paper.
- **Version 1, 7 December 2026.** The first database and page.

## Contact and source

Rob Williams. The code is in `code/` of this package. Its source is the folder `UMHET3/variant_browser` of Rob's repository `robwwilliams/bxd_mortality_rates_2026` on GitHub, which is private: ask him for access.
