# The new LGVB: one page for every family

Here you will find a newer page and program that work for any family of any species. Nothing about a species, a strain or a genome is written into them. Each family brings its own small folder, and the page and program stay the same.

The mouse BXD family is the worked example.

**This folder is the base version.** The page and program here are the one master copy for every family. A change is made here, once, and every family gets it.

## What is new

- **The browser's Back works inside the page.** Each locus, gene or stretch you open is a step, and so is each switch between the short list and every variant. Back returns to the step before, at the row where you left it, and Forward goes on again. The bar over the table also has a button, *Back to the short list*.
- **How far from the peak?** The column *Drop in LOD* tells you, at every row of the table, how far the trait's LOD lies below the peak, and what that is worth: a drop of 0.3 leaves 50% of the peak's likelihood, 0.5 leaves 32%, and 1.0 leaves 10%. Rows within 0.5 of the peak are in bold. Rest the pointer on a cell and it names the strains on which the drop rests: a drop that is the word of one or two strains should not count against a strong candidate.
- **Every variant of a long locus.** A stretch over 3 Mb opens with the variants rated high, moderate or low, so that it opens fast. Choose *Every variant* under **Variants listed** and the page now fetches them all, whatever the length. *List them*, on the row of a gene, does the same and takes you to that gene's variants.
- **Open fonts, chosen for legibility.** The text is set in Atkinson Hyperlegible Next, and the numbers, IDs, alleles and gene symbols in Maple Mono, where *Il1rl1* cannot be misread. Both fonts are open and enclosed.
- **A check of every trait.** Whenever you order the strains by a trait, the page tests that trait for you: too few strains, outliers, the choice of scale, genome-wide thresholds by permutation, and what happens when each strain is removed in turn. You get warnings, or "no warnings".
- **Export a locus for dissection.** One button saves everything the page holds about a locus as one file: the trait and its check, the scan, the crossovers, the genes and every variant, with a margin on each side. It is made for a tool that goes on from the locus to the gene. `docs/LGVB_core_contract` lists what is inside.
- **Every gene of a locus.** Each gene with coding sequence has a row in the table of variants, whether or not a variant is listed in it, so no gene is overlooked. The bar *Genes in this locus* lists each gene with its names, whether or not the founders differ inside it, and marks the genes whose names hold a word of the trait. `make_gene_names.py` makes the table of names for a family from NCBI Gene.
- **A gene's own expression by haplotype.** The table *Genes in this locus* can show, for each gene, how much its own expression differs between the two haplotypes, and which haplotype is higher. A strong difference where no variant is listed tells you to look for one that the database does not have yet. The BXD example has these scores for 17 genes of Chr 4 so far.
- **Stretches that one haplotype lacks, or carries in extra copies.** We read them from the depth of the strains' own sequence. Each is a row of the variant table (DEL or DUP), and each strain's row shows a gap or a dark block there. A strain that does not follow its haplotype stands out at once. Every gene inside such a stretch has a row of its own, with a link to the gene at NCBI and to its expression records at GeneNetwork.
- **An ID for every variant.** A variant with no rs ID gets an ID of our own: gn and seven digits, such as gn1051216 for the duplication that holds *Alad*. The column Variant ID shows the rs ID or this one, and the search box finds either.
- **CpG sites.** A row shows the CpGs whose methylation was measured in the family, and marks those that a variant changes. The BXD example has the 27,965 CpGs measured in liver by Mozhui and colleagues ([eLife 2022](https://doi.org/10.7554/eLife.75244)).
- **Other traits that map nearby.** Open a locus, and the page lists published traits that map close to the same place.
- **Hotspots and crossovers.** Two rows show where recombination breaks are made, and where the strains of the family actually cross over.
- **Genes colored by how much they differ.** A darker bar means more sequence differences between the founders inside that gene.

## What is in this folder

| File | What you get |
|---|---|
| `index.html` | The page |
| `serve.py` | The program that reads a family's database and answers the page. Python 3.7 or later, with nothing to install |
| `qc.py` | The check of a trait |
| `fonts/` | The page's two fonts, each with its open license: Atkinson Hyperlegible Next for the text, and Maple Mono for the numbers, IDs, alleles and gene symbols. The page needs nothing from the internet |
| `families/bxd/` | The example family: the mouse BXD family on GRCm38 |
| `docs/` | `How_to_Add_Your_Own_Loci`: adding loci and traits, and what the check asks of them. `LGVB_core_contract`: what a family must supply |

## How to start

**1. Get the BXD family's database.** The file is too large for this repository, so you can download it from our shared folder: [LGVB on Google Drive](https://drive.google.com/drive/folders/10cAS4pHnvIfuO2Gnhx5-7TdntJOVCl1z). Look in `01_Locus_Genome_Variant_Browser` for `BXD_variants_sqlite_02Jan2027_v0.6_GRCm38.zip` (334 MB). Unzip it, and put `BXD_variants_v0.6_GRCm38.sqlite` (1.5 GB) into `families/bxd/`. A read-me comes with the database and says what each table holds. The page works without the second download named under *Please keep in mind*; with that file you also get the list of other traits that map nearby.

**2. Start the program** from this folder:

```bash
LGVB_FAMILY=families/bxd python3 serve.py
```

**3. Open the address that the program prints.** For the BXD family that is http://bxd.localhost:8768. Nothing leaves your computer.

Without the database the program stops and tells you which file to look for.

If your Python has numpy, the permutations run much faster. Without numpy, a large family such as the BXD gets the first 200 of the 1,000 permutations, and the check says so. A threshold can then differ by about a tenth of a LOD.

## Bringing your own family

A family is a folder with three things:

- **`family.json`**: the family's name, genome, founders, haplotype letters and colors, a few examples, and the sentences that belong to that family alone.
- **`loci.tsv` and `traits.tsv`**: your loci, and the traits that map to them. The program writes `QC_report.txt` from these.
- **`cis_eqtl.tsv`** (optional): one row a gene, with how much its own expression differs between the haplotypes.
- **`cpg_sites.tsv`** (optional): one row a CpG site whose methylation was measured.
- **A SQLite database** with the tables the program reads: `chromosome`, `gene`, `strain`, `haplotype_segment`, `pattern`, `pattern_call`, `variant`, `variant_count`, `source`, `column_dictionary` and `build_info`. The two founders' alleles go in columns `allele_1` and `allele_2`, in the order of the founders in `family.json`.

Some tables are optional, and the page simply leaves out what a family does not have: `structural_variant`, `large_prior`, `depth_deletion`, `depth_gain` and `hotspot`. A second, optional database holds the LOD of every trait at every pattern, and feeds the list of traits that map nearby.

## The BXD example

- 196 strains and 7,326 strain distribution patterns.
- 7.31 million SNPs and indels at which C57BL/6J and DBA/2J differ, taken from the founder variant database of this repository (version 5.20).
- 1,352 stretches that the strains with one haplotype lack, and 250 of which they carry more copies, read from the depth of 141 sequenced strains. These are new and exploratory: a list of sure cases, not a count of all.
- Cis scores for the 17 genes of Chr 4 from 62.0 to 62.7 Mb, as a first example.
- Nine loci to try: Tyrp1, Myo5a, Nnc1, Gpnmb, Hc, Comt, Gabra2, Cdm and a lifespan locus on Chr 1.
- A place to try: enter `4:62.38-62.53`. You will see the duplication of DBA/2J that holds *Alad* (Bishop et al. 1998, [doi](https://doi.org/10.1006/geno.1997.5183)), a deletion at the first exon of *Cdc26*, and BXD21, a strain that carries the D haplotype there without the extra copies.
- Six traits from GeneNetwork's public pages.

## Please keep in mind

This is a working first version, by Rob Williams and Claude (Fable 5.2). The LOD values that the page shows for traits are quick estimates from strain means, with no correction for kinship. Before you rely on one, please map the trait in GeneNetwork.

The stretches read from depth and the cis scores are new. A strain that does not follow its haplotype rests on one sequenced animal, so please confirm it before you build on it.

The table behind *Other traits that map nearby* is a second, small download from the same folder: `BXD_traits_at_places_sqlite_02Jan2027_v0.2.zip` (14 MB). Unzip it and put its file beside the database. You get 10,437 records of GeneNetwork's BXD Published Phenotypes. About half have a PubMed ID. A record without one is not yet in a paper, so please ask its investigator before you build on it.

The page in the top folder of this repository is the older one. That page still shows more kinds of variant (large variants, repeats and inversions), and we are moving those into the new version.
