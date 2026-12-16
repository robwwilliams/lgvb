# LGVB: the Locus & Genome Variant Browser

A companion browser for a QTL mapping paper. You give it the loci your paper mapped and the sequence differences among the founders of your population. It gives you one self-contained HTML page that shows, locus by locus, which founder carries which variant, and a local server that answers the same question for any gene or region in the genome.

The page needs no network and no install. The whole genome needs Python 3 and one SQLite file.

Written by Claude (Fable 5.2 and Opus 5.5) for Rob Williams at the University of Tennessee Health Science, Memphis. Treat everything it shows as a claim to validate before publication: `MANUAL.md` has a section, *Checks you can run yourself*, that says how.

## The instance in this repository

The code here is configured for two mouse families:

- **UM-HET3**, the four-way cross used by the NIA Interventions Testing Program. Its four founders are BALB/cByJ, C57BL/6J, C3H/HeJ and DBA/2J. The loci are the 59 *Vita* and *Soma* loci of Arends et al. 2026, *Nature* 654:437.
- **The BXD family**, whose two founders are C57BL/6J and DBA/2J, with 35 draft loci.

The database behind it holds 8.4 million SNPs, 2.2 million indels, 91,000 structural variants, 27,000 transposon insertions, 17,500 copy-number variants and 13 inversions, on mm10 and on GRCm39, each annotated against Ensembl 102 gene models.

The database is 618 MB zipped and is not in this repository. Rob sends a link to it. `START_HERE.txt` and `MANUAL.md` are the instructions that ship with it.

## Making one for your own paper

The code is a working instance, not yet a framework. Nothing is hidden, though: every script states its model and its settings in a block at the top, takes no command-line arguments, and writes a run record with checksums. To point it at a different population you edit those blocks. In rough order of effort:

1. **Your founders.** `FOUNDERS`, `ASSEMBLY`, `CHROMOSOMES`, `GENE_MODELS` and `CODING_SEQUENCES` at the top of `2_build_database.py`. Step 1 filters a VCF of your founders; step 2 turns it into the SQLite database and annotates every variant against the gene models.
2. **Your loci.** A table like `loci_mm10.txt`: chromosome, interval, peak position, name. `curator_notes.tsv` is where you write what is known about particular variants, and those notes travel with the database.
3. **Your page.** Labels, founder colors and the LOD bands in `3_export_for_browser.py`.
4. **Whatever else you have.** Steps 2b to 2o each add one layer and each is optional: structural variants, phyloP and SIFT scores, copy number and segmental duplications, haplotype blocks, transposon insertions, inversions, variant identifiers, microsatellites, aging genes, tandem repeats. They are written for mouse and for particular published sources, so take the ones that fit and leave the rest.

Steps 1 and 2 are the slow part and run once. Step 3 takes minutes and is the one you rerun as your loci change.

## The steps

| Step | What it does |
|---|---|
| `1_filter_vcf.sh` | Filter a founder VCF to confident calls, one file per chromosome |
| `2_build_database.py` | Build the SQLite database and annotate every variant against the gene models |
| `2b` to `2o` | Add one layer each: structural variants, impact scores, copy number, haplotype blocks, transposons, inversions, variant IDs, B6J-private sites, microsatellites, colony variants, aging genes, tandem repeats, BXD short tandem repeats |
| `3_export_for_browser.py` | Write the self-contained page and one data file per locus |
| `3b_cut_locus_figures.py` | Cut the figure of each locus from the paper's maps |
| `4_package_for_sharing.py` | Build the ZIP that gets sent out |
| `5_serve.py` | Serve the page with the whole database behind it, on 127.0.0.1 |
| `6_lift_to_grcm39.py` | Lift the database to GRCm39, with checks |
| `browser_rows.py` | The row rendering shared by the export and the server |

Large inputs and outputs live in `data/local/`, which git ignores: the founder VCF, the gene models, the published annotation sets and the SQLite database itself.

## Where the data in the instance come from

- Loci: Arends et al. 2026, *Nature* 654:437.
- Founder sequence: the genomes sequenced for that paper, plus our own long-read assemblies.
- Structural variants: Ferraj et al. 2023, from Christine Beck's laboratory (*Cell Genomics* 3:100291; Zenodo 7644286, CC BY 4.0), with thanks.
- Short tandem repeats in the BXD family: Maksimov et al. 2023, *Genome Research* 33:689.
- Gene models: Ensembl 102.
- Conservation and consequence: UCSC phyloP 60-way, and Ensembl VEP.

## License

MIT, so that anyone can fork it and build a browser for their own population. See `LICENSE`.
