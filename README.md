# LGVB: the Locus & Genome Variant Browser

Written by Claude (Fable 5.2 and Opus 5.5) and Rob Williams at the University of Tennessee Health Science, Memphis. Updated 1 January 2027.

LGVB is a companion browser for gene mapping studies, and runs on your own computer. Open a locus and you see which founder strain carries which sequence variant. From there you can pick out, and rank, the differences most likely to explain your trait.

Here is what you can do with LGVB:

- **Explore our loci, or swap in your own.** Each version comes loaded with published loci. Adding the loci of your own study takes one small table.
- **Look anywhere else in the genome.** Type a gene or a stretch of a chromosome, and the same view opens there.
- **See what else maps nearby.** For the BXD family of mice, the new version lists other published traits that map close to your locus.
- **Adapt the code.** Mouse families are here today, and the HXB/BXH family of rats is next. Forking the code for another species or population should be easy. Please send us suggestions.

## What you need

To browse the loci that come loaded, a web browser is enough. The page is one self-contained file: no network and no install.

To look anywhere in the genome, you also need Python 3 and one SQLite file on your computer.

## Please check before you publish

We do our best to list sequence variants correctly, both the well validated and the merely likely. Even so, please confirm any variant that matters to your conclusions before you publish. The section *Checks you can run yourself* in [`MANUAL.md`](MANUAL.md) shows how.

## What LGVB looks like

These pictures come from the version for the mouse UM-HET3 and BXD families. That version is loaded with the *Vita* loci from a 2026 paper on the genetics of mortality in the UM-HET3 family ([doi:10.1038/s41586-026-10407-9](https://doi.org/10.1038/s41586-026-10407-9)), and with loci mapped in the BXD family.

The page opens on the *Vita2b* locus. Under the Selection tools at the top, the colored stripes show the haplotypes across the locus: one row for each founder strain, in bins of 100 kb. Founders with the same color in a bin share a haplotype there.

![A Vita locus in the UM-HET3 family](images/lgvb_umhet3_locus.jpg)

Below the stripes comes the table of variants. Each row is one variant, with the allele that each founder carries, the consequence for the protein, and phyloP and SIFT scores.

![The variant table](images/lgvb_variant_table.jpg)

Here is the same locus in the BXD family. Only two founders are involved, so the question becomes simpler: which 100 kb bins differ at all?

![The BXD view](images/lgvb_bxd_view.jpg)

## The new version: one page for every family

The folder [`core/`](core/) holds a newer page and program that work for any family of any species. Each family brings a small settings file and a database, and the page and program stay the same. The mouse BXD family is the worked example. New in this version:

- a check of every trait you look at (outliers, scale, thresholds by permutation),
- a list of other published traits that map close to your locus,
- rows for recombination hotspots and for the family's own crossovers,
- stretches that one haplotype lacks or carries in extra copies, read from the depth of the strains' own sequence,
- each gene's own expression by haplotype, where we have scored it.

[`core/README.md`](core/README.md) says how to start, and where to download the BXD family's database (version 0.5, released on 2 January 2027). The page in this top folder is the older one, and still shows more kinds of variant.

## The mouse version in this repository

The code in this top folder is set up for two mouse families:

- **UM-HET3**, the four-way cross used by the NIA Interventions Testing Program. Its four founders are BALB/cByJ, C57BL/6J, C3H/HeJ and DBA/2J. The loci are the 59 *Vita* and *Soma* loci of Arends et al. 2026, *Nature* 654:437.
- **The BXD family**, whose two founders are C57BL/6J and DBA/2J, with 35 draft loci.

The database behind it holds 8.4 million SNPs, 2.2 million indels, 91,000 structural variants, 27,000 transposon insertions, 17,500 copy-number variants and 13 inversions, on mm10 and on GRCm39, each annotated against Ensembl 102 gene models.

The database is too large for this repository, so you can download it from our shared folder: [LGVB on Google Drive](https://drive.google.com/drive/folders/10cAS4pHnvIfuO2Gnhx5-7TdntJOVCl1z). Look in `02_Databases_for_SQL` for version 5.20 on mm10 (817 MB zipped) and on GRCm39 (857 MB zipped). The file `READ_ME_FIRST` in that folder tells you what each download is, and [`MANUAL.md`](MANUAL.md) explains the tables.

## Database 5.20: DBA/2J's doubtful calls settled by a second DBA/2J sample

Version 5.20 (30 December 2026) uses reads that this database had not used: two females of the DBA/2J foundation stock, born in 2008 and sequenced to about 51 times the genome (Wang et al. 2016, *Nat Commun* 7:10464; SRA009489). Rob Williams: "we can use the 100x coverage in Wang et al. 2016 to independently validate and perhaps extend our DBA/2J sequence".

- **A third source.** The sample is neither the Sanger sample of the founders' callset nor a BXD strain. Step `13` places its reads on GRCm38; step `13c` scores 2,011,290 alleles, at every place where DBA/2J's call was in doubt or came from the BXD strains.
- **Every listed sequence, not two.** Each read is compared with the reference, with DBA/2J's neighboring alleles, with and without the allele in question, and with every other allele listed at the place. A first pass with two sequences (steps `13a` and `13b`) had shown that one indel allele cannot be told from another that way.
- **The variants taken from the strains are DBA/2J's:** 96.4% of the 451,512 that these reads could judge are homozygous in this third sample.
- **What changed** (step `2zd`, by a rule committed before the reads were scored): 292,812 doubtful calls are sure calls of an allele now (48,758 SNPs, 244,054 short indels); 12,578 doubtful reference calls are sure; 13,317 alleles of the strains that had been kept apart are rows of `variant`; 5,370 calls of the callset are withdrawn where the sample carries another allele.
- **Most two-allele SNPs are not SNPs:** 53.6% show two alleles again in a second inbred sample (43% of those in known duplications), 35.9% are not carried, and 8.8% are homozygous. They stay in doubt, with the verdict in `dba2j_2008_reads`.
- **Confident variants:** 6.43 million between C57BL/6J and DBA/2J (6.13 million in 5.19), and 8.02 million for all four founders (7.94 million).
- **Controls and a miss.** Calls the Sanger sample is sure of are homozygous in 99.4% of SNPs and in 99.7% of indels with no other DBA/2J allele within 30 bases; rows where DBA/2J surely carries the reference are without the allele in 99.85% and 98.8%. One prediction failed: SNPs made sure by the strains came to 93.9% homozygous, not 95%.
- **Found on the way:** the founders' callset lists some indels two or three times in different words, each "sure". This version does not clean them.

`MANUAL.md` has the details under *DBA/2J's calls settled by a second DBA/2J sample*.

## Database 5.19: the exon or intron of every variant inside a gene

Version 5.19 (30 December 2026) is version 5.18 with a numbering that Rob Williams asked for while looking for a 5.4 kb insertion in *Glb1*: "I do find it but I do not know is which intron number (can we also add some kind of cannonical exon and intron numbering scheme?)". No call, position or count is changed.

- **One canonical transcript for each gene** (step `2za`), from Ensembl release 102: a Consensus CDS transcript, then one of GENCODE's basic set, then a protein-coding one, then the longest coding sequence, the longest transcript, the lowest ID. Release 102 has no "Ensembl canonical" tag for mouse, so the rule is ours. The table `canonical_transcript` holds 55,401 of them with their exons (positions on mm10 in both files, in columns named `mm10_...`).
- **Two columns in `variant` and `structural_variant`** (step `2zb`): `gene_part` ("exon 7 of 10", "intron 1 of 15") and `gene_part_transcript`. Exons and introns are counted from the 5' end; intron 1 lies between exons 1 and 2. In `variant`, 403,359 rows are in an exon and 4,092,890 in an intron; 477,603 intron variants lie outside their gene's canonical transcript and have none.
- **Checks:** the insertion that prompted it (`nsv449754`, DBA/2J alone) is intron 1 of 15 of *Glb1*; the GRCm39 file agrees with the mm10 file in every one of 10,817,993 rows.
- **A question it answers in one line of SQL:** 485 insertions of 1 kb or more that a single founder carries in the first intron of a gene.
- **Three Curator's Notes** (`curator_notes.tsv`; step `2zc` carries them to the GRCm39 file): the 5,428 bp IAP of DBA/2J in intron 1 of *Glb1*, a candidate for the classical locus *Bgs* (Meisler 1976, doi:10.1007/BF00485125); a 12 bp difference 885 bp before *Nnmt*; and *Nnt*.
- **A known gap, named in that note:** the deletion of *Nnt* exons 7 to 11 that C57BL/6J carries (Freeman et al. 2006, doi:10.2337/db06-0358) is not a row of the database. The reference genome is C57BL/6J's, so those exons are absent from it, and the long-read callset lists no matching insertion in the other founders. Other large differences that the reference itself lacks may be missing in the same way.

## Database 5.18: the variants from the BXD strains join the main table

Version 5.17 kept the DBA/2J variants that the BXD strains added in a table of their own. Version 5.18 (29 December 2026) moves them into the main table. Rob Williams: "Given the evident lack of an epoch effect I think we can merge these 'BXD' variants into the main DBA/2J founder database."

- **They are DBA/2J's own** (step `2x`): among the samples with the D haplotype at a place, the new SNPs are homozygous in 98.30% of those of epochs 1 and 2 and in 98.30% of the later ones. None is missing from the early epochs.
- **The Sanger DBA/2J mouse has them too** (steps `10` to `10b`): its reads show them, though the aligner had placed most reads at the new indels without the gap. The same steps show why one inbred mouse was called with two alleles at two thirds of its indels: a read with the indel near its end is placed without the gap, and a caller that counts reads where they were placed takes it for a read of the reference.
- **Sorted by sequence first** (step `2y`): two callers can write one small change in different pieces. 205,758 variants add to the callset or replace a doubtful call, and were merged (step `2z`). 20,491 write a listed change differently, 55,123 contradict a call the callset was sure of, and 2,631 were not compared: these stay in `bxd_variant` and are not counted.
- **BALB/cByJ and C3H/HeJ have not been read** at the merged places, so their calls are blank there.
- **Confident variants between C57BL/6J and DBA/2J:** 6.13 million.

`MANUAL.md` has the details under *The strains' variants join the main table*.

## Database 5.17: DBA/2J's alleles settled by the sequenced BXD strains

Until version 5.16 every DBA/2J allele in the database rested on one DBA/2J sample, and 1.52 million of the 7.14 million variants at which DBA/2J seemed to differ from C57BL/6J were in doubt. Version 5.17 (28 December 2026) settles them another way. The idea is Rob Williams's: every BXD strain carries the B or the D haplotype at any place, so a variant that DBA/2J carried when the family was founded is homozygous in the strains with D there and absent from the strains with B. Noise does not follow the haplotypes.

- **The data:** the joint calls of 153 BXD samples from Sasani et al. 2022 (ENA analysis ERZ2440686). Step `2u` fetches and checks them, step `2v` gives every allele a verdict, and step `2w` writes database 5.17.
- **Controls:** of the SNPs the database was already sure of, 92.0% come out on D and 0.05% are refuted. Of the SNPs at which DBA/2J is surely the reference, 0.01% come out on D.
- **DBA/2J's call made sure in 300,153 rows:** 43,325 SNPs and 256,828 short indels.
- **A new table, `bxd_variant`:** 109,255 SNPs and 112,306 short indels on D that the founders' callset lacks, annotated as the rest of the database is. Only C57BL/6J and DBA/2J are known for them.
- **Confident variants between C57BL/6J and DBA/2J** rise from 5.63 to 6.15 million.
- **What the doubtful calls were:** nine in ten doubtful SNPs are never seen in the strains, so they are not real. A third of the doubtful indels are real.
- **Limits:** tandem repeats often come out "unclear"; nothing can be said where B and D share a haplotype for more than 10 Mb; mutations that arose within the family after its founding are not found this way.

`MANUAL.md` gives the method, the verdicts, the controls and the limits in full, under *DBA/2J's alleles, settled by the BXD strains*. The tables are in `bxd_strains_judge_d_calls_run_info.txt` and `bxd_strain_evidence_run_info.txt`.

## Database 5.16: the founder calls checked in UM-HET3 animals

Version 5.16 of the database (28 December 2026) adds evidence from UM-HET3 animals themselves: short reads of UM-HET3 mice, with a marker set tested on 132 of them, and Nanopore long reads of 36 animals.

- **383,265 founder calls filled** where the database was unsure, nearly all for BALB/cByJ. Confident SNPs rise from 6.81 to 7.19 million.
- **For the BXD family,** 7,428 SNPs gain a sure DBA/2J call that differs from C57BL/6J. No indel or large variant is new. Of the 58,540 large insertions and deletions DBA/2J carries, long reads on the D haplotype show 13,438 and contradict 86.
- **5.2 million SNPs marked** as passing or failing in the mice. 130,954 SNPs that the database calls with confidence fail: they keep their calls and carry a flag.
- **90,964 large insertions and deletions given a long-read status.** 75,001 founder calls are supported and 993 contradicted. The folder `umhet3_family_evidence` holds this analysis and its table, `3_large_variants_in_long_reads.tsv.gz`.
- **The founders' mitochondrial variants,** a new table. All 36 Nanopore animals carry BALB/cByJ mitochondria.
- **Haplotype bins counted again** from the filled calls (step `2s` on GRCm39). The groups of founders change in 152 of 25,589 bins, each time toward more genotypes told apart.

The page in this repository still reads an earlier database. The current page, version 23.64, reads database 5.19 and says all this row by row in its Flags column; Rob shares it with the database.

These data come from a collaboration of Rob Williams with Michael MacArthur, Sarah Mitchell, Suheeta Roy, Amandeep Bajwa and Khyobeni Mozhui.

## Making one for your own paper

The code is a working instance, not yet a framework. Nothing is hidden, though: every script states its model and its settings in a block at the top, takes no command-line arguments, and writes a run record with checksums. To point it at a different population you edit those blocks. In rough order of effort:

1. **Your founders.** `FOUNDERS`, `ASSEMBLY`, `CHROMOSOMES`, `GENE_MODELS` and `CODING_SEQUENCES` at the top of `2_build_database.py`. Step 1 filters a VCF of your founders; step 2 turns it into the SQLite database and annotates every variant against the gene models.
2. **Your loci.** A table like `loci_mm10.txt`: chromosome, interval, peak position, name. `curator_notes.tsv` is where you write what is known about particular variants, and those notes travel with the database.
3. **Your page.** Labels, founder colors and the LOD bands in `3_export_for_browser.py`.
4. **Whatever else you have.** Steps 2b to 2p each add one layer and each is optional: structural variants, phyloP and SIFT scores, copy number and segmental duplications, haplotype blocks, transposon insertions, inversions, variant identifiers, microsatellites, aging genes, tandem repeats. They are written for mouse and for particular published sources, so take the ones that fit and leave the rest.

Steps 1 and 2 are the slow part and run once. Step 3 takes minutes and is the one you rerun as your loci change.

## The steps

| Step | What it does |
|---|---|
| `1_filter_vcf.sh` | Filter a founder VCF to confident calls, one file per chromosome |
| `2_build_database.py` | Build the SQLite database and annotate every variant against the gene models |
| `2b` to `2o` | Add one layer each: structural variants, impact scores, copy number, haplotype blocks, transposons, inversions, variant IDs, B6J-private sites, microsatellites, colony variants, aging genes, tandem repeats, BXD short tandem repeats |
| `2p_add_bin_readability.py` | Say whether each 100 kb bin could be read at all, so that founders who look alike are not mistaken for identical by descent |
| `2q_correct_bxd_str_units.py` | Give each BXD tandem repeat its true unit length, motif and end, taken from the calls themselves, and its place on GRCm39. Corrects step `2n`, whose inferred unit was a multiple of the true one at 12.7% of repeats. Run it last |
| `2s_recount_haplotype_bins.py` | Count the haplotype bins again after founder calls were filled, on GRCm39; step 3 does it on mm10, and steps `2p` and `2e` are then run again |
| `2t_public_wording.py` | Make database 5.16 from 5.15: the same data, with the rows that describe its UM-HET3 evidence reworded. The step that wrote that evidence into 5.15 is not in this repository |
| `2u_fetch_sasani_bxd_calls.py` | Fetch the joint calls of the sequenced BXD strains (Sasani et al. 2022) from ENA, 33 GB, and check every compressed block and the MD5. |
| `2v_bxd_strains_judge_d_calls.py` | Give every allele of those calls a verdict by how it follows the strains' B and D haplotypes, and every SNP and short indel of the database the verdict of DBA/2J's allele. |
| `2w_add_bxd_strain_evidence.py` | Make database 5.17 from 5.16: the verdicts, DBA/2J's call made sure where the verdict is strict, and the table `bxd_variant`. Its annotation code must first give back what the database holds for 2,800 rows already in it. |
| `2x_new_variants_by_epoch.py` | A check: are the variants the strains added carried alike in every epoch of the BXD family? Writes nothing to the database. |
| `2y_sort_new_variants_by_sequence.py` | Compare the callset's and the strains' descriptions of DBA/2J as sequences, and sort each added variant: adds, replaces a doubtful call, written differently, differs from a sure call. |
| `2z_merge_bxd_variants.py` | Make database 5.18 from 5.17: the variants that add or replace become rows of `variant`; the rest stay in `bxd_variant` with their class. |
| `2za_canonical_transcripts.py` | Choose one canonical transcript for each gene of Ensembl release 102 and write `canonical_transcripts.tsv.gz`. Changes no database. |
| `2zb_gene_parts.py` | Make database 5.19 from 5.18: the table `canonical_transcript`, and the columns `gene_part` and `gene_part_transcript` in `variant` and `structural_variant`. One of its checks compares them with the browser's rows and needs the current `browser_rows.py`, which is in the browser's package. |
| `2zc_curator_notes_to_grcm39.py` | Carry the Curator's Notes of the mm10 file to the GRCm39 file of the same version. |
| `10_reads_at_doubtful_indels.py` | Read the Sanger DBA/2J reads over sampled indels and SNPs of Chr 19 (a slice of the project's alignment file) and class each read: placed with the gap, or without. |
| `10a_indels_by_length_and_window.py` | Every indel call of DBA/2J on Chr 19 by its length, by how far it can slide, and by the state of its call. |
| `10b_score_reads_against_both_sequences.py` | Score each of those reads against the reference and against the reference with the indel, and call each indel by one rule from reads counted both ways. |
| `3_export_for_browser.py` | Write the self-contained page and one data file per locus |
| `3b_cut_locus_figures.py` | Cut the figure of each locus from the paper's maps |
| `4_package_for_sharing.py` | Build the ZIP that gets sent out |
| `5_serve.py` | Serve the page with the whole database behind it, on 127.0.0.1 |
| `6_lift_to_grcm39.py` | Lift the database to GRCm39, with checks |
| `7_bxd_strs_on_grcm39.py` | Write the BXD repeats at which the two founders differ as a table on GRCm39, for work with genome assemblies |
| `8_compare_with_founder_assemblies.py` | Compare the database with variants called from long-read assemblies of two founders (exploratory) |
| `browser_rows.py` | The row rendering shared by the export and the server |

Large inputs and outputs live in `data/local/`, which git ignores: the founder VCF, the gene models, the published annotation sets and the SQLite database itself.

## Where the data in the instance come from

- Loci: Arends et al. 2026, *Nature* 654:437.
- Founder sequence: the genomes sequenced for that paper, plus our own long-read assemblies.
- Structural variants: Ferraj et al. 2023, from Christine Beck's laboratory (*Cell Genomics* 3:100291; Zenodo 7644286, CC BY 4.0), with thanks.
- Short tandem repeats in the BXD family: Maksimov et al. 2023, *Genome Research* 33:689.
- Gene models: Ensembl 102.
- Conservation and consequence: UCSC phyloP 60-way, and Ensembl VEP.

## Where this is going

The two mouse databases here will stay as they are, since UM-HET3 and BXD work depends on them. What we would like to add, and would welcome help with:

- **More populations.** Collaborative Cross and Diversity Outbred mice; the HXB/BXH and heterogeneous stock rat families. Each needs its own founders and its own locus table, and nothing else about the design changes.
- **Human synteny.** A track that carries each locus to its human interval, with links out to the resources a reader will want next. Most people will work with one model organism and one human view, and will want to see either or both.
- **A modular interface.** The page is currently one generated HTML file. Splitting the strip, the table and the tracks into parts that can be replaced one at a time would let other groups, and coding agents, change one piece without touching the rest.

Keeping the interface clean while it carries two species at once is the real design problem, and it is not solved yet.

## License

MIT, so that anyone can fork it and build a browser for their own population. See `LICENSE`.
