# What a family must supply to run on the common LGVB core

Version 0.19, 2 January 2027 (0.19: the browser's Back and Forward work inside the page; the strains behind a drop in LOD; LGVB v0.67; 0.18: the numbers of Drop in LOD all in black; LGVB v0.66; 0.17: the column Drop in LOD; LGVB v0.65; 0.16: every variant of a long stretch when asked for; open fonts; the column Place ID off; LGVB v0.64; 0.15: every gene with coding sequence has a row in the table of variants, LGVB v0.62; 0.14: a row of CpG sites from a family's `cpg_sites.tsv`; a label for cofactor records in the list of nearby traits; locus packet 1.5; LGVB v0.61; 0.13: an ID of the database's own for a variant with no public ID, found by the search box; the column Place ID; locus packet 1.4; LGVB v0.60; 0.12: one row for each gene inside a large deletion or duplication, and a link to the gene's expression records, LGVB v0.59; 0.11: stretches of which one haplotype carries more copies, from read depth, page 0.58; 0.10: a gene's own expression by haplotype, from a family's `cis_eqtl.tsv`; what the program writes and whom it answers, after an independent review; 0.9: every gene of a locus listed with its names, genes named for the trait marked, a family's cautions, the LOD carried across stretches with no marker, rs IDs, notes with initials and date; 0.8: a trait read from GeneNetwork and added to a set; the two ends of a gene; how trait values are written). By Claude (Fable 5.2) for Rob Williams. Version 0.1 said what was wanted; 0.2 said what is true of the code, what is not yet, and what comes next; 0.3 adds the optional database of traits at places (page 0.18); 0.4 adds the optional table of break hotspots and the row of crossovers (page 0.21); 0.5 (page 0.34): the base version is the folder `core` of the repository `lgvb`, a family is started by naming its folder, rows for the founders and an F1 may stand in `traits.tsv`, and a family gives its founders short names for the heads of their columns. For Rob to overrule.

Rob Williams, 1 January 2027: "let make sure that in so far as possible our mouse and rat versions of the interface and the code are isomorphic. We want to make it easy on future you to swap in any of 1000 species their mulitple genomes and loci."

## The idea, and where it stands

One page (`index.html`) and one program (`serve.py`, with `qc.py`) for every family of every species. Nothing about a species, a strain or a genome is written into them. Two families run on them today, with no change to either file between the two:

| Family | Genome | Strains | Sites where the founders differ | Started with |
|---|---|---|---|---|
| Rat HXB/BXH | mRatBN7.2 | 30 | 5.48 million, and 0.80 million priors | `LGVB_FAMILY=<the rat family's folder> python3 serve.py` |
| Mouse BXD | GRCm38 | 196 | 7.31 million | `LGVB_FAMILY=<the BXD family's folder> python3 serve.py` |

The test of page 0.16: the rat family's 24 saved views (each locus, the census, the help, a gene, a place) read word for word as they did on page 0.14, where the rat's names were written into the page.

A family is three things in one folder:

| Part | What it is | Who makes it |
|---|---|---|
| The settings | `family.json`: the family's name, genome, founders, letters, colors, examples, and the few sentences that are its own | Whoever builds the family |
| The database | One SQLite file with the tables below (a DuckDB copy beside it for analysis) | Whoever builds the family |
| The QTL set | `loci.tsv`, `traits.tsv` and the `QC_report.txt` made from them (see `How_to_Add_Your_Own_Loci`) | The authors of a paper |

The program finds the folder from the environment variable `LGVB_FAMILY`; without it, the folder it lies in.

## The settings (`family.json`)

| Setting | Example (HXB/BXH) | Used for |
|---|---|---|
| `family`, `species`, `species_plural`, `title` | HXB/BXH, rat, rats, Rat HXB/BXH Family | The title and the sentences |
| `assembly`, `assembly_long`, `file_stem` | mRatBN7.2, mRatBN7.2 (rn7) | Every position shown; names of exported files |
| `founders` | two entries, each with `name`, `short`, `letter`, `color` | Columns of alleles, colors of rows, every sentence that names a founder |
| `other_haplotypes` | het, Bref, other, each with a meaning and a color | Rows of strains |
| `sides` | Bref counts as B | Which letters are tested against which |
| `not_strains` | the founders' own samples | Names in `traits.tsv` that are not rows |
| `row_label`, `name_order` | Strain ID | The heading over the rows |
| `gene_link` | an address with `{symbol}` | The link on every gene |
| `host_name`, `port` | rat, 8767 | The address: `rat.localhost:8767` |
| `databases`, `database_folders` | file-name patterns, newest first | Which database is opened |
| `environs` | 3 strains, 3 Mb | How far the QTL environs reach |
| `columns`, `differs_values` | `allele_1` is `allele_bn_lx` | The family's own column names, where its database is older than the neutral names |
| `examples` | a gene, a locus, a place, pasted values | Every "for example" on the page |
| `reference`, `effects`, `tiers`, `priors`, `texts` | what the reference strain is, who rated the effects, what makes a call sure, what a prior is, the credits | The sentences that are a family's own |

A setting a family has no use for is left out (`priors` for the BXD family), and the page leaves out the controls, the legend keys and the sentences that go with it.

## The tables the program reads

The program asks every database for the same neutral names. A database built with them (the BXD family's) is read as it is; an older one (the rat's 0.4) is read through the `columns` map of its settings.

| Table | What it holds | Needed? |
|---|---|---|
| `chromosome` | name, length, where its calls come from, how it is inherited | Yes |
| `gene` | symbol, chromosome, start, end, strand, transcripts, coding | Yes |
| `strain` | name, kind, letter, switches | Yes |
| `haplotype_segment` | strain, chromosome, haplotype, start, end, the crossover's limits | Yes |
| `pattern`, `pattern_call` | each strain distribution pattern, its stretch, its marker, and each strain's letter | Yes |
| `variant` | one row a variant: `allele_1`, `allele_2`, depths, the effect's words, the impact grade, `tier`, `basis`, `differs_from_reference` ("1", "2" or "both") | Yes |
| `variant_count` | the counts of `variant`, for the page's top line | Yes |
| `structural_variant` | large variants called in the family | Optional |
| `large_prior` | large variants of close relatives of a founder | Optional |
| `depth_deletion`, `depth_deletion_strain` | stretches that one haplotype lacks, from read depth | Optional |
| `depth_gain`, `depth_gain_strain` | stretches of which one haplotype carries more copies, from read depth (0.11) | Optional |
| `hotspot` | places where meiotic breaks are made: `chromosome`, `start_bp`, `end_bp`, `strength`, `stronger_than` (the share of hotspots that are weaker) | Optional |
| `source`, `column_dictionary`, `build_info` | where everything comes from, what every column means, when it was built | Yes |

With table `hotspot` the page draws a row Hotspots under the genes. Every family gets a row Crossovers, drawn from `haplotype_segment`: a tick where a strain changes haplotype, and, where there are hotspots, whether it lies in one. The BXD family's database 0.2 has the hotspots of C57BL/6J (Smagulova et al. 2016).

An optional table may be absent. The page then offers no large variants in its menus, draws no gaps, and says nothing of priors. The BXD family's first database has none of the three.

## Traits at places (optional)

Rob Williams, 1 January 2027, on what the LGVB is for: "to enable users to 1. efficiently review loci that the are interested in analysis, or tracking up from a variant like Comt to the most interesting possible linked phenotypes." The second use needs one more file beside the family's database: every trait's LOD at every pattern, computed once by the family's build. The settings name it (`traits_at_places`, a list of file names, the first found is used) and give the address of a record at its source (`trait_link`, with `{record}`).

| Table | What it holds |
|---|---|
| `trait` | one row a record: its number, description, study, scale, strains with a value, whether it is sound, its highest LOD and where, and a guide to the genome-wide threshold for its number of strains |
| `trait_at_pattern` | one row a record and pattern with a LOD of 2 or more: the LOD, the strains used, `strains_1`, `strains_2`, `mean_1`, `mean_2` |
| `trait_value` | one row a record and strain: the value, its standard error, the number of animals |
| `threshold_guide`, `source`, `column_dictionary`, `build_info` | the guide by number of strains; where everything comes from |

With it, the page shows under the check of the trait a line "Traits that map here": the records with a LOD of 3 or more (or 2, or 4) at a pattern of the stretch in view, each with its LOD here, which haplotype is higher, and whether this is the record's highest LOD in the genome. A button orders the strains by a record, and the record then gets the whole check. Without the file the page says nothing of it. The BXD family has one (10,475 published records of GeneNetwork at 7,326 patterns; `bxd_database/8_traits_at_places.py` of the LGD Toolkit); the rat family does not yet.

The scores are a screen that points: strain means against the haplotype, with no kinship. Mapping stays with GeneNetwork; ranking what is found stays with the Locus-Gene Dissector.

## The check (`qc.py`)

The same for every family: it takes the two founders' letters and the patterns from the caller. With about 200 strains and 7,000 patterns, 1,000 deals in plain Python would take minutes, so the deals use numpy when this computer's Python has it (0.1 s for the rat family, under 1 s for BXD; the thresholds are the same to six decimals, checked on the rat family). Without numpy a large family gets 200 deals, and the check says so in its text.

One rule changed on meeting a second family, and the file's header says so: a spread of 1.5 LOD between scales is flagged only if it is also a quarter of the LOD, or if the locus fails its test on one of the scales. (Coat color at *Tyrp1* in the BXD family has a LOD of 43 to 49 on every scale; a spread of 6 there changes nothing.)

## What is not yet true

- **The rat database still holds its founders' names** in its columns (`allele_bn_lx`, `allele_shr`); the `columns` map bridges them. Its next build (0.5) writes the neutral names, and the map goes.
- **Table `strain`** has `share_b`, `share_h`, `share_bref` in the rat database. Wanted: one row a strain and a haplotype.
- **One program, many families.** Today one program serves one family, on its own port (`rat.localhost:8767`, `bxd.localhost:8768`). Wanted: one program that finds every family folder and chooses by the name in the address.
- **Two founders are assumed throughout.** The UM-HET3 family has four, the Collaborative Cross eight, and the rows of the UM-HET3 family are single animals: a trait there is one value an animal, and the check's unit of inference changes with it.
- **The BXD family's database (0.1) is SNPs and indels only.** Large variants, tandem repeats, transposon variants, inversions, copy number, Chr Y and the mitochondrial genome are in the founder variant database (5.20) and on the mouse page, not yet here. BXD155 and BXD194 are left out until their genotypes are restored. Its impact grades are the build's own, from the founder database's words, not SnpEff's.
- **The mouse page** (`UMHET3/variant_browser`, browser 23.72) is a separate page still. A feature added to one page is owed to the other until the mouse page's features are in the core and it is retired.
- From the code review of 1 January 2027, still open: three readers of a typed place in the page where one would do; the page notes a locus as chosen before its data has come; rules of style left over from the mouse page.

## Several sets of loci for one family (0.7, page 0.40)

A set is a folder with `loci.tsv`, `traits.tsv` and, once the check has been written, `QC_report.txt`. The family's own folder holds the first set. `family.json` may name more under `"sets"`, each a folder (given from the family's folder, or in full). The page then offers **Change set** in the bar *Summary table of all loci*; the program reads the other folder's files, writes nothing, and the page loads again. The same bar has **Add loci**: it explains that a locus is one line of `loci.tsv` and gives the line for the stretch in view, to copy. The program writes into a set's tables only when the user presses **Add to this set** (next section), and at no other time. The choice of set belongs to the running program: every open tab of that program shows the same set.

A set says what it is in notes at the top of its `loci.tsv`: `# QTL set:`, `# Made by:`, `# Date:`, and if wished `# Version:`, `# Made with:` and `# Open first:` (the name of the locus that the page shows when it is opened; without it, the first row). The page shows the name, the number of loci and the date beside the word Locus; the opened bar gives the set's facts in full (from page 0.41 the bar itself does not repeat the name), and the name there links to the table (`/set/loci.tsv`; also `/set/traits.tsv` and `/set/QC_report.txt`). From page 0.45 the bar **Export**, the last of the bars, holds *Export locus for dissection* and *Export this set*: the set's three files as they are now in one ZIP file (`/set/export.zip`). The bar says when the report of the check is older than the tables.

## A trait read from GeneNetwork, mapped, and added to the set (0.8, page 0.43)

The box **Add loci** has two ways. *By hand* gives the line for the stretch in view, to copy into `loci.tsv`. *From GeneNetwork* is offered when `family.json` has `trait_link`, the address of a trait's public page at genenetwork.org with `{record}` where the record's number goes.

1. The user gives the number of a published record and presses **Read and map**. The program reads that one page (`/api/gn_record?record=`). It keeps the values of the family's strains, their standard errors and numbers of animals where the page has them, and the parents and F1 hybrids beside. It reads from no other place.
2. The program maps the trait on the strain distribution patterns with the check's own LOD, from strain means. On each chromosome a locus is the stretch round the highest pattern in which the LOD stays within 1.5 of that height. The box shows the highest locus of the genome and up to two more with a LOD of 3 or more, with the check of the trait at the highest one and the LOD that chance reaches in 5% of scans.
3. The user names a locus and presses **Add to this set** (`POST /api/add_locus`). The program adds one line to the set's `loci.tsv` and, if they are not there yet, the trait's columns to its `traits.tsv` (values, `[SE]`, `[N]`, and rows for the parents and F1). Before it writes, it puts a copy of each table as it was in the set's folder `history`. No copy is ever written over. The page loads again with the new locus in view, and the check of the trait is shown there as for any locus.

Limits. A record that needs a login gives no values this way: that needs GeneNetwork's API with the user's own token, which the program does not hold. The LOD is a quick one: map the trait in GeneNetwork with a mixed model before relying on a locus. `QC_report.txt` is not written again by an addition: run the check for the whole set before sharing it.

Safety. A request that changes anything (`/api/use_set`, `/api/add_locus`) is taken only from the program's own page: it must be sent as JSON and, if it names an origin, the origin must be this program. The program writes only `loci.tsv`, `traits.tsv` and the folder `history` of the set in use.

## Two smaller points of the page (0.8)

- **The two ends of a gene (page 0.42).** With `strand` of `+` or `-` in the table `gene`, a gene's bar carries 5′ at the end where transcription starts and an arrowhead at its 3′ end, and the locus line says where the peak lies with respect to the nearest gene that has coding sequence.
- **Trait values beside the strains (page 0.44).** The largest value of a column is written with four digits in all and every other value with the same number of decimals, in a monospace font. A column whose values reach a million is written in thousands, millions or billions, and its heading says so.

## Every gene of a locus, and what a family may add for it (0.9, page 0.50)

The table of variants has a row only where the founders differ. A gene in a stretch where they hardly differ has no row, and was nowhere on the page but in the picture. In a locus for copper in the brain this hid the two copper importers, *Slc31a1* and *Slc31a2*. So the page now has a bar **Genes in this locus**: every gene, along the chromosome, with its names, the differences between the founders inside it (sure and all), its sure coding changes, and a note. A gene with no sure difference says so, and says that this does not exclude it. Above the table of variants a line names the genes with coding sequence that have no row in it.

A family may supply three things for this, all optional:

- **`gene_names.tsv`** in the family's folder: `symbol`, `name`, `other_names`, one gene a row. `make_gene_names.py` writes it from NCBI Gene's table `gene_info` for the species. Without it genes are listed by symbol alone.
- **A row `keywords` in `traits.tsv`**, beside `what`, `source` and `units`: the words that mark a gene as named for the trait, with commas between them (for example `copper, ceruloplasmin`). Without the row the first word of the trait's name is used. A gene is marked when one of its names holds a word as a whole word. The bar's heading names the marked genes, so they are seen without opening it. Names with "zinc finger" or "ring finger" never count.
- **`"cautions"` in `family.json`**: a list of stretches (`chromosome`, `start`, `end`, `text`). The page shows the text, as a caution, at every locus and every view that overlaps a stretch. The BXD family has one: Chr 4 from 50 to 100 Mb, where the epochs of the family differ.
- **`"strain_groups"` in `family.json`** (page 0.54): groups of the family's strains by the number in a strain's name, for the BXD family the epochs. The check of every trait then tests whether its locus holds inside the groups (the values and the haplotypes are taken as differences from the mean of their group). A locus that no longer passes its test is flagged. A caution with `"test": "strain_groups"` shows how the test came out for the trait in view; where the trait passes it says "Test run and no issues for this trait" and shows the caution's `short` text in place of the long one.

The program counts the sure differences inside each gene from the column `tier` of the table `variant`, and sends the rs ID of a variant where the table has a column `rsid`.

Where no marker lies between two patterns, the rows LOD and Patterns are joined (the LOD in its one gray, the patterns by a thin line): a strain whose haplotype is the same on both sides keeps it across, so the LOD is carried across, as in interval mapping. The words under the pointer name the strains that switch haplotype inside such a stretch and say whether any of them has a value for the trait.

## A gene's own expression by haplotype (0.10, page 0.57)

Rob Williams, 2 January 2027: "We do need to list all protein coding genes in our table is some way and perhaps we can give them peak cis-eQTL scores in any BXD tissue. It really does not matter of the cis effect is an artifact of hybridization due to a SNP or indel or the real deal. If, in addition, the cis additive effect has a D high allele we can assume it is likely to be real." And: "This, by the way, is how I found both the Comt and the Gabra2 effects".

A gene whose own expression differs between the two haplotypes at the gene has a variant nearby that acts on it or on its measurement, whether or not the list of sequence differences holds that variant. So the column is a way to find variants the sequence calls miss: large ones, copy number, repeats. Where the founders hardly differ in sequence, it can be the only sign.

A family may supply, both optional:

- **`cis_eqtl.tsv`** in the family's folder, one gene a row, with a first row that names the columns: `symbol`; `score`, the strongest difference among the expression records tested, as the minus log10 of its P in one test at the gene (2 or more counts as a difference); `difference`, second founder minus first, in the record's units; `higher`, the letter of the haplotype that is higher, where the score is 2 or more; `strains`; `tissue`; `dataset` and `record`, which name the record; `score_allowing_for_groups`, the same test allowing for the family's `strain_groups`; `records` and `records_with_cis_peak`, how many records the gene has and how many have a stored peak at the gene. A gene may be listed with an empty `score`: no record could be tested. Lines that begin with `#` are notes.
- **`"expression_link"` in `family.json`**: the address of a record's public page, with `{record}` and `{dataset}`. A score in the table is then a link to its record.

The table *Genes in this locus* then has a column *Own expression by haplotype*, and its heading counts the genes with a difference and those where the second founder's haplotype is higher. `/api/region` sends the rows of the stretch as `gene_cis`, `/api/status` counts the family's rows as `cis_genes`, and the locus packet (1.2) carries `gene_cis`. A family without the file has no such column. The BXD family's first file covers 17 genes of one stretch, each tested one record at a time; a table for the whole genome is work to come.

## Stretches with more copies on one haplotype (0.11, page 0.58)

Read depth sorted by haplotype shows two things: a stretch that the strains with one haplotype lack (`depth_deletion`, since the rat family's database 0.4), and a stretch of which they carry more copies. The second was added when a well-known duplication of one founder, which no call set of the family held as a row, turned out to be plain in the depth of every strain that carries that founder's haplotype, with one strain as an exception.

- **`depth_gain`**: the columns of `depth_deletion`, with `gained_in` and `gained_bins` in place of `lost_in` and `lost_bins`. `depth_2` and `depth_1` are the mean depth of the strains with each haplotype as a share of their usual depth (2.7 means 2.7 times). **`depth_gain_strain`**: `temporary_id`, `strain`, `haplotype`, `depth`.
- The page lists such a stretch as a large variant of type DUP, says in Flags how many times the usual depth each group has, and draws a dark outline on the row of every strain whose own depth is 1.6 times its usual depth or more. A strain that carries the haplotype without the extra reads has no outline, so it stands out.
- **`"depth_bin"` in `family.json`**: the size in bp of the bins in which depth was counted (the rat family's step used 2,000, which is the default; the BXD family's used 1,000). The page's sentences about depth name it.
- **`"depth_check"` in `family.json`**, optional: `{"source": "..."}`, words for a second source that the family set its depth stretches against. Where the columns `long_read_share` and `long_read_id` of a depth table are filled, the page says for a stretch on the second founder's haplotype whether that source holds it too. (The two column names come from the rat family, whose second source is long reads.)
- `/api/region` sends `depth_gains`, `gain_columns` and `gain_strains`; `/api/status` counts them under `census.gains`; the locus packet (1.3) carries them as `stretches_with_more_copies_on_one_haplotype`.
- Limits, as for the stretches that a haplotype lacks: depth is read only at sites where some strain has a variant, so the tables list sure cases and are not a census.

## One row for each gene inside a large deletion or duplication (0.12, LGVB v0.59)

Rob Williams, 2 January 2027, of a duplication whose one row named four genes: "It might be better to list every gene model on its own line through the duplication so that users can click individualy on the involved gene and be sent to either NCBI or GN for further information."

- **The rows.** A large variant of type DEL or DUP has one row for each gene of table `gene` that it overlaps, in order along the chromosome. Every such row repeats the variant's place, size and flags, and names one gene. Function says how much of that gene lies inside: "whole gene inside", or a share such as "56% of the gene inside". A stretch that overlaps no gene keeps its one row, with the genes on either side. Inversions and joints to another chromosome keep one row, since a gene inside an inversion is not gained or lost.
- **The counts.** The sentence over the table counts a variant once and says how many rows the table has. A note or a pick belongs to one gene's row.
- **A search for a gene finds the variant.** While several names shared one cell, a search for one of them did not list the variant.
- **`"expression_search_link"` in `family.json`**, optional: the address that lists a gene's expression records for the family, with `{symbol}`. The page puts a small link after each gene of such a row, labeled with **`"expression_search_label"`** (default "expression"). The BXD family's is a search of GeneNetwork, labeled GN. The program checks that the address is a web address, as for the other links.
- **Gene models.** A gene model that the page leaves out (`gene_models`) gets no row. A stretch that overlaps gene models only keeps its one row.
- **Strains, in a stretch between two patterns.** The column Strains counts the strains by the haplotype each carries at the row's place. Between two patterns the cell used to be empty. Now each strain's own stretch of one haplotype says what it carries there, and only a strain that changes haplotype right there is counted as "at a crossover".

## An ID of the database's own, where a variant has no public ID (0.13, LGVB v0.60)

Rob Williams, 2 January 2027: "Feel totally free to make up IDs. NCBI is way too ... slow to wait for them. ... Just keep track of what is us working at the coal face and what is dirt common ids. If you want you can give them all 'gn' for a preface and then a bland 7 number value so as to not make our IDs 'type' or 'context' dependent."

- **The column `own_id`**, optional, in `variant`, `depth_deletion` and `depth_gain`: an ID that the makers of the database gave a row that has no rs ID. A row has an rs ID (`rsid`) or an ID of the database's own, never both, so the two columns keep "common" and "ours" apart. The program sends the column where a table has it.
- **How an ID should be made** (the BXD family's rule, and our advice): a short prefix and a running number, one series for every kind of thing, with the kind in a column and never in the ID. An ID is given once and never changed; a later version of a database takes every ID from the version before it. The BXD family's IDs are gn and seven digits.
- **The page.** Variant ID shows the rs ID, else the database's own ID, else the variant's place and alleles. The hover says which kind of ID it is, in the family's words (`texts.own_id_title`), and gives the place. The column that was Temporary ID is now **Place ID**: a variant named by its place and change ("4:62393524 C>A", "4:62496001-62524000 DUP"), for every row, hidden until asked for.
- **The search box finds an ID**, the database's own or an rs number, opens the stretch around the variant and lights its row. `/api/search` looks for an ID only when the request says `ids=1`, which the page sends when the reader presses Search and not while typing: the rs numbers have no index, so that search reads the table once.
- **The locus packet (1.4)** carries `own_id` among the columns of the variants and of the stretches seen in read depth.

## A row in the table for every gene (0.15, LGVB v0.62)

Rob Williams, 2 January 2027: "I still do not see an listing for the protein-coding genes in this interval. I want Byron to SEE all genes in the interval."

- Every gene with coding sequence in the stretch has a row in the table of variants. A gene in which no variant is listed gets a row of its own at its start: type "gene", no alleles. Function says how many differences lie inside it that are not listed ("281 differences inside, none listed"), or that none is known. Flags says why the row is there, that such a gene is not excluded as a candidate, and what the gene's own expression shows where the family has a cis score for it.
- The sentence over the table counts variants and such genes apart. The box **A row for every gene**, in the selection tools, is ticked from the start; the choice **Genes with no variant listed**, under Type, lists only them. A filter that asks for a kind of variant (an impact, a function) leaves them out.
- A family supplies nothing new for this: the rows come from the table `gene`. Gene models that the page leaves out (`gene_models`) get no row.

## Every variant of a long stretch; open fonts; Place ID (0.16, LGVB v0.64)

Rob Williams, 2 January 2027, of a gene's row that read "39 variants in the gene, none listed here": "Why do we not list the variants in this gene? Is it the Selection tool setting? How do I see ALL variants. I thought I was seeing all variants."

- **Every variant.** A stretch over 3 Mb (`EVERY_VARIANT_UP_TO` in `serve.py`) still comes with the variants rated high, moderate or low, so that a long locus opens fast. The choice **Every variant**, under Variants listed, now asks the program for all of them: `/api/region?...&all=1`. The answer stops at 60,000 rows (`MOST_ROWS`) and the page says so. Two buttons do the same: **List every variant**, in the sentence over the table, and **List them**, on the row of a gene in which no variant is listed, which also goes to the first variant of that gene.
- **A row for every gene, under either choice.** The rows of genes are made for every gene, and the table shows one wherever no variant of the gene is listed under the choices made. A stretch shown with its rated variants has the same rows whether the program sent every variant or not.
- **Menus.** The first choice under Type is now "Any kind", as in the other menus: "All: SNPs, indels and large variants" was read as "every variant is listed".
- **Fonts.** Rob Williams: "Legibility should rule (and open fonts)", and "let's make the whole page use open fonts". The text is in Atkinson Hyperlegible Next (Braille Institute; SIL Open Font License) and the numbers, IDs, alleles and gene symbols in Maple Mono (SIL Open Font License). The files and their licenses are in `core/fonts`, which `serve.py` serves; a package must hold that folder. Signs that the text font lacks (triangles, the flag) come from Maple Mono.
- **Place ID.** Rob Williams: "The Place ID column is using up way too much horizontal space. At a minimum it should be off by default. I am not really sure what it adds." It holds the database's key of a row and repeats Chr, Mb, Reference and the alleles. It is hidden once in every browser, whatever columns the browser had kept, and is no wider than 150 px when a reader brings it back.
- A family supplies nothing new for any of this.

## How far a row lies below the peak: the column Drop in LOD (0.17, LGVB v0.65)

Rob Williams, 2 January 2027: "when I am scrolling in the table I want to know how 'far' from the peak I am in terms of LOD or -logP at every candidate gene. If I am down by only 0.2 to 0.5 I do not discount candidate genes at all. But when I get to a 1.0 drop in linkage I begin to discount." And of what to show: "Link loss in percent of peak where a loss of 1 unit is down from 100 to 10%".

- **The column** stands between Gene and Impact while a trait is shown (the trait of the locus, or the one that orders the strains), and is hidden otherwise. Each cell has two numbers: the drop, which is the highest LOD of the stretch drawn minus the LOD at the row; and 10 to the power of minus the drop as a percentage, which is the likelihood of the data with the cause placed at the row, as a share of that at the peak (0.3: 50%; 0.5: 32%; 1.0: 10%; 2.0: 1%).
- **The LOD** is the one of the LOD row of the picture: the strains' means against their haplotype at the pattern that holds the row, with no correction for kinship. Between two patterns the strains whose haplotype is not known at the place are left out. A gene with no listed variant and a large variant take the highest LOD along their length.
- **How it looks.** Bold to a drop of 0.5, and black throughout. LGVB v0.65 faded the numbers beyond a drop of 1.0; Rob Williams, the same day: "I do not think we should change the font color from black to gray" and "Makes it hard for old geezers like me to read." Gray on this page means an uncertain call and nothing else (0.18, LGVB v0.66). The hover gives the two LODs. Sorting by the column sorts by the drop, and the export has the drop as a number.
- **What it is not.** A support interval needs a model of how LOD falls with distance; here each step down rests on the few strains that switch haplotype at that place, so a step can be the word of one strain. The column is a guide for reading the table.
- A family supplies nothing new for this.

## The browser's Back and Forward; the strains behind a drop (0.19, LGVB v0.67)

Rob Williams, 2 January 2027: "if I click on 'List them' I lose the LGVB. The return does not get me back to local-host. Is there a way to make this smooth for all users?"

- **Steps.** The page kept no history of its own, so the browser's Back left it. Now every stretch that is loaded (a locus of the set, a gene, a stretch typed or moved to) and every switch between the short list and every variant is a step in the browser's history (`history.pushState`). A step holds the locus or the gene, the stretch, which variants are listed, and how far down the page the reader was. Back and Forward open the step again through the page's own functions (`openLocus`, `openGene`, `openRegion`, `listEveryVariant`).
- **A button too.** While every variant of a stretch over 3 Mb is listed, the bar over the table and the sentence over it have **Back to the short list**, which returns to the rated variants at the gene whose button **List them** was pressed.
- **The strains behind a drop.** Rob Williams, of a drop of 1.6 that one strain made: "Ah, a drop due to data from one strain. Risky to take the drop too seriously then if there were strong candidates in the drop." The hover of a cell of Drop in LOD now names the strains with a value whose haplotype at the row differs from that at the nearest place on the plateau of the peak (the patterns within 0.05 of the highest LOD that count the most strains), each with its value and its two letters, and says so when the drop rests on one or two strains.
- A family supplies nothing new for this.

## CpG sites whose methylation was measured (0.14, LGVB v0.61)

Rob Williams, 2 January 2027: "Would it make sense to add mouse CpG sites to our LGVB. I think Beni would greatly appreciate this addition."

- **`cpg_sites.tsv`**, optional, in the family's folder: one row a CpG. Columns: `id`, `chromosome`, `position` (the first of the CpG's two bases), `strand`, `gene`, `where`, `mean_methylation`, `with_age` (gain or loss), `with_lifespan`, `with_diet`, `with_weight` (pos or neg, each only where the family's study found an effect), `variant_at_site` (the ID of a variant at one of the CpG's own two bases), `variant_sure` (yes or no) and `variants_under_probe`. Lines that begin with # are notes.
- **The page** draws a row CpG sites under Hotspots: a tick a site, taller and black where a variant changes the CpG itself. Such a site is whole on one haplotype only, so its methylation must differ between the haplotypes: a marker of its own kind, and a check of a sample's strain. The hover gives the site's name, place, gene, mean methylation and what the study found, then the family's own sentence (`texts.cpg_title`). In the table, Flags says of a variant that it changes a CpG site.
- The BXD family's file holds the 27,965 CpGs of Mozhui and colleagues 2022 (eLife 11:e75244); 41 are changed by a variant of the D haplotype.
- `/api/region` sends `cpg_sites` and `cpg_columns`; `/api/status` gives the count as `cpg_sites`; the locus packet (1.5) carries them.
- **A cofactor in the list of nearby traits.** Where the table `trait` of the traits at places has a column `class` and a record's class names a cofactor or metadata, the list says so beside the record: such a record maps, but is not a measured trait.

## What the program writes, and whom it answers (0.10)

An independent review of the program (2 January 2027) led to these rules, which a family's files must fit:

- **A family's folder is trusted as the program is.** `family.json` may hold HTML in its `*_html` fields, and its `sets` and `database_folders` may point anywhere on the computer. So take a family folder only from someone you would take a program from. An address in `trait_link`, `gene_link` or `expression_link` must begin with `https://` or `http://`, and a color must be written as `#` and 3 to 8 hexadecimal digits; anything else is dropped.
- **The tables of a set are text with a line feed or a carriage return at the end of each line.** No other character ends a line. A locus's name may not begin with `#` or a quotation mark, and `loci.tsv` needs a column `trait` before the page can add a locus to it.
- **Writing happens one request at a time.** The page names the set it shows when it adds a locus; if another tab has changed the set, the addition is refused. If the second table cannot be written, the first is put back as it was.
- **Only the program's own page may ask.** A request for `/api/...` that a browser marks as coming from another site is refused, as is a request from another site for a set's file, unless a person followed a link to it. The page may not be shown inside another site's page.

## The locus packet: what the browser hands to a tool that dissects a locus (0.6, page 0.38)

Rob Williams, 1 January 2027: "When we export a locus we will be exporting it to a tool like the LGD for dissection. I wonder if we want to make that connect explicit and if so, what does LGD need from LGVB?"

The browser's part ends at the locus; a tool such as the Locus-Gene Dissector goes on to the gene. The packet is what passes between them: one JSON file for one locus, made by the program, so that the button **Export locus for dissection** and a tool that asks a running browser get the same thing.

```
/api/locus_packet?locus=<the locus's name>[&margin=<bp on each side; 500000 if not given, 5000000 at most>]
```

| In the packet | What it holds |
|---|---|
| `format`, `format_version` | `LGVB locus packet`, `1.0`. A reader should refuse a format it does not know |
| `made`, `page_version`, `database`, `database_source`, `database_build` | When and from what the packet was made |
| `family`, `set` | The family (genome, founders, haplotype letters), and the set of loci: its name, who made it and when |
| `locus`, `stretch` | The locus as its author gave it, and the stretch the packet covers: the locus and a margin on each side |
| `trait`, `check_of_the_trait` | Description, source, units, the strains' values with standard errors and numbers of animals, the parents and F1 if given; and the whole result of the page's check |
| `scan` | One row a strain distribution pattern, in order: every strain's haplotype letter, and the trait's quick LOD there, or that the fit is perfect |
| `haplotype_segments` | Each strain's segments, from which its crossovers are read |
| `genes`, `variants` | Every gene and every variant of the stretch; `variants.complete` is false if the list was cut |
| `large_variants`, `large_priors`, `stretches_lacked_by_one_haplotype`, `hotspots` | The optional tables, where the family has them; otherwise null |
| `other_traits_at_the_stretch` | The other records that map there with a quick LOD of 2 or more, where the family has a database of traits at places |
| `not_in_this_packet` | What the dissector must fetch elsewhere: expression, regulatory DNA, human genetics, engineered alleles and the literature, a mixed-model mapping |
| `what_to_send_back` | What the browser hopes to get back: a table of genes with rank, score and evidence, and notes keyed to variants |

Rows of genes, variants and patterns carry a `zone`: `locus`, `proximal margin` or `distal margin`. The margin is there because a variant outside a locus's limits can act on a gene inside them; it is not a second, wider locus.

Two cautions. Every LOD in a packet is a quick one from strain means. And a packet made from a database of traits at places carries descriptions of the records that map nearby: share it only with people who may see those records.

Packet 1.1 (page 0.50) adds `gene_names` (for each symbol, the full name and the other names) and `gene_sure_differences` (for each symbol, the number of sure differences inside the gene). A reader can then name the genes that do what the trait measures, and the genes with no difference inside, before it looks at variants.

Not built yet: the way back. The browser cannot yet show a table of ranked genes at a locus.

## The order of work from here

1. The BXD family's large variants, repeats and inversions as the optional tables; Chr Y and Mt.
2. QTL sets for the BXD family (the first is built), their loci drawn from the database of traits at places. A database of traits at places may hold records that their source shows only after a login: a copy that is shared keeps the published records and the recipient's own, and nothing else. The same database for the rat family, from GeneNetwork's HXB/BXH records.
3. One program, many families, chosen by host name.
4. Neutral column names in the rat database (0.5).
5. Four and eight founders, and single animals (UM-HET3, the Collaborative Cross).
6. The mouse page retired.

## What a future session needs to add family number 1,000

This file, `How_to_Add_Your_Own_Loci`, and two families as models: the rat's build (`hxb_bxh/1` to `3` in this repository, from joint calls of founders and strains) and the BXD's (`bxd_database/7_build_lgvb_database.py` in the LGD Toolkit, from a founder variant database and the strains' haplotype segments). The steps: read each strain's haplotypes, build the database of this layout with the neutral names, write `family.json` with the family's own sentences, start the program with `LGVB_FAMILY`, and read every view of the page for a word that belongs to another family.
