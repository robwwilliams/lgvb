# How to add your own loci to a Locus & Genome Variant Browser

Version 1.5, 1 January 2027 (the row keywords, and the list of every gene of a locus; 1.4: the short way for a published record of GeneNetwork: the page reads it, maps it and adds it; 1.3 added the notes that say who made a set and when; 1.2 added rows for the parents and an F1 in the table of traits; 1.1 made the words of the check plain). By Rob Williams and Claude (Fable 5.2). Written for the HXB/BXH rat family; the same steps will serve every family the browser is built for.

## What this is for

The Locus & Genome Variant Browser (LGVB) is meant to travel with a paper: as an appendix to a study that maps loci (a QTL study) or that asks what else a variant does (a PheWAS). A reader opens it on their own computer and sees, for each locus of the paper, the strains' haplotypes, the trait, every sequence difference, and a check of the trait.

The browser has two parts.

- **The family's part** is the same for every paper: the database of variants and haplotypes, the page, and the small program behind it. You do not change it.
- **Your paper's part** is small, and is called a **QTL set**. It is two plain tables and one report:

| File | What it holds | Who writes it |
|---|---|---|
| `browser/loci.tsv` | One row a locus: its name, its place or gene, what maps there, the source, its trait | You |
| `browser/traits.tsv` | One column a trait, one row a strain: the strain means | You |
| `browser/QC_report.txt` | The check of every locus and its trait | The program |

Name your set `<Family>_<Team or first author>_QTL_Set_<year>`, for example `HXB_BXH_Pravenec_QTL_Set_2027` or `BXD_YourName_QTL_Set_2027`. You may add a row named as each founder, and one named as an F1, to the table of traits: the page draws them among the strains and says whether the parents differ in the same direction as the locus, and no test uses them. Put the name in the first line of both tables.

Say who made the set and when, in two more notes under the name in `loci.tsv`: `# Made by: <names>` and `# Date: 01Jan2027`. The notes `# Version:` and `# Made with:` are optional. The page shows the set's name, the number of its loci and its date beside the word Locus, and the name is a link to the table itself, so a reader can always see whose set is open.

We assume you will do this with an AI assistant. The section "Working with an AI assistant" says what to give it and what to ask of it. Do the check yourself.

## Before you start

1. Unpack the package and start the browser (see `READ_ME_FIRST`). Open a locus that is already there, such as *Cd36*, so that you know what a finished locus looks like.
2. Keep a copy of `loci.tsv` and `traits.tsv` as you received them.
3. Both tables are tab-separated text in UTF-8. Write numbers with a decimal point: `10.6`, never `10,6`. The program refuses a decimal comma and tells you the line.

## Route A: a trait that is already in GeneNetwork

Use this when the strain means are a record of GeneNetwork (genenetwork.org), such as a published phenotype or the expression of a gene.

**The short way, for a published phenotype.** On the page, open *Summary table of all loci* and press **Add loci**. Under *From GeneNetwork*, type the record's number and press **Read and map**. The program reads the record's public page, maps the trait on the strains' haplotypes, and shows the loci it finds, with the check of the trait. Read the check. If the locus is worth keeping, give it a name and press **Add to this set**. The program adds one line to `loci.tsv` and the trait's columns to `traits.tsv`, and first puts a copy of both tables in the set's folder `history`. The page then opens the new locus. Afterwards, open `loci.tsv` and improve the sentence in the column `what`: it holds the record's description, and you know better what maps there.

This way does not work for a record that needs a login, for the expression of a gene, or for data of your own. For those, follow the steps below.

1. **Find the record** and write down its ID and its data set. Take the strain means from the record's own page. Take the standard errors and the numbers of animals too if the record gives them.
2. **Add a column to `traits.tsv`.** The first row is the trait's name. Then one value for each strain. Put the standard errors in a column named as the trait with ` [SE]` after it, and the numbers of animals in one with ` [N]`.
3. **Fill the rows at the top:** `what` (one sentence on what was measured, in which tissue, sex and age), `source` (the record's ID, the data set, and the paper with its DOI), and `units` (for example `log2 units`, `mm Hg`, `mg`). The units are printed with the effect of the locus. A fourth row, `keywords`, is optional: the words that say what the trait is about, with commas between them (for example `copper, ceruloplasmin`). In the bar *Genes in this locus* the page marks every gene that has one of these words in its names, so that a gene that does what your trait measures is seen at once. Without the row the page uses the first word of the trait's name.
4. **Add a row to `loci.tsv`:** a name, the gene or the place, a sentence on what maps there, the source, and in the column `trait` the exact name of your column in `traits.tsv`.
5. **Say which test is fair** in the column `test`. Write `cis` only if the trait is the expression (mRNA or protein) of the locus's own gene. Leave it empty for every other trait. The check below explains why.
6. Reload the page and open your locus.

Do not copy a peak position or a LOD from GeneNetwork's record page into your table as a result. Older stored peaks were computed long ago with other markers and other methods. They tell you where to look. The place in your table must come from a fresh mapping on current genotypes.

## Route B: your own new data

Use this for data that are not in GeneNetwork yet.

1. **One value a strain.** The browser works with strain means. Average your animals within each strain first, and keep the number of animals and the standard error of each mean. If sexes, diets or ages differ, make one column for each, or adjust for them first and say how.
2. **Name the strains as the family does** (`HXB1`, `BXH2`). `HXB-1` and `HXB1/Ipcv` are read as the same strain. The page names any row it could not match.
3. **Keep the scale you measured in**, and give its units. The check will say if another scale looks better. Do not transform the values to make a locus stronger.
4. **Map the trait before you claim a locus.** The page computes a LOD at every stretch of the genome by a simple regression of the strain means on the haplotype. It is a good guide. It does not correct for relatedness among the strains. For the paper, map the trait with a mixed model (GEMMA in GeneNetwork) and give that result.
5. Then follow steps 2 to 6 of Route A.

## The check that comes with every trait

The page shows a check under every trait it shows. It cannot be turned off. It gives one of two results: **no warnings**, or a number of **warnings**. Open "Full check" to read every number.

A warning is not a failure. It is a question that a reviewer would ask. The check asks you first.

| The check | What it looks for | What to do if it speaks |
|---|---|---|
| Strains | Fewer than 20 strains with a value; fewer than 4 strains on one side of the locus | Say so in the paper. With few strains only large effects can be seen, and the effect at a peak that was chosen for its height is overestimated. |
| Outliers | A strain far from all the others, or a strain that lies among the values of the strains with the other haplotype | Look at that strain's records and animals. It may carry a variant of its own, it may have switched haplotype beside the locus, or the animals may not have been that strain. Keep it or drop it for a reason, and say which. |
| Scale | Whether the LOD changes much between the scale as given, log2 and square root; whether the standard errors grow with the means; whether the result survives on ranks | Choose the scale for a reason that has nothing to do with the LOD, before you look at the LOD. We prefer log2 where the error grows with the value. Give the trait in that scale. |
| Thresholds | Whether the LOD passes the test that is fair for it | See the next paragraph. |
| One strain | The LOD with each strain left out in turn | If one strain carries the locus, say so, and treat the locus as a lead until more strains are measured. |
| The peak | Whether the trait's highest LOD in the genome is at your locus | If it is elsewhere, your locus is not the trait's best locus. Report the best one too. |

**Which threshold is fair.** There are two cases, and mixing them up is the most common mistake.

- **A scan of the genome.** You measured a trait and looked everywhere for where it maps. Many places were tested, so chance alone gives a high LOD somewhere. The page shuffles your values among the strains 1,000 times (a permutation test) and keeps the highest LOD in the genome each time. A locus is *significant* if fewer than 5% of those permutations reach its LOD, and *suggestive* if fewer than 63% do. A suggestive locus is not a locus yet.
- **A gene at its own place (`cis`).** You asked one question that you chose beforehand: does the expression of this gene differ with the haplotype at this gene? That is one test. A value of -log10 P of 2 or more is enough, and no genome-wide threshold applies.

A LOD and a -log10 P are different numbers. The check gives both.

**What the check cannot see.** Say these in your paper yourself.

- How many traits you looked at before you chose this one. If you scanned 200 traits and report the best three, say so.
- Batch, sex, age, diet and litter.
- Whether the animals measured were the strain they were labeled as.
- Relatedness among the strains. Some pairs of strains share part of their ancestry after the first cross. A mixed model allows for that; the page's LOD does not.

## The report for your supplement

When your loci are in, write the check of every locus to one file:

```
python3 browser/serve.py qc
```

It writes `browser/QC_report.txt`. Send it with your set. A reader can run the same line and must get the same numbers, because the permutations use a fixed seed.

## Working with an AI assistant

Give the assistant this file, `READ_ME_FIRST`, `browser/loci.tsv`, `browser/traits.tsv`, and the folder of the package. The first lines of the two tables say exactly how a row and a column are written, and give the database query that finds a gene's place.

A prompt you can paste:

> I am adding loci to a Locus & Genome Variant Browser. Read `How_to_Add_Your_Own_Loci`, `READ_ME_FIRST`, and the first lines of `browser/loci.tsv` and `browser/traits.tsv`. Then add the loci and traits I list below, in the same form. Rules: (1) never invent a value, a position or a citation, and tell me what you could not find; (2) copy strain values without rounding or transforming them, and record the source, the units and the genome assembly of every position; (3) do not change the database, the page or the program; (4) when you are done, run `python3 browser/serve.py qc`, read `browser/QC_report.txt`, and give me every point it raises, in plain words; (5) do not drop a strain, change a scale or move a locus to make a point go away: that is my decision, and I will say what I decide in the paper.

The assistant can add rows faster than you can. It cannot know which strain's animals were odd on the day, or how many traits you tried. Those are yours.

## What to send with a paper

- Your `loci.tsv` and `traits.tsv`, with your set's name and date in their first lines.
- `QC_report.txt`.
- The name and version of the family package you built on. The page shows both at the top.

A reader puts your two tables into the `browser` folder of the same family package and sees your paper's loci.

## An example: *Cd36* in the HXB/BXH family

The trait is *Cd36* mRNA in fat, a record of GeneNetwork. The locus is *Cd36* itself, so the test is `cis`. The check says: 29 strains; LOD 11.5; one warning. BXH13 carries the B haplotype at *Cd36* but has the low expression of the strains with H. The sequenced BXH13 animal has normal read depth across the deletion that the H strains carry, so it does not carry that deletion. Either the rats measured in 2005 differed from the sequenced animal, or that sample was not BXH13. That is a question for the colony's records, and it is the kind of question the check exists to raise.

## What will change

The browser is being rebuilt so that one program and one page serve every family, with the family described by a settings file and a database of a fixed layout. Your two tables will stay as they are.
