# UM-HET3 animals in long reads: a check of the founder variant database

**Credit.** These data come from a collaboration led by Rob Williams with Michael MacArthur, Sarah Mitchell, Suheeta Roy, Amandeep Bajwa and Khyobeni Mozhui.

**What this is.** Nanopore reads of 36 UM-HET3 animals (cell lines from embryos), used to check the founder calls of the database in UM-HET3 animals themselves. The scripts were run in the analysis repository, so their paths (`UMHET3/macarthur_drive`, `data/local/...`) are that repository's. The reads themselves are not here.

## The reads

- **Five MinION runs** of 10 to 15 August 2023, on four flow cells (R10.4.1, native barcoding kit SQK-NBD114-24). The run sheets name no samples, only barcodes.
- **Aligned on the sequencing computer** by guppy 6.5.7 with minimap2 2.24, on GRCm39 with RefSeq names (`NC_000067.7` is Chr 1).
- **Depth is low:** 0.09 to 0.46 of the genome per animal, and 22.8 Gb in all, about 8 times the genome. Pooled, that is about 2 reads per founder haplotype at any place.

## Steps and what they found

| Step | What it does | Result |
|---|---|---|
| `1_founder_alleles_in_nanopore_reads.py` | Counts each founder's own base at its private SNPs in the reads of every Nanopore barcode. | All 81 barcodes with enough reads carry all four founders: UM-HET3 animals, not F1 parents. |
| `1b_lines_among_nanopore_barcodes.py` (exploratory) | Joins barcodes that are the same animal, using a library that was sequenced twice as the control. | 36 animals, each a single animal, 22 female and 14 male. Library 3 holds 16; libraries 1 and 2 together hold the same 20 as library 4. |
| `3_large_variants_in_long_reads.py` | Checks the 90,964 large insertions and deletions of the database in the long reads, founder by founder. Each read is given to a founder by the SNPs on it. | 57,173 got a read. 75,001 founder calls supported, 993 contradicted (1.3%). 31,259 variants seen in a founder that carries them. 983 variants contradicted, 789 of them in tandem repeats. For the BXD family: of the variants where D differs from B, D reads show 13,438 and contradict 86. |
| `4_mitochondria_and_parental_x.py` | Names each animal's mitochondria from three published sites, and reads the sire's X from step 1's counts. | All 36 carry BALB/cByJ mitochondria (35 on all three sites, one on a single read at 9348). The sire's X is C3H/HeJ in all 22 daughters. All 36 fit the usual cross: CByB6F1 dam, C3D2F1 sire. |
| `5_mitochondrial_genomes_nanopore.py` | Reads the whole mitochondrial genome of the 36 animals, pooled (depth about 470) and one by one, by strand. | The pooled sequence differs from the C57BL/6J reference at 9348 and 9461 only, and the run of A near 9821 is 9 long: the published BALB/cByJ genome. No animal differs from the pool. Eight positions look mixed, seven of them at CG pairs with unequal strands, which is how base modification misleads the basecaller. |

Each step writes a run record (`*_run_info.txt`) with its settings and full counts. The per-variant table of step 3 is `3_large_variants_in_long_reads.tsv.gz`: for each large variant, the reads of each founder that show it or show the reference, and a verdict.

## Limits

- **The long reads are thin.** 37% of the large variants got no read, and the reads cannot call new variants in one animal.
- **A read is given to a founder only when SNPs on it allow.** 69% of reads carry too few SNPs and were left out of step 3.
- **Step 3 reads insertions and deletions from the alignments,** so an insertion is seen only by a read long enough to hold it, and inversions are not checked.
- **Mitochondrial strain sites** are from GenBank EF108333 (BALB/cByJ), EF108335 (C3H/HeJ) and EF108337 (DBA/2J), of Yu et al. 2009 (Genome Res 19:159): 8889, 9348 and 9461. A run of A near 9821 also differs, but Nanopore reads miscount it.
- **Step 1b is exploratory:** its same-line rule was set after step 1's rule proved too strict.
- **In the database:** version 5.16 carries step 3's verdict for each large variant (`long_read_status` and the columns beside it) and the mitochondrial variants.
