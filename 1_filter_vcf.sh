#!/bin/sh
#
# 1_filter_vcf.sh - Step 1 of the UM-HET3 founder variant database: the sites at which a founder departs from the reference genome
#
# Written by Claude (Fable 5.2) for Rob Williams, 7 December 2026.
#   - Input:  Supplementary Table 17 of Arends et al. 2026 (Nature 654:437): one VCF per chromosome (1-19 and X), GRCm38 = mm10, calls by
#             bcftools mpileup for BALB/cByJ, C57BL/6NJ, C3H/HeJ and DBA/2J (in that order), already filtered at QUAL >= 30.
#   - The B6 founder of UM-HET3 is C57BL/6J, which is the reference genome. The sequenced C57BL/6NJ is a substrain, kept only as a check.
#   - Output: data/local/founder_db/chr<N>.tsv, one row per record in which BALB/cByJ, C3H/HeJ or DBA/2J is not called 0/0
#             (chr, pos, ref, alt, qual, indel, four genotypes, four read depths), and chr<N>.log with the counts.
#   - Nothing else is filtered here. Depth, heterozygous calls and missing calls are judged in step 2.
# Run from the top of the repository:   sh 1_filter_vcf.sh        (about 3 minutes on one core)
#
ARCHIVE=data/local/Arends_Supplementary_Table_17_Founder_sequence_variants_18Aug2025.zip
FOLDER_IN_ARCHIVE="S_Table_1_founder_sequence_variarnts_18Aug2025."
OUTPUT=data/local/founder_db
mkdir -p "$OUTPUT"
for CHROMOSOME in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 X; do
  unzip -p "$ARCHIVE" "$FOLDER_IN_ARCHIVE/Founders.snps.$CHROMOSOME.vcf.gz" | gzip -dc | awk -f filter_vcf.awk > "$OUTPUT/chr$CHROMOSOME.tsv" 2> "$OUTPUT/chr$CHROMOSOME.log"
done
wc -l "$OUTPUT"/chr*.tsv | tail -1
