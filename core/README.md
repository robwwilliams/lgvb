# The common core of the Locus & Genome Variant Browser

One page and one program for every family of every species. Nothing about a species, a strain or a genome is written into them.

| File | What it is |
|---|---|
| `index.html` | The page |
| `serve.py` | The program that reads a family's database and answers the page. Python 3.7 or later, standard library only |
| `qc.py` | The check that comes with every trait: strains, outliers, scale, genome-wide thresholds by permutation, each strain removed in turn |
| `families/bxd/` | An example family: the mouse BXD family on GRCm38 |

This is a copy of the page and program at version 0.25 of 1 January 2027. The mouse UM-HET3 and BXD page in the top folder of this repository (`index.html`, built by the numbered steps) is the older page, and is still the one with large variants, repeats and inversions. Its features are being moved into the core.

## What a family supplies

A folder with:

- `family.json`: the family's name, genome, founders, haplotype letters, colors, examples, and the sentences that are its own.
- `loci.tsv` and `traits.tsv`: a set of loci and the traits that map to them. The program writes `QC_report.txt` from them.
- A SQLite database with the tables the program reads: `chromosome`, `gene`, `strain`, `haplotype_segment`, `pattern`, `pattern_call`, `variant`, `variant_count`, `source`, `column_dictionary`, `build_info`. Optional tables: `structural_variant`, `large_prior`, `depth_deletion`, `hotspot`. An optional second database holds every trait's LOD at every pattern, for the list of traits that map at a place.

The two founders' alleles are in columns `allele_1` and `allele_2`, in the order of the founders in `family.json`.

## Running it

```bash
LGVB_FAMILY=families/bxd python3 serve.py
```

Then open the address it prints (for the BXD family, http://bxd.localhost:8768). Nothing is installed and nothing leaves the computer. If Python has numpy, the check's permutations are faster; the answers are the same without it.

The BXD family's database (1.3 GB) is not in this repository and is not yet released. Without it the program stops and says which file it looks for.

## The BXD example

196 strains, 7,326 strain distribution patterns and 7.31 million SNPs and indels at which C57BL/6J and DBA/2J differ, from the founder variant database of this repository (version 5.20) and the family's haplotypes. Seven loci as examples (Tyrp1, Myo5a, Nnc1, Gpnmb, Hc, Comt, Gabra2) and five traits from GeneNetwork's public pages.

## Status

A working first version, by Rob Williams and Claude (Fable 5.2). The scores the page shows for traits are quick estimates from strain means, with no correction for kinship. Map a trait in GeneNetwork before relying on it.
