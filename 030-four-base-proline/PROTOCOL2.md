# Trial 30b: the same claim, in the first species

Written and committed before any sequence of the first species was looked at. Only the number of contigs was seen. Trial 30 failed on marks which asked about TCC in a sequence where it does not occur. These marks ask first whether it does.

## Data
Two public runs named in the claim for the first species, as assembled by Logan (not the authors' own assemblies): **ERR13828567** and **SRR35862876**. All contigs of 600 bases or more. Each run is judged by itself. They may hold many other organisms. As before, this checks the analysis, not the biology, as the claim was made from the same runs. The two species share most sites, so this is not independent of trial 30 either.

## Method
`trial2.py`. DIAMOND 2.2.9 picks contigs that match a reference protein (E below 1e-5; the best 300). Genes are found and scored as in trial 30, with the same references and costs. **Only genes that need three or more frameshifts to be read normally are used.** This does not look at any codon.

## Marks
- A triplet, TCT or TCC, is **judged** if the best readings use five or more four-base codons that start with it.
- It **passes** if its gain is larger than that of each of the 62 other triplets, and proline is the best of 20 amino acids.
- At least 90% of the genes must score 47 or more better under the claim than normally (M1), and at least 90% better than 100 shuffled proteins (M4).

**Reproduced**: both triplets pass, and M1 and M4. **Reproduced for one only**: the other is not judged. **No result**: no such gene, or neither triplet is judged. Otherwise **not reproduced**.

## Controls, run before freezing
| Control | Should give | Gave |
|---|---|---|
| Ten normal genes | no result | no result, no shifted gene |
| TC[TC] + base planted | reproduced | reproduced |
| TCT + base only | TCT only | TCT only |
| GGA + base | not reproduced | not reproduced |
| Extra letters at random places | not reproduced | not reproduced |
| Ten normal genes and one planted cob | reproduced | reproduced |
