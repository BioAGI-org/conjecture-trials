# Trials 30b and 30c: results

| Trial | Data | Rule | Verdict |
|---|---|---|---|
| 30 | one contig, species 2 | TCT and TCC both top of 64 | not reproduced (TCC is not used in the genes that could be read) |
| 30b | ERR13828567, SRR35862876 | all contigs of a run pooled | not reproduced, in both (TGA, from other organisms, is on top) |
| **30c** | **SRR35862876** | one contig at a time | **reproduced for TCT; TCC not judged** |

**All of these must be told together.** The rule of 30c was the third, and was made after seeing why the first two failed. What keeps it fair is that it was frozen before any result for SRR35862876 was opened, and that nothing in its search favours TCT.

## 30c in numbers
- Of 300 contigs that match mitochondrial proteins, 51 have a gene that needs three or more frameshifts to be read normally.
- All 32 pairs of triplets were tried on each. **3 contigs show TCT/TCC. None shows any other pair.** Three was the number needed, so it passed with nothing to spare.
- The gains are 357, 330 and 310, against 146, 158 and 161 for the next pair. Proline is the best of 20 amino acids in each.
- TCT is used 18 times. TCC is used twice, too few to judge.

## What it means
Separate software, with separately chosen reference proteins and other assemblies, finds the pattern in the claim: in some mitochondrial genes, TCT plus one base stands where related proteins have proline, and reading it as one codon restores the frame.

## What it does not mean
- **It is not new evidence for the biology.** These are the runs the claim was made from.
- It does not show that the ribosome reads four bases. Other explanations that leave the same mark in the DNA, such as removal of a base from the RNA, are not tested here. Protein data would be the real test.
- The part of the claim about TCC is untested, as it is rare in these contigs.
- The three contigs were not checked to be from different genomes, so they may be one organism.

## Next
A run that is **not** named in the claim, with this same frozen rule. That would be new evidence.
