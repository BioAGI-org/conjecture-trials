# Trial 30: result

**Verdict by the frozen rules: not reproduced.** M1 and M4 pass, M2 and M3 fail.

| Mark | Result |
|---|---|
| M1 beats normal reading by 47 or more | pass, in both testable genes (+523 and +472) |
| M2 TCT and TCC are the top two of 64 triplets | **fail**: TCT is first (1216, next is 538), TCC is not in the top eight (it gained 0 or 1) |
| M3 proline is the best of 20 amino acids for both | **fail**: yes for TCT, no for TCC |
| M4 beats 100 shuffled proteins | pass, in both |

## After the fact (does not change the verdict)
From `explore.py`, in the six genes that read with two frameshifts or fewer:
- All 15 four-base codons used start with TCT. 13 line up with proline in the reference.
- TCC is not read at all in these genes, as three bases or four. (The letters TCC are in the contig many times, but not as a codon in these genes.) This contig is 32% GC.
- So the TCT half of the claim looks strong here, and the TCC half was not tested.

The fault is in the marks: they asked about TCC without first asking whether it occurs. The next trial should judge a triplet only if it occurs often enough, and must use sequence not yet looked at.

## Remember
This sequence is one the claim was made from. Agreement here checks the analysis, not the biology.
