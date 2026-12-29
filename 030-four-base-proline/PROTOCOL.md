# Trial 30: are most prolines four bases long in two marine protists' mitochondria?

Written and committed before the real sequence was downloaded or seen.

## The claim
Claude Conjectures, entry 30 (https://conjectures.claude.com): in the mitochondria of two unnamed marine protists, TCT or TCC plus one more base (A, G or T) is read as one codon, for proline.

## What this trial can and cannot say
It asks whether separate software and separately chosen reference proteins see the same pattern in the same public sequence. It is a check of the analysis, not new evidence: the claim was made from this sequence. It cannot show that the ribosome reads four bases. That needs protein data.

## Data
- One contig, SRR12108688_276365, from the Logan assembly of a public sequencing run (species 2 of the claim). The other contigs named in the claim were assembled by its authors, and I have not looked for them.
- References: all UniProt reviewed mitochondrial proteins of Reclinomonas americana, Acanthamoeba castellanii and Dictyostelium discoideum. Chosen because they are distant from marine protists of this kind and well annotated, before seeing any result.

## Method
`trial.py`, using `GeneticCode.rank_readings` of biop-ai (commit 0084021a2). It finds the genes, then scores the best reading of each against its reference. Frameshifts are allowed everywhere in every reading, at the measured cost of -47. Standard codon table, as in the claim. No setting may be changed after the sequence is seen.

## Pass marks
A gene is testable if its best reading under the claim uses five or more four-base codons.
- **M1** In every testable gene, the claim scores at least 47 better than normal reading (one frameshift).
- **M2** Of all 64 triplets, each tried as the start of a four-base proline codon, TCT and TCC give the two largest gains.
- **M3** Of all 20 amino acids, proline gives the largest gain, for TCT and for TCC.
- **M4** In every testable gene, the claim scores better than 100 shuffled copies of the reference protein.

All four: **the pattern is reproduced**. No testable gene: **no result**. Otherwise: **not reproduced**, and the marks that failed are reported.

## Controls, run before freezing
| Control (Phytophthora mitochondrial genes) | Should | Did |
|---|---|---|
| Ten normal genes | fail | fail, 0 testable |
| The same, with 85% of prolines made TC[TC] + A, G or T | pass | pass, 9 testable |
| The same, cox1 alone, and cob alone | pass | pass |
| The same, with GGA + base for proline | fail | fail, and GGA is the top triplet |
| The same, with as many extra letters at random places | fail | fail on M2 and M3 (passes M1 and M4) |
