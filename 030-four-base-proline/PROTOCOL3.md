# Trial 30c: one contig at a time

Written and committed before any result for SRR35862876 was looked at. (Trial 30b also ran on it, by itself in the background. That result has not been opened, and will be reported too.)

Trial 30b pooled all contigs of a run that turned out to be a mix of organisms, so one with another unusual code (TGA) drowned the rest. This looks at each contig by itself. **ERR13828567 was used to develop this and does not count.** The test is **SRR35862876**, once.

## Method
`trial3.py`. As 30b, but for each contig with a gene that needs three or more frameshifts to be read normally, all 32 pairs of triplets that differ by C/T or A/G in the last place are tried as the start of four-base proline codons, TCT/TCC being one. Nothing in the search favours it.

A contig **shows** a pair if the pair has the largest gain, at least 94 (two frameshifts) and 1.5 times that of the next pair, uses five or more four-base codons, and proline is the best of the 20 amino acids for it.

## Marks
**Reproduced** if three or more contigs show TCT/TCC, and at least twice as many as show any other pair. Otherwise **not reproduced**, or **no result** if no contig has such a gene.

Each triplet is then judged by itself in those contigs: it must be used five or more times, or it is **not judged**, and leaving it out must cost 94 or more.

## Controls and practice, before freezing
| Input | Should | Did |
|---|---|---|
| Ten normal genes | no result | no result |
| TC[TC] + base planted in ten genes | reproduced, both triplets | reproduced, both, 8 contigs |
| TCT + base only | reproduced, TCC not judged | so, 6 contigs |
| GGA + base | not reproduced | not reproduced; 8 contigs show GGA/GGG |
| Extra letters at random places | not reproduced | not reproduced, no contig shows any pair |
| ERR13828567 (practice, already seen) | | reproduced: 3 contigs show TCT/TCC and none shows any other pair. TCC used twice, so not judged |
