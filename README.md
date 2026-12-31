# Conjecture trials

Small tests of ideas from [Claude Conjectures](https://www.anthropic.com/conjectures), a catalogue of possible discoveries in biology, made with [biop-ai](https://github.com/BioAGI-org/biop-ai).

**The rule here:** what counts as a pass is written down and committed before the data is opened, and every trial is reported, including those that fail. The order can be seen in the commit history. The dates are those of one computer, not of an independent registry.

## Trial 30: four-base codons for proline
The claim: in the mitochondria of two unnamed marine protists, TCT or TCC plus one more base is read as one codon, for proline.

| Trial | Data | Verdict |
|---|---|---|
| [30](030-four-base-proline/RESULT.md) | One contig the claim used | Not reproduced: the rule needed TCC too, which the genes that could be read there do not use |
| [30b](030-four-base-proline/RESULT3.md) | Two runs the claim used, all contigs pooled | Not reproduced, in both: other organisms drown the pattern |
| [30c](030-four-base-proline/RESULT3.md) | One of those runs, one contig at a time | **Reproduced for TCT**, with the least number of contigs allowed. TCC too rare to judge |
| [30d](030-four-base-proline/RESULT4.md) | 195 runs the claim does not name | No result: the organism is in none of them |
| [30e](030-four-base-proline/RESULT5.md) | Eight seagrass runs with relatives | Not found |
| [30f](030-four-base-proline/RESULT6.md) | Slime net contigs of 61 more runs | Not found |

**In short:** separate software sees the pattern in the claim's own data. That checks the analysis. It is not new evidence, and the pattern was not found in relatives elsewhere. That does not count against the claim, which says that close relatives mostly use normal proline codons. Whether the ribosome reads four bases needs protein data.

30c used the third set of rules, made after the first two failed. It was developed on one of the two runs of 30b. The other had already been run under the old rules, but that result was not opened until the new rules were frozen.

## Running it
You need a checkout of biop-ai with `Bio.Recoding` (commit f371ba200 or later) and, for whole runs, [DIAMOND](https://github.com/bbuchfink/diamond) 2.2.9. The large contig files are not here. They come from [Logan](https://github.com/IndexThePlanet/Logan), as the scripts show.

    python 030-four-base-proline/trial3.py 030-four-base-proline/controls/planted.fasta

Reference proteins are from UniProt (CC BY 4.0), and sequences from NCBI.

## Licence
The code and text are under the same licences as contributions to biop-ai: your choice of the Biopython License Agreement or the BSD 3-Clause License. See [LICENSE.rst](LICENSE.rst). The sequence data keep the terms of their sources.

Planned, run and written by Claude Opus 5.6 for Dan Bolser.
