# Trial 30d: data the claim does not name

Written and committed before any of these runs was searched.

## Why
Trials 30 to 30c used sequence the claim was made from. This looks for the pattern in runs from projects that the claim's page does not name anywhere. Finding it there is new evidence that the pattern is in the organisms, and not in the claim's data or assemblies. It is still not evidence that the ribosome reads four bases.

## Which runs
- `new/candidate_runs.json`: Illumina WGS runs in the SRA labelled aquaculture, seagrass or mangrove metagenome, Halophila or Labyrinthulomycetes, at most 300 per label. All projects named on the claim's page were left out, and those of its named runs. PRJEB81272 was also left out, as it is next to one of those and from the same centre.
- `new/screened_runs.txt`: the three largest runs of each project. Those not in Logan, or with more than 1 GB of contigs, are skipped.
- **Chosen by organism, not by pattern.** `new/bait.txt` holds 25-letter words of the seven known contigs, leaving out every word that touches TCT or TCC plus A, G or T on either strand. A run with 100 or more different words is taken to have the organism or a near relative.

## Test
The frozen `trial3.py` of trial 30c, with nothing changed, on all contigs of 600 bases or more:
- **Organism runs**: the five with most words, at most two from one project.
- **Control runs**: the three with no word at all that come first in the list and have contigs of 100 MB or more, from three projects. Each must not give "reproduced".

## Marks
- **Found in new data**: at least one organism run is "reproduced", and no control run is. The number out of five is reported whatever it is.
- **Not found**: there are organism runs, but none is "reproduced".
- **No result**: no run has 100 words.
- If a control run is "reproduced", the method is unsafe and nothing is claimed.

For each contig that shows the pair, its best match among the seven known contigs is reported, to say if it is the same species or a relative.
