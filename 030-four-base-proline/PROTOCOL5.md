# Trial 30e: relatives in seagrass samples

Written and committed before any of these runs was searched. Trial 30d found no run with the organism itself. This looks for relatives.

## Lead
The closest named genome to the known contigs is the mitochondrion of *Labyrinthula* (MT267870, 71% identical in cox1), a slime net that lives on seagrass. One of the claim's samples is a seagrass.

## Which runs
- `new/candidate_runs_5.json`: Illumina WGS runs that mention seagrass, Zostera, Thalassia, Posidonia, Halophila or Labyrinthula. Left out: every project named on the claim's page, and any whose number is within five of a named one, as it may be the same study.
- `new/screened_runs_5.txt`: the two largest runs of each project, up to 2 GB of contigs.
- **Chosen by organism, not by pattern.** A contig counts as "slime net" if its best protein match (DIAMOND, E below 1e-10) among 4,176 reviewed mitochondrial proteins of all kinds of life and 88 from six labyrinthulomycete genomes is one of the 88.

## Test
`trial3.py`, unchanged since trial 30c.
- **Organism runs**: the eight with most slime net contigs, at least three each, at most two from one project.
- **Control runs**: the three with none, and most contigs with any mitochondrial match, from three projects.

## Marks
- **Found in new data**: at least one organism run is "reproduced", and no control run is.
- **Found, weakly**: not that, but at least three contigs in all the organism runs together show TCT/TCC, at least twice as many as show any other pair, and none in the controls.
- **Not found**: neither. **No result**: no organism run.
- If a control run is "reproduced", nothing is claimed.

Also reported, without a mark: whether each of the six known labyrinthulomycete genomes shows any pair.
