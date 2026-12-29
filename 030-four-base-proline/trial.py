"""Does reading TCT or TCC plus one more base as proline explain a sequence?

usage: trial.py sequence.fasta [--json out.json]
Run with the Python of a biop-ai checkout that has GeneticCode.rank_readings.
"""
import argparse, collections, itertools, json, os, warnings
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(v, "1")
warnings.simplefilter("ignore")
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Recoding import GeneticCode
from Bio.Seq import Seq

HERE = os.path.dirname(os.path.abspath(__file__))
AMINO = "ACDEFGHIKLMNPQRSTVWY"
EXTRA_BASES = "AGT"           # the claim: any but C
CLAIM = ("TCT", "TCC")
JUMPS = (1, -1)               # frameshifts are allowed everywhere, at -47 each
MIN_HSP, MIN_TOTAL = 35, 120  # BLASTP score of one matching piece, and of a gene

def code(prefixes=(), residue="P"):
    return GeneticCode(1, {p + b: residue for p in prefixes for b in EXTRA_BASES})

def local():
    a = PairwiseAligner(scoring="blastp"); a.mode = "local"; return a

def pieces(frame_protein, protein, aligner, p0=0, f0=0, depth=0):
    """Matching pieces of a protein in one frame, best first, then either side."""
    if len(frame_protein) < 8 or len(protein) < 8 or depth > 6: return []
    al = aligner.align(frame_protein, protein)
    if al.score < MIN_HSP: return []
    c = al[0].coordinates; a, b, s, t = (int(x) for x in (c[0, 0], c[0, -1], c[1, 0], c[1, -1]))
    return (pieces(frame_protein[:a], protein[:s], aligner, p0, f0, depth + 1)
            + [(p0 + s, p0 + t, f0 + a, f0 + b, float(al.score))]
            + pieces(frame_protein[b:], protein[t:], aligner, p0 + t, f0 + b, depth + 1))

def find_gene(job):
    """Best chain of pieces, in any frames of one strand, in order in both."""
    name, dna, ref_id, protein = job
    aligner = local(); best = None
    for strand in (1, -1):
        s = dna if strand == 1 else str(Seq(dna).reverse_complement()); hits = []
        for f in range(3):
            fp = str(Seq(s[f:len(s) - (len(s) - f) % 3]).translate())
            hits += [(p, q, f + 3 * a, f + 3 * b, sc) for p, q, a, b, sc in pieces(fp, protein, aligner)]
        hits.sort(key=lambda h: h[2]); chain = []
        for i, h in enumerate(hits):
            prev = [c for c, g in zip(chain, hits) if g[3] <= h[2] + 15 and g[1] <= h[0] + 8 and h[2] - g[3] < 1500 and g[0] < h[0]]
            up = max(prev, default=(0, []), key=lambda c: c[0]); chain.append((up[0] + h[4], up[1] + [i]))
        for total, idx in chain:
            if total >= MIN_TOTAL and (best is None or total > best[0]):
                a, b = hits[idx[0]], hits[idx[-1]]; best = (total, strand, a[2], b[3], a[0], b[1])
    if best is None: return None
    total, strand, a, b, p, q = best
    s = dna if strand == 1 else str(Seq(dna).reverse_complement())
    return dict(contig=name, ref=ref_id, strand=strand, start=a, end=b, dna=s[a:b] + "TAA", protein=protein[p:q], score=total)

def best(job):
    dna, protein, prefixes, residue = job
    r = next(code(prefixes, residue).rank_readings(dna, protein, JUMPS), None)
    if r is None: return None
    used = [dna[c.start:c.end] for c in r.reading.codons if c.end - c.start == 4]
    return r.score, len(r.reading.jumps), used

def shuffled(job):
    dna, protein, seed = job
    return code(CLAIM).shuffled_scores(dna, protein, count=5, seed=seed, jumps=JUMPS)

def genes_in(records, refs, ex):
    found = [g for g in ex.map(find_gene, [(r.id, str(r.seq).upper(), p.id, str(p.seq)) for r in records for p in refs]) if g]
    keep = []  # one reference, the best, for each place
    for g in sorted(found, key=lambda g: -g["score"]):
        if all((g["contig"], g["strand"]) != (k["contig"], k["strand"]) or min(g["end"], k["end"]) - max(g["start"], k["start"]) < 0.3 * (g["end"] - g["start"]) for k in keep): keep.append(g)
    return keep

def run(path):
    records = [r for r in SeqIO.parse(path, "fasta") if not set(str(r.seq).upper()) - set("ACGT")]
    refs = [r for r in SeqIO.parse(f"{HERE}/refs/references.fasta", "fasta") if not set(str(r.seq)) - set(AMINO)]
    with ProcessPoolExecutor(min(60, os.cpu_count())) as ex:
        genes = genes_in(records, refs, ex)
        base = list(ex.map(best, [(g["dna"], g["protein"], (), "P") for g in genes]))
        claim = list(ex.map(best, [(g["dna"], g["protein"], CLAIM, "P") for g in genes]))
        # A place that scores below zero either way is a chance match, not a gene
        ok = [i for i in range(len(genes)) if base[i] and claim[i] and max(base[i][0], claim[i][0]) > 0]
        triplets = ["".join(t) for t in itertools.product("ACGT", repeat=3)]
        jobs = [(i, t, "P") for i in ok for t in triplets] + [(i, t, a) for i in ok for t in CLAIM for a in AMINO if a != "P"]
        gain = collections.Counter()
        for (i, t, a), b in zip(jobs, ex.map(best, [(genes[i]["dna"], genes[i]["protein"], (t,), a) for i, t, a in jobs], chunksize=4)): gain[t, a] += b[0] - base[i][0]
        chance = {i: [] for i in ok}; sj = [(i, k) for i in ok for k in range(20)]
        for (i, k), v in zip(sj, ex.map(shuffled, [(genes[i]["dna"], genes[i]["protein"], k) for i, k in sj])): chance[i] += v
    rows = [dict(contig=genes[i]["contig"], ref=genes[i]["ref"], codons=(len(genes[i]["dna"]) - 3) // 3, normal=base[i][0], normal_jumps=base[i][1], claim=claim[i][0], claim_jumps=claim[i][1], four_base=len(claim[i][2]), shuffled_max=max(chance[i])) for i in ok]
    testable = [r for r in rows if r["four_base"] >= 5]
    order = sorted(triplets, key=lambda t: -gain[t, "P"]); residues = {t: sorted(AMINO, key=lambda a: -gain[t, a])[:3] for t in CLAIM}
    marks = dict(
        M1_better_than_a_frameshift=bool(testable) and all(r["claim"] - r["normal"] >= 47 for r in testable),
        M2_top_two_of_64=set(order[:2]) == set(CLAIM) and gain[order[1], "P"] > 0,
        M3_proline_best_of_20=all(residues[t][0] == "P" and gain[t, "P"] > 0 for t in CLAIM),
        M4_beats_100_shuffles=bool(testable) and all(r["claim"] > r["shuffled_max"] for r in testable))
    return dict(genes=rows, testable=len(testable), top_triplets=[(t, gain[t, "P"]) for t in order[:8]], best_residues={t: [(a, gain[t, a]) for a in residues[t]] for t in CLAIM}, marks=marks, passed=all(marks.values()))

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("fasta"); ap.add_argument("--json"); a = ap.parse_args()
    out = run(a.fasta)
    for r in out["genes"]: print("  ", *(f"{k}={v}" for k, v in r.items()))
    for k in ("testable", "top_triplets", "best_residues", "marks", "passed"): print(k, out[k])
    if a.json: json.dump(out, open(a.json, "w"), indent=1)
