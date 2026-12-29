"""Trial 30b. As trial.py, with marks that ask first whether a triplet occurs.

usage: trial2.py sequences.fasta [--screen diamond] [--json out.json]
"""
import argparse, collections, itertools, json, os, subprocess, tempfile
from concurrent.futures import ProcessPoolExecutor
import trial
from trial import AMINO, CLAIM, HERE, best, genes_in, shuffled
from Bio import SeqIO

MIN_SHIFTS, MIN_USED, MAX_CONTIGS = 3, 5, 300

def screen(path, diamond):
    """Contigs with a hit to a reference protein, the highest total scores first."""
    with tempfile.TemporaryDirectory() as t:
        subprocess.run([diamond, "makedb", "--in", f"{HERE}/refs/references.fasta", "-d", t + "/r", "--quiet"], check=True)
        out = subprocess.run([diamond, "blastx", "-q", path, "-d", t + "/r", "-e", "1e-5", "--sensitive", "--masking", "0", "-k", "0", "--quiet", "--max-hsps", "0", "-f", "6", "qseqid", "sseqid", "bitscore"], check=True, capture_output=True, text=True).stdout
    total = collections.defaultdict(collections.Counter)
    for l in out.splitlines(): q, s, b = l.split("\t"); total[q][s] += float(b)
    rank = sorted(total, key=lambda q: -max(total[q].values())); return set(rank[:MAX_CONTIGS]), len(rank)

def run(path, diamond=None):
    keep, hits = screen(path, diamond) if diamond else (None, None)
    records = [r for r in SeqIO.parse(path, "fasta") if (keep is None or r.id in keep) and not set(str(r.seq).upper()) - set("ACGT")]
    refs = [r for r in SeqIO.parse(f"{HERE}/refs/references.fasta", "fasta") if not set(str(r.seq)) - set(AMINO)]
    with ProcessPoolExecutor(min(80, os.cpu_count())) as ex:
        genes = genes_in(records, refs, ex)
        base = list(ex.map(best, [(g["dna"], g["protein"], (), "P") for g in genes])); claim = list(ex.map(best, [(g["dna"], g["protein"], CLAIM, "P") for g in genes]))
        # Chosen without looking at any codon: real genes that will not stay in frame
        ok = [i for i in range(len(genes)) if base[i] and claim[i] and max(base[i][0], claim[i][0]) > 0 and base[i][1] >= MIN_SHIFTS]
        triplets = ["".join(t) for t in itertools.product("ACGT", repeat=3)]; gain = collections.Counter()
        jobs = [(i, t, "P") for i in ok for t in triplets] + [(i, t, a) for i in ok for t in CLAIM for a in AMINO if a != "P"]
        for (i, t, a), b in zip(jobs, ex.map(best, [(genes[i]["dna"], genes[i]["protein"], (t,), a) for i, t, a in jobs], chunksize=4)): gain[t, a] += b[0] - base[i][0]
        chance = {i: [] for i in ok}; sj = [(i, k) for i in ok for k in range(20)]
        for (i, k), v in zip(sj, ex.map(shuffled, [(genes[i]["dna"], genes[i]["protein"], k) for i, k in sj])): chance[i] += v
    used = collections.Counter(w[:3] for i in ok for w in claim[i][2])
    others = max((gain[t, "P"] for t in triplets if t not in CLAIM), default=0)
    verdict = {}
    for t in CLAIM:
        ranked = sorted(AMINO, key=lambda a: -gain[t, a])
        verdict[t] = "not judged" if used[t] < MIN_USED else "pass" if gain[t, "P"] > others and ranked[0] == "P" else "fail"
    m1 = bool(ok) and sum(claim[i][0] - base[i][0] >= 47 for i in ok) / len(ok); m4 = bool(ok) and sum(claim[i][0] > max(chance[i]) for i in ok) / len(ok)
    good = m1 >= 0.9 and m4 >= 0.9
    final = "no result" if not ok or set(verdict.values()) == {"not judged"} else "not reproduced" if not good or "fail" in verdict.values() else "reproduced" if set(verdict.values()) == {"pass"} else "reproduced for " + next(t for t in CLAIM if verdict[t] == "pass") + " only"
    top = sorted(triplets, key=lambda t: -gain[t, "P"])[:8]
    return dict(contigs_with_hits=hits, contigs_read=len(records), genes=len(genes), shifted_genes=len(ok), used=dict(used), top_triplets=[(t, gain[t, "P"]) for t in top], best_residues={t: [(a, gain[t, a]) for a in sorted(AMINO, key=lambda a: -gain[t, a])[:3]] for t in CLAIM}, M1_share=m1, M4_share=m4, triplet=verdict, verdict=final,
                rows=[dict(contig=genes[i]["contig"], ref=genes[i]["ref"], start=genes[i]["start"], end=genes[i]["end"], strand=genes[i]["strand"], normal=base[i][0], normal_jumps=base[i][1], claim=claim[i][0], claim_jumps=claim[i][1], four_base=collections.Counter(claim[i][2]), shuffled_max=max(chance[i])) for i in ok])

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("fasta"); ap.add_argument("--screen"); ap.add_argument("--json"); a = ap.parse_args()
    out = run(a.fasta, a.screen)
    for k, v in out.items():
        if k != "rows": print(k, v)
    if a.json: json.dump(out, open(a.json, "w"), indent=1)
