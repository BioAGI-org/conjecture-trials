"""Trial 30c. One contig at a time, as a run is a mix of organisms.

usage: trial3.py sequences.fasta [--screen diamond] [--json out.json]
"""
import argparse, collections, itertools, json, os
from concurrent.futures import ProcessPoolExecutor
import trial
from trial import AMINO, best, genes_in
from trial2 import MIN_SHIFTS, screen, HERE
from Bio import SeqIO

# The 32 pairs which differ by C or T, or by A or G, in the last place, as one tRNA often reads both
PAIRS = [(a + b + x, a + b + y) for a in "ACGT" for b in "ACGT" for x, y in ("TC", "AG")]
CLAIM = ("TCT", "TCC")
MIN_GAIN, RATIO, MIN_USED, MIN_CONTIGS = 94, 1.5, 5, 3

def run(path, diamond=None):
    keep = screen(path, diamond)[0] if diamond else None
    records = [r for r in SeqIO.parse(path, "fasta") if (keep is None or r.id in keep) and not set(str(r.seq).upper()) - set("ACGT")]
    refs = [r for r in SeqIO.parse(f"{HERE}/refs/references.fasta", "fasta") if not set(str(r.seq)) - set(AMINO)]
    with ProcessPoolExecutor(min(60, os.cpu_count())) as ex:
        genes = genes_in(records, refs, ex)
        many = lambda jobs: list(ex.map(best, jobs, chunksize=2))
        job = lambda g, triplets, residue="P": (g["dna"], g["protein"], tuple(triplets), residue)
        base = many([job(g, ()) for g in genes])
        shifted = [(g, b) for g, b in zip(genes, base) if b and b[1] >= MIN_SHIFTS]
        out = iter(many([job(g, p) for g, _ in shifted for p in PAIRS])); contigs = collections.defaultdict(lambda: [collections.Counter(), collections.Counter(), []])
        for g, b in shifted:
            got = {p: next(out) for p in PAIRS}
            if max(r[0] for r in got.values()) <= 0: continue  # a chance match, not a gene
            c = contigs[g["contig"]]; c[2].append((g, b))
            for p, r in got.items():
                c[0][p] += r[0] - b[0]; c[1][p] += len(r[2])
        rows, shows = [], collections.defaultdict(list)
        for name, (gain, used, gs) in contigs.items():
            top, second = sorted(PAIRS, key=lambda p: -gain[p])[:2]
            row = dict(contig=name, genes=[(g["ref"].split("|")[-1], b[1]) for g, b in gs], top="/".join(top), gain=gain[top], next="/".join(second), next_gain=gain[second], used=used[top])
            if gain[top] >= MIN_GAIN and gain[top] >= RATIO * gain[second] and used[top] >= MIN_USED:
                r = many([job(g, top, a) for g, _ in gs for a in AMINO]); by = collections.Counter()
                for k, x in enumerate(r): by[AMINO[k % 20]] += x[0]
                row["residue"] = max(AMINO, key=lambda a: by[a])
                if row["residue"] == "P": shows[top].append(name)
            rows.append(row)
        # Is each triplet of the claim used by itself, in the contigs that show the pair?
        gs = [g for n in shows[CLAIM] for g, _ in contigs[n][2]]; each = {}
        full = many([job(g, CLAIM) for g in gs])
        for t in CLAIM:
            without = many([job(g, [u for u in CLAIM if u != t]) for g in gs]); n = sum(w[:3] == t for x in full for w in x[2]); add = sum(x[0] - y[0] for x, y in zip(full, without))
            each[t] = dict(used=n, adds=add, verdict="not judged" if n < MIN_USED else "pass" if add >= MIN_GAIN else "fail")
    count = {"/".join(p): len(v) for p, v in shows.items() if v}; claim = len(shows[CLAIM]); other = max((len(v) for p, v in shows.items() if p != CLAIM), default=0)
    verdict = "no result" if not rows else "reproduced" if claim >= MIN_CONTIGS and claim >= 2 * other else "not reproduced"
    return dict(contigs_read=len(records), genes=len(genes), contigs_with_shifted_genes=len(rows), contigs_showing=count, each_triplet=each, verdict=verdict, showing={"/".join(p): v for p, v in shows.items() if v}, rows=rows)

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("fasta"); ap.add_argument("--screen"); ap.add_argument("--json"); a = ap.parse_args(); out = run(a.fasta, a.screen)
    for k, v in out.items():
        if k != "rows": print(k, v)
    if a.json: json.dump(out, open(a.json, "w"), indent=1)
