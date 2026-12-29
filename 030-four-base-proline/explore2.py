"""AFTER THE FACT, on ERR13828567 only. One contig at a time, as the run is a mix of organisms."""
import collections, itertools, json, sys, os
from concurrent.futures import ProcessPoolExecutor
import trial
from Bio import SeqIO
out = json.load(open("result_ERR13828567.json")); rows = out["rows"]
want = {r["contig"] for r in rows}; recs = {r.id: r for r in SeqIO.parse("data/ERR13828567.long.fa", "fasta") if r.id in want}
refs = {r.id: str(r.seq) for r in SeqIO.parse("refs/references.fasta", "fasta")}
T = ["".join(t) for t in itertools.product("ACGT", repeat=3)]
if __name__ == "__main__":
    with ProcessPoolExecutor(30) as ex:
        genes = [g for g in ex.map(trial.find_gene, [(r["contig"], str(recs[r["contig"]].seq).upper(), r["ref"], refs[r["ref"]]) for r in rows])]
        jobs = [(g["dna"], g["protein"], (t,), "P") for g in genes for t in T]; res = list(ex.map(trial.best, jobs, chunksize=4)); by = collections.defaultdict(collections.Counter); info = collections.defaultdict(list)
        for i, (g, r) in enumerate(zip(genes, rows)):
            for k, t in enumerate(T): by[g["contig"]][t] += res[i * 64 + k][0] - r["normal"]
            info[g["contig"]].append((g["ref"].split("|")[-1], r["normal"], r["normal_jumps"], r["claim"], r["claim_jumps"], sum(r["four_base"].values())))
    for c in sorted(by, key=lambda c: -max(by[c]["TCT"], by[c]["TCC"])):
        print(c, "len", len(recs[c]), [(t, int(v)) for t, v in by[c].most_common(4)], info[c][:3])
