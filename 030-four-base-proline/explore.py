"""AFTER THE FACT. Looks at why TCC gave nothing. Not part of the verdict."""
import collections, itertools, json, random
import trial
from concurrent.futures import ProcessPoolExecutor
from Bio import SeqIO
from Bio.Align import PairwiseAligner
recs = list(SeqIO.parse("data/SRR12108688_276365.fasta", "fasta")); refs = [r for r in SeqIO.parse("refs/references.fasta", "fasta") if not set(str(r.seq)) - set(trial.AMINO)]
if __name__ == "__main__":
    with ProcessPoolExecutor(60) as ex:
        genes = trial.genes_in(recs, refs, ex); al = PairwiseAligner(scoring="blastp"); tot = collections.Counter(); at = collections.Counter(); trip = collections.Counter(); cons = collections.Counter()
        for g in genes:
            r = next(trial.code(trial.CLAIM).rank_readings(g["dna"], g["protein"], trial.JUMPS)).reading
            if r.jumps and len(r.jumps) > 2: print("skip", g["ref"], len(r.jumps), "jumps"); continue
            cods = r.codons[:-1]; prot = "".join(c.residue for c in cods); a = al.align(prot, g["protein"])[0]; m = {}
            for (s, e), (u, v) in zip(*a.aligned): m.update(zip(range(s, e), range(u, v)))
            for i, c in enumerate(cods):
                w = g["dna"][c.start:c.end]
                if len(w) == 4: tot[w] += 1; at[g["protein"][m[i]] if i in m else "-"] += 1
                else:
                    trip[w] += 1
                    if w[:2] == "CC": cons[g["protein"][m[i]] if i in m else "-"] += 1
        print("four-base codons used:", dict(tot)); print("reference residue at them:", dict(at)); print("CCN triplets:", {k: v for k, v in trip.items() if k[:2] == "CC"}, "aligned to", dict(cons)); print("triplets read in frame: TCT", trip["TCT"], "TCC", trip["TCC"], "TCA", trip["TCA"], "TCG", trip["TCG"])
        s = str(recs[0].seq); gc = sum(s.count(x) for x in "GC") / len(s); print(f"GC {gc:.0%}; TCT+[AGT] anywhere {sum(s.count('TCT'+b) for b in 'AGT')}, TCC+[AGT] {sum(s.count('TCC'+b) for b in 'AGT')}")
        jobs = [(g["dna"], g["protein"], (p,), "P") for p in ("", "TCT") for g in genes]; jobs = [(d, q, tuple(x for x in t if x), a) for d, q, t, a in jobs]
        out = list(ex.map(trial.best, jobs)); n = len(genes)
        for i, g in enumerate(genes): print(g["ref"], "strand", g["strand"], "normal", out[i][0], "TCT only", out[n + i][0])
