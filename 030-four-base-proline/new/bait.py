"""25-letter words of the known contigs, leaving out any that touch a four-base codon of the claim.

So a run is chosen for having the organism, not for having the pattern.
"""
import json, sys, os
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H + "/..")
import trial
from Bio import SeqIO
from Bio.Seq import Seq
want = {"data/ERR13828567.long.fa": json.load(open(H + "/../practice_ERR13828567.json"))["showing"]["TCT/TCC"], "data/SRR35862876.long.fa": json.load(open(H + "/../result3_SRR35862876.json"))["showing"]["TCT/TCC"], "data/SRR12108688_276365.fasta": ["SRR12108688_276365"]}
words = set(); K = 25
for path, names in want.items():
    for r in SeqIO.parse(f"{H}/../{path}", "fasta"):
        if r.id not in names: continue
        for s in (str(r.seq), str(r.seq.reverse_complement())):
            # Every TCT or TCC followed by A, G or T, in any frame, on either strand
            bad = [False] * len(s)
            for i in range(len(s) - 3):
                if s[i:i+3] in trial.CLAIM and s[i+3] != "C": bad[i:i+4] = [True] * 4
            words |= {s[i:i+K] for i in range(len(s) - K + 1) if not any(bad[i:i+K])}
words |= {str(Seq(w).reverse_complement()) for w in words}
words = {w for w in words if len({w[i:i+3] for i in range(23)}) >= 12}
open(H + "/bait.txt", "w").write("\n".join(sorted(words)) + "\n"); print(len(words) // 2, "words")
