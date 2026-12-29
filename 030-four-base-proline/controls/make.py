"""Real Phytophthora mitochondrial genes, as they are, and with most prolines made four bases long."""
import random, os
from Bio import SeqIO
from Bio.Seq import Seq
H = os.path.dirname(os.path.abspath(__file__)); rng = random.Random(30); g = SeqIO.read(f"{H}/phytophthora_mt.gb", "gb")
a = open(f"{H}/normal.fasta", "w"); b = open(f"{H}/planted.fasta", "w"); c = open(f"{H}/planted_other.fasta", "w"); d = open(f"{H}/random_extra.fasta", "w"); e = open(f"{H}/planted_tct.fasta", "w"); n = 0
for f in g.features:
    name = f.qualifiers.get("gene", ["?"])[0]
    if f.type != "CDS" or name.lower() not in ("cox1", "cox2", "cox3", "cob", "nad1", "nad4", "nad5", "atp6", "nad2", "nad7"): continue
    s = str(f.extract(g.seq)).upper(); pad = lambda: "".join(rng.choices("ACGT", k=60))
    four = lambda first: "".join(first() + rng.choice("AGT") if str(Seq(s[i:i+3]).translate()) == "P" and rng.random() < .85 else s[i:i+3] for i in range(0, len(s), 3))
    a.write(f">{name}\n{pad()}{s}{pad()}\n"); b.write(f">{name}\n{pad()}{four(lambda: rng.choice(['TCT', 'TCC']))}{pad()}\n"); c.write(f">{name}\n{pad()}{four(lambda: 'GGA')}{pad()}\n")
    # Added for trial 30b, with its own random numbers so the files above do not change
    r2 = random.Random(name); e.write(f">{name}\n" + "".join("TCT" + r2.choice("AGT") if str(Seq(s[i:i+3]).translate()) == "P" and r2.random() < .85 else s[i:i+3] for i in range(0, len(s), 3)) + "\n")
    # As many extra letters as a planted gene has, but at random places
    k = round(.85 * str(Seq(s).translate()).count("P")); t = s
    for i in sorted(rng.sample(range(30, len(s) - 30), k), reverse=True): t = t[:i] + rng.choice("ACGT") + t[i:]
    d.write(f">{name}\n{pad()}{t}{pad()}\n"); n += 1
print(n, "genes")
