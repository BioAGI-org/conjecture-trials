"""Slime net contigs of some runs, as one file. usage: lab_only.py dir out.fasta run..."""
import sys
D, out = sys.argv[1:3]; n = 0
with open(out, "w") as o:
    for r in sys.argv[3:]:
        lab = {l.split("\t")[0] for l in open(f"{D}/{r}.hits") if l.split("\t")[1].startswith("LAB_")}; name = None
        for l in open(f"{D}/{r}.long.fa"):
            if l[0] == ">": name = l[1:].split()[0]
            elif name in lab: o.write(f">{name}\n{l}"); n += 1
print(n, "contigs")
