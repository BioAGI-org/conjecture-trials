"""AFTER THE FACT. How many slime net contigs were among the 300 that trial3 read from each run?"""
import sys; sys.path.insert(0, ".")
from concurrent.futures import ThreadPoolExecutor
import trial2
D, dia = sys.argv[1:3]
runs = [l.split()[1] for l in open("new/chosen_5.txt") if l.startswith("organism")]
def one(r):
    lab = {l.split("\t")[0] for l in open(f"{D}/{r}.hits") if l.split("\t")[1].startswith("LAB_")}; keep, n = trial2.screen(f"{D}/{r}.long.fa", dia)
    return r, len(lab), n, len(lab & keep)
with ThreadPoolExecutor(8) as ex:
    for r, a, n, b in ex.map(one, runs): print(r, "slime net contigs", a, "| contigs with a hit", n, "| slime net among the 300 read", b, flush=True)
for r in ("ERR13828567", "SRR35862876"):
    lab = {l.split("\t")[0] for l in open(f"{D}/{r}.known") if l.split("\t")[1].startswith("LAB_")}; keep, n = trial2.screen(f"data/{r}.long.fa", dia); print("known", r, len(lab), n, len(lab & keep))
