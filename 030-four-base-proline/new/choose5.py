"""The runs to test, by the rule in PROTOCOL5.md."""
import collections
m = {l.split()[0]: l.split(None, 2)[1] for l in open("new/screened_runs_5.txt")}
R = [l.split() for l in open("new/screen_5.txt") if " contigs " in l]; R = [(x[0], int(x[2]), int(x[4]), int(x[6])) for x in R]
pick, n = [], collections.Counter()
for r in sorted(R, key=lambda r: (-r[2], r[0])):
    if r[2] >= 3 and n[m[r[0]]] < 2 and len(pick) < 8: pick.append(r); n[m[r[0]]] += 1
ctrl, seen = [], set()
for r in sorted(R, key=lambda r: (-r[3], r[0])):
    if r[2] == 0 and m[r[0]] not in seen and len(ctrl) < 3: ctrl.append(r); seen.add(m[r[0]])
for k, v in (("organism", pick), ("control", ctrl)):
    for r in v: print(k, *r, m[r[0]])
