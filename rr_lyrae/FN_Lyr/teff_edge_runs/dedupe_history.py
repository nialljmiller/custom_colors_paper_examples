"""Remove rows duplicated by MESA photo restarts: keep the LAST occurrence of each model_number (the resumed run), preserving file order and header."""
import sys
src, dst = sys.argv[1], sys.argv[2]
lines = open(src).read().splitlines()
hdr, cols, data = lines[:5], lines[5], lines[6:]
names = cols.split(); im = names.index("model_number")
last = {}
for i, l in enumerate(data):
    f = l.split()
    if len(f) == len(names): last[int(f[im])] = i
keep = sorted(last.values())
rows = [data[i] for i in keep]
mods = [int(r.split()[im]) for r in rows]
assert all(b > a for a, b in zip(mods, mods[1:])), "model numbers not monotonic after dedupe"
open(dst, "w").write("\n".join(hdr + [cols] + rows) + "\n")
print(f"{src}: {len(data)} rows -> {len(rows)} unique models ({mods[0]}..{mods[-1]})")
