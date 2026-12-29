"""Require all 23 Lean records to encode the exact JSON sites and slope data."""
import ast
import json
from pathlib import Path
import re

here = Path(__file__).resolve().parent
source = (here / "Exchanges.lean").read_text(encoding="utf-8")
original = json.loads((here.parent / "check" / "free-edits.json").read_text())
records = re.findall(
    r"def (row[0-9]{2}) : Row := ⟨([0-9]+), ([0-9]+), ([0-9]+), "
    r"([0-9]+), ([0-9]+), ([0-9]+), \[(.*?)\]⟩",
    source, re.DOTALL)
names = [f"row{i:02d}" for i in range(1, 24)]
if [item[0] for item in records] != names:
    raise ValueError("missing, extra or reordered row definition")
table = re.search(r"def certificate := \[(.*?)\]", source, re.DOTALL)
if table is None or [x.strip() for x in table[1].split(",")] != names:
    raise ValueError("unexpected certificate list")
parsed = []
for name, a, t, width, j, max_u, max_w, data in records:
    # max_u and max_w are extra search bounds certified by Lean's fits.
    pairs = ast.literal_eval("[" + data + "]")
    parsed.append([int(a), int(t), int(width), int(j), [list(p) for p in pairs]])
if parsed != original:
    raise ValueError("the Lean data differ from free-edits.json")
print(f"Exact agreement on {len(parsed)} ordered rows and "
      f"{sum(len(r[4]) for r in parsed)} coordinate pairs.")

