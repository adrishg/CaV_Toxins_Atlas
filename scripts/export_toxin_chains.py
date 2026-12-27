"""Pack the toxin chain of every pose into one small file, so the atlas globe can draw toxins in place.

Reads data/atlas_index.json and the structure files it lists, and writes data/toxin_chains.json. Rerun it whenever
poses are added, removed or re-modeled:

    python3 scripts/export_toxin_chains.py

Only the backbone (N, CA, C, O) of chain A is kept: that is all the ribbon needs, and it keeps the file small.
Each pose is {"r": residue names, "i": residue numbers, "c": 12 numbers per residue (x, y, z of N, CA, C, O)}.
"""
import gzip
import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
atlas = json.loads((ROOT / "data" / "atlas_index.json").read_text())
entries = [(p["pose_id"], p["pdb_file"]) for p in atlas["poses"]]
entries += [(e["pose_id"], e["pdb_file"]) for e in atlas.get("experimental_benchmarks", [])]

out = {}
for pose_id, rel in entries:
    residues = {}
    order = []
    with gzip.open(ROOT / rel, "rt") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")) or line[21] != "A":
                continue
            name = line[12:16].strip()
            if name not in ("N", "CA", "C", "O"):
                continue
            key = (line[22:27], line[17:20].strip())  # residue number with insertion code, residue name
            if key not in residues:
                residues[key] = {}
                order.append(key)
            residues[key][name] = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
    kept = [k for k in order if all(a in residues[k] for a in ("N", "CA", "C", "O"))]
    out[pose_id] = {
        "r": [k[1] for k in kept],
        "i": [int(k[0][:-1]) for k in kept],
        "c": [round(v, 2) for k in kept for a in ("N", "CA", "C", "O") for v in residues[k][a]],
    }

path = ROOT / "data" / "toxin_chains.json"
path.write_text(json.dumps(out, separators=(",", ":")))
print(f"{len(out)} toxin chains, {sum(len(v['r']) for v in out.values())} residues, "
      f"{path.stat().st_size / 1e6:.2f} MB raw, {len(gzip.compress(path.read_bytes())) / 1e6:.2f} MB gzipped")
