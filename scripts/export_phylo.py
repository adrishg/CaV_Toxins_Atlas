"""Write data/phylo.json: a rooted tree of the ten human CaV alpha1 subunits with branch lengths.

Usage: python3 scripts/export_phylo.py <CaV_Toxins repo>
Inputs (in that repo): data/references/channel_alignment/human_cav_alpha1_full_sequences.fasta and
config/channel_core_alignment.json (the S1-S6 and pore windows, given for CaV1.2).
Method: every channel is aligned to CaV1.2 and the residues that fall in the CaV1.2 windows are joined, so all
ten channels are compared on the same transmembrane core. Every pair of cores is aligned again (BLOSUM62),
the distance is the Kimura protein distance of the aligned positions, the tree is built by neighbor joining
and rooted on the CaV3 clade (T-type channels are the outgroup of CaV1 and CaV2).
The tree is nested {name, len, kids}; len is the length of the branch that ends at the node.
"""
import json, math, sys
from itertools import combinations
from pathlib import Path
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

repo = Path(sys.argv[1])
seqs = {r.id: str(r.seq) for r in SeqIO.parse(repo / "data/references/channel_alignment/human_cav_alpha1_full_sequences.fasta", "fasta")}
windows = [s["range"] for s in json.load(open(repo / "config/channel_core_alignment.json"))["channels"]["Cav1.2"]["segments"] if s["kind"] in ("tm", "pore")]
order = list(seqs)

aligner = Align.PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score, aligner.extend_gap_score, aligner.end_gap_score = -10, -0.5, 0

def core(ch):
    """Residues of `ch` aligned to the CaV1.2 windows."""
    ref = seqs["Cav1.2"]
    if ch == "Cav1.2":
        return "".join(ref[a - 1:b] for a, b in windows)
    aln = aligner.align(ref, seqs[ch])[0]
    pos = {}
    for (r0, r1), (q0, q1) in zip(*aln.aligned):
        for k in range(r1 - r0):
            pos[r0 + k + 1] = q0 + k
    return "".join(seqs[ch][pos[i]] for a, b in windows for i in range(a, b + 1) if i in pos)

def kimura(a, b):
    best = aligner.align(a, b)[0]
    n = same = 0
    for (s1, e1), (s2, e2) in zip(*best.aligned):
        for i, j in zip(range(s1, e1), range(s2, e2)):
            n += 1
            same += a[i] == b[j]
    p = 1 - same / n
    return -math.log(1 - p - 0.2 * p * p), same / n

cores = {c: core(c) for c in order}
dist, ident = {}, {}
for a, b in combinations(order, 2):
    d, i = kimura(cores[a], cores[b])
    dist[(a, b)] = dist[(b, a)] = d
    ident[f"{a}|{b}"] = round(i, 3)
m = [[0 if a == b else dist[(a, b)] for b in order[: i + 1]] for i, a in enumerate(order)]
tree = DistanceTreeConstructor().nj(DistanceMatrix(order, m))
tree.root_with_outgroup([t for t in tree.get_terminals() if t.name.startswith("Cav3")])

def tips(n):
    return [n["name"]] if not n["kids"] else [t for k in n["kids"] for t in tips(k)]

def node(c):
    kids = [] if c.is_terminal() else [node(k) for k in c.clades]
    return {"name": c.name if c.is_terminal() else None, "len": round(max(c.branch_length or 0, 0), 4), "kids": kids}

# Rooting on a group leaves a three-way split at the root: a CaV1/CaV2 clade and the CaV3 channels. Put the root on the
# branch between them at the point where the mean root-to-tip distance of both sides is equal.
kids = [node(c) for c in tree.root.clades]
cav3 = [k for k in kids if all(t.startswith("Cav3") for t in tips(k))]
other = [k for k in kids if k not in cav3]
assert len(other) == 1
A = other[0]
def mean_depth(n):
    if not n["kids"]:
        return 0
    return sum(k["len"] + mean_depth(k) for k in n["kids"]) / len(n["kids"])
stem = A["len"]
dA, dB = mean_depth(A), mean_depth({"kids": cav3})
a = min(max((stem + dB - dA) / 2, 0.02), stem - 0.02)
A["len"] = round(a, 4)
out = {"method": "Neighbor joining, Kimura protein distance on the joined S1-S6 and pore windows, rooted between CaV3 and CaV1/CaV2",
       "identity": ident,
       "tree": {"name": None, "len": 0, "kids": [A, {"name": None, "len": round(stem - a, 4), "kids": cav3}]}}
json.dump(out, open(Path(__file__).resolve().parent.parent / "data/phylo.json", "w"), separators=(",", ":"))
print("core lengths", {c: len(v) for c, v in cores.items()})
print(json.dumps(out["tree"])[:1500])
