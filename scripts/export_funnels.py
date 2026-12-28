#!/usr/bin/env python3
"""Write one small file per docked pose with the data of its FlexPepDock funnel plot.

For each pose it keeps three numbers per decoy (interface RMSD, interface score I_sc, total score) and nothing else:
no models, no silent files, none of the other score columns. Those stay in the full database.
The ASBS ranking (Mateos & Yarov-Yarovoy 2023) is applied here as in the analysis repository: the 10% of decoys with the
best total score, ranked by I_sc; the ten best of them are marked "top", the best one "star".

    python3 scripts/export_funnels.py [--scores DIR] [--decoys N]

Output: data/funnels/<pose_id>.json, e.g.
    {"v":1,"n":1000,"q":[100,10,10],"rms":[...],"isc":[...],"tot":[...],"top":[...10 indices...],"star":999}
Values are integers: rms = Angstrom x 100, isc and tot = REU x 10. Decoys are sorted from the worst to the best total score,
so the best ones are drawn last. "top" and "star" are indices into those arrays.
--decoys keeps only the N best-scoring decoys of each pose (default: all of them).
"""
import argparse
import glob
import json
import os
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DEFAULT_SCORES = "/Users/ahernandezgonzalez/LabNotebook/26-11/Cav_Tox/FlexPepDock/data/wave1_all/scores"
Q = (100, 10, 10)


def read_pose(folder):
    """All decoys of one pose as (rmsBB_if, I_sc, total_score). Scorefiles sit in chunk_*/ or directly in the folder."""
    files = sorted(glob.glob(os.path.join(folder, "chunk_*", "score_*.sc"))) or sorted(glob.glob(os.path.join(folder, "*.sc")))
    rows = []
    for f in files:
        cols = None
        with open(f) as fh:
            for line in fh:
                if not line.startswith("SCORE:"):
                    continue
                p = line.split()
                if p[1] == "total_score":
                    cols = p[1:]
                    continue
                if not cols or len(p) - 1 != len(cols):
                    continue
                rec = dict(zip(cols, p[1:]))
                try:
                    rows.append((float(rec["rmsBB_if"]), float(rec["I_sc"]), float(rec["total_score"])))
                except (KeyError, ValueError):
                    pass
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", default=DEFAULT_SCORES)
    ap.add_argument("--decoys", type=int, default=0, help="keep only the N best-scoring decoys of each pose (0 = all)")
    args = ap.parse_args()

    atlas = json.load(open(os.path.join(ROOT, "data", "atlas_index.json"), encoding="utf-8"))
    poses = {p["pose_id"]: p for p in atlas["poses"] if p.get("med10_I_sc") is not None}
    out_dir = os.path.join(ROOT, "data", "funnels")
    os.makedirs(out_dir, exist_ok=True)

    written, missing, drift, total_bytes = 0, [], [], 0
    for pid, pose in sorted(poses.items()):
        folder = os.path.join(args.scores, pid)
        rows = read_pose(folder) if os.path.isdir(folder) else []
        if not rows:
            missing.append(pid)
            continue
        n_all = len(rows)
        # ASBS: the best 10% by total score, ranked by I_sc; the ten best are "top", the best one "star"
        by_total = sorted(rows, key=lambda r: r[2])
        pool = by_total[: max(1, round(0.10 * n_all))]
        top = sorted(pool, key=lambda r: r[1])[:10]
        med10 = statistics.median(r[1] for r in top)
        if abs(med10 - pose["med10_I_sc"]) > 0.06:
            drift.append((pid, round(med10, 2), pose["med10_I_sc"]))
        keep = by_total[: args.decoys] if args.decoys else by_total
        keep = sorted(set(keep + top), key=lambda r: -r[2])   # worst to best, so the best are drawn last
        index = {r: i for i, r in enumerate(keep)}
        doc = {
            "v": 1, "n": n_all, "q": list(Q),
            "rms": [round(r[0] * Q[0]) for r in keep],
            "isc": [round(r[1] * Q[1]) for r in keep],
            "tot": [round(r[2] * Q[2]) for r in keep],
            "top": [index[r] for r in top],
            "star": index[top[0]],
        }
        text = json.dumps(doc, separators=(",", ":"))
        with open(os.path.join(out_dir, pid + ".json"), "w", encoding="utf-8") as fh:
            fh.write(text)
        total_bytes += len(text)
        written += 1

    print(f"wrote {written} funnels to data/funnels/ ({total_bytes / 1e6:.2f} MB before compression)")
    if missing:
        print(f"no score files for {len(missing)} docked poses: {missing[:5]}")
    if drift:
        print(f"median of the ten best I_sc differs from the atlas by more than 0.06 REU in {len(drift)} poses, e.g. {drift[:3]}")
    else:
        print("the median I_sc of the ten best decoys matches med10_I_sc of the atlas for every pose")


if __name__ == "__main__":
    main()
