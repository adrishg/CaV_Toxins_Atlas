"""Export the converged-pose top view (all channels aligned) for the atlas.

Writes data/top_view.json in the atlas repo:
  silhouette: filled contour polygons + contour lines of the CaV1.2 reference (same as the matplotlib figure)
  side_silhouette / side_range: the same recipe on the side projection (x, z), z up, for the side view on About
  poses: one record per converged pose (x, y in membrane-aligned Å, y flipped for SVG; z is the height above the membrane midplane)
  vsd: centroids of the four voltage-sensing domains of the CaV1.2 reference, same frame
"""
import csv, json, sys, collections
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ANALYSIS = Path("/Users/ahernandezgonzalez/repositories/CaV_Toxins")
ATLAS = Path("/Users/ahernandezgonzalez/repositories/CaV_Toxin_Atlas")
sys.path.insert(0, str(ANALYSIS / "scripts" / "v5_plotting"))
from style_utils import load_channel_overlays  # noqa: E402

R = 80.0  # view half-width, Å (same as the figure)

# ---- silhouette (same recipe as add_channel_overlay) -------------------------
ov = load_channel_overlays(["Cav1.2"])["Cav1.2"]["top"]
x_values, y_values = ov
hist, xe, ye = np.histogram2d(x_values, y_values, bins=180, range=[[-R, R], [-R, R]])
density = gaussian_filter(hist.T, sigma=2.4)
mx = float(density.max())
xc = (xe[:-1] + xe[1:]) / 2
yc = (ye[:-1] + ye[1:]) / 2
gx, gy = np.meshgrid(xc, yc)
levels = np.linspace(mx * 0.06, mx * 0.88, 7)
fills = ["#fbfbfb", "#f0f0f0", "#e4e4e4", "#d5d5d5", "#c6c6c6", "#b8b8b8"]

fig, ax = plt.subplots()
cf = ax.contourf(gx, gy, density, levels=levels, colors=fills)
cl = ax.contour(gx, gy, density, levels=levels)


def path_d(path):
    """Matplotlib Path -> SVG path data with y flipped."""
    out = []
    verts, codes = path.vertices, path.codes
    if codes is None:
        codes = [1] + [2] * (len(verts) - 1)
    for (vx, vy), c in zip(verts, codes):
        if c == 1:
            out.append(f"M{vx:.1f} {-vy:.1f}")
        elif c == 2:
            out.append(f"L{vx:.1f} {-vy:.1f}")
        elif c == 79:
            out.append("Z")
    return "".join(out)


sil_fills = []
for color, p in zip(fills, cf.get_paths()):
    if len(p.vertices):
        sil_fills.append({"fill": color, "d": path_d(p)})
sil_lines = "".join(path_d(p) for p in cl.get_paths() if len(p.vertices))
plt.close(fig)

# ---- side silhouette: the same recipe on (x, z), z up (SVG y = -z) -------------------------
ZLO, ZHI = -R, R  # the same 160 x 160 A square as the top view, centered on the membrane midplane: the whole channel fits (z from -59 to +48 A)
sx, sz = load_channel_overlays(["Cav1.2"])["Cav1.2"]["side"]
nz = int(round(180 * (ZHI - ZLO) / (2 * R)))
shist, sxe, sze = np.histogram2d(sx, sz, bins=[180, nz], range=[[-R, R], [ZLO, ZHI]])
sdens = gaussian_filter(shist.T, sigma=2.4)
smx = float(sdens.max())
sgx, sgz = np.meshgrid((sxe[:-1] + sxe[1:]) / 2, (sze[:-1] + sze[1:]) / 2)
slevels = np.linspace(smx * 0.06, smx * 0.88, 7)
fig, ax = plt.subplots()
scf = ax.contourf(sgx, sgz, sdens, levels=slevels, colors=fills)
scl = ax.contour(sgx, sgz, sdens, levels=slevels)
side_fills = [{"fill": color, "d": path_d(p)} for color, p in zip(fills, scf.get_paths()) if len(p.vertices)]
side_lines = "".join(path_d(p) for p in scl.get_paths() if len(p.vertices))
plt.close(fig)

# ---- poses -------------------------------------------------------------------
# Positions come from the atlas' own toxin centre of mass (the "unified OPM COM" shown in the
# 3D Explorer inspector). The analysis tables' medoid_opm_x/y are rotated 180 deg about z for
# CaV1.3 and CaV2.3 (13 of 14 poses), so they do not line up with the other channels.
atlas = json.load(open(ATLAS / "data" / "atlas_index.json"))
poses = []
for p in atlas["poses"]:
    cx, cy = p["com_xyz"][0], p["com_xyz"][1]
    poses.append({
        "id": p["pose_id"],
        "t": p["toxin_id"],
        "n": p["toxin_name"],
        "ch": p["channel"],
        "rk": p["cluster_rank"],
        "site": p["site_label"],
        "s2": bool(p["is_stage2"]),
        "c": p["hex_code"],
        "x": round(cx, 1),
        "y": round(-cy, 1),
        "z": round(p["com_xyz"][2], 1),
    })

print("atlas poses:", len(atlas["poses"]), "exported:", len(poses))
xs = [p["x"] for p in poses]; ys = [p["y"] for p in poses]
print("x range", min(xs), max(xs), "y range", min(ys), max(ys))
print("per channel:", dict(collections.Counter(p["ch"] for p in poses)))

# ---- VSD I-IV centroids from the CaV1.2 reference pose (chain B C-alpha, unified OPM frame) ----
import gzip, statistics
REF_POSE = "T001__Cav1.2__onetemplate__cluster1_seed206_medoid"
dom = json.loads((ATLAS / "data" / "contacts" / f"{REF_POSE}.json").read_text())["channel_domain_ranges"]
ca = {}
with gzip.open(ATLAS / "structures" / f"{REF_POSE}.pdb.gz", "rt") as fh:
    for line in fh:
        if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[21] == "B":
            ca[int(line[22:26])] = (float(line[30:38]), float(line[38:46]))
vsd = []
for d in dom:
    if d["kind"].startswith("VSD"):
        pts = [ca[r] for r in range(d["start"], d["end"] + 1) if r in ca]
        vsd.append({"n": d["repeat"], "x": round(statistics.mean(p[0] for p in pts), 1), "y": round(-statistics.mean(p[1] for p in pts), 1)})
print("VSD centroids (x, y flipped for SVG):", vsd)

out = {
    "half": R,
    "palette": {c: v["hex"] for c, v in atlas["channel_palette"].items()},
    "tint": {c: v["hex_scaffold"] for c, v in atlas["channel_palette"].items()},
    "silhouette": {"fills": sil_fills, "lines": sil_lines},
    "side_silhouette": {"fills": side_fills, "lines": side_lines},
    "side_range": {"zlo": ZLO, "zhi": ZHI},
    "poses": poses,
    "vsd": vsd,
}
dest = ATLAS / "data" / "top_view.json"
dest.write_text(json.dumps(out, separators=(",", ":")))
print("wrote", dest, dest.stat().st_size // 1024, "KB")
