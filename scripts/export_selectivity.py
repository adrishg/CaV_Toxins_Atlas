"""Export a compact cross-channel selectivity table for the Catalog toxin panel.

Reads the analysis repo's selectivity_assessment_matrix.csv and writes data/selectivity.json:
  poses: one record per converged atlas pose, keyed "<complex_id>|<cluster_rank>", with, for each of the
         ten channels, [contact chemistry score, mapped contact fraction, alpha2delta steric block (0/1),
         selectivity call code, key divergence sites]
  lit:   literature activity per toxin and channel (only the curated ones)
Runs on this machine only: it reads the analysis repository by absolute path.
"""
import csv, json, collections
from pathlib import Path

ANALYSIS = Path("/Users/ahernandezgonzalez/repositories/CaV_Toxins")
ATLAS = Path("/Users/ahernandezgonzalez/repositories/CaV_Toxin_Atlas")
MATRIX = ANALYSIS / "outputs" / "v5" / "06_cross_channel_selectivity" / "selectivity_assessment_matrix.csv"

CALLS = [
    "Reference pose",
    "Likely compatible",
    "Possible / partial",
    "Likely selective / incompatible",
    "Sterically occluded (alpha2delta)",
]
CALL_CODE = {c: i for i, c in enumerate(CALLS)}
LIT_CODE = [
    ("partial", "partial / weak"),
    ("inactive", "inactive"),
    ("active", "active (reviewed)"),
    ("none", "none / not supported"),
    ("reported", "reported"),
]
CHANNELS = ["Cav1.1", "Cav1.2", "Cav1.3", "Cav1.4", "Cav2.1", "Cav2.2", "Cav2.3", "Cav3.1", "Cav3.2", "Cav3.3"]

atlas = json.loads((ATLAS / "data" / "atlas_index.json").read_text())
wanted = {(p["complex_id"], int(p["cluster_rank"])) for p in atlas["poses"]}

poses = collections.defaultdict(lambda: {"t": None, "src": None, "row": {}})
lit = collections.defaultdict(dict)
for r in csv.DictReader(open(MATRIX)):
    key = (r["complex_id"], int(r["cluster_rank"]))
    flag = r["curated_activity_flag"]
    if flag and flag != "Not curated":
        code = next((c for c, needle in LIT_CODE if needle in flag), "reported")
        lit[r["toxin_id"]][r["target_channel"]] = [code, r["curated_potency_literal"][:90]]
    if key not in wanted:
        continue
    rec = poses[f"{key[0]}|{key[1]}"]
    rec["t"], rec["src"] = r["toxin_id"], r["source_channel"]
    rec["row"][r["target_channel"]] = [
        round(float(r["contact_chemistry_score"] or 0), 3),
        round(float(r["mapped_contact_fraction"] or 0), 3),
        int(r["a2d_steric_blocked"] or 0),
        CALL_CODE.get(r["selectivity_call"], 2),
        r["key_divergence_sites"][:110],
    ]

out = {"calls": CALLS, "channels": CHANNELS, "poses": poses, "lit": lit}
dest = ATLAS / "data" / "selectivity.json"
dest.write_text(json.dumps(out, separators=(",", ":"), ensure_ascii=True))
print("poses:", len(poses), "toxins with literature flags:", len(lit), "->", dest, dest.stat().st_size // 1024, "KB")
