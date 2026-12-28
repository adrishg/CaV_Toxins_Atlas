"""Export the numbers behind the About page's "Checked against the literature" panel.

Reads the analysis repo's selectivity_model_summary.json and writes data/selectivity_benchmark.json with only the fields the
page shows. Runs on this machine only: it reads the analysis repository by absolute path. Rerun it after the benchmark is redone.
"""
import json
from pathlib import Path

SRC = Path("/Users/ahernandezgonzalez/repositories/CaV_Toxins/outputs/v5/06_cross_channel_selectivity/selectivity_model_summary.json")
DEST = Path("/Users/ahernandezgonzalez/repositories/CaV_Toxin_Atlas/data/selectivity_benchmark.json")

s = json.loads(SRC.read_text())
out = {
    "toxins": s["n_converged_toxins_evaluated"],
    "labeled_active": s["n_labeled_active"],
    "labeled_inactive": s["n_labeled_inactive"],
    "auc_score": s["mode1_biophys_roc_auc"],
    "auc_refit": s["mode1_loto_logreg_roc_auc"],
    "contrasts": s["mode2_n_paired_contrasts"],
    "directional": s["mode2_n_directional_benchmarks"],
    "direction_accuracy": s["mode2_sign_accuracy"],
}
DEST.write_text(json.dumps(out, indent=1) + "\n")
print(out, "->", DEST)
