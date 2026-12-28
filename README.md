# Human CaV Peptide Toxin Structural Atlas

Interactive 3D atlas of toxin–channel complexes across human CaV1.1–3.3 voltage-gated calcium channels, oriented in a shared membrane frame (z = ±15 Å bilayer).

**Live site:** https://adrishg.github.io/CaV_Toxins_Atlas/

This repository is the website only. The analysis code, the Colab notebooks and everything needed to build the complexes are in https://github.com/adrishg/CaV_toxins , which is where the GitHub button on the site points.

The site is served by GitHub Pages from the `main` branch, root folder. It becomes live after Pages is enabled in the repository settings (Settings → Pages → Deploy from a branch → `main` / `/ (root)`).

## What is inside

- **Home (the first page, also reached with the logo):** the atlas globe, a way in (Enter the Explorer, or Surprise me for a random converged pose) and the featured stories. The menu has four tabs: Home, Explorer, About and Catalog. In the viewer, a breadcrumb (Explorer › channel › toxin) always leads back to the globe.
- **About:** what the atlas adds: the pose map with a before/after slider against the experimental structures, a strip of counts, the modeling framework and the paper, code and data links. The counts are read from `data/atlas_index.json` and are marked preliminary, since more complexes are still being modeled.
- **Explorer:** opens on an atlas globe, where every pose is a dot on a sphere around a CaV1.2 channel. While the globe turns by itself it features one toxin after another; hovering a dot draws that toxin in place, and picking a channel draws all of its toxins. With a channel picked, its toxins are listed beside the globe; hovering a row lights its dot. Clicking a dot or a row selects that toxin, and the side panel then offers "Open in the 3D viewer" (the same hover, select, open steps as the map on About). The viewer shows the pose inspector and relational explorer. A breadcrumb (Explorer › channel › toxin) and a back button return to where the pose was picked from (the globe, Home, About or Catalog). On Home, a click on a dot opens the complex straight away.
- **Catalog:** browse by channel (the phylogeny) or by toxin (grouped by animal and fold). Picking a toxin opens a panel with its complexes across channels, the toxin alone in 3D, its sequence and disulfides with their provenance, and a draft cross-channel comparison. The filterable data table with CSV export is at the bottom.

Animal icons are placeholders in `assets/animals/`; replace the files and keep the names. The comparison data in `data/selectivity.json` comes from `scripts/export_selectivity.py`, which reads the analysis repository on this machine. The globe's layout in `data/globe.json` comes from `scripts/export_globe.py`, which reads only `data/atlas_index.json`; rerun it whenever poses are added or removed. The toxins the globe draws in place come from `data/toxin_chains.json` (backbone only, 0.5 MB), written by `scripts/export_toxin_chains.py` from the structure files; rerun it after a pose is re-modeled. When poses change, `data/top_view.json` (`scripts/export_top_view.py`) is the third generated file to refresh.

Addresses: every page has its own (`#about`, `#explorer`, `#catalog`, `#pose=<id>`; the old `#overview` still works), so Back, Forward and shared links work.

Curator notes: the dataset carries working notes ("from memory only", "not retrieved in this pass", "user-supplied"). `cleanNote()` in `js/app.js` removes them as the data loads, so they never reach the page and a regenerated `atlas_index.json` cannot bring them back. If a new kind of note appears, add its wording to `NOTE_PROCESS`.

Search: type a toxin name, T-number, UniProt ID, organism or channel (for example `calci` or `Cav2.2`) in the header box. Results are grouped into Channels, Toxins and Complexes. Use the arrow keys and `Enter` to open one.

Keyboard: `/` focuses the header search, `Esc` clears it.

## Run locally

Opening `index.html` directly will not work, because the browser blocks the JSON and `.pdb.gz` requests. Serve the folder instead:

```bash
python3 -m http.server 8766
```

Then open http://localhost:8766/.

## Data

- `data/atlas_index.json`: pose and catalog metadata.
- `data/contacts/`: per-pose contact tables.
- `structures/`: compressed structures (`.pdb.gz`) for the Stage 1 and Stage 2 poses shown on the site.

The full Boltz-2 ensembles are not in this repository. They will be archived on Hugging Face.

## Citation

Manuscript in preparation.
