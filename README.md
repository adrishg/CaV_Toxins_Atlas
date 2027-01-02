# Human CaV Peptide Toxin Structural Atlas

Interactive 3D atlas of toxin–channel complexes across human CaV1.1–3.3 voltage-gated calcium channels, oriented in a shared membrane frame (z = ±15 Å bilayer).

**Live site:** https://adrishg.github.io/CaV_Toxins_Atlas/

This repository is the website only. The analysis code, the Colab notebooks and everything needed to build the complexes are in https://github.com/adrishg/CaV_toxins , which is where the GitHub button on the site points.

The site is served by GitHub Pages from the `main` branch, root folder. It becomes live after Pages is enabled in the repository settings (Settings → Pages → Deploy from a branch → `main` / `/ (root)`).

## What is inside

- **Atlas (the first page, also reached with the logo):** the atlas globe, where every pose is a dot on a sphere around a CaV1.2 channel. While the globe turns by itself it features one toxin after another; hovering a dot draws that toxin in place (its card sits in a corner of the globe), and picking a channel draws all of its toxins and lists them beside the globe. The title, the globe and the channel panel share one white card; the list shows every toxin by default and narrows to the channels picked; hovering a row or a dot only lights it on the globe and in a corner card, while the panel's card shows the selected toxin alone, so the two never take turns in the same space; a single play/pause icon on the globe controls the rotation. A click on a dot or a row selects that toxin, and the side panel offers "Open in the 3D viewer" (the same hover, select, open steps as the map on About). Below are the featured stories, and Surprise me opens a random converged pose. The menu has four tabs, in this order: Home, About, Catalog and Explorer.
- **Overview:** what the atlas adds: the pose map with a before/after slider against the experimental structures, a strip of counts, the modeling framework, a draft section on how selectivity is estimated (a five-step figure of the structure-based selectivity framework, `assets/figures/cav-selectivity-framework.svg`, cropped like the pipeline figure, scrolling sideways on a phone, with a clickable card per step, plus three worked cases, one at a time (same site on three channels, different sites on different channels, close paralogs; the toxins and poses are listed in `SEL_STORIES` in `js/app.js`, and the numbers in the sentences are read from `data/selectivity.json`, so check the sentences if poses are added); it says plainly that this is a compatibility screen and not a prediction; a folded panel on how the screen agrees with the literature, with its two numbers in the summary line, read from `data/selectivity_benchmark.json`, which `scripts/export_selectivity_benchmark.py` writes from the analysis repository), and the paper, code and data links. Each time About is opened, and until the before/after slider has been used, it sweeps toward the experimental structures twice (the second sweep slower) and then rests, to show that it moves. The symbols (pose, second pose, experimental) sit under the map title, and the readout beside the map is empty until a dot is picked. The counts are read from `data/atlas_index.json` and are marked preliminary, since more complexes are still being modeled.
- **Explorer:** two views behind a Complexes | Toxin switch at the top left. **Complexes** (the default) is the viewer for one complex, with Toxin, Channel and Pose menus that filter each other (the Channel menu marks the channels where the toxin has no complex as "not modeled"; the Toxin menu lists first the toxins that have a complex on the open channel, with their pose counts, and draws the rest empty as "not on CaV…", still selectable: they open an empty page for that pair), An empty pair, a toxin on a channel where it has not been modeled (address `#pair=T001~Cav1.1`), says so, links to the Boltz-2 complex Colab and lists the channels where the toxin does have a complex. with the pose inspector and relational explorer (the inspector of a docked pose also draws its FlexPepDock funnel: one dot per decoy, interface RMSD against interface score, colored by total score in magma, with the ten best ASBS decoys enlarged, a yellow star with a black outline on the best and a dotted line at its score; the six numbers (I_sc, interface RMSD, buried surface, ipTM, cluster, minimum toxin z) always show as the summary at the top of the inspector, and the funnel plot, kept to a comfortable width and centered, unfolds under them with a "Show docking data" button (closed by default, open or closed from pose to pose, and fetched only when it is opened); it is read from `data/funnels/<pose_id>.json`, one small file per docked pose with three numbers per decoy, and nothing is drawn for a pose that was not docked or for an experimental structure); the tab opens Calciseptine (T001) the first time, and later returns to the pose you last looked at. A complex is a toxin on a channel, so one row above the molecule has a Toxin menu (with a search box; it also finds synonyms) and a Channel menu that lists the ten channels, dimming the ones with no complex for that toxin, plus a Pose menu when a toxin has several poses on a channel. **Toxin** is that toxin's own page: its complexes across channels, the toxin alone in 3D, a block "Where it lands, channel by channel" (the interface score, I_sc in Rosetta units, of every pose as bars that hang from zero in the channel's color, as in the lab-meeting plots (a key above them names each channel with its color and the number of poses, and the bars of one channel sit under a bracket in that color, named when it fits), next to a map with one dot per pose, seen from above (every toxin page opens this way) and from the side with the membrane bilayer marked and the extracellular side up; the two views of the map are the same 160 x 160 A square, centered on the membrane, so switching does not move the page and the whole channel fits in the side view; each dot is filled with the toxin's own color and bordered with the channel's color, with a legend, and a click on a dot or a bar picks it out and offers "Open in the 3D viewer"; it is written from `data/top_view.json`, whose side silhouette and pose heights come from `scripts/export_top_view.py`, and it is hidden for a toxin with no converged pose), its sequence and disulfides with their provenance (the bridges are drawn as square brackets over the sequence, on separate levels where they would overlap; the number of each bridge sits on the top of its bracket, as near the middle as it can be while clear of the legs of the brackets above it, so no number is covered by a line; the curated notations that count the Cys in order and give the residue numbers beside them, such as `C1-C3 (positions C2-C8)`, are read as the residue numbers), and a draft cross-channel comparison; its menu lists every toxin of the catalog, and its address is `#toxin=<id>`. The switch changes between the two for the same toxin; the link "About this toxin" under a complex's title does the same, and "Open best complex" and "Open in 3D" on the toxin page open a complex. On a phone the toxin page lists each complex as a short stacked block instead of a wide table. Prev and Next step through every modeled complex (by toxin, then channel) in Complexes, and through every toxin in Toxin; the label says which ("Complex 12 of 158", "Toxin 89 of 205"); an experimental structure is not one of the numbered complexes, so its label reads "Experimental structure" and Prev and Next move on from the modeled poses of the same toxin and channel. There is no Back button: the menu and the browser's own Back lead out of the viewer. The menus keep fixed widths, so a short toxin name never moves the rest of the row. A link to a pose or toxin that is not in the data shows a short notice and no error, and each page sets its own tab title. The Relational explorer under the viewer has a small + beside each chip that adds that pose to the viewer above (the Compare strip), so there is a single viewer. One toxin on several channels is told apart by channel tint; once a second toxin is added every pose takes its toxin color, and poses of one toxin are lighter in turn.
- **Catalog:** browse by channel (the phylogeny, drawn from `data/phylo.json` so the branch lengths are real protein distances between the transmembrane cores, written by `scripts/export_phylo.py`; with nothing chosen it lists every pose) or by toxin (grouped by animal and fold). Picking a toxin opens its page in the Explorer (the Toxin view); picking a pose from a channel opens that complex in the Complexes view. The filterable data table with CSV export is at the bottom.

The footer on every page is kept minimal: three short lines on the left (Paper, Code, Data), only the logo in the middle, and the author and lab (Adriana Hernández González, Yarovoy Lab, UC Davis) on the right. There is no atlas name, no heading and no key references. The gap above it is the same 48 px on every tab. The keyboard shortcuts still work (see below). On a 1440 x 900 screen the globe and the featured stories fit in the first screen of the Atlas tab.

Step 31 changes. The Atlas page puts a square globe column between two equal text columns (so the globe sits on the center of the page), with the legend and the control hint centered under the sphere, one thin modeling note along the bottom, and a quiet placeholder where the toxin card appears. It names no toxin at rest: labels appear only for a channel in focus, a hovered dot or the toured toxin. The intro text follows an outside reviewer's wording; the Overview has its own section "How to read a pose" after the modeling framework, filled from the same `TERMS` as the hover boxes. Its figure (`assets/figures/cav-reading-guide.svg`) is not made yet: when the file exists, remove `hidden` from `#reading-figure` in `index.html` and the text stays under it. The snapshot date in the Overview (`Atlas snapshot · 27 Dec 2026`) is written by hand in `index.html`: change it when the data is regenerated. The toxin page shows "Loading toxin structure…" while the structure loads, and the matrix has a 0 to 1 color scale. The Explorer has a one-line control hint under the viewer, and the duplicate "Toggle all channels" button is gone (the "Overlay all" chip does the same).

Subscripts: `setupSubscripts` in `js/app.js` writes CaV, α₁ and α₂δ with the V, the 1 and the 2 below the line in every text on the page, including what is drawn later and the hover boxes, so new text needs no markup. Toxin names that contain α1 (Phα1β) are left alone, and SVG text, inputs and `title` attributes are not touched. In the Atlas side panel the toxin card has no reserved slot: the pose list fills the panel and shrinks inside it when a card appears, so nothing else moves.

Names: a **predicted** pose is a converged Boltz-2 pose; a **docked** pose is a predicted pose after Rosetta FlexPepDock whose funnel passed (interface RMSD of 2 Å or less, interface score of −15 REU or lower), and **strong funnel** means an interface score of −40 REU or lower. The data files keep the old keys (`stage1`, `stage2`, `is_stage2`, `tier_badge` text) and `js/app.js` renames them as the data loads (`TIER_TEXT`). Words a reader may not know (interface score, interface RMSD and others) explain themselves on hover; the text lives in `TERMS` in `js/app.js`. The contact files name an interaction from the residue types, so `relabelContacts` in `js/app.js` reads it again from the atoms. The tab counts in the Catalog table come from the data.

Animal icons are placeholders in `assets/animals/`; replace the files and keep the names. The funnel files in `data/funnels/` are written by `scripts/export_funnels.py` from the FlexPepDock score files (the models, the silent files and the other score columns are not stored here, only rmsBB_if, I_sc and total_score of every decoy, about 5 KB per pose compressed; the script checks that the median I_sc of the ten best decoys matches `med10_I_sc` of the atlas; `--decoys N` keeps only the N best-scoring decoys of each pose if the files ever need to be smaller). The comparison data in `data/selectivity.json` comes from `scripts/export_selectivity.py`, which reads the analysis repository on this machine. The globe's layout in `data/globe.json` comes from `scripts/export_globe.py`, which reads only `data/atlas_index.json`; rerun it whenever poses are added or removed. The toxins the globe draws in place come from `data/toxin_chains.json` (backbone only, 0.5 MB), written by `scripts/export_toxin_chains.py` from the structure files; rerun it after a pose is re-modeled. When poses change, `data/top_view.json` (`scripts/export_top_view.py`) is the third generated file to refresh.

Addresses: every page has its own (`#about`, `#explorer`, `#catalog`, `#pose=<id>`, `#toxin=<id>`; the old `#overview` still works), so Back, Forward and shared links work.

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
- `structures/`: compressed structures (`.pdb.gz`) for the predicted and docked poses shown on the site.

The full Boltz-2 ensembles are not in this repository. They will be archived on Hugging Face.

## Citation

Manuscript in preparation.

## Page style rules

The same rules apply to every page (they live at the end of `css/styles.css`, under "Page system"):

1. The page is gray; everything you read sits on a white card.
2. One content width and the same side margins on every page (`--page-w`, `--page-pad`).
3. A section is one white card with its own header inside (a title and one line of explanation), then its content. Headers do not float on the gray.
4. No page repeats the name of its tab as a title.
5. The same space between cards (`--card-gap`), the same card padding (`--card-pad`) and the same section title.
6. One type scale, defined as variables at the end of `css/styles.css` ("Type scale"); use a role, not a new size:

   | Role | Variable | Size | Used for |
   |---|---|---|---|
   | display | `--t-display` | 25 to 31 px | the title of a page (Atlas may be larger: it is the front door) |
   | title | `--t-title` | 22 px | the title of a section, and the name of a toxin |
   | subtitle | `--t-subtitle` | 15 px | the title of a block inside a section |
   | lead | `--t-lead` | 14.5 px | the paragraph that introduces a page or a section, in the darker gray |
   | body | `--t-body` | 13.5 px | running text inside a card |
   | note | `--t-note` | 12.5 px | captions, footnotes, hints, draft tags, in the lighter gray |
   | micro | `--t-micro` | 11 px | chips and the labels of dense panels; nothing readable is smaller |

   A section header is two columns, the title on the left and the lead on the right, so the text spans the card; on a phone it is one column.

## Step-figure links

The pipeline figure and the selectivity figure share one hotspot-and-card function (`setupStepFigure` in `js/app.js`); each step is one entry in `PIPELINE_STEPS` or `SELECTIVITY_STEPS`. A step can carry: `nb` (a Colab notebook in `colab/`, shown as "Run in Colab" plus its GitHub page), `gh` (a notebook in `notebooks/` shown only on GitHub, with `ghLabel`), `go` (buttons that change the page hash: catalog, explorer, a pose, a toxin), `hf` (a small "Hugging Face · soon" placeholder), `row` (a one-row strip of the ten channel scores for one pose, used by the selectivity profile step) and `none` (a note). A step with none of these has no code link: the GitHub button appears only when there is a notebook to open. When the Hugging Face dataset exists, turn the `hf` placeholder into a link in the same place.
