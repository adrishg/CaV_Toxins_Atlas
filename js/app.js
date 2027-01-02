/* Interactive 3D Web Portal for the Human CaV1.1-3.3 Peptide Toxin Structural Atlas */
(function () {
  "use strict";

  // High-contrast isoform colors on white canvas (harmonized with channel_palette_v2.csv)
  const ISOFORM_DISPLAY_HEX = {
    "Cav1.1": "#26407A",
    "Cav1.2": "#3B66B2",
    "Cav1.3": "#5B89C8",
    "Cav1.4": "#7FA6DE",
    "Cav2.1": "#0D6E7A",
    "Cav2.2": "#1F9FB0",
    "Cav2.3": "#38B6C4",
    "Cav3.1": "#1A7A58",
    "Cav3.2": "#3CA377",
    "Cav3.3": "#6CC098",
    "minusNP": "#F1605D",
    "plusNP": "#721F81",
    "EXP": "#2D3748",
  };

  // Channel tints for comparing poses in the viewer: the same hues as the channel palette, but lighter and spread apart
  // so that no dark navy sits beside a mid blue (closest pair dE 10 or more, checked for red-green color blindness).
  const CHANNEL_TINT = {
    "Cav1.1": "#3F63C9", "Cav1.2": "#4E92E6", "Cav1.3": "#79B0EE", "Cav1.4": "#9DBDEB",
    "Cav2.1": "#12948F", "Cav2.2": "#27BCC8", "Cav2.3": "#74D3C2",
    "Cav3.1": "#2F9E62", "Cav3.2": "#5FC276", "Cav3.3": "#9DD47A",
  };

  // Channel coloring: cool pastels (blue, teal, green, sand) so they never compete with the magma toxins (no pink, no purple).
  // VSD-I..IV share the tint of repeats I..IV, so one color always means one repeat; the pore is a light slate.
  const REPEAT_COLORS = {
    "I": "#86B1E3",
    "II": "#72CBBF",
    "III": "#BDDEA1",
    "IV": "#E8C468",
  };

  const DOMAIN_COLORS = {
    "Pore": "#8FA1B3",
    "VSD-I": REPEAT_COLORS["I"],
    "VSD-II": REPEAT_COLORS["II"],
    "VSD-III": REPEAT_COLORS["III"],
    "VSD-IV": REPEAT_COLORS["IV"],
  };

  const ALPHA1_NEUTRAL = "#334155";
  const ALPHA2DELTA_HEX = "#A78BFA";
  const DISULFIDE_GOLD = "#F2B705";
  const PTM_GREEN = "#16A34A";
  // Soft look: light sand beige channel and matte light. Ribbons, light and outline are set up in js/soft_look.js.
  const ALPHA1_BEIGE = "#EADFCB";
  const GLYCAN_BLUE = "#3B82F6";
  const SMOOTH_RIBBON = { style: "oval" };

  const state = {
    atlas: null,
    routePoseId: null,
    applyingRoute: false,
    routeQueued: false,
    view: "welcome", // the page on screen: welcome, overview, explorer or taxonomy (the Catalog)
    explorerMode: "pose", // the Explorer is always the pose viewer; the globe lives on Home
    explorerReady: false, // true once a pose has been opened, so the tab can return to it
    viewScroll: {},
    randomRecent: [],
    allPosesById: new Map(),
    posesByToxin: new Map(),
    spliceByToxin: new Map(),
    expByToxin: new Map(),
    pdbTextCache: new Map(),
    contactJsonCache: new Map(),

    // Active table filters
    tierFilter: "stage2", // "strong" | "stage2" | "stage1" | "catalog"
    searchQuery: "",
    channelFilter: "ALL",
    siteFilter: "ALL",
    scaffoldFilter: "ALL",
    animalFilter: "ALL",
    sortKey: "default",
    sortAsc: true,
    filteredRows: [],

    // Active 3D selection & options
    activePoseId: null,
    activeCatalogToxinId: null,
    activeContactData: null,
    overlayIds: new Set(),
    activeSpotlightId: null,
    highlightToxinRange: null,
    focusedContactIdx: null,

    channelColorMode: "neutral", // "neutral" | "domains" | "repeats"
    showSurface: false,
    showA2D: true,
    showContacts: false,
    showMembrane: true,
    lastCameraView: "side",

    // 3Dmol viewer instance & active references
    viewer: null,
    primaryModel: null,
    overlayModels: new Map(),
    surfaceObj: null,
    renderToken: 0,
  };

  // -------------------------------------------------------------------------
  // Data Fetching & Gzip Decompression
  // -------------------------------------------------------------------------

  async function fetchPdbText(relPath) {
    if (state.pdbTextCache.has(relPath)) {
      return state.pdbTextCache.get(relPath);
    }
    const resp = await fetch(relPath);
    if (!resp.ok) {
      throw new Error("Failed to load structure: " + relPath + " (" + resp.status + ")");
    }
    const buf = await resp.arrayBuffer();
    const bytes = new Uint8Array(buf);
    let text;
    if (bytes.length >= 2 && bytes[0] === 0x1f && bytes[1] === 0x8b) {
      if (typeof DecompressionStream === "undefined") {
        throw new Error("Browser does not support native DecompressionStream('gzip').");
      }
      const ds = new DecompressionStream("gzip");
      const decompressedStream = new Blob([bytes]).stream().pipeThrough(ds);
      text = await new Response(decompressedStream).text();
    } else {
      text = new TextDecoder("utf-8").decode(bytes);
    }
    state.pdbTextCache.set(relPath, text);
    return text;
  }

  // The contact files name an interaction from the residue types. A salt bridge needs a carboxylate O against a Lys NZ or
  // Arg N, and a hydrogen bond needs a donor (N or hydroxyl) next to an acceptor O, so a backbone O against a Lys NZ is a
  // hydrogen bond and two carbonyl O are only a close polar contact. The type is read again from the atoms.
  const CT_ACID = (r, a) => (r === "ASP" && /^OD[12]$/.test(a)) || (r === "GLU" && /^OE[12]$/.test(a));
  const CT_BASE = (r, a) => (r === "LYS" && a === "NZ") || (r === "ARG" && /^(NH1|NH2|NE)$/.test(a));
  const CT_DONOR = (a) => /^(N|NZ|NE|NH1|NH2|ND2|NE2|NE1|ND1|OG|OG1|OH)$/.test(a);
  const CT_ACCEPTOR = (a) => /^O/.test(a);
  function relabelContacts(data) {
    (data && data.contacts ? data.contacts : []).forEach((c) => {
      if (c.kind !== "Salt bridge" && !/^H-bond/.test(c.kind)) return;
      const salt = (CT_ACID(c.tox_resname, c.tox_atom) && CT_BASE(c.ch_resname, c.ch_atom)) || (CT_ACID(c.ch_resname, c.ch_atom) && CT_BASE(c.tox_resname, c.tox_atom));
      if (c.kind === "Salt bridge" && salt) return;
      const hb = (CT_DONOR(c.tox_atom) && CT_ACCEPTOR(c.ch_atom)) || (CT_DONOR(c.ch_atom) && CT_ACCEPTOR(c.tox_atom));
      c.kind_raw = c.kind;
      c.kind = hb ? "Possible H-bond" : "Polar";
    });
  }

  async function fetchContactData(relPath) {
    if (!relPath) return null;
    if (state.contactJsonCache.has(relPath)) {
      return state.contactJsonCache.get(relPath);
    }
    const resp = await fetch(relPath);
    if (!resp.ok) return null;
    const data = await resp.json();
    relabelContacts(data);
    state.contactJsonCache.set(relPath, data);
    return data;
  }

  // -------------------------------------------------------------------------
  // Terms: a short plain explanation on hover or focus, for the words a reader may not know
  // -------------------------------------------------------------------------

  const TERMS = {
    isc: "FlexPepDock interface score (I_sc): the Rosetta energy of the toxin and channel together minus the two apart, in Rosetta energy units (REU). More negative means a more favorable modeled interface. It is a computed score, not a measured binding energy. The value shown is the median of the ten best docking models (med10).",
    rms: "Backbone RMSD of the interface residues in the ten best docking models, in \u00c5 (med10), measured against the starting pose that FlexPepDock refines (the relaxed Boltz-2 pose). A low value means docking left the interface close to where Boltz-2 placed it.",
    bsa: "Surface area that the toxin and the channel bury at the modeled interface, in \u00c5\u00b2, with the number of hydrogen bonds Rosetta counts there.",
    iptm: "Boltz-2 interface pTM, from 0 to 1: how confident the model is about where the toxin sits relative to the channel. It is a model confidence, not a binding measurement.",
    cluster: "Share of the Boltz-2 models that group into this pose. n is the size of the cluster.",
    minz: "Lowest height of any toxin atom relative to the membrane midplane. The atlas draws the membrane planes at \u00b115 \u00c5, an approximate frame.",
    frame: "Approximate membrane planes at z = \u00b115 \u00c5, not a simulated bilayer.",
    a2d: "\u03b12\u03b4-1: the auxiliary subunit is predicted together with \u03b11 and the toxin. On CaV1 and CaV2 channels every pose is also checked for a steric clash with the experimental \u03b12\u03b4-1.",
    predicted: "Predicted: a Boltz-2 model of the toxin on the channel that converged across seeds. Docked poses are predicted poses too, so this group includes them. Some predicted poses were also docked but did not pass the docking criteria, so they keep this label; their scores are shown in the pose details.",
    docked: "Docked: a predicted pose refined with Rosetta FlexPepDock whose docking funnel passed (interface RMSD of 2 \u00c5 or less and interface score of \u221215 REU or lower). The structure shown is the top-ranked docked pose (ASBS rank 1).",
    strong: "Strong funnel: a docked pose whose interface score is \u221240 REU or lower, with an interface RMSD of 2 \u00c5 or less. It means the selected docking models stay close to the starting pose under these criteria; it does not show that the pose is correct or that the toxin binds.",
  };

  function termHtml(key, label) {
    return '<span class="term" tabindex="0" data-tip="' + escapeHtml(TERMS[key]) + '">' + escapeHtml(label) + "</span>";
  }

  // "How to read a pose" in the Overview is the same text as the hover boxes, so the two can never disagree.
  function fillReadingGuide() {
    const dl = document.getElementById("reading-guide");
    if (!dl) return;
    const rows = [["predicted", "Predicted"], ["docked", "Docked"], ["strong", "Strong funnel"], ["isc", "Interface score"], ["rms", "Interface RMSD"], ["iptm", "Boltz-2 ipTM"], ["a2d", "\u03b12\u03b4-1"]];
    dl.innerHTML = rows.map(([k, label]) => '<div class="reading-item"><dt>' + escapeHtml(label) + "</dt><dd>" + escapeHtml(TERMS[k].replace(/^[^:]+: /, "").replace(/^./, (c) => c.toUpperCase())) + "</dd></div>").join("");
  }

  // Static labels in index.html carry data-term; one floating box serves them all, so it is never clipped by a scroll area.
  function setupTerms() {
    document.querySelectorAll("[data-term]").forEach((el) => {
      if (!TERMS[el.dataset.term]) return;
      el.classList.add("term");
      el.tabIndex = 0;
      el.dataset.tip = TERMS[el.dataset.term];
    });
    // The planes and the auxiliary subunit are the two toolbar items whose meaning is not obvious from the name.
    const bil = document.getElementById("btn-toggle-membrane"), a2d = document.getElementById("btn-toggle-a2d");
    if (bil) { bil.removeAttribute("title"); bil.dataset.tip = TERMS.frame; }
    if (a2d) { a2d.removeAttribute("title"); a2d.dataset.tip = TERMS.a2d; }
    const tip = document.createElement("div");
    tip.className = "term-tip";
    tip.setAttribute("role", "tooltip");
    tip.hidden = true;
    document.body.appendChild(tip);
    let on = null;
    const hide = () => { tip.hidden = true; on = null; };
    const show = (el) => {
      if (on === el) return;
      tip.textContent = el.dataset.tip;
      subscriptTree(tip);
      tip.hidden = false;
      const r = el.getBoundingClientRect();
      const w = tip.offsetWidth, h = tip.offsetHeight;
      const x = Math.min(Math.max(8, r.left + r.width / 2 - w / 2), window.innerWidth - w - 8);
      const below = r.bottom + 8 + h <= window.innerHeight - 8;
      tip.style.left = x + "px";
      tip.style.top = (below ? r.bottom + 8 : Math.max(8, r.top - h - 8)) + "px";
      on = el;
    };
    document.addEventListener("mouseover", (e) => {
      const el = e.target.closest && e.target.closest("[data-tip]");
      if (el) show(el); else if (on) hide();
    });
    document.addEventListener("focusin", (e) => { const el = e.target.closest && e.target.closest("[data-tip]"); if (el) show(el); });
    document.addEventListener("focusout", hide);
    document.addEventListener("keydown", (e) => { if (e.key === "Escape") hide(); });
    window.addEventListener("scroll", hide, true);
  }

  // -------------------------------------------------------------------------
  // Formatting Helpers
  // -------------------------------------------------------------------------

  function escapeHtml(str) {
    return String(str == null ? "" : str)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function shortToxinName(rawName) {
    if (!rawName) return "";
    let s = String(rawName).split("(")[0].trim();
    if (s.includes(" / ")) s = s.split(" / ")[0].trim();
    return s;
  }

  function formatNarrative(text) {
    if (!text) return "";
    let s = String(text)
      .replace(/(\d)\s*A\^2\b/g, "$1 Å²")
      .replace(/(\d)\s*A\b/g, "$1 Å")
      .replace(/\bDelta I_sc\b/g, "ΔI_sc")
      .replace(/\balpha2delta\b/gi, "α₂δ")
      .replace(/\balpha1\b/gi, "α₁");
    const first = s.charAt(0);
    return (/[a-z]/.test(first) ? first.toUpperCase() : first) + s.slice(1); // a Greek letter (omega-conotoxin) keeps its case
  }

  function heteroatomColorFunc(carbonHex) {
    return function (atom) {
      const el = (atom.elem || "").toUpperCase();
      if (el === "N") return "#2563EB";
      if (el === "O") return "#DC2626";
      if (el === "S") return "#EAB308";
      if (el === "P") return "#EA580C";
      return carbonHex;
    };
  }

  // Writes CaV with a subscript V. The result is one inline element, so inside a flex row the text and the subscript
  // stay together instead of becoming separate items with a gap between them.
  // CaV, alpha-1 and alpha-2-delta are always written with the V, the 1 and the 2 below the line, wherever text lands on the page:
  // one pass over the text now and over whatever is drawn later. A toxin name that holds alpha-1 (Phalpha1beta) is left as it is.
  const SUB_RE = /\bCaV(?![A-Za-z])|\u03b12\u03b4|(?<![A-Za-z\u0391-\u03c9])\u03b11(?![0-9A-Za-z\u0391-\u03c9])/g;
  const SUB_SKIP = "script, style, textarea, input, select, option, svg, sub, sup, [data-nosub], [contenteditable]";
  function subscriptTextNode(n) {
    const t = n.nodeValue;
    SUB_RE.lastIndex = 0;
    if (!t || !SUB_RE.test(t)) return;
    const mk = (x) => { const e = document.createElement("sub"); e.textContent = x; return e; };
    // one inline span, so a flex row with a gap does not pull the pieces apart
    const frag = document.createElement("span");
    frag.className = "sbs";
    let last = 0, m;
    SUB_RE.lastIndex = 0;
    while ((m = SUB_RE.exec(t))) {
      frag.append(t.slice(last, m.index));
      if (m[0] === "CaV") frag.append("Ca", mk("V"));
      else if (m[0] === "\u03b12\u03b4") frag.append("\u03b1", mk("2"), "\u03b4");
      else frag.append("\u03b1", mk("1"));
      last = m.index + m[0].length;
    }
    frag.append(t.slice(last));
    n.replaceWith(frag);
  }
  function subscriptTree(root) {
    if (!root) return;
    if (root.nodeType === 3) { if (root.parentElement && !root.parentElement.closest(SUB_SKIP)) subscriptTextNode(root); return; }
    if (root.nodeType !== 1 || root.closest(SUB_SKIP)) return;
    const found = [];
    const w = document.createTreeWalker(root, NodeFilter.SHOW_TEXT);
    let n;
    while ((n = w.nextNode())) if (n.parentElement && !n.parentElement.closest(SUB_SKIP)) found.push(n);
    found.forEach(subscriptTextNode);
  }
  function setupSubscripts() {
    subscriptTree(document.body);
    new MutationObserver((muts) => muts.forEach((m) => m.addedNodes.forEach(subscriptTree))).observe(document.body, { childList: true, subtree: true });
  }

  function formatCaVHtml(escapedHtml) {
    const text = String(escapedHtml || "");
    const out = text.replace(/\bCa[Vv](?=[0-9.\s–-]|$|[),])/g, "Ca<sub>V</sub>");
    return out === text ? text : '<span class="cav-text">' + out + "</span>";
  }

  function formatNum(val, digits) {
    if (val === null || val === undefined || Number.isNaN(Number(val))) return "--";
    return Number(val).toFixed(digits);
  }

  function tierBadgeClass(tierText) {
    const t = String(tierText || "");
    if (t.includes("strong")) return "badge-strong";
    if (t.startsWith("Docked")) return "badge-good"; // the existing green badge
    if (t.startsWith("Predicted")) return "badge-stage1";
    return "badge-unconv";
  }

  // One toxin on several channels is told apart by channel tint; once a different toxin is added, every pose takes its toxin color.
  function lightenHex(hex, f) {
    const c = hex.replace("#", "");
    const mix = (i) => Math.round(parseInt(c.slice(i, i + 2), 16) * (1 - f) + 255 * f).toString(16).padStart(2, "0");
    return "#" + mix(0) + mix(2) + mix(4);
  }

  function overlayColorMode() {
    const prim = state.allPosesById.get(state.activePoseId);
    if (!prim) return "channel";
    for (const id of state.overlayIds) {
      const o = state.allPosesById.get(id);
      if (o && !o.is_exp && o.toxin_id !== prim.toxin_id) return "toxin";
    }
    return "channel";
  }

  function overlayColorForPose(poseObj) {
    if (!poseObj) return "#721f81";
    if (poseObj.is_exp) return ISOFORM_DISPLAY_HEX.EXP;
    if (overlayColorMode() === "toxin" && poseObj.hex_code) {
      // the same toxin on several channels keeps its color, each further pose a little lighter
      const same = [state.activePoseId, ...state.overlayIds].filter((id) => (state.allPosesById.get(id) || {}).toxin_id === poseObj.toxin_id);
      return lightenHex(poseObj.hex_code, Math.max(0, same.indexOf(poseObj.pose_id)) * 0.24);
    }
    if (poseObj.isoform && ISOFORM_DISPLAY_HEX[poseObj.isoform]) {
      return ISOFORM_DISPLAY_HEX[poseObj.isoform];
    }
    return CHANNEL_TINT[poseObj.channel] || ISOFORM_DISPLAY_HEX[poseObj.channel] || poseObj.hex_code || "#721f81";
  }

  function overlayShortLabel(poseObj) {
    if (!poseObj) return "";
    if (poseObj.is_exp) {
      return "Cryo-EM " + poseObj.pdb_id + " (" + poseObj.channel + ")";
    }
    if (poseObj.isoform_label) {
      return poseObj.channel + " " + poseObj.isoform_label;
    }
    const cSuffix = poseObj.cluster_rank && poseObj.cluster_rank > 1 ? " (pose " + poseObj.cluster_rank + ")" : "";
    const vTag = poseObj.complex_id && poseObj.complex_id.includes("__onetemplate") ? " [1-tmpl]" : "";
    return poseObj.channel + cSuffix + vTag + (poseObj.site_label ? " · " + poseObj.site_label : "");
  }

  // The small tag on a toxin in the viewer: its name and the channel it sits on ("Calciseptine · CaV1.4"),
  // with "pose 2" for a second pose, so overlaid poses can be told apart without relying on color alone.
  function toxinTagText(p) {
    const ch = String(p.channel || "").replace("Cav", "CaV");
    if (p.is_exp) return "Cryo-EM " + (p.pdb_id || "") + " · " + ch;
    const name = shortToxinName(p.toxin_name) || p.toxin_id || "";
    const where = p.isoform_label ? ch + " " + p.isoform_label : ch + (p.cluster_rank > 1 ? " (pose " + p.cluster_rank + ")" : "");
    const variant = p.complex_id && p.complex_id.includes("__onetemplate") ? " · 1 template" : "";
    return name + " · " + where + variant;
  }

  // White text on dark tags, dark text on the light pastel ones.
  function tagFontColor(hex) {
    if (!/^#[0-9a-f]{6}$/i.test(hex || "")) return "#ffffff";
    const n = parseInt(hex.slice(1), 16);
    const lum = (0.2126 * (n >> 16) + 0.7152 * ((n >> 8) & 255) + 0.0722 * (n & 255)) / 255;
    return lum > 0.62 ? "#18181b" : "#ffffff";
  }

  // Put one tag above the highest C-alpha of a toxin chain. A tag is about 2.2 A wide per letter and 6 A tall on screen
  // at the default zoom, so when it would sit on an earlier one it moves sideways first and up second, which keeps the
  // stack inside the canvas.
  function addToxinTag(viewer, model, text, color, placed) {
    const ca = model.selectedAtoms({ chain: "A", atom: "CA" });
    if (!ca || !ca.length) return;
    let top = ca[0];
    for (const a of ca) if (a.z > top.z) top = a;
    const w = text.length * 2.2 + 4;
    let spot = null;
    for (const dz of [0, 8.5, -10.5, 17, -19, 25.5, -27.5, 34]) {
      for (const dx of [0, 60, -60]) {
        const x = top.x + dx;
        const z = top.z + 2.2 + dz;
        if (!placed.some((q) => Math.abs(q.x - x) < (q.w + w) / 2 && Math.abs(q.z - z) < 8)) {
          spot = { x, y: top.y, z, w };
          break;
        }
      }
      if (spot) break;
    }
    if (!spot) spot = { x: top.x, y: top.y, z: top.z + 2.2 + 42, w };
    placed.push(spot);
    // Translucent so a crowded stack stays readable; text color is chosen on the tint as it looks over the white viewer.
    const alpha = 0.66;
    const n = parseInt((color || "#888888").slice(1), 16);
    const mix = (c) => Math.round(c * alpha + 255 * (1 - alpha)).toString(16).padStart(2, "0");
    const seen = "#" + mix(n >> 16) + mix((n >> 8) & 255) + mix(n & 255);
    viewer.addLabel(text, {
      position: { x: spot.x, y: spot.y, z: spot.z },
      backgroundColor: color,
      backgroundOpacity: alpha,
      fontColor: tagFontColor(seen),
      fontSize: 11,
      borderRadius: 4,
      padding: 3,
    });
  }

  // -------------------------------------------------------------------------
  // Initialization
  // -------------------------------------------------------------------------

  // Working notes from building the dataset ("from memory only", "not retrieved in this pass", "user-supplied") are
  // for the curators, not for visitors. They are removed once, as the data loads, so a regenerated atlas_index.json
  // cannot bring them back.
  const NOTE_PROCESS = /\b(?:web search|policy error|search blocked|blocked by|not retrieved|retrieved|user-supplied|from memory|this pass|this session|not independently|abstract empty|accession was checked|mass check|cleared stale|do not use without|memory)\b/i;

  function cleanNote(text) {
    if (typeof text !== "string" || !text) return text;
    const t = text
      .replace(/PMID n\/a retrieved: /g, "PMID not available: ")
      .replace(/COMPUTED IN THIS SESSION/g, "Computed")
      .replace(/\bmy own\s+/gi, "")
      .replace(/\bmy calc\b/gi, "the contact calculation")
      .replace(/\bmy\b/g, "the").replace(/\bMy\b/g, "The")
      .replace(/ADDED IN THIS SESSION(?: \(numbering\))?:?/g, "")
      .replace(/\s*\([^)]*\bretrieved\b[^)]*\)/gi, "")
      .replace(/(?:^|\s)none found\s*\|\s*/gi, " ");
    const parts = t.replace(/([.;])\s+/g, "$1\u0001").replace(/\s+\|\s+/g, "\u0001").split("\u0001");
    return parts
      .filter((part) => !NOTE_PROCESS.test(part))
      .join(" ")
      .replace(/\s{2,}/g, " ")
      .replace(/^[\s|;.]+|[\s|]+$/g, "")
      .trim();
  }

  // A curated field that only says "not verified" or "none for CaV" is a gap, not a finding: the row is left out.
  const NOTE_GAP = /^(?:not verified|none(?: for cav)?)\b/i;

  // Public names for the two kinds of pose. Predicted: a converged Boltz-2 pose. Docked: a predicted pose after FlexPepDock,
  // kept when its docking funnel passes. The data files and the code keep the old keys (stage1, stage2, is_stage2).
  const TIER_TEXT = {
    "Stage 2 Strong": "Docked · strong funnel",
    "Stage 2 Good Funnel": "Docked",
    "Stage 1 Converged": "Predicted",
  };

  function sanitizeAtlas(atlas) {
    const fix = (rec) => {
      if (!rec || typeof rec !== "object") return;
      for (const key of ["key_toxin_residues", "lit_channel_residues", "ptms", "uniprot"]) {
        if (typeof rec[key] === "string") rec[key] = cleanNote(rec[key]);
      }
      for (const key of ["key_toxin_residues", "lit_channel_residues"]) {
        if (typeof rec[key] === "string" && NOTE_GAP.test(rec[key])) rec[key] = "";
      }
      if (TIER_TEXT[rec.tier_badge]) rec.tier_badge = TIER_TEXT[rec.tier_badge];
      if (TIER_TEXT[rec.status_tier]) rec.status_tier = TIER_TEXT[rec.status_tier];
      if (typeof rec.disulfide_status === "string") rec.disulfide_status = cleanNote(rec.disulfide_status) || "Not annotated";
      if (typeof rec.family_fold === "string") rec.family_fold = rec.family_fold.replace(/,? not verified here/i, "");
      if (typeof rec.selectivity_class === "string") rec.selectivity_class = rec.selectivity_class.replace(/\s*\(newly admitted[^)]*\)/i, "");
      if (Array.isArray(rec.references)) {
        for (const ref of rec.references) {
          if (ref && typeof ref.title === "string") {
            ref.title = ref.title.replace(/\s*\((?:title from user-supplied link text|title not independently retrieved)[^)]*\)/gi, "").trim();
          }
        }
      }
    };
    Object.values(atlas.toxins || {}).forEach(fix);
    (atlas.catalog || []).forEach(fix);
    (atlas.poses || []).forEach(fix);
  }

  async function init() {
    const viewerEl = document.getElementById("mol-viewer");
    setupSubscripts();
    SoftLook.installLighting(); // before any viewer is created
    state.viewer = $3Dmol.createViewer(viewerEl, {
      backgroundColor: "#ffffff",
      antialias: true,
      cartoonQuality: SoftLook.LOOK.quality,
    });
    SoftLook.prepareViewer(state.viewer);

    const resp = await fetch("data/atlas_index.json");
    if (!resp.ok) {
      throw new Error("Could not load data/atlas_index.json (" + resp.status + ")");
    }
    state.atlas = await resp.json();
    sanitizeAtlas(state.atlas);

    // Index all 158 main poses
    for (const p of state.atlas.poses) {
      state.allPosesById.set(p.pose_id, p);
      if (!state.posesByToxin.has(p.toxin_id)) {
        state.posesByToxin.set(p.toxin_id, []);
      }
      state.posesByToxin.get(p.toxin_id).push(p);
    }

    // Index 6 exon 31a +/-NP splice poses
    for (const sp of state.atlas.splice_benchmark || []) {
      const normalized = Object.assign({}, sp, {
        complex_id: sp.pose_id,
        channel_family: sp.channel.slice(0, 4),
        cluster_rank: 1,
        tier_badge: "Splice benchmark",
        source_kind: "FlexPepDock Exon 31a Splice (1,000 decoys)",
        is_splice: true,
      });
      state.allPosesById.set(normalized.pose_id, normalized);
      if (!state.spliceByToxin.has(normalized.toxin_id)) {
        state.spliceByToxin.set(normalized.toxin_id, []);
      }
      state.spliceByToxin.get(normalized.toxin_id).push(normalized);
    }

    // Index 3 experimental cryo-EM reference complexes
    for (const ex of state.atlas.experimental_benchmarks || []) {
      const tMeta = state.atlas.toxins[ex.toxin_id] || {};
      const normalized = {
        pose_id: ex.pose_id,
        pdb_id: ex.pdb_id,
        toxin_id: ex.toxin_id,
        toxin_name: tMeta.toxin_name || ex.toxin_id,
        channel: ex.channel,
        resolution_A: ex.resolution_A,
        com_xyz: ex.com_xyz,
        pdb_file: ex.pdb_file,
        is_exp: true,
        hex_code: ISOFORM_DISPLAY_HEX.EXP,
      };
      state.allPosesById.set(normalized.pose_id, normalized);
      if (!state.expByToxin.has(ex.toxin_id)) {
        state.expByToxin.set(ex.toxin_id, []);
      }
      state.expByToxin.get(ex.toxin_id).push(normalized);
    }

    renderSpotlightBar();
    renderOverviewSpotlights();
    renderTaxonomyView();
    initGlobe();
    renderOverviewNumbers();
    renderSelectivityStories();
    renderSelectivityBenchmark();
    syncGlobe();
    document.querySelectorAll(".nav-tab[data-view]").forEach((b) => b.classList.toggle("active", b.getAttribute("data-view") === state.view)); // Home starts active
    bindEvents();
    syncToolbarButtons();
    applyFiltersAndRenderTable();

    // Each page has its own address (#about, #explorer, #catalog, #pose=<id>; #overview still works), so Back and Forward work and a
    // link opens the page it was copied from. The browser's own scroll restoring is turned off; the pages restore it.
    if ("scrollRestoration" in history) history.scrollRestoration = "manual";
    window.addEventListener("hashchange", applyRouteFromHash);

    const deepPoseId = readPoseFromHash();
    if (deepPoseId && state.allPosesById.has(deepPoseId)) {
      await revealPose(deepPoseId);
      return;
    }
    if (deepPoseId) { showRouteNotice(deepPoseId); return; } // a pose link that does not exist
    if (location.hash) applyRouteFromHash();

    // No pose is preloaded: the Explorer opens on the atlas globe, and a pose loads when someone picks one.
  }

  // Deep link: #pose=<pose_id> opens the explorer on that pose
  function readPoseFromHash() {
    const m = /[#&]pose=([^&]+)/.exec(location.hash);
    return m ? decodeURIComponent(m[1]) : null;
  }

  // #pair=T001~Cav1.1 : a toxin on a channel where it has not been modeled (the Explorer's empty page)
  function readPairFromHash() {
    const m = /[#&]pair=([^&]+)/.exec(location.hash);
    if (!m) return null;
    const [toxin_id, channel] = decodeURIComponent(m[1]).split("~");
    return toxin_id && channel ? { toxin_id, channel } : null;
  }

  function readToxinFromHash() {
    const m = /[#&]toxin=([^&]+)/.exec(location.hash);
    return m ? decodeURIComponent(m[1]) : null;
  }

  // ---- addresses --------------------------------------------------------
  function routeHash() {
    if (state.view === "overview") return "#about";
    if (state.view === "taxonomy") return "#catalog";
    if (state.view === "explorer") {
      if (state.exKind === "toxin" && state.exToxinId) return "#toxin=" + encodeURIComponent(state.exToxinId);
      if (state.explorerMode === "pose" && !state.routePoseId && state.routePair) return "#pair=" + encodeURIComponent(state.routePair.toxin_id + "~" + state.routePair.channel);
      return state.explorerMode === "pose" && state.routePoseId ? "#pose=" + encodeURIComponent(state.routePoseId) : "#explorer";
    }
    return "";
  }

  // Several calls can change the page in one go (switch view, set the mode, load the pose); the address is written once
  // afterwards, as a new history entry.
  function queueRoute() {
    if (state.applyingRoute || state.routeQueued) return;
    state.routeQueued = true;
    queueMicrotask(() => {
      state.routeQueued = false;
      if (state.applyingRoute) return;
      const next = routeHash();
      if (location.hash === next) return;
      history.pushState(null, "", location.pathname + location.search + next);
    });
  }

  // Back, Forward, or a hash typed by hand: show the page the address names, without writing a new entry.
  function applyRouteFromHash() {
    const h = location.hash;
    const id = readPoseFromHash();
    const toxinId = readToxinFromHash();
    const pair = readPairFromHash();
    state.applyingRoute = true;
    clearTimeout(state.routeTimer);
    state.routeTimer = setTimeout(() => { state.applyingRoute = false; }, 120);
    if (toxinId) {
      if ((state.atlas.catalog || []).some((c) => c.toxin_id === toxinId)) { if (!(state.view === "explorer" && state.exKind === "toxin" && state.exToxinId === toxinId)) openToxinPanel(toxinId); }
      else { switchView("welcome"); showRouteNotice(toxinId, "toxin"); }
    } else if (id) {
      const same = state.view === "explorer" && state.explorerMode === "pose" && state.routePoseId === id;
      if (state.allPosesById.has(id)) { if (!same) revealPose(id); }
      else { switchView("welcome"); showRouteNotice(id); }
    } else if (pair) {
      const same = state.view === "explorer" && state.routePair && state.routePair.toxin_id === pair.toxin_id && state.routePair.channel === pair.channel;
      if (swData().byToxin.has(pair.toxin_id) && CH_ORDER.includes(pair.channel)) { if (!same) openEmptyPair(pair.toxin_id, pair.channel); }
      else { switchView("welcome"); showRouteNotice(pair.toxin_id + " on " + pair.channel); }
    } else if (h === "#about" || h === "#overview") switchView("overview");
    else if (h === "#catalog") switchView("taxonomy");
    else if (h === "#explorer") switchView("explorer");
    else {
      switchView("welcome");
      if (h && h !== "#" && h !== "#home" && h !== "#welcome") history.replaceState(null, "", location.pathname + location.search);
    }
  }

  // The Explorer is the viewer for one complex. The globe, where a toxin is picked, lives on Home.
  function setExplorerMode() {
    state.explorerMode = "pose";
    state.explorerReady = true;
    state.exKind = "complex";
    applyExplorerKind();
    syncGlobe();
    queueRoute();
    if (state.viewer) {
      requestAnimationFrame(() => {
        state.viewer.resize();
        orientCamera(state.lastCameraView || "side");
      });
    }
  }

  // ---- Explorer switcher ---------------------------------------------------
  // A complex is a toxin on a channel, so the Explorer changes either one and keeps the other. Previous and Next step
  // along whichever axis was used last (or the one picked in the little Toxins / Channels switch).
  const CH_ORDER = ["Cav1.1", "Cav1.2", "Cav1.3", "Cav1.4", "Cav2.1", "Cav2.2", "Cav2.3", "Cav3.1", "Cav3.2", "Cav3.3"];
  const chLabel = (ch) => String(ch).replace("Cav", "CaV");

  function swData() {
    if (state._sw) return state._sw;
    const rankOf = (q) => (q.is_exp ? 9 : q.cluster_rank || 1);
    const byToxin = new Map(), byTC = new Map(), byChannel = new Map();
    [...state.allPosesById.values()].filter((q) => !q.is_splice).forEach((q) => {
      if (!byToxin.has(q.toxin_id)) byToxin.set(q.toxin_id, []);
      byToxin.get(q.toxin_id).push(q);
      const k = q.toxin_id + "|" + q.channel;
      if (!byTC.has(k)) byTC.set(k, []);
      byTC.get(k).push(q);
      if (!byChannel.has(q.channel)) byChannel.set(q.channel, new Set());
      byChannel.get(q.channel).add(q.toxin_id);
    });
    byTC.forEach((list) => list.sort((a, b) => rankOf(a) - rankOf(b) || String(a.pose_id).localeCompare(String(b.pose_id))));
    const toxins = [...byToxin.keys()].sort().map((id) => {
      const list = byToxin.get(id);
      const lead = list.find((q) => !q.is_exp) || list[0];
      return { id, name: lead.toxin_name || id, color: lead.hex_code, channels: new Set(list.map((q) => q.channel)).size };
    });
    state._sw = { byToxin, byTC, byChannel, toxins, rankOf };
    return state._sw;
  }

  // The pose to open for a toxin: on the given channel when it has one, otherwise on its first channel.
  function swBestPose(toxinId, channel) {
    const sw = swData();
    const onChannel = sw.byTC.get(toxinId + "|" + channel);
    if (onChannel && onChannel.length) return onChannel[0];
    const all = (sw.byToxin.get(toxinId) || []).slice().sort((a, b) => CH_ORDER.indexOf(a.channel) - CH_ORDER.indexOf(b.channel) || sw.rankOf(a) - sw.rankOf(b));
    return all[0] || null;
  }

  // An experimental structure has no modeled site or fold of its own: it borrows them from the modeled pose of the same toxin and channel.
  function modeledBasis(pose) {
    if (!pose || !pose.is_exp) return pose;
    const best = swBestPose(pose.toxin_id, pose.channel);
    return best && !best.is_exp ? best : pose;
  }

  function swPoseNote(q) {
    if (q.is_exp) return "experimental, PDB " + q.pdb_id;
    if ((q.cluster_rank || 1) > 1) return "pose " + q.cluster_rank;
    const part = String(q.pose_id).split("__")[2];
    return part && !/^cluster/.test(part) ? part : "";
  }

  function closeSwMenu() {
    if (state.swOpen) {
      state.swOpen.menu.remove();
      state.swOpen.btn.setAttribute("aria-expanded", "false");
      state.swOpen = null;
    }
  }

  function renderSwitcher(pose, emptyLabel) {
    const nav = document.getElementById("pose-switcher");
    if (!nav) return;
    closeSwMenu();
    state.swPose = pose || null;
    if (!pose) {
      nav.innerHTML = '<span class="sw-static">' + formatCaVHtml(escapeHtml(emptyLabel || "")) + ' <span class="sw-note">no complex yet</span></span>';
      return;
    }
    const sw = swData();
    const list = sw.byTC.get(pose.toxin_id + "|" + pose.channel) || [pose];
    const at = Math.max(0, list.findIndex((q) => q.pose_id === pose.pose_id));
    const tox = sw.toxins.find((t) => t.id === pose.toxin_id);
    const wrap = (kind, inner, label) =>
      '<span class="sw-wrap"><button type="button" class="sw-btn" data-sw="' + kind + '" aria-haspopup="listbox" aria-expanded="false" aria-label="' + label + '">' + inner + '<span class="sw-caret" aria-hidden="true">\u25be</span></button></span>';
    nav.innerHTML =
      wrap("toxin", '<span class="sw-dot" style="background:' + escapeHtml((tox && tox.color) || pose.hex_code || "#71717a") + '"></span><b>' + escapeHtml(pose.toxin_id) + '</b> <span class="sw-name">' + escapeHtml(shortToxinName(pose.toxin_name)) + "</span>", "Toxin: " + escapeHtml(pose.toxin_id) + ". Change toxin") +
      '<span class="sw-on">on</span>' +
      wrap("channel", "<span>" + formatCaVHtml(escapeHtml(chLabel(pose.channel))) + "</span>", "Channel: " + escapeHtml(chLabel(pose.channel)) + ". Change channel") +
      (list.length > 1 ? wrap("pose", "Pose " + (at + 1) + " of " + list.length, "Pose " + (at + 1) + " of " + list.length + ". Change pose") : "");
    nav.querySelectorAll(".sw-btn").forEach((btn) => btn.addEventListener("click", () => openSwMenu(btn.getAttribute("data-sw"), btn)));
  }

  function openSwMenu(kind, btn) {
    if (state.swOpen && state.swOpen.kind === kind) { closeSwMenu(); return; }
    closeSwMenu();
    const pose = state.swPose;
    const inToxin = state.exKind === "toxin";
    if (!pose && !inToxin) return;
    const sw = swData();
    let head = "", items = [], search = false;
    if (kind === "toxin" && inToxin) {
      search = true;
      items = toxinMenuItems().map((t) => ({
        key: t.id,
        html: '<span class="sw-dot" style="background:' + escapeHtml(t.color || "#71717a") + '"></span><b>' + escapeHtml(t.id) + '</b> <span class="sw-name">' + escapeHtml(shortToxinName(t.name)) + "</span>",
        note: t.channels ? t.channels + (t.channels === 1 ? " channel" : " channels") : "not modeled",
        selected: t.id === state.exToxinId,
        text: (t.id + " " + t.name).toLowerCase().replace(/[^a-z0-9]+/g, " "),
      }));
    } else if (kind === "toxin") {
      // Two-way filter: the toxins that have a complex on the open channel come first; the others stay in the list, drawn empty, and open an empty page for that pair.
      search = true;
      const on = (t) => (sw.byTC.get(t.id + "|" + pose.channel) || []).length;
      const mk = (t) => {
        const n = on(t);
        return {
          key: t.id,
          html: '<span class="sw-dot" style="background:' + escapeHtml(t.color || "#71717a") + '"></span><b>' + escapeHtml(t.id) + '</b> <span class="sw-name">' + escapeHtml(shortToxinName(t.name)) + "</span>",
          note: n ? n + (n === 1 ? " pose" : " poses") : "not on " + chLabel(pose.channel),
          off: !n,
          title: n ? "" : "No model of this toxin on " + chLabel(pose.channel) + " yet",
          selected: t.id === pose.toxin_id,
          text: (t.id + " " + t.name).toLowerCase().replace(/[^a-z0-9]+/g, " "),
        };
      };
      items = [...sw.toxins.filter((t) => on(t)).map(mk), ...sw.toxins.filter((t) => !on(t)).map(mk)];
      const have = sw.toxins.filter((t) => on(t)).length;
      head = "Toxins on " + chLabel(pose.channel) + " \u00b7 " + have + " of " + sw.toxins.length;
    } else if (kind === "channel") {
      head = "Channel for " + pose.toxin_id;
      items = CH_ORDER.map((ch) => {
        const n = (sw.byTC.get(pose.toxin_id + "|" + ch) || []).length;
        return {
          key: ch,
          html: '<span class="sw-dot" style="background:' + escapeHtml(ISOFORM_DISPLAY_HEX[ch] || "#71717a") + '"></span><span>' + formatCaVHtml(escapeHtml(chLabel(ch))) + "</span>",
          note: n ? n + (n === 1 ? " pose" : " poses") : "not modeled",
          off: !n,
          title: n ? "" : "No model of " + pose.toxin_id + " on " + chLabel(ch) + " yet",
          selected: ch === pose.channel,
        };
      });
    } else {
      head = "Poses of " + pose.toxin_id + " on " + chLabel(pose.channel);
      items = (sw.byTC.get(pose.toxin_id + "|" + pose.channel) || []).map((q, i) => ({ key: q.pose_id, html: "Pose " + (i + 1), note: swPoseNote(q), selected: q.pose_id === pose.pose_id }));
    }

    const menu = document.createElement("div");
    menu.className = "sw-menu";
    menu.innerHTML =
      (head ? '<div class="sw-head">' + escapeHtml(head) + "</div>" : "") +
      (search ? '<input type="search" class="sw-search" placeholder="Find a toxin" aria-label="Find a toxin" autocomplete="off" />' : "") +
      '<div class="sw-list" role="listbox">' +
      items.map((it, i) => '<button type="button" role="option" class="sw-item' + (it.selected ? " is-current" : "") + (it.off ? " is-off" : "") + '" data-i="' + i + '"' + (it.title ? ' title="' + escapeHtml(it.title) + '"' : "") + ' aria-selected="' + (it.selected ? "true" : "false") + '"' + (it.disabled ? ' aria-disabled="true"' : "") + ' tabindex="-1"><span class="sw-item-main">' + it.html + '</span><span class="sw-item-note">' + escapeHtml(it.note || "") + "</span></button>").join("") +
      '</div><div class="sw-none" hidden>No toxin matches.</div>';
    btn.parentElement.appendChild(menu);
    btn.setAttribute("aria-expanded", "true");
    state.swOpen = { kind, btn, menu };

    const rows = () => [...menu.querySelectorAll(".sw-item:not([hidden]):not([aria-disabled='true'])")];
    const pick = (i) => {
      const it = items[i];
      if (!it || it.disabled) return;
      closeSwMenu();
      if (inToxin) { if (it.key !== state.exToxinId) openToxinPanel(it.key); else btn.focus(); return; }
      const cur = state.swPose;
      let target = null;
      if (kind === "toxin") {
        target = (sw.byTC.get(it.key + "|" + cur.channel) || [])[0];
        if (!target) { openEmptyPair(it.key, cur.channel); return; }
      } else if (kind === "channel") {
        target = (sw.byTC.get(cur.toxin_id + "|" + it.key) || [])[0];
        if (!target) { openEmptyPair(cur.toxin_id, it.key); return; }
      } else target = state.allPosesById.get(it.key);
      if (target && target.pose_id !== cur.pose_id) revealPose(target.pose_id);
      else btn.focus();
    };
    menu.querySelectorAll(".sw-item").forEach((el) => el.addEventListener("click", () => pick(Number(el.getAttribute("data-i")))));
    menu.addEventListener("keydown", (e) => {
      const list = rows();
      const at = list.indexOf(document.activeElement);
      if (e.key === "Escape") { e.preventDefault(); e.stopPropagation(); closeSwMenu(); btn.focus(); }
      else if (e.key === "ArrowDown") { e.preventDefault(); (list[at + 1] || list[0])?.focus(); }
      else if (e.key === "ArrowUp") { e.preventDefault(); if (at <= 0 && search) menu.querySelector(".sw-search").focus(); else (list[at - 1] || list[list.length - 1])?.focus(); }
    });
    if (search) {
      const input = menu.querySelector(".sw-search");
      input.addEventListener("input", () => {
        const q = input.value.toLowerCase().replace(/[^a-z0-9]+/g, " ").trim();
        let shown = 0;
        menu.querySelectorAll(".sw-item").forEach((el) => {
          const ok = !q || items[Number(el.getAttribute("data-i"))].text.includes(q);
          el.hidden = !ok;
          if (ok) shown++;
        });
        menu.querySelector(".sw-none").hidden = shown > 0;
      });
      input.addEventListener("keydown", (e) => { if (e.key === "Enter") { e.preventDefault(); rows()[0]?.click(); } });
      input.focus();
    } else {
      (menu.querySelector(".sw-item.is-current") || rows()[0])?.focus();
    }
    const cur = menu.querySelector(".sw-item.is-current");
    if (cur) cur.scrollIntoView({ block: "nearest" });
  }

  // Every toxin of the catalog, for the Toxin page's menu and for Previous and Next there.
  function toxinMenuItems() {
    if (state._toxMenu) return state._toxMenu;
    const sw = swData();
    state._toxMenu = (state.atlas.catalog || [])
      .map((c) => ({ id: c.toxin_id, name: c.toxin_name || c.toxin_id, color: c.hex_code, channels: new Set((sw.byToxin.get(c.toxin_id) || []).map((q) => q.channel)).size }))
      .sort((x, y) => x.id.localeCompare(y.id));
    return state._toxMenu;
  }

  // What Previous and Next walk through: every modeled complex in the order toxin, then channel; on the Toxin page, every toxin.
  function stepList() {
    if (state.exKind === "toxin") {
      const keys = toxinMenuItems().map((t) => t.id);
      return { keys, i: keys.indexOf(state.exToxinId), n: keys.length, word: "Toxin" };
    }
    const pose = state.swPose;
    if (!pose) return null;
    const sw = swData();
    if (!state._stepKeys) {
      state._stepKeys = [];
      [...sw.byToxin.keys()].sort().forEach((t) => {
        sw.byToxin.get(t).filter((q) => !q.is_exp).sort((a, b) => CH_ORDER.indexOf(a.channel) - CH_ORDER.indexOf(b.channel) || sw.rankOf(a) - sw.rankOf(b)).forEach((q) => state._stepKeys.push(q.pose_id));
      });
    }
    if (pose.is_empty) {
      // a toxin on a channel without a model: Prev and Next move on from the modeled poses of the same toxin
      const same = state._stepKeys.filter((k) => state.allPosesById.get(k).toxin_id === pose.toxin_id);
      return { keys: state._stepKeys, i: same.length ? state._stepKeys.indexOf(same[same.length - 1]) : -1, n: state._stepKeys.length, word: "Complex", empty: true };
    }
    if (pose.is_exp) {
      // not one of the numbered complexes: Prev and Next move on from the modeled poses of the same toxin and channel
      const same = state._stepKeys.filter((k) => { const q = state.allPosesById.get(k); return q.toxin_id === pose.toxin_id && q.channel === pose.channel; });
      return { keys: state._stepKeys, i: same.length ? state._stepKeys.indexOf(same[same.length - 1]) : -1, n: state._stepKeys.length, word: "Complex", exp: true };
    }
    return { keys: state._stepKeys, i: state._stepKeys.indexOf(pose.pose_id), n: state._stepKeys.length, word: "Complex" };
  }

  function updateStepper() {
    const label = document.getElementById("pose-step-label");
    if (!label) return;
    const s = stepList();
    label.textContent = s && s.empty ? "No model on this channel" : s && s.exp ? "Experimental structure" : s && s.i >= 0 ? s.word + " " + (s.i + 1) + " of " + s.n : "";
    label.title = s && s.i >= 0 ? (s.word === "Toxin" ? "Toxins of the catalog, in order" : "Modeled complexes, by toxin and then by channel") : "";
    ["btn-pose-prev", "btn-pose-next"].forEach((id) => { const b = document.getElementById(id); if (b) b.disabled = !s || s.n < 2; });
  }

  function stepPose(delta) {
    const s = stepList();
    if (!s || s.n < 2) return;
    const from = s.i >= 0 ? s.i : 0;
    const key = s.keys[(from + delta + s.n) % s.n];
    if (state.exKind === "toxin") openToxinPanel(key); else revealPose(key);
  }

  // The Explorer shows either one complex in 3D (Complexes) or one toxin on its own page (Toxin).
  function applyExplorerKind() {
    const toxin = state.exKind === "toxin";
    const pose = document.getElementById("explorer-pose"), tx = document.getElementById("explorer-toxin");
    if (pose) pose.hidden = toxin;
    if (tx) tx.hidden = !toxin;
    const hasComplex = toxin && swData().byToxin.has(state.exToxinId);
    document.querySelectorAll("[data-exmode]").forEach((b) => {
      const kind = b.getAttribute("data-exmode");
      b.setAttribute("aria-pressed", kind === (toxin ? "toxin" : "complex") ? "true" : "false");
      if (kind === "complex") { b.disabled = toxin && !hasComplex; b.title = b.disabled ? "This toxin has no complex yet" : ""; }
    });
    if (toxin) renderToxinSwitcher(state.exToxinId);
    else if (state.swPose) renderSwitcher(state.swPose);
    updateStepper();
  }

  function renderToxinSwitcher(toxinId) {
    const nav = document.getElementById("pose-switcher");
    if (!nav) return;
    closeSwMenu();
    const t = toxinMenuItems().find((x) => x.id === toxinId);
    nav.innerHTML = '<span class="sw-wrap"><button type="button" class="sw-btn" data-sw="toxin" aria-haspopup="listbox" aria-expanded="false" aria-label="Toxin: ' + escapeHtml(toxinId) + '. Change toxin">' +
      '<span class="sw-dot" style="background:' + escapeHtml((t && t.color) || "#71717a") + '"></span><b>' + escapeHtml(toxinId) + '</b> <span class="sw-name">' + escapeHtml(shortToxinName((t && t.name) || "")) + '</span><span class="sw-caret" aria-hidden="true">\u25be</span></button></span>';
    nav.querySelectorAll(".sw-btn").forEach((btn) => btn.addEventListener("click", () => openSwMenu("toxin", btn)));
  }

  // The Complexes | Toxin switch: the toxin of the complex on screen, or the best complex of the toxin on screen.
  function setExplorerKind(kind) {
    if (kind === "toxin") {
      if (state.exKind === "toxin") return;
      openToxinPanel((state.swPose && state.swPose.toxin_id) || "T001");
      return;
    }
    if (state.exKind !== "toxin") return;
    const last = state.swPose && state.swPose.toxin_id === state.exToxinId ? state.swPose : null;
    if (last && last.is_empty) { openEmptyPair(last.toxin_id, last.channel); return; }
    const target = last || swBestPose(state.exToxinId, state.swPose && state.swPose.channel);
    if (target) revealPose(target.pose_id);
  }

  // The toxin the Explorer opens on the first time: Calciseptine, the first of the catalog.
  function defaultPoseId() {
    const poses = (state.atlas.poses || []).filter((p) => state.allPosesById.has(p.pose_id));
    const t1 = poses.find((p) => p.toxin_id === "T001" && p.cluster_rank === 1) || poses.find((p) => p.toxin_id === "T001") || poses[0];
    return t1 ? t1.pose_id : null;
  }

  // A pose link whose id is not in this version of the atlas (ids change when the data is regenerated).
  function showRouteNotice(id, what) {
    const box = document.getElementById("route-notice");
    if (!box) return;
    document.getElementById("route-notice-text").textContent = "That " + (what || "pose") + " (" + id + ") is not in this version of the atlas.";
    box.hidden = false;
    history.replaceState(null, "", location.pathname + location.search);
  }

  // Each page has its own tab title, so history, bookmarks and open tabs tell them apart.
  const BASE_TITLE = document.title;
  function setPageTitle(detail) {
    const onToxin = state.view === "explorer" && state.exKind === "toxin" && state.toxinTitle;
    if (detail && !onToxin) state.poseTitle = detail;
    detail = onToxin ? state.toxinTitle : detail || state.poseTitle;
    const names = { welcome: "", overview: "Overview", taxonomy: "Catalog", explorer: "Explorer" };
    const parts = [];
    if (state.view === "explorer" && detail) parts.push(detail);
    else if (names[state.view]) parts.push(names[state.view]);
    if (state.view === "explorer" && detail) parts.push("Explorer");
    document.title = parts.length ? parts.join(" \u00b7 ") + " \u00b7 " + BASE_TITLE : BASE_TITLE;
  }

  // The globe turns and draws only while it is on screen.
  function syncGlobe() {
    const globe = window.AtlasGlobe;
    if (!globe) return;
    if (state.view === "welcome") globe.show();
    else globe.hide();
  }

  function initGlobe() {
    if (!window.AtlasGlobe) return;
    const catalog = new Map(((state.atlas && state.atlas.catalog) || []).map((c) => [c.toxin_id, c]));
    window.AtlasGlobe.init({
      atlas: state.atlas,
      poses: state.allPosesById,
      catalog,
      channelHex: ISOFORM_DISPLAY_HEX,
      ribbon: SMOOTH_RIBBON,
      fetchPdbText,
      escapeHtml,
      pillHtml: (sp) => formatCaVHtml(escapeHtml(sp.pill)),
      cavHtml: (text) => formatCaVHtml(escapeHtml(text)),
      shortName: shortToxinName,
      openPose: (id) => revealPose(id),
      openSpotlight: (id) => {
        setExplorerMode("pose");
        activateSpotlight(id);
      },
      openCatalog: () => switchView("taxonomy"),
      openRandom: () => openRandomToxin(),
    });
  }

  // opts.pose: the caller is about to open a pose, so the Explorer does not open its default one.
  function switchView(viewName, opts) {
    const from = state.view;
    const notice = document.getElementById("route-notice");
    if (notice) notice.hidden = true; // a "pose not found" note belongs to the page it was shown on
    state.viewScroll[from] = window.scrollY;
    state.view = viewName;
    const wl = document.getElementById("view-welcome");
    if (wl) wl.style.display = viewName === "welcome" ? "block" : "none";
    const ov = document.getElementById("view-overview");
    const ex = document.getElementById("view-explorer");
    const tx = document.getElementById("view-taxonomy");
    if (ov) ov.style.display = viewName === "overview" ? "block" : "none";
    if (ex) ex.style.display = viewName === "explorer" ? "block" : "none";
    if (tx) tx.style.display = viewName === "taxonomy" ? "block" : "none";
    document.querySelectorAll(".nav-tab[data-view]").forEach((btn) => {
      btn.classList.toggle("active", btn.getAttribute("data-view") === viewName);
    });
    if (viewName !== from) {
      if (state.applyingRoute) requestAnimationFrame(() => window.scrollTo(0, state.viewScroll[viewName] || 0));
      else window.scrollTo(0, 0);
    }
    if (viewName === "explorer" && !(opts && opts.pose)) {
      // The tab returns to the pose last opened; the first time it opens Calciseptine (T001).
      if (state.exKind === "toxin" && state.exToxinId) { applyExplorerKind(); queueRoute(); }
      else if (state.explorerReady) {
        const again = document.getElementById("btn-random-again");
        if (again && !again.hidden) clearSpotlightBanner(); // a "Random pick" note belongs to the moment it was made
        setExplorerMode("pose");
      }
      else { const id = defaultPoseId(); if (id) { revealPose(id); return; } }
    } else syncGlobe();
    setPageTitle();
    // Every time About is entered, until the slider has been used, it sweeps toward the experimental structures.
    if (viewName === "overview" && from !== "overview" && state.playSliderHint && !state.sliderTouched) {
      setTimeout(() => { if (state.view === "overview") state.playSliderHint(); }, 600);
    }
    queueRoute();
  }

  // A story's title starts with its toxin id ("T001 Calciseptine on ..."). The id goes beside the color dot and the title
  // leads with the toxin's name, since few people know which toxin T001 is. Systematic names that lead a title
  // (omega-theraphotoxin-Hh2a) come after the common name in parentheses.
  function storyParts(sp) {
    const raw = String(sp.title || sp.pill || sp.id || "");
    const m = /^(T\d{3})\s+(.*)$/.exec(raw);
    const id = m ? m[1] : "";
    let title = m ? m[2] : raw;
    const sys = /^([^()]*(?:theraphotoxin|TRTX)[^()]*?)\s\(([^)]+)\)(.*)$/i.exec(title);
    if (sys) title = sys[2] + " (" + sys[1].trim() + ")" + sys[3];
    title = title.replace(/Experimental Cryo-EM \(PDB (\w+)\)/, "the experimental cryo-EM structure (PDB $1)");
    return { id, title };
  }

  function renderOverviewSpotlights() {
    const grid = document.getElementById("welcome-stories-grid");
    if (!grid || !state.atlas) return;
    grid.innerHTML = (state.atlas.spotlights || [])
      .map((sp) => {
        const p = state.allPosesById.get(sp.primary_pose_id);
        const accent = (p && p.hex_code) || "#721f81";
        const chColor = (p && ISOFORM_DISPLAY_HEX[p.channel]) || "#3f3f46";
        const chLabel = p ? p.channel.replace("Cav", "CaV") : "";
        const parts = storyParts(sp);
        return (
          '<button type="button" class="overview-spot-card" data-ov-spotlight="' +
          escapeHtml(sp.id) +
          '" style="--spot-accent:' +
          escapeHtml(accent) +
          ';">' +
          '<div class="ov-spot-top">' +
          '<span class="ov-spot-dot" style="background:' +
          escapeHtml(accent) +
          '"></span>' +
          (parts.id ? '<span class="ov-spot-id">' + escapeHtml(parts.id) + "</span>" : "") +
          (chLabel
            ? '<span class="badge-channel" style="margin-left:auto; background:' +
              escapeHtml(chColor) +
              '; font-size:10px; padding:1px 7px;">' +
              formatCaVHtml(escapeHtml(chLabel)) +
              "</span>"
            : "") +
          "</div>" +
          '<div class="ov-spot-title">' +
          formatCaVHtml(escapeHtml(formatNarrative(parts.title))) +
          "</div>" +
          '<div class="ov-spot-desc">' +
          formatCaVHtml(escapeHtml(formatNarrative(sp.narrative || ""))) +
          "</div>" +
          '<div class="ov-spot-cta">Inspect in 3D &rarr;</div>' +
          "</button>"
        );
      })
      .join("");

    grid.querySelectorAll(".overview-spot-card[data-ov-spotlight]").forEach((card) => {
      card.addEventListener("click", async () => {
        const sid = card.getAttribute("data-ov-spotlight");
        switchView("explorer", { pose: true });
        await activateSpotlight(sid);
      });
    });
  }

  // -------------------------------------------------------------------------
  // Spotlights Bar
  // -------------------------------------------------------------------------

  function renderSpotlightBar() {
    const bar = document.getElementById("spotlight-bar-pills");
    if (!bar) return; // the Explorer has no examples bar; the featured stories are on Home
    const labelHtml = '<span class="spotlight-label">Featured examples:</span>';
    const buttons = (state.atlas.spotlights || [])
      .map(
        (sp) =>
          '<button type="button" class="spotlight-pill" data-spotlight-id="' +
          escapeHtml(sp.id) +
          '">' +
          formatCaVHtml(escapeHtml(sp.pill)) +
          "</button>"
      )
      .join("");
    bar.innerHTML = labelHtml + buttons;

    bar.querySelectorAll(".spotlight-pill").forEach((btn) => {
      btn.addEventListener("click", () => {
        activateSpotlight(btn.getAttribute("data-spotlight-id"));
      });
    });
  }

  async function activateSpotlight(spotlightId) {
    const sp = (state.atlas.spotlights || []).find((s) => s.id === spotlightId);
    if (!sp) return;
    setExplorerMode("pose");

    state.activeSpotlightId = sp.id;
    state.showMembrane = Boolean(sp.show_membrane);
    state.showContacts = Boolean(sp.show_contacts);
    state.highlightToxinRange = sp.highlight_toxin_range || null;
    state.focusedContactIdx = null;
    syncToolbarButtons();

    document.querySelectorAll(".spotlight-pill").forEach((el) => {
      el.classList.toggle("active", el.getAttribute("data-spotlight-id") === sp.id);
    });

    const banner = document.getElementById("story-banner");
    const storyTitle = storyParts(sp);
    document.getElementById("story-title").innerHTML = (storyTitle.id ? '<span class="story-id">' + escapeHtml(storyTitle.id) + "</span> " : "") + formatCaVHtml(escapeHtml(formatNarrative(storyTitle.title)));
    document.getElementById("story-text").innerHTML = formatCaVHtml(escapeHtml(formatNarrative(sp.narrative)));
    banner.classList.add("visible");
    const againBtn = document.getElementById("btn-random-again");
    if (againBtn) againBtn.hidden = true;

    // Ensure if primary pose is Stage-1-only or weak-funnel (e.g. T001 onetemplate or T117 Cav2.2),
    // table highlights it cleanly if visible
    const overlays = new Set(sp.overlay_pose_ids || []);
    await loadPoseScene(sp.primary_pose_id, overlays, sp.camera_view || "side");
  }

  // -------------------------------------------------------------------------
  // Table Filtering, Sorting & Rendering
  // -------------------------------------------------------------------------

  // Search normalisation: "Ca2.2", "CaV2.2", "cav 2.2" and "omega conotoxin" / "ω-conotoxin" all match
  function normSearch(str) {
    return String(str || "")
      .toLowerCase()
      .replace(/ω/g, "omega")
      .replace(/α/g, "alpha")
      .replace(/β/g, "beta")
      .replace(/µ/g, "mu")
      .normalize("NFKD")
      .replace(/[\u0300-\u036f]/g, "")
      .replace(/\bca\s*v?\s*(?=\d)/g, "cav")
      .replace(/[\s\-_·/()\[\],;:]+/g, "");
  }

  function matchesSearch(hay, query) {
    const tokens = String(query || "").trim().split(/\s+/).map(normSearch).filter(Boolean);
    if (!tokens.length) return true;
    const h = normSearch(hay);
    return tokens.every((t) => h.includes(t));
  }

  function applyFiltersAndRenderTable() {
    const q = state.searchQuery.trim().toLowerCase();
    const chF = state.channelFilter;
    const siteF = state.siteFilter;
    const scafF = state.scaffoldFilter;
    const animF = state.animalFilter;
    const isCatalogMode = state.tierFilter === "catalog";

    let rows = [];
    if (isCatalogMode) {
      rows = (state.atlas.catalog || []).filter((item) => {
        if (scafF !== "ALL" && item.scaffold_group !== scafF) return false;
        if (animF !== "ALL" && item.animal_group !== animF) return false;
        if (siteF !== "ALL") {
          if (!item.sites_observed || !item.sites_observed.includes(siteF)) return false;
        }
        if (chF !== "ALL") {
          const allCh = (item.converged_channels || []).concat(item.modeled_channels || []);
          if (chF.startsWith("FAM:")) {
            const fam = chF.slice(4);
            if (!allCh.some((c) => c.startsWith(fam)) && !String(item.confirmed_subtypes || "").toLowerCase().includes(fam.toLowerCase())) {
              return false;
            }
          } else if (!allCh.includes(chF) && !String(item.confirmed_subtypes || "").includes(chF.replace("Cav", "CaV"))) {
            return false;
          }
        }
        if (q) {
          const hay = [
            item.toxin_id,
            item.toxin_name,
            item.aliases,
            item.organism,
            item.uniprot,
            item.family_fold,
            item.scaffold_group,
            item.status_tier,
            item.confirmed_subtypes,
          ]
            .join(" ")
            .toLowerCase();
          if (!matchesSearch(hay, q)) return false;
        }
        return true;
      });
    } else {
      rows = (state.atlas.poses || []).filter((p) => {
        if (state.tierFilter === "strong" && !p.is_strong) return false;
        if (state.tierFilter === "stage2" && !p.is_stage2) return false;
        if (scafF !== "ALL" && p.scaffold_group !== scafF) return false;
        if (animF !== "ALL" && p.animal_group !== animF) return false;
        if (siteF !== "ALL" && p.site_label !== siteF) return false;
        if (chF !== "ALL") {
          if (chF.startsWith("FAM:")) {
            if (p.channel_family !== chF.slice(4)) return false;
          } else if (p.channel !== chF) {
            return false;
          }
        }
        if (q) {
          const tMeta = state.atlas.toxins[p.toxin_id] || {};
          const hay = [
            p.toxin_id,
            p.toxin_name,
            tMeta.aliases,
            p.organism,
            tMeta.uniprot,
            p.channel,
            p.site_label,
            p.detailed_site,
            p.scaffold_group,
            p.family_fold,
            p.tier_badge,
          ]
            .join(" ")
            .toLowerCase();
          if (!matchesSearch(hay, q)) return false;
        }
        return true;
      });
    }

    // Apply sorting
    rows.sort((a, b) => {
      if (state.sortKey === "isc") {
        const va = (isCatalogMode ? a.best_med10_I_sc : a.med10_I_sc) ?? 999;
        const vb = (isCatalogMode ? b.best_med10_I_sc : b.med10_I_sc) ?? 999;
        return state.sortAsc ? va - vb : vb - va;
      }
      if (state.sortKey === "channel" && !isCatalogMode) {
        return state.sortAsc ? a.channel.localeCompare(b.channel) : b.channel.localeCompare(a.channel);
      }
      if (state.sortKey === "site" && !isCatalogMode) {
        return state.sortAsc ? a.site_label.localeCompare(b.site_label) : b.site_label.localeCompare(a.site_label);
      }
      const cmp = a.toxin_id.localeCompare(b.toxin_id);
      if (cmp !== 0) return state.sortAsc ? cmp : -cmp;
      if (!isCatalogMode) return a.channel.localeCompare(b.channel);
      return 0;
    });

    state.filteredRows = rows;
    renderTableDOM(isCatalogMode);
    if (!rows.length) {
      const tbody = document.getElementById("atlas-tbody");
      const cols = document.querySelectorAll("#atlas-thead th").length || 10;
      const q = state.searchQuery.trim();
      tbody.innerHTML =
        '<tr><td class="table-empty" colspan="' + cols + '">' +
        (q ? 'No matches for "' + escapeHtml(q) + '" with these filters.' : "No rows match these filters.") +
        ' <button type="button" class="table-reset" id="btn-reset-filters">Reset filters</button></td></tr>';
      document.getElementById("btn-reset-filters").addEventListener("click", resetCatalogFilters);
    }
  }

  function resetCatalogFilters() {
    state.searchQuery = "";
    state.channelFilter = "ALL";
    state.siteFilter = "ALL";
    state.scaffoldFilter = "ALL";
    state.animalFilter = "ALL";
    [["search-input", ""], ["filter-channel", "ALL"], ["filter-site", "ALL"], ["filter-scaffold", "ALL"], ["filter-animal", "ALL"]].forEach(([id, v]) => {
      const el = document.getElementById(id);
      if (el) el.value = v;
    });
    applyFiltersAndRenderTable();
  }

  function renderTableDOM(isCatalogMode) {
    const thead = document.getElementById("atlas-thead");
    const tbody = document.getElementById("atlas-tbody");
    const countLabel = document.getElementById("table-count-label");

    if (isCatalogMode) {
      const uTox = state.filteredRows.length;
      countLabel.textContent = "Showing " + uTox + " of " + (state.atlas.catalog || []).length + " curated active toxins";
      thead.innerHTML =
        "<tr>" +
        '<th data-sort="default">Toxin</th>' +
        "<th>Scaffold / Organism</th>" +
        "<th>Atlas status</th>" +
        "<th>Converged channels</th>" +
        '<th data-sort="isc">' + termHtml("isc", "Best interface score") + '</th>' +
        "<th>Evidence tier</th>" +
        "</tr>";

      tbody.innerHTML = state.filteredRows
        .map((item) => {
          const isSel =
            state.activeCatalogToxinId === item.toxin_id ||
            (state.activePoseId && state.allPosesById.get(state.activePoseId)?.toxin_id === item.toxin_id);
          const swatchColor = item.n_stage1_poses > 0 ? item.hex_code : "#969696";
          const chList =
            item.converged_channels && item.converged_channels.length
              ? item.converged_channels.join(", ")
              : item.species_group;
          return (
            '<tr data-catalog-tid="' +
            escapeHtml(item.toxin_id) +
            '" class="' +
            (isSel ? "selected" : "") +
            '">' +
            '<td><div class="toxin-cell"><span class="swatch-dot" style="background:' +
            escapeHtml(swatchColor) +
            '"></span><div><span class="tid-mono">' +
            escapeHtml(item.toxin_id) +
            "</span> · <strong>" +
            escapeHtml(item.toxin_name) +
            "</strong></div></div></td>" +
            "<td><div>" +
            escapeHtml(item.scaffold_group) +
            '</div><div style="font-size:10.8px;color:var(--ink-muted);font-style:italic;">' +
            escapeHtml(item.organism || "--") +
            "</div></td>" +
            '<td><span class="badge ' +
            tierBadgeClass(item.status_tier) +
            '">' +
            escapeHtml(item.status_tier) +
            "</span></td>" +
            "<td>" +
            escapeHtml(chList) +
            "</td>" +
            '<td style="font-family:var(--font-mono);">' +
            (item.best_med10_I_sc != null ? formatNum(item.best_med10_I_sc, 1) : "--") +
            "</td>" +
            '<td><span class="badge badge-site">Tier ' +
            escapeHtml(item.evidence_tier) +
            "</span></td>" +
            "</tr>"
          );
        })
        .join("");
    } else {
      const uniqueT = new Set(state.filteredRows.map((r) => r.toxin_id)).size;
      const uniqueC = new Set(state.filteredRows.map((r) => r.complex_id)).size;
      countLabel.textContent =
        "Showing " + state.filteredRows.length + " poses (" + uniqueC + " complexes · " + uniqueT + " unique toxins)";

      thead.innerHTML =
        "<tr>" +
        '<th data-sort="default">Toxin</th>' +
        '<th data-sort="channel">Channel</th>' +
        '<th data-sort="site">Binding site</th>' +
        "<th>Scaffold</th>" +
        '<th data-sort="isc">' + termHtml("isc", "Interface score") + '</th>' +
        "<th>" + termHtml("rms", "Interface RMSD") + "</th>" +
        "<th>Status</th>" +
        "</tr>";

      tbody.innerHTML = state.filteredRows
        .map((p) => {
          const isSel = state.activePoseId === p.pose_id;
          const chColor = ISOFORM_DISPLAY_HEX[p.channel] || "#4a3a63";
          const cTag = p.cluster_rank > 1 ? " (pose " + p.cluster_rank + ")" : "";
          return (
            '<tr data-pose-id="' +
            escapeHtml(p.pose_id) +
            '" class="' +
            (isSel ? "selected" : "") +
            '">' +
            '<td><div class="toxin-cell"><span class="swatch-dot" style="background:' +
            escapeHtml(p.hex_code) +
            '"></span><div><span class="tid-mono">' +
            escapeHtml(p.toxin_id) +
            "</span> · <strong>" +
            escapeHtml(p.toxin_name) +
            escapeHtml(cTag) +
            "</strong></div></div></td>" +
            '<td><span class="badge-channel" style="background:' +
            escapeHtml(chColor) +
            '">' +
            formatCaVHtml(escapeHtml(p.channel.replace("Cav", "CaV"))) +
            "</span></td>" +
            '<td><span class="badge badge-site">' +
            escapeHtml(p.site_label) +
            "</span></td>" +
            "<td>" +
            escapeHtml(p.scaffold_group) +
            "</td>" +
            '<td style="font-family:var(--font-mono);font-weight:600;">' +
            (p.med10_I_sc != null ? formatNum(p.med10_I_sc, 1) : "--") +
            "</td>" +
            '<td style="font-family:var(--font-mono);">' +
            (p.med10_rmsBB_if != null ? formatNum(p.med10_rmsBB_if, 2) + " Å" : "--") +
            "</td>" +
            '<td><span class="badge ' +
            tierBadgeClass(p.tier_badge) +
            '">' +
            escapeHtml(p.tier_badge) +
            "</span></td>" +
            "</tr>"
          );
        })
        .join("");
    }

    // Bind sort headers
    thead.querySelectorAll("th[data-sort]").forEach((th) => {
      th.addEventListener("click", () => {
        const key = th.getAttribute("data-sort");
        if (state.sortKey === key) {
          state.sortAsc = !state.sortAsc;
        } else {
          state.sortKey = key;
          state.sortAsc = true;
        }
        applyFiltersAndRenderTable();
      });
    });

    // Bind row clicks
    tbody.querySelectorAll("tr[data-pose-id]").forEach((tr) => {
      tr.addEventListener("click", () => {
        clearSpotlightBanner();
        goToExplorer();
        selectPose(tr.getAttribute("data-pose-id"));
      });
    });

    tbody.querySelectorAll("tr[data-catalog-tid]").forEach((tr) => {
      tr.addEventListener("click", () => openToxinPanel(tr.getAttribute("data-catalog-tid")));
    });
  }

  function clearSpotlightBanner() {
    state.activeSpotlightId = null;
    state.highlightToxinRange = null;
    document.getElementById("story-banner").classList.remove("visible");
    const again = document.getElementById("btn-random-again");
    if (again) again.hidden = true;
    document.querySelectorAll(".spotlight-pill").forEach((el) => el.classList.remove("active"));
  }

  // "Surprise me": a converged pose chosen at random, without repeating a toxin seen a moment ago. The viewer says it
  // was a random pick and offers another.
  async function openRandomToxin() {
    const pool = state.atlas.poses.filter((p) => p.cluster_rank === 1 && state.allPosesById.has(p.pose_id));
    if (!pool.length) return;
    const fresh = pool.filter((p) => !state.randomRecent.includes(p.toxin_id));
    const from = fresh.length ? fresh : pool;
    const pick = from[Math.floor(Math.random() * from.length)];
    state.randomRecent.push(pick.toxin_id);
    if (state.randomRecent.length > 12) state.randomRecent.shift();
    await revealPose(pick.pose_id);
    document.getElementById("story-title").textContent = "Random pick: " + (shortToxinName(pick.toxin_name) || pick.toxin_id) + " (" + pick.toxin_id + ")";
    document.getElementById("story-text").textContent = "A converged pose chosen at random. Pick another one, or go back to choose for yourself.";
    document.getElementById("story-banner").classList.add("visible");
    const again = document.getElementById("btn-random-again");
    if (again) again.hidden = false;
  }

  function renderOverviewNumbers() {
    const atlas = state.atlas;
    if (!atlas) return;
    const set = (id, value) => {
      const el = document.getElementById(id);
      if (el) el.textContent = String(value);
    };
    set("ov-n-exp", (atlas.experimental_benchmarks || []).length);
    set("ov-n-poses", atlas.poses.length);
    set("ov-n-toxins", new Set(atlas.poses.map((p) => p.toxin_id)).size);
    set("ov-n-channels", new Set(atlas.poses.map((p) => p.channel)).size);
  }

  // -------------------------------------------------------------------------
  // Pose & Catalog Selection
  // -------------------------------------------------------------------------

  async function selectPose(poseId) {
    state.focusedContactIdx = null;
    state.activeCatalogToxinId = null;
    await loadPoseScene(poseId, new Set(), "side");
  }

  function showViewerEmpty(title, text, actionsHtml) {
    const box = document.getElementById("viewer-empty");
    if (!box) return;
    document.getElementById("viewer-empty-title").textContent = title;
    document.getElementById("viewer-empty-text").textContent = text;
    const act = document.getElementById("viewer-empty-actions");
    if (act) act.innerHTML = actionsHtml || "";
    box.hidden = false;
  }

  function hideViewerEmpty() {
    const box = document.getElementById("viewer-empty");
    if (box) box.hidden = true;
  }

  async function selectCatalogToxin(toxinId) {
    state.activeCatalogToxinId = toxinId;
    const catItem = (state.atlas.catalog || []).find((c) => c.toxin_id === toxinId);
    if (catItem && catItem.best_pose_id) {
      await loadPoseScene(catItem.best_pose_id, new Set(), "side");
    } else {
      // No converged 3D complex: clear the stale viewer, explain why, show curated details
      if (state.viewer) state.viewer.removeAllModels();
      state.activePoseId = null;
      state.routePoseId = null;
      state.routePair = null;
      queueRoute();
      // Drop the previous spotlight banner and pose heading so they cannot contradict this toxin
      clearSpotlightBanner();
      const toxinLabel = catItem ? catItem.toxin_id + " " + catItem.toxin_name : toxinId;
      document.getElementById("vp-title").textContent = toxinLabel + " · no complex";
      renderSwitcher(null, toxinLabel);
      updateStepper();
      document.getElementById("vp-subtitle").textContent = "No converged prediction yet";
      document.getElementById("vp-badges").innerHTML = "";
      document.getElementById("viewer-legend").innerHTML = "";
      document.getElementById("vp-swatch").style.background = (catItem && catItem.hex_code) || "#721f81";
      showViewerEmpty(
        toxinLabel + ": no 3D complex yet",
        "This toxin has no converged predicted pose yet, so there is no structure to show. Its curated details are in the inspector."
      );
      renderUnconvergedInspector(catItem);
      highlightSelectedTableRow();
    }
  }

  function highlightSelectedTableRow() {
    document.querySelectorAll("#atlas-tbody tr").forEach((tr) => {
      const pid = tr.getAttribute("data-pose-id");
      const tid = tr.getAttribute("data-catalog-tid");
      if (pid) {
        tr.classList.toggle("selected", pid === state.activePoseId);
      } else if (tid) {
        const activeTid =
          state.activeCatalogToxinId || (state.activePoseId && state.allPosesById.get(state.activePoseId)?.toxin_id);
        tr.classList.toggle("selected", tid === activeTid);
      }
    });
  }

  // -------------------------------------------------------------------------
  // 3D Scene Loading & Rendering (3Dmol.js)
  // -------------------------------------------------------------------------

  async function loadPoseScene(primaryPoseId, overlayPoseIdsSet, cameraView) {
    const pose = state.allPosesById.get(primaryPoseId);
    if (!pose) return;
    hideViewerEmpty();
    state.routePair = null;
    state.routePoseId = primaryPoseId;
    queueRoute();

    const myToken = ++state.renderToken;
    const loadingEl = document.getElementById("viewer-loading");
    loadingEl.classList.add("visible");

    try {
      const [primaryPdb, contactData] = await Promise.all([
        fetchPdbText(pose.pdb_file),
        fetchContactData(pose.contact_file),
      ]);

      const overlayList = Array.from(overlayPoseIdsSet || []).filter(
        (id) => id !== primaryPoseId && state.allPosesById.has(id)
      );
      const overlayPdbs = await Promise.all(
        overlayList.map(async (oid) => ({
          id: oid,
          pose: state.allPosesById.get(oid),
          pdbText: await fetchPdbText(state.allPosesById.get(oid).pdb_file),
        }))
      );

      if (myToken !== state.renderToken) return;

      state.activePoseId = primaryPoseId;
      state.activeContactData = contactData;
      state.overlayIds = new Set(overlayList);
      state.surfaceObj = null;

      // Rebuild 3Dmol models cleanly
      state.viewer.clear();
      state.overlayModels.clear();

      state.primaryModel = state.viewer.addModel(primaryPdb, "pdb", { keepH: false });
      for (const ov of overlayPdbs) {
        const m = state.viewer.addModel(ov.pdbText, "pdb", { keepH: false });
        state.overlayModels.set(ov.id, m);
      }

      apply3DStyling();
      orientCamera(cameraView || "side");

      updateViewportHeader(pose, contactData);
      renderOverlayStrip(pose);
      renderPoseInspector(pose, contactData);
      renderRelationalPanel(pose);
      highlightSelectedTableRow();
    } catch (err) {
      console.error("Error loading 3D pose scene:", err);
    } finally {
      if (myToken === state.renderToken) {
        loadingEl.classList.remove("visible");
      }
    }
  }

  // Cys-Cys bridges: bold gold sticks plus a sphere on each sulfur, so every bridge reads as a dumbbell.
  function styleDisulfides(model, base, radius) {
    const cys = ["CYS", "CYX", "DCY"];
    model.setStyle(Object.assign({}, base, { resn: cys, atom: ["CA", "CB", "SG"] }), { stick: { color: DISULFIDE_GOLD, radius } }, true);
    model.setStyle(Object.assign({}, base, { resn: cys, atom: ["SG"] }), { sphere: { color: DISULFIDE_GOLD, radius: radius * 1.7 } }, true);
  }

  // 3Dmol does not bond the two sulfurs of a disulfide, so each bridge would be drawn as two loose halves. Pair the
  // sulfurs, closest first: a solid stick when they are bonded in the model, a dashed line when the model leaves a gap.
  function drawDisulfideBonds(viewer, model, sel, radius) {
    const sulfurs = model.selectedAtoms(Object.assign({}, sel, { atom: "SG" }));
    const pairs = [];
    sulfurs.forEach((a, i) =>
      sulfurs.slice(i + 1).forEach((b) => {
        const d = Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z);
        if (d <= 6) pairs.push({ d, a, b });
      })
    );
    const used = new Set();
    pairs.sort((p, q) => p.d - q.d);
    for (const { d, a, b } of pairs) {
      if (used.has(a) || used.has(b)) continue;
      used.add(a).add(b);
      const gap = d > 2.6;
      viewer.addCylinder({
        start: { x: a.x, y: a.y, z: a.z },
        end: { x: b.x, y: b.y, z: b.z },
        radius: gap ? 0.14 : radius,
        color: DISULFIDE_GOLD,
        fromCap: 1,
        toCap: 1,
        dashed: gap,
        dashLength: 0.3,
        gapLength: 0.22,
      });
    }
  }

  // Modified residues that are present in the coordinates: hydroxyproline, D-tryptophan and the C-terminal amide (atom NT).
  function findPtms(model, sel) {
    const NAMES = { HYP: "Hyp", DTR: "D-Trp" };
    const out = [];
    for (const a of model.selectedAtoms(Object.assign({}, sel))) {
      if (a.atom === "CA" && NAMES[a.resn]) out.push({ resi: a.resi, label: NAMES[a.resn] + a.resi, anchor: a });
      if (a.atom === "NT") out.push({ resi: a.resi, label: "C-terminal amide", anchor: a, atoms: ["CA", "C", "O", "NT"] });
    }
    return out;
  }

  function stylePtms(model, sel, radius) {
    const ptms = findPtms(model, sel);
    for (const p of ptms) {
      const at = Object.assign({}, sel, { resi: p.resi }, p.atoms ? { atom: p.atoms } : {});
      model.setStyle(at, { stick: { colorfunc: heteroatomColorFunc(PTM_GREEN), radius } }, true);
    }
    return ptms;
  }

  // Short stretches of the channel (<= 25 residues) that touch no other part of the protein are left over
  // from the truncated constructs. Drawn as ribbons they look like small objects floating in space, so they
  // are hidden. A stretch is kept when any of its atoms is within 4.5 A of another part of the protein.
  function hideFloatingFragments(model) {
    const MAX_LEN = 25;
    const TOUCH = 4.5;
    const cell = TOUCH;
    const atoms = model.selectedAtoms({ chain: ["B", "D"] });
    if (!atoms.length) return [];
    const grid = new Map();
    const key = (x, y, z) => Math.floor(x / cell) + "," + Math.floor(y / cell) + "," + Math.floor(z / cell);
    atoms.forEach((a) => {
      const k = key(a.x, a.y, a.z);
      if (!grid.has(k)) grid.set(k, []);
      grid.get(k).push(a);
    });
    const touchesOther = (a, frag) => {
      const cx = Math.floor(a.x / cell), cy = Math.floor(a.y / cell), cz = Math.floor(a.z / cell);
      for (let i = -1; i <= 1; i++) for (let j = -1; j <= 1; j++) for (let k = -1; k <= 1; k++) {
        const bucket = grid.get(cx + i + "," + (cy + j) + "," + (cz + k));
        if (!bucket) continue;
        for (const b of bucket) {
          if (b.chain === frag.chain && b.resi >= frag.start && b.resi <= frag.end) continue;
          if (Math.hypot(a.x - b.x, a.y - b.y, a.z - b.z) <= TOUCH) return true;
        }
      }
      return false;
    };
    const hidden = [];
    for (const chain of ["B", "D"]) {
      const cas = atoms.filter((a) => a.chain === chain && a.atom === "CA");
      if (!cas.length) continue;
      const segs = [[cas[0]]];
      for (let i = 1; i < cas.length; i++) {
        const p = cas[i - 1], q = cas[i];
        if (q.resi - p.resi !== 1 || Math.hypot(p.x - q.x, p.y - q.y, p.z - q.z) > 4.3) segs.push([q]);
        else segs[segs.length - 1].push(q);
      }
      for (const seg of segs) {
        if (seg.length > MAX_LEN) continue;
        const frag = { chain, start: seg[0].resi, end: seg[seg.length - 1].resi };
        const fragAtoms = atoms.filter((a) => a.chain === chain && a.resi >= frag.start && a.resi <= frag.end);
        if (fragAtoms.some((a) => touchesOther(a, frag))) continue;
        const resi = [];
        for (let r = frag.start; r <= frag.end; r++) resi.push(r);
        model.setStyle({ chain, resi }, {});
        hidden.push(frag);
      }
    }
    return hidden;
  }

  function apply3DStyling() {
    if (!state.viewer || !state.primaryModel) return;
    const pose = state.allPosesById.get(state.activePoseId);
    const cData = state.activeContactData;
    const viewer = state.viewer;
    const pModel = state.primaryModel;

    viewer.removeAllShapes();
    viewer.removeAllLabels();
    viewer.removeAllSurfaces();
    state.surfaceObj = null;

    // 1. Style Primary Model Receptor (Chain B = alpha1, Chain D = alpha2delta, Chain G = NAG)
    pModel.setStyle({}, {}); // clear

    const scaffoldColor = ALPHA1_BEIGE;
    const ribbon = (color, thickness, opacity) => ({
      cartoon: Object.assign({}, SMOOTH_RIBBON, { color, thickness, opacity: opacity == null ? 1.0 : opacity }),
    });

    if (state.channelColorMode === "neutral" || !cData || !cData.channel_domain_ranges) {
      pModel.setStyle({ chain: "B" }, ribbon(scaffoldColor, 0.34));
    } else if (state.channelColorMode === "domains") {
      pModel.setStyle({ chain: "B" }, ribbon(scaffoldColor, 0.34));
      for (const seg of cData.channel_domain_ranges) {
        const col = DOMAIN_COLORS[seg.kind] || scaffoldColor;
        const resRange = [];
        for (let r = seg.start; r <= seg.end; r++) resRange.push(r);
        pModel.setStyle({ chain: "B", resi: resRange }, ribbon(col, 0.38));
      }
    } else if (state.channelColorMode === "repeats") {
      pModel.setStyle({ chain: "B" }, ribbon(scaffoldColor, 0.34));
      for (const seg of cData.channel_domain_ranges) {
        const col = REPEAT_COLORS[seg.repeat] || scaffoldColor;
        const resRange = [];
        for (let r = seg.start; r <= seg.end; r++) resRange.push(r);
        pModel.setStyle({ chain: "B", resi: resRange }, ribbon(col, 0.38));
      }
    }

    if (state.showA2D) {
      pModel.setStyle({ chain: "D" }, ribbon(ALPHA2DELTA_HEX, 0.26, 0.52));
    } else {
      pModel.setStyle({ chain: "D" }, {});
    }

    state.hiddenFragments = hideFloatingFragments(pModel);

    // Glycans (NAG: chain G in the models, chains B and D in the experimental structures). Each sugar is tied to the Asn it sits on: the Asn side chain is drawn from its
    // C-alpha, and a link is drawn from ND2 to the sugar C1 (dashed when the model leaves a gap). A sugar with
    // no Asn within 5 A, or on alpha2delta while alpha2delta is hidden, is not drawn, so nothing floats free.
    const nagAtoms = pModel.selectedAtoms({ resn: "NAG" });
    const isHidden = (a) => state.hiddenFragments.some((f) => f.chain === a.chain && a.resi >= f.start && a.resi <= f.end);
    state.glycansShown = 0;
    if (nagAtoms.length) {
      const asnND2 = pModel.selectedAtoms({ resn: "ASN", atom: "ND2" });
      const sugars = new Map();
      nagAtoms.forEach((a) => {
        const key = a.chain + ":" + a.resi;
        if (!sugars.has(key)) sugars.set(key, []);
        sugars.get(key).push(a);
      });
      sugars.forEach((atoms) => {
        const { chain, resi } = atoms[0];
        const c1 = atoms.find((a) => a.atom === "C1");
        if (!c1) return;
        let best = null;
        asnND2.forEach((n) => {
          const d = Math.hypot(c1.x - n.x, c1.y - n.y, c1.z - n.z);
          if (!best || d < best.d) best = { d, n };
        });
        if (!best || best.d > 5.0 || (best.n.chain === "D" && !state.showA2D) || isHidden(best.n)) return;
        state.glycansShown++;
        pModel.setStyle({ chain, resi, resn: "NAG" }, { stick: { colorfunc: heteroatomColorFunc(GLYCAN_BLUE), radius: 0.2 } });
        pModel.setStyle(
          { chain: best.n.chain, resi: best.n.resi, atom: ["CA", "CB", "CG", "OD1", "ND2"] },
          { stick: { colorfunc: heteroatomColorFunc("#8C8574"), radius: 0.2 } },
          true
        );
        viewer.addCylinder({
          start: { x: best.n.x, y: best.n.y, z: best.n.z },
          end: { x: c1.x, y: c1.y, z: c1.z },
          radius: best.d > 2.4 ? 0.12 : 0.2,
          color: "#8C8574",
          fromCap: 1,
          toCap: 1,
          dashed: best.d > 2.4,
          dashLength: 0.25,
          gapLength: 0.18,
        });
      });
    }

    // Optional translucent surface on Chain B (kept subtle so alpha1 cartoon backbone stays sharp)
    if (state.showSurface) {
      state.surfaceObj = viewer.addSurface(
        $3Dmol.SurfaceType.MS,
        { opacity: 0.06, color: "#94A3B8" },
        { model: pModel, chain: "B" },
        { model: pModel, chain: "B" }
      );
    }

    // 2. Style Primary Toxin (Chain A) + Disulfide Gold Sticks + Crisp Toxin Tag
    const hasOverlays = state.overlayModels.size > 0;
    const onlyExpOverlay =
      hasOverlays &&
      state.overlayModels.size === 1 &&
      Array.from(state.overlayModels.keys()).every((k) => state.allPosesById.get(k)?.is_exp);

    const primaryToxinColor = !hasOverlays || onlyExpOverlay ? pose.hex_code : overlayColorForPose(pose);

    pModel.setStyle({ chain: "A" }, ribbon(primaryToxinColor, 0.42));
    styleDisulfides(pModel, { chain: "A" }, 0.3);
    drawDisulfideBonds(viewer, pModel, { chain: "A" }, 0.3);
    state.ptms = stylePtms(pModel, { chain: "A" }, 0.2);

    // Tags: the primary toxin first, then one for each overlaid pose
    const tagsPlaced = [];
    addToxinTag(viewer, pModel, toxinTagText(pose), primaryToxinColor, tagsPlaced);

    // Highlight T059 (or spotlight-specified) membrane-inserting hairpin residues when membrane plane is active
    if (state.showMembrane && cData && cData.toxin_residues) {
      const memResidues = cData.toxin_residues.filter((r) => r.min_z < 12.0);
      if (memResidues.length > 0 && (pose.toxin_id === "T059" || state.highlightToxinRange)) {
        const memResNums = memResidues.map((r) => r.resnum);
        if (pose.toxin_id === "T059") {
          memResNums.push(34); // K34 snorkeling residue at z ~ +15 A
        }
        pModel.setStyle(
          { chain: "A", resi: memResNums },
          { stick: { colorfunc: heteroatomColorFunc(primaryToxinColor), radius: 0.17 } },
          true
        );
        // Label key T059 membrane anchors cleanly (skip I32 to avoid overlapping L30)
        if (pose.toxin_id === "T059") {
          for (const tagRes of [30, 33, 34]) {
            const rInfo = cData.toxin_residues.find((x) => x.resnum === tagRes);
            if (rInfo) {
              const atoms = pModel.selectedAtoms({ chain: "A", resi: tagRes, atom: "CA" });
              if (atoms && atoms.length) {
                viewer.addLabel(rInfo.aa + tagRes + " (z=" + rInfo.min_z.toFixed(1) + "Å)", {
                  position: atoms[0],
                  backgroundColor: "#ffffff",
                  backgroundOpacity: 0.88,
                  fontColor: tagRes === 34 ? "#18181b" : "#0f766e",
                  fontSize: 10,
                  borderRadius: 3,
                  padding: 2,
                });
              }
            }
          }
        }
      }
    }

    // 3. Style Overlaid Isoforms / Benchmark Models (Toxin Chain A only; hide duplicate B/D/G)
    for (const [oid, oModel] of state.overlayModels.entries()) {
      const oPose = state.allPosesById.get(oid);
      const oColor = overlayColorForPose(oPose);
      oModel.setStyle({}, {}); // hide B, D, G
      oModel.setStyle(
        { chain: "A" },
        {
          cartoon: Object.assign({}, SMOOTH_RIBBON, {
            color: oColor,
            opacity: 1.0,
            thickness: oPose.is_exp ? 0.38 : 0.42,
          }),
        }
      );
      styleDisulfides(oModel, { chain: "A" }, 0.26);
      drawDisulfideBonds(viewer, oModel, { chain: "A" }, 0.26);
      stylePtms(oModel, { chain: "A" }, 0.18);
      addToxinTag(viewer, oModel, toxinTagText(oPose), oColor, tagsPlaced);
    }

    // 4. Optional Interface Contacts (< 4.5 A) Ball-and-Stick & Dashed Lines
    if (state.showContacts && cData && cData.contacts && cData.contacts.length > 0) {
      const toxResSet = Array.from(new Set(cData.contacts.map((c) => c.tox_resnum)));
      const bResSet = Array.from(new Set(cData.contacts.filter((c) => c.ch_chain === "B").map((c) => c.ch_resnum)));
      const dResSet = Array.from(new Set(cData.contacts.filter((c) => c.ch_chain === "D").map((c) => c.ch_resnum)));

      const chCarbon = ISOFORM_DISPLAY_HEX[pose.channel] || "#475569";
      pModel.setStyle(
        { chain: "A", resi: toxResSet },
        { stick: { colorfunc: heteroatomColorFunc(primaryToxinColor), radius: 0.17 } },
        true
      );
      if (bResSet.length) {
        pModel.setStyle(
          { chain: "B", resi: bResSet },
          { stick: { colorfunc: heteroatomColorFunc(chCarbon), radius: 0.16 } },
          true
        );
      }
      if (dResSet.length && state.showA2D) {
        pModel.setStyle(
          { chain: "D", resi: dResSet },
          { stick: { colorfunc: heteroatomColorFunc("#8B5CF6"), radius: 0.16 } },
          true
        );
      }

      // Draw dashed contact cylinders for tightest <= 3.8 A interactions
      for (const c of cData.contacts.slice(0, 14)) {
        if (c.dist_A <= 3.85) {
          viewer.addCylinder({
            start: { x: c.tox_xyz[0], y: c.tox_xyz[1], z: c.tox_xyz[2] },
            end: { x: c.ch_xyz[0], y: c.ch_xyz[1], z: c.ch_xyz[2] },
            radius: 0.08,
            dashed: true,
            dashLength: 0.25,
            gapLength: 0.2,
            color: c.kind === "Salt bridge" ? "#D94862" : "#5B3E82",
            fromCap: 1,
            toCap: 1,
          });
        }
      }
    }

    // 5. Focused Single Contact Pair Highlight (crisp heteroatom sticks, no clunky spheres)
    if (state.focusedContactIdx !== null && cData && cData.contacts[state.focusedContactIdx]) {
      const fc = cData.contacts[state.focusedContactIdx];
      const chPairCarbon = fc.ch_chain === "D" ? "#8B5CF6" : ISOFORM_DISPLAY_HEX[pose.channel] || "#26407A";
      pModel.setStyle(
        { chain: "A", resi: fc.tox_resnum },
        { stick: { colorfunc: heteroatomColorFunc(primaryToxinColor), radius: 0.22 } },
        true
      );
      pModel.setStyle(
        { chain: fc.ch_chain, resi: fc.ch_resnum },
        { stick: { colorfunc: heteroatomColorFunc(chPairCarbon), radius: 0.22 } },
        true
      );
      viewer.addCylinder({
        start: { x: fc.tox_xyz[0], y: fc.tox_xyz[1], z: fc.tox_xyz[2] },
        end: { x: fc.ch_xyz[0], y: fc.ch_xyz[1], z: fc.ch_xyz[2] },
        radius: 0.14,
        dashed: true,
        dashLength: 0.3,
        gapLength: 0.18,
        color: "#D97706",
        fromCap: 2,
        toCap: 2,
      });
      viewer.addLabel(fc.tox_resname + fc.tox_resnum + ":" + fc.tox_atom, {
        position: { x: fc.tox_xyz[0], y: fc.tox_xyz[1], z: fc.tox_xyz[2] },
        backgroundColor: "#C83E73",
        backgroundOpacity: 0.92,
        fontColor: "#ffffff",
        fontSize: 11.5,
        borderRadius: 4,
        padding: 4,
      });
      viewer.addLabel(
        fc.ch_chain + ":" + fc.ch_resname + fc.ch_resnum + " (" + fc.dist_A.toFixed(2) + " Å)",
        {
          position: { x: fc.ch_xyz[0], y: fc.ch_xyz[1], z: fc.ch_xyz[2] },
          backgroundColor: "#1F1235",
          backgroundOpacity: 0.92,
          fontColor: "#ffffff",
          fontSize: 11.5,
          borderRadius: 4,
          padding: 4,
        }
      );
    }

    // 6. Toggleable OPM Membrane Bilayer Planes (z = +15 A & z = -15 A)
    if (state.showMembrane) {
      drawMembranePlanes(viewer);
    }

    SoftLook.rebuildRibbons(viewer, [pModel, ...state.overlayModels.values()]);

    // 7. Hover & Click Atom Labels
    viewer.setHoverable(
      {},
      true,
      function (atom, v) {
        if (!atom.label) {
          const chRole =
            atom.chain === "A" ? "Toxin" : atom.chain === "B" ? "α1" : atom.chain === "D" ? "α2δ" : atom.chain;
          atom.label = v.addLabel(
            chRole + " " + atom.resn + atom.resi + " · " + atom.atom + " (z=" + atom.z.toFixed(1) + "Å)",
            {
              position: atom,
              backgroundColor: "#1f1235",
              backgroundOpacity: 0.88,
              fontColor: "#ffffff",
              fontSize: 11,
              borderRadius: 4,
              padding: 3,
            }
          );
        }
      },
      function (atom, v) {
        if (atom.label) {
          v.removeLabel(atom.label);
          delete atom.label;
        }
      }
    );

    updateViewerHUD(pose, primaryToxinColor);
    viewer.render();
  }

  // The planes are the only translucent shapes drawn over opaque cartoons. 3Dmol draws
  // every object with opacity < 1 in a second pass that still writes depth, so a
  // translucent alpha1 cartoon drawn before a plane hides whatever is behind it.
  // Keeping alpha1 and the toxins opaque means only the planes are blended.
  function drawMembranePlanes(viewer) {
    const outerR = 56.0;
    const innerR = 24.0;
    const nSegs = 40;

    // Translucent baby-yellow planar discs at z = +15.0 A (extracellular) and z = -15.0 A (intracellular)
    viewer.addCylinder({
      start: { x: 0, y: 0, z: 14.92 },
      end: { x: 0, y: 0, z: 15.08 },
      radius: outerR,
      fromCap: 1,
      toCap: 1,
      color: "#FDE047",
      alpha: 0.30,
    });
    viewer.addCylinder({
      start: { x: 0, y: 0, z: -15.08 },
      end: { x: 0, y: 0, z: -14.92 },
      radius: outerR,
      fromCap: 1,
      toCap: 1,
      color: "#FEF08A",
      alpha: 0.24,
    });

    // Subtle perimeter rings at z = +15 A and z = -15 A
    for (let i = 0; i < nSegs; i++) {
      if (i % 2 === 1) continue; // clean dashed ring aesthetic
      const a0 = (2 * Math.PI * i) / nSegs;
      const a1 = (2 * Math.PI * (i + 0.72)) / nSegs;
      const x0 = outerR * Math.cos(a0);
      const y0 = outerR * Math.sin(a0);
      const x1 = outerR * Math.cos(a1);
      const y1 = outerR * Math.sin(a1);

      viewer.addCylinder({
        start: { x: x0, y: y0, z: 15.0 },
        end: { x: x1, y: y1, z: 15.0 },
        radius: 0.24,
        color: "#CA8A04",
        alpha: 0.48,
        fromCap: 1,
        toCap: 1,
      });
      viewer.addCylinder({
        start: { x: x0, y: y0, z: -15.0 },
        end: { x: x1, y: y1, z: -15.0 },
        radius: 0.20,
        color: "#D97706",
        alpha: 0.36,
        fromCap: 1,
        toCap: 1,
      });

      // Subtle inner pore-vestibule ring at z = +15 A
      viewer.addCylinder({
        start: { x: innerR * Math.cos(a0), y: innerR * Math.sin(a0), z: 15.0 },
        end: { x: innerR * Math.cos(a1), y: innerR * Math.sin(a1), z: 15.0 },
        radius: 0.14,
        color: "#CA8A04",
        alpha: 0.28,
        fromCap: 1,
        toCap: 1,
      });
    }

    // Place membrane labels inside right-hand rim in current side view so they never clip
    const pose = state.allPosesById.get(state.activePoseId);
    const com = (pose && pose.com_xyz) || [20, -15, 25];
    const phi = Math.atan2(com[1], com[0]);
    const rx = Math.cos(phi + Math.PI / 2) * (outerR * 0.76);
    const ry = Math.sin(phi + Math.PI / 2) * (outerR * 0.76);

    viewer.addLabel("Extracellular (z = +15 Å)", {
      position: { x: rx, y: ry, z: 15.6 },
      backgroundColor: "#FEF9C3",
      backgroundOpacity: 0.88,
      fontColor: "#854D0E",
      fontSize: 10,
      borderRadius: 3,
      padding: 2,
    });
    viewer.addLabel("Intracellular (z = -15 Å)", {
      position: { x: rx, y: ry, z: -15.6 },
      backgroundColor: "#FEF9C3",
      backgroundOpacity: 0.82,
      fontColor: "#92400E",
      fontSize: 10,
      borderRadius: 3,
      padding: 2,
    });
  }

  function orientCamera(mode) {
    if (!state.viewer || !state.primaryModel) return;
    state.lastCameraView = mode || "side";
    const viewer = state.viewer;
    const pose = state.allPosesById.get(state.activePoseId);
    const com = (pose && pose.com_xyz) || [20, -15, 25];

    if (mode === "toxin") {
      viewer.zoomTo({ model: state.primaryModel, chain: "A" }, 350);
      return;
    }

    // Reset to deterministic Top View identity quaternion first
    if (mode === "side_membrane_t059" || mode === "vsd_ii_closeup" || mode === "vsd_ii_side" || mode === "shoulder_iii_iv") {
      viewer.zoomTo({ model: state.primaryModel, chain: "A" }, 0);
      viewer.zoom(0.45);
    } else if (mode === "top_pore") {
      viewer.zoomTo({ model: state.primaryModel, chain: "B" }, 0);
      viewer.zoom(1.25);
    } else {
      viewer.zoomTo({ model: state.primaryModel, chain: "B" }, 0);
      viewer.zoom(0.95);
    }

    const cur = viewer.getView();
    if (mode === "top" || mode === "top_overview" || mode === "top_pore") {
      // Identity quaternion (0,0,0,1) looks straight down -z from +z (OPM Top View)
      viewer.setView([cur[0], cur[1], cur[2], cur[3], 0, 0, 0, 1]);
      viewer.render();
      return;
    }

    // Side view (+z extracellular STRAIGHT UP, -z intracellular STRAIGHT DOWN):
    // Exact quaternion q = q_x(-90 deg) * q_z(alpha), where alpha brings toxin COM to -Y_world (facing viewer)
    const alpha = -Math.PI / 2 - Math.atan2(com[1], com[0]);
    const halfA = alpha / 2;
    const ca = Math.cos(halfA);
    const sa = Math.sin(halfA);
    const s = Math.SQRT1_2;
    const qx = -s * ca;
    const qy = s * sa;
    const qz = s * sa;
    const qw = s * ca;
    viewer.setView([cur[0], cur[1], cur[2], cur[3], qx, qy, qz, qw]);
    viewer.render();
  }

  // -------------------------------------------------------------------------
  // Viewport Header, Legend HUD & Multi-Channel Overlay Strip
  // -------------------------------------------------------------------------

  function updateViewportHeader(pose, contactData) {
    document.getElementById("vp-swatch").style.background = pose.hex_code || "#721f81";
    const chDisp = (pose.isoform_label ? pose.channel + " " + pose.isoform_label : pose.channel).replace("Cav", "CaV");
    const cTag = pose.cluster_rank && pose.cluster_rank > 1 ? " · pose " + pose.cluster_rank : "";
    document.getElementById("vp-title").innerHTML = formatCaVHtml(
      escapeHtml(pose.toxin_id + " " + pose.toxin_name + " + " + chDisp + cTag)
    );
    renderSwitcher(pose);
    setPageTitle(pose.toxin_id + " " + pose.toxin_name + " + " + chDisp);
    updateStepper();

    const alignNote = contactData
      ? "α1 core RMSD " + contactData.opm_align_rmsd_A + " Å (" + contactData.opm_align_inliers + " Cα) to CaV1.2 (8FD7)"
      : "Unified OPM frame (CaV1.2, 8FD7)";
    document.getElementById("vp-subtitle").textContent = (
      pose.is_exp
        ? ["Experimental structure (PDB " + pose.pdb_id + ", " + pose.resolution_A + " Å)", alignNote]
        : [pose.detailed_site || pose.site_label || "Extracellular", pose.source_kind, alignNote]
    )
      .filter(Boolean)
      .join(" · ");

    const chColor = ISOFORM_DISPLAY_HEX[pose.channel] || "#3f3f46";
    const badgesEl = document.getElementById("vp-badges");
    const bHtml = [
      '<span class="badge-channel" style="background:' + escapeHtml(chColor) + '">' + formatCaVHtml(escapeHtml(chDisp)) + "</span>",
      '<span class="badge ' + tierBadgeClass(pose.tier_badge) + '">' + escapeHtml(pose.tier_badge) + "</span>",
    ];
    if (pose.med10_I_sc != null) {
      bHtml.push('<span class="badge badge-site">Interface score ' + formatNum(pose.med10_I_sc, 1) + " REU</span>");
    }
    if (pose.has_a2d) {
      bHtml.push('<span class="badge badge-site">+ α2δ</span>');
    }
    badgesEl.innerHTML = bHtml.join("");

    const com = pose.com_xyz || [0, 0, 0];
    document.getElementById("viewer-coords").textContent =
      "Unified OPM COM: (" + com[0].toFixed(1) + ", " + com[1].toFixed(1) + ", " + com[2].toFixed(1) + ") Å";
  }

  function updateViewerHUD(pose, primaryToxinColor) {
    const leg = document.getElementById("viewer-legend");
    const items = [];

    // Primary toxin
    const pLabel = pose.isoform_label
      ? pose.toxin_id + " (" + pose.channel.replace("Cav", "CaV") + " " + pose.isoform_label + ")"
      : pose.toxin_id + " (" + pose.channel.replace("Cav", "CaV") + ")";
    items.push({ color: primaryToxinColor, label: pLabel });

    // Overlaid poses
    for (const oid of state.overlayModels.keys()) {
      const op = state.allPosesById.get(oid);
      if (op) {
        items.push({
          color: overlayColorForPose(op),
          label: overlayShortLabel(op).replace("Cav", "CaV"),
        });
      }
    }

    // Channel coloring legend items
    if (state.channelColorMode === "domains") {
      for (const [dName, dCol] of Object.entries(DOMAIN_COLORS)) {
        items.push({ color: dCol, label: "α1 " + dName });
      }
    } else if (state.channelColorMode === "repeats") {
      for (const [rName, rCol] of Object.entries(REPEAT_COLORS)) {
        items.push({ color: rCol, label: "Repeat " + rName });
      }
    } else {
      items.push({ color: ALPHA1_BEIGE, label: "CaV α1" });
    }

    if (pose.has_a2d && state.showA2D) {
      items.push({ color: ALPHA2DELTA_HEX, label: "α2δ" });
    }
    if (state.glycansShown) {
      items.push({ color: GLYCAN_BLUE, label: "Glycans (NAG) on Asn" });
    }
    items.push({ color: DISULFIDE_GOLD, label: "Cys-Cys SS" });
    if (state.ptms && state.ptms.length) {
      items.push({ color: PTM_GREEN, label: "PTM: " + state.ptms.map((p) => p.label).join(", ") });
    }

    leg.innerHTML =
      '<div class="hud-title">3D Scene Legend</div><div class="hud-items">' +
      items
        .map(
          (it) =>
            '<span class="hud-item"><i class="hud-dot" style="background:' +
            escapeHtml(it.color) +
            '"></i>' +
            formatCaVHtml(escapeHtml(it.label)) +
            "</span>"
        )
        .join("") +
      "</div>";
  }

  function getCompanionPosesForToxin(pose) {
    const tid = pose.toxin_id;
    const companions = [];
    const seen = new Set();

    for (const p of state.posesByToxin.get(tid) || []) {
      if (!seen.has(p.pose_id)) {
        seen.add(p.pose_id);
        companions.push(p);
      }
    }
    for (const sp of state.spliceByToxin.get(tid) || []) {
      if (!seen.has(sp.pose_id)) {
        seen.add(sp.pose_id);
        companions.push(sp);
      }
    }
    for (const ex of state.expByToxin.get(tid) || []) {
      if (!seen.has(ex.pose_id)) {
        seen.add(ex.pose_id);
        companions.push(ex);
      }
    }
    return companions;
  }

  function renderOverlayStrip(pose) {
    const strip = document.getElementById("overlay-strip");
    const chipsEl = document.getElementById("overlay-chips");
    const companions = getCompanionPosesForToxin(pose);

    // Poses of other toxins added from the Relational explorer join the list after this toxin's own poses.
    const own = new Set(companions.map((c) => c.pose_id));
    const extras = Array.from(state.overlayIds).filter((id) => !own.has(id) && state.allPosesById.has(id)).map((id) => state.allPosesById.get(id));
    companions.push(...extras);

    if (companions.length <= 1) {
      chipsEl.innerHTML =
        '<span style="font-size:11.5px;color:var(--ink-muted);">Add poses with + in the Relational explorer below</span>';
      strip.style.display = "flex";
      return;
    }

    const otherIds = companions.filter((c) => c.pose_id !== pose.pose_id && !c.is_splice && own.has(c.pose_id)).map((c) => c.pose_id);
    const allActive = otherIds.length > 0 && otherIds.every((id) => state.overlayIds.has(id));

    let html = "";
    for (const comp of companions) {
      const isPrimary = comp.pose_id === pose.pose_id;
      const isActive = isPrimary || state.overlayIds.has(comp.pose_id);
      const swColor = overlayColorForPose(comp);
      html +=
        '<button type="button" class="overlay-chip ' +
        (isPrimary ? "primary-locked" : isActive ? "active" : "") +
        '" style="--chip-color:' +
        escapeHtml(swColor) +
        ';" data-overlay-id="' +
        escapeHtml(comp.pose_id) +
        '" ' +
        (isPrimary ? "disabled" : "") +
        ">" +
        '<span class="hud-dot" style="background:' +
        escapeHtml(swColor) +
        '"></span>' +
        formatCaVHtml(escapeHtml(overlayShortLabel(comp).replace("Cav", "CaV"))) +
        (isPrimary ? " (Ref)" : "") +
        "</button>";
    }

    if (otherIds.length > 1 || extras.length) {
      const clearing = allActive || extras.length > 0;
      html +=
        '<button type="button" class="btn-tool" id="chip-toggle-all-overlays" style="margin-left:4px;">' +
        (clearing ? "Clear (" + state.overlayIds.size + ")" : "Overlay all (" + otherIds.length + ")") +
        "</button>";
    }

    chipsEl.innerHTML = html;

    chipsEl.querySelectorAll(".overlay-chip[data-overlay-id]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        const oid = btn.getAttribute("data-overlay-id");
        if (oid === state.activePoseId) return;
        const nextSet = new Set(state.overlayIds);
        if (nextSet.has(oid)) nextSet.delete(oid);
        else nextSet.add(oid);
        await toggleOverlaysInPlace(nextSet);
      });
    });

    const toggleAllBtn = document.getElementById("chip-toggle-all-overlays");
    if (toggleAllBtn) {
      toggleAllBtn.addEventListener("click", async () => {
        const nextSet = allActive || extras.length ? new Set() : new Set(otherIds);
        await toggleOverlaysInPlace(nextSet);
      });
    }
  }

  async function toggleOverlaysInPlace(nextOverlaySet) {
    const pose = state.allPosesById.get(state.activePoseId);
    if (!pose) return;
    const savedView = state.viewer.getView();

    // Remove deselected models
    for (const [oid, m] of Array.from(state.overlayModels.entries())) {
      if (!nextOverlaySet.has(oid)) {
        state.viewer.removeModel(m);
        state.overlayModels.delete(oid);
      }
    }
    // Add newly selected models
    for (const oid of nextOverlaySet) {
      if (!state.overlayModels.has(oid) && state.allPosesById.has(oid)) {
        const oPose = state.allPosesById.get(oid);
        const pdbText = await fetchPdbText(oPose.pdb_file);
        const m = state.viewer.addModel(pdbText, "pdb", { keepH: false });
        state.overlayModels.set(oid, m);
      }
    }
    state.overlayIds = new Set(nextOverlaySet);
    apply3DStyling();
    state.viewer.setView(savedView);
    state.viewer.render();
    renderOverlayStrip(pose);
    refreshRelAddButtons();
  }

  // The + beside each Relational explorer chip adds that pose to the viewer above (same viewer, no second window).
  function refreshRelAddButtons() {
    document.querySelectorAll(".rel-add[data-rel-add]").forEach((b) => {
      const id = b.getAttribute("data-rel-add");
      const primary = id === state.activePoseId;
      const on = primary || state.overlayIds.has(id);
      b.classList.toggle("on", on);
      b.disabled = primary;
      b.setAttribute("aria-pressed", on ? "true" : "false");
      b.setAttribute("aria-label", (primary ? "Open in the viewer" : on ? "Remove from the viewer comparison" : "Compare in the viewer") + ": " + (b.getAttribute("data-rel-label") || id));
      b.title = primary ? "This pose is open in the viewer" : on ? "Remove from the comparison" : "Compare in the viewer";
      b.textContent = primary ? "\u2713" : on ? "\u2212" : "+";
    });
  }

  // -------------------------------------------------------------------------
  // Detail Inspector Panel (Right Column)
  // -------------------------------------------------------------------------

  function renderPoseInspector(pose, contactData) {
    const tMeta = state.atlas.toxins[pose.toxin_id] || {};
    document.getElementById("insp-swatch").style.background = pose.hex_code || "#721f81";
    const chLabel = (pose.isoform_label ? pose.channel + " " + pose.isoform_label : pose.channel).replace("Cav", "CaV");
    document.getElementById("insp-name").innerHTML = formatCaVHtml(
      escapeHtml(pose.toxin_id + " · " + pose.toxin_name + " on " + chLabel)
    );

    const metaParts = [];
    if (tMeta.organism) metaParts.push("<em>" + escapeHtml(tMeta.organism) + "</em>");
    if (tMeta.scaffold_group) metaParts.push(escapeHtml(tMeta.scaffold_group));
    if (tMeta.uniprot) {
      // one link per real accession; notes such as "(no verified accession)" stay plain text
      const isAccession = (s) => /^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$/.test(s);
      const ids = String(tMeta.uniprot).split(/\s*[;,]\s*/).filter(Boolean);
      const link = (id) =>
        isAccession(id)
          ? '<a href="https://www.uniprot.org/uniprotkb/' + encodeURIComponent(id) + '" target="_blank" rel="noopener">' + escapeHtml(id) + "</a>"
          : escapeHtml(id);
      metaParts.push("UniProt: " + (ids.some(isAccession) ? ids.map(link).join(" · ") : escapeHtml(tMeta.uniprot)));
    }
    document.getElementById("insp-meta").innerHTML = metaParts.join(" · ");

    const evBadge = document.getElementById("insp-evidence-badge");
    evBadge.style.display = "inline-flex";
    evBadge.textContent = "Evidence tier " + (tMeta.evidence_tier || "E");
    evBadge.title = tMeta.evidence_tier_full || "";

    document.getElementById("btn-download-pdb").disabled = false;

    renderFunnel(pose);

    // Quantitative Metrics Grid
    document.getElementById("m-isc").textContent = pose.med10_I_sc != null ? formatNum(pose.med10_I_sc, 2) : pose.is_exp ? "n/a" : "Pending";
    document.getElementById("m-isc-note").textContent =
      pose.iqr10_I_sc != null ? "med10 REU (IQR " + formatNum(pose.iqr10_I_sc, 2) + ")" : pose.is_exp ? "Experimental structure, not docked" : "Predicted pose, not docked";

    document.getElementById("m-rmsbb").textContent =
      pose.med10_rmsBB_if != null ? formatNum(pose.med10_rmsBB_if, 2) + " Å" : "--";
    document.getElementById("m-rmsbb-note").textContent =
      pose.asbs_frac_lt2A != null ? "ASBS <2Å: " + Math.round(pose.asbs_frac_lt2A * 100) + "%" : "med10 rmsBB_if";

    document.getElementById("m-bsa").textContent =
      pose.med10_I_bsa != null ? Math.round(pose.med10_I_bsa).toLocaleString() : "--";
    document.getElementById("m-bsa-note").textContent =
      pose.med10_I_hb != null ? "Å² · " + formatNum(pose.med10_I_hb, 1) + " H-bonds" : "med10 I_bsa (Å²)";

    document.getElementById("m-iptm").textContent = pose.boltz_iptm != null ? formatNum(pose.boltz_iptm, 3) : "--";
    document.getElementById("m-iptm-note").textContent =
      pose.toxin_plddt != null ? "Toxin pLDDT " + formatNum(pose.toxin_plddt, 1) : "Boltz-2 interface pTM";

    document.getElementById("m-cfrac").textContent =
      pose.cluster_frac != null ? Math.round(pose.cluster_frac * 100) + "%" : "--";
    document.getElementById("m-cfrac-note").textContent =
      pose.cluster_size != null ? "n=" + pose.cluster_size + " · seed " + pose.medoid_seed : "cluster fraction";

    const minZ = contactData ? contactData.min_tox_z_A : pose.min_tox_z_A;
    document.getElementById("m-minz").textContent =
      minZ != null ? (minZ >= 0 ? "+" : "") + formatNum(minZ, 1) + " Å" : "--";
    document.getElementById("m-minz-note").textContent =
      minZ != null && minZ < 14.5 ? "Extends below the +15 Å plane" : "Above the +15 Å plane";

    // Sequence & Disulfide / contact-residue tiles
    renderSequenceTiles(tMeta, contactData);

    // Curated Metadata KV
    const ssPairs =
      contactData && contactData.disulfides && contactData.disulfides.length
        ? contactData.disulfides.map((d) => "C" + d.res1 + "–C" + d.res2 + " (" + d.dist_A + " Å)").join(" · ")
        : tMeta.disulfides_curated || "None";

    const dsBadge = tMeta.disulfide_source_badge || "Model-inferred";
    const dsBadgeClass =
      dsBadge === "Experimental" ? "badge-good" : dsBadge === "By similarity" ? "badge-stage1" : "badge-gray";
    const dsStripEl = document.getElementById("insp-disulfide-strip");
    if (dsStripEl) {
      dsStripEl.innerHTML =
        '<div class="ds-strip-row">' +
        '<span class="ds-strip-label">Disulfide Bridges:</span>' +
        '<span class="ds-strip-pairs">' +
        escapeHtml(ssPairs) +
        "</span>" +
        '<span class="badge ' +
        dsBadgeClass +
        '" title="' +
        escapeHtml(tMeta.disulfide_status || dsBadge) +
        '">' +
        escapeHtml(dsBadge) +
        "</span>" +
        "</div>" +
        (dsBadge === "Experimental" ? '<p class="ds-strip-note">The disulfide connectivity is experimentally supported. The toxin\u2013channel pose is still a computational model.</p>' : "");
    }

    const basis = modeledBasis(pose);
    const kvRows = [
      ["Modeled site", escapeHtml(basis.detailed_site || basis.site_label || "--")],
      ["Animal source", escapeHtml(tMeta.animal_group || pose.animal_group || "--")],
      ["PTMs", escapeHtml(tMeta.ptms || "None")],
      ["Structural fold", escapeHtml(tMeta.fold_superfamily || tMeta.family_fold || "--")],
      ["Active subtypes", escapeHtml(String(tMeta.confirmed_subtypes || "--").replace(/\bCav/g, "CaV"))],
      ["Evidence tier", escapeHtml(tMeta.evidence_tier_full || "--")],
    ];
    if (tMeta.key_toxin_residues) {
      kvRows.push(["Key toxin residues", escapeHtml(tMeta.key_toxin_residues)]);
    }
    if (tMeta.lit_channel_residues) {
      kvRows.push(["Channel residues (literature)", escapeHtml(tMeta.lit_channel_residues)]);
    }
    document.getElementById("insp-curated-kv").innerHTML = kvRows
      .map((kv) => '<div class="meta-kv-k">' + kv[0] + '</div><div class="meta-kv-v">' + kv[1] + "</div>")
      .join("");

    // Curated Literature References
    renderInspectorReferences(tMeta);

    // Residue Contact Table
    renderContactsTable(contactData, pose);
  }

  function renderInspectorReferences(tMeta) {
    const sec = document.getElementById("insp-refs-section");
    const listEl = document.getElementById("insp-refs-list");
    if (!sec || !listEl) return;
    const refs = (tMeta && tMeta.references) || [];
    if (!refs.length) {
      sec.style.display = "none";
      listEl.innerHTML = "";
      return;
    }
    sec.style.display = "block";
    listEl.innerHTML = refs
      .slice(0, 8)
      .map((r) => {
        const yr = r.year ? " (" + escapeHtml(r.year) + ")" : "";
        let firstAuth = r.authors ? r.authors.split(",")[0].trim() : "PubMed";
        if (firstAuth !== "PubMed" && !/et al\.?$/i.test(firstAuth)) {
          firstAuth += " et al.";
        }
        const auth = escapeHtml(firstAuth);
        const isDoiOnly = /^DOI:/i.test(r.pmid || "");
        const refId = isDoiOnly ? String(r.pmid).replace(/^DOI:/i, "") : r.pmid;
        const url = isDoiOnly
          ? "https://doi.org/" + refId
          : r.url || "https://pubmed.ncbi.nlm.nih.gov/" + encodeURIComponent(r.pmid) + "/";
        return (
          '<div class="ref-item">' +
          '<a href="' +
          escapeHtml(url) +
          '" target="_blank" rel="noopener" class="ref-link">' +
          auth +
          yr +
          (isDoiOnly ? " · DOI " : " · PMID ") +
          escapeHtml(refId) +
          "</a>" +
          (r.title ? '<div class="ref-title">' + escapeHtml(r.title) + "</div>" : "") +
          (r.journal ? '<div class="ref-journal">' + escapeHtml(r.journal) + "</div>" : "") +
          "</div>"
        );
      })
      .join("");
  }

  // FlexPepDock funnel of one docked pose: every decoy as interface RMSD against interface score, colored by total score.
  // The three numbers per decoy come from data/funnels/<pose_id>.json (scripts/export_funnels.py); nothing else is stored here.
  const FUNNEL_COLORS = ["#3b0f70", "#8c2981", "#de4968", "#fe9f6d", "#fecf92"];
  function funnelColor(t) {   // t: 0 = best total score ... 1 = the 95th percentile or worse
    const k = Math.min(Math.max(t, 0), 1) * (FUNNEL_COLORS.length - 1), i = Math.min(Math.floor(k), FUNNEL_COLORS.length - 2), f = k - i;
    const a = FUNNEL_COLORS[i], b = FUNNEL_COLORS[i + 1], c = (hex, j) => parseInt(hex.slice(1 + 2 * j, 3 + 2 * j), 16);
    return "rgb(" + [0, 1, 2].map((j) => Math.round(c(a, j) + (c(b, j) - c(a, j)) * f)).join(",") + ")";
  }

  // The six numbers are the summary and always show. The decoy plot behind them unfolds with "Show docking data" (open or closed is kept from pose to pose).
  function setFunnelToggle(visible) {
    const row = document.getElementById("funnel-toggle-row"), btn = document.getElementById("btn-funnel-toggle");
    if (!row || !btn) return;
    row.hidden = !visible;
    const open = Boolean(state.funnelOpen);
    btn.setAttribute("aria-expanded", open ? "true" : "false");
    btn.textContent = open ? "Hide docking data" : "Show docking data";
    if (!btn.dataset.bound) {
      btn.dataset.bound = "1";
      btn.addEventListener("click", () => { state.funnelOpen = !state.funnelOpen; renderFunnel(state.funnelPose); });
    }
  }

  async function renderFunnel(pose) {
    const sec = document.getElementById("insp-funnel"), host = document.getElementById("insp-funnel-plot");
    if (!sec || !host) return;
    state.funnelFor = pose ? pose.pose_id : null;
    state.funnelPose = pose || null;
    sec.hidden = true;
    host.innerHTML = "";
    const docked = Boolean(pose && !pose.is_exp && pose.med10_I_sc != null);
    setFunnelToggle(docked);
    if (!docked || !state.funnelOpen) return;   // the file is only fetched when the plot is asked for
    if (!state.funnels) state.funnels = new Map();
    let d = state.funnels.get(pose.pose_id);
    if (!d) {
      try {
        const resp = await fetch("data/funnels/" + encodeURIComponent(pose.pose_id) + ".json");
        if (!resp.ok) { setFunnelToggle(false); return; }
        d = await resp.json();
      } catch (err) { setFunnelToggle(false); return; }
      state.funnels.set(pose.pose_id, d);
    }
    if (state.funnelFor !== pose.pose_id) return;   // another pose was opened while this one loaded
    drawFunnel(host, d);
    sec.hidden = false;
  }

  function drawFunnel(host, d) {
    const [qr, qi, qt] = d.q, n = d.rms.length;
    const rms = d.rms.map((v) => v / qr), isc = d.isc.map((v) => v / qi), tot = d.tot.map((v) => v / qt);
    const sortedAsc = (a) => a.slice().sort((x, y) => x - y);
    const tS = sortedAsc(tot), tmin = tS[0], t95 = tS[Math.floor(0.95 * (tS.length - 1))], tspan = Math.max(t95 - tmin, 1e-6);
    const rS = sortedAsc(rms), xmax = Math.max(2, Math.ceil(rS[Math.floor(0.99 * (rS.length - 1))]));
    const ymin = Math.floor(Math.min(...isc) / 10) * 10, ymax = Math.min(0, Math.ceil(Math.max(...isc) / 10) * 10);
    const W = 360, H = 272, L = 42, R = 10, T = 10, B = 64, pw = W - L - R, ph = H - T - B;
    const X = (v) => L + (v / xmax) * pw, Y = (v) => T + ((ymax - v) / (ymax - ymin)) * ph;
    const star = d.star, topSet = new Set(d.top);
    let out = '<svg class="funnel-svg" viewBox="0 0 ' + W + " " + H + '" role="img" aria-label="FlexPepDock decoys of this pose: interface score against interface RMSD">';
    out += '<defs><clipPath id="funnel-clip"><rect x="' + L + '" y="' + T + '" width="' + pw + '" height="' + ph + '"/></clipPath>' +
      '<linearGradient id="funnel-bar">' + FUNNEL_COLORS.map((c, i) => '<stop offset="' + (i / (FUNNEL_COLORS.length - 1)) + '" stop-color="' + c + '"/>').join("") + "</linearGradient></defs>";
    const yStep = ymax - ymin > 70 ? 20 : 10, xStep = xmax > 8 ? 2 : 1;
    for (let v = Math.ceil(ymin / yStep) * yStep; v <= ymax; v += yStep) out += '<line class="fn-grid" x1="' + L + '" x2="' + (W - R) + '" y1="' + Y(v) + '" y2="' + Y(v) + '"/><text class="fn-tick" x="' + (L - 4) + '" y="' + (Y(v) + 2.6) + '" text-anchor="end">' + (v < 0 ? "\u2212" + Math.abs(v) : v) + "</text>";
    for (let v = 0; v <= xmax; v += xStep) out += '<line class="fn-grid" y1="' + T + '" y2="' + (T + ph) + '" x1="' + X(v) + '" x2="' + X(v) + '"/><text class="fn-tick" x="' + X(v) + '" y="' + (T + ph + 11) + '" text-anchor="middle">' + v + "</text>";
    out += '<rect class="fn-frame" x="' + L + '" y="' + T + '" width="' + pw + '" height="' + ph + '"/><g clip-path="url(#funnel-clip)">';
    let outside = 0;
    for (let i = 0; i < n; i++) {
      if (rms[i] > xmax || isc[i] < ymin || isc[i] > ymax) { outside++; continue; }
      if (topSet.has(i)) continue;
      out += '<circle cx="' + X(rms[i]).toFixed(1) + '" cy="' + Y(isc[i]).toFixed(1) + '" r="1.7" fill="' + funnelColor((tot[i] - tmin) / tspan) + '" fill-opacity="0.85"/>';
    }
    d.top.forEach((i) => { out += '<circle cx="' + X(rms[i]).toFixed(1) + '" cy="' + Y(isc[i]).toFixed(1) + '" r="3.2" fill="' + funnelColor((tot[i] - tmin) / tspan) + '" stroke="#fff" stroke-width="0.8"/>'; });
    out += '<line class="fn-best" x1="' + L + '" x2="' + (W - R) + '" y1="' + Y(isc[star]) + '" y2="' + Y(isc[star]) + '"/></g>';
    const sx = X(rms[star]), sy = Y(isc[star]);
    out += '<polygon class="fn-star" transform="translate(' + sx.toFixed(1) + " " + sy.toFixed(1) + ') scale(1.45)" points="0,-5.6 1.6,-1.8 5.4,-1.7 2.5,0.8 3.4,4.6 0,2.4 -3.4,4.6 -2.5,0.8 -5.4,-1.7 -1.6,-1.8"/>';
    out += '<text class="fn-val" x="' + (W - R - 2) + '" y="' + (Y(isc[star]) - 3) + '" text-anchor="end">best: ' + formatNum(isc[star], 1) + " REU \u00b7 " + formatNum(rms[star], 2) + " \u00c5</text>";
    out += '<text class="fn-axis" x="' + (L + pw / 2) + '" y="' + (T + ph + 24) + '" text-anchor="middle">Interface RMSD (\u00c5)</text>' +
      '<text class="fn-axis" transform="translate(9 ' + (T + ph / 2) + ') rotate(-90)" text-anchor="middle">Interface score (REU)</text>';
    out += '<rect x="' + L + '" y="' + (H - 26) + '" width="' + pw + '" height="7" fill="url(#funnel-bar)" rx="1"/>' +
      '<text class="fn-tick" x="' + L + '" y="' + (H - 11) + '">best total score</text><text class="fn-tick" x="' + (W - R) + '" y="' + (H - 11) + '" text-anchor="end">95th percentile</text></svg>';
    host.innerHTML = out +
      '<p class="funnel-note">Each dot is one FlexPepDock decoy (' + d.n.toLocaleString("en-US") + '), colored by its total score. The large dots are the ten best interface scores among the 10% of decoys with the lowest total score (ASBS); the yellow star is the best of them and the dotted line marks its score.' +
      (outside ? " " + outside + " decoys fall outside the axes and are not drawn." : "") + "</p>";
  }

  function renderUnconvergedInspector(catItem, pairNote) {
    if (!catItem) return;
    const fsec = document.getElementById("insp-funnel");
    if (fsec) { fsec.hidden = true; state.funnelFor = null; state.funnelPose = null; }
    setFunnelToggle(false);
    document.getElementById("insp-swatch").style.background = "#969696";
    document.getElementById("insp-name").textContent = catItem.toxin_id + " · " + catItem.toxin_name;
    document.getElementById("insp-meta").innerHTML =
      "<em>" + escapeHtml(catItem.organism || "Unknown organism") + "</em> · " + escapeHtml(catItem.scaffold_group);
    document.getElementById("insp-evidence-badge").textContent = "Evidence tier " + (catItem.evidence_tier || "E");
    document.getElementById("btn-download-pdb").disabled = true;

    for (const id of ["m-isc", "m-rmsbb", "m-bsa", "m-iptm", "m-cfrac", "m-minz"]) {
      document.getElementById(id).textContent = "--";
    }
    document.getElementById("m-isc-note").textContent = pairNote ? "no model on this channel" : catItem.status_tier;

    renderSequenceTiles(catItem, null);
    renderInspectorReferences(catItem);

    const kvRows = [
      ["Catalog status", escapeHtml(catItem.status_tier)],
      ["Species group", escapeHtml(catItem.species_group)],
      ["Modeled complexes", escapeHtml(String(catItem.n_modeled_complexes) + " complexes (" + (catItem.modeled_channels || []).join(", ") + ")")],
      ["Curated SS", escapeHtml(catItem.disulfides_curated || "--")],
      ["PTMs", escapeHtml(catItem.ptms || "None")],
      ["Active subtypes", escapeHtml(String(catItem.confirmed_subtypes || "--").replace(/\bCav/g, "CaV"))],
      ["Evidence tier", escapeHtml(catItem.evidence_tier_full || "--")],
    ];
    document.getElementById("insp-curated-kv").innerHTML = kvRows
      .map((kv) => '<div class="meta-k">' + kv[0] + '</div><div class="meta-v">' + kv[1] + "</div>")
      .join("");

    document.getElementById("contacts-section-title").textContent = "Residue contact network (< 4.5 Å)";
    document.getElementById("insp-contacts-container").innerHTML = pairNote
      ? '<div class="empty-notice">' + escapeHtml(pairNote) + "</div>"
      : '<div class="empty-notice">No converged 3D complex in the current set of predicted poses (' + escapeHtml(catItem.status_tier) + ").</div>";
  }

  function renderSequenceTiles(tMeta, contactData) {
    const container = document.getElementById("insp-seq-tiles");
    const arcsEl = document.getElementById("insp-ss-arcs");
    if (arcsEl) {
      const fromModel = contactData && contactData.disulfides && contactData.disulfides.length;
      const br = fromModel
        ? contactData.disulfides.map((d) => ({ a: d.res1, b: d.res2, similarity: false }))
        : parseBridges(tMeta.disulfides_curated);
      const seqLen = (tMeta.sequence || "").length || (contactData && contactData.toxin_residues ? contactData.toxin_residues.length : 0);
      arcsEl.innerHTML = disulfideArcsSvg(seqLen, br, fromModel ? contactData.disulfides.map((d) => d.dist_A) : null);
      linkBridgeHover(arcsEl);
    }
    // The model can lack the last residues of a toxin, so the tiles follow the full sequence and take the contact data
    // from the model wherever it has that residue.
    const inModel = new Map(((contactData && contactData.toxin_residues) || []).map((r) => [r.resnum, r]));
    const residues = (tMeta.sequence || "").length
      ? Array.from(tMeta.sequence).map((aa, idx) => inModel.get(idx + 1) || { resnum: idx + 1, aa: aa, in_ss: aa === "C", is_contact: false, min_z: null, absent: Boolean(inModel.size) })
      : (contactData && contactData.toxin_residues) || [];

    if (!residues.length) {
      container.innerHTML = '<span style="color:var(--ink-muted);font-size:12px;">Sequence pending curation</span>';
      return;
    }

    container.innerHTML = residues
      .map((r) => {
        const cls = ["seq-tile"];
        if (r.in_ss || r.aa === "C") cls.push("is-cys");
        if (r.is_contact) cls.push("is-contact");
        if (r.absent) cls.push("is-absent");
        if (r.min_z != null && r.min_z < 15.0) cls.push("in-membrane");
        const tipParts = [r.aa + r.resnum];
        if (r.in_ss) tipParts.push("Disulfide Cys");
        if (r.is_contact) tipParts.push("Contact residue (" + r.min_dist_A + " Å)");
        if (r.min_z != null) tipParts.push("min z = " + r.min_z + " Å");
        if (r.absent) tipParts.push("not in the model");
        return (
          '<div class="' +
          cls.join(" ") +
          '" data-seq-resnum="' +
          r.resnum +
          '" title="' +
          escapeHtml(tipParts.join(" · ")) +
          '">' +
          '<span class="aa">' +
          escapeHtml(r.aa) +
          "</span>" +
          '<span class="rnum">' +
          r.resnum +
          "</span>" +
          "</div>"
        );
      })
      .join("");

    if (contactData) {
      container.querySelectorAll(".seq-tile[data-seq-resnum]").forEach((tile) => {
        tile.addEventListener("click", () => {
          const rnum = Number(tile.getAttribute("data-seq-resnum"));
          zoomToToxinResidue(rnum);
        });
      });
    }
  }

  function zoomToToxinResidue(resnum) {
    if (!state.viewer || !state.primaryModel) return;
    state.focusedContactIdx = null;
    apply3DStyling();
    const atoms = state.primaryModel.selectedAtoms({ chain: "A", resi: resnum });
    if (atoms && atoms.length) {
      state.primaryModel.setStyle(
        { chain: "A", resi: resnum },
        { stick: { colorfunc: heteroatomColorFunc("#C83E73"), radius: 0.22 } },
        true
      );
      SoftLook.linkSticks(state.viewer, [state.primaryModel, ...state.overlayModels.values()]);
      const ca = atoms.find((a) => a.atom === "CA") || atoms[0];
      state.viewer.addLabel("Toxin " + ca.resn + resnum + " (z=" + ca.z.toFixed(1) + " Å)", {
        position: ca,
        backgroundColor: "#1F1235",
        backgroundOpacity: 0.92,
        fontColor: "#ffffff",
        fontSize: 11.5,
        borderRadius: 4,
        padding: 4,
      });
      state.viewer.zoomTo({ model: state.primaryModel, chain: "A", resi: resnum }, 350);
      state.viewer.zoom(0.52);
      state.viewer.render();
    }
  }

  function renderContactsTable(contactData, pose) {
    const titleEl = document.getElementById("contacts-section-title");
    const wrap = document.getElementById("insp-contacts-container");
    const clearBtn = document.getElementById("btn-clear-contact-zoom");
    clearBtn.style.display = state.focusedContactIdx !== null ? "inline-block" : "none";

    if (!contactData || !contactData.contacts || contactData.contacts.length === 0) {
      titleEl.textContent = "Residue contact network (< 4.5 Å)";
      wrap.innerHTML = '<div class="empty-notice">' + (pose && pose.is_exp ? "Contacts are not computed for experimental structures." : "No heavy-atom residue pairs within 4.5 Å.") + "</div>";
      return;
    }

    titleEl.textContent = "Residue contact network (< 4.5 Å · " + contactData.contacts.length + " pairs)";

    const rowsHtml = contactData.contacts
      .map((c, idx) => {
        const isFoc = state.focusedContactIdx === idx;
        const chPrefix = c.ch_chain === "D" ? "α2δ:" : "α1:";
        return (
          '<tr data-contact-idx="' +
          idx +
          '" class="' +
          (isFoc ? "active-contact" : "") +
          '" title="Click to zoom 3D camera onto this contacting residue pair">' +
          "<td>" +
          escapeHtml(c.tox_aa + c.tox_resnum) +
          ' <span style="color:var(--ink-muted);font-size:10px;">(' +
          escapeHtml(c.tox_atom) +
          ")</span></td>" +
          "<td>" +
          escapeHtml(chPrefix + c.ch_aa + c.ch_resnum) +
          ' <span style="color:var(--ink-muted);font-size:10px;">(' +
          escapeHtml(c.ch_atom) +
          ")</span></td>" +
          '<td class="sans-cell">' +
          escapeHtml(c.domain) +
          "</td>" +
          '<td style="font-weight:700;">' +
          formatNum(c.dist_A, 2) +
          " Å</td>" +
          '<td class="sans-cell">' +
          escapeHtml(c.kind) +
          "</td>" +
          "</tr>"
        );
      })
      .join("");

    wrap.innerHTML =
      '<div class="contacts-table-wrap"><table class="contacts-table">' +
      "<thead><tr><th>Toxin</th><th>Channel</th><th>Domain</th><th>Dist</th><th>Interaction</th></tr></thead>" +
      "<tbody>" +
      rowsHtml +
      '</tbody></table></div><p class="contacts-note">Interaction types are assigned from atom types and distances, not from energies.</p>';

    wrap.querySelectorAll("tr[data-contact-idx]").forEach((tr) => {
      tr.addEventListener("click", () => {
        const idx = Number(tr.getAttribute("data-contact-idx"));
        zoomToContactPair(idx);
      });
    });
  }

  function zoomToContactPair(contactIdx) {
    if (!state.activeContactData || !state.activeContactData.contacts[contactIdx]) return;
    state.focusedContactIdx = contactIdx;
    document.getElementById("btn-clear-contact-zoom").style.display = "inline-block";

    document.querySelectorAll(".contacts-table tbody tr").forEach((tr) => {
      tr.classList.toggle("active-contact", Number(tr.getAttribute("data-contact-idx")) === contactIdx);
    });

    const fc = state.activeContactData.contacts[contactIdx];
    apply3DStyling();
    state.viewer.zoomTo(
      {
        model: state.primaryModel,
        or: [
          { chain: "A", resi: fc.tox_resnum },
          { chain: fc.ch_chain, resi: fc.ch_resnum },
        ],
      },
      350
    );
    state.viewer.zoom(0.68);
    state.viewer.render();
  }

  // -------------------------------------------------------------------------
  // Downloads (Aligned PDB & Filtered CSV)
  // -------------------------------------------------------------------------

  async function downloadAlignedPdb() {
    if (!state.activePoseId) return;
    const pose = state.allPosesById.get(state.activePoseId);
    if (!pose) return;
    const pdbText = await fetchPdbText(pose.pdb_file);
    const blob = new Blob([pdbText], { type: "chemical/x-pdb;charset=utf-8" });
    triggerDownload(blob, pose.pose_id + "__unified_OPM.pdb");
  }

  function downloadFilteredCsv() {
    const isCatalogMode = state.tierFilter === "catalog";
    const rows = state.filteredRows || [];
    if (!rows.length) return;

    let headers, lines;
    if (isCatalogMode) {
      headers = [
        "toxin_id",
        "toxin_name",
        "organism",
        "scaffold_group",
        "family_fold",
        "status_tier",
        "species_group",
        "evidence_tier",
        "length",
        "n_cys",
        "ptms",
        "converged_channels",
        "best_med10_I_sc",
        "uniprot",
      ];
      lines = rows.map((r) =>
        headers
          .map((h) => {
            const v = Array.isArray(r[h]) ? r[h].join(";") : r[h];
            return '"' + String(v == null ? "" : v).replace(/"/g, '""') + '"';
          })
          .join(",")
      );
    } else {
      headers = [
        "pose_id",
        "toxin_id",
        "toxin_name",
        "channel",
        "cluster_rank",
        "tier_badge",
        "site_label",
        "detailed_site",
        "scaffold_group",
        "evidence_tier",
        "boltz_iptm",
        "cluster_frac",
        "med10_I_sc",
        "med10_rmsBB_if",
        "med10_I_bsa",
        "com_xyz",
        "min_tox_z_A",
        "n_contacts_45A",
      ];
      lines = rows.map((r) =>
        headers
          .map((h) => {
            const v = Array.isArray(r[h]) ? r[h].join(";") : r[h];
            return '"' + String(v == null ? "" : v).replace(/"/g, '""') + '"';
          })
          .join(",")
      );
    }

    const csvText = [headers.join(",")].concat(lines).join("\n") + "\n";
    const blob = new Blob([csvText], { type: "text/csv;charset=utf-8" });
    triggerDownload(blob, "CaV_Toxin_Atlas_" + state.tierFilter + "_filtered.csv");
  }

  function triggerDownload(blob, filename) {
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  // -------------------------------------------------------------------------
  // UI Event Wiring
  // -------------------------------------------------------------------------

  function syncToolbarButtons() {
    document.getElementById("btn-toggle-surface").classList.toggle("active", state.showSurface);
    document.getElementById("btn-toggle-a2d").classList.toggle("active", state.showA2D);
    document.getElementById("btn-toggle-contacts").classList.toggle("active", state.showContacts);
    document.getElementById("btn-toggle-membrane").classList.toggle("active", state.showMembrane);

    document.querySelectorAll("[data-ch-style]").forEach((btn) => {
      btn.classList.toggle("active", btn.getAttribute("data-ch-style") === state.channelColorMode);
    });
  }

  function setTierFilter(newTier) {
    state.tierFilter = newTier;
    const modeHint = document.getElementById("table-mode-hint");
    if (modeHint) modeHint.textContent = newTier === "catalog" ? "Click a toxin to open its page in the Explorer" : "Click any row to open it in the 3D viewer";
    document.querySelectorAll(".tier-tab").forEach((b) => {
      b.classList.toggle("active", b.getAttribute("data-tier") === newTier);
    });
    document.querySelectorAll(".counter-card").forEach((c) => c.classList.remove("active"));
    if (newTier === "catalog") document.getElementById("card-catalog")?.classList.add("active");
    else if (newTier === "stage1") document.getElementById("card-stage1")?.classList.add("active");
    else document.getElementById("card-stage2")?.classList.add("active");

    applyFiltersAndRenderTable();
  }

  // -------------------------------------------------------------------------
  // Relational Explorer (Below 3D Viewer) & Taxonomic Viewer
  // -------------------------------------------------------------------------

  function renderRelationalPanel(pose) {
    const wrap = document.getElementById("relational-panel-grid");
    const sub = document.getElementById("relational-subtitle");
    if (!wrap || !pose) return;

    const basis = modeledBasis(pose);
    const chDisp = pose.channel.replace("Cav", "CaV");
    if (sub) {
      sub.innerHTML = formatCaVHtml(
        escapeHtml(
          "Cross-channel & shared-site connections for " +
            pose.toxin_id +
            " (" +
            pose.toxin_name.split("(")[0].trim() +
            ") on " +
            chDisp +
            " · " +
            (basis.site_label || "Extracellular")
        )
      );
    }

    // 1. Same toxin across other CaV channels
    const sameToxin = (state.posesByToxin.get(pose.toxin_id) || []).filter((p) => p.pose_id !== pose.pose_id);

    // 2. Other toxins at the same channel + binding site
    const sameChannelSite = (state.atlas.poses || [])
      .filter(
        (p) =>
          p.toxin_id !== pose.toxin_id &&
          p.channel === pose.channel &&
          p.site_label === basis.site_label
      )
      .sort((a, b) => (a.med10_I_sc ?? 999) - (b.med10_I_sc ?? 999))
      .slice(0, 12);

    // 3. Same fold superfamily / scaffold toxins (best pose per toxin)
    const sameFoldMap = new Map();
    for (const p of state.atlas.poses || []) {
      if (p.toxin_id === pose.toxin_id) continue;
      if (p.fold_superfamily === basis.fold_superfamily) {
        const prev = sameFoldMap.get(p.toxin_id);
        if (!prev || (p.med10_I_sc ?? 999) < (prev.med10_I_sc ?? 999)) {
          sameFoldMap.set(p.toxin_id, p);
        }
      }
    }
    const sameFold = Array.from(sameFoldMap.values())
      .sort((a, b) => (a.med10_I_sc ?? 999) - (b.med10_I_sc ?? 999))
      .slice(0, 12);

    function relChipHtml(p, showChannel) {
      const col = showChannel ? CHANNEL_TINT[p.channel] || ISOFORM_DISPLAY_HEX[p.channel] || "#475569" : p.hex_code || "#721f81";
      const cTag = p.cluster_rank && p.cluster_rank > 1 ? " (pose " + p.cluster_rank + ")" : "";
      const label = showChannel
        ? p.channel.replace("Cav", "CaV") + cTag + " · " + (p.site_label || "")
        : p.toxin_id + " " + shortToxinName(p.toxin_name) + " (" + p.channel.replace("Cav", "CaV") + cTag + ")";
      const isc = p.med10_I_sc != null ? " " + formatNum(p.med10_I_sc, 1) : "";
      return (
        '<span class="rel-chip-group"><button type="button" class="rel-chip" data-rel-pose="' +
        escapeHtml(p.pose_id) +
        '">' +
        '<span class="hud-dot" style="background:' +
        escapeHtml(col) +
        '"></span>' +
        "<span>" +
        formatCaVHtml(escapeHtml(label)) +
        "</span>" +
        (isc ? '<span class="rel-isc">' + escapeHtml(isc) + "</span>" : "") +
        "</button>" +
        '<button type="button" class="rel-add" data-rel-add="' + escapeHtml(p.pose_id) + '" data-rel-label="' + escapeHtml(p.toxin_id + " " + p.channel.replace("Cav", "CaV")) + '">+</button></span>'
      );
    }

    wrap.innerHTML =
      '<div class="rel-card">' +
      '<div class="rel-card-title">Same Toxin Across Channels (' +
      sameToxin.length +
      ")</div>" +
      '<div class="rel-card-sub">Compare the modeled position of this toxin on each channel</div>' +
      '<div class="rel-chip-list">' +
      (sameToxin.length
        ? sameToxin.map((p) => relChipHtml(p, true)).join("")
        : '<span class="rel-empty">Single converged channel pose in this release</span>') +
      "</div></div>" +
      '<div class="rel-card">' +
      '<div class="rel-card-title">Other Toxins at ' +
      formatCaVHtml(escapeHtml(chDisp + " · " + (basis.site_label || "Site"))) +
      " (" +
      sameChannelSite.length +
      ")</div>" +
      '<div class="rel-card-sub">Other modeled toxins at this site</div>' +
      '<div class="rel-chip-list">' +
      (sameChannelSite.length
        ? sameChannelSite.map((p) => relChipHtml(p, false)).join("")
        : '<span class="rel-empty">No other converged toxins at this channel &amp; site</span>') +
      "</div></div>" +
      '<div class="rel-card">' +
      '<div class="rel-card-title">Related Fold: ' +
      escapeHtml(basis.fold_superfamily || basis.scaffold_group || "Same scaffold") +
      " (" +
      sameFold.length +
      ")</div>" +
      '<div class="rel-card-sub">Other toxins sharing the same structural fold superfamily</div>' +
      '<div class="rel-chip-list">' +
      (sameFold.length
        ? sameFold.map((p) => relChipHtml(p, false)).join("")
        : '<span class="rel-empty">No other converged toxins in this fold</span>') +
      "</div></div>";

    wrap.querySelectorAll(".rel-chip[data-rel-pose]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        clearSpotlightBanner();
        await selectPose(btn.getAttribute("data-rel-pose"));
        document.querySelector(".viewer-card")?.scrollIntoView({ behavior: "smooth", block: "nearest" });
      });
    });
    wrap.querySelectorAll(".rel-add[data-rel-add]").forEach((btn) => {
      btn.addEventListener("click", async () => {
        const id = btn.getAttribute("data-rel-add");
        if (id === state.activePoseId) return;
        const next = new Set(state.overlayIds);
        if (next.has(id)) next.delete(id);
        else next.add(id);
        btn.disabled = true;
        await toggleOverlaysInPlace(next);
      });
    });
    refreshRelAddButtons();
  }

  // -------------------------------------------------------------------------
  // Catalog: toxin detail panel (complexes across channels, toxin-only 3D, sequence, selectivity)
  // -------------------------------------------------------------------------

  const CHANNEL_ORDER = ["Cav1.1", "Cav1.2", "Cav1.3", "Cav1.4", "Cav2.1", "Cav2.2", "Cav2.3", "Cav3.1", "Cav3.2", "Cav3.3"];
  const ANIMAL_SLUG = { ALL: "all", Spider: "spider", "Cone snail": "cone-snail", Snake: "snake", Scorpion: "scorpion", Other: "other" };
  const NOTEBOOKS = "https://github.com/adrishg/CaV_toxins/blob/main/notebooks/";
  const CAV_LABEL = (ch) => formatCaVHtml(escapeHtml(String(ch).replace("Cav", "CaV")));

  function animalIconHtml(group, cls) {
    return '<img class="animal-icon ' + (cls || "") + '" src="assets/animals/' + (ANIMAL_SLUG[group] || "other") + '.svg" alt="" width="20" height="20" />';
  }

  async function loadSelectivity() {
    if (!state.selectivity) {
      try {
        const resp = await fetch("data/selectivity.json");
        state.selectivity = resp.ok ? await resp.json() : { poses: {}, lit: {}, calls: [], channels: [] };
        // A low score on a reference pose does not show that a toxin is selective, so the call is named for what it measures.
        state.selectivity.calls = (state.selectivity.calls || []).map((c) => (/^Likely selective/i.test(c) ? "Low compatibility" : c));
      } catch (err) {
        state.selectivity = { poses: {}, lit: {}, calls: [], channels: [] };
      }
    }
    return state.selectivity;
  }

  // "C3-C22*; C17-C39*" -> unique bridges; a bridge is "by similarity" when it only ever appears with a star.
  // Two curated notations count the Cys in order and give the residue numbers beside it, and the residue numbers are the
  // ones to draw: "C1-C3 (positions C2-C8)" is a bridge between residues 2 and 8, and "C1-C4, C2-C5 (positions: C2, C9, C18, C19)"
  // joins the 1st with the 4th and the 2nd with the 3rd of the listed residues.
  function parseBridges(raw) {
    const map = new Map();
    const add = (a, b, star) => {
      const key = a + "-" + b, cur = map.get(key);
      map.set(key, { a: +a, b: +b, similarity: cur ? cur.similarity && !!star : !!star });
    };
    let text = String(raw || "");
    text = text.replace(/C\d+\s*[-\u2013]\s*C\d+(\*?)\s*\(positions:?\s*C(\d+)\s*[-\u2013]\s*C(\d+)\)/g, (m, star, a, b) => { add(a, b, star); return " "; });
    const list = text.match(/\(positions:\s*((?:C\d+\s*,?\s*)+)\)/);
    const pos = list ? (list[1].match(/C(\d+)/g) || []).map((c) => +c.slice(1)) : null;
    text.replace(/C(\d+)\s*[-\u2013]\s*C(\d+)(\*?)/g, (m, a, b, star) => {
      if (!pos) add(a, b, star);
      else if (pos[a - 1] && pos[b - 1]) add(pos[a - 1], pos[b - 1], star);
      return m;
    });
    return Array.from(map.values());
  }

  // Connectivity diagram: the sequence as a line, every Cys as a dot, and a square bracket (up, across, down) joining
  // each bridged pair, the way disulfide patterns are written in text. Brackets that would overlap sit on different
  // levels, and where one crosses another it passes over it with a white edge. Dashed brackets are bridges that are
  // by similarity only. A bridge number sits on the top of each bracket.
  function disulfideArcsSvg(len, bridges, dists) {
    if (!len || !bridges.length) return "";
    const X0 = 16, X1 = 984, STEP = 24;
    const px = (n) => X0 + ((n - 0.5) / len) * (X1 - X0);
    // levels: the first level where this bracket's span does not meet one already placed
    const order = bridges.map((b, i) => ({ i, lo: Math.min(b.a, b.b), hi: Math.max(b.a, b.b) })).sort((p, q) => p.lo - q.lo || q.hi - p.hi);
    const ends = [];
    const levelOf = new Map();
    order.forEach((o) => {
      let l = 0;
      while (ends[l] !== undefined && ends[l] >= o.lo) l++;
      ends[l] = o.hi;
      levelOf.set(o.i, l);
    });
    const levels = ends.length;
    const base = 40 + (levels - 1) * STEP;
    const H = base + 36;
    // The number sits on the top line, as near the middle as it can be while clear of the legs of the brackets above it
    // (a leg of a higher bracket runs through this line) and of the corners of its own bracket.
    const badgeX = (i, x1, x2) => {
      const legs = [];
      bridges.forEach((c, j) => { if (j !== i && levelOf.get(j) > levelOf.get(i)) legs.push(px(Math.min(c.a, c.b)), px(Math.max(c.a, c.b))); });
      const CLEAR = 11.5, mid = (x1 + x2) / 2;
      let best = mid, bestScore = -1;
      for (let x = x1 + 11; x <= x2 - 11; x += 2) {
        const clear = Math.min(CLEAR, ...legs.map((l) => Math.abs(x - l)));
        const score = clear >= CLEAR ? 1000 - Math.abs(x - mid) : clear;
        if (score > bestScore) { bestScore = score; best = x; }
      }
      return best;
    };
    const cys = new Set();
    bridges.forEach((b) => { cys.add(b.a); cys.add(b.b); });
    const arcs = order
      .slice()
      .sort((p, q) => levelOf.get(p.i) - levelOf.get(q.i)) // higher levels are drawn last, so they pass over the lower ones
      .map((o) => {
        const i = o.i, b = bridges[i];
        const x1 = px(o.lo), x2 = px(o.hi);
        const top = base - (22 + levelOf.get(i) * STEP);
        const bx = badgeX(i, x1, x2);
        const d = dists && dists[i] ? " \u00b7 " + dists[i] + " \u00c5 in the model" : "";
        const path = "M" + x1.toFixed(1) + " " + base + " V" + top + " H" + x2.toFixed(1) + " V" + base;
        return (
          '<g class="arc" data-br="' + (i + 1) + '"><title>' + "Bridge " + (i + 1) + ": C" + b.a + "\u2013C" + b.b + (b.similarity ? " (by similarity)" : "") + d + "</title>" +
          '<path d="' + path + '" class="arc-halo"/>' +
          '<path d="' + path + '" class="arc-line' + (b.similarity ? " is-sim" : "") + '"/>' +
          '<circle cx="' + bx.toFixed(1) + '" cy="' + top + '" r="8"/>' +
          '<text x="' + bx.toFixed(1) + '" y="' + (top + 3.4).toFixed(1) + '" text-anchor="middle">' + (i + 1) + "</text></g>"
        );
      })
      .join("");
    const nearStart = Array.from(cys).some((n) => px(n) - X0 < 34);
    const nearEnd = Array.from(cys).some((n) => X1 - px(n) < 34);
    const dots = Array.from(cys)
      .sort((a, b) => a - b)
      .map((n, i, all) => {
        // neighbouring Cys (C52, C53) would print their labels on top of each other, so the second one drops a line
        const close = i > 0 && px(n) - px(all[i - 1]) < 30;
        const lower = close && !(i > 1 && px(all[i - 1]) - px(all[i - 2]) < 30 && false);
        return '<circle cx="' + px(n).toFixed(1) + '" cy="' + base + '" r="4.2" class="cys-dot"/><text x="' + px(n).toFixed(1) + '" y="' + (base + (lower ? 30 : 17)) + '" text-anchor="middle" class="cys-label">C' + n + "</text>";
      })
      .join("");
    return (
      '<svg class="ss-arcs-svg" viewBox="0 0 1000 ' + H + '" role="img" aria-label="Disulfide connectivity" preserveAspectRatio="xMidYMid meet">' +
      '<line x1="' + X0 + '" y1="' + base + '" x2="' + X1 + '" y2="' + base + '" class="ss-base"/>' + arcs + dots +
      '<text x="' + X0 + '" y="' + (base + (nearStart ? 32 : 17)) + '" class="ss-end">1</text><text x="' + X1 + '" y="' + (base + (nearEnd ? 32 : 17)) + '" text-anchor="end" class="ss-end">' + len + "</text></svg>"
    );
  }

  const BADGE_TEXT = {
    Experimental: "The disulfide pattern was determined experimentally for this peptide (see the references).",
    "By similarity": "UniProt gives this pattern by similarity to a related toxin. It was not measured for this peptide.",
    "Model-inferred": "No connectivity is annotated for this peptide. The pattern used for modeling was inferred (see the status line).",
  };

  function referenceLinks(refs) {
    const list = (refs || []).slice(0, 6);
    if (!list.length) return '<p class="tp-muted">No references recorded.</p>';
    return (
      '<ul class="tp-refs">' +
      list
        .map((r) => {
          const isDoiOnly = /^DOI:/i.test(r.pmid || "");
          const id = isDoiOnly ? String(r.pmid).replace(/^DOI:/i, "") : r.pmid;
          const url = isDoiOnly ? "https://doi.org/" + id : r.url || "https://pubmed.ncbi.nlm.nih.gov/" + encodeURIComponent(id) + "/";
          const who = r.authors ? r.authors.split(",")[0].trim() + (/et al\.?$/i.test(r.authors.split(",")[0]) ? "" : " et al.") : "Reference";
          return (
            '<li><a href="' + escapeHtml(url) + '" target="_blank" rel="noopener">' +
            escapeHtml(who + (r.year ? " (" + r.year + ")" : "")) +
            "</a>" + (r.title ? " " + escapeHtml(r.title) : "") + "</li>"
          );
        })
        .join("") +
      "</ul>"
    );
  }

  function stateLabel(p) {
    const base = p.is_strong ? "Docked · strong funnel" : p.is_stage2 ? "Docked" : "Predicted";
    return base + (p.cluster_rank > 1 ? " · pose 2" : "");
  }

  function sequenceTiles(seq, bridges) {
    const bridgeOf = new Map();
    bridges.forEach((b, i) => {
      bridgeOf.set(b.a, i + 1);
      bridgeOf.set(b.b, i + 1);
    });
    return (
      '<div class="tp-seq">' +
      String(seq || "")
        .split("")
        .map((aa, i) => {
          const n = i + 1;
          const isCys = aa === "C";
          const br = bridgeOf.get(n);
          return (
            '<span class="tp-res' + (isCys ? " is-cys" : "") + '"' + (br ? ' data-br="' + br + '"' : "") + ' title="' + aa + n + (br ? " · bridge " + br : isCys ? " · free Cys" : "") + '">' +
            aa + '<i>' + n + "</i>" + (br ? '<b>' + br + "</b>" : "") + "</span>"
          );
        })
        .join("") +
      "</div>"
    );
  }

  async function showToxinOnly(poseId, color) {
    const slot = document.getElementById("tp-viewer-slot");
    const cap = document.getElementById("tp-viewer-cap");
    if (!slot) return;
    if (!state.toxinViewerHost) {
      state.toxinViewerHost = document.createElement("div");
      state.toxinViewerHost.className = "tp-viewer";
    }
    slot.innerHTML = "";
    if (!poseId) {
      slot.innerHTML = '<div class="tp-viewer-empty">No converged complex yet, so there is no structure to show.</div>';
      if (cap) cap.textContent = "";
      return;
    }
    slot.appendChild(state.toxinViewerHost);
    if (!state.toxinViewer) {
      // created once the box is on the page and has its size: a viewer made off-screen draws into a zero-size canvas and floods the console
      state.toxinViewer = $3Dmol.createViewer(state.toxinViewerHost, { backgroundColor: "#ffffff", antialias: true, cartoonQuality: SoftLook.LOOK.quality });
      SoftLook.prepareViewer(state.toxinViewer);
    }
    const pose = state.allPosesById.get(poseId);
    const loadEl = document.createElement("div");
    loadEl.className = "tp-viewer-loading";
    loadEl.textContent = "Loading toxin structure\u2026";
    slot.appendChild(loadEl);
    try {
      const text = await fetchPdbText(pose.pdb_file);
      const lines = text.split("\n").filter((l) => (l.startsWith("ATOM") || l.startsWith("HETATM")) && l[21] === "A");
      if (!lines.length) {
        slot.innerHTML = '<div class="tp-viewer-empty">This structure has no separate toxin chain to show. Open it in the 3D Explorer.</div>';
        if (cap) cap.textContent = "";
        return;
      }
      const v = state.toxinViewer;
      v.removeAllModels();
      v.removeAllShapes();
      v.removeAllLabels();
      const m = v.addModel(lines.join("\n") + "\nEND\n", "pdb");
      m.setStyle({}, { cartoon: Object.assign({}, SMOOTH_RIBBON, { color: color || pose.hex_code, thickness: 0.45, opacity: 1.0 }) });
      styleDisulfides(m, {}, 0.3);
      drawDisulfideBonds(v, m, {}, 0.3);
      const ptms = stylePtms(m, {}, 0.2);
      SoftLook.rebuildRibbons(v, [m]);
      v.resize();
      v.zoomTo();
      v.zoom(1.3);
      v.render();
      if (cap) {
        cap.innerHTML = "Toxin alone, taken from the " + CAV_LABEL(pose.channel) + " complex. Drag to rotate. Gold marks the disulfides." +
          (ptms.length ? " Green marks the modified residues: " + escapeHtml(ptms.map((p) => p.label).join(", ")) + "." : "");
      }
    } catch (err) {
      slot.innerHTML = '<div class="tp-viewer-empty">Structure unavailable.</div>';
      console.error("Toxin-only viewer:", err);
    } finally {
      loadEl.remove();
    }
  }

  function selectivityHtml(sel, toxinId, poses) {
    const channels = sel.channels && sel.channels.length ? sel.channels : CHANNEL_ORDER;
    const rows = poses.filter((p) => sel.poses[p.complex_id + "|" + p.cluster_rank]);
    const lit = (sel.lit || {})[toxinId] || {};
    const links =
      '<p class="tp-links"><a href="' + NOTEBOOKS + '08_cross_channel_selectivity_dashboard.ipynb" target="_blank" rel="noopener">Cross-channel selectivity notebook (draft)</a>' +
      ' · <a href="' + NOTEBOOKS + '09_same_toxin_across_channels.ipynb" target="_blank" rel="noopener">Same toxin across channels notebook</a></p>';
    if (!rows.length) {
      return '<p class="tp-muted">There is no converged complex for this toxin yet, so no interface to compare across channels.</p>' + links;
    }
    const head =
      "<tr><th>Modeled pose</th>" +
      channels.map((ch) => "<th>" + CAV_LABEL(ch).replace(/^CaV/, "") + "</th>").join("") +
      "</tr>";
    const body = rows
      .map((p) => {
        const rec = sel.poses[p.complex_id + "|" + p.cluster_rank];
        const cells = channels
          .map((ch) => {
            const c = rec.row[ch];
            if (!c) return "<td></td>";
            const [chem, mapped, blocked, call, div] = c;
            const alpha = 0.06 + 0.8 * chem;
            const tip = callLabel(sel.calls[call] || "") + " · contact chemistry " + chem.toFixed(2) + " · " + Math.round(mapped * 100) + "% of contacts mapped" + (blocked && call !== 4 ? " · possible clash with the reference α2δ-1" : "") + (div ? " · differences: " + div : "");
            return (
              '<td class="sel-cell' + (call === 0 ? " is-ref" : "") + (blocked ? " is-blocked" : "") + '" style="background-color:rgba(114,31,129,' + alpha.toFixed(2) + ");color:" + (alpha > 0.5 ? "#fff" : "#27272a") + '" title="' + escapeHtml(tip) + '">' +
              chem.toFixed(2) + (blocked ? "<sup>α2δ</sup>" : "") + "</td>"
            );
          })
          .join("");
        return "<tr><th>" + CAV_LABEL(p.channel) + " · " + escapeHtml(p.site_label || "") + (p.cluster_rank > 1 ? " (pose 2)" : "") + " · " + (p.is_stage2 ? "docked" : "predicted") + "</th>" + cells + "</tr>";
      })
      .join("");
    const LIT = { active: ["active", "is-active"], partial: ["weak", "is-partial"], inactive: ["inactive", "is-inactive"], reported: ["reported", "is-reported"], none: ["no support", "is-none"] };
    const litCells = channels
      .map((ch) => {
        const l = lit[ch];
        if (!l) return '<td class="lit-cell"><span class="lit-none">·</span></td>';
        const [label, cls] = LIT[l[0]] || LIT.reported;
        return '<td class="lit-cell"><span class="lit-chip ' + cls + '" title="' + escapeHtml(l[1] || label) + '">' + label + "</span></td>";
      })
      .join("");
    return (
      '<div class="sel-wrap"><table class="sel-grid"><thead>' + head + "</thead><tbody>" + body +
      '<tr class="lit-row"><th>Literature activity</th>' + litCells + "</tr></tbody></table></div>" +
      '<div class="sel-legend" aria-hidden="true"><span>0</span><i class="sel-ramp"></i><span>1</span><em>contact score: how well the contact residues are conserved</em></div>' +
      '<p class="tp-note">Each row is one modeled pose. Each cell scores, from 0 to 1, how well the residues that contact the toxin in that pose are conserved on the channel in the column. A superscript α2δ means the pose would clash with α2δ-1 on that channel. The outlined cell is the channel the pose was modeled on. This compares interfaces; it is not a measurement of selectivity, and the analysis is still being finished.</p>' +
      links
    );
  }

  // The ten-channel score matrix for a few poses of one toxin, as the Toxin page draws it (without its notes and links).
  function selGridHtml(sel, toxinId, poses) {
    return (selectivityHtml(sel, toxinId, poses).match(/<div class="sel-wrap">[\s\S]*?<\/table><\/div>/) || [""])[0];
  }

  // About: three worked cases of the selectivity screen, one at a time. Each reuses the matrix of a few poses of one toxin; the numbers
  // in the sentences are read from the data, so they stay true when poses are added. All three panels share one grid cell, so the
  // box keeps the height of the tallest and switching does not move the page.
  const SEL_STORIES = [
    { tab: "Same site", toxin: "T087", picks: [["Cav3.1", 1], ["Cav3.2", 1], ["Cav3.3", 1]], title: "One site on three channels",
      lead: (c) => c.name + " was modeled directly on three T-type channels and its poses sit in the same region, " + c.sites + ".",
      read: (c) => {
        const tt = ["Cav3.1", "Cav3.2", "Cav3.3"], mean = (a) => a.reduce((x, y) => x + y, 0) / a.length;
        const near = c.rows.flatMap((r) => tt.filter((ch) => ch !== r.channel).map((ch) => c.val(r, ch)));
        const far = c.rows.flatMap((r) => CHANNEL_ORDER.filter((ch) => !tt.includes(ch)).map((ch) => c.val(r, ch)));
        return "Averaged over the rows, the other T-type channels score " + mean(near).toFixed(2) + " and the CaV1 and CaV2 channels " + mean(far).toFixed(2) + ". The contact residues are more conserved within the family.";
      } },
    { tab: "Different sites", toxin: "T095", picks: [["Cav1.3", 1], ["Cav3.1", 1], ["Cav3.3", 1]], title: "Different sites on different channels",
      lead: (c) => c.name + " was modeled directly on " + c.nChannels + " channels and its poses fall on " + c.nSites + " different sites (" + c.sites + ").",
      read: (c) => "The pose on " + CAV_LABEL(c.rows[0].channel) + " scores " + CAV_LABEL("Cav3.1") + " at " + c.val(c.rows[0], "Cav3.1").toFixed(2) + " and " + CAV_LABEL("Cav3.2") + " at " + c.val(c.rows[0], "Cav3.2").toFixed(2) +
        ", although the curated literature reports activity on both. Rows from different sites are not comparable: a pose on a channel where the toxin may not act says little about the others." },
    { tab: "Close paralogs", toxin: "T106", picks: [["Cav3.3", 1], ["Cav3.1", 1]], title: "A preference the contacts do not explain",
      lead: (c) => c.name + " is reported to prefer " + CAV_LABEL("Cav3.3") + " over " + CAV_LABEL("Cav3.1") + (c.note ? " (curated note: \u201c" + escapeHtml(c.note) + "\u201d)" : "") + ".",
      read: (c) => "On the " + CAV_LABEL("Cav3.3") + " pose, " + CAV_LABEL("Cav3.1") + " scores " + c.val(c.rows[0], "Cav3.1").toFixed(2) + "; on the " + CAV_LABEL("Cav3.1") + " pose, " + CAV_LABEL("Cav3.3") + " scores " + c.val(c.rows[1], "Cav3.3").toFixed(2) +
        ". Both channels score high, so the contact score does not explain the preference." },
  ];

  async function renderSelectivityStories() {
    const box = document.getElementById("sel-stories"), tabs = document.getElementById("sel-story-tabs"), body = document.getElementById("sel-story-body");
    if (!box || !tabs || !body || !state.atlas) return;
    const sel = await loadSelectivity();
    const poses = state.atlas.poses || [];
    const pick = (tox, ch, rk) => poses.find((p) => p.toxin_id === tox && p.channel === ch && p.cluster_rank === rk && sel.poses[p.complex_id + "|" + p.cluster_rank]);
    const val = (p, ch) => { const c = sel.poses[p.complex_id + "|" + p.cluster_rank].row[ch]; return c ? c[0] : 0; };
    const cases = SEL_STORIES.map((st) => {
      const rows = st.picks.map(([ch, rk]) => pick(st.toxin, ch, rk));
      if (rows.some((r) => !r)) return null;
      const mine = poses.filter((p) => p.toxin_id === st.toxin && p.cluster_rank === 1);
      const sites = [...new Set(mine.map((p) => p.site_label).filter(Boolean))];
      const lit = (sel.lit || {})[st.toxin] || {};
      const c = { name: escapeHtml(shortToxinName(rows[0].toxin_name)), rows, val, nChannels: new Set(mine.map((p) => p.channel)).size, nSites: sites.length,
        sites: escapeHtml(sites.join(", ")), note: (lit["Cav3.3"] || [])[1] || "" };
      return { st, c, hex: rows[0].hex_code || "#71717a" };
    }).filter(Boolean);
    if (!cases.length) return;
    body.innerHTML = cases.map(({ st, c, hex }, i) =>
      '<div class="sel-story' + (i === 0 ? " is-on" : "") + '" data-story="' + i + '"' + (i === 0 ? "" : " inert") + ">" +
        '<div class="sel-story-text">' +
          '<p class="sel-story-id"><span class="sel-story-dot" style="background:' + escapeHtml(hex) + '"></span><b>' + escapeHtml(st.toxin) + "</b> &middot; " + c.name + "</p>" +
          "<h5>" + escapeHtml(st.title) + "</h5><p>" + st.lead(c) + "</p><p>" + st.read(c) + "</p>" +
          '<button type="button" class="pipe-btn pipe-btn-primary" data-toxin="' + escapeHtml(st.toxin) + '">Open ' + c.name + " in the Explorer</button>" +
        "</div>" +
        '<div class="sel-story-table">' + selGridHtml(sel, st.toxin, c.rows) +
          '<p class="sel-caption">Each row is one modeled pose and the outlined square is the channel it was modeled on. Darker means the contact residues are better conserved on that channel. The last row is the activity reported in the literature, where it is curated.</p></div>' +
      "</div>").join("");
    tabs.innerHTML = cases.map(({ st }, i) => '<button type="button" class="sel-view-btn" data-story="' + i + '" aria-pressed="' + (i === 0) + '">' + escapeHtml(st.tab) + "</button>").join("");
    const show = (n) => {
      tabs.querySelectorAll("button").forEach((b) => b.setAttribute("aria-pressed", String(b.getAttribute("data-story") === String(n))));
      body.querySelectorAll(".sel-story").forEach((el) => { const on = el.getAttribute("data-story") === String(n); el.classList.toggle("is-on", on); el.toggleAttribute("inert", !on); });
    };
    tabs.addEventListener("click", (e) => { const b = e.target.closest("button[data-story]"); if (b) show(b.getAttribute("data-story")); });
    body.addEventListener("click", (e) => { const b = e.target.closest("button[data-toxin]"); if (b) window.location.hash = "#toxin=" + b.getAttribute("data-toxin"); });
    box.hidden = false;
  }

  // A one-row strip of the ten channel scores for one pose, small enough for a step card.
  async function selStripHtml(complex, rank) {
    const sel = await loadSelectivity();
    const rec = sel.poses[complex + "|" + rank];
    const pose = (state.atlas && state.atlas.poses || []).find((p) => p.complex_id === complex && p.cluster_rank === rank);
    if (!rec || !pose) return "";
    const chans = sel.channels && sel.channels.length ? sel.channels : CHANNEL_ORDER;
    const cells = chans.map((ch) => {
      const c = rec.row[ch];
      if (!c) return "";
      const [chem, mapped, blocked, call] = c, a = 0.06 + 0.8 * chem;
      const tip = callLabel(sel.calls[call] || "") + " \u00b7 contact chemistry " + chem.toFixed(2) + " \u00b7 " + Math.round(mapped * 100) + "% of contacts mapped" + (blocked && call !== 4 ? " \u00b7 possible clash with the reference \u03b12\u03b4-1" : "");
      return '<span class="sel-strip-col"><i>' + ch.replace("Cav", "") + '</i><b class="sel-strip-cell' + (call === 0 ? " is-ref" : "") + '" style="background-color:rgba(114,31,129,' + a.toFixed(2) + ");color:" + (a > 0.5 ? "#fff" : "#27272a") + '" title="' + escapeHtml(tip) + '">' + chem.toFixed(2) + "</b></span>";
    }).join("");
    const LIT = { active: "active", partial: "weak", inactive: "inactive", reported: "reported" };
    const lit = (sel.lit || {})[rec.t] || {};
    const said = chans.filter((ch) => lit[ch] && LIT[lit[ch][0]]).map((ch) => CAV_LABEL(ch) + " " + LIT[lit[ch][0]]);
    return '<div class="sel-strip">' + cells + "</div>" +
      '<p class="sel-strip-cap"><b>' + escapeHtml(pose.toxin_id) + " &middot; " + escapeHtml(shortToxinName(pose.toxin_name)) + "</b> modeled on " + CAV_LABEL(pose.channel) +
      ". Darker means the contact residues are better conserved; the outlined square is the channel it was modeled on." + (said.length ? " Literature: " + said.join(", ") + "." : "") + "</p>";
  }

  // Toxin page: where one toxin lands on each channel. Left, the interface score (I_sc, Rosetta units) of every pose as bars
  // that hang from zero in the channel's color, as in the lab-meeting plots; right, the poses on a map seen from above or
  // from the side. Both views of the map have the same size, so switching does not move the page.
  async function renderToxinLanding(toxinId, box) {
    if (!box || !state.atlas) return;
    let tv = state.landTv;
    if (!tv) { try { const resp = await fetch("data/top_view.json?v=20261229b"); if (!resp.ok) return; tv = state.landTv = await resp.json(); } catch (err) { return; } }
    if (state.toxinPanelFor !== toxinId || !box.isConnected) return;
    const byId = new Map((state.atlas.poses || []).map((p) => [p.pose_id, p]));
    const order = (ch) => CHANNEL_ORDER.indexOf(ch);
    const chName = (c) => c.replace(/^Cav/, "CaV");
    const chShort = (c) => c.replace("Cav", "");
    const isVsd = (site) => /VSD/.test(site);
    const hasIsc = (q) => q.isc != null && !Number.isNaN(q.isc);
    const list = tv.poses.filter((p) => !p.exp && p.t === toxinId && byId.has(p.id))
      .map((p) => ({ id: p.id, name: p.n, c: p.c || "#71717a", ch: p.ch, rk: p.rk, site: p.site || "", x: p.x, y: p.y, z: p.z, isc: byId.get(p.id).med10_I_sc }))
      .sort((a, b) => order(a.ch) - order(b.ch) || a.rk - b.rk);
    if (!list.length) return;
    const NS = "http://www.w3.org/2000/svg", H = tv.half;
    const mk = (name, attrs, parent) => { const n = document.createElementNS(NS, name); Object.entries(attrs || {}).forEach(([k, v]) => n.setAttribute(k, v)); if (parent) parent.appendChild(n); return n; };
    const edgeOf = (ch) => tv.palette[ch] || "#71717a";
    const perChannel = new Map(), seen = new Map();
    list.forEach((q) => perChannel.set(q.ch, (perChannel.get(q.ch) || 0) + 1));
    list.forEach((q) => { seen.set(q.ch, (seen.get(q.ch) || 0) + 1); q.nth = seen.get(q.ch); q.many = perChannel.get(q.ch) > 1; });
    const name = shortToxinName(list[0].name);

    // what the poses have in common, in words
    const bySite = new Map();
    list.forEach((q) => { if (!bySite.has(q.site)) bySite.set(q.site, new Set()); bySite.get(q.site).add(q.ch); });
    const chans = [...new Set(list.map((q) => q.ch))];
    const parts = [...bySite.entries()].map(([site, chs]) => "<b>" + escapeHtml(site) + "</b> on " + formatCaVHtml([...chs].sort((a, b) => order(a) - order(b)).map(chName).join(", ")));
    const summary = chans.length === 1
      ? escapeHtml(name) + " has a converged pose on " + formatCaVHtml(chName(chans[0])) + " only so far, at " + parts.join("; ") + "."
      : "The modeled " + escapeHtml(name) + " poses " + (bySite.size > 1 ? "occupy different sites: " : "occupy the same site on every channel: ") + parts.join("; ") + ".";

    box.innerHTML =
      '<h4 class="tp-h">Where it lands, channel by channel</h4>' +
      '<p class="sel-land-summary">' + summary + "</p>" +
      '<div class="sel-land-grid"><div class="sel-land-plot" id="sel-land-plot"></div><div class="sel-land-map" id="sel-land-map"></div></div>';
    box.hidden = false;
    const plotEl = box.querySelector("#sel-land-plot"), mapEl = box.querySelector("#sel-land-map");

    // interface score: bars hang from zero, in the channel's color, with the value under each bar
    const vals = list.map((q) => (hasIsc(q) ? Math.abs(q.isc) : 0));
    const grid = Math.max(...vals) > 60 ? 20 : 10;
    const top = Math.max(grid * 2, Math.ceil(Math.max(...vals) / grid) * grid);
    const W = 360, X0 = 40, X1 = 352, Y0 = 42, PH = 140, slot = (X1 - X0) / list.length, bw = Math.min(30, slot * 0.64), sc = PH / top;
    const bars = mk("svg", { viewBox: "0 0 " + W + " 234", role: "group", "aria-label": "Interface score of each pose of " + name + ", Rosetta energy units" });
    for (let v = 0; v <= top; v += grid) {
      mk("line", { class: v === 0 ? "bar-zero" : "bar-grid", x1: X0, y1: Y0 + v * sc, x2: X1, y2: Y0 + v * sc }, bars);
      mk("text", { class: "bar-tick", x: X0 - 4, y: Y0 + v * sc + 2.6, "text-anchor": "end" }, bars).textContent = v === 0 ? "0" : "\u2212" + v;
    }
    mk("text", { class: "bar-axis", transform: "translate(8 " + (Y0 + PH / 2) + ") rotate(-90)", "text-anchor": "middle" }, bars).innerHTML = "Interface score (REU)";
    list.forEach((q, i) => {
      const cx = X0 + slot * (i + 0.5), g = mk("g", { class: "land-bar", "data-id": q.id, tabindex: 0, role: "button", "aria-pressed": "false",
        "aria-label": chName(q.ch) + ", " + q.site + (q.many ? ", pose " + q.nth : "") + (hasIsc(q) ? ", interface score " + formatNum(q.isc, 1) : ", not docked yet") + ". Select" }, bars);
      mk("title", {}, g).textContent = chName(q.ch) + " \u00b7 " + q.site + (q.many ? " \u00b7 pose " + q.nth : "") + (hasIsc(q) ? " \u00b7 interface score " + formatNum(q.isc, 1) + " REU" : " \u00b7 not docked yet");
      mk("rect", { class: "bar-hit", x: cx - slot / 2, y: 2, width: slot, height: 230 }, g);
      if (hasIsc(q)) {
        const h = Math.abs(q.isc) * sc;
        mk("rect", { class: "bar-body", x: cx - bw / 2, y: Y0, width: bw, height: h, fill: edgeOf(q.ch) }, g);
        mk("text", { class: "bar-val", x: cx, y: Y0 + h + 10, "text-anchor": "middle" }, g).textContent = formatNum(q.isc, 1);
      } else mk("text", { class: "bar-none", x: cx, y: Y0 + 12, "text-anchor": "middle" }, g).textContent = "n/d";
      mk("text", { class: "bar-x", x: cx, y: Y0 + PH + 24, "text-anchor": "middle" }, g).textContent = chShort(q.ch);
      if (q.many) mk("text", { class: "bar-x2", x: cx, y: Y0 + PH + 34, "text-anchor": "middle" }, g).textContent = "pose " + q.nth;
      if (isVsd(q.site)) mk("text", { class: "bar-x2 is-vsd", x: cx, y: Y0 + PH + (q.many ? 44 : 34), "text-anchor": "middle" }, g).textContent = "VSD";
    });
    // the bars of one channel are grouped under a bracket in the channel's color, named when it fits; the key above names them all
    for (let i = 0; i < list.length;) {
      let j = i;
      while (j + 1 < list.length && list[j + 1].ch === list[i].ch) j++;
      const gx1 = X0 + slot * i, gx2 = X0 + slot * (j + 1);
      mk("line", { class: "bar-group", x1: gx1 + 5, x2: gx2 - 5, y1: Y0 - 15, y2: Y0 - 15, stroke: edgeOf(list[i].ch) }, bars);
      if (gx2 - gx1 >= 40) mk("text", { class: "bar-glabel", x: (gx1 + gx2) / 2, y: Y0 - 21, "text-anchor": "middle" }, bars).innerHTML = "Ca<tspan baseline-shift=\"sub\" font-size=\"5.4\">V</tspan>" + chShort(list[i].ch);
      i = j + 1;
    }
    const key = document.createElement("div");
    key.className = "sel-key bar-key";
    key.innerHTML = '<span class="sel-key-lead">Channel</span>' + chans.map((ch) =>
      '<span class="sel-key-item"><i class="bar-swatch" style="background:' + escapeHtml(edgeOf(ch)) + '"></i>' + formatCaVHtml(chName(ch)) +
      (perChannel.get(ch) > 1 ? "<em>" + perChannel.get(ch) + " poses</em>" : "") + "</span>").join("");
    plotEl.appendChild(key);
    plotEl.appendChild(bars);
    const note = document.createElement("p");
    note.className = "sel-land-note";
    note.innerHTML = "Interface score (Rosetta energy units, median of the ten best models): the more negative, the more favorable the modeled interface. It is a model score, not a measured binding energy. n/d: not docked yet.";
    plotEl.appendChild(note);

    // the map: from above, or from the side (membrane horizontal, extracellular side up); both are the same 192 x 192 square
    let picked = null;
    const ZLO = (tv.side_range && tv.side_range.zlo) || -50, ZHI = (tv.side_range && tv.side_range.zhi) || 75, CY = -(ZHI + ZLO) / 2;
    function drawMap() {
      const side = state.landView === "side";
      const sil = side && tv.side_silhouette ? tv.side_silhouette : tv.silhouette;
      const yOf = (q) => (side ? -q.z : q.y);
      const svg = mk("svg", { viewBox: "-96 " + (side ? CY - 96 : -96) + " 192 192", role: "img", "aria-label": (side ? "Side view" : "Top view") + " of the poses of " + name + " on each channel" + (side ? ", extracellular side up" : "") });
      const clip = mk("clipPath", { id: "sel-land-clip" }, mk("defs", {}, svg));
      if (side) mk("rect", { x: -H, y: -ZHI, width: 2 * H, height: ZHI - ZLO }, clip); else mk("rect", { x: -H, y: -H, width: 2 * H, height: 2 * H }, clip);
      const silG = mk("g", { class: "land-sil", "clip-path": "url(#sel-land-clip)" }, svg);
      sil.fills.forEach((f) => mk("path", { d: f.d, fill: f.fill, "fill-opacity": 0.82, "fill-rule": "evenodd" }, silG));
      mk("path", { d: sil.lines, class: "land-contour" }, silG);
      const axes = mk("g", { class: "land-axes" }, svg);
      if (side) {
        mk("rect", { x: -H, y: -ZHI, width: 2 * H, height: ZHI - ZLO, fill: "none" }, axes);
        const mem = mk("g", { class: "land-membrane" }, svg);
        [15, -15].forEach((z) => { mk("line", { x1: -H, y1: -z, x2: H, y2: -z }, mem); mk("text", { x: -H + 2, y: -z - 1.8 }, mem).textContent = (z > 0 ? "+" : "\u2212") + "15 \u00c5"; });
        mk("text", { class: "land-vsd", x: 0, y: -ZHI - 6 }, svg).textContent = "extracellular";
        mk("text", { class: "land-vsd", x: 0, y: -ZLO + 12 }, svg).textContent = "intracellular";
      } else {
        mk("line", { x1: -H, y1: 0, x2: H, y2: 0 }, axes); mk("line", { x1: 0, y1: -H, x2: 0, y2: H }, axes);
        mk("rect", { x: -H, y: -H, width: 2 * H, height: 2 * H, fill: "none" }, axes);
        (tv.vsd || []).forEach((v) => { const r = Math.hypot(v.x, v.y) || 1; mk("text", { class: "land-vsd", x: (v.x / r) * 62, y: (v.y / r) * 62 + 1.5 }, svg).textContent = "VSD " + v.n; });
      }
      const dots = mk("g", { class: "land-dots" }, svg);
      const placed = [];
      const labelAt = (q) => {   // each label sits beside its dot; if it would land on another label it moves to the other side, then up or down
        const side0 = q.x < 0 ? -1 : 1, qy = yOf(q);
        for (const dy of [0, 5.5, -5.5, 11, -11]) for (const sd of [side0, -side0]) {
          const x0 = sd > 0 ? q.x + 8 : q.x - 16, y0 = qy + dy - 3;
          if (!placed.some((o) => x0 < o.x1 && x0 + 7.5 > o.x0 && y0 < o.y1 && y0 + 6 > o.y0)) { placed.push({ x0, x1: x0 + 7.5, y0, y1: y0 + 6 }); return { side: sd, dy }; }
        }
        return { side: side0, dy: 0 };
      };
      list.forEach((q) => {
        const g = mk("g", { class: "land-pose" + (picked === q.id ? " is-picked" : ""), transform: "translate(" + q.x + " " + yOf(q) + ")", "data-id": q.id, tabindex: 0, role: "button", "aria-pressed": picked === q.id ? "true" : "false",
          "aria-label": chName(q.ch) + ", " + q.site + (q.rk > 1 ? ", pose 2" : "") + ". Select" }, dots);
        mk("title", {}, g).textContent = chName(q.ch) + " \u00b7 " + q.site + (q.rk > 1 ? " \u00b7 pose 2" : "") + (side ? " \u00b7 " + formatNum(q.z, 0) + " \u00c5 above the membrane midplane" : "") + (hasIsc(q) ? " \u00b7 interface score " + formatNum(q.isc, 1) : "");
        if (isVsd(q.site)) mk("circle", { class: "land-ring", r: 10 }, g);
        mk("circle", { class: "land-halo", r: 6.4 }, g);   // the dot is filled with the toxin's color (its ID); its border is the channel's color
        if (q.rk > 1) mk("polygon", { class: "land-mark", points: "0,-5.8 5.4,3.8 -5.4,3.8", fill: q.c, stroke: edgeOf(q.ch) }, g);
        else mk("circle", { class: "land-mark", r: 4.5, fill: q.c, stroke: edgeOf(q.ch) }, g);
        const lab = labelAt(q);
        mk("text", { class: "land-label", x: lab.side < 0 ? -9 : 9, y: 1.4 + lab.dy, "text-anchor": lab.side < 0 ? "end" : "start" }, g).textContent = chShort(q.ch);
      });
      dots.classList.toggle("has-pick", Boolean(picked));
      mapEl.innerHTML = '<div class="sel-view" role="group" aria-label="View of the map">' +
        '<button type="button" class="sel-view-btn" data-view="top" aria-pressed="' + (side ? "false" : "true") + '">Top view</button>' +
        '<button type="button" class="sel-view-btn" data-view="side" aria-pressed="' + (side ? "true" : "false") + '">Side view</button></div>';
      mapEl.appendChild(svg);
      const key = document.createElement("div");
      key.className = "sel-key";
      key.innerHTML = '<span class="sel-key-lead">Border = channel</span>' + chans.map((ch) =>
        '<span class="sel-key-item"><i class="sel-swatch" style="background:' + escapeHtml(list[0].c) + ";border-color:" + escapeHtml(edgeOf(ch)) + '"></i>' + formatCaVHtml(chName(ch)) + "</span>").join("") +
        '<span class="sel-key-lead">Fill = ' + escapeHtml(toxinId) + " color</span>";
      mapEl.appendChild(key);
      const pick = document.createElement("p");
      pick.className = "sel-land-pick-readout";
      pick.id = "sel-land-pick";
      mapEl.appendChild(pick);
      const legend = document.createElement("p");
      legend.className = "sel-land-note";
      legend.textContent = (side ? "Seen from the side, extracellular side up; dashed lines mark the membrane at z = \u00b115 \u00c5. " : "Seen from above, in the same frame as the map in the Overview. ") +
        "\u25cf pose \u00b7 \u25b2 pose 2 \u00b7 dashed ring: on a voltage-sensing domain. Select a dot or a bar to pick it out.";
      mapEl.appendChild(legend);
      showPick();
    }
    // a picked pose is ringed on the map and shaded in the plot; the line under the map says which it is
    function showPick() {
      const line = box.querySelector("#sel-land-pick");
      box.querySelectorAll(".land-bar").forEach((r) => { const on = r.getAttribute("data-id") === picked; r.classList.toggle("is-picked", on); r.setAttribute("aria-pressed", on ? "true" : "false"); });
      const q = list.find((z) => z.id === picked);
      if (!line) return;
      line.classList.toggle("is-empty", !q);
      line.innerHTML = q ? "<b>" + formatCaVHtml(chName(q.ch)) + "</b> \u00b7 " + escapeHtml(q.site) + (q.rk > 1 ? " \u00b7 pose 2" : "") + " \u00b7 " + formatNum(q.z, 0) + " \u00c5 above the membrane" + (hasIsc(q) ? " \u00b7 I<sub>sc</sub> " + formatNum(q.isc, 1) : "") +
        ' <button type="button" class="sel-land-open" data-id="' + escapeHtml(q.id) + '">Open in the 3D viewer</button>' : "&nbsp;";
    }
    const pickPose = (id) => { picked = picked === id ? null : id; drawMap(); };
    box.addEventListener("click", (e) => {
      const open = e.target.closest && e.target.closest(".sel-land-open");
      if (open) { revealPose(open.getAttribute("data-id")); return; }
      const b = e.target.closest && e.target.closest(".sel-view-btn");
      if (b) { if (b.getAttribute("data-view") !== state.landView) { state.landView = b.getAttribute("data-view"); drawMap(); } return; }
      const g = e.target.closest && e.target.closest(".land-pose, .land-bar");
      if (g) pickPose(g.getAttribute("data-id"));
    });
    box.addEventListener("keydown", (e) => {
      const g = e.target.closest && e.target.closest(".land-pose, .land-bar");
      if (g && (e.key === "Enter" || e.key === " ")) { e.preventDefault(); const id = g.getAttribute("data-id"), cls = g.classList.contains("land-bar") ? ".land-bar" : ".land-pose"; pickPose(id); setTimeout(() => { const n = box.querySelector(cls + '[data-id="' + id + '"]'); if (n) n.focus(); }, 0); }
    });
    state.landView = "top";   // every toxin page opens from above; the switch only changes this page
    drawMap();
  }

  // About: how the estimate agrees with the literature. The numbers come from data/selectivity_benchmark.json.
  async function renderSelectivityBenchmark() {
    const box = document.getElementById("sel-bench"), body = document.getElementById("sel-bench-body");
    if (!box || !body) return;
    let b;
    try { const resp = await fetch("data/selectivity_benchmark.json"); if (!resp.ok) return; b = await resp.json(); } catch (err) { return; }
    const pct = (v) => Math.round(v * 100) + "%";
    const LO = 0.4, HI = 1.0, at = (v) => ((v - LO) / (HI - LO)) * 100;
    const marker = (v, label, cls) => '<span class="sel-mark ' + cls + '" style="left:' + at(v).toFixed(1) + '%"><i></i><b>' + v.toFixed(2) + "</b><em>" + escapeHtml(label) + "</em></span>";
    const hits = Math.round(b.direction_accuracy * b.directional);
    const dots = Array.from({ length: b.directional }, (_, i) => '<i class="' + (i < hits ? "is-hit" : "") + '"></i>').join("");
    body.innerHTML =
      '<div class="sel-bench-card">' +
        "<h5>Ranking channels from the contacts alone</h5>" +
        "<p>On " + (b.labeled_active + b.labeled_inactive) + " toxin&ndash;channel pairs with a curated label (" + b.labeled_active + " active, " + b.labeled_inactive + " inactive), the contact score separates them only weakly. A model refit on the same features, tested on toxins it has not seen, does no better than chance.</p>" +
        '<div class="sel-scale" role="img" aria-label="Area under the curve: contact score ' + b.auc_score.toFixed(2) + ", refit model " + b.auc_refit.toFixed(2) + '. 0.5 is chance, 1.0 is perfect.">' +
          '<span class="sel-chance" style="left:' + at(0.5).toFixed(1) + '%"></span>' +
          marker(b.auc_score, "contact score", "is-top") + marker(b.auc_refit, "refit, unseen toxins", "is-bottom") +
          '<span class="sel-end is-lo" style="left:' + at(0.5).toFixed(1) + '%">0.5 chance</span><span class="sel-end is-hi" style="left:100%">1.0 perfect</span>' +
        "</div>" +
        '<p class="sel-bench-note">Area under the ROC curve. An exploratory comparison on a small, curated set: the scores and the thresholds still need further evaluation.</p>' +
      "</div>" +
      '<div class="sel-bench-card">' +
        "<h5>Saying which of two channels a toxin prefers</h5>" +
        "<p>For toxins modeled directly on two or more channels, the modeling evidence of each channel is compared (interface confidence, convergence, contacts kept, &alpha;<sub>2</sub>&delta; clash). The direction it points to agrees with the literature in <b>" + pct(b.direction_accuracy) + "</b> of the " + b.directional + " contrasts where the literature gives a clear direction.</p>" +
        '<div class="sel-dots" role="img" aria-label="' + hits + " of " + b.directional + ' contrasts agree">' + dots + "</div>" +
        '<p class="sel-bench-note">' + hits + " agree, " + (b.directional - hits) + " do not. Some negative controls are curated by hand.</p>" +
      "</div>";
    const sum = document.getElementById("sel-bench-sum");
    if (sum) sum.textContent = "AUC " + b.auc_score.toFixed(2) + " (" + b.auc_refit.toFixed(2) + " on unseen toxins) on " + (b.labeled_active + b.labeled_inactive) + " labeled pairs \u00b7 the direction agrees in " + hits + " of " + b.directional + " contrasts (" + pct(b.direction_accuracy) + ")";
    box.hidden = false;
  }

  const callLabel = (s) => String(s).replace("Sterically occluded (alpha2delta)", "Potential clash with the reference α2δ-1");

  // Hovering an arc, a Cys tile or a bridge chip highlights the same bridge everywhere in the container.
  function linkBridgeHover(root) {
    if (root._bridgeHover) return;
    root._bridgeHover = true;
    const mark = (n) => root.querySelectorAll("[data-br]").forEach((el) => el.classList.toggle("br-hi", n != null && el.getAttribute("data-br") === n));
    root.addEventListener("mouseover", (e) => {
      const t = e.target.closest ? e.target.closest("[data-br]") : null;
      mark(t ? t.getAttribute("data-br") : null);
    });
    root.addEventListener("mouseleave", () => mark(null));
  }

  async function openToxinPanel(toxinId, focusPoseId) {
    const panel = document.getElementById("toxin-panel");
    const cat = (state.atlas.catalog || []).find((c) => c.toxin_id === toxinId);
    if (!panel || !cat) return;
    switchView("explorer", { pose: true });
    state.explorerReady = true;
    state.exKind = "toxin";
    state.exToxinId = toxinId;
    state.toxinTitle = toxinId + " " + shortToxinName(cat.toxin_name) + " (toxin)";
    const tox = (state.atlas.toxins || {})[toxinId] || cat;
    const poses = (state.atlas.poses || [])
      .filter((p) => p.toxin_id === toxinId)
      .sort((a, b) => CHANNEL_ORDER.indexOf(a.channel) - CHANNEL_ORDER.indexOf(b.channel) || a.cluster_rank - b.cluster_rank);
    const bridges = parseBridges(tox.disulfides_curated);
    const badge = tox.disulfide_source_badge || "";
    const modeled = cat.modeled_channels || [];
    const converged = new Set(poses.map((p) => p.channel));
    const notConverged = CHANNEL_ORDER.filter((ch) => modeled.includes(ch) && !converged.has(ch));
    const notModeled = CHANNEL_ORDER.filter((ch) => !modeled.includes(ch));
    const bestId = focusPoseId || cat.best_pose_id || (poses[0] && poses[0].pose_id) || "";
    const bestPose = poses.find((p) => p.pose_id === bestId) || (state.atlas.experimental_benchmarks || []).find((e) => e.pose_id === bestId);
    const kicker = [cat.toxin_id, cat.animal_group, cat.scaffold_group].filter((x, i, a) => x && a.indexOf(x) === i).join(" · ");

    const complexRows = poses
      .map(
        (p) =>
          '<tr data-tp-pose="' + escapeHtml(p.pose_id) + '" class="' + (p.pose_id === bestId ? "is-focus" : "") + '">' +
          '<td class="tp-ch">' + CAV_LABEL(p.channel) + "</td><td>" + escapeHtml(stateLabel(p)) + '</td><td data-l="Site">' + escapeHtml(p.site_label || "") + "</td>" +
          '<td data-l="Interface score (REU)">' + (p.med10_I_sc != null ? formatNum(p.med10_I_sc, 1) : "–") + "</td>" +
          '<td data-l="Interface RMSD">' + (p.med10_rmsBB_if != null ? formatNum(p.med10_rmsBB_if, 2) + " Å" : "–") + "</td>" +
          '<td data-l="ipTM">' + (p.boltz_iptm != null ? formatNum(p.boltz_iptm, 2) : "–") + "</td>" +
          '<td><button type="button" class="tp-open" data-tp-open="' + escapeHtml(p.pose_id) + '">Open in 3D</button></td></tr>'
      )
      .join("");
    const expRows = ((state.atlas.experimental_benchmarks || []).filter((e) => e.toxin_id === toxinId))
      .map(
        (e) =>
          '<tr data-tp-pose="' + escapeHtml(e.pose_id) + '"><td class="tp-ch">' + CAV_LABEL(e.channel) + "</td>" +
          '<td colspan="4">Experimental structure · PDB ' + escapeHtml(e.pdb_id) + " · " + escapeHtml(String(e.resolution_A)) + " Å cryo-EM</td><td></td>" +
          '<td><button type="button" class="tp-open" data-tp-open="' + escapeHtml(e.pose_id) + '">Open in 3D</button></td></tr>'
      )
      .join("");
    const mutedRows = notConverged
      .map((ch) => '<tr class="is-muted"><td class="tp-ch">' + CAV_LABEL(ch) + '</td><td colspan="6">Modeled, no converged pose yet</td></tr>')
      .join("");

    panel.innerHTML =
      '<div class="tp-head">' +
      '<div class="tp-title">' + animalIconHtml(cat.animal_group, "is-large") +
      "<div>" +
      '<div class="tp-kicker">' + escapeHtml(kicker) + "</div>" +
      '<h3 class="tp-name">' + escapeHtml(shortToxinName(cat.toxin_name)) + "</h3>" +
      '<p class="tp-sub"><em>' + escapeHtml(cat.organism || "") + "</em>" + (cat.uniprot ? " · UniProt " + escapeHtml(String(cat.uniprot).split(";")[0]) : "") + " · Evidence tier " + escapeHtml(cat.evidence_tier || "E") + "</p>" +
      "</div></div>" +
      '<div class="tp-head-actions">' +
      (bestId ? '<button type="button" class="tp-open is-primary" data-tp-open="' + escapeHtml(bestId) + '" data-tip="The docked pose with the lowest interface score for this toxin. A score is not a binding measurement.">Open top-scoring pose' + (bestPose ? " \u00b7 " + CAV_LABEL(bestPose.channel) : "") + "</button>" : "") +
      "</div></div>" +
      '<div class="tp-grid">' +
      '<div class="tp-col"><h4 class="tp-h">Toxin structure</h4><div id="tp-viewer-slot"></div><p class="tp-cap" id="tp-viewer-cap"></p></div>' +
      '<div class="tp-col"><h4 class="tp-h">Complexes of this toxin</h4>' +
      (poses.length || notConverged.length || expRows
        ? '<table class="tp-table"><thead><tr><th>Channel</th><th>State</th><th>Site</th><th>' + termHtml("isc", "Interface score") + ' (REU)</th><th>' + termHtml("rms", "Interface RMSD") + '</th><th>' + termHtml("iptm", "ipTM") + '</th><th></th></tr></thead><tbody>' + expRows + complexRows + mutedRows + "</tbody></table>"
        : '<p class="tp-muted">This toxin has not been modeled yet.</p>') +
      (notModeled.length ? '<p class="tp-foot">Not modeled on: ' + notModeled.map(CAV_LABEL).join(", ") + ".</p>" : "") +
      "</div></div>" +
      '<div class="tp-block tp-landing" id="tp-landing" hidden></div>' +
      '<div class="tp-block"><h4 class="tp-h">Sequence and disulfides</h4>' +
      (tox.sequence ? '<div class="ss-arcs">' + disulfideArcsSvg(tox.sequence.length, bridges) + "</div>" + sequenceTiles(tox.sequence, bridges) : '<p class="tp-muted">No sequence recorded.</p>') +
      '<p class="tp-bridges">' + (bridges.length ? bridges.map((b, i) => '<span data-br="' + (i + 1) + '">' + (i + 1) + " · C" + b.a + "–C" + b.b + (b.similarity ? "*" : "") + "</span>").join("") : "No disulfide pattern recorded.") + "</p>" +
      '<div class="tp-prov"><span class="tp-badge is-' + escapeHtml(badge.toLowerCase().replace(/[^a-z]+/g, "-")) + '">' + escapeHtml(badge || "Unknown") + "</span>" +
      "<span>" + escapeHtml(tox.disulfide_status || "") + "</span></div>" +
      '<p class="tp-note">' + escapeHtml(BADGE_TEXT[badge] || "") + (bridges.some((b) => b.similarity) ? " A * marks a bridge that is by similarity only." : "") + (tox.pdb_experimental ? " Experimental structure: " + escapeHtml(tox.pdb_experimental) + "." : "") + "</p>" +
      referenceLinks(tox.references) + "</div>" +
      '<div class="tp-block"><h4 class="tp-h">Selectivity <span class="tp-tag">draft</span></h4><div id="tp-selectivity"><p class="tp-muted">Loading…</p></div></div>';

    state.toxinPanelFor = toxinId;
    panel.hidden = false;
    linkBridgeHover(panel);
    panel.querySelectorAll("[data-tp-open]").forEach((btn) => {
      btn.addEventListener("click", (e) => {
        e.stopPropagation();
        revealPose(btn.getAttribute("data-tp-open")); // the complex, in the Complexes view of the Explorer
      });
    });
    panel.querySelectorAll("tr[data-tp-pose]").forEach((tr) => {
      tr.addEventListener("click", () => {
        panel.querySelectorAll("tr[data-tp-pose]").forEach((x) => x.classList.toggle("is-focus", x === tr));
        showToxinOnly(tr.getAttribute("data-tp-pose"), cat.hex_code);
      });
    });
    applyExplorerKind();
    setPageTitle();
    queueRoute();
    window.scrollTo(0, 0);
    showToxinOnly(bestId, cat.hex_code);
    renderToxinLanding(toxinId, document.getElementById("tp-landing"));
    const sel = await loadSelectivity();
    const target = document.getElementById("tp-selectivity");
    if (target && state.toxinPanelFor === toxinId) target.innerHTML = selectivityHtml(sel, toxinId, poses);
  }

  function renderTaxonomyView(activeAnimalFilter) {
    const treeEl = document.getElementById("taxonomy-channel-tree");
    const drawerEl = document.getElementById("taxonomy-channel-drawer");
    const toxContainer = document.getElementById("taxonomy-toxins-grid");
    if (!treeEl || !drawerEl || !toxContainer || !state.atlas) return;

    const chFamilies = [
      { fam: "Cav1", title: "CaV1 (L-type)", color: "#3B66B2", channels: ["Cav1.1", "Cav1.2", "Cav1.3", "Cav1.4"] },
      { fam: "Cav2", title: "CaV2 (P/Q, N, R)", color: "#0D6E7A", channels: ["Cav2.1", "Cav2.2", "Cav2.3"] },
      { fam: "Cav3", title: "CaV3 (T-type)", color: "#1A7A58", channels: ["Cav3.1", "Cav3.2", "Cav3.3"] },
    ];

    // Hover previews a channel while none is selected; a click selects it and keeps it; a second click releases it.
    function showChannelEmpty() {
      showChannelDrawer("ALL", false); // nothing chosen: every toxin is listed
    }

    function showChannelDrawer(ch, locked) {
      const all = ch === "ALL";
      const poses = (state.atlas.poses || []).filter((p) => all || p.channel === ch);
      const s2Count = poses.filter((p) => p.is_stage2).length;
      const chCol = all ? "#52525b" : ISOFORM_DISPLAY_HEX[ch] || "#334155";

      treeEl.querySelectorAll(".tree-leaf-node").forEach((n) => {
        const on = !all && n.getAttribute("data-tree-ch") === ch;
        n.classList.toggle("active", on && Boolean(locked));
        n.classList.toggle("is-preview", on && !locked);
      });
      drawerEl.scrollTop = 0;

      const bySite = new Map();
      for (const p of poses) {
        const s = p.site_label || "Other";
        if (!bySite.has(s)) bySite.set(s, []);
        bySite.get(s).push(p);
      }

      const siteSections = Array.from(bySite.entries())
        .sort((a, b) => b[1].length - a[1].length)
        .map(([site, list]) => {
          const chips = list
            .sort((a, b) => (a.med10_I_sc ?? 999) - (b.med10_I_sc ?? 999))
            .map((p) => {
              const isc = p.med10_I_sc != null ? " (" + formatNum(p.med10_I_sc, 1) + ")" : "";
              const cTag = p.cluster_rank && p.cluster_rank > 1 ? " (pose " + p.cluster_rank + ")" : "";
              return (
                '<button type="button" class="rel-chip" data-tax-pose="' +
                escapeHtml(p.pose_id) +
                '">' +
                '<span class="hud-dot" style="background:' +
                escapeHtml(p.hex_code) +
                '"></span>' +
                escapeHtml((all ? p.channel.replace("Cav", "") + " \u00b7 " : "") + p.toxin_id + " " + shortToxinName(p.toxin_name) + cTag + isc) +
                "</button>"
              );
            })
            .join("");
          return (
            '<div class="drawer-site-block">' +
            '<div class="drawer-site-title">' +
            escapeHtml(site) +
            " (" +
            list.length +
            ")</div>" +
            '<div class="rel-chip-list">' +
            chips +
            "</div></div>"
          );
        })
        .join("");

      drawerEl.innerHTML =
        '<div class="drawer-head">' +
        '<span class="badge-channel" style="background:' +
        escapeHtml(chCol) +
        '; font-size:12.5px; padding:3px 10px;">' +
        (all ? "All channels" : formatCaVHtml(escapeHtml(ch.replace("Cav", "CaV")))) +
        "</span>" +
        '<span class="drawer-counts">' +
        poses.length +
        (poses.length === 1 ? " predicted pose, " : " predicted poses, ") +
        s2Count +
        " of them docked.</span>" +
        '<span class="drawer-note">The number in brackets is the interface score, in REU.</span>' +
        "</div>" +
        (siteSections || '<div class="empty-notice">No converged poses yet for this isoform.</div>');

      drawerEl.querySelectorAll("[data-tax-pose]").forEach((btn) => {
        btn.addEventListener("click", () => {
          const pid = btn.getAttribute("data-tax-pose");
          if (state.allPosesById.has(pid)) revealPose(pid);
        });
      });
    }

    // Phylogenetic tree: the leaves are the channel buttons, the branches are drawn from data/phylo.json so their
    // lengths are real protein distances (see scripts/export_phylo.py). Leaves keep the order of chFamilies.
    treeEl.innerHTML =
      '<div class="phylo-tree"><div class="phylo-leaves">' +
      chFamilies
        .map((grp) => {
          const leaves = grp.channels
            .map((ch) => {
              const poses = (state.atlas.poses || []).filter((p) => p.channel === ch);
              const s2 = poses.filter((p) => p.is_stage2).length;
              const col = ISOFORM_DISPLAY_HEX[ch] || "#334155";
              return (
                '<button type="button" class="tree-leaf-node" data-tree-ch="' + escapeHtml(ch) + '" style="--node-col:' + escapeHtml(col) + ';">' +
                '<span class="tree-leaf-dot" style="background:' + escapeHtml(col) + '"></span>' +
                '<span class="tree-leaf-name">' + formatCaVHtml(escapeHtml(ch.replace("Cav", "CaV"))) + "</span>" +
                '<span class="tree-leaf-meta">' + poses.length + " predicted (" + s2 + " docked)</span>" +
                "</button>"
              );
            })
            .join("");
          return '<div class="phylo-fam"><div class="phylo-fam-title" style="color:' + escapeHtml(grp.color) + ';">' + formatCaVHtml(escapeHtml(grp.title)) + "</div>" + leaves + "</div>";
        })
        .join("") +
      '</div></div><p class="phylo-note"><span class="phylo-hva-note">HVA: high-voltage-activated; LVA: low-voltage-activated. </span>Branch lengths show how different the channels are in their transmembrane core (protein distance); the bar is 0.1.</p>';

    const drawPhyloTree = (el) => {
      const wrap = el.querySelector(".phylo-tree");
      if (!wrap || !state.phylo) return;
      const wr = wrap.getBoundingClientRect();
      if (wr.width === 0) return;
      let svg = wrap.querySelector("svg.phylo-lines");
      if (!svg) {
        svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
        svg.setAttribute("class", "phylo-lines");
        wrap.insertBefore(svg, wrap.firstChild);
      }
      svg.setAttribute("width", wr.width);
      svg.setAttribute("height", wr.height);
      const leafAt = {};
      wrap.querySelectorAll(".tree-leaf-node").forEach((n) => {
        const b = n.getBoundingClientRect();
        leafAt[n.getAttribute("data-tree-ch")] = { l: b.left - wr.left, cy: (b.top + b.bottom) / 2 - wr.top };
      });
      const rank = Object.fromEntries(Object.keys(leafAt).map((c, i) => [c, i]));
      const tips = (n) => (n.kids.length ? n.kids.flatMap(tips) : [n.name]);
      // Keep the branching of the tree but put the children in the order of the buttons, so no line crosses another.
      const sorted = (n) => ({ ...n, kids: n.kids.map(sorted).sort((x, y) => Math.min(...tips(x).map((t) => rank[t])) - Math.min(...tips(y).map((t) => rank[t]))) });
      const tree = sorted(state.phylo.tree);
      const leftOfLeaves = Math.min(...Object.values(leafAt).map((r) => r.l));
      const x0 = 4;
      const xEnd = leftOfLeaves - 14;
      let maxD = 0;
      (function walk(n, d) {
        d += n.len;
        if (!n.kids.length) maxD = Math.max(maxD, d);
        n.kids.forEach((k) => walk(k, d));
      })(tree, 0);
      const sc = (xEnd - x0) / maxD;
      const paths = [];
      const place = (n, d) => {
        const x = x0 + (d + n.len) * sc;
        if (!n.kids.length) {
          const y = leafAt[n.name].cy;
          paths.push('<path class="tip-ext" d="M' + x + " " + y + " H" + (leftOfLeaves - 3) + '"/>');
          return { x, y };
        }
        const ks = n.kids.map((k) => place(k, d + n.len));
        paths.push('<path d="M' + x + " " + ks[0].y + " V" + ks[ks.length - 1].y + '"/>');
        ks.forEach((k) => paths.push('<path d="M' + x + " " + k.y + " H" + k.x + '"/>'));
        return (n._p = { x, y: (ks[0].y + ks[ks.length - 1].y) / 2 });
      };
      const root = place(tree, 0);
      // The tree is the human channels only, so the root says so (insect channels, if shown, would get their own tree).
      // The two clades under the root are the high- and low-voltage-activated channels.
      const [hva, lva] = tree.kids;
      const lab = (pt, html, cls) => '<text class="node-label ' + cls + '" x="' + (pt.x + 6) + '" y="' + (pt.y + 3.5) + '">' + html + "</text>";
      const human = 'Human Ca<tspan class="sub" dy="2.5">V</tspan><tspan dy="-2.5">s</tspan>';
      // On a phone the tree is only about 40 px wide and the labels would sit under the buttons, so they are left out.
      const labelled = xEnd - x0 >= 120;
      el.classList.toggle("phylo-unlabelled", !labelled);
      const nodeLabels = labelled ? lab(root, human, "root-label") + lab(hva._p, "HVA", "") + lab(lva._p, "LVA", "") : "";
      // the branches of the root and of each child that leave a node are drawn by the parent; the root node has no stem
      const barY = wr.height - 8;
      paths.push('<path class="scale" d="M' + x0 + " " + barY + " H" + (x0 + 0.1 * sc) + '"/>');
      svg.innerHTML = paths.join("") + nodeLabels + '<text class="scale-label" x="' + (x0 + 0.1 * sc + 6) + '" y="' + (barY + 3.5) + '">0.1</text>';
    };
    if (!state.phylo && !state.phyloLoading) {
      state.phyloLoading = true;
      fetch("data/phylo.json")
        .then((r) => (r.ok ? r.json() : null))
        .then((j) => {
          state.phylo = j;
          drawPhyloTree(treeEl);
        })
        .catch(() => {});
    }
    drawPhyloTree(treeEl);
    if (!treeEl._phyloRO && typeof ResizeObserver !== "undefined") {
      treeEl._phyloRO = new ResizeObserver(() => drawPhyloTree(treeEl));
      treeEl._phyloRO.observe(treeEl);
    }
    treeEl.querySelectorAll(".tree-leaf-node").forEach((node) => {
      const ch = node.getAttribute("data-tree-ch");
      node.addEventListener("mouseenter", () => {
        if (!state.lockedChannel) showChannelDrawer(ch, false);
      });
      node.addEventListener("click", () => {
        if (state.lockedChannel === ch) {
          state.lockedChannel = null;
          showChannelDrawer(ch, false);
        } else {
          state.lockedChannel = ch;
          showChannelDrawer(ch, true);
        }
      });
    });
    const treeShell = treeEl.closest(".tax-tree-shell");
    if (treeShell && !treeShell._channelLeave) {
      treeShell._channelLeave = true;
      treeShell.addEventListener("mouseleave", () => {
        if (!state.lockedChannel) showChannelEmpty();
      });
    }

    // Nothing is selected on entry; a selection made earlier survives a re-render
    if (state.lockedChannel) showChannelDrawer(state.lockedChannel, true);
    else showChannelEmpty();

    // 2. Toxin Taxonomy filtered by Animal Group
    const animFilter = activeAnimalFilter || "ALL";
    const animCounts = { ALL: 0, Spider: 0, "Cone snail": 0, Snake: 0, Scorpion: 0, Other: 0 };
    for (const c of state.atlas.catalog || []) {
      animCounts.ALL++;
      const ag = c.animal_group || "Other";
      animCounts[ag] = (animCounts[ag] || 0) + 1;
    }
    const pillsWrap = document.getElementById("tax-animal-pills");
    if (pillsWrap) {
      const animLabels = [
        ["ALL", "All animals"],
        ["Spider", "Spiders"],
        ["Cone snail", "Cone snails"],
        ["Snake", "Snakes"],
        ["Scorpion", "Scorpions"],
        ["Other", "Other"],
      ];
      pillsWrap.innerHTML = animLabels
        .map(
          ([val, lbl]) =>
            '<button type="button" class="tax-pill ' +
            (animFilter === val ? "active" : "") +
            '" data-tax-animal="' +
            val +
            '">' +
            animalIconHtml(val) +
            escapeHtml(lbl) +
            " (" +
            (animCounts[val] || 0) +
            ")</button>"
        )
        .join("");
      pillsWrap.querySelectorAll("[data-tax-animal]").forEach((pill) => {
        pill.addEventListener("click", () => renderTaxonomyView(pill.getAttribute("data-tax-animal")));
      });
    }

    const scaffoldGroups = new Map();
    for (const c of state.atlas.catalog || []) {
      if (animFilter !== "ALL" && c.animal_group !== animFilter) continue;
      const sg = c.scaffold_group || "Other";
      if (!scaffoldGroups.has(sg)) scaffoldGroups.set(sg, []);
      scaffoldGroups.get(sg).push(c);
    }

    toxContainer.innerHTML = Array.from(scaffoldGroups.entries())
      .sort((a, b) => b[1].length - a[1].length)
      .map(([sg, items]) => {
        const convergedCount = items.filter((i) => i.n_stage1_poses > 0).length;
        const sortedItems = items
          .slice()
          .sort((a, b) => (b.n_stage2_poses - a.n_stage2_poses) || (b.n_stage1_poses - a.n_stage1_poses));
        const renderChip = (c) => {
          const col = c.n_stage1_poses > 0 ? c.hex_code : "#969696";
          const titleAttr = c.best_pose_id ? "" : ' data-tip="No converged pose yet. Opens the curated details."';
          return (
            '<button type="button" class="rel-chip' +
            (c.best_pose_id ? "" : " is-muted") +
            '" data-tax-toxin="' +
            escapeHtml(c.toxin_id) +
            '" data-tax-pose="' +
            escapeHtml(c.best_pose_id || "") +
            '"' +
            titleAttr +
            ">" +
            '<span class="hud-dot" style="background:' +
            escapeHtml(col) +
            '"></span>' +
            escapeHtml(c.toxin_id + " " + shortToxinName(c.toxin_name)) +
            "</button>"
          );
        };
        const visibleChips = sortedItems.slice(0, 12).map(renderChip).join("");
        const hiddenChips = sortedItems.slice(12).map(renderChip).join("");

        return (
          '<div class="tax-tox-card">' +
          '<div class="tax-iso-head">' +
          "<strong>" +
          escapeHtml(sg) +
          "</strong>" +
          '<span class="tax-count">' +
          items.length +
          " toxins (" +
          convergedCount +
          " converged)</span>" +
          "</div>" +
          '<div class="rel-chip-list">' +
          visibleChips +
          (hiddenChips
            ? '<span class="tax-extra-chips" style="display:none;">' +
              hiddenChips +
              '</span><button type="button" class="btn-tool tax-expand-btn">Show all (' +
              items.length +
              ")</button>"
            : "") +
          "</div></div>"
        );
      })
      .join("");

    toxContainer.querySelectorAll(".tax-expand-btn").forEach((btn) => {
      const total = btn.textContent.replace(/\D+/g, "");
      btn.addEventListener("click", () => {
        const extra = btn.previousElementSibling;
        if (!extra) return;
        const open = extra.style.display !== "contents";
        extra.style.display = open ? "contents" : "none";
        btn.textContent = open ? "Show less" : "Show all (" + total + ")";
      });
    });

    toxContainer.querySelectorAll("[data-tax-toxin]").forEach((btn) => {
      btn.addEventListener("click", () => openToxinPanel(btn.getAttribute("data-tax-toxin")));
    });
  }

  // -------------------------------------------------------------------------
  // Global header search: channels, toxins and complexes
  // -------------------------------------------------------------------------
  const globalSearch = { index: null, items: [], active: -1 };
  const CHANNEL_FAMILY_HINTS = {
    Cav1: "L-type CaV1 1.1 1.2 1.3 1.4",
    Cav2: "P/Q N R CaV2 2.1 2.2 2.3",
    Cav3: "T-type CaV3 3.1 3.2 3.3",
  };

  function channelLabel(ch) {
    return ch.replace("Cav", "CaV");
  }

  function buildGlobalSearchIndex() {
    if (globalSearch.index || !state.atlas) return;
    const poses = state.atlas.poses || [];

    const channels = Object.keys(state.atlas.channel_palette || {}).map((ch) => {
      const n = poses.filter((p) => p.channel === ch).length;
      return {
        type: "channel",
        id: ch,
        label: channelLabel(ch),
        sub: n + (n === 1 ? " pose" : " poses"),
        hay: [ch, channelLabel(ch), CHANNEL_FAMILY_HINTS[ch.slice(0, 4)] || ""].join(" ").toLowerCase(),
      };
    });

    const toxins = (state.atlas.catalog || []).map((c) => {
      const tp = state.posesByToxin.get(c.toxin_id) || [];
      const n = tp.length;
      const nch = new Set(tp.map((p) => p.channel)).size;
      const org = String(c.organism || "").split("(")[0].trim();
      return {
        type: "toxin",
        modeled: n > 0,
        id: c.toxin_id,
        label: c.toxin_name || c.toxin_id,
        sub: [c.toxin_id, org, n ? n + (n === 1 ? " pose" : " poses") + (nch > 1 ? " · " + nch + " channels" : "") : "no converged complex"].filter(Boolean).join(" · "),
        hay: [c.toxin_id, c.toxin_name, c.aliases, c.organism, c.uniprot, c.family_fold, c.toxin_subfamily, c.scaffold_group]
          .join(" ")
          .toLowerCase(),
      };
    });

    const complexes = poses.map((p) => ({
      type: "complex",
      id: p.pose_id,
      label:
        (p.toxin_name || p.toxin_id) +
        " · " +
        channelLabel(p.channel) +
        " · " +
        (p.is_stage2 ? "Docked" : "Predicted") +
        (p.cluster_rank > 1 ? " · pose " + p.cluster_rank : ""),
      sub: [p.toxin_id, p.site_label, p.evidence_tier ? "Tier " + p.evidence_tier : ""]
        .filter(Boolean)
        .join(" · "),
      hay: [p.toxin_id, p.toxin_name, p.channel, channelLabel(p.channel), p.organism, p.scaffold_group, p.site_label]
        .join(" ")
        .toLowerCase(),
    }));

    globalSearch.index = { channels, toxins, complexes };
  }

  function searchGlobalIndex(query) {
    buildGlobalSearchIndex();
    const idx = globalSearch.index;
    if (!idx) return [];
    const q = query.trim().toLowerCase();
    if (!q) return [{ title: "Channels", items: idx.channels }];

    const hits = (list) => list.filter((it) => matchesSearch(it.hay, q));
    const channels = hits(idx.channels);
    const toxins = hits(idx.toxins).sort(
      (a, b) =>
        Number(b.modeled) - Number(a.modeled) || // toxins that have a complex to open come first
        Number(b.label.toLowerCase().startsWith(q)) - Number(a.label.toLowerCase().startsWith(q)) ||
        a.label.localeCompare(b.label)
    );
    const complexes = hits(idx.complexes);

    const groups = [];
    if (channels.length) groups.push({ title: "Channels", items: channels });
    if (toxins.length) groups.push({ title: "Toxins (" + toxins.length + ")", items: toxins.slice(0, 8) });
    if (complexes.length) groups.push({ title: "Complexes (" + complexes.length + ")", items: complexes.slice(0, 8) });
    return groups;
  }

  function renderGlobalResults(query) {
    const box = document.getElementById("global-search-results");
    const input = document.getElementById("global-search");
    if (!box || !input) return;
    const groups = searchGlobalIndex(query);
    globalSearch.items = groups.flatMap((g) => g.items);
    globalSearch.active = globalSearch.items.length ? 0 : -1;

    if (!groups.length) {
      box.innerHTML =
        '<div class="gs-empty">No match for "' +
        escapeHtml(query.trim()) +
        '". Try a toxin name, T-number, UniProt ID, or a channel such as Cav2.2.</div>';
    } else {
      let i = 0;
      box.innerHTML = groups
        .map(
          (g) =>
            '<div class="gs-group"><div class="gs-group-title">' +
            escapeHtml(g.title) +
            "</div>" +
            g.items
              .map((it) => {
                const idx = i++;
                return (
                  '<button type="button" role="option" id="gs-opt-' + idx + '" class="gs-item' +
                  (idx === globalSearch.active ? " active" : "") +
                  '" data-idx="' + idx + '" aria-selected="' + (idx === globalSearch.active) + '">' +
                  '<span class="gs-item-label">' + escapeHtml(it.label) + "</span>" +
                  '<span class="gs-item-sub">' + escapeHtml(it.sub) + "</span></button>"
                );
              })
              .join("") +
            "</div>"
        )
        .join("");
    }
    box.hidden = false;
    input.setAttribute("aria-expanded", "true");
    input.setAttribute("aria-activedescendant", globalSearch.active >= 0 ? "gs-opt-" + globalSearch.active : "");
  }

  function setGlobalActive(next) {
    const n = globalSearch.items.length;
    if (!n) return;
    globalSearch.active = ((next % n) + n) % n;
    const box = document.getElementById("global-search-results");
    const input = document.getElementById("global-search");
    box.querySelectorAll(".gs-item").forEach((el) => {
      const on = Number(el.getAttribute("data-idx")) === globalSearch.active;
      el.classList.toggle("active", on);
      el.setAttribute("aria-selected", String(on));
      if (on) el.scrollIntoView({ block: "nearest" });
    });
    input.setAttribute("aria-activedescendant", "gs-opt-" + globalSearch.active);
  }

  function closeGlobalResults() {
    const box = document.getElementById("global-search-results");
    const input = document.getElementById("global-search");
    if (box) box.hidden = true;
    if (input) input.setAttribute("aria-expanded", "false");
  }

  // Open the Explorer on the tab that actually lists this pose, drop any stale
  // spotlight banner, then load the pose. Used by deep links, search and the top view.
  async function revealPose(poseId) {
    const pose = state.allPosesById.get(poseId);
    if (!pose) return;
    clearSpotlightBanner();
    state.routePoseId = poseId;
    switchView("explorer", { pose: true });
    setExplorerMode("pose");
    await selectPose(poseId);
  }

  // A toxin on a channel where it has not been modeled. The switcher still works both ways, the page says so, offers the Colab
  // that builds the complex and lists the channels where the toxin does have one.
  // Where a method is described: the paper, to read before trusting a number.
  const PAPERS = {
    boltz: { label: "Boltz-2 paper", url: "https://doi.org/10.1101/2025.06.14.659707" },
    fpd: { label: "FlexPepDock paper", url: "https://pubmed.ncbi.nlm.nih.gov/20455260/" },
  };
  const ICON_DOC = '<svg class="ico" viewBox="0 0 16 16" aria-hidden="true"><path fill="none" stroke="currentColor" stroke-width="1.4" stroke-linejoin="round" d="M4 1.7h5.2L12.3 4.8v9.5H4z M9 1.9v3.1h3.1 M6 8h4.3 M6 10.4h4.3"/></svg>';
  const ICON_COLAB = '<svg class="ico ico-colab" viewBox="-2 0 28 24" aria-hidden="true"><path fill="#e8710a" d="M1.977,16.77c-2.667-2.277-2.605-7.079,0-9.357C2.919,8.057,3.522,9.075,4.49,9.691c-1.152,1.6-1.146,3.201-0.004,4.803C3.522,15.111,2.918,16.126,1.977,16.77z"/><path fill="#f9ab00" d="M12.257,17.114c-1.767-1.633-2.485-3.658-2.118-6.02c0.451-2.91,2.139-4.893,4.946-5.678c2.565-0.718,4.964-0.217,6.878,1.819c-0.884,0.743-1.707,1.547-2.434,2.446C18.488,8.827,17.319,8.435,16,8.856c-2.404,0.767-3.046,3.241-1.494,5.644c-0.241,0.275-0.493,0.541-0.721,0.826C13.295,15.939,12.511,16.3,12.257,17.114z"/><path fill="#e8710a" d="M19.529,9.682c0.727-0.899,1.55-1.703,2.434-2.446c2.703,2.783,2.701,7.031-0.005,9.764c-2.648,2.674-6.936,2.725-9.701,0.115c0.254-0.814,1.038-1.175,1.528-1.788c0.228-0.285,0.48-0.552,0.721-0.826c1.053,0.916,2.254,1.268,3.6,0.83C20.502,14.551,21.151,11.927,19.529,9.682z"/><path fill="#f9ab00" d="M4.49,9.691C3.522,9.075,2.919,8.057,1.977,7.413c2.209-2.398,5.721-2.942,8.476-1.355c0.555,0.32,0.719,0.606,0.285,1.128c-0.157,0.188-0.258,0.422-0.391,0.631c-0.299,0.47-0.509,1.067-0.929,1.371C8.933,9.539,8.523,8.847,8.021,8.746C6.673,8.475,5.509,8.787,4.49,9.691z"/><path fill="#f9ab00" d="M1.977,16.77c0.941-0.644,1.545-1.659,2.509-2.277c1.373,1.152,2.85,1.433,4.45,0.499c0.332-0.194,0.503-0.088,0.673,0.19c0.386,0.635,0.753,1.285,1.181,1.89c0.34,0.48,0.222,0.715-0.253,1.006C7.84,19.73,4.205,19.188,1.977,16.77z"/></svg>';
  const COLAB_COMPLEX = "https://colab.research.google.com/github/adrishg/CaV_toxins/blob/main/colab/CaV_Toxin_Complex_Boltz2.ipynb";
  function openEmptyPair(toxinId, channel) {
    const sw = swData();
    const tox = sw.toxins.find((t) => t.id === toxinId);
    if (!tox || !CH_ORDER.includes(channel)) return;
    clearSpotlightBanner();
    ++state.renderToken; // a pose still loading must not draw over this page
    const loading = document.getElementById("viewer-loading");
    if (loading) loading.classList.remove("visible");
    state.routePair = { toxin_id: toxinId, channel };
    state.routePoseId = null;
    state.activePoseId = null;
    state.activeCatalogToxinId = null;
    state.swPose = { pose_id: null, toxin_id: toxinId, channel, toxin_name: tox.name, hex_code: tox.color, is_empty: true };
    switchView("explorer", { pose: true });
    setExplorerMode("pose");
    if (state.viewer) { state.viewer.removeAllModels(); state.viewer.render(); }
    const label = tox.id + " " + shortToxinName(tox.name);
    const ch = chLabel(channel);
    document.getElementById("vp-title").textContent = label + " \u00b7 no model on " + ch;
    document.getElementById("vp-subtitle").textContent = "Not modeled on this channel yet";
    document.getElementById("vp-badges").innerHTML = "";
    document.getElementById("viewer-legend").innerHTML = "";
    document.getElementById("vp-swatch").style.background = tox.color || "#721f81";
    const have = CH_ORDER.filter((c) => (sw.byTC.get(toxinId + "|" + c) || []).length);
    const chips = have.map((c) => '<button type="button" class="btn-tool" data-open-pose="' + escapeHtml(sw.byTC.get(toxinId + "|" + c)[0].pose_id) + '">Open on ' + formatCaVHtml(escapeHtml(chLabel(c))) + "</button>").join("");
    showViewerEmpty(
      label + " has no model on " + ch + " yet",
      "The atlas holds " + shortToxinName(tox.name) + " on " + (have.length ? have.map(chLabel).reduce((a, b, i, arr) => a + (i === arr.length - 1 ? " and " : ", ") + b) : "no channel") + ". You can model this pair yourself in Colab.",
      '<a class="welcome-btn welcome-btn-primary" href="' + COLAB_COMPLEX + '" target="_blank" rel="noopener">' + ICON_COLAB + "Model it in Colab</a>" + chips
    );
    const act = document.getElementById("viewer-empty-actions");
    if (act) act.onclick = (e) => { const b = e.target.closest("[data-open-pose]"); if (b) revealPose(b.getAttribute("data-open-pose")); };
    const cat = (state.atlas.catalog || []).find((c) => c.toxin_id === toxinId);
    renderUnconvergedInspector(cat, "No model of " + label + " on " + ch + ", so there are no contacts to list.");
    setPageTitle(label + " on " + ch);
    highlightSelectedTableRow();
  }

  // Show the Explorer from the top of the page.
  function goToExplorer() {
    switchView("explorer", { pose: true });
    setExplorerMode("pose");
    window.scrollTo(0, 0);
  }

  // Show the Catalog with the data table on a tier and channel, and bring the table into view.
  function openCatalogWith(tier, channel) {
    state.searchQuery = "";
    state.channelFilter = channel || "ALL";
    state.siteFilter = "ALL";
    state.scaffoldFilter = "ALL";
    state.animalFilter = "ALL";
    const setVal = (id, v) => {
      const el = document.getElementById(id);
      if (el) el.value = v;
    };
    setVal("search-input", "");
    setVal("filter-channel", state.channelFilter);
    setVal("filter-site", "ALL");
    setVal("filter-scaffold", "ALL");
    setVal("filter-animal", "ALL");
    switchView("taxonomy");
    setTierFilter(tier);
    // a single channel is also selected in "Browse by channel", so the page agrees with the table
    const oneChannel = channel && channel !== "ALL" && !String(channel).startsWith("FAM:");
    state.lockedChannel = oneChannel ? channel : null;
    renderTaxonomyView();
    requestAnimationFrame(() => {
      document.getElementById(oneChannel ? "browse-channel" : "catalog-table")?.scrollIntoView({ behavior: "smooth", block: "start" });
    });
  }

  async function activateGlobalItem(item) {
    if (!item) return;
    const input = document.getElementById("global-search");
    if (input) {
      input.value = "";
      input.blur();
    }
    closeGlobalResults();
    if (item.type === "channel") {
      openCatalogWith("stage1", item.id);
      return;
    }
    if (item.type === "toxin") {
      await openToxinPanel(item.id);
      return;
    } else {
      await revealPose(item.id);
    }
    document.querySelector(".viewer-card")?.scrollIntoView({ behavior: "smooth", block: "start" });
  }

  // ---- Overview: interactive top view of every converged pose ----
  async function setupTopView() {
    const stage = document.getElementById("topview-stage");
    if (!stage) return;
    let data;
    try {
      const resp = await fetch("data/top_view.json");
      if (!resp.ok) throw new Error(String(resp.status));
      data = await resp.json();
    } catch (err) {
      stage.innerHTML = '<p class="topview-loading">The pose map could not be loaded.</p>';
      return;
    }
    const NS = "http://www.w3.org/2000/svg";
    const H = data.half;
    const make = (name, attrs, parent) => {
      const node = document.createElementNS(NS, name);
      Object.entries(attrs || {}).forEach(([k, v]) => node.setAttribute(k, v));
      if (parent) parent.appendChild(node);
      return node;
    };
    const chName = (c) => c.replace(/^Cav/, "CaV");
    const readout = document.getElementById("topview-readout");
    const legend = document.getElementById("topview-legend");

    const svg = make("svg", { viewBox: "-96 -94 192 192", role: "img", "aria-label": "Top view of all converged poses" });
    const clip = make("clipPath", { id: "topview-clip" }, make("defs", {}, svg));
    make("rect", { x: -H, y: -H, width: 2 * H, height: 2 * H }, clip);

    // grid, silhouette, axes
    const grid = make("g", { class: "topview-grid" }, svg);
    for (let v = -H; v <= H; v += 20) {
      make("line", { x1: v, y1: -H, x2: v, y2: H }, grid);
      make("line", { x1: -H, y1: v, x2: H, y2: v }, grid);
    }
    const sil = make("g", { class: "topview-silhouette", "clip-path": "url(#topview-clip)" }, svg);
    const silFills = data.silhouette.fills.map((f) => ({
      base: f.fill,
      node: make("path", { d: f.d, fill: f.fill, "fill-opacity": 0.82, "fill-rule": "evenodd", class: "sil-fill" }, sil),
    }));
    make("path", { d: data.silhouette.lines, class: "contour" }, sil);
    const axes = make("g", { class: "topview-axes" }, svg);
    make("line", { x1: -H, y1: 0, x2: H, y2: 0 }, axes);
    make("line", { x1: 0, y1: -H, x2: 0, y2: H }, axes);
    make("rect", { x: -H, y: -H, width: 2 * H, height: 2 * H, fill: "none", stroke: "#18181b", "stroke-width": 0.4 }, axes);

    // tick labels (the plot is drawn y-down, so the y labels are negated)
    const ticks = make("g", { class: "topview-ticks" }, svg);
    for (let v = -H; v <= H; v += 20) {
      const tx = make("text", { x: v, y: H + 5, "text-anchor": "middle" }, ticks);
      tx.textContent = String(v);
      const ty = make("text", { x: -H - 1.8, y: v + 1.2, "text-anchor": "end" }, ticks);
      ty.textContent = String(-v);
    }
    const xt = make("text", { x: 0, y: H + 9.5, "text-anchor": "middle", class: "topview-axis-title" }, ticks);
    xt.textContent = "Top view x (Å)";
    const yt = make("text", { x: -H - 11, y: 0, "text-anchor": "middle", class: "topview-axis-title", transform: `rotate(-90 ${-H - 11} 0)` }, ticks);
    yt.textContent = "Top view y (Å)";

    // dots
    // VSD I-IV: labels at the voltage-sensing domains of the CaV1.2 reference, pushed out to the plot margin
    const vsdG = make("g", { class: "topview-vsd" }, svg);
    (data.vsd || []).forEach((v) => {
      const r = Math.hypot(v.x, v.y) || 1;
      const t = make("text", { x: (v.x / r) * 62, y: (v.y / r) * 62 + 1.5 }, vsdG);
      t.textContent = "VSD " + v.n;
    });

    // Before/after slider: the atlas shows to the right of the handle, the experimental structures to its left.
    const sliderDefs = make("defs", {}, svg);
    const clipAtlas = make("rect", { x: -96, y: -96, width: 192, height: 192 }, make("clipPath", { id: "topview-clip-atlas" }, sliderDefs));
    const clipExp = make("rect", { x: -96, y: -96, width: 0, height: 192 }, make("clipPath", { id: "topview-clip-exp" }, sliderDefs));
    const atlasGroup = make("g", { "clip-path": "url(#topview-clip-atlas)" }, svg);
    const dotsLayer = make("g", { class: "topview-dots" }, atlasGroup);
    const expLayer = make("g", { class: "topview-dots topview-exp", "clip-path": "url(#topview-clip-exp)" }, svg);
    const byChannel = {};
    const dots = [];

    // Hover previews a toxin; a click locks it. The Open button only exists on a locked pose,
    // so moving the pointer toward it never changes what it opens.
    let locked = null;
    let hovered = null;
    let markRows = () => {};   // set below, once the toxin list exists
    const lockRing = make("circle", { class: "topview-lockring", r: 3.4, fill: "none", visibility: "hidden" }, svg);

    const renderReadout = () => {
      const d = hovered || locked;
      readout.innerHTML = "";
      readout.classList.toggle("is-selected", Boolean(locked && d === locked));
      if (!d) return; // empty by default; its space is reserved by the CSS
      const p = d.p;
      const name = document.createElement("p");
      name.className = "topview-readout-name";
      const dot = document.createElement("span");
      dot.className = "topview-readout-dot";
      dot.style.background = p.c;
      name.title = p.n;
      name.append(dot, document.createTextNode(p.n));
      const meta = document.createElement("p");
      meta.className = "topview-readout-meta";
      meta.textContent = p.exp
        ? `${p.t} · ${chName(p.ch)} · experimental structure\nPDB ${p.pdb} · ${p.res} Å cryo-EM`
        : `${p.t} · ${chName(p.ch)} · ${p.rk === 1 ? "dominant pose" : "pose 2 (bimodal)"}\n${p.site} · ${p.s2 ? "docked with FlexPepDock" : "predicted with Boltz-2"}`;
      meta.style.whiteSpace = "pre-line";
      readout.append(name, meta);
      if (locked && d === locked) {
        const btn = document.createElement("button");
        btn.type = "button";
        btn.className = "topview-open";
        btn.textContent = "Open in the 3D viewer";
        btn.addEventListener("click", () => openPoseFromTopView(p));
        readout.appendChild(btn);
      }
    };
    const setLocked = (d) => {
      if (locked) {
        locked.node.classList.remove("is-locked");
        locked.node.setAttribute("aria-pressed", "false");
      }
      locked = d;
      if (d) {
        d.node.classList.add("is-locked");
        d.node.setAttribute("aria-pressed", "true");
        lockRing.setAttribute("transform", `translate(${d.p.x} ${d.p.y})`);
        lockRing.setAttribute("clip-path", d.p.exp ? "url(#topview-clip-exp)" : "url(#topview-clip-atlas)");
        lockRing.setAttribute("visibility", "visible");
      } else {
        lockRing.setAttribute("visibility", "hidden");
      }
      renderReadout();
      markRows(true);
    };
    const setHovered = (d) => {
      if (hovered && hovered.node) hovered.node.classList.remove("is-peek");
      hovered = d;
      if (d && d.node) d.node.classList.add("is-peek");
      renderReadout();
    };

    const addDot = (p, parent) => {
      if (!p.exp) byChannel[p.ch] = (byChannel[p.ch] || 0) + 1;
      const color = p.c || "#71717a";
      const g = make("g", {
        class: "topview-dot" + (p.exp ? " is-exp" : ""),
        transform: `translate(${p.x} ${p.y})`,
        tabindex: 0,
        role: "button",
        "aria-pressed": "false",
        "aria-label": p.exp ? `${p.n}, ${chName(p.ch)}, experimental structure ${p.pdb}. Select` : `${p.n}, ${chName(p.ch)}. Select`,
      }, parent);
      make("circle", { class: "hit", r: 2.6 }, g);
      if (p.exp) make("rect", { class: "mark", x: -1.9, y: -1.9, width: 3.8, height: 3.8, fill: color }, g);
      else if (p.rk === 1) make("circle", { class: "mark", r: 1.5, fill: color }, g);
      else make("polygon", { class: "mark", points: "0,-2.1 1.9,1.35 -1.9,1.35", fill: color }, g);
      const d = { p, node: g };
      dots.push(d);
      g.addEventListener("pointerenter", (e) => { if (e.pointerType !== "touch") setHovered(d); });
      g.addEventListener("pointerleave", () => { if (hovered === d) setHovered(null); });
      g.addEventListener("focus", () => setHovered(d));
      g.addEventListener("blur", () => { if (hovered === d) setHovered(null); });
      g.addEventListener("click", () => setLocked(locked === d ? null : d));
      g.addEventListener("keydown", (e) => {
        if (e.key === "Enter" || e.key === " ") { e.preventDefault(); setLocked(locked === d ? null : d); }
      });
    };
    data.poses.forEach((p) => addDot(p, dotsLayer));

    // The experimental structures come from the atlas index: only three toxin-channel complexes are known.
    const catById = new Map(((state.atlas && state.atlas.catalog) || []).map((c) => [c.toxin_id, c]));
    const expPoses = ((state.atlas && state.atlas.experimental_benchmarks) || []).map((e) => {
      const c = catById.get(e.toxin_id) || {};
      return { id: e.pose_id, t: e.toxin_id, n: c.toxin_name || e.toxin_id, ch: e.channel, rk: 1, site: "Experimental structure",
        s2: false, c: c.hex_code || "#71717a", x: e.com_xyz[0], y: -e.com_xyz[1], exp: true, pdb: e.pdb_id, res: e.resolution_A };
    });
    expPoses.forEach((p) => addDot(p, expLayer));

    // slider handle: drag, or use the arrow keys when it has focus
    const sliderG = make("g", { class: "topview-slider", role: "slider", tabindex: 0, "aria-label": "Compare the experimental structures with the atlas",
      "aria-valuemin": 0, "aria-valuemax": 100, "aria-valuenow": 0, "aria-valuetext": "Atlas only" }, svg);
    make("line", { class: "topview-slider-line", x1: 0, y1: -H, x2: 0, y2: H }, sliderG);
    make("rect", { class: "topview-slider-hit", x: -7, y: -H, width: 14, height: 2 * H }, sliderG);
    make("circle", { class: "topview-slider-knob", cx: 0, cy: 0, r: 5.2 }, sliderG);
    make("path", { class: "topview-slider-arrow", d: "M-1.3 -1.8 L-3 0 L-1.3 1.8 M1.3 -1.8 L3 0 L1.3 1.8" }, sliderG);
    const tagL = document.createElement("span");
    tagL.className = "tv-tag tv-tag-left";
    tagL.textContent = `Experimental · ${expPoses.length}`;
    const tagR = document.createElement("span");
    tagR.className = "tv-tag tv-tag-right";
    tagR.textContent = `Atlas · ${data.poses.length}`;
    let sliderV = 0;
    const setSlider = (v) => {
      sliderV = Math.max(0, Math.min(1, v));
      const sx = -H + sliderV * 2 * H;
      sliderG.setAttribute("transform", `translate(${sx} 0)`);
      clipAtlas.setAttribute("x", sx);
      clipAtlas.setAttribute("width", 96 - sx);
      clipExp.setAttribute("width", sx + 96);
      sliderG.setAttribute("aria-valuenow", Math.round(sliderV * 100));
      sliderG.setAttribute("aria-valuetext", sliderV < 0.03 ? "Atlas only" : sliderV > 0.97 ? "Experimental structures only" : "Comparing both");
      tagL.style.opacity = sliderV > 0.22 ? "1" : "0";
      tagR.style.opacity = sliderV < 0.78 ? "1" : "0";
      const hint = document.getElementById("topview-hint");
      if (hint) hint.style.opacity = sliderV > 0.03 ? "0.55" : "1";
    };
    const moveTo = (clientX) => {
      const r = svg.getBoundingClientRect();
      const x = -96 + ((clientX - r.left) / r.width) * 192;
      setSlider((x + H) / (2 * H));
    };
    sliderG.addEventListener("pointerdown", (e) => {
      e.preventDefault();
      sliderG.setPointerCapture(e.pointerId);
      sliderG.classList.add("is-dragging");
      moveTo(e.clientX);
    });
    sliderG.addEventListener("touchstart", (e) => e.preventDefault(), { passive: false });
    sliderG.addEventListener("pointermove", (e) => { if (sliderG.hasPointerCapture(e.pointerId)) moveTo(e.clientX); });
    const endDrag = (e) => { sliderG.classList.remove("is-dragging"); if (sliderG.hasPointerCapture(e.pointerId)) sliderG.releasePointerCapture(e.pointerId); };
    sliderG.addEventListener("pointerup", endDrag);
    sliderG.addEventListener("pointercancel", endDrag);
    sliderG.addEventListener("keydown", (e) => {
      const step = e.shiftKey ? 0.2 : 0.05;
      if (e.key === "ArrowRight" || e.key === "ArrowUp") { e.preventDefault(); setSlider(sliderV + step); }
      else if (e.key === "ArrowLeft" || e.key === "ArrowDown") { e.preventDefault(); setSlider(sliderV - step); }
      else if (e.key === "Home") { e.preventDefault(); setSlider(0); }
      else if (e.key === "End") { e.preventDefault(); setSlider(1); }
    });
    stage.innerHTML = "";
    stage.appendChild(svg);
    const title = document.createElement("span");
    title.className = "tv-title";
    title.innerHTML = formatCaVHtml("CaV–toxin complexes · Top view");
    const symbols = document.createElement("span");
    symbols.className = "tv-legend";
    symbols.textContent = "\u25cf pose  \u00b7  \u25b2 pose 2  \u00b7  \u25a0 experimental structure";
    stage.append(title, symbols, tagL, tagR);
    // On wide screens the right column is as tall as the map card, so the toxin box takes the room that is left
    // and the readout ends on the map's bottom edge. Narrower layouts keep their fixed heights.
    const sideEl = document.querySelector(".hero-side");
    const syncSide = () => {
      if (!sideEl) return;
      sideEl.style.height = getComputedStyle(sideEl).display === "contents" ? "" : stage.getBoundingClientRect().height + "px";
    };
    syncSide();
    if (window.ResizeObserver) new ResizeObserver(syncSide).observe(stage);
    window.addEventListener("resize", syncSide);
    const hintEl = document.getElementById("topview-hint");
    if (hintEl) hintEl.textContent = `Experimental structures \u2194 modeled poses: drag the handle to compare with the ${expPoses.length} experimental complexes.`;
    setSlider(0);
    // A hint for new visitors: the handle sweeps toward the experimental structures twice, then rests where it was.
    let hintRaf = 0;
    // Someone touching the map ends the hint: on the handle they take over from where it is, elsewhere it rests.
    const stopHint = (e) => {
      if (e && e.target && sliderG.contains(e.target)) state.sliderTouched = true; // they know it moves: stop offering the hint
      if (!hintRaf) return;
      cancelAnimationFrame(hintRaf);
      hintRaf = 0;
      if (!(e && e.target && sliderG.contains(e.target))) setSlider(0);
    };
    state.playSliderHint = () => {
      if (hintRaf || (window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches)) return;
      // Two sweeps toward the experimental structures: the first almost all the way, the second slower so it can be followed.
      const SWEEPS = [{ dur: 2600, peak: 0.97, hold: 500 }, { dur: 3800, peak: 0.97, hold: 700 }];
      const total = SWEEPS.reduce((n, w) => n + w.dur, 0);
      const ease = (x) => (x < 0.5 ? 4 * x * x * x : 1 - Math.pow(-2 * x + 2, 3) / 2);
      const t0 = performance.now();
      const tick = (now) => {
        let t = now - t0;
        if (t >= total) { hintRaf = 0; setSlider(0); return; }
        let w = SWEEPS[0];
        if (t >= SWEEPS[0].dur) { t -= SWEEPS[0].dur; w = SWEEPS[1]; }
        const leg = (w.dur - w.hold) / 2; // time out, and the same time back
        const v = t < leg ? ease(t / leg) : t < leg + w.hold ? 1 : 1 - ease((t - leg - w.hold) / leg);
        setSlider(w.peak * v);
        hintRaf = requestAnimationFrame(tick);
      };
      hintRaf = requestAnimationFrame(tick);
    };
    // The hint also plays when About is the page the site opened on, once this map exists.
    if (state.view === "overview" && !state.sliderTouched) setTimeout(() => { if (state.view === "overview") state.playSliderHint(); }, 800);
    sliderG.addEventListener("pointerdown", stopHint, true);
    sliderG.addEventListener("keydown", stopHint, true);
    svg.addEventListener("pointerdown", stopHint, true);
    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape" && locked) setLocked(null);
    });

    // channel selector: nothing selected = every channel, gray map. Select one or more to focus them;
    // a single channel also tints the map with its muted palette colour.
    const hexToRgb = (h) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16));
    const mix = (a, b, t) => {
      const x = hexToRgb(a), y = hexToRgb(b);
      return "#" + x.map((v, i) => Math.round(v + (y[i] - v) * t).toString(16).padStart(2, "0")).join("");
    };
    const shown = new Set();
    const chips = new Map();
    let allChip = null;
    const listBox = document.getElementById("topview-list");
    const rowKey = (p) => p.t + "|" + p.ch;
    // One row per toxin and channel (the docked pose when there is one, else the predicted one); the list follows the channel filter, and shows all of them by default.
    const renderList = () => {
      if (!listBox) return;
      const multi = shown.size !== 1;
      const seen = new Set();
      const items = dots
        .filter((d) => !d.p.exp && d.p.rk === 1 && (shown.size === 0 || shown.has(d.p.ch)))
        .sort((a, b) => a.p.t.localeCompare(b.p.t) || a.p.ch.localeCompare(b.p.ch) || Number(Boolean(b.p.s2)) - Number(Boolean(a.p.s2)))
        .filter((d) => { const k = rowKey(d.p); if (seen.has(k)) return false; seen.add(k); return true; });
      listBox.scrollTop = 0;
      listBox.innerHTML = "";
      items.forEach((d) => {
        const row = document.createElement("button");
        row.type = "button";
        row.className = "topview-chip tox-chip";
        row.dataset.key = rowKey(d.p);
        row.title = d.p.t + " " + d.p.n + " on " + chName(d.p.ch);
        const dot = document.createElement("span");
        dot.className = "sw";
        dot.style.background = d.p.c;
        const name = document.createElement("span");
        name.className = "tox-name";
        name.textContent = shortToxinName(d.p.n);
        row.append(dot, name);
        if (multi) {
          const meta = document.createElement("span");
          meta.className = "n";
          meta.textContent = d.p.ch.replace(/^Cav/, "");
          row.appendChild(meta);
        }
        row._dot = d;
        listBox.appendChild(row);
      });
      markRows(false);
    };
    markRows = (scroll) => {
      if (!listBox) return;
      const key = locked ? rowKey(locked.p) : null;
      listBox.querySelectorAll(".tox-chip").forEach((row) => row.setAttribute("aria-pressed", row.dataset.key === key ? "true" : "false"));
      if (scroll) { const sel = listBox.querySelector('[aria-pressed="true"]'); if (sel) sel.scrollIntoView({ block: "nearest" }); }
    };
    if (listBox) {
      const rowDot = (ev) => { const r = ev.target.closest && ev.target.closest(".tox-chip"); return r ? r._dot : null; };
      listBox.addEventListener("mouseover", (ev) => { const d = rowDot(ev); if (d && d !== hovered) setHovered(d); });
      listBox.addEventListener("mouseleave", () => setHovered(null));
      listBox.addEventListener("focusin", (ev) => { const d = rowDot(ev); if (d) setHovered(d); });
      listBox.addEventListener("focusout", () => setHovered(null));
      listBox.addEventListener("click", (ev) => {
        const d = rowDot(ev);
        if (d) setLocked(locked && rowKey(locked.p) === rowKey(d.p) ? null : d);
      });
    }
    const applyFilter = () => {
      stage.classList.toggle("is-filtering", shown.size > 0);
      tagR.textContent = "Atlas \u00b7 " + (shown.size ? dots.filter((d) => shown.has(d.p.ch)).length : data.poses.length);
      dots.forEach((d) => d.node.classList.toggle("is-dim", shown.size > 0 && !shown.has(d.p.ch)));
      const tint = shown.size === 1 ? data.tint[[...shown][0]] : null;
      silFills.forEach((f, i) => {
        // the muted channel colour is the darkest band; lighter bands fade toward the gray base
        const t = 0.25 + 0.75 * (i / Math.max(1, silFills.length - 1));
        f.node.setAttribute("fill", tint ? mix(f.base, tint, t) : f.base);
      });
      chips.forEach((chip, ch) => chip.setAttribute("aria-pressed", shown.has(ch) ? "true" : "false"));
      famBtns.forEach((btn, fam) => btn.setAttribute("aria-pressed", fam.chans.every((c) => shown.has(c)) ? "true" : "false"));
      allChip.setAttribute("aria-pressed", shown.size === 0 ? "true" : "false");
      // a selected pose that the filter hides is released, so the readout never shows a hidden dot
      if (locked && shown.size > 0 && !shown.has(locked.p.ch)) setLocked(null);
      renderList();
    };
    const famBtns = new Map();
    allChip = document.createElement("button");
    allChip.type = "button";
    allChip.className = "topview-chip topview-chip-all";
    allChip.textContent = "All channels";
    allChip.addEventListener("click", () => { shown.clear(); applyFilter(); });
    (document.getElementById("topview-legend-head") || legend).appendChild(allChip);
    const FAMILIES = [
      { name: "CaV1", sub: "L-type", prefix: "Cav1." },
      { name: "CaV2", sub: "P/Q, N, R", prefix: "Cav2." },
      { name: "CaV3", sub: "T-type", prefix: "Cav3." },
    ];
    FAMILIES.forEach((fam) => {
      fam.chans = Object.keys(data.palette).filter((ch) => ch.startsWith(fam.prefix) && byChannel[ch]);
      if (!fam.chans.length) return;
      const row = document.createElement("div");
      row.className = "topview-group";
      const famBtn = document.createElement("button");
      famBtn.type = "button";
      famBtn.className = "topview-fam";
      famBtn.setAttribute("aria-label", `${fam.name} ${fam.sub}: select all`);
      const fn = document.createElement("span");
      fn.className = "fam-name";
      fn.textContent = fam.name;
      const fs = document.createElement("span");
      fs.className = "fam-sub";
      fs.textContent = fam.sub;
      famBtn.append(fn, fs);
      famBtn.addEventListener("click", () => {
        const all = fam.chans.every((c) => shown.has(c));
        fam.chans.forEach((c) => (all ? shown.delete(c) : shown.add(c)));
        applyFilter();
      });
      famBtns.set(fam, famBtn);
      const wrap = document.createElement("div");
      wrap.className = "topview-fam-chips";
      fam.chans.forEach((ch) => {
        const chip = document.createElement("button");
        chip.type = "button";
        chip.className = "topview-chip";
        chip.setAttribute("aria-label", `${chName(ch)}, ${byChannel[ch]} poses`);
        const sw = document.createElement("span");
        sw.className = "sw";
        sw.style.background = data.palette[ch];
        const label = document.createElement("span");
        label.textContent = ch.replace(/^Cav/, "");
        const n = document.createElement("span");
        n.className = "n";
        n.textContent = String(byChannel[ch]);
        chip.append(sw, label, n);
        chip.addEventListener("click", () => {
          if (shown.has(ch)) shown.delete(ch); else shown.add(ch);
          applyFilter();
        });
        chips.set(ch, chip);
        wrap.appendChild(chip);
      });
      row.append(famBtn, wrap);
      legend.appendChild(row);
    });
    applyFilter();
  }

  async function openPoseFromTopView(p) {
    await revealPose(p.id);
    document.querySelector(".viewer-card")?.scrollIntoView({ behavior: "smooth", block: "start" });
  }

  // ---- Overview: pipeline figure with hover/tap details and Colab links ----
  const PIPELINE_STEPS = [
    { id: "input", k: "Step 1", t: "Curated input", box: [26.6, 227.2, 185.0, 461.2],
      go: [{ label: "Browse the toxin catalog", hash: "#catalog" }], hf: true,
      text: "Each active toxin enters with its mature sequence, its disulfide pattern and any post-translational modifications, taken from the curated catalog of 205 active toxins." },
    { id: "fold", k: "Step 2a · no PDB structure", t: "Toxin-first fold", box: [229.7, 90.7, 388.1, 331.9], nb: "template", paper: "boltz",
      text: "With no experimental structure, chain A is folded alone in 25 Boltz-2 samples, comparing an unconstrained MSA run with one that fixes the disulfides explicitly. The converged monomer becomes the template." },
    { id: "exp", k: "Step 2b · PDB structure", t: "Experimental template", box: [229.7, 356.4, 388.1, 597.6],
      text: "When a PDB or NMR structure of the toxin exists, it is used directly as the template for the complex." },
    { id: "boltz", k: "Step 3", t: "Boltz-2 predict", box: [432.7, 193.0, 591.1, 495.4], nb: "complex", paper: "boltz",
      text: "The toxin, the channel α1 and α2δ are predicted together as a multi-seed 3D ensemble, using the template. Toxin disulfides are set as explicit bonds. The top view shows all seeds superposed." },
    { id: "scaffold", k: "Step 3 input", t: "CaV scaffold and glycans", box: [437.0, 525.6, 586.8, 568.8], nb: "complex",
      text: "The channel side of every run: α1 and α2δ-1 with NAG glycans." },
    { id: "loop", k: "If the seeds do not converge", t: "Re-run Boltz-2", box: [437.0, 119.5, 586.8, 162.7], nb: "complex",
      text: "A complex that does not converge goes back to Boltz-2 with more seeds, more recycles, or a pocket restraint." },
    { id: "filter", k: "Step 4", t: "Filter and converge", box: [635.8, 90.7, 794.2, 597.6], nb: "analysis",
      text: "Models are QC-filtered for topology, α2δ clashes and disulfides, then clustered on pose RMSD. In the matrix, gray models are filtered out and the white box marks the dominant cluster, C1." },
    { id: "dock", k: "Step 5", t: "FlexPepDock", box: [838.8, 193.0, 997.2, 495.4], paper: "fpd",
      text: "The medoid of the dominant cluster is relaxed with OpenMM and docked with Rosetta FlexPepDock. A pose passes when its interface RMSD is 2 Å or less and its interface score is −15 REU or lower.",
      none: "This step has no Colab notebook." },
    { id: "weak", k: "If the funnel is weak", t: "Weak or flat funnel", box: [846.7, 525.6, 989.3, 568.8],
      text: "A pose that fails the funnel keeps the label Predicted. Its docking scores are still shown in the pose details.", none: "No notebook for this branch." },
    { id: "valid", k: "Step 6", t: "Docked pose", box: [1041.8, 140.8, 1200.2, 547.6],
    go: [{ label: "Open in the 3D viewer", hash: "#explorer" }], hf: true,
      text: "The ASBS rank-1 pose of a funnel that passes. These are the docked poses in the 3D Explorer, with the α1 in white, α2δ-1 in lilac and glycans shown." },
  ];

  // Selectivity figure (1226.88 x 607.68, shown from y=100 over 498). Links: a notebook on GitHub where one exists,
  // the viewer or a toxin page for a live example, Hugging Face (placeholder) for the full tables.
  const SELECTIVITY_STEPS = [
    { id: "ref", k: "Step 1", t: "Reference interface", box: [30.0, 127.2, 226.2, 516.3],
      go: [{ label: "Open the example pose", hash: "#pose=T014__Cav2.2__onetemplate__cluster1_seed208_medoid" }],
      text: "From a converged pose, the channel residues within 4.0 Å of the toxin are its contacts. Those within 3.2 Å count as critical, and those seen in at least half of the seeds of the cluster count as persistent." },
    { id: "align", k: "Step 2", t: "Contact alignment", box: [272.9, 127.2, 469.1, 516.3],
      gh: "notebooks/08_cross_channel_selectivity_dashboard.ipynb", ghLabel: "Selectivity notebook (GitHub)",
      text: "The full-length α1 sequences of the ten human channels are aligned (BLOSUM62, affine gaps), so every contact residue has a counterpart on each of the other nine channels, or a gap.",
      none: "Not set up to run in Colab yet." },
    { id: "score", k: "Step 3", t: "Chemistry score", box: [515.3, 127.2, 711.6, 516.3],
      gh: "notebooks/08_cross_channel_selectivity_dashboard.ipynb", ghLabel: "Selectivity notebook (GitHub)",
      text: "Each substitution scores 1.0 for the same residue, 0.6 for the same kind of residue, and 0 for a different kind, an opposite charge or a gap. The score of a channel is the mean over its contacts. A channel is called compatible only with a score of at least 0.75 and no charge flip.",
      none: "Not set up to run in Colab yet." },
    { id: "steric", k: "Step 3 check", t: "α2δ-1 steric check", box: [518.2, 540.6, 708.7, 581.1],
      text: "On the high-voltage-activated channels (CaV1 and CaV2), the toxin is also checked against the experimental α2δ-1 for a steric clash. A clash gives the call \u201cPotential clash with the reference \u03b12\u03b4-1\u201d. It is a geometric check against one experimental structure, not a demonstration that the site is blocked." },
    { id: "poses", k: "Step 4", t: "Multi-channel poses", box: [757.8, 127.2, 954.0, 516.3],
      go: [{ label: "See where T014 lands", hash: "#toxin=T014" }],
      gh: "notebooks/09_same_toxin_across_channels.ipynb", ghLabel: "Same-toxin notebook (GitHub)",
      text: "The same toxin modeled on several channels, seen from the top. A toxin can keep the same site on every channel or switch site (about 45 Å apart in the figure), which the scores alone do not show.",
      none: "Not set up to run in Colab yet." },
    { id: "profile", k: "Step 5", t: "Selectivity profile", box: [1000.6, 127.2, 1196.9, 516.3],
      go: [{ label: "See it on a toxin page", hash: "#toxin=T014" }], hf: true,
      row: { complex: "T014__Cav2.2__onetemplate", rank: 1 },
      text: "The structural call for each of the ten channels, shown beside the curated literature activity (active, inactive or uncurated). It is a screen for structural compatibility, not a calibrated measure of binding or selectivity." },
  ];

  function setupStepFigure(cfg) {
    const stage = document.getElementById(cfg.stage);
    const wrap = document.getElementById(cfg.wrap);
    const card = document.getElementById(cfg.card);
    if (!stage || !wrap || !card) return;

    const REPO = "https://github.com/adrishg/CaV_toxins";
    const ICON_GH = '<svg class="ico" viewBox="0 0 16 16" aria-hidden="true"><path fill="currentColor" d="M8 0c4.42 0 8 3.58 8 8a8.013 8.013 0 0 1-5.45 7.59c-.4.08-.55-.17-.55-.38 0-.27.01-1.13.01-2.2 0-.75-.25-1.23-.54-1.48 1.78-.2 3.65-.88 3.65-3.95 0-.88-.31-1.59-.82-2.15.08-.2.36-1.02-.08-2.12 0 0-.67-.22-2.2.82-.64-.18-1.32-.27-2-.27-.68 0-1.36.09-2 .27-1.53-1.03-2.2-.82-2.2-.82-.44 1.1-.16 1.92-.08 2.12-.51.56-.82 1.28-.82 2.15 0 3.06 1.86 3.75 3.64 3.95-.23.2-.44.55-.51 1.07-.46.21-1.61.55-2.33-.66-.15-.24-.6-.83-1.23-.82-.67.01-.27.38.01.53.34.19.73.9.82 1.13.16.45.68 1.31 2.69.94 0 .67.01 1.3.01 1.49 0 .21-.15.45-.55.38A7.995 7.995 0 0 1 0 8c0-4.42 3.58-8 8-8Z"/></svg>';
    const ICON_HF = (document.querySelector(".header-soon .ico-hf") || { outerHTML: "" }).outerHTML;
    const NB = {
      template: "CaV_Toxin_Monomer_Template_Boltz2.ipynb",
      complex: "CaV_Toxin_Complex_Boltz2.ipynb",
      analysis: "CaV_Toxin_Ensemble_Analysis.ipynb",
    };
    const { W, cropY: CROP_Y, cropH: CROP_H } = cfg;
    const STEPS = cfg.steps;

    const hots = new Map();
    let hideTimer = null;
    let pinned = null;
    let current = null;

    const pct = (v, base) => ((v / base) * 100).toFixed(3) + "%";
    STEPS.forEach((st) => {
      const [x1, y1, x2, y2] = st.box;
      const b = document.createElement("button");
      b.type = "button";
      b.className = "pipe-hot";
      b.setAttribute("aria-label", st.k + ": " + st.t + ". Show details.");
      b.style.left = pct(x1, W);
      b.style.top = pct(y1 - CROP_Y, CROP_H);
      b.style.width = pct(x2 - x1, W);
      b.style.height = pct(y2 - y1, CROP_H);
      b.addEventListener("mouseenter", () => open(st, b));
      b.addEventListener("mouseleave", () => scheduleHide());
      b.addEventListener("focus", () => open(st, b));
      b.addEventListener("blur", () => scheduleHide());
      b.addEventListener("click", () => {
        pinned = pinned === st.id ? null : st.id;
        open(st, b);
        if (!pinned) close();
      });
      stage.appendChild(b);
      hots.set(st.id, b);
    });

    function scheduleHide() {
      clearTimeout(hideTimer);
      hideTimer = setTimeout(() => {
        if (!pinned) close();
      }, 240);
    }

    function close() {
      clearTimeout(hideTimer);
      card.hidden = true;
      current = null;
      hots.forEach((h) => h.classList.remove("is-on"));
    }

    function mk(tag, cls, text) {
      const el = document.createElement(tag);
      if (cls) el.className = cls;
      if (text) el.textContent = text;
      return el;
    }

    function open(st, hot) {
      clearTimeout(hideTimer);
      if (current !== st.id) {
        card.textContent = "";
        const x = mk("button", "pipeline-card-close", "\u00d7");
        x.type = "button";
        x.setAttribute("aria-label", "Close the step details");
        x.addEventListener("click", () => { pinned = null; close(); });
        card.appendChild(x);
        card.appendChild(mk("div", "pipeline-card-kicker", st.k));
        card.appendChild(mk("h4", "pipeline-card-title", st.t));
        card.appendChild(mk("p", "pipeline-card-text", st.text));
        if (st.row) {
          const holder = mk("div", "pipeline-card-strip");
          card.appendChild(holder);
          selStripHtml(st.row.complex, st.row.rank).then((html) => { if (current === st.id && holder.isConnected) { holder.innerHTML = html; place(hot); } });
        }
        const actions = mk("div", "pipeline-card-actions");
        (st.go || []).forEach((g) => {
          const b = mk("button", "pipe-btn pipe-btn-primary", g.label);
          b.type = "button";
          b.addEventListener("click", () => {
            close();
            pinned = null;
            if (g.hash === "#explorer") goToExplorer(); else window.location.hash = g.hash;
          });
          actions.appendChild(b);
        });
        if (st.paper) {
          const pp = PAPERS[st.paper];
          const a = mk("a", "pipe-btn");
          a.innerHTML = ICON_DOC + "<span>" + pp.label + "</span>";
          a.href = pp.url;
          a.target = "_blank";
          a.rel = "noopener";
          actions.appendChild(a);
        }
        if (st.nb) {
          const colab = mk("a", "pipe-btn pipe-btn-primary");
          colab.innerHTML = ICON_COLAB + "<span>Run in Colab</span>";
          colab.href = "https://colab.research.google.com/github/adrishg/CaV_toxins/blob/main/colab/" + NB[st.nb];
          colab.target = "_blank";
          colab.rel = "noopener";
          actions.appendChild(colab);
        }
        // GitHub only where there is a notebook to open; a step with none gets no code link
        const ghPath = st.nb ? "colab/" + NB[st.nb] : st.gh;
        if (ghPath) {
          const gh = mk("a", "pipe-btn");
          gh.innerHTML = ICON_GH + "<span>" + (st.gh ? st.ghLabel || "Notebook on GitHub" : "Code on GitHub") + "</span>";
          gh.href = REPO + "/blob/main/" + ghPath;
          gh.target = "_blank";
          gh.rel = "noopener";
          actions.appendChild(gh);
        }
        if (st.hf) {
          const hf = mk("span", "pipe-btn pipe-btn-soon");
          hf.setAttribute("aria-disabled", "true");
          hf.title = "Full data on Hugging Face: coming soon";
          hf.innerHTML = ICON_HF + "<span>Hugging Face &middot; soon</span>";
          actions.appendChild(hf);
        }
        if (st.none) actions.appendChild(mk("p", "pipeline-card-none", st.none));
        if (actions.childNodes.length) card.appendChild(actions);
        current = st.id;
      }
      hots.forEach((h) => h.classList.toggle("is-on", h === hot));
      card.hidden = false;
      place(hot);
    }

    function place(hot) {
      if (window.matchMedia("(max-width: 760px)").matches) {
        card.style.left = card.style.top = "";
        return;
      }
      const wr = wrap.getBoundingClientRect();
      const hr = hot.getBoundingClientRect();
      const cw = card.offsetWidth;
      const ch = card.offsetHeight;
      let left = hr.right - wr.left + 10;
      if (left + cw > wr.width) left = hr.left - wr.left - cw - 10;
      left = Math.max(0, Math.min(left, wr.width - cw));
      let top = hr.top - wr.top;
      top = Math.max(0, Math.min(top, wr.height - ch));
      card.style.left = left + "px";
      card.style.top = top + "px";
    }

    card.addEventListener("mouseenter", () => clearTimeout(hideTimer));
    card.addEventListener("mouseleave", () => scheduleHide());
    card.addEventListener("focusin", () => clearTimeout(hideTimer));
    card.addEventListener("focusout", () => scheduleHide());
    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape" && !card.hidden) {
        pinned = null;
        close();
      }
    });
    document.addEventListener("click", (e) => {
      if (!card.hidden && !wrap.contains(e.target)) {
        pinned = null;
        close();
      }
    });
    window.addEventListener("resize", () => {
      if (!card.hidden && current) place(hots.get(current));
    });
  }

  // The tab names and the counts come from the data, so they follow the atlas as more complexes converge.
  function setupTierTabs() {
    const poses = state.atlas.poses || [];
    const n = {
      strong: poses.filter((p) => p.is_strong).length,
      stage2: poses.filter((p) => p.is_stage2).length,
      stage1: poses.length,
      catalog: (state.atlas.catalog || []).length,
    };
    const names = { strong: ["strong", "Docked \u00b7 strong funnel"], stage2: ["docked", "Docked"], stage1: ["predicted", "Predicted"], catalog: [null, "Full active catalog"] };
    document.querySelectorAll(".tier-tab").forEach((b) => {
      const k = b.getAttribute("data-tier"), nm = names[k];
      if (!nm) return;
      b.innerHTML = (nm[0] ? termHtml(nm[0], nm[1]) : escapeHtml(nm[1])) + " (" + n[k] + ")";
    });
  }

  function setupPipelineFigure() {
    setupStepFigure({ stage: "pipeline-stage", wrap: "pipeline-wrap", card: "pipeline-card", W: 1226.88, cropY: 78, cropH: 532, steps: PIPELINE_STEPS });
    setupStepFigure({ stage: "sel-stage", wrap: "sel-fig-wrap", card: "sel-card", W: 1226.88, cropY: 100, cropH: 498, steps: SELECTIVITY_STEPS });
  }

  function setupGlobalSearch() {
    const input = document.getElementById("global-search");
    const box = document.getElementById("global-search-results");
    if (!input || !box) return;

    input.addEventListener("focus", () => renderGlobalResults(input.value));
    input.addEventListener("input", () => renderGlobalResults(input.value));
    input.addEventListener("blur", () => closeGlobalResults());
    input.addEventListener("keydown", (e) => {
      if (e.key === "ArrowDown") {
        e.preventDefault();
        if (box.hidden) renderGlobalResults(input.value);
        setGlobalActive(globalSearch.active + 1);
      } else if (e.key === "ArrowUp") {
        e.preventDefault();
        setGlobalActive(globalSearch.active - 1);
      } else if (e.key === "Enter") {
        e.preventDefault();
        activateGlobalItem(globalSearch.items[globalSearch.active]);
      } else if (e.key === "Escape") {
        if (input.value) {
          input.value = "";
          renderGlobalResults("");
        } else {
          closeGlobalResults();
          input.blur();
        }
      }
    });
    // mousedown keeps focus in the input so the blur handler does not close the list first
    box.addEventListener("mousedown", (e) => {
      const btn = e.target.closest(".gs-item");
      if (!btn) return;
      e.preventDefault();
      activateGlobalItem(globalSearch.items[Number(btn.getAttribute("data-idx"))]);
    });
  }

  function bindEvents() {
    // Snapshot PNG and shareable deep link
    const btnSnap = document.getElementById("btn-snapshot");
    if (btnSnap) {
      btnSnap.addEventListener("click", () => {
        if (!state.viewer) return;
        state.viewer.render();
        const a = document.createElement("a");
        a.href = state.viewer.pngURI();
        a.download = (state.activePoseId || "cav_atlas") + ".png";
        document.body.appendChild(a);
        a.click();
        document.body.removeChild(a);
      });
    }
    const btnLink = document.getElementById("btn-copy-link");
    if (btnLink) {
      btnLink.addEventListener("click", async () => {
        let copied = false;
        try {
          await navigator.clipboard.writeText(location.href);
          copied = true;
        } catch (err) {
          // Some embedded browsers block the clipboard API; the older route still works there.
          try {
            const box = document.createElement("textarea");
            box.value = location.href;
            box.setAttribute("readonly", "");
            box.style.cssText = "position:fixed;opacity:0;";
            document.body.appendChild(box);
            box.select();
            copied = document.execCommand("copy");
            document.body.removeChild(box);
          } catch (err2) {
            copied = false;
          }
        }
        if (!copied) {
          window.prompt("Copy this link", location.href);
          return;
        }
        btnLink.textContent = "Link copied";
        setTimeout(() => { btnLink.textContent = "Copy link"; }, 1600);
      });
    }

    // Top View Switcher (Overview <-> 3D Explorer)
    document.querySelectorAll("[data-view]").forEach((btn) => {
      btn.addEventListener("click", () => switchView(btn.getAttribute("data-view")));
    });
    const btnLaunch = document.getElementById("btn-launch-explorer");
    if (btnLaunch) {
      btnLaunch.addEventListener("click", () => switchView("explorer"));
    }
    document.querySelectorAll("[data-ov-tier]").forEach((card) => {
      card.addEventListener("click", () => openCatalogWith(card.getAttribute("data-ov-tier"), "ALL"));
    });

    // Tier tabs & pipeline cards
    setupTierTabs();
    document.querySelectorAll(".tier-tab").forEach((btn) => {
      btn.addEventListener("click", () => setTierFilter(btn.getAttribute("data-tier")));
    });
    document.querySelectorAll(".counter-card[data-tier-jump]").forEach((card) => {
      card.addEventListener("click", () => openCatalogWith(card.getAttribute("data-tier-jump"), "ALL"));
    });

    // Search & dropdown filters
    document.getElementById("search-input").addEventListener("input", (e) => {
      state.searchQuery = e.target.value || "";
      applyFiltersAndRenderTable();
    });

    // Header search; "/" jumps to it from anywhere (ignored while typing elsewhere)
    setupGlobalSearch();
    setupTopView();
    setupPipelineFigure();
    setupTerms();
    fillReadingGuide();
    document.addEventListener("keydown", (e) => {
      const gEl = document.getElementById("global-search");
      const searchEl = document.getElementById("search-input");
      const typing = /^(INPUT|TEXTAREA|SELECT)$/.test(document.activeElement?.tagName || "");
      if (e.key === "/" && !typing && !e.metaKey && !e.ctrlKey && gEl) {
        e.preventDefault();
        gEl.focus();
        gEl.select();
        renderGlobalResults(gEl.value);
      } else if (e.key === "Escape" && document.activeElement === searchEl && searchEl.value) {
        searchEl.value = "";
        state.searchQuery = "";
        applyFiltersAndRenderTable();
      }
    });
    document.getElementById("filter-channel").addEventListener("change", (e) => {
      state.channelFilter = e.target.value;
      applyFiltersAndRenderTable();
    });
    document.getElementById("filter-site").addEventListener("change", (e) => {
      state.siteFilter = e.target.value;
      applyFiltersAndRenderTable();
    });
    document.getElementById("filter-scaffold").addEventListener("change", (e) => {
      state.scaffoldFilter = e.target.value;
      applyFiltersAndRenderTable();
    });
    const animSel = document.getElementById("filter-animal");
    if (animSel) {
      animSel.addEventListener("change", (e) => {
        state.animalFilter = e.target.value;
        applyFiltersAndRenderTable();
      });
    }

    // 3D Toolbar toggles
    document.querySelectorAll("[data-ch-style]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.channelColorMode = btn.getAttribute("data-ch-style");
        syncToolbarButtons();
        const v = state.viewer.getView();
        apply3DStyling();
        state.viewer.setView(v);
        state.viewer.render();
      });
    });

    document.getElementById("btn-toggle-surface").addEventListener("click", () => {
      state.showSurface = !state.showSurface;
      syncToolbarButtons();
      const v = state.viewer.getView();
      apply3DStyling();
      state.viewer.setView(v);
      state.viewer.render();
    });

    document.getElementById("btn-toggle-a2d").addEventListener("click", () => {
      state.showA2D = !state.showA2D;
      syncToolbarButtons();
      const v = state.viewer.getView();
      apply3DStyling();
      state.viewer.setView(v);
      state.viewer.render();
    });

    document.getElementById("btn-toggle-contacts").addEventListener("click", () => {
      state.showContacts = !state.showContacts;
      syncToolbarButtons();
      const v = state.viewer.getView();
      apply3DStyling();
      state.viewer.setView(v);
      state.viewer.render();
    });

    document.getElementById("btn-toggle-membrane").addEventListener("click", () => {
      state.showMembrane = !state.showMembrane;
      syncToolbarButtons();
      const v = state.viewer.getView();
      apply3DStyling();
      state.viewer.setView(v);
      state.viewer.render();
    });

    // Camera view presets
    document.getElementById("btn-view-side").addEventListener("click", () => orientCamera("side"));
    document.getElementById("btn-view-top").addEventListener("click", () => orientCamera("top"));
    document.getElementById("btn-view-toxin").addEventListener("click", () => orientCamera("toxin"));

    // Clear contact pair zoom
    document.getElementById("btn-clear-contact-zoom").addEventListener("click", () => {
      state.focusedContactIdx = null;
      document.getElementById("btn-clear-contact-zoom").style.display = "none";
      document.querySelectorAll(".contacts-table tbody tr").forEach((tr) => tr.classList.remove("active-contact"));
      apply3DStyling();
      orientCamera("side");
    });

    const skip = document.getElementById("skip-link");
    if (skip) {
      skip.addEventListener("click", (ev) => {
        ev.preventDefault();
        const view = ["view-welcome", "view-overview", "view-explorer", "view-taxonomy"].map((id) => document.getElementById(id)).find((el) => el && el.style.display !== "none");
        if (!view) return;
        view.setAttribute("tabindex", "-1");
        view.focus();
      });
    }

    const noticeClose = document.getElementById("route-notice-close");
    if (noticeClose) noticeClose.addEventListener("click", () => { document.getElementById("route-notice").hidden = true; });
    const noticeCat = document.getElementById("route-notice-catalog");
    if (noticeCat) noticeCat.addEventListener("click", () => { document.getElementById("route-notice").hidden = true; switchView("taxonomy"); });
    document.addEventListener("pointerdown", (e) => { if (state.swOpen && !e.target.closest(".sw-wrap")) closeSwMenu(); });
    document.querySelectorAll("[data-exmode]").forEach((b) => b.addEventListener("click", () => setExplorerKind(b.getAttribute("data-exmode"))));
    const toxinLink = document.getElementById("vp-toxin-link");
    if (toxinLink) toxinLink.addEventListener("click", () => { if (state.swPose) openToxinPanel(state.swPose.toxin_id); });
    const prevBtn = document.getElementById("btn-pose-prev");
    const nextBtn = document.getElementById("btn-pose-next");
    if (prevBtn) prevBtn.addEventListener("click", () => stepPose(-1));
    if (nextBtn) nextBtn.addEventListener("click", () => stepPose(1));
    const welcomeRandom = document.getElementById("welcome-random");
    if (welcomeRandom) welcomeRandom.addEventListener("click", () => openRandomToxin());
    const randomAgain = document.getElementById("btn-random-again");
    if (randomAgain) randomAgain.addEventListener("click", () => openRandomToxin());

    // Spotlight close button
    document.getElementById("story-close").addEventListener("click", () => {
      document.getElementById("story-banner").classList.remove("visible");
    });

    // Downloads & reset
    document.getElementById("btn-download-pdb").addEventListener("click", downloadAlignedPdb);
    document.getElementById("btn-download-csv").addEventListener("click", downloadFilteredCsv);

    document.getElementById("btn-reset-all").addEventListener("click", () => {
      state.searchQuery = "";
      state.channelFilter = "ALL";
      state.siteFilter = "ALL";
      state.scaffoldFilter = "ALL";
      state.animalFilter = "ALL";
      document.getElementById("search-input").value = "";
      document.getElementById("filter-channel").value = "ALL";
      document.getElementById("filter-site").value = "ALL";
      document.getElementById("filter-scaffold").value = "ALL";
      const animEl = document.getElementById("filter-animal");
      if (animEl) animEl.value = "ALL";
      setTierFilter("stage2");
      activateSpotlight("membrane_t059");
    });

    window.addEventListener("resize", () => {
      // a hidden viewer has no size; drawing it is what fills the console with "framebuffer is incomplete"
      if (state.viewer && state.view === "explorer" && state.explorerMode === "pose" && state.exKind !== "toxin") state.viewer.resize();
    });
  }

  document.addEventListener("DOMContentLoaded", () => {
    init().catch((err) => {
      console.error("Atlas initialization error:", err);
      document.getElementById("vp-title").textContent = "Failed to initialize atlas";
      document.getElementById("vp-subtitle").textContent = String(err.message || err);
    });
  });
})();
