// Atlas globe: the opening screen of the 3D Explorer.
//
// A CaV1.2 channel sits in the middle (a 3Dmol viewer) and every pose of the atlas is a dot on a sphere around it, in
// the direction where its toxin really sits. Dots, labels and the sphere's grid are drawn on a canvas laid over the
// viewer, using the viewer's own camera, so they turn with the channel. Layout comes from data/globe.json, written by
// scripts/export_globe.py.
//
// app.js hands over what it knows through AtlasGlobe.init(ctx); see the list at init().
(function () {
  "use strict";

  const SPHERE_R = 95; // Angstrom, radius of the sphere of dots
  const ELEVATION = 24; // degrees the camera looks down on the membrane
  const INTRO_MS = 1700; // dots travel from where the toxins sit to the sphere
  const SPIN_DEG_PER_S = 6;
  const FRAME_MS = 1000 / 30; // the viewer is redrawn at most this often while turning
  const CHANNEL_BEIGE = "#EADFCB";
  const TOUR_MS = 2600; // while the globe turns by itself, one toxin at a time is featured for this long
  const TOXIN_CAP = 90; // with a channel in focus, its toxins are drawn in place when there are at most this many
  const TOXIN_THICKNESS = 0.7; // ribbon weight of a toxin: at the globe's scale the default would be a hairline
  const NS = "http://www.w3.org/2000/svg";

  let ctx = null;
  const G = {
    built: false,
    building: null,
    visible: false,
    viewer: null,
    pts: [],
    shown: new Set(), // channels in focus; empty means all of them
    chains: null, // promise of data/toxin_chains.json
    chainText: new Map(), // pose id -> PDB text of its toxin chain
    toxModels: new Map(), // pose id -> 3Dmol model of the toxin drawn in place
    toxRibbons: null, // companion model holding the smoothed ribbons of those toxins
    toxKey: "",
    toxTimer: 0,
    pinned: null, // the dot picked with a click in the Explorer; it stays until it is cleared
    focusToxins: false, // a channel is in focus and all of its toxins are drawn
    lean: false, // shown on the Welcome page: no side panel, no caption, a small pause button on the stage
    applyFilter: null,
    tour: null, // the toxin featured while the globe turns by itself
    tourAt: 0,
    tourSeed: 7,
    tourRecent: [],
    tourLastChannel: "",
    cardFor: null,
    hovered: null,
    spin: true,
    pointerInside: false,
    pointerDown: null,
    dragging: false,
    introStart: 0,
    raf: 0,
    lastFrame: 0,
    dirty: true,
    reduced: false,
    cfg: null,
    size: { w: 0, h: 0, dpr: 1 },
  };

  const $ = (id) => document.getElementById(id);
  const chName = (c) => String(c).replace(/^Cav/, "CaV");

  // ---- small math ---------------------------------------------------------
  const lerp = (a, b, t) => a + (b - a) * t;
  const easeOut = (t) => 1 - Math.pow(1 - t, 3);

  // Quaternion products in (x, y, z, w) order.
  function qMul(a, b) {
    return [
      a[3] * b[0] + a[0] * b[3] + a[1] * b[2] - a[2] * b[1],
      a[3] * b[1] - a[0] * b[2] + a[1] * b[3] + a[2] * b[0],
      a[3] * b[2] + a[0] * b[1] - a[1] * b[0] + a[2] * b[3],
      a[3] * b[3] - a[0] * b[0] - a[1] * b[1] - a[2] * b[2],
    ];
  }
  const qAxis = (axis, rad) => {
    const s = Math.sin(rad / 2);
    return [axis[0] * s, axis[1] * s, axis[2] * s, Math.cos(rad / 2)];
  };

  // Model coordinates -> pixels inside the stage, plus a depth that grows with distance from the camera.
  function project(v, x, y, z, out) {
    const e = v.modelGroup.matrixWorld.elements;
    const wx = e[0] * x + e[4] * y + e[8] * z + e[12];
    const wy = e[1] * x + e[5] * y + e[9] * z + e[13];
    const wz = e[2] * x + e[6] * y + e[10] * z + e[14];
    const p = new $3Dmol.Vector3(wx, wy, wz);
    v.projector.projectVector(p, v.camera);
    out.x = (v.WIDTH * (p.x + 1)) / 2;
    out.y = (v.HEIGHT * (1 - p.y)) / 2;
    out.z = p.z;
    return out;
  }

  // ---- building -----------------------------------------------------------
  async function build() {
    const stage = $("globe-stage");
    const host = $("globe-viewer");
    const resp = await fetch("data/globe.json");
    if (!resp.ok) throw new Error("globe.json " + resp.status);
    const layout = (await resp.json()).pts;

    // one entry per pose, joined with what the atlas knows about it
    G.pts = [];
    for (const [id, a] of Object.entries(layout)) {
      const pose = ctx.poses.get(id);
      if (!pose) continue;
      const cat = ctx.catalog.get(pose.toxin_id) || {};
      const exp = Boolean(pose.is_exp);
      G.pts.push({
        id,
        t: pose.toxin_id,
        name: pose.toxin_name || cat.toxin_name || pose.toxin_id,
        ch: pose.channel,
        rk: pose.cluster_rank || 1,
        site: exp ? "Experimental structure" : pose.site_label || "",
        s2: Boolean(pose.is_stage2),
        exp,
        pdb: pose.pdb_id,
        res: pose.resolution_A,
        color: (exp ? cat.hex_code : pose.hex_code) || "#71717a",
        d: [a[0], a[1], a[2]],
        p: [a[3], a[4], a[5]],
        sx: 0, sy: 0, sz: 0, t01: 1, // screen position and how far in front it is, refreshed every frame
      });
    }
    const mean = G.pts.reduce((m, q) => [m[0] + q.p[0], m[1] + q.p[1]], [0, 0]).map((v) => v / Math.max(1, G.pts.length));
    G.faceAngle = -Math.PI / 2 - Math.atan2(mean[1], mean[0]); // turns the toxins' side toward the viewer

    // the channel: chain B (alpha1) of the CaV1.2 experimental structure, in the same membrane frame as the toxins
    SoftLook.installLighting();
    G.viewer = $3Dmol.createViewer(host, { backgroundColor: "#ffffff", antialias: true, cartoonQuality: SoftLook.LOOK.quality });
    SoftLook.prepareViewer(G.viewer);
    const exp = (ctx.atlas.experimental_benchmarks || []).find((e) => e.channel === "Cav1.2");
    const file = exp ? exp.pdb_file : (G.pts.find((q) => q.ch === "Cav1.2" && !q.exp) || {}).id && ctx.poses.get(G.pts.find((q) => q.ch === "Cav1.2" && !q.exp).id).pdb_file;
    const text = await ctx.fetchPdbText(file);
    const lines = text.split("\n").filter((l) => (l.startsWith("ATOM") || l.startsWith("HETATM")) && l[21] === "B");
    const m = G.viewer.addModel(lines.join("\n") + "\nEND\n", "pdb");
    m.setStyle({}, { cartoon: Object.assign({}, ctx.ribbon, { color: CHANNEL_BEIGE, opacity: 1.0 }) });
    SoftLook.rebuildRibbons(G.viewer, [m]);
    G.chRibbons = G.viewer.__softRibbons; // the toxins get a companion of their own, so this one is never rebuilt
    G.viewer.setViewChangeCallback(() => { G.dirty = true; });

    // overlay canvas
    G.canvas = $("globe-overlay");
    G.c2d = G.canvas.getContext("2d");
    G.font = getComputedStyle(stage).fontFamily;

    bindStage(stage);
    new ResizeObserver(() => { if (G.visible) onResize(); }).observe(stage);
    G.built = true;
  }

  // ---- toxins in place ----------------------------------------------------
  // The true place of a toxin is where its structure sits against the channel. Hovering a dot draws that structure,
  // and with a channel in focus every toxin of that channel is drawn at once, each in its own color.
  function loadChains() {
    if (!G.chains) G.chains = fetch("data/toxin_chains.json").then((r) => { if (!r.ok) throw new Error("toxin_chains.json " + r.status); return r.json(); });
    return G.chains;
  }

  function chainPdb(id, chains) {
    let text = G.chainText.get(id);
    if (text) return text;
    const c = chains[id];
    const f = (v) => v.toFixed(3).padStart(8);
    const names = ["N", "CA", "C", "O"];
    const elems = ["N", "C", "C", "O"];
    const lines = [];
    let n = 0;
    c.r.forEach((resn, k) => {
      names.forEach((a, j) => {
        const o = (k * 4 + j) * 3;
        lines.push("ATOM  " + String(++n).padStart(5) + " " + (a.length < 4 ? " " + a.padEnd(3) : a) + " " + resn.padStart(3) + " A" +
          String(c.i[k]).padStart(4) + "    " + f(c.c[o]) + f(c.c[o + 1]) + f(c.c[o + 2]) + "  1.00  0.00          " + elems[j].padStart(2));
      });
    });
    text = lines.join("\n") + "\nEND\n";
    G.chainText.set(id, text);
    return text;
  }

  function wantedToxins() {
    const want = new Set();
    const inView = G.pts.filter(inFocus);
    G.focusToxins = G.shown.size > 0 && inView.length <= TOXIN_CAP;
    if (G.focusToxins) inView.forEach((q) => want.add(q.id));
    const featured = G.hovered || G.pinned || G.tour;
    if (featured) want.add(featured.id);
    return want;
  }

  async function refreshToxins() {
    if (!G.built) return;
    const want = wantedToxins();
    const key = [...want].sort().join("|");
    if (key === G.toxKey) return;
    G.toxKey = key;
    let chains;
    try {
      chains = await loadChains();
    } catch (err) {
      console.error("Toxins could not be drawn:", err);
      return;
    }
    if (key !== G.toxKey) return; // a newer request replaced this one while the file loaded
    const v = G.viewer;
    for (const [id, m] of G.toxModels) if (!want.has(id)) { v.removeModel(m); G.toxModels.delete(id); }
    for (const id of want) if (!G.toxModels.has(id) && chains[id]) G.toxModels.set(id, v.addModel(chainPdb(id, chains), "pdb"));
    const color = new Map(G.pts.map((q) => [q.id, q.color]));
    // rebuilding ribbons moves the cartoon style onto the ribbons, so every toxin is styled again each time
    for (const [id, m] of G.toxModels) m.setStyle({}, { cartoon: Object.assign({}, ctx.ribbon, { color: color.get(id), opacity: 1.0, thickness: TOXIN_THICKNESS }) });
    // SoftLook keeps one ribbon companion per viewer. Swap in the toxins' own so the channel's stays as it is.
    const channelRibbons = v.__softRibbons;
    v.__softRibbons = G.toxRibbons;
    if (G.toxModels.size) {
      SoftLook.rebuildRibbons(v, [...G.toxModels.values()]);
      G.toxRibbons = v.__softRibbons;
    } else if (G.toxRibbons) {
      if (v.models.includes(G.toxRibbons)) v.removeModel(G.toxRibbons);
      G.toxRibbons = null;
    }
    v.__softRibbons = channelRibbons;
    v.render();
    G.dirty = true;
  }

  // Hovering sweeps over many dots on the way to one; wait a moment before loading anything.
  function scheduleToxins(delay) {
    clearTimeout(G.toxTimer);
    G.toxTimer = setTimeout(refreshToxins, delay);
  }

  // ---- camera -------------------------------------------------------------
  function baseQuat() {
    const tilt = qAxis([1, 0, 0], (-(90 - ELEVATION) * Math.PI) / 180);
    return qMul(tilt, qAxis([0, 0, 1], G.faceAngle));
  }

  // Look at the sphere's center with the extracellular side up, then zoom until the whole sphere fits.
  function resetCamera() {
    const v = G.viewer;
    v.zoomTo({}, 0);
    const cur = v.getView();
    v.setView([0, 0, 0, cur[3], ...baseQuat()]);
    fitSphere();
    v.render();
    G.dirty = true;
  }

  function fitSphere() {
    const v = G.viewer;
    const want = 0.46 * Math.min(v.WIDTH, v.HEIGHT);
    const o = { x: 0, y: 0, z: 0 };
    for (let pass = 0; pass < 3; pass++) {
      const c = project(v, 0, 0, 0, {});
      let far = 1;
      for (let i = 0; i < 48; i++) {
        const a = (i / 48) * Math.PI * 2;
        for (const [px, py, pz] of [[Math.cos(a), Math.sin(a), 0], [Math.cos(a), 0, Math.sin(a)], [0, Math.cos(a), Math.sin(a)]]) {
          project(v, px * SPHERE_R, py * SPHERE_R, pz * SPHERE_R, o);
          far = Math.max(far, Math.hypot(o.x - c.x, o.y - c.y));
        }
      }
      v.zoom(want / far);
    }
  }

  function onResize() {
    const stage = $("globe-stage");
    const r = stage.getBoundingClientRect();
    if (!r.width || !r.height) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    G.size = { w: r.width, h: r.height, dpr };
    G.canvas.width = Math.round(r.width * dpr);
    G.canvas.height = Math.round(r.height * dpr);
    G.canvas.style.width = r.width + "px";
    G.canvas.style.height = r.height + "px";
    G.viewer.resize();
    fitSphere();
    G.viewer.render();
    G.dirty = true;
  }

  // ---- drawing ------------------------------------------------------------
  function frame(now) {
    G.raf = requestAnimationFrame(frame);
    if (!G.visible) return;
    const animating = now - G.introStart < INTRO_MS + 50;
    const turning = G.spin && !G.pointerInside && !G.dragging && !G.reduced;
    updateTour(now, turning);
    if (!turning && !animating && !G.dirty) return;
    if (now - G.lastFrame < FRAME_MS) return;
    const dt = Math.min(0.1, (now - (G.lastFrame || now)) / 1000);
    G.lastFrame = now;
    if (turning) {
      spinBy((SPIN_DEG_PER_S * dt * Math.PI) / 180);
    } else {
      G.dirty = false;
    }
    drawOverlay(now);
  }

  // The tour: while nobody is touching the globe and no channel is in focus, it features one toxin after another,
  // each with its card, its line and its structure in place. It reuses what hovering draws, so it costs nothing more.
  function nextTourPoint() {
    const front = G.pts.filter((q) => inFocus(q) && q.t01 > 0.55);
    const fresh = front.filter((q) => !G.tourRecent.includes(q.id) && q.ch !== G.tourLastChannel);
    const pool = fresh.length ? fresh : front;
    if (!pool.length) return null;
    G.tourSeed = (G.tourSeed * 1103515245 + 12345) & 0x7fffffff; // fixed seed: the same tour every time
    const q = pool[G.tourSeed % pool.length];
    G.tourRecent.push(q.id);
    if (G.tourRecent.length > 14) G.tourRecent.shift();
    G.tourLastChannel = q.ch;
    return q;
  }

  function updateTour(now, turning) {
    const idle = turning && !G.pinned && G.shown.size === 0 && now - G.introStart > INTRO_MS + 700;
    if (!idle) {
      if (G.tour) {
        G.tour = null;
        syncCard();
        scheduleToxins(0);
        G.dirty = true;
      }
      G.tourAt = now + 1500; // starts again a moment after the globe is left alone
      return;
    }
    if (now < G.tourAt) return;
    G.tour = nextTourPoint();
    G.tourAt = now + TOUR_MS;
    syncCard();
    scheduleToxins(0);
  }

  // Turn the model about its own z axis (the pore axis), from wherever the user left it.
  function spinBy(rad) {
    const v = G.viewer;
    const cur = v.getView();
    v.setView([cur[0], cur[1], cur[2], cur[3], ...qMul(cur.slice(4), qAxis([0, 0, 1], rad))]);
    v.render();
  }

  function inFocus(q) {
    return G.shown.size === 0 || G.shown.has(q.ch);
  }

  function drawOverlay(now) {
    const { w, h, dpr } = G.size;
    if (!w) return;
    const g = G.c2d;
    const v = G.viewer;
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    g.clearRect(0, 0, w, h);

    const e = G.reduced ? 1 : easeOut(Math.min(1, (now - G.introStart) / INTRO_MS));
    const o = {};
    const c = project(v, 0, 0, 0, {});

    // sphere grid
    const front = new Path2D();
    const back = new Path2D();
    const ringPoint = (x, y, z) => project(v, x * SPHERE_R, y * SPHERE_R, z * SPHERE_R, {});
    const zc = c.z;
    const addLine = (pts) => {
      for (let i = 1; i < pts.length; i++) {
        const a = pts[i - 1], b = pts[i];
        const path = (a.z + b.z) / 2 <= zc ? front : back; // nearer than the center = front
        path.moveTo(a.x, a.y);
        path.lineTo(b.x, b.y);
      }
    };
    for (const lat of [30, 60, 90, 120, 150]) {
      const th = (lat * Math.PI) / 180, pts = [];
      for (let i = 0; i <= 72; i++) {
        const a = (i / 72) * Math.PI * 2;
        pts.push(ringPoint(Math.sin(th) * Math.cos(a), Math.sin(th) * Math.sin(a), Math.cos(th)));
      }
      addLine(pts);
    }
    for (let k = 0; k < 12; k++) {
      const a = (k / 12) * Math.PI * 2, pts = [];
      for (let i = 0; i <= 48; i++) {
        const th = (i / 48) * Math.PI;
        pts.push(ringPoint(Math.sin(th) * Math.cos(a), Math.sin(th) * Math.sin(a), Math.cos(th)));
      }
      addLine(pts);
    }
    g.lineWidth = 1;
    g.strokeStyle = "rgba(24,24,27,0.05)";
    g.stroke(back);
    g.strokeStyle = "rgba(24,24,27,0.13)";
    g.stroke(front);

    // dots
    let zmin = Infinity, zmax = -Infinity;
    for (const q of G.pts) {
      project(v, lerp(q.p[0], q.d[0] * SPHERE_R, e), lerp(q.p[1], q.d[1] * SPHERE_R, e), lerp(q.p[2], q.d[2] * SPHERE_R, e), o);
      q.sx = o.x; q.sy = o.y; q.sz = o.z;
      zmin = Math.min(zmin, o.z); zmax = Math.max(zmax, o.z);
    }
    for (const q of G.pts) q.t01 = zmax > zmin ? 1 - (q.sz - zmin) / (zmax - zmin) : 1; // 1 = nearest to the viewer
    const order = G.pts.slice().sort((a, b) => b.sz - a.sz); // far to near

    const base = Math.max(3.4, Math.min(5.4, Math.min(w, h) / 150));
    const hv = G.hovered || G.pinned || G.tour;

    if (G.focusToxins) {
      // every dot of the focused channel is tied to its toxin by a thin line in the toxin's color
      g.lineWidth = 1;
      for (const q of G.pts) {
        if (!inFocus(q) || q === hv) continue;
        const t = project(v, q.p[0], q.p[1], q.p[2], {});
        g.globalAlpha = 0.16 + 0.3 * q.t01;
        g.strokeStyle = q.color;
        g.beginPath(); g.moveTo(q.sx, q.sy); g.lineTo(t.x, t.y); g.stroke();
      }
      g.globalAlpha = 1;
    }

    if (hv) {
      // dashed line from the dot to where its toxin really sits
      const t = project(v, hv.p[0], hv.p[1], hv.p[2], {});
      g.save();
      g.setLineDash([4, 4]);
      g.strokeStyle = "rgba(24,24,27,0.55)";
      g.lineWidth = 1.2;
      g.beginPath(); g.moveTo(hv.sx, hv.sy); g.lineTo(t.x, t.y); g.stroke();
      g.restore();
      g.beginPath(); g.arc(t.x, t.y, 3.2, 0, 7); g.fillStyle = "#fff"; g.fill();
      g.lineWidth = 1.5; g.strokeStyle = hv.color; g.stroke();
    }

    for (const q of order) {
      const dim = !inFocus(q);
      const r = base * (0.78 + 0.42 * q.t01);
      g.globalAlpha = dim ? 0.1 : 0.32 + 0.68 * Math.min(1, q.t01 * 1.5);
      drawMark(g, q, r);
    }
    g.globalAlpha = 1;

    // labels, nearest first; one is skipped when it would sit on top of a label already placed
    const small = w < 520; // phones: smaller type and only the nearest labels, so they do not bury the dots
    g.font = "600 " + (small ? 9 : 10.5) + "px " + G.font;
    g.textBaseline = "middle";
    g.lineJoin = "round";
    const placed = [];
    const labelAlpha = Math.max(0, Math.min(1, (e - 0.7) / 0.3));
    // Labels only appear with a channel in focus; at rest the globe is dots, and the hovered or toured one is named below.
    if (labelAlpha > 0 && G.focusToxins) {
      for (let i = order.length - 1; i >= 0; i--) {
        const q = order[i];
        if (!inFocus(q) || q.t01 < (small ? 0.62 : 0.45) || q === hv) continue;
        const r = base * (0.78 + 0.42 * q.t01);
        const tw = g.measureText(q.t).width;
        const rect = [q.sx + r + 3, q.sy - 7, tw + 4, 14];
        if (placed.some((p) => rect[0] < p[0] + p[2] && rect[0] + rect[2] > p[0] && rect[1] < p[1] + p[3] && rect[1] + rect[3] > p[1])) continue;
        placed.push(rect);
        g.globalAlpha = labelAlpha * (0.45 + 0.55 * q.t01);
        g.lineWidth = 3;
        g.strokeStyle = "#fff";
        g.strokeText(q.t, rect[0] + 2, q.sy);
        g.fillStyle = "#18181b";
        g.fillText(q.t, rect[0] + 2, q.sy);
      }
      g.globalAlpha = 1;
    }

    placeTip();
    if (hv) {
      const r = base * (0.78 + 0.42 * hv.t01) + 3;
      g.beginPath(); g.arc(hv.sx, hv.sy, r, 0, 7);
      g.lineWidth = 2; g.strokeStyle = "#18181b"; g.stroke();
      drawMark(g, hv, r - 3);
      g.font = "700 11.5px " + G.font;
      g.lineWidth = 3.5; g.strokeStyle = "#fff"; g.strokeText(hv.t, hv.sx + r + 4, hv.sy);
      g.fillStyle = "#18181b"; g.fillText(hv.t, hv.sx + r + 4, hv.sy);
    }
  }

  function drawMark(g, q, r) {
    g.beginPath();
    if (q.exp) {
      g.rect(q.sx - r, q.sy - r, 2 * r, 2 * r);
    } else if (q.rk !== 1) {
      g.moveTo(q.sx, q.sy - r * 1.25);
      g.lineTo(q.sx + r * 1.1, q.sy + r * 0.8);
      g.lineTo(q.sx - r * 1.1, q.sy + r * 0.8);
      g.closePath();
    } else {
      g.arc(q.sx, q.sy, r, 0, 7);
    }
    g.fillStyle = q.color;
    g.fill();
    g.lineWidth = q.exp ? 1.4 : 1.1;
    g.strokeStyle = q.exp ? "#18181b" : "#fff";
    g.stroke();
  }

  // ---- pointer ------------------------------------------------------------
  function hit(x, y) {
    let best = null;
    const base = Math.max(3.4, Math.min(5.4, Math.min(G.size.w, G.size.h) / 150));
    for (const q of G.pts) {
      if (!inFocus(q)) continue;
      const r = base * (0.78 + 0.42 * q.t01) + 4;
      if (Math.hypot(q.sx - x, q.sy - y) <= r && (!best || q.sz < best.sz)) best = q; // nearer wins
    }
    return best;
  }

  function local(ev) {
    const r = $("globe-stage").getBoundingClientRect();
    return { x: ev.clientX - r.left, y: ev.clientY - r.top };
  }

  function activePoint() {
    return G.hovered || G.pinned || G.tour;
  }

  // The card follows the hovered dot, or the featured one when nobody is hovering.
  function syncCard() {
    const q = activePoint();
    if (q === G.cardFor) return;
    G.cardFor = q;
    const tip = $("globe-tip");
    tip.classList.toggle("is-tour", !G.hovered); // the featured toxin's card does not ask for a click
    if (!q || (q === G.pinned && !G.hovered)) { // a selected toxin is described in the side panel, not over the globe
      tip.hidden = true;
      return;
    }
    // Three rows of one size for every toxin: who (id and state), its name on one line, and where it sits.
    const state = q.exp ? "Experimental" : q.rk > 1 ? "pose 2" : q.s2 ? "Docked" : "Predicted";
    const where = q.exp ? "PDB " + q.pdb + " \u00b7 " + q.res + " \u00c5" : q.site || "";
    tip.innerHTML =
      '<div class="gt-top"><span class="gt-id"><span class="gt-dot" style="background:' + q.color + '"></span><b>' + ctx.escapeHtml(q.t) + '</b></span><span class="gt-state">' + state + "</span></div>" +
      '<div class="gt-title">' + ctx.escapeHtml(ctx.shortName ? ctx.shortName(q.name) : q.name) + "</div>" +
      '<div class="gt-foot"><span class="gt-meta">' + ctx.cavHtml(chName(q.ch)) + (where ? " \u00b7 " + ctx.escapeHtml(where) : "") + '</span><span class="gt-go">Select \u203a</span></div>';
    tip.hidden = false;
  }

  // The card sits in a top corner of the globe, the one farthest from the dot, so it never covers the toxin being shown.
  function placeTip() {
    const q = activePoint();
    const tip = $("globe-tip");
    if (!q || tip.hidden) return;
    const w = $("globe-stage").clientWidth;
    const tw = tip.offsetWidth;
    const x = q.sx < w / 2 ? w - tw - 10 : 10;
    tip.style.transform = "translate(" + Math.round(Math.max(8, x)) + "px,10px)";
  }

  function setHover(q) {
    if (q !== G.hovered) {
      G.hovered = q;
      G.dirty = true;
      $("globe-stage").classList.toggle("is-over", Boolean(q));
      scheduleToxins(q ? 90 : 220);
      syncCard();
    }
    placeTip();
  }

  function bindStage(stage) {
    const opts = { capture: true };
    stage.addEventListener("pointerenter", (ev) => { if (ev.pointerType === "mouse") G.pointerInside = true; }, opts);
    stage.addEventListener("pointerleave", () => { G.pointerInside = false; G.dragging = false; setHover(null); });
    stage.addEventListener("pointerdown", (ev) => {
      if (ev.target.closest && ev.target.closest(".globe-pause-mini")) return;
      const p = local(ev);
      G.pointerDown = { x: p.x, y: p.y, moved: false };
      if (ev.pointerType !== "mouse") G.pointerInside = true; // a finger pauses the turning until it lifts
    }, opts);
    stage.addEventListener("pointermove", (ev) => {
      const p = local(ev);
      if (G.pointerDown) {
        if (Math.hypot(p.x - G.pointerDown.x, p.y - G.pointerDown.y) > 5) G.pointerDown.moved = true;
        if (G.pointerDown.moved) { G.dragging = true; setHover(null); return; }
      }
      if (ev.pointerType === "mouse" || !G.pointerDown) setHover(hit(p.x, p.y), p);
    }, opts);
    stage.addEventListener("pointerup", (ev) => {
      const down = G.pointerDown;
      G.pointerDown = null;
      G.dragging = false;
      if (ev.pointerType !== "mouse") G.pointerInside = false;
      if (!down || down.moved) return;
      const p = local(ev);
      const q = hit(p.x, p.y);
      if (!q) return;
      pin(q === G.pinned ? null : q); // a click selects; the side panel opens it in the Explorer
    }, opts);
    stage.addEventListener("pointercancel", () => { G.pointerDown = null; G.dragging = false; G.pointerInside = false; setHover(null); }, opts);
    // On the Welcome page the globe fills the first screen, so the wheel must keep scrolling the page rather than zoom.
    stage.addEventListener("wheel", (ev) => { ev.stopPropagation(); }, { capture: true, passive: true });
    stage.addEventListener("wheel", () => { G.dirty = true; }, { passive: true });
    stage.addEventListener("keydown", (ev) => {
      if (ev.key === "Escape" && G.pinned) { pin(null); return; }
      if (ev.key === "ArrowLeft" || ev.key === "ArrowRight") {
        ev.preventDefault();
        spinBy(((ev.key === "ArrowLeft" ? -1 : 1) * 9 * Math.PI) / 180);
        drawOverlay(performance.now());
      }
    });
  }

  // ---- selection and the side panel ---------------------------------------
  const stageLabel = (q) => (q.exp ? "Experimental structure \u00b7 PDB " + q.pdb + " \u00b7 " + q.res + " \u00c5" : q.rk === 1 ? (q.s2 ? "Docked" : "Predicted") : "Pose 2 (bimodal)");
  const stageShort = (q) => (q.exp ? "PDB " + q.pdb : q.rk === 1 ? (q.s2 ? "Docked" : "Predicted") : "pose 2");

  function pin(q) {
    G.pinned = q || null;
    G.dirty = true;
    if (G.pinned) { G.tour = null; G.tourAt = performance.now() + 1500; }
    scheduleToxins(0);
    syncCard();
    renderSel();
    markList(); // the rows stay as they are, so the list never jumps or loses the pointer
  }

  // The card in the panel shows the selected toxin only. Hovering shows the toxin on the globe and in its corner card,
  // never here, so the two never take turns in the same space.
  function renderSel() {
    const box = $("globe-sel");
    if (!box) return;
    const q = G.pinned;
    if (!q) {
      box.classList.add("is-idle"); // keeps its space, so nothing around it moves
      box.innerHTML = "";
      return;
    }
    box.classList.remove("is-idle");
    box.innerHTML =
      '<div class="gs-name"><span class="gt-dot" style="background:' + q.color + '"></span><span class="gs-title" title="' + ctx.escapeHtml(q.name) + '">' + ctx.escapeHtml(ctx.shortName ? ctx.shortName(q.name) : q.name) + "</span></div>" +
      '<div class="gs-meta">' + ctx.escapeHtml(q.t) + " \u00b7 " + ctx.cavHtml(chName(q.ch)) + " \u00b7 " + (q.exp ? "experimental structure" : q.rk === 1 ? "dominant pose" : "pose 2 (bimodal)") + "</div>" +
      '<div class="gs-meta">' + ctx.escapeHtml(q.exp ? "PDB " + q.pdb + " \u00b7 " + q.res + " \u00c5 cryo-EM" : (q.site ? q.site + " \u00b7 " : "") + (q.s2 ? "docked with FlexPepDock" : "predicted with Boltz-2")) + "</div>" +
      '<div class="gs-actions"><button type="button" class="gs-open" id="gs-open">Open in the 3D viewer</button><button type="button" class="gs-clear" id="gs-clear">Clear</button></div>';
    $("gs-open").addEventListener("click", () => ctx.openPose(q.id));
    $("gs-clear").addEventListener("click", () => pin(null));
  }

  // Every toxin is listed by default; picking channels narrows the list. Hovering a row lights its dot and a click selects it.
  function renderList() {
    const box = $("globe-list");
    if (!box || !G.pts.length) return;
    box.classList.remove("is-idle");
    const multi = G.shown.size !== 1; // one channel: its name is already known, so the rows leave it out
    // One row per toxin and channel: the docked pose when there is one, else the predicted pose. The other poses stay on the globe.
    const best = new Map();
    G.pts.filter((q) => inFocus(q) && !q.exp).forEach((q) => {
      const k = q.t + "|" + q.ch, cur = best.get(k);
      if (!cur || (q.s2 && !cur.s2) || (q.s2 === cur.s2 && q.rk < cur.rk)) best.set(k, q);
    });
    const items = [...best.values(), ...G.pts.filter((q) => inFocus(q) && q.exp)]
      .sort((a, b) => a.t.localeCompare(b.t) || a.ch.localeCompare(b.ch) || Number(a.exp) - Number(b.exp));
    box.scrollTop = 0;
    box.innerHTML = items
      .map((q) => '<button type="button" class="gl-row" title="' + ctx.escapeHtml(q.t + " " + q.name) + '" data-id="' + ctx.escapeHtml(q.id) + '" aria-pressed="' + (G.pinned && q.t === G.pinned.t && q.ch === G.pinned.ch && q.exp === G.pinned.exp ? "true" : "false") + '"><span class="gt-dot" style="background:' + q.color + '"></span><span class="gl-name"><b>' + ctx.escapeHtml(q.t) + "</b> " + ctx.escapeHtml(q.name) + '</span><span class="gl-meta">' + (multi ? q.ch.replace(/^Cav/, "") : "") + (q.exp ? (multi ? " \u00b7 " : "") + "Experimental \u00b7 " + q.pdb : "") + "</span></button>")
      .join("");
    markList(true);
  }

  // Only the selected row changes when something is picked; the rows themselves are not rebuilt.
  function markList(scroll) {
    const box = $("globe-list");
    if (!box) return;
    const same = (row) => { const q = G.pinned && G.pts.find((x) => x.id === row.getAttribute("data-id")); return Boolean(q) && q.t === G.pinned.t && q.ch === G.pinned.ch && q.exp === G.pinned.exp; };
    box.querySelectorAll(".gl-row").forEach((row) => row.setAttribute("aria-pressed", same(row) ? "true" : "false"));
    if (scroll) { const sel = box.querySelector('[aria-pressed="true"]'); if (sel) sel.scrollIntoView({ block: "nearest" }); }
  }

  function bindList() {
    const box = $("globe-list");
    if (!box) return;
    const point = (ev) => { const b = ev.target.closest && ev.target.closest(".gl-row"); return b ? G.pts.find((q) => q.id === b.getAttribute("data-id")) : null; };
    box.addEventListener("mouseover", (ev) => { const q = point(ev); if (q) setHover(q); });
    box.addEventListener("mouseleave", () => setHover(null));
    box.addEventListener("focusin", (ev) => { const q = point(ev); if (q) setHover(q); });
    box.addEventListener("focusout", () => setHover(null));
    box.addEventListener("click", (ev) => { const q = point(ev); if (q) pin(q === G.pinned ? null : q); });
  }

  // ---- side panel ---------------------------------------------------------
  function buildSide() {
    const legend = $("globe-legend");
    if (!legend || legend.childElementCount) return;
    const counts = {};
    ctx.poses.forEach((p) => { if (!p.is_exp && !p.is_splice) counts[p.channel] = (counts[p.channel] || 0) + 1; });
    const chips = new Map(), famBtns = new Map();
    const apply = () => {
      chips.forEach((chip, ch) => chip.setAttribute("aria-pressed", G.shown.has(ch) ? "true" : "false"));
      famBtns.forEach((btn, fam) => btn.setAttribute("aria-pressed", fam.chans.every((c) => G.shown.has(c)) ? "true" : "false"));
      all.setAttribute("aria-pressed", G.shown.size === 0 ? "true" : "false");
      if (G.hovered && !inFocus(G.hovered)) setHover(null);
      if (G.pinned && !inFocus(G.pinned)) pin(null);
      G.dirty = true;
      scheduleToxins(0);
      renderList();
      renderSel();
    };
    const all = document.createElement("button");
    all.type = "button";
    all.className = "topview-chip topview-chip-all";
    all.textContent = "All channels";
    all.addEventListener("click", () => { G.shown.clear(); apply(); });
    $("globe-legend-head").appendChild(all);
    const FAMILIES = [
      { name: "CaV1", sub: "L-type", prefix: "Cav1." },
      { name: "CaV2", sub: "P/Q, N, R", prefix: "Cav2." },
      { name: "CaV3", sub: "T-type", prefix: "Cav3." },
    ];
    FAMILIES.forEach((fam) => {
      fam.chans = Object.keys(ctx.channelHex).filter((ch) => ch.startsWith(fam.prefix) && counts[ch]);
      if (!fam.chans.length) return;
      const row = document.createElement("div");
      row.className = "topview-group";
      const fb = document.createElement("button");
      fb.type = "button";
      fb.className = "topview-fam";
      fb.setAttribute("aria-label", fam.name + " " + fam.sub + ": select all");
      fb.innerHTML = '<span class="fam-name">' + fam.name + '</span><span class="fam-sub">' + fam.sub + "</span>";
      fb.addEventListener("click", () => {
        const every = fam.chans.every((c) => G.shown.has(c));
        fam.chans.forEach((c) => (every ? G.shown.delete(c) : G.shown.add(c)));
        apply();
      });
      famBtns.set(fam, fb);
      const wrap = document.createElement("div");
      wrap.className = "topview-fam-chips";
      fam.chans.forEach((ch) => {
        const chip = document.createElement("button");
        chip.type = "button";
        chip.className = "topview-chip";
        chip.setAttribute("aria-label", chName(ch) + ", " + counts[ch] + " poses");
        chip.title = chName(ch) + " \u00b7 " + counts[ch] + " converged poses";
        chip.innerHTML = '<span class="sw" style="background:' + ctx.channelHex[ch] + '"></span><span>' + ch.replace(/^Cav/, "") + '</span><span class="n">' + counts[ch] + "</span>";
        chip.addEventListener("click", () => {
          if (G.shown.has(ch)) G.shown.delete(ch); else G.shown.add(ch);
          apply();
        });
        chips.set(ch, chip);
        wrap.appendChild(chip);
      });
      row.append(fb, wrap);
      legend.appendChild(row);
    });
    apply();

    bindList();
    $("globe-pause-mini").addEventListener("click", () => setSpin(!G.spin));
    setSpin(G.spin);
    G.applyFilter = apply;
  }

  const ICON_PAUSE = '<svg viewBox="0 0 16 16" width="14" height="14" aria-hidden="true"><rect x="3.5" y="2.5" width="3" height="11" rx="0.8" fill="currentColor"/><rect x="9.5" y="2.5" width="3" height="11" rx="0.8" fill="currentColor"/></svg>';
  const ICON_PLAY = '<svg viewBox="0 0 16 16" width="14" height="14" aria-hidden="true"><path transform="translate(-0.7 0)" d="M4.5 2.6v10.8a.6.6 0 0 0 .92.5l8.1-5.4a.6.6 0 0 0 0-1L5.42 2.1a.6.6 0 0 0-.92.5Z" fill="currentColor"/></svg>';

  function setSpin(on) {
    G.spin = on;
    const mini = $("globe-pause-mini");
    if (!mini) return;
    mini.setAttribute("aria-pressed", on ? "true" : "false");
    mini.innerHTML = on ? ICON_PAUSE : ICON_PLAY;
    mini.setAttribute("aria-label", on ? "Pause the rotation" : "Resume the rotation");
    mini.title = on ? "Pause the rotation" : "Resume the rotation";
  }

  // The one stage moves between the Welcome page and the Explorer; the viewer and everything loaded stay with it.
  function mount(hostId, lean) {
    const host = $(hostId), stage = $("globe-stage");
    if (!host || !stage) return;
    if (stage.parentNode !== host) host.appendChild(stage);
    stage.classList.toggle("is-lean", Boolean(lean));
    G.lean = Boolean(lean);
    if (lean && G.pinned) pin(null); // the Welcome page has no side panel
    if (lean && G.shown.size && G.applyFilter) { G.shown.clear(); G.applyFilter(); } // the Welcome page has no channel filter
    setHover(null);
    if (G.built && G.visible) requestAnimationFrame(onResize);
  }

  // ---- public -------------------------------------------------------------
  function init(c) {
    // ctx: atlas, poses (Map pose_id -> pose), catalog (Map toxin_id -> entry), channelHex, ribbon, fetchPdbText(path),
    //      escapeHtml(str), pillHtml(spotlight), openPose(id), openSpotlight(id), openCatalog(), openRandom()
    ctx = c;
    G.reduced = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)").matches;
    buildSide();
  }

  async function show() {
    if (!ctx) return;
    G.visible = true;
    const loading = $("globe-loading");
    // A caller may open the globe and switch to the viewer in the same breath; wait a frame so nothing is built for nothing.
    await new Promise((r) => requestAnimationFrame(r));
    if (!G.visible) return;
    if (!G.built) {
      if (!G.building) {
        G.building = build().catch((err) => {
          console.error("Atlas globe failed:", err);
          G.building = null;
          if (loading) { loading.textContent = "The globe could not be loaded. Use the Catalog or the search box instead."; loading.hidden = false; }
        });
      }
      await G.building;
      if (!G.built) return;
    }
    if (!G.visible) return;
    if (loading) loading.hidden = true;
    renderList();
    renderSel();
    await new Promise((r) => requestAnimationFrame(r)); // let the stage get its size first
    onResize();
    if (!G.started) {
      G.started = true;
      resetCamera();
      G.introStart = performance.now();
    }
    cancelAnimationFrame(G.raf);
    G.dirty = true;
    G.raf = requestAnimationFrame(frame);
    loadChains().catch(() => {}); // fetched once, ready for the first hover
  }

  function hide() {
    G.visible = false;
    cancelAnimationFrame(G.raf);
    setHover(null);
    G.tour = null;
    syncCard();
  }

  window.AtlasGlobe = { init, show, hide, mount };
})();
