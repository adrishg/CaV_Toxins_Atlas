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
  const NS = "http://www.w3.org/2000/svg";

  let ctx = null;
  const G = {
    built: false,
    building: null,
    visible: false,
    viewer: null,
    pts: [],
    shown: new Set(), // channels in focus; empty means all of them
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
    G.viewer.setViewChangeCallback(() => { G.dirty = true; });

    // overlay canvas
    G.canvas = $("globe-overlay");
    G.c2d = G.canvas.getContext("2d");
    G.font = getComputedStyle(stage).fontFamily;

    bindStage(stage);
    new ResizeObserver(() => { if (G.visible) onResize(); }).observe(stage);
    G.built = true;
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
    const want = 0.44 * Math.min(v.WIDTH, v.HEIGHT);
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
    const hv = G.hovered;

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
    if (labelAlpha > 0) {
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

  function setHover(q, pos) {
    const tip = $("globe-tip");
    if (q !== G.hovered) {
      G.hovered = q;
      G.dirty = true;
      $("globe-stage").classList.toggle("is-over", Boolean(q));
      if (q) {
        const stageLine = q.exp ? "Experimental structure · PDB " + q.pdb + " · " + q.res + " Å" : q.rk === 1 ? (q.s2 ? "Stage 2 · validated" : "Stage 1 · converged") : "Second pose (bimodal)";
        tip.innerHTML =
          '<div class="gt-name"><span class="gt-dot" style="background:' + q.color + '"></span><b>' + ctx.escapeHtml(q.t) + "</b> " + ctx.escapeHtml(q.name) + "</div>" +
          '<div class="gt-meta">' + ctx.escapeHtml(chName(q.ch)) + (q.site && !q.exp ? " · " + ctx.escapeHtml(q.site) : "") + "</div>" +
          '<div class="gt-meta">' + ctx.escapeHtml(stageLine) + "</div>" +
          '<div class="gt-go">Click to open in 3D</div>';
        tip.hidden = false;
      } else {
        tip.hidden = true;
      }
    }
    if (q && pos) {
      const w = $("globe-stage").clientWidth, hh = $("globe-stage").clientHeight;
      const tw = tip.offsetWidth, th = tip.offsetHeight;
      let x = q.sx + 16, y = q.sy - th / 2;
      if (x + tw > w - 8) x = q.sx - tw - 16;
      y = Math.max(8, Math.min(hh - th - 8, y));
      tip.style.transform = "translate(" + Math.round(x) + "px," + Math.round(y) + "px)";
    }
  }

  function bindStage(stage) {
    const opts = { capture: true };
    stage.addEventListener("pointerenter", (ev) => { if (ev.pointerType === "mouse") G.pointerInside = true; }, opts);
    stage.addEventListener("pointerleave", () => { G.pointerInside = false; G.dragging = false; setHover(null); });
    stage.addEventListener("pointerdown", (ev) => {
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
      if (q) ctx.openPose(q.id);
    }, opts);
    stage.addEventListener("pointercancel", () => { G.pointerDown = null; G.dragging = false; G.pointerInside = false; setHover(null); }, opts);
    stage.addEventListener("wheel", () => { G.dirty = true; }, { passive: true });
    stage.addEventListener("keydown", (ev) => {
      if (ev.key === "ArrowLeft" || ev.key === "ArrowRight") {
        ev.preventDefault();
        spinBy(((ev.key === "ArrowLeft" ? -1 : 1) * 9 * Math.PI) / 180);
        drawOverlay(performance.now());
      }
    });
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
      G.dirty = true;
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

    const spots = $("globe-spots");
    spots.innerHTML = (ctx.atlas.spotlights || [])
      .map((sp) => {
        const pose = ctx.poses.get(sp.primary_pose_id);
        const color = (pose && pose.hex_code) || "#71717a";
        return '<button type="button" class="globe-spot" data-spot="' + ctx.escapeHtml(sp.id) + '"><span class="sw" style="background:' + color + '"></span><span>' + ctx.pillHtml(sp) + "</span></button>";
      })
      .join("");
    spots.querySelectorAll("[data-spot]").forEach((b) => b.addEventListener("click", () => ctx.openSpotlight(b.getAttribute("data-spot"))));

    $("btn-globe-spin").addEventListener("click", (ev) => {
      G.spin = !G.spin;
      ev.currentTarget.setAttribute("aria-pressed", G.spin ? "true" : "false");
      ev.currentTarget.textContent = G.spin ? "Pause rotation" : "Resume rotation";
    });
    $("btn-globe-reset").addEventListener("click", () => {
      G.shown.clear();
      apply();
      setHover(null);
      resetCamera();
      G.introStart = performance.now();
    });
    $("globe-to-catalog").addEventListener("click", () => ctx.openCatalog());
  }

  // ---- public -------------------------------------------------------------
  function init(c) {
    // ctx: atlas, poses (Map pose_id -> pose), catalog (Map toxin_id -> entry), channelHex, ribbon, fetchPdbText(path),
    //      escapeHtml(str), pillHtml(spotlight), openPose(id), openSpotlight(id), openCatalog()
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
  }

  function hide() {
    G.visible = false;
    cancelAnimationFrame(G.raf);
    setHover(null);
  }

  window.AtlasGlobe = { init, show, hide };
})();
