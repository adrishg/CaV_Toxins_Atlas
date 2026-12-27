// Soft look for 3Dmol.js: ambient light, warm occlusion and clean ribbons, with no change to the vendored library.
//
// 1. installLighting()  rewrites three expressions in 3Dmol's shaders as they are compiled, so that surfaces keep
//                       some ambient light instead of falling to black, and occlusion darkens to a warm tint.
// 2. viewerConfig()     turns on the ambient occlusion pass that 3Dmol already ships.
// 3. rebuildRibbons()   moves every cartoon to a companion model whose control points are smoothed: helices lie on
//                       their own axis, strands are flattened, coils are thin round tubes.
(function () {
  "use strict";

  const LOOK = {
    ambient: 0.68, // light on a face that points away from the lamp
    diffuse: 0.38, // extra light on a face that points at the lamp
    shadowTint: [0.36, 0.34, 0.36], // color multiplier where occlusion is complete
    aoStrength: 1.0,
    aoRadius: 7, // Angstrom
    aoStep: 3, // use one in every three of 3Dmol's 64 occlusion samples
    outline: { color: "#2b2622", width: 0.15, maxpixels: 2.5 },
    helixHalfWidth: 1.15,
    strandHalfWidth: 1.0,
    arrowHalfWidth: 1.9,
    coilHalfWidth: 0.24,
    halfThickness: 0.24,
    quality: 8,
  };

  // --- small vector helpers -------------------------------------------------
  const add = (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]];
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const mul = (a, s) => [a[0] * s, a[1] * s, a[2] * s];
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const len = (a) => Math.sqrt(dot(a, a));
  const unit = (a) => mul(a, 1 / (len(a) || 1));
  const xyz = (a) => [a.x, a.y, a.z];

  // --- lighting -------------------------------------------------------------
  function installLighting() {
    const f = (x) => Number(x).toFixed(3);
    const lit = (d) => `(${f(LOOK.ambient)} + ${f(LOOK.diffuse)} * max( ${d}, 0.0 ))`;
    const tint = `mix(vec3(${LOOK.shadowTint.map(f).join(", ")}), vec3(1.0), clamp(shadowFactor, 0.0, 1.0))`;
    for (const ctx of [window.WebGL2RenderingContext, window.WebGLRenderingContext]) {
      if (!ctx || ctx.prototype.__softLook) continue;
      const original = ctx.prototype.shaderSource;
      ctx.prototype.shaderSource = function (shader, src) {
        src = src
          .replace(/max\( dotProduct, 0\.0 \)/g, lit("dotProduct"))
          .replace(/max\( -dotProduct, 0\.0 \)/g, lit("-dotProduct"))
          .replace(/olor \*= shadowFactor;/g, "olor *= " + tint + ";")
          .replace("i < samples; i++", `i < samples; i += ${LOOK.aoStep}`)
          .replace("float(cycles*samples)", f(Math.ceil(64 / LOOK.aoStep)))
          // Wider blur (5 x 5) hides the grain left by fewer samples.
          .replace("1.0 / 9.0", "1.0 / 25.0")
          .replace("int t = -1; t <= 1", "int t = -2; t <= 2")
          .replace("int s = -1; s <= 1", "int s = -2; s <= 2");
        return original.call(this, shader, src);
      };
      ctx.prototype.__softLook = true;
    }
  }

  // 3Dmol builds a new renderer when its container was hidden at start-up and is shown later. Settings made with
  // setViewStyle() are lost at that point, so they are applied each time a renderer is built.
  function prepareViewer(viewer) {
    const apply = () => {
      viewer.renderer.enableOutline(LOOK.outline);
      viewer.renderer.disableOutline(); // keeps the outline material, used only by cartoons with outline: true
      // The copy of the material used in the occlusion pass forgets the outline flag.
      const unroll = viewer.renderer.unrollBufferMaterial;
      viewer.renderer.unrollBufferMaterial = function (buf) {
        unroll.call(this, buf);
        if (buf.opaqueShaded) buf.opaqueShaded.outline = buf.object.material.outline;
      };
      viewer.renderer.enableAmbientOcclusion({ strength: LOOK.aoStrength, scale: LOOK.aoRadius });
    };
    const setup = viewer.setupRenderer;
    viewer.setupRenderer = function () {
      setup.call(this);
      apply();
    };
    apply();
  }

  // --- ribbons --------------------------------------------------------------
  // Splits one chain into stretches of consecutive residues that carry a cartoon style.
  function stretches(atoms) {
    const out = [];
    let cur = null;
    let last = null;
    for (const a of atoms) {
      // Modified residues (Hyp, D-Trp) are HETATM records but still belong to the chain.
      if (a.atom === "CA" && a.elem === "C") {
        const styled = a.style && a.style.cartoon;
        const joined =
          last && last.ca.chain === a.chain && a.resi - last.ca.resi <= 1 && len(sub(xyz(a), xyz(last.ca))) < 4.3;
        last = styled ? { ca: a, o: null } : null;
        if (!styled) continue;
        if (!joined) out.push((cur = []));
        cur.push(last);
      } else if (a.atom === "O" && last && a.resi === last.ca.resi && a.chain === last.ca.chain) {
        last.o = xyz(a);
      }
    }
    return out;
  }

  // Secondary structure from backbone hydrogen bonds, after Kabsch and Sander (DSSP): alpha helices and ladders of
  // at least two bridges. 3Dmol's own estimate calls many more strands than DSSP does.
  function assignSS(atoms) {
    const res = [];
    let r = null;
    for (const a of atoms) {
      if (!r || r.chain !== a.chain || r.resi !== a.resi) res.push((r = { chain: a.chain, resi: a.resi, pro: a.resn === "PRO" || a.resn === "HYP" }));
      if (a.atom === "N" || a.atom === "CA" || a.atom === "C" || a.atom === "O") r[a.atom] = xyz(a);
    }
    const full = res.filter((q) => q.N && q.CA && q.C && q.O);
    const n = full.length;
    const linked = (i) => i > 0 && full[i - 1].chain === full[i].chain && len(sub(full[i].N, full[i - 1].C)) < 2.5;
    const run = []; // index of the unbroken stretch each residue belongs to
    for (let i = 0; i < n; i++) {
      run[i] = linked(i) ? run[i - 1] : i;
      const q = full[i];
      q.H = linked(i) && !q.pro ? add(q.N, unit(sub(full[i - 1].C, full[i - 1].O))) : null;
    }
    const cells = new Map();
    const cell = (p, d) => p.map((v, k) => Math.floor(v / 10) + d[k]).join();
    full.forEach((q, i) => {
      const k = cell(q.CA, [0, 0, 0]);
      cells.has(k) ? cells.get(k).push(i) : cells.set(k, [i]);
    });
    const hb = new Set(); // donor * n + acceptor
    const inv = (a, b) => 1 / len(sub(a, b));
    for (let d = 0; d < n; d++) {
      const D = full[d];
      if (!D.H) continue;
      for (let x = -1; x < 2; x++) for (let y = -1; y < 2; y++) for (let z = -1; z < 2; z++)
        for (const a of cells.get(cell(D.CA, [x, y, z])) || []) {
          const A = full[a];
          if (a === d || a === d - 1 || len(sub(D.CA, A.CA)) > 9) continue;
          if (27.9 * (inv(A.O, D.N) + inv(A.C, D.H) - inv(A.O, D.H) - inv(A.C, D.N)) < -0.5) hb.add(d * n + a);
        }
    }
    const bond = (a, d) => a >= 0 && d >= 0 && a < n && d < n && hb.has(d * n + a); // CO of a to NH of d
    const ss = new Array(n).fill("c");
    const bridge = new Map();
    for (const key of hb) {
      const d = Math.floor(key / n), a = key % n;
      for (const [i, j] of [[a + 1, d], [d, a], [a + 1, d - 1], [d - 1, a + 1], [d, a + 1]]) {
        if (Math.abs(i - j) < 3 || i < 1 || j < 1 || i > n - 2 || j > n - 2) continue;
        if (run[i - 1] !== run[i + 1] || run[j - 1] !== run[j + 1]) continue;
        if ((bond(i - 1, j) && bond(j, i + 1)) || (bond(j - 1, i) && bond(i, j + 1))) bridge.set(i * n + j, 1).set(j * n + i, 1);
        if ((bond(i, j) && bond(j, i)) || (bond(i - 1, j + 1) && bond(j - 1, i + 1))) bridge.set(i * n + j, -1).set(j * n + i, -1);
      }
    }
    for (const [key, dir] of bridge) {
      const i = Math.floor(key / n), j = key % n;
      if (bridge.get((i + 1) * n + j + dir) === dir) ss[i] = ss[i + 1] = ss[j] = ss[j + dir] = "s";
    }
    for (let i = 1; i < n - 4; i++)
      if (run[i - 1] === run[i + 4] && bond(i - 1, i + 3) && bond(i, i + 4)) ss.fill("h", i, i + 4);
    return new Map(full.map((q, i) => [q.chain + ":" + q.resi, ss[i]]));
  }

  function cleanSS(seg, table) {
    const ss = seg.map((r) => table.get(r.ca.chain + ":" + r.ca.resi) || "c");
    const runs = (cb) => {
      for (let i = 0, j; i < ss.length; i = j) {
        for (j = i; j < ss.length && ss[j] === ss[i]; ) j++;
        cb(i, j, ss[i]);
      }
    };
    // One or two residues that break a helix are noise in the hydrogen-bond test, unless the chain really turns.
    runs((i, j, s) => {
      if (s !== "h" && j - i <= 2 && i > 1 && j < ss.length - 1 && ss[i - 1] === "h" && ss[j] === "h") ss.fill("h", i, j);
    });
    runs((i, j, s) => {
      if ((s === "h" && j - i < 4) || (s === "s" && j - i < 3)) ss.fill("c", i, j);
    });
    return ss;
  }

  // Control points for one stretch: position, width direction and half width.
  function controlPoints(seg, table) {
    const n = seg.length;
    const ss = cleanSS(seg, table);
    const p = seg.map((r) => xyz(r.ca));
    const at = (i) => p[Math.max(0, Math.min(n - 1, i))];
    const pos = p.map((q) => q.slice());
    const side = seg.map((r, i) => unit(r.o ? sub(r.o, p[i]) : [0, 0, 1]));

    for (let i = 0; i < n; ) {
      let j = i;
      while (j < n && ss[j] === ss[i]) j++;
      if (ss[i] === "h") {
        // Inward radial vectors give the local axis; averaging over a turn removes the wobble.
        const inward = [];
        for (let k = i; k < j; k++) {
          const c = Math.max(i + 1, Math.min(j - 2, k));
          inward.push(unit(sub(add(at(c - 1), at(c + 1)), mul(at(c), 2))));
        }
        const axis = [];
        for (let k = 0; k < j - i - 1; k++) axis.push(unit(cross(inward[k], inward[k + 1])));
        const chord = unit(sub(p[j - 1], p[i]));
        for (let k = i; k < j; k++) {
          let s = [0, 0, 0];
          for (let m = k - i - 3; m <= k - i + 2; m++) {
            const v = axis[m];
            if (v && len(v) > 0.5) s = add(s, dot(v, chord) < 0 ? mul(v, -1) : v);
          }
          side[k] = len(s) > 0.1 ? unit(s) : chord;
        }
      } else {
        // Strands zigzag by about 0.9 A per residue: average it out. Coils get a lighter pass.
        const w = ss[i] === "s" ? 0.25 : 0.12;
        for (let pass = 0; pass < (ss[i] === "s" ? 2 : 1); pass++) {
          const before = pos.map((q) => q.slice());
          for (let k = Math.max(i, 1); k < Math.min(j, n - 1); k++)
            pos[k] = add(mul(before[k], 1 - 2 * w), mul(add(before[k - 1], before[k + 1]), w));
        }
        if (ss[i] === "s") {
          for (let k = i + 1; k < j; k++) if (dot(side[k], side[k - 1]) < 0) side[k] = mul(side[k], -1);
          const before = side.slice();
          for (let k = i; k < j; k++) {
            let s = [0, 0, 0];
            for (let m = Math.max(i, k - 2); m <= Math.min(j - 1, k + 2); m++) s = add(s, before[m]);
            side[k] = unit(s);
          }
        }
      }
      i = j;
    }

    // Arrowheads: the last residues of a strand widen in one step and then taper to the coil.
    const arrow = new Map(); // residue index -> "base" or half width
    for (let i = 0, j; i < n; i = j) {
      for (j = i; j < n && ss[j] === ss[i]; ) j++;
      if (ss[i] !== "s") continue;
      const e = j - 1;
      const b = j - i >= 5 ? e - 2 : e - 1;
      for (let k = b; k <= e; k++)
        arrow.set(k, LOOK.arrowHalfWidth + ((LOOK.coilHalfWidth - LOOK.arrowHalfWidth) * (k - b)) / (e - b));
      arrow.base = (arrow.base || new Set()).add(b);
    }

    // The thickness set in app.js still ranks the chains: toxins (0.42) are drawn heavier than the channel (0.34).
    const weight = (seg[0].ca.style.cartoon.thickness || 0.34) / 0.34;
    const half = { h: LOOK.helixHalfWidth, s: LOOK.strandHalfWidth, c: LOOK.coilHalfWidth * weight };
    const pts = [];
    for (let i = 0; i < n; i++) {
      if (arrow.base && arrow.base.has(i) && i > 0 && i < n - 1) {
        // Four points close together, so the spline makes a step and not a wave.
        const back = mul(unit(sub(pos[i - 1], pos[i])), 0.12);
        const fwd = mul(unit(sub(pos[i + 1], pos[i])), 0.12);
        const step = [[mul(back, 2), half.s], [back, half.s], [[0, 0, 0], LOOK.arrowHalfWidth], [fwd, LOOK.arrowHalfWidth]];
        step.forEach(([d, w], k) => pts.push({ r: seg[i], pos: add(pos[i], d), side: side[i], ss: "s", w, tag: "^a" + k }));
        continue;
      }
      pts.push({ r: seg[i], pos: pos[i], side: side[i], ss: ss[i], w: arrow.get(i) || half[ss[i]], main: true });
      if (ss[i] === "h" && ss[i + 1] === "h") {
        // A point on the arc between two residues, so the spline follows a circle and not a polygon.
        const up = unit(add(side[i], side[i + 1]));
        const mid = mul(add(pos[i], pos[i + 1]), 0.5);
        const a = sub(at(i - 1), pos[i]);
        const b = sub(at(i + 2), pos[i + 1]);
        let outward = mul(add(a, b), -1);
        outward = unit(sub(outward, mul(up, dot(outward, up))));
        pts.push({ r: seg[i], pos: add(mid, mul(outward, 0.82)), side: up, ss: "h", w: half.h, tag: "^m" });
      }
    }
    for (const q of pts) q.thickness = LOOK.halfThickness * weight;
    return pts;
  }

  // Moves the cartoons of `models` to one companion model. Call it after styling and before setHoverable().
  function rebuildRibbons(viewer, models) {
    // After viewer.clear() the old ribbons are gone and their id may belong to a new model, so check before removing.
    const old = viewer.__softRibbons;
    if (old && viewer.models.includes(old)) viewer.removeModel(old);
    const atoms = [];
    for (const model of models) {
      const all = model.selectedAtoms({});
      for (const a of all) delete a.ribbonPos;
      const table = (model.__softSS = model.__softSS || assignSS(all));
      for (const seg of stretches(all)) {
        for (const q of seg.length > 2 ? controlPoints(seg, table) : []) {
          const src = q.r.ca;
          const cartoon = Object.assign({}, src.style.cartoon, {
            style: "oval", arrows: false, outline: true, width: q.w,
          });
          const base = {
            resn: src.resn, chain: src.chain, reschain: src.reschain, resi: src.resi,
            rescode: src.rescode + (q.tag || ""), ss: q.ss === "h" ? "h" : "c",
            hetflag: false, bonds: [], bondOrder: [], properties: {}, b: src.b,
          };
          if (q.main || !src.ribbonPos) src.ribbonPos = q.pos;
          const o = add(q.pos, q.side);
          atoms.push(Object.assign({}, base, { atom: "CA", elem: "C", x: q.pos[0], y: q.pos[1], z: q.pos[2], style: { cartoon } }));
          atoms.push(Object.assign({}, base, { atom: "O", elem: "O", x: o[0], y: o[1], z: o[2], style: { cartoon } }));
        }
      }
      for (const a of all) if (a.style && a.style.cartoon) { a.style = Object.assign({}, a.style); delete a.style.cartoon; }
    }
    const ribbons = viewer.addModel();
    const styles = atoms.map((a) => a.style);
    ribbons.addAtoms(atoms);
    ribbons.selectedAtoms({}).forEach((a, i) => { a.style = styles[i]; });
    viewer.__softRibbons = ribbons;
    linkSticks(viewer, models);
    return ribbons;
  }

  // Side chains drawn as sticks start at the real C-alpha, which can sit up to 1 A from the smoothed ribbon.
  // A short connector joins the two, so that disulfides, glycans and contacts never look detached.
  function linkSticks(viewer, models) {
    for (const link of viewer.__softLinks || []) if (viewer.shapes.includes(link)) viewer.removeShape(link);
    viewer.__softLinks = [];
    for (const model of models) {
      for (const a of model.selectedAtoms({ atom: "CA" })) {
        const stick = a.style && a.style.stick;
        if (!stick || !a.ribbonPos || len(sub(a.ribbonPos, xyz(a))) < 0.15) continue;
        const [x, y, z] = a.ribbonPos;
        viewer.__softLinks.push(viewer.addCylinder({
          start: { x: a.x, y: a.y, z: a.z }, end: { x, y, z },
          radius: stick.radius || 0.2, color: stick.color || (stick.colorfunc ? stick.colorfunc(a) : "#888888"),
          fromCap: 2, toCap: 2,
        }));
      }
    }
  }

  window.SoftLook = {
    LOOK,
    installLighting,
    rebuildRibbons,
    linkSticks,
    prepareViewer,
  };
})();
