{
const $ = id => document.getElementById(id);
const fmt = (x, n = 1) => { const s = x.toFixed(n); return Number(s) === 0 ? (0).toFixed(n) : s; };

// ---------- data and models
const D = JSON.parse($("femdata").textContent);
const raw = atob(D.b64), bytes = new Uint8Array(raw.length);
for (let i = 0; i < raw.length; i++) bytes[i] = raw.charCodeAt(i);
const FEM = femModel(new Float32Array(bytes.buffer), D.nk, D.nth, D.dk, "CoFeB 20 nm, Q = 0.6, 250 mT (FEM)");

const DEF = {model: "fem", d: 2, Q: 1.2, B: 380, K: 100, f: 9, psi: 0, view: "M", shade: true, trans: true,
             ki: [60.8, 55.5], saved: []};
let S = structuredClone(DEF);
let M, G, segs = [], bins = [], res = null, hover = null;
const shadeCv = document.createElement("canvas"), shadeCtx = shadeCv.getContext("2d");
const cv = $("cv"), ctx = cv.getContext("2d");

function save() { try { localStorage.setItem("ifc-tool-v1", JSON.stringify(S)); } catch (e) {} }
function modelLabel() {
  return S.model === "fem" ? FEM.label : `thin CoFeB film, d = ${S.d} nm, Q = ${S.Q}, ${S.B} mT (analytic model)`;
}

function buildModel() {
  M = S.model === "fem" ? FEM : thinModel({d: S.d*1e-9, Q: S.Q, B: S.B/1000, kmax: S.K, label: modelLabel()});
  G = sampleGrid(M, S.model === "fem" ? 160 : S.K, 401);
  let lo = Infinity, hi = -Infinity;
  for (const v of G.z) if (isFinite(v)) { if (v < lo) lo = v; if (v > hi) hi = v; }
  G.lo = lo; G.hi = hi;
  const fr = $("fr");
  fr.min = (Math.floor(lo*100)/100).toFixed(2);
  fr.max = (Math.ceil(hi*100)/100).toFixed(2);
  $("thin").hidden = S.model !== "thin";
  $("mnote").textContent = isFinite(lo)
    ? `On this grid f runs from ${lo.toFixed(2)} to ${hi.toFixed(2)} GHz (|k| ≤ ${M.kmax.toFixed(0)} rad/µm).`
    : "The uniform state is unstable for these parameters (no real frequencies).";
}

function css(v) {                                    // resolved colour of a custom property
  const s = document.createElement("span");
  s.style.color = `var(${v})`; s.style.display = "none";
  document.body.appendChild(s);
  const c = getComputedStyle(s).color; s.remove();
  return c.match(/[\d.]+/g).slice(0, 3).map(Number);
}
let PAL;
function palette() {
  PAL = {};
  for (const k of ["fwd", "bwd", "mid", "ink", "bg", "muted", "line", "soft", "accent", "rcol", "tcol"]) PAL[k] = css("--" + k);
}
const rgb = a => `rgb(${a.map(Math.round).join(",")})`;
function cmap(c) {                                   // cos(k, v_g) in [-1, 1]
  const t = Math.max(-1, Math.min(1, c)), a = t < 0 ? PAL.bwd : PAL.fwd, u = Math.abs(t);
  return rgb(PAL.mid.map((m, i) => m + (a[i] - m)*u));
}
const roleCol = w => w.name === "i" ? rgb(PAL.ink) : w.role === "R" ? rgb(PAL.rcol) : rgb(PAL.tcol);
const roleVar = w => w.name === "i" ? "var(--ink)" : w.role === "R" ? "var(--rcol)" : "var(--tcol)";

function buildContour() {
  segs = contour(G, S.f);
  bins = Array.from({length: 41}, () => []);
  for (const s of segs) {
    const c = cosKV(M, (s[0] + s[2])/2, (s[1] + s[3])/2);
    bins[Math.max(0, Math.min(40, Math.round((c + 1)*20)))].push(s);
  }
  const N = G.N;
  shadeCv.width = N; shadeCv.height = N;
  const img = shadeCtx.createImageData(N, N), sh = PAL.line;
  for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
    const v = G.z[j*N + i], p = ((N - 1 - j)*N + i)*4;
    img.data[p] = sh[0]; img.data[p + 1] = sh[1]; img.data[p + 2] = sh[2];
    img.data[p + 3] = isFinite(v) && v < S.f ? 120 : 0;
  }
  shadeCtx.putImageData(img, 0, 0);
}

function solve() {
  res = null;
  let k = S.ki ? project(M, S.ki[0], S.ki[1], S.f) : null;
  const bad = q => !q || !q.every(isFinite) || Math.abs(M.f(q[0], q[1]) - S.f) > 1e-4 || Math.hypot(...q) > M.kmax;
  if (bad(k)) k = defaultIncident();
  if (bad(k)) { S.ki = null; return; }
  S.ki = k;
  res = phaseMatch(M, k, S.f, S.psi);
}

// outermost crossing along the ray at 25 deg from the normal, towards the interface
function defaultIncident() {
  const ps = S.psi*Math.PI/180, a = 25*Math.PI/180;
  const t = [Math.cos(ps), Math.sin(ps)], n = [-Math.sin(ps), Math.cos(ps)];
  const u = [Math.sin(a)*t[0] - Math.cos(a)*n[0], Math.sin(a)*t[1] - Math.cos(a)*n[1]];
  let best = null, prev = M.f(0, 0) - S.f;
  for (let r = 0.1; r <= M.kmax; r += 0.1) {
    const cur = M.f(u[0]*r, u[1]*r) - S.f;
    if (isFinite(prev) && isFinite(cur) && (prev < 0) !== (cur < 0)) best = [u[0]*r, u[1]*r];
    prev = cur;
  }
  return best;
}

// ---------- k-space plot. Model coordinates: kx along M. Screen: M frame, or interface frame (k_par horizontal)
function view() {
  const W = cv.clientWidth, K = G.K, sc = W/(2*K), c0 = W/2;
  const ph = S.view === "I" ? S.psi*Math.PI/180 : 0, cs = Math.cos(ph), sn = Math.sin(ph);
  // screen x = c0 + sc*(kx cos + ky sin), screen y = c0 - sc*(-kx sin + ky cos)
  const P = (kx, ky) => [c0 + sc*(kx*cs + ky*sn), c0 - sc*(-kx*sn + ky*cs)];
  const inv = (x, y) => { const u = (x - c0)/sc, v = (c0 - y)/sc; return [u*cs - v*sn, u*sn + v*cs]; };
  return {W, K, sc, c0, ph, cs, sn, P, inv};
}
function arrow(x, y, dx, dy, col, len = 24) {
  const L = Math.hypot(dx, dy); if (!(L > 0)) return;
  const ux = dx/L, uy = dy/L, ex = x + ux*len, ey = y + uy*len;
  ctx.strokeStyle = col; ctx.fillStyle = col; ctx.lineWidth = 1.8;
  ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(ex, ey); ctx.stroke();
  ctx.beginPath(); ctx.moveTo(ex + ux*6, ey + uy*6); ctx.lineTo(ex - uy*4, ey + ux*4); ctx.lineTo(ex + uy*4, ey - ux*4); ctx.fill();
}
function draw() {
  if (!G || !PAL) return;
  const dpr = window.devicePixelRatio || 1, W = cv.clientWidth;
  if (!W) return;
  cv.width = Math.round(W*dpr); cv.height = Math.round(W*dpr);
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  const V = view(), {K, sc, c0, cs, sn, P} = V;
  ctx.fillStyle = rgb(PAL.bg); ctx.fillRect(0, 0, W, W);
  if (S.shade) {                                     // image pixel (i, j) is k = (-K + i s, K - j s)
    const s = G.s, a = sc*cs, b = sc*sn, c = sc*sn, d = -sc*cs;
    ctx.save();
    ctx.setTransform(dpr*a*s, dpr*b*s, -dpr*c*s, -dpr*d*s, dpr*(c0 - a*K + c*K), dpr*(c0 - b*K + d*K));
    ctx.imageSmoothingEnabled = true; ctx.drawImage(shadeCv, 0, 0);
    ctx.restore();
  }
  // grid in screen axes (k_x, k_y in the M frame; k_par, k_perp in the interface frame)
  const step = K > 120 ? 50 : K > 60 ? 20 : 10, X = u => c0 + u*sc, Y = v => c0 - v*sc;
  ctx.font = "12px Inter, sans-serif"; ctx.textBaseline = "top"; ctx.fillStyle = rgb(PAL.muted);
  ctx.strokeStyle = rgb(PAL.line); ctx.lineWidth = 0.6;
  for (let v = -Math.floor(K/step)*step; v <= K; v += step) {
    ctx.beginPath(); ctx.moveTo(X(v), 0); ctx.lineTo(X(v), W); ctx.moveTo(0, Y(v)); ctx.lineTo(W, Y(v)); ctx.stroke();
    if (v !== 0) { ctx.textAlign = "left"; ctx.fillText(String(v), X(v) + 3, Y(0) + 3); ctx.fillText(String(v), X(0) + 3, Y(v) + 3); }
  }
  ctx.strokeStyle = rgb(PAL.muted); ctx.lineWidth = 1;
  ctx.beginPath(); ctx.moveTo(0, Y(0)); ctx.lineTo(W, Y(0)); ctx.moveTo(X(0), 0); ctx.lineTo(X(0), W); ctx.stroke();
  ctx.fillStyle = rgb(PAL.ink); ctx.font = "13px Inter, sans-serif";
  const iv = S.view === "I";
  ctx.textAlign = "right"; ctx.fillText(iv ? "k∥ (rad/µm)" : "kx ∥ M (rad/µm)", W - 6, Y(0) + 18);
  ctx.textAlign = "left"; ctx.fillText(iv ? "k⊥ (rad/µm)" : "ky (rad/µm)", X(0) + 6, 6);
  // interface direction (dashed) and the direction of M (arrow in the corner)
  const ps = S.psi*Math.PI/180, t = [Math.cos(ps), Math.sin(ps)], n = [-Math.sin(ps), Math.cos(ps)];
  ctx.setLineDash([6, 5]); ctx.strokeStyle = rgb(PAL.ink); ctx.lineWidth = 1;
  const a1 = P(-3*K*t[0], -3*K*t[1]), a2 = P(3*K*t[0], 3*K*t[1]);
  ctx.beginPath(); ctx.moveTo(...a1); ctx.lineTo(...a2); ctx.stroke(); ctx.setLineDash([]);
  {
    const [mx, my] = [cs, sn], ox = W - 46, oy = 44;
    ctx.beginPath(); ctx.arc(ox, oy, 30, 0, 2*Math.PI); ctx.fillStyle = rgb(PAL.bg); ctx.fill();
    arrow(ox - 18*mx, oy - 18*my, mx, my, rgb(PAL.ink), 30);
    ctx.font = "600 13px Inter, sans-serif"; ctx.textAlign = "center"; ctx.textBaseline = "middle";
    ctx.fillStyle = rgb(PAL.ink); ctx.fillText("M", ox - 20*my, oy + 20*mx - 4);
  }
  // limit of the data or of the computed range of k
  ctx.setLineDash([2, 4]); ctx.strokeStyle = rgb(PAL.muted); ctx.lineWidth = 1;
  ctx.beginPath(); ctx.arc(c0, c0, M.kmax*sc, 0, 2*Math.PI); ctx.stroke(); ctx.setLineDash([]);
  // contours coloured by cos(k, v_g)
  ctx.lineWidth = 2.4; ctx.lineCap = "round";
  bins.forEach((b, i) => {
    if (!b.length) return;
    ctx.strokeStyle = cmap(i/20 - 1); ctx.beginPath();
    for (const s of b) { ctx.moveTo(...P(s[0], s[1])); ctx.lineTo(...P(s[2], s[3])); }
    ctx.stroke();
  });
  // phase-matching line and waves
  if (res) {
    const kt = res.incident.kt;
    ctx.setLineDash([3, 4]); ctx.strokeStyle = rgb(PAL.accent); ctx.lineWidth = 1.2;
    ctx.beginPath(); ctx.moveTo(...P(kt*t[0] - 3*K*n[0], kt*t[1] - 3*K*n[1])); ctx.lineTo(...P(kt*t[0] + 3*K*n[0], kt*t[1] + 3*K*n[1])); ctx.stroke();
    ctx.setLineDash([]);
    const list = [...res.reflected, ...(S.trans ? res.transmitted.filter(w => w.name !== "t1") : []), {...res.incident, name: "i"}];
    ctx.font = "600 13px Inter, sans-serif"; ctx.textBaseline = "middle";
    for (const w of list) {
      const [x, y] = P(w.k[0], w.k[1]);
      const [gx, gy] = P(w.k[0] + w.vg[0], w.k[1] + w.vg[1]), dx = gx - x, dy = gy - y;
      const col = roleCol(w);
      arrow(x, y, dx, dy, col);
      ctx.beginPath(); ctx.arc(x, y, 6.5, 0, 2*Math.PI);
      ctx.fillStyle = col; ctx.fill(); ctx.lineWidth = 2; ctx.strokeStyle = rgb(PAL.bg); ctx.stroke();
      const lab = w.name === "i" && S.trans ? "i = t1" : w.name;
      const L = Math.hypot(dx, dy) || 1, lx = x - 16*dx/L, ly = y - 16*dy/L;
      ctx.textAlign = dx > 0 ? "right" : "left";
      ctx.lineWidth = 4; ctx.strokeStyle = rgb(PAL.bg); ctx.strokeText(lab, lx, ly);
      ctx.fillStyle = col; ctx.fillText(lab, lx, ly);
    }
  }
  if (hover) {
    ctx.beginPath(); ctx.arc(...P(hover[0], hover[1]), 8, 0, 2*Math.PI);
    ctx.strokeStyle = rgb(PAL.accent); ctx.lineWidth = 2; ctx.stroke();
  }
}

// ---------- results
const kind = w => w.cos < 0 ? "backward" : "forward";
function waveRow(w, name) {
  const lam = 2*Math.PI/w.kabs*1e3, cls = w.cos < 0 ? "b" : "f";
  return `<tr><td class="w" style="--c:${roleVar({...w, name})}">${name}</td><td>${w.cont}</td><td>${fmt(w.kt)}</td><td>${fmt(w.kn)}</td><td>${fmt(w.k[0])}</td><td>${fmt(w.k[1])}</td>`
    + `<td>${fmt(w.kabs)}</td><td>${lam.toFixed(0)}</td><td class="${cls}">${fmt(w.cos, 2)}</td>`
    + `<td>${name === "i" ? fmt(w.beam) : fmt(w.angle)}</td><td>${w.v.toFixed(3)}</td></tr>`;
}
function describe() {
  if (!res) return "";
  const I = res.incident;
  const one = w => `${w.name} (${w.cont}, |k| ${fmt(w.kabs)}, ${kind(w)}, ${fmt(w.angle)}°)`;
  let s = `f = ${S.f.toFixed(2)} GHz, ${modelLabel()}, interface at ${fmt(S.psi, 1)}° to M: incident on the ${I.cont} contour, ${kind(I)} wave, `
    + `k_i = (${fmt(I.k[0])}, ${fmt(I.k[1])}) rad/µm (k_x ∥ M), k∥ = ${fmt(I.kt)}, |k| = ${fmt(I.kabs)}, k at ${fmt(I.kAngle)}° from the normal, beam ${fmt(I.beam)}°, |v_g| = ${I.v.toFixed(3)} km/s`
    + (I.otherSide ? " (incident from the other side of the interface)" : "")
    + `; reflected: ${res.reflected.map(one).join(", ") || "none"}`;
  if (S.trans) s += `; transmitted (groove): ${res.transmitted.map(one).join(", ") || "none"}`;
  return s;
}
function rays() {
  const svg = $("rays"), O = [200, 118], L = 96;
  let h = `<line x1="10" y1="${O[1]}" x2="390" y2="${O[1]}" stroke="var(--ink)" stroke-width="2"/>`
    + `<line x1="${O[0]}" y1="12" x2="${O[0]}" y2="224" stroke="var(--muted)" stroke-dasharray="3 4"/>`
    + `<text x="384" y="${O[1] - 8}" text-anchor="end" font-size="12" fill="var(--muted)">interface</text>`;
  if (res) {
    const I = res.incident, t = res.t, n = res.n;
    const comp = v => [v[0]*t[0] + v[1]*t[1], v[0]*n[0] + v[1]*n[1]];
    const [it] = comp(I.vg), sl = Math.abs(it) > 1e-9 ? Math.sign(it) : 1;
    const P = (a, b) => [O[0] + sl*a, O[1] - b];
    const ray = (w, lab, inc) => {
      const [a, b] = comp(w.vg), m = Math.hypot(a, b), ua = a/m, ub = b/m;
      const [x1, y1] = inc ? P(-L*ua, -L*ub) : O, [x2, y2] = inc ? O : P(L*ua, L*ub);
      const col = roleVar(inc ? {name: "i"} : w), dash = w.cos < 0 ? ` stroke-dasharray="7 4"` : "";
      const dx = x2 - x1, dy = y2 - y1, dl = Math.hypot(dx, dy), ux = dx/dl, uy = dy/dl;
      const hx = inc ? O[0] - ux*4 : x2, hy = inc ? O[1] - uy*4 : y2;
      const head = `${hx + ux*2},${hy + uy*2} ${hx - ux*9 - uy*4.5},${hy - uy*9 + ux*4.5} ${hx - ux*9 + uy*4.5},${hy - uy*9 - ux*4.5}`;
      const tx = inc ? x1 : x2 + ux*10, ty = inc ? y1 - 6 : y2 + uy*10;
      return `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${col}" stroke-width="2.4"${dash}/>`
        + `<polygon points="${head}" fill="${col}"/>`
        + `<text x="${tx}" y="${ty}" text-anchor="${tx < O[0] - 4 ? "end" : tx > O[0] + 4 ? "start" : "middle"}" dominant-baseline="middle" font-size="13" font-weight="600" fill="${col}">${lab}</text>`;
    };
    h += ray(I, `i ${fmt(I.beam)}°`, true);
    for (const w of res.reflected) h += ray(w, `${w.name} ${fmt(w.angle, 0)}°`, false);
    if (S.trans) for (const w of res.transmitted) h += ray(w, `${w.name} ${fmt(w.angle, 0)}°`, false);
  }
  svg.innerHTML = h;
}
function render() {
  const tb = $("tb"), warn = [];
  if (!res) {
    $("incTxt").textContent = "No incident wave: click a contour.";
    tb.innerHTML = ""; $("warn").textContent = ""; rays(); return;
  }
  const I = res.incident;
  $("incTxt").textContent = `${modelLabel()}, f = ${S.f.toFixed(2)} GHz, interface at ${fmt(S.psi, 1)}° to M. Incident wave: ${I.cont} contour, ${kind(I)} `
    + `(cos = ${fmt(I.cos, 2)}), k = (${fmt(I.k[0])}, ${fmt(I.k[1])}) rad/µm, |k| = ${fmt(I.kabs)} (λ = ${(2*Math.PI/I.kabs*1e3).toFixed(0)} nm), `
    + `k at ${fmt(I.kAngle)}° from the normal, beam ${fmt(I.beam)}°, |v_g| = ${I.v.toFixed(3)} km/s.`;
  if (I.otherSide) warn.push("The group velocity of this wave points to the other side, so it is taken as incident from that side (normal reversed); k stays as chosen.");
  if (I.grazing) warn.push("v_g is almost parallel to the interface: grazing wave.");
  $("warn").textContent = warn.join(" ");
  tb.innerHTML = waveRow(I, "i") + res.reflected.map(w => waveRow(w, w.name)).join("")
    + (S.trans ? res.transmitted.map(w => waveRow(w, w.name)).join("") : "");
  rays();
}
function renderSaved() {
  $("saved").innerHTML = S.saved.map(() => "<li></li>").join("");
  [...$("saved").children].forEach((li, i) => { li.textContent = S.saved[i]; });
}

// ---------- updates
function syncInputs() {
  $("model").value = S.model; $("d").value = S.d; $("Q").value = S.Q; $("B").value = S.B; $("K").value = S.K;
  $("fr").value = S.f; $("f").value = S.f; $("fval").textContent = S.f.toFixed(2);
  $("ar").value = S.psi; $("psi").value = S.psi; $("aval").textContent = fmt(S.psi, 1);
  $("shade").checked = S.shade; $("trans").checked = S.trans;
  $("par").classList.toggle("on", S.psi % 180 === 0); $("perp").classList.toggle("on", S.psi % 180 === 90);
  $("vM").classList.toggle("on", S.view !== "I"); $("vI").classList.toggle("on", S.view === "I");
  if (res) { $("kix").value = fmt(res.incident.k[0], 2); $("kiy").value = fmt(res.incident.k[1], 2); }
}
function refresh() { buildContour(); solve(); syncInputs(); render(); draw(); save(); }
function update() { solve(); syncInputs(); render(); draw(); save(); }
function setF(v) { if (isFinite(v)) { S.f = Math.round(v*1000)/1000; refresh(); } }
function setPsi(v) { if (isFinite(v)) { S.psi = Math.max(0, Math.min(180, v)); update(); } }

$("model").addEventListener("change", e => {
  S.model = e.target.value; buildModel();
  S.f = S.model === "fem" ? 9 : Math.round((G.lo + 0.15*(G.hi - G.lo))*100)/100;
  buildContour(); S.ki = defaultIncident(); refresh();
});
for (const id of ["d", "Q", "B", "K"]) $(id).addEventListener("change", e => {
  const v = parseFloat(e.target.value); if (!isFinite(v)) return;
  S[id] = v; buildModel(); refresh();
});
$("fr").addEventListener("input", e => setF(parseFloat(e.target.value)));
$("f").addEventListener("change", e => setF(parseFloat(e.target.value)));
$("ar").addEventListener("input", e => setPsi(parseFloat(e.target.value)));
$("psi").addEventListener("change", e => setPsi(parseFloat(e.target.value)));
$("par").addEventListener("click", () => setPsi(0));
$("perp").addEventListener("click", () => setPsi(90));
$("vM").addEventListener("click", () => { S.view = "M"; syncInputs(); draw(); save(); });
$("vI").addEventListener("click", () => { S.view = "I"; syncInputs(); draw(); save(); });
$("shade").addEventListener("change", e => { S.shade = e.target.checked; draw(); save(); });
$("trans").addEventListener("change", e => { S.trans = e.target.checked; render(); draw(); save(); });
$("setk").addEventListener("click", () => {
  const x = parseFloat($("kix").value), y = parseFloat($("kiy").value);
  if (isFinite(x) && isFinite(y)) { S.ki = [x, y]; update(); }
});
const PRESETS = {A0: {psi: 0, ki: [0, -131.9]}, A: {psi: 90, ki: [129.6, 0]}, B: {psi: 0, ki: [94.0, -76.6]}, C: {psi: 0, ki: [60.8, 55.5]}};
$("preset").addEventListener("change", e => {
  const p = PRESETS[e.target.value]; if (!p) return;
  S.model = "fem"; S.f = 9; S.psi = p.psi; S.ki = p.ki.slice();
  buildModel(); refresh(); e.target.value = "";
});

function kAt(ev) {
  const r = cv.getBoundingClientRect(), V = view();
  return [...V.inv(ev.clientX - r.left, ev.clientY - r.top), V.sc];
}
cv.addEventListener("pointermove", ev => {
  const [x, y, sc] = kAt(ev), s = snap(M, segs, x, y, S.f);
  if (s && s.dist*sc < 14) {
    hover = s.k;
    const [vx, vy] = vg(M, ...s.k), kk = Math.hypot(...s.k), c = cosKV(M, ...s.k);
    $("hover").textContent = `k = (${fmt(s.k[0])}, ${fmt(s.k[1])}) rad/µm, |k| = ${fmt(kk)} (λ = ${(2*Math.PI/kk*1e3).toFixed(0)} nm), `
      + `cos(k, v_g) = ${fmt(c, 2)} (${c < 0 ? "backward" : "forward"}), |v_g| = ${Math.hypot(vx, vy).toFixed(3)} km/s, ${contourName(M, ...s.k, S.f)} contour`;
  } else hover = null;
  draw();
});
cv.addEventListener("pointerleave", () => { hover = null; draw(); });
cv.addEventListener("click", ev => {
  const [x, y, sc] = kAt(ev), s = snap(M, segs, x, y, S.f);
  if (!s || s.dist*sc > 24) { $("warn").textContent = "Click closer to a contour."; return; }
  S.ki = s.k; update();
});

let msgT;
function msg(s) { $("copied").textContent = s; clearTimeout(msgT); msgT = setTimeout(() => $("copied").textContent = "", 2500); }
async function copy(text) {
  try { await navigator.clipboard.writeText(text); msg("Copied."); }
  catch (e) { msg("The browser did not allow copying; the text is in the list below."); }
}
$("copy").addEventListener("click", () => { if (res) copy(describe()); });
$("add").addEventListener("click", () => { if (!res) return; S.saved.push(describe()); renderSaved(); save(); msg("Added to the list."); });
$("copyAll").addEventListener("click", () => {
  if (S.saved.length) copy("Incident waves:\n" + S.saved.map((s, i) => `${i + 1}. ${s}`).join("\n"));
});
$("clear").addEventListener("click", () => { S.saved = []; renderSaved(); save(); });
addEventListener("claude:export", e => e.detail.setRows("#saved", S.saved.map((s, i) => ({"no.": String(i + 1), "incident wave and result": s}))));

const ro = new ResizeObserver(draw); ro.observe(cv);
const themeObs = new MutationObserver(() => { palette(); buildContour(); draw(); rays(); });
themeObs.observe(document.documentElement, {attributes: true, attributeFilter: ["data-theme"]});
matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => { palette(); buildContour(); draw(); rays(); });

function start(data) {
  let st = data && data.S;
  if (!st) { try { st = JSON.parse(localStorage.getItem("ifc-tool-v1")); } catch (e) { st = null; } }
  if (st && typeof st === "object") S = Object.assign(structuredClone(DEF), st);
  if (!Array.isArray(S.saved)) S.saved = [];
  palette(); buildModel();
  refresh(); renderSaved();
}
window.claude?.hot?.snapshot?.(() => ({S}));
window.claude?.hot?.ready ? window.claude.hot.ready(start) : start(window.claude?.hot?.data ?? {});
}
