// Core of the IFC phase-matching tool: dispersion models, contours, snapping, phase matching.
// k in rad/um, f in GHz, group velocity in km/s (v = 2 pi df/dk). Frame: kx along M, ky perpendicular to M.
const TAU = 2*Math.PI;

function cr(p0, p1, p2, p3, t) {           // Catmull-Rom
  return 0.5*(2*p1 + (p2 - p0)*t + (2*p0 - 5*p1 + 4*p2 - p3)*t*t + (3*p1 - p0 - 3*p2 + p3)*t*t*t);
}

// FEM surface on a polar grid: f(k, th), th = angle of k from the ky axis (normal to M), 0..pi/2, symmetric in kx, ky
function femModel(grid, nk, nth, dk, label) {
  const dth = (Math.PI/2)/(nth - 1);
  const kmax = (nk - 3)*dk;
  const at = (ik, it) => {
    if (ik < 0) ik = -ik;
    if (it < 0) it = -it;
    if (it > nth - 1) it = 2*(nth - 1) - it;
    return grid[ik*nth + it];
  };
  function f(kx, ky) {
    const k = Math.hypot(kx, ky);
    if (k > kmax) return NaN;
    const th = Math.atan2(Math.abs(kx), Math.abs(ky));
    const u = k/dk, v = th/dth;
    const i = Math.floor(u), j = Math.floor(v), tu = u - i, tv = v - j;
    const row = di => cr(at(i + di, j - 1), at(i + di, j), at(i + di, j + 1), at(i + di, j + 2), tv);
    return cr(row(-1), row(0), row(1), row(2), tu);
  }
  return {f, kmax, label};
}

// thin-film analytic model (thickness-averaged), CoFeB parameters by default; field B in T along M
function thinModel(p) {
  const mu0 = 4e-7*Math.PI, Ms = p.Ms ?? 1344e3, A = p.A ?? 13.6e-12, g = p.gamma ?? 176e9;
  const d = p.d, Q = p.Q, B = p.B;
  const wM = g*mu0*Ms, h = B/(mu0*Ms), l2 = 2*A/(mu0*Ms*Ms);
  const P = kd => { kd = Math.max(Math.abs(kd), 1e-12); return 1 + Math.expm1(-kd)/kd; };
  function f(kx, ky) {
    const k = Math.hypot(kx, ky)*1e6;
    const s2 = k > 0 ? (ky*1e6)**2/(k*k) : 0;
    const P0 = P(k*d);
    const w = wM*wM*(h + l2*k*k + P0*s2)*(h + l2*k*k + 1 - P0 - Q);
    return w > 0 ? Math.sqrt(w)/TAU/1e9 : NaN;
  }
  return {f, kmax: p.kmax ?? 150, label: p.label};
}

function vg(m, kx, ky, h = 0.01) {         // km/s
  return [TAU*(m.f(kx + h, ky) - m.f(kx - h, ky))/(2*h), TAU*(m.f(kx, ky + h) - m.f(kx, ky - h))/(2*h)];
}

// sampled surface on an N x N grid over [-K, K]^2 (computed once per model)
function sampleGrid(m, K, N) {
  const z = new Float64Array(N*N), s = 2*K/(N - 1);
  for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) z[j*N + i] = m.f(-K + i*s, -K + j*s);
  return {z, K, N, s};
}

// marching squares: segments [x1, y1, x2, y2] of the level f0
function contour(G, f0) {
  const {z, K, N, s} = G, out = [];
  const X = i => -K + i*s;
  for (let j = 0; j < N - 1; j++) for (let i = 0; i < N - 1; i++) {
    const a = z[j*N + i] - f0, b = z[j*N + i + 1] - f0, c = z[(j + 1)*N + i + 1] - f0, d = z[(j + 1)*N + i] - f0;
    if (!(isFinite(a) && isFinite(b) && isFinite(c) && isFinite(d))) continue;
    const p = [];
    if ((a < 0) !== (b < 0)) p.push([X(i) + s*a/(a - b), X(j)]);
    if ((b < 0) !== (c < 0)) p.push([X(i + 1), X(j) + s*b/(b - c)]);
    if ((c < 0) !== (d < 0)) p.push([X(i) + s*d/(d - c), X(j + 1)]);
    if ((d < 0) !== (a < 0)) p.push([X(i), X(j) + s*a/(a - d)]);
    if (p.length === 2) out.push([p[0][0], p[0][1], p[1][0], p[1][1]]);
    else if (p.length === 4) {             // saddle: pair by the centre value
      const ctr = (a + b + c + d)/4;
      if ((ctr < 0) === (a < 0)) { out.push([...p[0], ...p[1]]); out.push([...p[2], ...p[3]]); }
      else { out.push([...p[0], ...p[3]]); out.push([...p[1], ...p[2]]); }
    }
  }
  return out;
}

function cosKV(m, kx, ky) {
  const [vx, vy] = vg(m, kx, ky), k = Math.hypot(kx, ky), v = Math.hypot(vx, vy);
  return k > 0 && v > 0 ? (kx*vx + ky*vy)/(k*v) : 0;
}

// Newton projection of a point onto the level f0 along the gradient
function project(m, kx, ky, f0) {
  for (let it = 0; it < 8; it++) {
    const F = m.f(kx, ky) - f0, h = 0.01;
    const gx = (m.f(kx + h, ky) - m.f(kx - h, ky))/(2*h), gy = (m.f(kx, ky + h) - m.f(kx, ky - h))/(2*h);
    const g2 = gx*gx + gy*gy;
    if (!isFinite(F) || !(g2 > 0)) break;
    kx -= F*gx/g2; ky -= F*gy/g2;
    if (Math.abs(F) < 1e-7) break;
  }
  return [kx, ky];
}

function snap(m, segs, px, py, f0) {
  let best = null, bd = Infinity;
  for (const [x1, y1, x2, y2] of segs) {
    const dx = x2 - x1, dy = y2 - y1, L = dx*dx + dy*dy;
    const t = L > 0 ? Math.max(0, Math.min(1, ((px - x1)*dx + (py - y1)*dy)/L)) : 0;
    const qx = x1 + t*dx, qy = y1 + t*dy, d = (qx - px)**2 + (qy - py)**2;
    if (d < bd) { bd = d; best = [qx, qy]; }
  }
  return best ? {k: project(m, best[0], best[1], f0), dist: Math.sqrt(bd)} : null;
}

// position of a point among the crossings of its ray from k = 0: inner if another crossing lies further out
function contourName(m, kx, ky, f0) {
  const k = Math.hypot(kx, ky), ux = kx/k, uy = ky/k, step = 0.1;
  let prev = m.f(ux*(k + 0.3), uy*(k + 0.3)) - f0;
  for (let r = k + 0.3 + step; r <= m.kmax; r += step) {
    const cur = m.f(ux*r, uy*r) - f0;
    if (isFinite(prev) && isFinite(cur) && (prev < 0) !== (cur < 0)) return "inner";
    prev = cur;
  }
  return "outer";
}

// phase matching at an interface along t = (cos psi, sin psi); incidence from the side of n = (-sin psi, cos psi),
// or from the opposite side when the group velocity of the chosen wave points towards +n
function phaseMatch(m, ki, f0, psiDeg) {
  const ps = psiDeg*Math.PI/180, t = [Math.cos(ps), Math.sin(ps)];
  let n = [-Math.sin(ps), Math.cos(ps)];
  const [kx, ky] = project(m, ki[0], ki[1], f0);
  const v = vg(m, kx, ky);
  // the wave keeps the clicked k; if its group velocity points to the +n side, it comes from the -n side
  let otherSide = false;
  if (v[0]*n[0] + v[1]*n[1] > 0) { n = [-n[0], -n[1]]; otherSide = true; }
  const kt = kx*t[0] + ky*t[1], qi = kx*n[0] + ky*n[1];
  const vti = v[0]*t[0] + v[1]*t[1], vni = v[0]*n[0] + v[1]*n[1];
  const sLat = Math.abs(vti) > 1e-9 ? Math.sign(vti) : 1;
  const K = m.kmax, dq = 0.02, roots = [];
  const g = q => m.f(kt*t[0] + q*n[0], kt*t[1] + q*n[1]) - f0;
  let qa = -K, ga = g(qa);
  for (let q = -K + dq; q <= K; q += dq) {
    const gb = g(q);
    if (isFinite(ga) && isFinite(gb) && (ga < 0) !== (gb < 0)) {
      let lo = q - dq, hi = q, glo = ga;
      for (let it = 0; it < 40; it++) {
        const mid = 0.5*(lo + hi), gm = g(mid);
        if ((gm < 0) === (glo < 0)) { lo = mid; glo = gm; } else hi = mid;
      }
      roots.push(0.5*(lo + hi));
    }
    ga = gb;
  }
  const waves = roots.map(q => {
    const k = [kt*t[0] + q*n[0], kt*t[1] + q*n[1]], w = vg(m, k[0], k[1]);
    const wt = w[0]*t[0] + w[1]*t[1], wn = w[0]*n[0] + w[1]*n[1];
    const kk = Math.hypot(k[0], k[1]), vv = Math.hypot(w[0], w[1]);
    return {k, kt, kn: q, vg: w, v: vv, kabs: kk, cos: (k[0]*w[0] + k[1]*w[1])/(kk*vv),
            role: wn > 0 ? "R" : "T", angle: Math.atan2(sLat*wt, Math.abs(wn))*180/Math.PI + 0,
            cont: contourName(m, k[0], k[1], f0)};
  });
  let incW = null;                         // the incident wave itself (continues behind a groove)
  for (const w of waves) if (w.role === "T" && Math.abs(w.kn - qi) < 0.3 && (!incW || Math.abs(w.kn - qi) < Math.abs(incW.kn - qi))) incW = w;
  // names: r1 = specular (k_n -> -k_n of the incident), the other reflected by beam angle; t1 = the incident wave
  // continued; t_n = mirror of r_n where it exists, the rest after them by beam angle
  const R = waves.filter(w => w.role === "R"), T = waves.filter(w => w.role === "T");
  const tol = 0.3;
  const spec = R.find(w => Math.abs(w.kn + qi) < tol);
  const rest = R.filter(w => w !== spec).sort((a, b) => b.angle - a.angle);
  let nr = spec ? 2 : 1;
  if (spec) spec.name = "r1";
  for (const w of rest) w.name = "r" + (nr++);
  const inc = incW;
  if (inc) inc.name = "t1";
  const used = new Set(inc ? [inc] : []);
  for (const r of R) {
    const mt = T.find(w => !used.has(w) && Math.abs(w.kn + r.kn) < tol);
    if (mt && r.name !== "r1") { mt.name = "t" + r.name.slice(1); used.add(mt); }
  }
  let nt = Math.max(1, ...R.map(r => +r.name.slice(1)));
  for (const w of T.filter(w => !used.has(w)).sort((a, b) => b.angle - a.angle)) w.name = "t" + (++nt);
  const incident = {k: [kx, ky], vg: v, kabs: Math.hypot(kx, ky), v: Math.hypot(v[0], v[1]),
    cos: (kx*v[0] + ky*v[1])/(Math.hypot(kx, ky)*Math.hypot(v[0], v[1])), kt, kn: qi,
    kAngle: Math.atan2(Math.abs(kt), Math.abs(qi))*180/Math.PI,
    beam: Math.atan2(Math.abs(vti), Math.abs(vni))*180/Math.PI, cont: contourName(m, kx, ky, f0), otherSide,
    grazing: Math.abs(vni) < 1e-3*Math.hypot(v[0], v[1])};
  return {incident, reflected: R.sort((a, b) => a.name.localeCompare(b.name, undefined, {numeric: true})),
          transmitted: T.sort((a, b) => a.name.localeCompare(b.name, undefined, {numeric: true})), t, n};
}

if (typeof module !== "undefined") module.exports = {femModel, thinModel, vg, sampleGrid, contour, cosKV, project, snap,
  contourName, phaseMatch};
