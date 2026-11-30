// φ-lattice reference engine. Reversible double-precision U(1) mean-field
// transport; no Coulomb potential is directly inserted. Browser/Node module.
// The edge schedule is twelve disjoint 6D-axis/parity matchings, suitable
// for a future one-workgroup-per-edge WebGPU implementation.

export const PHI = (1 + Math.sqrt(5)) / 2;
export const WINDOW = 1.5;
export const D_PHI = 0.624;
export const RHO_PHI = 4 * Math.PI * WINDOW ** 3 / 3;
export const GREEN_AMPLITUDE = 1 / (4 * Math.PI * RHO_PHI * D_PHI);
export const PHYSICAL_RADIUS = 3.2;

const norm = Math.sqrt(2 * (1 + PHI * PHI));
const BASIS = [
  [0, 1, PHI], [0, 1, -PHI], [1, PHI, 0],
  [1, -PHI, 0], [PHI, 0, 1], [PHI, 0, -1]
].map(v => v.map(c => c / norm));

const key = n => n.join(',');

export function buildLattice(radius, window = WINDOW) {
  const accepted = [];
  const r2 = radius * radius;
  const w2 = window * window;
  const normMax = r2 + w2;
  const n = new Int16Array(6);
  function enumerate(axis, normSquared, x, y, z) {
    if (axis === 6) {
      const physical2 = x * x + y * y + z * z;
      if (physical2 <= r2 + 1e-10 && normSquared - physical2 <= w2 + 1e-10) {
        accepted.push({n: Array.from(n), x, y, z, degree: 0});
      }
      return;
    }
    const remaining = Math.max(0, normMax - normSquared);
    const bound = Math.floor(Math.sqrt(remaining + 1e-10));
    const [dx, dy, dz] = BASIS[axis];
    for (let value = -bound; value <= bound; value++) {
      n[axis] = value;
      enumerate(axis + 1, normSquared + value * value,
                x + value * dx, y + value * dy, z + value * dz);
    }
  }
  enumerate(0, 0, 0, 0, 0);
  accepted.sort((a, b) => {
    for (let k = 0; k < 6; k++) if (a.n[k] !== b.n[k]) return a.n[k] - b.n[k];
    return 0;
  });
  const addresses = new Map(accepted.map((v, i) => [key(v.n), i]));
  const edges = [];
  const edgeLookup = new Map();
  const matchings = Array.from({length: 12}, () => []);
  for (let i = 0; i < accepted.length; i++) {
    const source = accepted[i].n;
    for (let axis = 0; axis < 6; axis++) {
      const next = source.slice();
      next[axis]++;
      const j = addresses.get(key(next));
      if (j === undefined) continue;
      const u = Math.min(i, j), v = Math.max(i, j);
      const edge = edges.length;
      edges.push({u, v, axis});
      edgeLookup.set(`${u},${v}`, edge);
      accepted[u].degree++;
      accepted[v].degree++;
      matchings[2 * axis + (source[axis] & 1)].push(edge);
    }
  }
  const edgeWithSign = (u, v) => {
    const index = edgeLookup.get(`${Math.min(u, v)},${Math.max(u, v)}`);
    if (index === undefined) throw Error('Missing oriented boundary edge');
    return [index, u < v ? 1 : -1];
  };
  const faces = [];
  for (let i = 0; i < accepted.length; i++) {
    const source = accepted[i].n;
    for (let a = 0; a < 6; a++) {
      const na = source.slice(); na[a]++;
      const ia = addresses.get(key(na));
      if (ia === undefined) continue;
      for (let b = a + 1; b < 6; b++) {
        const nb = source.slice(); nb[b]++;
        const ib = addresses.get(key(nb));
        if (ib === undefined) continue;
        const nab = na.slice(); nab[b]++;
        const iab = addresses.get(key(nab));
        if (iab === undefined) continue;
        const path = [i, ia, iab, ib, i];
        const entries = [];
        for (let k = 0; k < 4; k++) entries.push(...edgeWithSign(path[k], path[k + 1]));
        faces.push(entries);
      }
    }
  }
  let covered = 0;
  for (let m = 0; m < 12; m++) {
    const seen = new Set();
    for (const edge of matchings[m]) {
      const {u, v} = edges[edge];
      if (seen.has(u) || seen.has(v)) throw Error('Matching has conflicting writes');
      seen.add(u); seen.add(v); covered++;
    }
  }
  if (covered !== edges.length) throw Error('Edge schedule incomplete');
  const origin = accepted.findIndex(v => v.n.every(x => x === 0));
  if (origin < 0) throw Error('No origin vertex');
  return {radius, window, vertices: accepted, edges, faces, matchings, origin};
}

function zeroState(N, M) {
  return {
    pr: new Float64Array(N), pi: new Float64Array(N),
    er: new Float64Array(N), ei: new Float64Array(N),
    A: new Float64Array(M), E: new Float64Array(M)
  };
}

function copyState(s) {
  return Object.fromEntries(Object.entries(s).map(([k, a]) => [k, a.slice()]));
}

export function solveMinimumFlux(graph, charge) {
  const N = graph.vertices.length, origin = graph.origin;
  const b = charge.slice(); b[origin] = 0;
  const x = new Float64Array(N);
  const r = b.slice(), z = new Float64Array(N), p = new Float64Array(N), Ap = new Float64Array(N);
  let rz = 0, b2 = 0;
  for (let i = 0; i < N; i++) {
    z[i] = r[i] / Math.max(1, graph.vertices[i].degree);
    p[i] = z[i]; rz += r[i] * z[i]; b2 += b[i] * b[i];
  }
  let residual = Math.sqrt(b2), iterations = 0;
  for (; iterations < 1800 && residual > 1e-11 * Math.sqrt(b2); iterations++) {
    for (let i = 0; i < N; i++) Ap[i] = graph.vertices[i].degree * p[i];
    for (const {u, v} of graph.edges) { Ap[u] -= p[v]; Ap[v] -= p[u]; }
    Ap[origin] = 0;
    let pAp = 0;
    for (let i = 0; i < N; i++) pAp += p[i] * Ap[i];
    if (!Number.isFinite(pAp) || pAp <= 0) throw Error('Flux solver lost positive definiteness');
    const alpha = rz / pAp;
    let rr = 0, newRz = 0;
    for (let i = 0; i < N; i++) {
      x[i] += alpha * p[i];
      r[i] -= alpha * Ap[i];
      z[i] = r[i] / Math.max(1, graph.vertices[i].degree);
      rr += r[i] * r[i]; newRz += r[i] * z[i];
    }
    residual = Math.sqrt(rr);
    const beta = newRz / rz;
    for (let i = 0; i < N; i++) p[i] = z[i] + beta * p[i];
    p[origin] = 0;
    rz = newRz;
  }
  const E = new Float64Array(graph.edges.length);
  for (let k = 0; k < graph.edges.length; k++) {
    const {u, v} = graph.edges[k]; E[k] = x[u] - x[v];
  }
  return {E, iterations, residual};
}

export class PhiTransportLab {
  constructor(radius = 2.4, {
    sigma = 0.6, massRatio = 25, lightSpeed = 1,
    physicalRadius = PHYSICAL_RADIUS,
    protonCenter = [0, 0, 0],
    electronCenter = [0, -0.63 * physicalRadius, 0]
  } = {}) {
    this.graph = buildLattice(radius);
    this.sigma = sigma;
    this.massRatio = massRatio;
    this.lightSpeed = lightSpeed;
    this.physicalRadius = physicalRadius;
    this.scale = physicalRadius / radius;
    this.alpha = 1 / (GREEN_AMPLITUDE * this.scale);
    this.beta = lightSpeed ** 2 * GREEN_AMPLITUDE / this.scale;
    this.te = 1 / (2 * D_PHI * this.scale * this.scale);
    this.tp = this.te / massRatio;
    this.dt = 0.02 * Math.min(1, this.scale * this.scale);
    this.tick = 0;
    const N = this.graph.vertices.length, M = this.graph.edges.length;
    this.coupled = zeroState(N, M);
    this.free = zeroState(N, M);
    let pn = 0, en = 0;
    for (let i = 0; i < N; i++) {
      const v = this.graph.vertices[i], x = v.x * this.scale,
            y = v.y * this.scale, z = v.z * this.scale;
      const p = Math.exp(-((x-protonCenter[0])**2 + (y-protonCenter[1])**2 + (z-protonCenter[2])**2) / (4 * sigma * sigma));
      const e = Math.exp(-((x-electronCenter[0])**2 + (y-electronCenter[1])**2 + (z-electronCenter[2])**2) / (4 * sigma * sigma));
      this.coupled.pr[i] = this.free.pr[i] = p;
      this.coupled.er[i] = this.free.er[i] = e;
      pn += p*p; en += e*e;
    }
    for (let i = 0; i < N; i++) {
      this.coupled.pr[i] = this.free.pr[i] /= Math.sqrt(pn);
      this.coupled.er[i] = this.free.er[i] /= Math.sqrt(en);
    }
    const rho = new Float64Array(N);
    for (let i = 0; i < N; i++) rho[i] = this.coupled.pr[i]**2 - this.coupled.er[i]**2;
    const field = solveMinimumFlux(this.graph, rho);
    this.coupled.E.set(field.E);
    this.initialSolver = {iterations: field.iterations, residual: field.residual};
    this.initial = {coupled: copyState(this.coupled), free: copyState(this.free)};
    this.initialEnergy = this.energy(this.coupled, true).total;
    this.initialFreeEnergy = this.energy(this.free, false).total;
    this.lastAudit = null;
  }

  clone() {
    return {coupled: copyState(this.coupled), free: copyState(this.free), tick: this.tick};
  }

  restore(snapshot) {
    this.coupled = copyState(snapshot.coupled);
    this.free = copyState(snapshot.free);
    this.tick = snapshot.tick;
  }

  reset() {
    this.coupled = copyState(this.initial.coupled);
    this.free = copyState(this.initial.free);
    this.tick = 0;
    this.lastAudit = null;
  }

  electricGate(s, h) {
    for (let k = 0; k < s.A.length; k++) s.A[k] += h * this.alpha * s.E[k];
  }

  magneticGate(s, h) {
    if (this.beta === 0) return;
    for (const f of this.graph.faces) {
      const theta = f[1]*s.A[f[0]] + f[3]*s.A[f[2]] +
                    f[5]*s.A[f[4]] + f[7]*s.A[f[6]];
      const kick = h * this.beta * Math.sin(theta);
      for (let k = 0; k < 8; k += 2) s.E[f[k]] -= f[k + 1] * kick;
    }
  }

  onsiteGate(s, h) {
    const rotations = [this.tp, this.te].map(t => {
      const cos = new Float64Array(13), sin = new Float64Array(13);
      for (let d = 0; d <= 12; d++) {
        cos[d] = Math.cos(t*d*h); sin[d] = Math.sin(t*d*h);
      }
      return {cos, sin};
    });
    const species = [[s.pr, s.pi], [s.er, s.ei]];
    for (let type = 0; type < 2; type++) {
      const [re, im] = species[type], {cos, sin} = rotations[type];
      for (let i = 0; i < re.length; i++) {
        const d = this.graph.vertices[i].degree, cr = cos[d], si = sin[d];
        const a = re[i], b = im[i];
        re[i] = cr*a + si*b; im[i] = cr*b - si*a;
      }
    }
  }

  matchingGate(s, group, type, h, charged) {
    const q = charged ? (type === 0 ? 1 : -1) : 0;
    const [re, im] = type === 0 ? [s.pr, s.pi] : [s.er, s.ei];
    const t = type === 0 ? this.tp : this.te;
    const c = Math.cos(t*h), si = Math.sin(t*h);
    for (const k of this.graph.matchings[group]) {
      const {u, v} = this.graph.edges[k];
      const ar = re[u], ai = im[u], br = re[v], bi = im[v];
      const ca = q ? Math.cos(s.A[k]) : 1;
      const sa = q ? q * Math.sin(s.A[k]) : 0;
      const ubr = ca*br - sa*bi, ubi = ca*bi + sa*br;
      const uar = ca*ar + sa*ai, uai = ca*ai - sa*ar;
      const naR = c*ar - si*ubi, naI = c*ai + si*ubr;
      const nbR = c*br - si*uai, nbI = c*bi + si*uar;
      re[u] = naR; im[u] = naI;
      re[v] = nbR; im[v] = nbI;
      if (q) s.E[k] += q*(naR*naR + naI*naI - ar*ar - ai*ai);
    }
  }

  stepOne(s, dt, charged) {
    const h = dt/2;
    if (charged) { this.electricGate(s, h); this.magneticGate(s, h); }
    this.onsiteGate(s, h);
    for (let group = 0; group < 12; group++) {
      this.matchingGate(s, group, 0, h, charged);
      this.matchingGate(s, group, 1, h, charged);
    }
    for (let group = 11; group >= 0; group--) {
      this.matchingGate(s, group, 1, h, charged);
      this.matchingGate(s, group, 0, h, charged);
    }
    this.onsiteGate(s, h);
    if (charged) { this.magneticGate(s, h); this.electricGate(s, h); }
  }

  step(direction = 1) {
    const dt = Math.sign(direction) * this.dt;
    if (!dt) return;
    this.stepOne(this.coupled, dt, true);
    this.stepOne(this.free, dt, false);
    this.tick += Math.sign(direction);
  }

  observables(s) {
    const N = s.pr.length, scale = this.scale;
    let normP = 0, normE = 0, p2 = 0, e2 = 0;
    let px = 0, py = 0, pz = 0, ex = 0, ey = 0, ez = 0;
    let peakP = 0, peakE = 0;
    for (let i = 0; i < N; i++) {
      const v = this.graph.vertices[i], x = v.x*scale, y = v.y*scale, z = v.z*scale;
      const np = s.pr[i]**2+s.pi[i]**2, ne = s.er[i]**2+s.ei[i]**2;
      normP += np; normE += ne;
      const rr = x*x+y*y+z*z;
      p2 += np*rr; e2 += ne*rr;
      px += np*x; py += np*y; pz += np*z;
      ex += ne*x; ey += ne*y; ez += ne*z;
      peakP = Math.max(peakP, np); peakE = Math.max(peakE, ne);
    }
    const rms2 = Math.max(0, p2 + e2 - 2*(px*ex + py*ey + pz*ez));
    return {rms: Math.sqrt(rms2), normError: Math.max(Math.abs(normP-1),Math.abs(normE-1)),
            centerP:[px,py,pz],centerE:[ex,ey,ez],peakP,peakE};
  }

  energy(s, charged) {
    let kinetic = 0, electric = 0, magnetic = 0;
    for (let k = 0; k < this.graph.edges.length; k++) {
      const {u, v} = this.graph.edges[k];
      const angle = charged ? s.A[k] : 0;
      const ca = Math.cos(angle), sa = Math.sin(angle);
      const pdr = s.pr[u] - (ca*s.pr[v] - sa*s.pi[v]);
      const pdi = s.pi[u] - (ca*s.pi[v] + sa*s.pr[v]);
      const edr = s.er[u] - (ca*s.er[v] + sa*s.ei[v]);
      const edi = s.ei[u] - (ca*s.ei[v] - sa*s.er[v]);
      kinetic += this.tp*(pdr*pdr + pdi*pdi) + this.te*(edr*edr + edi*edi);
      if (charged) electric += s.E[k]*s.E[k];
    }
    if (charged) {
      electric *= this.alpha/2;
      for (const f of this.graph.faces) {
        const theta = f[1]*s.A[f[0]] + f[3]*s.A[f[2]] +
                      f[5]*s.A[f[4]] + f[7]*s.A[f[6]];
        magnetic += this.beta*(1-Math.cos(theta));
      }
    }
    return {total:kinetic+electric+magnetic, kinetic, electric, magnetic};
  }

  gaussError(s) {
    const divergence = new Float64Array(this.graph.vertices.length);
    for (let k = 0; k < this.graph.edges.length; k++) {
      const {u, v} = this.graph.edges[k];
      divergence[u] += s.E[k]; divergence[v] -= s.E[k];
    }
    let maximum = 0;
    for (let i = 0; i < divergence.length; i++) {
      const rho = s.pr[i]**2+s.pi[i]**2-s.er[i]**2-s.ei[i]**2;
      maximum = Math.max(maximum, Math.abs(divergence[i]-rho));
    }
    return maximum;
  }

  diagnostics() {
    const c = this.observables(this.coupled), f = this.observables(this.free);
    const H = this.energy(this.coupled, true), H0 = this.energy(this.free, false);
    return {
      time:this.tick*this.dt, tick:this.tick, sites:this.graph.vertices.length,
      links:this.graph.edges.length, rhombi:this.graph.faces.length,
      pairRmsCoupled:c.rms, pairRmsFree:f.rms, pairShift:c.rms-f.rms,
      gauss:this.gaussError(this.coupled), norms:Math.max(c.normError,f.normError),
      energyDrift:(H.total-this.initialEnergy)/Math.max(1,Math.abs(this.initialEnergy)),
      freeEnergyDrift:(H0.total-this.initialFreeEnergy)/Math.max(1,Math.abs(this.initialFreeEnergy)),
      energy:H, solver:this.initialSolver, audit:this.lastAudit,
      coupledObservables:c, freeObservables:f
    };
  }

  audit(steps = 8) {
    const snapshot = this.clone();
    for (let i = 0; i < steps; i++) this.step(+1);
    for (let i = 0; i < steps; i++) this.step(-1);
    let maximum = 0;
    for (const [before, after] of [[snapshot.coupled,this.coupled],[snapshot.free,this.free]]) {
      for (const k of Object.keys(before)) {
        for (let i = 0; i < before[k].length; i++) {
          maximum = Math.max(maximum, Math.abs(before[k][i]-after[k][i]));
        }
      }
    }
    this.lastAudit = {steps, maximum};
    return this.lastAudit;
  }
}
