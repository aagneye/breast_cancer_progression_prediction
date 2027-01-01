// Information-ceiling calculations for a survival ranking task.
// Pure simulation on synthetic data: no project data is read.
'use strict';

// ---------- RNG ----------
function mulberry32(a) {
  return function () {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
let rnd = mulberry32(20270101);
function unif(a, b) { return a + (b - a) * rnd(); }
function norm() {
  let u = 0, v = 0;
  while (u === 0) u = rnd();
  while (v === 0) v = rnd();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}
function expo() { let u = 0; while (u === 0) u = rnd(); return -Math.log(u); }

// ---------- Part A: theoretical C for a normal prognostic index under proportional hazards ----------
// P(T_i < T_j | eta_i, eta_j) = 1/(1+exp(-(eta_i-eta_j))) under PH, any baseline hazard, no censoring.
// C = E[ logistic(|D|) ],  D ~ N(0, 2 sigma^2)
function cTheory(sigma) {
  const s = Math.sqrt(2) * sigma;
  if (s === 0) return 0.5;
  const N = 20000, lim = 10 * s, h = (2 * lim) / N;
  let acc = 0;
  for (let i = 0; i <= N; i++) {
    const d = -lim + i * h;
    const w = (i === 0 || i === N) ? 0.5 : 1;
    const phi = Math.exp(-0.5 * (d / s) * (d / s)) / (s * Math.sqrt(2 * Math.PI));
    acc += w * phi * (1 / (1 + Math.exp(-Math.abs(d))));
  }
  return acc * h;
}
function sigmaForC(c) {
  let lo = 0, hi = 6;
  for (let k = 0; k < 60; k++) { const m = (lo + hi) / 2; if (cTheory(m) < c) lo = m; else hi = m; }
  return (lo + hi) / 2;
}
console.log('=== Part A: C-index implied by a normal prognostic index (PH, no censoring) ===');
console.log('HR per SD | sigma(log-HR SD) | C | Royston D=sigma*sqrt(8/pi) | HR upper vs lower half=exp(D)');
for (const hr of [1.2, 1.3, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0]) {
  const s = Math.log(hr), D = s * Math.sqrt(8 / Math.PI);
  console.log(`${hr.toFixed(2)} | ${s.toFixed(3)} | ${cTheory(s).toFixed(3)} | ${D.toFixed(2)} | ${Math.exp(D).toFixed(2)}`);
}
console.log('Inverse: target C -> sigma, HR per SD, HR upper vs lower half, HR top third vs bottom third (approx exp(2*1.091*sigma))');
const sigC = {};
for (const c of [0.58, 0.60, 0.62, 0.65, 0.68, 0.70, 0.72, 0.74, 0.75, 0.76, 0.80, 0.85]) {
  const s = sigmaForC(c); sigC[c] = s;
  const D = s * Math.sqrt(8 / Math.PI);
  console.log(`C=${c.toFixed(2)} | sigma=${s.toFixed(3)} | HR/SD=${Math.exp(s).toFixed(2)} | exp(D)=${Math.exp(D).toFixed(2)} | thirds=${Math.exp(2 * 1.091 * s).toFixed(1)} | PI variance=${(s * s).toFixed(3)}`);
}

// ---------- Part A2: gain from adding an independent binary predictor to a model already at C0 ----------
console.log('\n=== Part A2: C for single binary factor, and gain when added (independent) to a model at C=0.65 ===');
console.log('factor | prevalence | HR | C alone = 0.5 + p(1-p)(HR-1)/(HR+1) | variance added p(1-p)ln(HR)^2 | C after adding to 0.65 base (normal approx) | gain');
const base = sigC[0.65];
const facs = [
  ['liver metastases', 0.20, 2.2], ['liver metastases (low est.)', 0.15, 1.8],
  ['LDH elevated', 0.25, 2.0], ['LDH elevated (high est.)', 0.25, 2.6],
  ['PR low/negative', 0.25, 1.3], ['Ki-67 high', 0.35, 1.4],
  ['primary endocrine resistance', 0.12, 2.3], ['TFI <=12 months', 0.20, 1.6],
  ['prior line for advanced disease', 0.20, 1.8], ['>=3 metastatic sites', 0.25, 1.32],
  ['grade 3', 0.25, 1.3], ['ECOG >=1', 0.40, 1.4], ['de novo', 0.35, 0.81],
  ['non-visceral', 0.45, 0.82], ['fulvestrant partner', 0.15, 1.13],
  ['early ctDNA non-clearance (illustrative)', 0.30, 2.5],
  ['no early tumour response (illustrative)', 0.50, 1.8],
];
for (const [name, p, hr] of facs) {
  const h = hr >= 1 ? hr : 1 / hr;
  const cAlone = 0.5 + p * (1 - p) * (h - 1) / (h + 1);
  const v = p * (1 - p) * Math.log(h) ** 2;
  const cNew = cTheory(Math.sqrt(base * base + v));
  console.log(`${name} | ${p} | ${hr} | ${cAlone.toFixed(3)} | ${v.toFixed(3)} | ${cNew.toFixed(3)} | +${(cNew - 0.65).toFixed(3)}`);
}

// ---------- Harrell's C ----------
function harrellC(time, event, score) {
  const n = time.length;
  const idx = Array.from({ length: n }, (_, i) => i).sort((a, b) => time[a] - time[b]);
  let conc = 0, comp = 0;
  for (let a = 0; a < n; a++) {
    const i = idx[a];
    if (!event[i]) continue;
    const ti = time[i], si = score[i];
    for (let b = a + 1; b < n; b++) {
      const j = idx[b];
      if (time[j] === ti) continue; // tied times: skip
      comp++;
      if (si > score[j]) conc++; else if (si === score[j]) conc += 0.5;
    }
  }
  return { c: conc / comp, comp };
}

// ---------- Part B: effect of outcome noise on the ORACLE C (score = true prognostic index) ----------
const L = 99 / 30.4375; // landmark in months
function trueTime(eta, k, m0) { // Weibull PH, baseline median m0 months
  const lam = Math.pow(Math.log(2), 1 / k) / m0;
  return Math.pow(expo() / Math.exp(eta), 1 / k) / lam;
}
function nextVisitSched(T, gap, jit) { // scheduled scans every `gap` months +- jitter; returns first scan >= T
  let m = Math.max(1, Math.ceil((T - jit) / gap));
  for (;;) { const v = m * gap + unif(-jit, jit); if (v >= T) return { v, m }; m++; }
}
function observe(T, sc) {
  let obs = T;
  if (sc.type === 'clean') obs = T;
  else if (sc.type === 'sched') {
    // detection at first scheduled scan at/after true progression, with per-scan sensitivity
    let r = nextVisitSched(T, sc.gap, sc.jit); obs = r.v; let m = r.m;
    while (rnd() > (sc.sens ?? 1)) { m++; obs = m * sc.gap + unif(-sc.jit, sc.jit); }
  } else if (sc.type === 'irreg') {
    // symptomatic fraction detected quickly; the rest at the next irregular visit
    if (rnd() < (sc.sympt ?? 0)) obs = T + unif(0, 1);
    else {
      let v = 0;
      while (v < T) v += Math.exp(Math.log(sc.med) + sc.lsd * norm());
      while (rnd() > (sc.sens ?? 1)) v += Math.exp(Math.log(sc.med) + sc.lsd * norm());
      obs = v;
    }
  } else if (sc.type === 'lognoise') obs = T * Math.exp(sc.tau * norm());
  if (sc.fp) { // spurious "progression" (e.g. switch for another reason coded as progression)
    const rate = -Math.log(1 - sc.fp) / 36; // fp = P(spurious event within 36 months)
    const sp = expo() / rate; if (sp < obs) obs = sp;
  }
  return obs;
}
function simulate(sigma, k, sc, n) {
  const time = [], event = [], score = [];
  let nAll = 0;
  while (time.length < n) {
    nAll++;
    const eta = sigma * norm();
    const T = trueTime(eta, k, 30);
    const obs = observe(T, sc);
    let F = unif(18, 66);               // administrative follow-up from treatment start
    const drop = expo() / 0.004;        // light random dropout
    if (drop < F) F = drop;
    const x = Math.min(obs, F);
    if (x <= L) continue;               // must be progression-free and under follow-up at the landmark
    time.push(x - L); event.push(obs <= F ? 1 : 0); score.push(eta);
  }
  const r = harrellC(time, event, score);
  return { c: r.c, ev: event.reduce((a, b) => a + b, 0) / n, kept: n / nAll };
}
const scenarios = [
  ['clean exact dates', { type: 'clean' }],
  ['trial: scans every 12 wk (+-1 wk), sens 1.0', { type: 'sched', gap: 2.76, jit: 0.23 }],
  ['trial: scans every 12 wk, sens 0.9', { type: 'sched', gap: 2.76, jit: 0.23, sens: 0.9 }],
  ['registry: irregular visits (median gap 4 mo, log-SD 0.5), sens 1.0', { type: 'irreg', med: 4, lsd: 0.5 }],
  ['registry: irregular, 40% symptomatic caught <1 mo', { type: 'irreg', med: 4, lsd: 0.5, sympt: 0.4 }],
  ['registry: irregular, sens 0.7', { type: 'irreg', med: 4, lsd: 0.5, sens: 0.7 }],
  ['registry: irregular, sens 0.7, 10% spurious events/36 mo', { type: 'irreg', med: 4, lsd: 0.5, sens: 0.7, fp: 0.10 }],
  ['registry: irregular, sens 0.7, 20% spurious events/36 mo', { type: 'irreg', med: 4, lsd: 0.5, sens: 0.7, fp: 0.20 }],
  ['registry: irregular, sens 0.5, 30% spurious events/36 mo', { type: 'irreg', med: 4, lsd: 0.5, sens: 0.5, fp: 0.30 }],
  ['multiplicative date error, log-SD 0.3', { type: 'lognoise', tau: 0.3 }],
  ['multiplicative date error, log-SD 0.5', { type: 'lognoise', tau: 0.5 }],
  ['multiplicative date error, log-SD 0.8', { type: 'lognoise', tau: 0.8 }],
  ['multiplicative date error, log-SD 1.2', { type: 'lognoise', tau: 1.2 }],
  ['clean + 20% spurious events/36 mo only', { type: 'clean', fp: 0.20 }],
  ['clean + 40% spurious events/36 mo only', { type: 'clean', fp: 0.40 }],
];
const N = 9000, REPS = 3;
for (const k of [1.0, 1.4]) {
  for (const cT of [0.75, 0.65]) {
    const sigma = sigC[cT];
    console.log(`\n=== Part B: oracle Harrell C after day-99 landmark; Weibull shape k=${k}; true PI SD=${sigma.toFixed(3)} (theory C ${cT}) ===`);
    let ref = null;
    for (const [name, sc] of scenarios) {
      let c = 0, ev = 0;
      for (let r = 0; r < REPS; r++) { const o = simulate(sigma, k, sc, N); c += o.c / REPS; ev += o.ev / REPS; }
      if (ref === null) ref = c;
      console.log(`${name} | C=${c.toFixed(3)} | change=${(c - ref >= 0 ? '+' : '')}${(c - ref).toFixed(3)} | event frac=${ev.toFixed(2)}`);
    }
  }
}

// ---------- Part C: case-mix heterogeneity (mixing strata with different prognosis) ----------
console.log('\n=== Part C: case-mix. Within-stratum model at C=0.65; add a stratum factor the model also knows ===');
function cMixture(sigmaWithin, comps, M) { // comps: [{p, shift}]
  let acc = 0;
  function draw() {
    let u = rnd(), s = 0;
    for (const c of comps) { u -= c.p; if (u <= 0) { s = c.shift; break; } s = c.shift; }
    return s + sigmaWithin * norm();
  }
  for (let i = 0; i < M; i++) { const d = Math.abs(draw() - draw()); acc += 1 / (1 + Math.exp(-d)); }
  return acc / M;
}
const sw = sigC[0.65];
const mixes = [
  ['homogeneous (one stratum)', [{ p: 1, shift: 0 }]],
  ['2 strata 60/40, HR 1.8 (e.g. first line vs pretreated)', [{ p: 0.6, shift: 0 }, { p: 0.4, shift: Math.log(1.8) }]],
  ['2 strata 60/40, HR 2.5', [{ p: 0.6, shift: 0 }, { p: 0.4, shift: Math.log(2.5) }]],
  ['2 strata 50/50, HR 3.0', [{ p: 0.5, shift: 0 }, { p: 0.5, shift: Math.log(3) }]],
  ['3 strata 40/30/30, HR 1, 2, 4', [{ p: 0.4, shift: 0 }, { p: 0.3, shift: Math.log(2) }, { p: 0.3, shift: Math.log(4) }]],
  ['3 strata 40/30/30, HR 1, 2.5, 6', [{ p: 0.4, shift: 0 }, { p: 0.3, shift: Math.log(2.5) }, { p: 0.3, shift: Math.log(6) }]],
];
for (const [name, comps] of mixes) console.log(`${name} | C=${cMixture(sw, comps, 2000000).toFixed(3)}`);

// ---------- Part D: follow-up length and non-proportional hazards ----------
console.log('\n=== Part D: Harrell C versus follow-up horizon after the landmark (same prognostic index, sigma for C=0.65) ===');
function simHorizon(sigma, horizon, mode, n) {
  const lam = Math.log(2) / 30;
  const time = [], event = [], score = [];
  while (time.length < n) {
    const eta = sigma * norm();
    const E = expo();
    let T;
    if (mode === 'PH') T = E / (lam * Math.exp(eta));
    else { // effect halves after month 12 (decaying effect, as seen for liver/grade in conditional-PFS data)
      const H12 = lam * 12 * Math.exp(eta);
      T = E <= H12 ? E / (lam * Math.exp(eta)) : 12 + (E - H12) / (lam * Math.exp(0.5 * eta));
    }
    if (T <= L) continue;
    const t = T - L;
    if (t <= horizon) { time.push(t); event.push(1); } else { time.push(horizon + 1e-9 * rnd()); event.push(0); }
    score.push(eta);
  }
  return harrellC(time, event, score).c;
}
for (const mode of ['PH', 'decaying effect']) {
  for (const hz of [6, 12, 24, 36, 60, 120]) {
    let c = 0; for (let r = 0; r < REPS; r++) c += simHorizon(sw, hz, mode, N) / REPS;
    console.log(`${mode} | horizon ${hz} mo | C=${c.toFixed(3)}`);
  }
}

// ---------- Part E: what the landmark removes ----------
console.log('\n=== Part E: C from treatment start versus from the day-99 landmark ===');
function simLandmark(sigma, earlyMult, n, fromLandmark) {
  const lam = Math.log(2) / 30;
  const time = [], event = [], score = [];
  while (time.length < n) {
    const eta = sigma * norm();
    const E = expo();
    // hazard multiplier exp(earlyMult*eta) before the landmark, exp(eta) after
    const HL = lam * L * Math.exp(earlyMult * eta);
    const T = E <= HL ? E / (lam * Math.exp(earlyMult * eta)) : L + (E - HL) / (lam * Math.exp(eta));
    const F = unif(18, 66);
    if (fromLandmark) { if (Math.min(T, F) <= L) continue; time.push(Math.min(T, F) - L); }
    else time.push(Math.min(T, F));
    event.push(T <= F ? 1 : 0); score.push(eta);
  }
  return harrellC(time, event, score).c;
}
for (const em of [1, 2, 3]) {
  let a = 0, b = 0;
  for (let r = 0; r < REPS; r++) { a += simLandmark(sw, em, N, false) / REPS; b += simLandmark(sw, em, N, true) / REPS; }
  console.log(`early-phase effect x${em} | C from start=${a.toFixed(3)} | C from landmark=${b.toFixed(3)}`);
}

// ---------- Part F: sampling spread of C in a small test stratum ----------
console.log('\n=== Part F: sampling SD of Harrell C for a small test stratum (true oracle C about 0.70, ~45% events) ===');
function sdC(n, sigma, reps) {
  const v = [];
  for (let r = 0; r < reps; r++) v.push(simulate(sigma, 1.0, { type: 'clean' }, n).c);
  const m = v.reduce((a, b) => a + b, 0) / reps;
  return { m, sd: Math.sqrt(v.reduce((a, b) => a + (b - m) ** 2, 0) / (reps - 1)) };
}
for (const n of [80, 120, 200, 400]) { const o = sdC(n, sigC[0.70], 600); console.log(`n=${n} | mean C=${o.m.toFixed(3)} | SD=${o.sd.toFixed(3)}`); }
