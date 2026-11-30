// Engine for "Do the numbers add up?" — pure functions, no DOM.
const NC = (() => {
  const EPS = 1e-9;
  function lgamma(z) {
    const g = 7, c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
      -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if (z < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * z))) - lgamma(1 - z);
    z -= 1; let x = c[0];
    for (let i = 1; i < g + 2; i++) x += c[i] / (z + i);
    const t = z + g + 0.5;
    return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
  }
  function betacf(a, b, x) {
    const FPMIN = 1e-300; let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN; d = 1 / d; let h = d;
    for (let m = 1; m <= 300; m++) {
      const m2 = 2 * m; let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; const del = d * c; h *= del; if (Math.abs(del - 1) < 3e-16) break;
    }
    return h;
  }
  // Regularized incomplete beta I_x(a,b)
  function ibeta(x, a, b) {
    if (x <= 0) return 0; if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
  }
  // Upper regularized gamma Q(a,x)
  function gammaQ(a, x) {
    if (x <= 0) return 1;
    if (x < a + 1) { let sum = 1 / a, del = sum, ap = a;
      for (let n = 0; n < 500; n++) { ap++; del *= x / ap; sum += del; if (Math.abs(del) < Math.abs(sum) * 1e-16) break; }
      return 1 - sum * Math.exp(-x + a * Math.log(x) - lgamma(a)); }
    let b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
    for (let i = 1; i < 500; i++) { const an = -i * (i - a); b += 2; d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300;
      c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300; d = 1 / d; const del = d * c; h *= del; if (Math.abs(del - 1) < 1e-16) break; }
    return Math.exp(-x + a * Math.log(x) - lgamma(a)) * h;
  }
  const normSF = z => 0.5 * gammaQ(0.5, z * z / 2) * (z >= 0 ? 1 : -1) + (z >= 0 ? 0 : 1); // P(Z>z)
  // Two-tailed p-values (one-tailed = half for t, z, r)
  const pT = (t, df) => ibeta(df / (df + t * t), df / 2, 0.5);
  const pF = (f, d1, d2) => f <= 0 ? 1 : ibeta(d2 / (d2 + d1 * f), d2 / 2, d1 / 2);
  const pChi = (x, df) => gammaQ(df / 2, x / 2);
  const pZ = z => 2 * normSF(Math.abs(z));
  const pR = (r, df) => Math.abs(r) >= 1 ? 0 : pT(r * Math.sqrt(df / (1 - r * r)), df);

  const decimals = s => { s = String(s).trim(); const i = s.indexOf('.'); return i < 0 ? 0 : s.length - i - 1; };
  const num = s => parseFloat(String(s).replace(/[−–]/g, '-').replace(/^\./, '0.').replace(/^-\./, '-0.'));

  // statcheck-style consistency of a reported test
  function checkTest({ type, df1, df2, stat, rel, p, tails = 2 }) {
    const s = num(stat), d = decimals(stat), half = 0.5 * Math.pow(10, -d);
    const f = x => {
      let v;
      if (type === 't') v = pT(x, df1); else if (type === 'F') v = pF(x, df1, df2);
      else if (type === 'chi2') v = pChi(x, df1); else if (type === 'z') v = pZ(x); else if (type === 'r') v = pR(x, df1);
      if (tails === 1 && type !== 'F' && type !== 'chi2') v /= 2; return v;
    };
    const a = Math.abs(s), lo = Math.max(0, a - half), hi = a + half;
    const pc = f(a), pMax = f(lo), pMin = f(hi);
    const pr = num(p), pd = Math.max(decimals(p), 1), ph = 0.5 * Math.pow(10, -pd);
    let ok;
    if (rel === '<' || rel === '≤') ok = pMin < pr + EPS;
    else if (rel === '>' || rel === '≥') ok = pMax > pr - EPS;
    else ok = pMax >= pr - ph - EPS && pMin <= pr + ph + EPS;
    let decisionError = false;
    if (!ok) {
      const repSig = (rel === '<' || rel === '≤') ? pr <= 0.05 : (rel === '>' || rel === '≥') ? false : pr < 0.05;
      const compSig = pc < 0.05; decisionError = repSig !== compSig;
    }
    return { pComputed: pc, pRange: [pMin, pMax], ok, decisionError };
  }

  // GRIM: is a mean possible for n whole-number responses (k items averaged)?
  function grim(mean, n, items = 1) {
    const m = num(mean), d = decimals(mean), N = n * items, tol = 0.5 * Math.pow(10, -d) + EPS;
    if (N >= Math.pow(10, d)) return { testable: false };
    const base = Math.floor(m * N);
    for (let s = base - 1; s <= base + 2; s++) if (Math.abs(s / N - m) <= tol) return { testable: true, ok: true, total: s };
    const nearest = [Math.floor(m * N), Math.ceil(m * N)].map(s => (s / N).toFixed(d));
    return { testable: true, ok: false, nearest };
  }

  // Which whole counts out of n reproduce a reported percentage?
  function percentCounts(pct, n) {
    const p = num(pct), d = decimals(pct), tol = 0.5 * Math.pow(10, -d) + EPS, out = [];
    const c = Math.round(p * n / 100);
    for (let k = Math.max(0, c - 2); k <= Math.min(n, c + 2); k++) if (Math.abs(100 * k / n - p) <= tol) out.push(k);
    return out;
  }
  // Smallest sample sizes consistent with every reported percentage
  function possibleN(pcts, maxN = 2000) {
    const res = [];
    for (let n = 1; n <= maxN && res.length < 8; n++) if (pcts.every(p => percentCounts(p, n).length)) res.push(n);
    return res;
  }
  function percentSum(pcts) {
    const vals = pcts.map(num), sum = vals.reduce((a, b) => a + b, 0);
    const tol = pcts.reduce((a, p) => a + 0.5 * Math.pow(10, -decimals(p)), 0) + EPS;
    return { sum, ok: Math.abs(sum - 100) <= tol, tol };
  }
  // Largest SD possible for data bounded in [lo, hi]
  function sdMax(mean, n, lo, hi) {
    const m = num(mean); if (m < lo || m > hi) return { ok: false, impossibleMean: true, max: 0 };
    return { max: Math.sqrt((m - lo) * (hi - m) * n / (n - 1)) };
  }
  // Does a 95% CI (ratio or difference) agree with a reported p? (Altman & Bland)
  function ciToP(est, lo, hi, ratio = false, level = 95) {
    const zc = { 90: 1.6449, 95: 1.95996, 99: 2.5758 }[level];
    let e = num(est), L = num(lo), U = num(hi);
    if (ratio) { e = Math.log(e); L = Math.log(L); U = Math.log(U); }
    const se = (U - L) / (2 * zc), z = e / se;
    return { z, p: pZ(z), asymmetry: Math.abs((e - L) - (U - e)) / ((U - L) || 1) };
  }
  function sumCheck(parts, total) {
    const vals = parts.map(num), s = vals.reduce((a, b) => a + b, 0);
    const h = x => decimals(x) > 0 ? 0.5 * Math.pow(10, -decimals(x)) : 0; // whole numbers are exact counts
    const tol = parts.reduce((a, p) => a + h(p), 0) + h(total) + EPS;
    return { sum: s, ok: Math.abs(s - num(total)) <= tol };
  }

  // Find reported tests in free text
  const P = String.raw`\s*,?\s*(?:p|P)\s*([<>=≤≥])\s*(\.?\d*\.?\d+(?:e-?\d+)?)`;
  const RX = [
    { type: 't', re: new RegExp(String.raw`\bt\s*\(\s*(\d+(?:\.\d+)?)\s*\)\s*=\s*([−–-]?\s*\d*\.?\d+)` + P, 'g') },
    { type: 'F', re: new RegExp(String.raw`\bF\s*\(\s*(\d+(?:\.\d+)?)\s*,\s*(\d+(?:\.\d+)?)\s*\)\s*=\s*(\d*\.?\d+)` + P, 'g') },
    { type: 'chi2', re: new RegExp(String.raw`(?:χ\s*2|χ²|chi\s*-?\s*square[d]?|chi2|X2|Χ2)\s*\(\s*(\d+)(?:\s*,\s*[Nn]\s*=\s*\d+)?\s*\)\s*=\s*(\d*\.?\d+)` + P, 'gi') },
    { type: 'r', re: new RegExp(String.raw`\br\s*\(\s*(\d+)\s*\)\s*=\s*([−–-]?\s*\d*\.?\d+)` + P, 'g') },
    { type: 'z', re: new RegExp(String.raw`\b[zZ]\s*=\s*([−–-]?\s*\d*\.?\d+)` + P, 'g') },
  ];
  function scan(text) {
    const found = [];
    for (const { type, re } of RX) {
      re.lastIndex = 0; let m;
      while ((m = re.exec(text))) {
        const g = m.slice(1); let o;
        if (type === 'F') o = { type, df1: +g[0], df2: +g[1], stat: g[2], rel: g[3], p: g[4] };
        else if (type === 'z') o = { type, stat: g[0].replace(/\s/g, ''), rel: g[1], p: g[2] };
        else o = { type, df1: +g[0], stat: g[1].replace(/\s/g, ''), rel: g[2], p: g[3] };
        found.push({ ...o, at: m.index, text: m[0], ...checkTest(o) });
      }
    }
    // percentages like "45.2%" collected for a quick n-inference hint
    const pcts = [...text.matchAll(/(\d{1,3}(?:\.\d+)?)\s?%/g)].map(x => x[1]).filter(v => num(v) <= 100);
    return { tests: found.sort((a, b) => a.at - b.at), pcts };
  }
  return { pT, pF, pChi, pZ, pR, checkTest, grim, percentCounts, possibleN, percentSum, sdMax, ciToP, sumCheck, scan, num, decimals };
})();
if (typeof module !== 'undefined') module.exports = NC;
