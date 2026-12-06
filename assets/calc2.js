/* 期末新增计算器：⑧ 时域指标 / 阶跃响应，⑨ 稳态误差 & 系统型别，⑩ 根轨迹（依赖 CM 与 UI） */
(function (root) {
  'use strict';

  /* ================= 浮点多项式（降幂数组） ================= */
  const F = {
    trim(p) { let i = 0; while (i < p.length - 1 && Math.abs(p[i]) < 1e-14) i++; return p.slice(i); },
    deg(p) { return F.trim(p).length - 1; },
    add(a, b) { const n = Math.max(a.length, b.length); const r = []; for (let i = 0; i < n; i++) r.push((a[i - n + a.length] || 0) + (b[i - n + b.length] || 0)); return F.trim(r); },
    scale(a, k) { return a.map((x) => x * k); },
    mul(a, b) { const r = new Array(a.length + b.length - 1).fill(0); a.forEach((x, i) => b.forEach((y, j) => { r[i + j] += x * y; })); return F.trim(r); },
    der(a) { const n = a.length - 1; return n <= 0 ? [0] : a.slice(0, n).map((c, i) => c * (n - i)); },
    ev(a, x) { let r = 0; for (const c of a) r = r * x + c; return r; },
    evC(a, re, im) { let r0 = 0, r1 = 0; for (const c of a) { const t = r0 * re - r1 * im + c; r1 = r0 * im + r1 * re; r0 = t; } return [r0, r1]; },
    // p(jω) = R(ω) + j I(ω)，返回 R、I 作为 ω 的降幂多项式
    jw(a) {
      const n = a.length - 1; const R = new Array(n + 1).fill(0), I = new Array(n + 1).fill(0);
      a.forEach((c, i) => { const k = n - i; const ph = k % 4; const idx = i; // ω^k 的位置与 s^k 相同
        if (ph === 0) R[idx] += c; else if (ph === 1) I[idx] += c; else if (ph === 2) R[idx] -= c; else I[idx] -= c; });
      return [F.trim(R), F.trim(I)];
    },
    roots(a) { a = F.trim(a); if (a.length < 2) return []; return CM.rootsNum(a); },
    lowZeros(a) { a = F.trim(a); let k = 0; for (let i = a.length - 1; i > 0 && Math.abs(a[i]) < 1e-12; i--) k++; return k; },
  };
  const parseF = (src) => CM.P.toDesc(CM.polyS(src)).map((c) => c.toNumber());
  const fmt = (x, sig = 4) => {
    if (!isFinite(x)) return x > 0 ? '\\infty' : '-\\infty';
    if (Math.abs(x) < 1e-10) return '0';
    const s = Number(x.toPrecision(sig)); const a = Math.abs(s);
    if (a >= 1e5 || a < 1e-4) return CM.numTeX ? CM.numTeX(s) : String(s);
    return String(s);
  };
  const cTeX = (r) => (Math.abs(r[1]) < 1e-9 ? fmt(r[0]) : (Math.abs(r[0]) < 1e-9 ? '' : fmt(r[0])) + (r[1] < 0 ? '-' : '+') + 'j' + fmt(Math.abs(r[1])));
  const polyTeX = (p, v = 's') => {
    p = F.trim(p); const n = p.length - 1; let out = '';
    p.forEach((c, i) => { if (Math.abs(c) < 1e-12) return; const k = n - i; const a = Math.abs(c);
      const cs = (a === 1 && k > 0) ? '' : fmt(a); const vs = k === 0 ? '' : (k === 1 ? v : v + '^{' + k + '}');
      out += (c < 0 ? (out ? '-' : '-') : (out ? '+' : '')) + cs + vs; });
    return out || '0';
  };
  const cplxSort = (rs) => rs.slice().sort((x, y) => (x[0] - y[0]) || (y[1] - x[1]));

  /* ================= 阶跃响应：可控标准型 + RK4 ================= */
  function stepResponse(num, den, tEnd, N = 4000) {
    den = F.trim(den); num = F.trim(num);
    const n = den.length - 1; if (n < 1) throw new Error('分母至少一阶 / Denominator must have degree ≥ 1');
    if (num.length - 1 > n) throw new Error('G(s) 不是真分式 / G(s) is improper');
    const a0 = den[0]; const a = den.map((c) => c / a0); const b = num.map((c) => c / a0);
    const bb = new Array(n + 1 - b.length).fill(0).concat(b); // 补齐到 n+1 项
    const d = bb[0]; const c = []; for (let i = 1; i <= n; i++) c.push(bb[i] - d * a[i]); // 严格真部分系数（降幂）
    // 状态 x = [x1..xn]，x1^(k) 链；ẋn = -a_n x1 - ... - a_1 xn + u；y = Σ c_{n-k} x_{k+1} + d u
    const f = (x) => { const dx = x.slice(1); let s = 1; for (let k = 0; k < n; k++) s -= a[n - k] * x[k]; dx.push(s); return dx; };
    const out = (x) => { let y = d; for (let k = 0; k < n; k++) y += c[n - 1 - k] * x[k]; return y; };
    const h = tEnd / N; let x = new Array(n).fill(0); const T = [0], Y = [out(x)];
    for (let i = 1; i <= N; i++) {
      const k1 = f(x), k2 = f(x.map((v, j) => v + h / 2 * k1[j])), k3 = f(x.map((v, j) => v + h / 2 * k2[j])), k4 = f(x.map((v, j) => v + h * k3[j]));
      x = x.map((v, j) => v + h / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]));
      T.push(i * h); Y.push(out(x));
    }
    return { T, Y };
  }
  function specs(T, Y, yss, band = 0.05) {
    const r = {}; const sgn = yss >= 0 ? 1 : -1; const ys = Math.abs(yss);
    const y = Y.map((v) => v * sgn);
    const cross = (lv) => { for (let i = 1; i < y.length; i++) if (y[i] >= lv) { const f = (lv - y[i - 1]) / (y[i] - y[i - 1] || 1); return T[i - 1] + f * (T[i] - T[i - 1]); } return NaN; };
    r.t10 = cross(0.1 * ys); r.t90 = cross(0.9 * ys); r.tr = r.t90 - r.t10;
    let im = 0; for (let i = 1; i < y.length; i++) if (y[i] > y[im]) im = i;
    r.ymax = y[im] * sgn; r.tp = T[im]; r.Mp = ys > 0 ? Math.max(0, (y[im] - ys) / ys) : NaN;
    if (im === y.length - 1) { r.tp = NaN; }
    let is = -1; for (let i = y.length - 1; i >= 0; i--) if (Math.abs(y[i] - ys) > band * ys) { is = i; break; }
    r.ts = is < 0 ? 0 : (is >= y.length - 1 ? NaN : T[is + 1]);
    return r;
  }

  /* ================= 画图 ================= */
  function css(v) { return getComputedStyle(document.documentElement).getPropertyValue(v).trim() || '#888'; }
  function setupCanvas(cv) {
    const dpr = window.devicePixelRatio || 1; const W = cv.clientWidth || 560, H = cv.clientHeight || Math.round(W * 0.62);
    cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr); const ctx = cv.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H); return { ctx, W, H };
  }
  function niceStep(span, target = 6) { const raw = span / target; const p = Math.pow(10, Math.floor(Math.log10(raw))); const m = raw / p; return (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * p; }
  function frame(cv, x0, x1, y0, y1, opt = {}) {
    const { ctx, W, H } = setupCanvas(cv); const L = 44, R = 12, Tp = 12, B = 30;
    if (opt.equal) { // 等比例：放宽较窄的一维
      const sx = (x1 - x0) / (W - L - R), sy = (y1 - y0) / (H - Tp - B); const s = Math.max(sx, sy);
      const cx = (x0 + x1) / 2, cy = (y0 + y1) / 2; x0 = cx - s * (W - L - R) / 2; x1 = cx + s * (W - L - R) / 2; y0 = cy - s * (H - Tp - B) / 2; y1 = cy + s * (H - Tp - B) / 2;
    }
    const X = (x) => L + (x - x0) / (x1 - x0) * (W - L - R), Y = (y) => H - B - (y - y0) / (y1 - y0) * (H - Tp - B);
    ctx.font = '11px system-ui, sans-serif'; ctx.fillStyle = css('--muted'); ctx.strokeStyle = css('--line'); ctx.lineWidth = 1;
    const gx = niceStep(x1 - x0), gy = niceStep(y1 - y0);
    for (let v = Math.ceil(x0 / gx) * gx; v <= x1 + 1e-12; v += gx) { ctx.beginPath(); ctx.moveTo(X(v), Tp); ctx.lineTo(X(v), H - B); ctx.stroke(); ctx.textAlign = 'center'; ctx.fillText(+v.toPrecision(4), X(v), H - B + 14); }
    for (let v = Math.ceil(y0 / gy) * gy; v <= y1 + 1e-12; v += gy) { ctx.beginPath(); ctx.moveTo(L, Y(v)); ctx.lineTo(W - R, Y(v)); ctx.stroke(); ctx.textAlign = 'right'; ctx.fillText(+v.toPrecision(4), L - 4, Y(v) + 4); }
    ctx.strokeStyle = css('--muted'); ctx.lineWidth = 1.2;
    if (y0 <= 0 && y1 >= 0) { ctx.beginPath(); ctx.moveTo(L, Y(0)); ctx.lineTo(W - R, Y(0)); ctx.stroke(); }
    if (x0 <= 0 && x1 >= 0) { ctx.beginPath(); ctx.moveTo(X(0), Tp); ctx.lineTo(X(0), H - B); ctx.stroke(); }
    if (opt.xl) { ctx.textAlign = 'right'; ctx.fillText(opt.xl, W - R, H - B - 4); }
    return { ctx, X, Y, W, H, x0, x1, y0, y1, L, R, Tp, B };
  }

  /* ================= ⑧ 时域指标 ================= */
  function secondOrder(zeta, wn) {
    const o = { zeta, wn, sigma: zeta * wn };
    if (zeta < 1) { o.wd = wn * Math.sqrt(1 - zeta * zeta); o.poles = [[-o.sigma, o.wd], [-o.sigma, -o.wd]]; o.tp = Math.PI / o.wd; o.Mp = zeta > 0 ? Math.exp(-Math.PI * zeta / Math.sqrt(1 - zeta * zeta)) : 1; }
    else { const r = wn * Math.sqrt(zeta * zeta - 1); o.poles = [[-o.sigma + r, 0], [-o.sigma - r, 0]]; o.Mp = 0; }
    o.trApprox = 1.8 / wn; o.tsApprox = o.sigma > 0 ? 3 / o.sigma : Infinity;
    return o;
  }
  // 由指标反求：Mp → ζ ；ts → σ ；tr → ωn
  function zetaFromMp(Mp) { const l = Math.log(Mp); return -l / Math.sqrt(Math.PI * Math.PI + l * l); }

  function horizon(poles) {
    const st = poles.filter((p) => p[0] < -1e-9); const un = poles.some((p) => p[0] > 1e-9);
    const slow = st.length ? Math.min(...st.map((p) => -p[0])) : 1;
    const fastOsc = Math.max(1e-9, ...poles.map((p) => Math.abs(p[1])));
    let t = un ? 8 / Math.max(...poles.map((p) => Math.abs(p[0]) + Math.abs(p[1])), 1e-3) : 7 / slow;
    if (!un && poles.some((p) => Math.abs(p[0]) < 1e-9)) t = 30 / Math.max(fastOsc, 0.1);
    return Math.min(Math.max(t, 4 * Math.PI / fastOsc > t * 4 ? t : t), 1e4);
  }

  /* ================= ⑩ 根轨迹引擎 ================= */
  // L(s)=b(s)/a(s)，闭环特征多项式 a(s)+K b(s)，K∈(0,∞)
  function rootLocus(b, a) {
    a = F.trim(a); b = F.trim(b);
    const n = a.length - 1, m = b.length - 1;
    if (m > n) throw new Error('L(s) 要求 m ≤ n / need deg b ≤ deg a');
    const poles = cplxSort(F.roots(a)), zeros = cplxSort(F.roots(b));
    const o = { n, m, poles, zeros, a, b };
    // Rule E 渐近线
    if (n > m) {
      const sp = poles.reduce((s, p) => s + p[0], 0), sz = zeros.reduce((s, z) => s + z[0], 0);
      o.centroid = (sp - sz) / (n - m);
      o.angles = []; for (let l = 0; l < n - m; l++) o.angles.push((2 * l + 1) * 180 / (n - m));
    }
    // Rule D 实轴段：右侧实极点+实零点个数为奇数
    const reals = poles.concat(zeros).filter((r) => Math.abs(r[1]) < 1e-9).map((r) => r[0]).sort((x, y) => y - x);
    o.realSegs = [];
    const tol = 1e-3 * Math.max(1, ...reals.map(Math.abs));
    const uniq = []; for (const x of reals) if (!uniq.length || Math.abs(uniq[uniq.length - 1] - x) > tol) uniq.push(x);
    const cnt = (x) => reals.filter((r) => r > x).length;
    for (let i = 0; i <= uniq.length; i++) {
      const hi = i === 0 ? Infinity : uniq[i - 1], lo = i === uniq.length ? -Infinity : uniq[i];
      const mid = isFinite(hi) && isFinite(lo) ? (hi + lo) / 2 : (isFinite(hi) ? hi - 1 : (isFinite(lo) ? lo + 1 : 0));
      if (cnt(mid) % 2 === 1) o.realSegs.push([lo, hi]);
    }
    // 分离/汇合点：a'b - ab' = 0 的实根且 K=-a/b>0
    const Kof = (s) => -F.ev(a, s) / F.ev(b, s);
    const dd = F.add(F.mul(F.der(a), b), F.scale(F.mul(a, F.der(b)), -1));
    o.breakCand = F.roots(dd).filter((r) => Math.abs(r[1]) < 1e-7).map((r) => ({ s: r[0], K: Kof(r[0]) }));
    o.breaks = o.breakCand.filter((c) => c.K > 1e-9 && isFinite(c.K));
    // Rule F jω 穿越
    const [Ar, Ai] = F.jw(a), [Br, Bi] = F.jw(b);
    const E = F.add(F.mul(Ar, Bi), F.scale(F.mul(Ai, Br), -1));
    o.crossings = [];
    const a0 = F.ev(a, 0), b0 = F.ev(b, 0);
    if (Math.abs(b0) > 1e-12 && -a0 / b0 > 1e-9) o.crossings.push({ w: 0, K: -a0 / b0 });
    for (const r of F.roots(E)) {
      if (Math.abs(r[1]) > 1e-6 || r[0] <= 1e-7) continue;
      const w = r[0]; const br = F.ev(Br, w), bi = F.ev(Bi, w);
      const K = Math.abs(br) > Math.abs(bi) ? -F.ev(Ar, w) / br : -F.ev(Ai, w) / bi;
      const chk = F.evC(F.add(a, F.scale(b, K)), 0, w);
      if (K > 1e-9 && Math.hypot(chk[0], chk[1]) < 1e-5 * (1 + Math.abs(K)) * Math.max(1, Math.pow(w, n))) o.crossings.push({ w, K });
    }
    o.crossings.sort((x, y) => x.K - y.K);
    // 稳定的 K 区间（逐段扫描 + 穿越点分界）
    const cuts = [0, ...o.crossings.map((c) => c.K), Infinity];
    const stableAt = (K) => F.roots(F.add(a, F.scale(b, K))).every((r) => r[0] < -1e-9) && F.deg(F.add(a, F.scale(b, K))) === n;
    o.stableK = [];
    for (let i = 0; i < cuts.length - 1; i++) {
      const lo = cuts[i], hi = cuts[i + 1]; const mid = isFinite(hi) ? (lo + hi) / 2 : (lo ? lo * 2 : 1);
      if (stableAt(mid)) { const last = o.stableK[o.stableK.length - 1]; if (last && last[1] === lo) last[1] = hi; else o.stableK.push([lo, hi]); }
    }
    // 轨迹采样
    const scale = Math.max(1, ...poles.concat(zeros).map((r) => Math.hypot(r[0], r[1])));
    const Ks = [0]; for (let i = 0; i <= 900; i++) Ks.push(Math.pow(10, -5 + 11 * i / 900) * Math.pow(scale, n - m || 1) / (Math.abs(b[0]) / Math.abs(a[0]) || 1));
    o.crossings.forEach((c) => Ks.push(c.K)); o.breaks.forEach((c) => Ks.push(c.K)); Ks.sort((x, y) => x - y);
    const branches = poles.map((p) => [p]);
    let prev = poles.slice();
    for (const K of Ks.slice(1)) {
      const rs = F.roots(F.add(a, F.scale(b, K))); if (rs.length !== n) continue;
      const used = new Array(n).fill(false); const next = new Array(n);
      // 贪心最近匹配
      const pairs = []; prev.forEach((p, i) => rs.forEach((r, j) => pairs.push([Math.hypot(p[0] - r[0], p[1] - r[1]), i, j])));
      pairs.sort((x, y) => x[0] - y[0]); const done = new Array(n).fill(false);
      for (const [, i, j] of pairs) { if (done[i] || used[j]) continue; done[i] = used[j] = true; next[i] = rs[j]; }
      next.forEach((r, i) => branches[i].push(r)); prev = next;
    }
    o.branches = branches; o.Ks = Ks; o.Kof = Kof; o.stableAt = stableAt;
    return o;
  }

  root.CM2 = { rootLocus, F, parseF, stepResponse, specs, secondOrder, zetaFromMp, horizon, frame, css, fmt, cTeX, polyTeX, cplxSort, setupCanvas };
})(typeof window !== 'undefined' ? window : globalThis);
