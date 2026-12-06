/* 期末新增计算器界面：⑧ 阶跃响应 / 指标，⑨ 稳态误差，⑩ 根轨迹（依赖 CM、CM2、UI） */
(function () {
  'use strict';
  const M = window.CM2, F = M.F;
  const $ = (id) => document.getElementById(id);
  const bi = (zh, en) => UI.bi(zh, en);
  const T = (s, d) => UI.tex(s, d);
  const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  const fmt = M.fmt;
  const lbl = (zh, en) => '<div class="lbl2">' + bi(zh, en) + '</div>';
  const verdict = (cls, zh, en) => '<div class="verdict ' + cls + '">' + bi(zh, en) + '</div>';
  const disp = (s) => '<div class="math-scroll">' + T(s, true) + '</div>';
  const rootsTeX = (rs) => (rs.length ? M.cplxSort(rs).map(M.cTeX).join(',\\ ') : '\\text{—}');

  function run(outId, fn) {
    const out = $(outId);
    try { out.innerHTML = fn(); }
    catch (e) {
      const m = String(e.message || e); const i = m.indexOf(' / ');
      const body = i > 0 && /[一-鿿]/.test(m.slice(0, i)) ? bi(esc(m.slice(0, i)), esc(m.slice(i + 3))) : esc(m);
      out.innerHTML = '<p class="err">' + bi('出错：', 'Error: ') + body + '</p>'; console.error(e);
    }
  }
  const tfTeX = (n, d) => '\\dfrac{' + M.polyTeX(n) + '}{' + M.polyTeX(d) + '}';

  /* ---------------- ⑧ 阶跃响应 ---------------- */
  function trCalc() {
    let num = M.parseF($('tr-n').value), den = M.parseF($('tr-d').value);
    const cl = $('tr-cl').checked;
    let h = '';
    if (cl) { den = F.add(den, num); h += '<p>' + bi('闭环 ', 'Closed loop ') + T('T(s)=\\frac{L}{1+L}=' + tfTeX(num, den)) + '</p>'; }
    else h += '<p>' + T('G(s)=' + tfTeX(num, den)) + '</p>';
    if (F.deg(num) > F.deg(den)) throw new Error('G(s) 不是真分式 / G(s) is improper');
    const poles = F.roots(den), zeros = F.roots(num);
    h += '<p>' + bi('极点：', 'Poles: ') + T(rootsTeX(poles)) + (zeros.length ? '　' + bi('零点：', 'Zeros: ') + T(rootsTeX(zeros)) : '') + '</p>';
    const stable = poles.every((p) => p[0] < -1e-9);
    const cv = $('tr-cv');
    const tEnd = M.horizon(poles);
    const { T: tt, Y } = M.stepResponse(num, den, tEnd);
    if (!stable) {
      h += verdict('bad', '不稳定（有极点不在开左半平面）：没有稳态值，指标无意义。', 'Unstable (a pole not in the open LHP): no steady state, specs are meaningless.');
      drawStep(cv, tt, Y, NaN, null); return h;
    }
    const yss = F.ev(num, 0) / F.ev(den, 0);
    h += '<p>' + bi('稳态值 = DC gain ', 'Steady state = DC gain ') + T('y_{ss}=G(0)=' + fmt(yss)) + '</p>';
    const sp = M.specs(tt, Y, yss);
    // 主导极点：实部最大（最靠近虚轴）的那个/对
    const dom = M.cplxSort(poles).sort((x, y) => y[0] - x[0])[0];
    const pair = poles.find((p) => Math.abs(p[0] - dom[0]) < 1e-9 && Math.abs(p[1]) > 1e-9);
    let est = '';
    if (pair) {
      const sig = -pair[0], wd = Math.abs(pair[1]), wn = Math.hypot(sig, wd), z = sig / wn;
      const so = M.secondOrder(z, wn);
      const others = poles.filter((p) => !(Math.abs(p[0] - pair[0]) < 1e-9 && Math.abs(Math.abs(p[1]) - wd) < 1e-9));
      const ratio = others.length ? Math.min(...others.map((p) => -p[0])) / sig : Infinity;
      est = '<tr><td>' + bi('主导极点公式估计', 'Dominant-pair formulas') + '</td><td>' + T(fmt(so.trApprox, 3)) + ' <span class="small muted">(1.8/ω<sub>n</sub>)</span></td><td>' + T(fmt(so.tp, 4)) + '</td><td>' + T(fmt(so.Mp * 100, 4) + '\\%') + '</td><td>' + T(fmt(so.tsApprox, 4)) + ' <span class="small muted">(3/σ)</span></td></tr>';
      h += '<p>' + bi('主导极点 ', 'Dominant pair ') + T('-' + fmt(sig) + '\\pm j' + fmt(wd)) + '：' + T('\\zeta=' + fmt(z) + ',\\ \\omega_n=' + fmt(wn) + ',\\ \\sigma=' + fmt(sig) + ',\\ \\omega_d=' + fmt(wd)) +
        (others.length ? '；' + bi('其余极点实部 / σ = ', 'other poles’ |Re| / σ = ') + T(fmt(ratio, 3)) + (ratio < 5 ? ' <span class="tag warn">' + bi('不到 5 倍，主导近似可能不准', '< 5×, approximation may be poor') + '</span>' : '') : '') +
        (zeros.length ? ' <span class="tag warn">' + bi('有零点，公式只对无零点原型二阶系统严格成立', 'zeros present: formulas are exact only for the zero-free prototype') + '</span>' : '') + '</p>';
    } else if (poles.length) {
      h += '<p class="small muted">' + bi('主导极点是实极点：响应无振荡，' + 't_s≈3/σ = ' + fmt(3 / -dom[0], 4), 'Dominant pole is real: no oscillation, t_s≈3/σ = ' + fmt(3 / -dom[0], 4)) + '</p>';
    }
    const pct = (x) => (isNaN(x) ? '—' : fmt(x * 100, 4) + '\\%');
    const v = (x) => (isNaN(x) ? '—' : fmt(x, 4));
    h += '<div class="tbl-wrap"><table><tr><th></th><th>' + T('t_r') + ' (10→90%)</th><th>' + T('t_p') + '</th><th>' + T('M_p') + '</th><th>' + T('t_s') + ' (5%)</th></tr>' +
      '<tr><td>' + bi('仿真实测', 'Simulated') + '</td><td>' + T(v(sp.tr)) + '</td><td>' + T(v(sp.tp)) + '</td><td>' + T(pct(sp.Mp)) + '</td><td>' + T(v(sp.ts)) + '</td></tr>' + est + '</table></div>';
    if (Y.slice(1, 40).some((y) => y * yss < -1e-6)) h += '<div class="tip"><span class="lbl">' + bi('下冲', 'Undershoot') + '</span>' + bi('响应先往反方向走：说明有右半平面零点（非最小相位）。', 'The response first moves the wrong way: a RHP (non-minimum-phase) zero.') + '</div>';
    drawStep(cv, tt, Y, yss, sp);
    return h;
  }
  function drawStep(cv, tt, Y, yss, sp) {
    let lo = Math.min(0, ...Y), hi = Math.max(...Y, isNaN(yss) ? 0 : yss * 1.05);
    if (!isFinite(lo) || !isFinite(hi)) { lo = -1; hi = 1; }
    const pad = (hi - lo) * 0.08 || 1;
    const fr = M.frame(cv, 0, tt[tt.length - 1], lo - pad, hi + pad, { xl: 't' });
    const { ctx, X, Y: Yc } = fr;
    if (!isNaN(yss)) {
      ctx.fillStyle = M.css('--green-soft'); ctx.fillRect(X(0), Yc(yss * 1.05), X(tt[tt.length - 1]) - X(0), Yc(yss * 0.95) - Yc(yss * 1.05));
      ctx.setLineDash([4, 4]); ctx.strokeStyle = M.css('--green'); ctx.beginPath(); ctx.moveTo(X(0), Yc(yss)); ctx.lineTo(X(tt[tt.length - 1]), Yc(yss)); ctx.stroke(); ctx.setLineDash([]);
    }
    ctx.strokeStyle = M.css('--red'); ctx.lineWidth = 2; ctx.beginPath();
    tt.forEach((t, i) => { const y = Math.max(lo - pad, Math.min(hi + pad, Y[i])); i ? ctx.lineTo(X(t), Yc(y)) : ctx.moveTo(X(t), Yc(y)); }); ctx.stroke();
    if (sp) {
      ctx.fillStyle = M.css('--blue'); ctx.strokeStyle = M.css('--blue'); ctx.lineWidth = 1; ctx.font = '11px system-ui, sans-serif'; ctx.textAlign = 'left';
      const mark = (t, y, s) => { if (isNaN(t)) return; ctx.beginPath(); ctx.arc(X(t), Yc(y), 3.5, 0, 7); ctx.fill(); ctx.fillText(s, X(t) + 5, Yc(y) - 5); };
      mark(sp.t10, 0.1 * yss, 't10'); mark(sp.t90, 0.9 * yss, 't90'); if (sp.Mp > 1e-4) mark(sp.tp, sp.ymax, 'tp');
      if (!isNaN(sp.ts)) { ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(X(sp.ts), fr.Tp); ctx.lineTo(X(sp.ts), fr.H - fr.B); ctx.stroke(); ctx.setLineDash([]); ctx.fillText('ts', X(sp.ts) + 4, fr.Tp + 12); }
    }
  }
  function invCalc() {
    const g = (id) => { const v = $(id).value.trim(); return v === '' ? NaN : Number(v.replace('%', '')) / (v.includes('%') ? 100 : 1); };
    const Mp = g('inv-mp'), ts = g('inv-ts'), tr = g('inv-tr');
    let h = '<ul>';
    let zmin = 0, smin = 0, wmin = 0;
    if (!isNaN(Mp)) { if (!(Mp > 0 && Mp < 1)) throw new Error('M_p 要在 (0,1) 之间（可写 10%） / M_p must be in (0,1)'); zmin = M.zetaFromMp(Mp);
      h += '<li>' + T('M_p=e^{-\\pi\\zeta/\\sqrt{1-\\zeta^2}}\\le ' + fmt(Mp) + '\\ \\Rightarrow\\ \\zeta\\ge\\frac{-\\ln M_p}{\\sqrt{\\pi^2+\\ln^2M_p}}=' + fmt(zmin)) + '：' + bi('扇形区域，半角 ', 'wedge, half-angle ') + T('\\theta\\le\\arccos\\zeta=' + fmt(Math.acos(zmin) * 180 / Math.PI) + '^\\circ') + '</li>'; }
    if (!isNaN(ts)) { smin = 3 / ts; h += '<li>' + T('t_s\\approx\\frac{3}{\\sigma}\\le ' + fmt(ts) + '\\ \\Rightarrow\\ \\sigma\\ge ' + fmt(smin)) + '：' + bi('竖线 ', 'left of the line ') + T('\\mathrm{Re}\\,s=-' + fmt(smin)) + bi(' 左侧', '') + '</li>'; }
    if (!isNaN(tr)) { wmin = 1.8 / tr; h += '<li>' + T('t_r\\approx\\frac{1.8}{\\omega_n}\\le ' + fmt(tr) + '\\ \\Rightarrow\\ \\omega_n\\ge ' + fmt(wmin)) + '：' + bi('半径 ', 'outside the circle of radius ') + T(fmt(wmin)) + bi(' 的圆外', '') + '</li>'; }
    h += '</ul>';
    if (zmin || smin || wmin) {
      // 取楔形边界与竖线/圆的角点：ζ 取下限，σ、ωn 取满足其余约束的最小值
      const z = zmin > 0 ? zmin : 0.707; const wn = Math.max(wmin, smin / z, 1e-9);
      const best = { z, wn };
      const s = best.z * best.wn, wd = best.wn * Math.sqrt(1 - best.z * best.z);
      h += '<p>' + bi('取交集区域的角点（ζ 取下限' + (zmin ? '' : '，没给 M_p 时取 0.707') + '，σ / ω_n 取刚好满足的最小值）：', 'Corner of the admissible region (ζ at its bound' + (zmin ? '' : ', 0.707 when no M_p is given') + ', σ / ω_n just large enough): ') + T('s=-' + fmt(s) + '\\pm j' + fmt(wd) + '\\quad(\\zeta=' + fmt(best.z) + ',\\ \\omega_n=' + fmt(best.wn) + ')') +
        '；' + bi('对应 ', 'i.e. ') + T('s^2+' + fmt(2 * s) + 's+' + fmt(best.wn * best.wn)) + '</p><p class="small muted">' + bi('只对无零点的原型二阶系统严格成立；有零点/附加极点时要留余量再仿真验证（上面的仿真器可以直接验）。', 'Exact only for the zero-free prototype; with extra zeros/poles leave margin and verify by simulation (use the simulator above).') + '</p>';
    }
    return h;
  }

  /* ---------------- ⑨ 稳态误差 ---------------- */
  function essCalc() {
    const b = M.parseF($('ess-n').value), a = M.parseF($('ess-d').value);
    if (F.deg(b) > F.deg(a)) throw new Error('L(s) 不是真分式 / L(s) is improper');
    let h = '<p>' + T('L(s)=' + tfTeX(b, a)) + '</p>';
    const cp = F.add(a, b), cl = F.roots(cp);
    h += '<p>' + bi('闭环特征多项式 ', 'Closed-loop char. poly ') + T('a(s)+b(s)=' + M.polyTeX(cp)) + '，' + bi('根 ', 'roots ') + T(rootsTeX(cl)) + '</p>';
    const stable = cl.every((r) => r[0] < -1e-9);
    if (!stable) return h + verdict('bad', '闭环不稳定：误差发散，不能用终值定理，谈不上稳态误差。', 'Closed loop unstable: the error diverges; the final-value theorem does not apply.');
    h += verdict('good', '闭环稳定，可以用终值定理。', 'Closed loop stable: the final-value theorem applies.');
    const kz = F.lowZeros(a) - F.lowZeros(b); // 原点极点个数
    const type = Math.max(0, kz);
    // K0 = lim s^type L(s)
    const strip = (p, k) => F.trim(p).slice(0, F.trim(p).length - k);
    const K0 = type >= 0 ? F.ev(strip(b, F.lowZeros(b)), 0) / F.ev(strip(a, F.lowZeros(a)), 0) : 0;
    h += '<p>' + bi('原点处开环极点个数 = ', 'Open-loop poles at the origin = ') + '<b>' + type + '</b> ⇒ <b>Type ' + type + '</b>；' + T('K_0=\\lim_{s\\to0}s^{' + type + '}L(s)=' + fmt(K0)) + '</p>';
    const names = [['阶跃', 'step', '\\frac1s'], ['斜坡', 'ramp', '\\frac1{s^2}'], ['抛物线', 'parabola', '\\frac1{s^3}']];
    h += '<div class="tbl-wrap"><table><tr><th>' + bi('输入', 'Input') + '</th><th>R(s)</th><th>' + T('e(\\infty)=\\lim_{s\\to0}\\frac{s}{1+L(s)}R(s)') + '</th></tr>';
    names.forEach(([zh, en, R], k) => {
      let e;
      if (k < type) e = '0';
      else if (k === type) e = type === 0 ? '\\frac{1}{1+K_0}=' + fmt(1 / (1 + K0)) : '\\frac{1}{K_0}=' + fmt(1 / K0);
      else e = '\\infty';
      h += '<tr><td>' + bi(zh, en) + '</td><td>' + T(R) + '</td><td>' + T(e) + '</td></tr>';
    });
    h += '</table></div><p class="small muted">' + bi('Type k：对 t^(k−1) 及以下的多项式参考零误差；对 t^k 有限非零误差；更高阶发散。', 'Type k: zero error for polynomial references up to t^(k−1); finite nonzero error for t^k; unbounded beyond.') + '</p>';
    return h;
  }

  /* ---------------- ⑩ 根轨迹 ---------------- */
  let RL = null;
  function rlCalc() {
    const b = M.parseF($('rl-b').value), a = M.parseF($('rl-a').value);
    const o = M.rootLocus(b, a); RL = o;
    const n = o.n, m = o.m;
    let h = '<p>' + T('L(s)=' + tfTeX(b, a)) + '，' + bi('闭环特征方程 ', 'char. equation ') + T('a(s)+Kb(s)=0') + '，' + T('n=' + n + ',\\ m=' + m) + '</p><ol class="steps">';
    h += '<li><b>Rule A</b> ' + bi('分支数 = ', 'number of branches = ') + T('n=\\deg a=' + n) + '</li>';
    h += '<li><b>Rule B</b> ' + bi('起点（K=0）= 开环极点：', 'start (K=0) at open-loop poles: ') + T(rootsTeX(o.poles)) + '</li>';
    h += '<li><b>Rule C</b> ' + bi('终点（K→∞）= 开环零点：', 'end (K→∞) at open-loop zeros: ') + T(rootsTeX(o.zeros)) + (n > m ? bi('，另外 ' + (n - m) + ' 条去无穷远', `; the other ${n - m} go to infinity`) : '') + '</li>';
    const seg = o.realSegs.map(([lo, hi]) => (isFinite(lo) ? '[' + fmt(lo) : '(-\\infty') + ',\\ ' + (isFinite(hi) ? fmt(hi) + ']' : '\\infty)'));
    h += '<li><b>Rule D</b> ' + bi('实轴段（右边实零极点总数为奇数）：', 'real-axis segments (odd number of real poles+zeros to the right): ') + T(seg.length ? seg.join('\\ \\cup\\ ') : '\\varnothing') + '</li>';
    if (n > m) h += '<li><b>Rule E</b> ' + bi('渐近线角 ', 'asymptote angles ') + T('\\frac{(2\\ell+1)180^\\circ}{n-m}=' + o.angles.map((x) => fmt(x) + '^\\circ').join(',\\ ')) + '；' + bi('中心（补充公式）', 'centroid (supplementary) ') + T('\\sigma_a=\\frac{\\sum p_i-\\sum z_j}{n-m}=' + fmt(o.centroid)) + '</li>';
    else h += '<li><b>Rule E</b> ' + bi('n = m，没有去无穷远的分支，无渐近线。', 'n = m: no branches at infinity, no asymptotes.') + '</li>';
    const cr = o.crossings.filter((c) => c.w > 0), c0 = o.crossings.filter((c) => c.w === 0);
    h += '<li><b>Rule F</b> ' + bi('jω 穿越：令 ', 'jω-crossings: set ') + T('a(j\\omega)+Kb(j\\omega)=0') + bi('，实部、虚部都为 0：', ', real and imaginary parts both zero: ') +
      (cr.length ? cr.map((c) => T('\\omega_0=' + fmt(c.w) + ',\\ K=' + fmt(c.K))).join('；') : bi('无（ω>0）', 'none (ω>0)')) +
      (c0.length ? '；' + bi('另在 s=0 穿过（K=', 'also through s=0 (K=') + fmt(c0[0].K) + ')' : '') + '</li></ol>';
    const ks = o.stableK.map(([lo, hi]) => T(fmt(lo) + '\\lt K\\lt ' + fmt(hi)));
    h += o.stableK.length ? verdict('good', '闭环稳定的 K：' + ks.join('、'), 'Stable for ' + ks.join(', ')) : verdict('bad', '对所有 K>0 闭环都不稳定。', 'Unstable for every K>0.');
    if (o.breaks.length) h += '<p class="small muted">' + bi('参考（课件说只要定性草图，不必算）：分离/汇合点 ', 'For reference (slides only require a qualitative sketch): break-away/in points ') + T(o.breaks.map((c) => 's=' + fmt(c.s) + '\\ (K=' + fmt(c.K) + ')').join(',\\ ')) + bi('，由 ', ', from ') + T("a'b-ab'=0") + '</p>';
    setupSlider(); return h;
  }
  function rlBounds(o) {
    const pts = o.poles.concat(o.zeros); o.crossings.forEach((c) => pts.push([0, c.w], [0, -c.w])); o.breaks.forEach((c) => pts.push([c.s, 0]));
    if (o.centroid !== undefined) pts.push([o.centroid, 0]);
    pts.push([0, 0]);
    let x0 = Math.min(...pts.map((p) => p[0])), x1 = Math.max(...pts.map((p) => p[0])), y1 = Math.max(...pts.map((p) => Math.abs(p[1])));
    const span = Math.max(x1 - x0, 2 * y1, 2); const pad = span * 0.35;
    return [x0 - pad, x1 + pad, -Math.max(y1, span / 2) - pad * 0.6, Math.max(y1, span / 2) + pad * 0.6];
  }
  function rlDraw(Kcur) {
    const o = RL; if (!o) return;
    const [x0, x1, y0, y1] = rlBounds(o);
    const fr = M.frame($('rl-cv'), x0, x1, y0, y1, { equal: true, xl: 'Re' });
    const { ctx, X, Y } = fr;
    const inb = (p) => p[0] > fr.x0 - 1e3 && p[0] < fr.x1 + 1e3;
    // 渐近线
    if (o.angles) { ctx.setLineDash([5, 5]); ctx.strokeStyle = M.css('--muted'); ctx.lineWidth = 1;
      o.angles.forEach((ang) => { const r = (fr.x1 - fr.x0) * 2; const t = ang * Math.PI / 180; ctx.beginPath(); ctx.moveTo(X(o.centroid), Y(0)); ctx.lineTo(X(o.centroid + r * Math.cos(t)), Y(r * Math.sin(t))); ctx.stroke(); });
      ctx.setLineDash([]); }
    // 实轴段
    ctx.strokeStyle = M.css('--red'); ctx.lineWidth = 4; ctx.globalAlpha = 0.35;
    o.realSegs.forEach(([lo, hi]) => { ctx.beginPath(); ctx.moveTo(X(Math.max(lo, fr.x0)), Y(0)); ctx.lineTo(X(Math.min(hi, fr.x1)), Y(0)); ctx.stroke(); });
    ctx.globalAlpha = 1;
    // 分支
    ctx.strokeStyle = M.css('--red'); ctx.lineWidth = 1.8;
    o.branches.forEach((br) => { ctx.beginPath(); let pen = false; br.forEach((p) => { if (!inb(p) || Math.abs(p[1]) > 1e4) { pen = false; return; } const x = X(p[0]), y = Y(p[1]); if (pen) ctx.lineTo(x, y); else ctx.moveTo(x, y); pen = true; }); ctx.stroke(); });
    // 穿越点
    ctx.fillStyle = M.css('--amber');
    o.crossings.forEach((c) => [c.w, -c.w].forEach((w) => { ctx.beginPath(); ctx.arc(X(0), Y(w), 4, 0, 7); ctx.fill(); }));
    // 极点 ×、零点 ○
    ctx.strokeStyle = M.css('--ink'); ctx.lineWidth = 2;
    o.poles.forEach((p) => { const x = X(p[0]), y = Y(p[1]); ctx.beginPath(); ctx.moveTo(x - 5, y - 5); ctx.lineTo(x + 5, y + 5); ctx.moveTo(x + 5, y - 5); ctx.lineTo(x - 5, y + 5); ctx.stroke(); });
    o.zeros.forEach((z) => { ctx.beginPath(); ctx.arc(X(z[0]), Y(z[1]), 5, 0, 7); ctx.stroke(); });
    // 当前 K 的闭环极点
    if (Kcur !== undefined) {
      const rs = F.roots(F.add(o.a, F.scale(o.b, Kcur)));
      ctx.fillStyle = M.css('--blue'); rs.forEach((r) => { ctx.beginPath(); ctx.arc(X(r[0]), Y(r[1]), 4.5, 0, 7); ctx.fill(); });
      const st = rs.every((r) => r[0] < -1e-9);
      $('rl-kout').innerHTML = '<p>' + T('K=' + fmt(Kcur)) + '：' + bi('闭环极点 ', 'closed-loop poles ') + T(rootsTeX(rs)) + '　' + (st ? '<span class="tag good">' + bi('稳定', 'stable') + '</span>' : '<span class="tag bad">' + bi('不稳定', 'unstable') + '</span>') + '</p>';
    }
  }
  function sliderK() {
    const o = RL; const v = +$('rl-k').value / 1000;
    const ref = o.crossings.length ? o.crossings[o.crossings.length - 1].K : (o.breaks.length ? o.breaks[0].K : 1);
    return v === 0 ? 0 : ref * Math.pow(10, (v - 0.5) * 6);
  }
  function setupSlider() { $('rl-k').value = 450; onSlide(); }
  function onSlide() { if (!RL) return; const K = sliderK(); $('rl-kv').textContent = 'K = ' + (+K.toPrecision(4)); rlDraw(K); }

  function bind() {
    if (!$('tr-go')) return;
    $('tr-go').onclick = () => run('tr-out', trCalc);
    document.querySelectorAll('[data-tr]').forEach((bt) => bt.onclick = () => { const [n, d, c] = bt.dataset.tr.split('|'); $('tr-n').value = n; $('tr-d').value = d; $('tr-cl').checked = c === '1'; run('tr-out', trCalc); });
    $('inv-go').onclick = () => run('inv-out', invCalc);
    $('ess-go').onclick = () => run('ess-out', essCalc);
    document.querySelectorAll('[data-ess]').forEach((bt) => bt.onclick = () => { const [n, d] = bt.dataset.ess.split('|'); $('ess-n').value = n; $('ess-d').value = d; run('ess-out', essCalc); });
    $('rl-go').onclick = () => run('rl-out', rlCalc);
    document.querySelectorAll('[data-rl]').forEach((bt) => bt.onclick = () => { const [b, a] = bt.dataset.rl.split('|'); $('rl-b').value = b; $('rl-a').value = a; run('rl-out', rlCalc); });
    $('rl-k').addEventListener('input', onSlide);
    ['tr', 'inv', 'ess', 'rl'].forEach((k) => document.querySelectorAll('#' + k + '-sec input[type=text], #' + (k === 'tr' || k === 'inv' ? 'tr' : k) + '-sec input[type=text]').forEach((inp) => inp.addEventListener('keydown', (e) => { if (e.key === 'Enter') { const b = inp.closest('.form').querySelector('button.primary'); if (b) b.click(); } })));
    const qs = new URLSearchParams(location.search); const g = (k) => qs.get(k);
    if (g('trn') !== null) { $('tr-n').value = g('trn'); $('tr-d').value = g('trd') || '1'; $('tr-cl').checked = g('cl') === '1'; }
    if (g('rlb') !== null) { $('rl-b').value = g('rlb'); $('rl-a').value = g('rla') || '1'; }
    if (g('essn') !== null) { $('ess-n').value = g('essn'); $('ess-d').value = g('essd') || '1'; }
    run('tr-out', trCalc); run('inv-out', invCalc); run('ess-out', essCalc); run('rl-out', rlCalc);
    window.addEventListener('resize', () => { try { trCalc(); } catch (e) { /* */ } onSlide(); });
    document.addEventListener('langchange', () => { /* 文本由 CSS 切换 */ });
  }
  document.addEventListener('DOMContentLoaded', bind);
})();
