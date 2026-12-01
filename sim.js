'use strict';

/* =====================================================================
   餐箱悬挂 · 汤碗液面模拟
   ---------------------------------------------------------------------
   物理模型（2D 侧视）：
   1) 餐箱 = 绕顶部中点旋转的刚体单摆
        I·θ'' = -M·g·L·sinθ + M·a·L·cosθ - c·θ'
      I 为箱+碗+汤对悬挂点的转动惯量，L 为质心到悬挂点的距离，
      a 为车厢加速度（非惯性系中的伪力项）。
   2) 汤 = 碗内一阶晃动模态（等效弹簧-阻尼-质量）
        φ'' = ω_s²·(φ_eq - φ) - 2ζ_s·ω_s·φ'
      φ 为液面相对碗底的倾角；φ_eq 由碗体处的有效重力方向决定，
      有效重力计入了车厢加速度与箱体转动带来的加速度。
      一阶模态频率 ω_s² = g·k·tanh(k·h)，k = 1.845/R。
   3) 液面按“面积守恒”绘制：在碗内用倾斜直线截取多边形，二分求液面高度。
   ===================================================================== */

const G = 9.81;

const P = {
  boxW: 0.200,   // m
  boxH: 0.200,   // m（题面只给宽度，高度取 20 cm 以便容纳 6 cm 碗）
  boxM: 1.000,   // kg
  bowlR: 0.060,  // m
  bowlH: 0.060,  // m
  bowlM: 0.060,  // kg（一次性汤碗约 60 g）
  fill: 0.80,    // 装汤 80%
  rho: 1030,     // kg/m³（汤的密度，略高于水）
  gap: 0.005,    // 碗底到箱底的间隙 m
  zetaBox: 0.08, // 箱体摆动阻尼比
  zetaSlosh: 0.10, // 液面晃动阻尼比
  muBowl: 0.50,  // 碗底与箱底的动摩擦系数（自由滑动模式，统一取 0.5）
  stopAngle: Math.PI / 3, // 箱体摆动机械限位（±60°，撞到车体后视为完全非弹性）
};

// 数值保护：液面与箱体角度的上限，防止极端输入下三角函数绕圈
const LIMIT_PSI = 1.25;   // rad
const LIMIT_TH = Math.PI / 3;

function derive() {
  const soupH = P.fill * P.bowlH;
  const soupV = Math.PI * P.bowlR * P.bowlR * soupH;
  const soupM = soupV * P.rho;

  const bowlTop = P.boxH - P.gap - P.bowlH;
  const bowlCy = bowlTop + P.bowlH / 2;
  const soupCy = bowlTop + soupH / 2;

  const M = P.boxM + P.bowlM + soupM;
  const L = (P.boxM * (P.boxH / 2) + P.bowlM * bowlCy + soupM * soupCy) / M;

  const Ibox = P.boxM * (P.boxW ** 2 + P.boxH ** 2) / 12 + P.boxM * (P.boxH / 2) ** 2;
  const Ibowl = P.bowlM * (3 * P.bowlR ** 2 + P.bowlH ** 2) / 12 + P.bowlM * bowlCy ** 2;
  const Isoup = soupM * (3 * P.bowlR ** 2 + soupH ** 2) / 12 + soupM * soupCy ** 2;
  const I = Ibox + Ibowl + Isoup;

  const wn = Math.sqrt(M * G * L / I);
  const c = 2 * P.zetaBox * wn * I;

  const k = 1.845 / P.bowlR;
  const ws = Math.sqrt(G * k * Math.tanh(k * soupH));
  const cs = 2 * P.zetaSlosh * ws;

  return {
    soupH, soupM, soupV, bowlTop, bowlCy, soupCy,
    bowlH: P.bowlH, bowlR: P.bowlR,
    bowlMax: P.boxW / 2 - P.bowlR - 0.008 - 0.002,   // 碗心可移动的半行程（含壁厚与 2 mm 余量）
    M, L, I, wn, c, ws, cs,
    freeboard: P.bowlH - soupH,
    spillAngleDeg: Math.atan((P.bowlH - soupH) / P.bowlR) * 180 / Math.PI,
  };
}

const D = derive();

/* ---------- 加速度输入 ---------- */
// 返回 t 时刻的车厢加速度（m/s²），正方向 = 车头方向
function accelAt(t, plan) {
  const T = plan.T;
  if (t <= 0 || t >= T) return 0;
  const A = plan.dir * plan.dv / T;         // 平均值
  if (plan.shape === 'step') return A;
  // 速度按 smoothstep 过渡：加速度为 6u(1-u)，均值仍为 A，峰值 1.5A，起止为 0
  const u = t / T;
  return A * 6 * u * (1 - u);
}

function peakAccel(plan) {
  const A = Math.abs(plan.dv / plan.T);
  return plan.shape === 'step' ? A : 1.5 * A;
}

/* ---------- 运动方程 ---------- */
// 碗内的汤碗可左右移动（xb），整机质心随之偏移：L、I 与重力/惯性力矩都跟着变
function geometry(xb) {
  const mB = P.bowlM + D.soupM;             // 碗 + 汤
  const Mtot = P.boxM + mB;
  const xcm = mB * xb / Mtot;               // 质心横向偏移（箱体系，向右为正）
  const ycm = (P.boxM * (P.boxH / 2) + mB * D.bowlCy) / Mtot;  // 质心到悬挂点的垂距
  const I = D.I + mB * xb * xb;             // 平行轴：横向偏移带来的附加转动惯量
  return { Mtot, xcm, ycm, I };
}

function derivs(s, t, plan) {
  const a = accelAt(t, plan);
  const locked = !!(plan && plan.locked);
  const xb = Number.isFinite(s.xb) ? s.xb : 0;
  const g0 = geometry(xb);

  // 锁止：箱体与车身固连，在车身坐标系里 θ 恒为 0，只有液体在晃
  const th = locked ? 0 : s.th;
  const w = locked ? 0 : s.w;

  const dth = locked ? 0 : w;
  // 质心在 (xcm, ycm) 时的重力力矩 + 惯性力矩
  const tau =
    g0.Mtot * G * (g0.xcm * Math.cos(th) - g0.ycm * Math.sin(th)) +
    g0.Mtot * a * (g0.xcm * Math.sin(th) + g0.ycm * Math.cos(th));
  const dthdd = locked ? 0 : (tau - D.c * w) / g0.I;

  // 碗内液体的等效质心到悬挂点的距离
  const rb = D.soupCy;
  // 箱体转动在液体质心处产生的水平加速度
  const abx = rb * (Math.sin(th) * w * w - Math.cos(th) * dthdd);
  const awx = a + abx;

  // 有效重力（世界系，y 向下）：重力 - 加速度
  const gx = -awx, gy = G;
  // 转到碗体坐标（旋转 -θ）
  const c = Math.cos(th), sn = Math.sin(th);
  const gxl = gx * c + gy * sn;
  const gyl = -gx * sn + gy * c;
  let psiEq = Math.atan2(-gxl, gyl);
  // 有效重力接近水平（或翻转）时，液面平衡角失去意义，做限幅
  if (gyl < 1.0) psiEq = Math.sign(psiEq || 1) * (Math.PI / 2);
  psiEq = Math.max(-LIMIT_PSI, Math.min(LIMIT_PSI, psiEq));

  const dpsi = s.psid;
  const dpsidd = D.ws * D.ws * (psiEq - s.psi) - D.cs * s.psid;

  // 汤碗的水平自由度：只受箱底的有效重力分量与摩擦力驱动
  let dxb = 0, dvxb = 0;
  const mode = (plan && plan.bowlMode) || 'fixed';
  if (mode === 'free') {
    const vx = Number.isFinite(s.vxb) ? s.vxb : 0;
    let acc = gxl;
    const fric = P.muBowl * Math.abs(gyl);
    if (Math.abs(vx) < 1e-3) {
      if (Math.abs(acc) <= fric) acc = 0;
      else acc -= Math.sign(acc) * fric;
    } else {
      acc -= Math.sign(vx) * fric;
    }
    dxb = vx;
    dvxb = acc;
  }

  return { dth, dthdd, dpsi, dpsidd, a, psiEq, dxb, dvxb };
}

function advance(s, dt, t, plan) {
  const stage = (k, f) => ({
    th: s.th + k.dth * f, w: s.w + k.dthdd * f,
    psi: s.psi + k.dpsi * f, psid: s.psid + k.dpsidd * f,
    xb: (s.xb || 0) + (k.dxb || 0) * f,
    vxb: (s.vxb || 0) + (k.dvxb || 0) * f,
  });
  const k1 = derivs(s, t, plan);
  const s2 = stage(k1, dt / 2);
  const k2 = derivs(s2, t + dt / 2, plan);
  const s3 = stage(k2, dt / 2);
  const k3 = derivs(s3, t + dt / 2, plan);
  const s4 = stage(k3, dt);
  const k4 = derivs(s4, t + dt, plan);

  s.th += dt * (k1.dth + 2 * k2.dth + 2 * k3.dth + k4.dth) / 6;
  s.w += dt * (k1.dthdd + 2 * k2.dthdd + 2 * k3.dthdd + k4.dthdd) / 6;
  s.psi += dt * (k1.dpsi + 2 * k2.dpsi + 2 * k3.dpsi + k4.dpsi) / 6;
  s.psid += dt * (k1.dpsidd + 2 * k2.dpsidd + 2 * k3.dpsidd + k4.dpsidd) / 6;

  // 汤碗的自由度
  const mode = (plan && plan.bowlMode) || 'fixed';
  if (mode === 'free') {
    s.xb = (s.xb || 0) + dt * (k1.dxb + 2 * k2.dxb + 2 * k3.dxb + k4.dxb) / 6;
    s.vxb = (s.vxb || 0) + dt * (k1.dvxb + 2 * k2.dvxb + 2 * k3.dvxb + k4.dvxb) / 6;
    if (s.xb > D.bowlMax) { s.xb = D.bowlMax; s.vxb = 0; }
    if (s.xb < -D.bowlMax) { s.xb = -D.bowlMax; s.vxb = 0; }
  } else if (mode === 'center') {
    s.xb = 0; s.vxb = 0;
  } else {
    const x0 = Number.isFinite(plan && plan.bowlX) ? plan.bowlX : 0;
    s.xb = Math.max(-D.bowlMax, Math.min(D.bowlMax, x0));
    s.vxb = 0;
  }

  // 机械限位：箱体摆到极限视为撞上车体，非弹性停住
  if (Math.abs(s.th) > P.stopAngle) {
    s.th = Math.sign(s.th) * P.stopAngle;
    s.w = 0;
    s.hit = true;
  }
  // 数值保护
  if (Math.abs(s.psi) > LIMIT_PSI) {
    s.psi = Math.sign(s.psi) * LIMIT_PSI;
    s.psid = 0;
  }

  const a = accelAt(t + dt, plan);
  s.v += a * dt;
  s.dist += s.v * dt;
  s.t = t + dt;
  return s;
}

// 纯函数版本，便于在 Node 里做数值校验
function simulate(plan, opts) {
  const dt = (opts && opts.dt) || 1 / 600;
  const until = (opts && opts.until) || plan.T + 3;
  const s = { th: 0, w: 0, psi: 0, psid: 0, v: 0, dist: 0, t: 0, xb: (plan && plan.bowlX) || 0, vxb: 0 };
  let maxTh = 0, maxPsi = 0, maxA = 0, minClear = Infinity, maxX = Math.abs(s.xb);
  while (s.t < until) {
    const a = Math.abs(accelAt(s.t, plan));
    if (a > maxA) maxA = a;
    advance(s, dt, s.t, plan);
    maxTh = Math.max(maxTh, Math.abs(s.th));
    maxPsi = Math.max(maxPsi, Math.abs(s.psi));
    maxX = Math.max(maxX, Math.abs(s.xb || 0));
    const clear = D.bowlH - (D.soupH + Math.abs(Math.tan(s.psi)) * P.bowlR);
    minClear = Math.min(minClear, clear);
  }
  return { maxTh, maxPsi, maxA, minClear, maxX, end: s };
}

/* ---------- 液面几何（面积守恒，供绘制与校验） ---------- */
function clipHalf(poly, f) {
  const out = [];
  for (let i = 0; i < poly.length; i++) {
    const A = poly[i], B = poly[(i + 1) % poly.length];
    const fa = f(A), fb = f(B);
    if (fa >= 0) out.push(A);
    if ((fa >= 0) !== (fb >= 0)) {
      const t = fa / (fa - fb);
      out.push([A[0] + (B[0] - A[0]) * t, A[1] + (B[1] - A[1]) * t]);
    }
  }
  return out;
}

function polyArea(poly) {
  let a = 0;
  for (let i = 0; i < poly.length; i++) {
    const p = poly[i], q = poly[(i + 1) % poly.length];
    a += p[0] * q[1] - q[0] * p[1];
  }
  return Math.abs(a) / 2;
}

// psi: 液面相对碗底的倾角；返回 { y0, m, poly, clearance }
// poly 为碗内液体多边形，坐标原点在碗口中点，x∈[-R,R]，y∈[0,H]
function liquidGeom(psi) {
  const R = P.bowlR, H = P.bowlH;
  const target = 2 * R * D.soupH;
  const m = Math.tan(psi);
  const rect = [[-R, 0], [R, 0], [R, H], [-R, H]];
  const below = (y0) => (p) => (p[1] - y0 - m * p[0]);
  const areaAt = (y0) => polyArea(clipHalf(rect, below(y0)));

  let lo = -H * 2, hi = H * 2;
  for (let i = 0; i < 42; i++) {
    const mid = (lo + hi) / 2;
    if (areaAt(mid) > target) lo = mid; else hi = mid;
  }
  const y0 = (lo + hi) / 2;
  const poly = clipHalf(rect, below(y0));
  // y0 是液面到碗口的距离；倾斜后靠高一侧的液面抬升 |m|·R
  const clearance = y0 - Math.abs(m) * R;
  return { y0, m, poly, clearance };
}

/* =====================================================================
   以下为界面与绘制部分（浏览器环境）
   ===================================================================== */
if (typeof document !== 'undefined') {
  const $ = (id) => document.getElementById(id);

  const ui = {
    dv: $('dv'), dvRange: $('dv-range'),
    dt: $('dt'), dtRange: $('dt-range'),
    dir: $('seg-dir'), shape: $('seg-shape'), lock: $('seg-lock'), bowl: $('seg-bowl'),
    run: $('run'), reset: $('reset'), hint: $('hint'),
    hudA: $('hud-a'), hudV: $('hud-v'),
    note: $('stage-note'), clock: $('clock'),
    rAmax: $('r-amax'), rTh: $('r-th'), rPsi: $('r-psi'), rClear: $('r-clear'), rSpill: $('r-spill'),
    rX: $('r-xb'),
  };

  let plan = { dv: 10 / 3.6, T: 0.8, dir: 1, shape: 'smooth', locked: false, bowlMode: 'fixed', bowlX: 0 };
  let state = { th: 0, w: 0, psi: 0, psid: 0, v: 0, dist: 0, t: 0, xb: 0, vxb: 0 };
  let bowlX = 0;                                  // 固定模式下由拖动设定的偏移
  const view = { pivot: { x: 0, y: 0 }, px: 1, th: 0 };
  let samples = [];
  let running = false;
  let metrics = { maxTh: 0, maxPsi: 0, maxA: 0, minClear: Infinity, maxX: 0, tTh: 0, tPsi: 0 };
  let peaks = null;                               // 运行结束后的极值标注
  let geom = { y0: D.soupH, m: 0, poly: [], clearance: D.freeboard };

  /* ---------------- 画布 ---------------- */
  const scene = { canvas: $('scene'), ctx: null, W: 0, H: 0, dpr: 1 };
  const chart = { canvas: $('chart'), ctx: null, W: 0, H: 0, dpr: 1 };

  function fit(c) {
    const dpr = Math.max(1, Math.min(2.5, window.devicePixelRatio || 1));
    const r = c.canvas.getBoundingClientRect();
    c.W = Math.max(320, Math.round(r.width));
    c.H = Math.max(180, Math.round(r.height));
    c.dpr = dpr;
    c.canvas.width = Math.round(c.W * dpr);
    c.canvas.height = Math.round(c.H * dpr);
    c.ctx = c.canvas.getContext('2d');
  }

  function fitAll() {
    fit(scene);
    fit(chart);
    render();
    drawChart();
  }
  window.addEventListener('resize', fitAll);

  /* ---------------- 主视图 ---------------- */
  function render() {
    const { ctx, W, H } = scene;
    if (!ctx) return;
    const px = H / 0.60;                 // 视野高度 0.6 m
    const pivot = { x: W * 0.5, y: H * 0.135 };
    const lockedNow = !!(ui.lock && ui.lock.dataset.v === 'locked');
    const xb = state.xb || 0;
    view.pivot = pivot; view.px = px; view.th = state.th;

    ctx.setTransform(scene.dpr, 0, 0, scene.dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);

    /* 背景 */
    const bg = ctx.createLinearGradient(0, 0, 0, H);
    bg.addColorStop(0, '#0d1113');
    bg.addColorStop(1, '#070909');
    ctx.fillStyle = bg;
    ctx.fillRect(0, 0, W, H);

    /* 路面 + 滚动虚线（表示车速） */
    const roadY = H - 34;
    ctx.strokeStyle = 'rgba(255,255,255,.08)';
    ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(0, roadY); ctx.lineTo(W, roadY); ctx.stroke();

    const spacing = 78;
    const off = ((state.dist * px) % spacing + spacing) % spacing;
    ctx.strokeStyle = 'rgba(255,255,255,.16)';
    ctx.lineWidth = 2;
    for (let x = -spacing + off; x < W + spacing; x += spacing) {
      ctx.beginPath(); ctx.moveTo(x, roadY + 9); ctx.lineTo(x + 34, roadY + 9); ctx.stroke();
    }

    /* 悬挂点竖直线 */
    ctx.setLineDash([5, 7]);
    ctx.strokeStyle = 'rgba(255,255,255,.14)';
    ctx.beginPath(); ctx.moveTo(pivot.x, pivot.y - 24); ctx.lineTo(pivot.x, H - 60); ctx.stroke();
    ctx.setLineDash([]);

    /* 碗中心的水平参考线（世界系水平） */
    const bowlCx = pivot.x + (xb * Math.cos(state.th) - D.soupCy * Math.sin(state.th)) * px;
    const bowlCy = pivot.y + (xb * Math.sin(state.th) + D.soupCy * Math.cos(state.th)) * px;
    ctx.setLineDash([3, 6]);
    ctx.strokeStyle = 'rgba(232,163,61,.28)';
    ctx.beginPath(); ctx.moveTo(28, bowlCy); ctx.lineTo(W - 28, bowlCy); ctx.stroke();
    ctx.setLineDash([]);

    /* 箱体（旋转坐标系） */
    ctx.save();
    ctx.translate(pivot.x, pivot.y);
    ctx.rotate(state.th);
    ctx.scale(px, px);

    const t = 0.008;      // 壁厚
    const Wb = P.boxW, Hb = P.boxH;

    // 外壳
    roundRect(ctx, -Wb / 2, 0, Wb, Hb, 0.014);
    ctx.fillStyle = '#23272b';
    ctx.fill();
    ctx.lineWidth = 2 / px;
    ctx.strokeStyle = 'rgba(4,255,0,.55)';
    ctx.stroke();

    // 内腔
    roundRect(ctx, -Wb / 2 + t, t, Wb - 2 * t, Hb - 2 * t, 0.010);
    ctx.fillStyle = '#151a1d';
    ctx.fill();

    // 箱体中心参考线（看汤碗是否居中）
    ctx.setLineDash([0.008, 0.010]);
    ctx.strokeStyle = 'rgba(255,255,255,.16)';
    ctx.lineWidth = 1 / px;
    ctx.beginPath(); ctx.moveTo(0, t + 0.004); ctx.lineTo(0, Hb - t - 0.004); ctx.stroke();
    ctx.setLineDash([]);

    // 汤碗
    const bowlTop = D.bowlTop;
    roundRect(ctx, xb - P.bowlR, bowlTop, 2 * P.bowlR, P.bowlH, 0.006);
    ctx.fillStyle = 'rgba(214,222,228,.10)';
    ctx.fill();
    ctx.lineWidth = 1.6 / px;
    ctx.strokeStyle = 'rgba(214,222,228,.55)';
    ctx.stroke();

    // 汤（面积守恒的多边形，坐标原点在碗顶中点）
    geom = liquidGeom(state.psi);
    ctx.save();
    ctx.translate(xb, bowlTop);
    // 让汤被碗壁裁掉，避免圆角处溢出
    roundRect(ctx, -P.bowlR, 0, 2 * P.bowlR, P.bowlH, 0.006);
    ctx.clip();
    if (geom.poly.length > 2) {
      ctx.beginPath();
      ctx.moveTo(geom.poly[0][0], geom.poly[0][1]);
      for (let i = 1; i < geom.poly.length; i++) ctx.lineTo(geom.poly[i][0], geom.poly[i][1]);
      ctx.closePath();
      const g = ctx.createLinearGradient(0, 0, 0, P.bowlH);
      g.addColorStop(0, 'rgba(240,176,74,.95)');
      g.addColorStop(1, 'rgba(196,120,34,.95)');
      ctx.fillStyle = g;
      ctx.fill();

      // 液面线：取落在液面方程 y = y0 + m·x 上的两个端点
      const onSurf = geom.poly.filter(p => Math.abs(p[1] - (geom.y0 + geom.m * p[0])) < 1e-9);
      if (onSurf.length >= 2) {
        const s0 = onSurf[0], s1 = onSurf[onSurf.length - 1];
        ctx.beginPath();
        ctx.moveTo(s0[0], s0[1]);
        ctx.lineTo(s1[0], s1[1]);
        ctx.lineWidth = 2.4 / px;
        ctx.strokeStyle = geom.clearance < 0 ? 'rgba(255,120,90,.95)' : 'rgba(255,214,140,.95)';
        ctx.stroke();
      }
    }
    ctx.restore();

    // 箱体尺寸标注（在箱内画，保持随箱旋转）
    ctx.restore();

    /* 悬挂支架（屏幕系，不随箱旋转） */
    ctx.fillStyle = '#2c3338';
    roundRect(ctx, pivot.x - 26, pivot.y - 22, 52, 12, 5);
    ctx.fill();
    ctx.beginPath();
    ctx.arc(pivot.x, pivot.y, 7, 0, Math.PI * 2);
    ctx.fillStyle = '#0a0d0e';
    ctx.fill();
    ctx.lineWidth = 2.5;
    ctx.strokeStyle = 'rgba(4,255,0,.8)';
    ctx.stroke();
    ctx.beginPath();
    ctx.arc(pivot.x, pivot.y, 2.2, 0, Math.PI * 2);
    ctx.fillStyle = 'rgba(4,255,0,.9)';
    ctx.fill();

    /* 锁止时把支点画成方形的固定夹 */
    if (lockedNow) {
      ctx.fillStyle = 'rgba(232,163,61,.95)';
      ctx.fillRect(pivot.x - 6, pivot.y - 6, 12, 12);
      ctx.strokeStyle = 'rgba(10,13,14,.9)';
      ctx.lineWidth = 1.5;
      ctx.strokeRect(pivot.x - 6, pivot.y - 6, 12, 12);
    }

    /* 加速度箭头 */
    const a = state.aNow || 0;
    if (Math.abs(a) > 0.02) {
      const len = Math.min(150, Math.abs(a) * 26 + 16);
      const dir = Math.sign(a);
      const y0 = pivot.y - 46;
      const x0 = pivot.x - (dir > 0 ? 0 : 0);
      ctx.strokeStyle = dir > 0 ? 'rgba(4,255,0,.85)' : 'rgba(255,150,110,.9)';
      ctx.fillStyle = ctx.strokeStyle;
      ctx.lineWidth = 3;
      ctx.beginPath();
      ctx.moveTo(x0, y0);
      ctx.lineTo(x0 + dir * len, y0);
      ctx.stroke();
      ctx.beginPath();
      ctx.moveTo(x0 + dir * len, y0);
      ctx.lineTo(x0 + dir * (len - 12), y0 - 7);
      ctx.lineTo(x0 + dir * (len - 12), y0 + 7);
      ctx.closePath();
      ctx.fill();

      ctx.font = '600 13px "Noto Sans SC",system-ui,sans-serif';
      ctx.textAlign = dir > 0 ? 'left' : 'right';
      ctx.fillText(`a = ${Math.abs(a).toFixed(2)} m/s²`, x0 + dir * (len + 10), y0 + 5);
    }

    /* 角度弧 */
    if (Math.abs(state.th) > 0.01) {
      const r = 74;
      ctx.beginPath();
      ctx.strokeStyle = 'rgba(4,255,0,.5)';
      ctx.lineWidth = 1.5;
      const a0 = Math.PI / 2, a1 = Math.PI / 2 + state.th;
      ctx.arc(pivot.x, pivot.y, r, Math.min(a0, a1), Math.max(a0, a1));
      ctx.stroke();
      ctx.font = '600 12px "Noto Sans SC",system-ui,sans-serif';
      ctx.fillStyle = 'rgba(4,255,0,.85)';
      ctx.textAlign = 'left';
      const mid = (a0 + a1) / 2;
      ctx.fillText(`${(state.th * 180 / Math.PI).toFixed(1)}°`,
        pivot.x + Math.cos(mid) * (r + 16), pivot.y + Math.sin(mid) * (r + 16));
    }

    /* 碗口余量提示 */
    if (geom.clearance < 0) {
      ctx.font = '600 13px "Noto Sans SC",system-ui,sans-serif';
      ctx.fillStyle = '#ff8f6b';
      ctx.textAlign = 'center';
      ctx.fillText('液面越过碗口', bowlCx, bowlCy + 92);
    }

    /* 约束状态标签（放左下角，避开顶部 HUD） */
    ctx.font = '600 12px "Noto Sans SC",system-ui,sans-serif';
    ctx.textAlign = 'left';
    ctx.fillStyle = lockedNow ? 'rgba(232,163,61,.9)' : 'rgba(4,255,0,.65)';
    ctx.fillText(lockedNow ? '箱体锁止 · 与车身固连' : '悬挂 · 顶边中点自由摆动', 18, H - 44);

    const modeKey = (ui.bowl && ui.bowl.dataset.v) || 'fixed';
    const modeTxt = modeKey === 'free' ? '自由滑动' : (modeKey === 'center' ? '自动居中' : '固定');
    const cm = xb * 100;
    const sign = cm > 0.05 ? '+' : (cm < -0.05 ? '−' : '±');
    ctx.fillStyle = 'rgba(255,255,255,.5)';
    const dragTxt = modeKey === 'center' ? '' : '（可拖动）';
    const slideTxt = modeKey === 'free' ? '，μ=0.5：加速度超过 0.49 g 才会滑' : '';
    ctx.fillText(`汤碗 ${modeTxt} · 偏移 ${sign}${Math.abs(cm).toFixed(1)} cm${dragTxt}${slideTxt}`, 18, H - 22);
  }

  function roundRect(ctx, x, y, w, h, r) {
    const rr = Math.min(r, w / 2, h / 2);
    ctx.beginPath();
    ctx.moveTo(x + rr, y);
    ctx.lineTo(x + w - rr, y);
    ctx.quadraticCurveTo(x + w, y, x + w, y + rr);
    ctx.lineTo(x + w, y + h - rr);
    ctx.quadraticCurveTo(x + w, y + h, x + w - rr, y + h);
    ctx.lineTo(x + rr, y + h);
    ctx.quadraticCurveTo(x, y + h, x, y + h - rr);
    ctx.lineTo(x, y + rr);
    ctx.quadraticCurveTo(x, y, x + rr, y);
    ctx.closePath();
  }

  /* ---------------- 图表 ---------------- */
  function drawChart() {
    const { ctx, W, H } = chart;
    if (!ctx) return;
    ctx.setTransform(chart.dpr, 0, 0, chart.dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);

    const padL = 46, padR = 12, padT = 10, padB = 16;
    const x0 = padL, x1 = W - padR, y0 = padT, y1 = H - padB;
    const midY = (y0 + y1) / 2;

    ctx.strokeStyle = 'rgba(255,255,255,.10)';
    ctx.lineWidth = 1;
    ctx.beginPath(); ctx.moveTo(x0, midY); ctx.lineTo(x1, midY); ctx.stroke();

    ctx.fillStyle = 'rgba(255,255,255,.35)';
    ctx.font = '11px "Noto Sans SC",system-ui,sans-serif';
    ctx.textAlign = 'right';
    ctx.fillText('0°', x0 - 8, midY + 4);

    const span = plan.T + 3;
    if (samples.length > 1) {
      const sx = (t) => x0 + (x1 - x0) * (t / span);
      let peakAbs = 20;
      for (const s of samples) peakAbs = Math.max(peakAbs, Math.abs(s.th), Math.abs(s.psi));
      const scale = Math.min(90, Math.ceil(peakAbs / 15) * 15); // 自适应量程，15° 一档
      const sy = (deg) => midY - Math.max(-1, Math.min(1, deg / scale)) * (midY - y0 - 4);

      ctx.fillStyle = 'rgba(255,255,255,.35)';
      ctx.font = '11px "Noto Sans SC",system-ui,sans-serif';
      ctx.textAlign = 'right';
      ctx.fillText(`±${scale}°`, x0 - 8, y0 + 10);

      // 加速度区间底色
      const tx0 = sx(0), tx1 = sx(Math.min(plan.T, span));
      ctx.fillStyle = 'rgba(4,255,0,.05)';
      ctx.fillRect(tx0, y0, tx1 - tx0, y1 - y0);

      // θ：整条绿色
      ctx.beginPath();
      samples.forEach((s, i) => {
        const x = sx(s.t), y = sy(s.th);
        if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      });
      ctx.strokeStyle = 'rgba(4,255,0,.9)';
      ctx.lineWidth = 1.8;
      ctx.stroke();

      // φ：越过碗沿的时段画成红色（按溢流阈值分段）
      const spillDeg = Math.atan(D.freeboard / P.bowlR) * 180 / Math.PI;
      const COL_PSI = 'rgba(232,163,61,.95)';
      const COL_HOT = 'rgba(255,86,64,.95)';
      ctx.lineWidth = 1.8;
      let hot = null, started = false;
      for (let i = 1; i < samples.length; i++) {
        const a = samples[i - 1], b = samples[i];
        const nowHot = Math.abs(a.psi) > spillDeg || Math.abs(b.psi) > spillDeg;
        if (hot === null || nowHot !== hot) {
          if (hot !== null) { ctx.strokeStyle = hot ? COL_HOT : COL_PSI; ctx.stroke(); }
          ctx.beginPath();
          ctx.moveTo(sx(a.t), sy(a.psi));
          hot = nowHot;
        }
        ctx.lineTo(sx(b.t), sy(b.psi));
      }
      if (hot !== null) { ctx.strokeStyle = hot ? COL_HOT : COL_PSI; ctx.stroke(); }

      // 溢流阈值虚线
      ctx.setLineDash([3, 4]);
      ctx.strokeStyle = 'rgba(255,86,64,.35)';
      ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(x0, sy(spillDeg)); ctx.lineTo(x1, sy(spillDeg)); ctx.stroke();
      ctx.beginPath(); ctx.moveTo(x0, sy(-spillDeg)); ctx.lineTo(x1, sy(-spillDeg)); ctx.stroke();
      ctx.setLineDash([]);

      // 运行结束后标注两条曲线的极值点
      if (peaks) {
        const mark = (t, deg, text, color) => {
          const x = sx(t), y = sy(deg);
          ctx.beginPath();
          ctx.arc(x, y, 4.5, 0, Math.PI * 2);
          ctx.fillStyle = '#080a0b';
          ctx.fill();
          ctx.lineWidth = 2;
          ctx.strokeStyle = color;
          ctx.stroke();
          ctx.font = '600 11px "Noto Sans SC",system-ui,sans-serif';
          const left = x > (x0 + x1) / 2;
          ctx.textAlign = left ? 'right' : 'left';
          ctx.fillStyle = color;
          ctx.fillText(text, x + (left ? -8 : 8), y - 8);
        };
        mark(peaks.th.t, peaks.th.v, `θmax ${peaks.th.v.toFixed(1)}°`, 'rgba(4,255,0,.95)');
        mark(peaks.ps.t, peaks.ps.v, `φmax ${peaks.ps.v.toFixed(1)}°`, peaks.ps.spill ? COL_HOT : COL_PSI);
      }
    }

    ctx.strokeStyle = 'rgba(255,255,255,.12)';
    ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x0, y1); ctx.stroke();

    ctx.fillStyle = 'rgba(255,255,255,.35)';
    ctx.textAlign = 'left';
    ctx.fillText(`0`, x0 + 2, H - 4);
    ctx.textAlign = 'right';
    ctx.fillText(`${span.toFixed(1)} s`, x1, H - 4);
  }

  /* ---------------- 运行控制 ---------------- */
  let lastTs = 0, acc = 0;
  const DT = 1 / 600;

  function resetAll() {
    running = false;
    const mode = (ui.bowl && ui.bowl.dataset.v) || 'fixed';
    state = { th: 0, w: 0, psi: 0, psid: 0, v: 0, dist: 0, t: 0, xb: mode === 'center' ? 0 : bowlX, vxb: 0 };
    samples = [];
    metrics = { maxTh: 0, maxPsi: 0, maxA: 0, minClear: Infinity, maxX: 0, tTh: 0, tPsi: 0 };
    peaks = null;
    ui.run.disabled = false;
    ui.run.textContent = '开始模拟';
    ui.note.classList.remove('on');
    ui.note.textContent = '';
    setReadouts(null);
    ui.hudA.textContent = '0.00';
    ui.hudV.textContent = '0.00';
    ui.clock.textContent = 't = 0.00 s';
    render();
    drawChart();
  }

  function start() {
    const kmh = Math.max(1, Math.min(40, Number(ui.dv.value) || 0));
    plan = {
      dv: kmh / 3.6,                       // 界面按 km/h 输入，内部换算成 m/s
      T: Math.max(0.05, Number(ui.dt.value) || 0.5),
      dir: Number(ui.dir.dataset.v) || 1,
      shape: ui.shape.dataset.v || 'smooth',
      locked: ui.lock.dataset.v === 'locked',
      bowlMode: ui.bowl.dataset.v || 'fixed',
      bowlX: bowlX,
    };
    plan.dv = Math.max(0.05, Math.min(12, plan.dv));

    state = { th: 0, w: 0, psi: 0, psid: 0, v: 0, dist: 0, t: 0, xb: plan.bowlMode === 'center' ? 0 : bowlX, vxb: 0 };
    samples = [];
    metrics = { maxTh: 0, maxPsi: 0, maxA: 0, minClear: Infinity, maxX: Math.abs(state.xb), tTh: 0, tPsi: 0 };
    peaks = null;
    running = true;
    acc = 0;
    lastTs = 0;
    ui.run.disabled = true;
    ui.run.textContent = '运行中…';
    ui.note.classList.remove('on');
    setReadouts(null);
    requestAnimationFrame(tick);
  }

  function tick(ts) {
    if (!running) return;
    if (!lastTs) lastTs = ts;
    let dtReal = (ts - lastTs) / 1000;
    lastTs = ts;
    dtReal = Math.min(0.05, Math.max(0, dtReal));
    acc += dtReal;

    let steps = 0;
    while (acc >= DT && steps < 400) {
      advance(state, DT, state.t, plan);
      acc -= DT;
      steps++;
      const a = Math.abs(accelAt(state.t, plan));
      if (a > metrics.maxA) metrics.maxA = a;
      if (Math.abs(state.th) > metrics.maxTh) { metrics.maxTh = Math.abs(state.th); metrics.tTh = state.t; }
      if (Math.abs(state.psi) > metrics.maxPsi) { metrics.maxPsi = Math.abs(state.psi); metrics.tPsi = state.t; }
      const clear = D.bowlH - (D.soupH + Math.abs(Math.tan(state.psi)) * P.bowlR);
      metrics.minClear = Math.min(metrics.minClear, clear);
      metrics.maxX = Math.max(metrics.maxX, Math.abs(state.xb || 0));
    }

    state.aNow = accelAt(state.t, plan);

    // 采样曲线
    if (!samples.length || state.t - samples[samples.length - 1].t > 1 / 120) {
      samples.push({ t: state.t, th: state.th * 180 / Math.PI, psi: state.psi * 180 / Math.PI });
    }

    // HUD
    ui.hudA.textContent = Math.abs(state.aNow).toFixed(2);
    ui.hudV.textContent = Math.abs(state.v).toFixed(2);
    ui.clock.textContent = `t = ${state.t.toFixed(2)} s`;

    if (metrics.minClear < 0 && !ui.note.classList.contains('on')) {
      ui.note.textContent = '液面越过碗口 · 溢流';
      ui.note.classList.add('on');
    }

    render();
    drawChart();

    if (state.t >= plan.T + 3) {
      running = false;
      ui.run.disabled = false;
      ui.run.textContent = '再跑一次';
      peaks = {
        th: { t: metrics.tTh, v: metrics.maxTh * 180 / Math.PI },
        ps: { t: metrics.tPsi, v: metrics.maxPsi * 180 / Math.PI, spill: metrics.minClear < 0 },
      };
      setReadouts(metrics);
      drawChart();
      return;
    }
    requestAnimationFrame(tick);
  }

  function setReadouts(m) {
    if (!m) {
      ui.rAmax.textContent = '—';
      ui.rTh.textContent = '—';
      ui.rPsi.textContent = '—';
      ui.rClear.textContent = '—';
      ui.rSpill.textContent = '—';
      ui.rSpill.className = '';
      if (ui.rX) ui.rX.textContent = '—';
      return;
    }
    ui.rAmax.textContent = m.maxA.toFixed(2) + ' m/s²';
    ui.rTh.textContent = (m.maxTh * 180 / Math.PI).toFixed(1) + '°';
    ui.rPsi.textContent = (m.maxPsi * 180 / Math.PI).toFixed(1) + '°';
    const cl = m.minClear * 1000;
    ui.rClear.textContent = (cl >= 0 ? cl.toFixed(1) : '−' + Math.abs(cl).toFixed(1)) + ' mm';
    ui.rClear.className = cl < 0 ? 'warn' : 'ok';
    ui.rSpill.textContent = cl < 0 ? '会溢流' : '不溢流';
    ui.rSpill.className = cl < 0 ? 'warn' : 'ok';
    if (ui.rX) ui.rX.textContent = ((m.maxX || 0) * 100).toFixed(1) + ' cm';
  }

  /* ---------------- 输入联动 ---------------- */
  function syncPair(num, range, cb) {
    const apply = (v, from) => {
      const val = Math.max(Number(num.min), Math.min(Number(num.max), Number(v) || 0));
      if (from !== 'num') num.value = val.toFixed(num.step.includes('.') ? 2 : 0);
      if (from !== 'range') range.value = val;
      cb();
    };
    num.addEventListener('input', () => apply(num.value, 'num'));
    range.addEventListener('input', () => apply(range.value, 'range'));
  }

  function updateHint() {
    const kmh = Math.max(1, Math.min(40, Number(ui.dv.value) || 0));
    const dt = Math.max(0.05, Number(ui.dt.value) || 0.5);
    const dv = kmh / 3.6;
    const avg = dv / dt;
    const shape = ui.shape.dataset.v;
    const peak = (shape === 'smooth' ? 1.5 : 1) * avg;
    const mode = ui.lock.dataset.v === 'locked' ? '锁止' : '悬挂';
    ui.hint.textContent = `${mode} · Δv ${dv.toFixed(2)} m/s · 平均 ${avg.toFixed(2)} m/s² · 峰值 ${peak.toFixed(2)} m/s²`;
  }

  function bindSeg(el) {
    el.addEventListener('click', (e) => {
      const b = e.target.closest('button');
      if (!b) return;
      [...el.querySelectorAll('button')].forEach(x => x.classList.toggle('on', x === b));
      el.dataset.v = b.dataset.v;
      if (el.id === 'seg-dir') ui.dir.dataset.v = b.dataset.v;
      if (el.id === 'seg-lock') resetAll();
      if (el.id === 'seg-bowl') resetAll();
      updateHint();
    });
  }

  syncPair(ui.dv, ui.dvRange, updateHint);
  syncPair(ui.dt, ui.dtRange, updateHint);
  bindSeg(ui.dir); bindSeg(ui.shape); bindSeg(ui.lock); bindSeg(ui.bowl);
  ui.dir.dataset.v = '1';
  ui.shape.dataset.v = 'smooth';
  ui.lock.dataset.v = 'free';
  ui.bowl.dataset.v = 'fixed';

  ui.run.addEventListener('click', start);
  ui.reset.addEventListener('click', resetAll);

  /* ---------------- 汤碗拖动（固定模式、未运行时） ---------------- */
  function toBody(ev) {
    const r = scene.canvas.getBoundingClientRect();
    const dx = (ev.clientX - r.left - view.pivot.x) / view.px;
    const dy = (ev.clientY - r.top - view.pivot.y) / view.px;
    const c = Math.cos(view.th), s = Math.sin(view.th);
    return { x: dx * c + dy * s, y: -dx * s + dy * c };
  }
  function onBowl(p) {
    const xb = state.xb || 0;
    return Math.abs(p.x - xb) <= P.bowlR + 0.015 &&
      p.y >= D.bowlTop - 0.025 && p.y <= D.bowlTop + P.bowlH + 0.025;
  }
  let dragging = false;
  scene.canvas.style.touchAction = 'none';
  scene.canvas.addEventListener('pointerdown', (ev) => {
    if (running || ui.bowl.dataset.v === 'center') return;
    if (!onBowl(toBody(ev))) return;
    dragging = true;
    if (scene.canvas.setPointerCapture) scene.canvas.setPointerCapture(ev.pointerId);
    scene.canvas.style.cursor = 'grabbing';
    ev.preventDefault();
  });
  scene.canvas.addEventListener('pointermove', (ev) => {
    if (!dragging) {
      if (!running && ui.bowl.dataset.v !== 'center') {
        scene.canvas.style.cursor = onBowl(toBody(ev)) ? 'grab' : 'default';
      }
      return;
    }
    const p = toBody(ev);
    bowlX = Math.max(-D.bowlMax, Math.min(D.bowlMax, p.x));
    state.xb = bowlX;
    state.vxb = 0;
    render();
    ev.preventDefault();
  });
  const endDrag = () => {
    if (!dragging) return;
    dragging = false;
    scene.canvas.style.cursor = 'grab';
  };
  scene.canvas.addEventListener('pointerup', endDrag);
  scene.canvas.addEventListener('pointercancel', endDrag);
  scene.canvas.addEventListener('pointerleave', endDrag);

  // 首次布局
  requestAnimationFrame(() => { fitAll(); updateHint(); });

  // 截图/演示用：index.html?demo=1 加载后自动开跑；?pose=1 冻结在倾斜姿态便于核对几何
  try {
    const qs = (typeof location !== 'undefined' && location.search) || '';
    if (/[?&]pose=1/.test(qs)) {
      state.th = 0.30; state.psi = 0.12; state.xb = 0.02; state.w = 0; state.psid = 0;
      render(); drawChart();
    } else if (/[?&]selftest=1/.test(qs)) {
      setTimeout(() => {
        // 可选覆盖参数：?selftest=1&dv=40&dt=0.3&lock=locked&bowl=free&dir=-1
        const q = (k) => { const m = qs.match(new RegExp('[?&]' + k + '=([^&]+)')); return m ? decodeURIComponent(m[1]) : null; };
        const dvq = q('dv'), dtq = q('dt'), lockq = q('lock'), bowlq = q('bowl'), dirq = q('dir');
        if (dvq) { ui.dv.value = dvq; ui.dvRange.value = dvq; }
        if (dtq) { ui.dt.value = dtq; ui.dtRange.value = dtq; }
        if (lockq) { ui.lock.dataset.v = lockq; [...ui.lock.children].forEach(b => b.classList.toggle('on', b.dataset.v === lockq)); }
        if (bowlq) { ui.bowl.dataset.v = bowlq; [...ui.bowl.children].forEach(b => b.classList.toggle('on', b.dataset.v === bowlq)); }
        if (dirq) { ui.dir.dataset.v = dirq; [...ui.dir.children].forEach(b => b.classList.toggle('on', String(b.dataset.v) === dirq)); }
        start();
        let ts = 1000;
        for (let i = 0; i < 480 && running; i++) { ts += 16.7; tick(ts); }
        document.title = 'ST|' + ui.clock.textContent + '|th ' + ui.rTh.textContent +
          '|psi ' + ui.rPsi.textContent + '|x ' + (ui.rX ? ui.rX.textContent : '-') +
          '|clear ' + ui.rClear.textContent + '|' + ui.rSpill.textContent;
      }, 80);
    } else if (/[?&]demo=1/.test(qs)) {
      setTimeout(start, 260);
    }
  } catch (e) { /* 忽略 */ }
}

/* Node 环境导出，便于数值校验 */
if (typeof module !== 'undefined' && module.exports) {
  module.exports = { P, D, derive, accelAt, peakAccel, derivs, advance, simulate, liquidGeom, clipHalf, polyArea };
}
