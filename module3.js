/* ================================================================
   module3.js — Módulo 3: Interpolación Numérica
   Escenario C: Curva de Precios de Alimentos Básicos — Bolivia
   Algoritmos: Lagrange · Newton (Diferencias Divididas) · Splines Cúbicos
================================================================ */

'use strict';

/* ── Instancia singleton del gráfico ─────────────────────── */
let _m3Chart = null;

/* ================================================================
   LECTURA Y VALIDACIÓN DE ENTRADAS
================================================================ */
function getM3Inputs() {
  const alg     = document.getElementById('m3-alg').value;
  const evalX   = parseFloat(document.getElementById('m3-evalx').value);
  const density = parseInt(document.getElementById('m3-density').value) || 100;

  if (isNaN(evalX))
    throw new Error('El punto de evaluación x debe ser un número válido.');

  /* getPoints3() definida en index.html — lee DOM y ordena por x */
  const pts = getPoints3();

  if (pts.length < 2)
    throw new Error('Se necesitan al menos 2 puntos de datos.');
  if (pts.some(p => isNaN(p.x) || isNaN(p.y)))
    throw new Error('Todos los puntos deben tener valores numéricos.');

  /* x sin repeticiones */
  for (let i = 1; i < pts.length; i++) {
    if (Math.abs(pts[i].x - pts[i - 1].x) < 1e-10)
      throw new Error(`Valor x duplicado (${pts[i].x}). Los días deben ser distintos.`);
  }

  if (alg === 'spline' && pts.length < 3)
    throw new Error('Splines Cúbicos requieren al menos 3 puntos.');

  return { alg, pts, evalX, density };
}

/* ================================================================
   ALGORITMO 1 — INTERPOLACIÓN DE LAGRANGE
   P(x) = Σᵢ yᵢ · Lᵢ(x)
   Lᵢ(x) = Πⱼ≠ᵢ (x − xⱼ) / (xᵢ − xⱼ)
   Grado: n−1  ·  Exacto en todos los nodos
================================================================ */
function _lagrangeEval(pts, x) {
  const n     = pts.length;
  let   value = 0;
  const basis = [];

  for (let i = 0; i < n; i++) {
    let num = 1, den = 1;
    for (let j = 0; j < n; j++) {
      if (j !== i) {
        num *= (x - pts[j].x);
        den *= (pts[i].x - pts[j].x);
      }
    }
    const Li     = num / den;
    const contrib = pts[i].y * Li;
    basis.push({ i, xi: pts[i].x, yi: pts[i].y, Li, contrib });
    value += contrib;
  }
  return { value, basis };
}

function _lagrangeCurve(pts, xs) {
  return xs.map(x => _lagrangeEval(pts, x).value);
}

/* ================================================================
   ALGORITMO 2 — INTERPOLACIÓN DE NEWTON
   Tabla de diferencias divididas (TDD):
     f[xᵢ]           = yᵢ
     f[xᵢ, xᵢ₊₁]    = (f[xᵢ₊₁] − f[xᵢ]) / (xᵢ₊₁ − xᵢ)
   Polinomio de Newton:
     P(x) = f[x₀] + f[x₀,x₁](x−x₀) + f[x₀,x₁,x₂](x−x₀)(x−x₁) + …
   Los coeficientes son la primera fila de la TDD.
================================================================ */
function _buildDD(pts) {
  const n  = pts.length;
  /* dd[i][j] = f[xᵢ, xᵢ₊₁, …, xᵢ₊ⱼ]  (orden j, nodo inicial i) */
  const dd = Array.from({ length: n }, (_, i) =>
    Array.from({ length: n - i }, (_, j) => (j === 0 ? pts[i].y : 0))
  );
  for (let j = 1; j < n; j++) {
    for (let i = 0; i < n - j; i++) {
      dd[i][j] = (dd[i + 1][j - 1] - dd[i][j - 1]) / (pts[i + j].x - pts[i].x);
    }
  }
  return dd;
}

function _newtonEval(pts, dd, x) {
  const n     = pts.length;
  let   value = 0;
  let   omega = 1;          /* ω_k(x) = (x−x₀)(x−x₁)…(x−xₖ₋₁) */
  const terms = [];

  for (let i = 0; i < n; i++) {
    const contrib = dd[0][i] * omega;
    terms.push({ order: i, coeff: dd[0][i], omega, contrib });
    value += contrib;
    if (i < n - 1) omega *= (x - pts[i].x);
  }
  return { value, terms };
}

function _newtonCurve(pts, dd, xs) {
  return xs.map(x => _newtonEval(pts, dd, x).value);
}

/* ================================================================
   ALGORITMO 3 — SPLINES CÚBICOS NATURALES (condición C²)
   n+1 nodos → n tramos cúbicos Sᵢ(x) = aᵢ + bᵢΔ + cᵢΔ² + dᵢΔ³
   Condiciones:
     · Interpolación:    Sᵢ(xᵢ)   = yᵢ
     · Continuidad C⁰:  Sᵢ(xᵢ₊₁) = yᵢ₊₁
     · Continuidad C¹:  Sᵢ'(xᵢ₊₁) = Sᵢ₊₁'(xᵢ₊₁)
     · Continuidad C²:  Sᵢ''(xᵢ₊₁) = Sᵢ₊₁''(xᵢ₊₁)
     · Natural:         S₀''(x₀) = Sₙ₋₁''(xₙ) = 0
   Resolución por el Algoritmo de Thomas (TDMA) sobre el sistema
   tridiagonal para los c_i (segundas derivadas / 2).
================================================================ */
function _buildSplines(pts) {
  const n = pts.length;
  const m = n - 1;              /* número de tramos */

  const h = Array.from({ length: m }, (_, i) => pts[i + 1].x - pts[i].x);
  if (h.some(hi => hi <= 0))
    throw new Error('Los puntos deben estar en orden ascendente sin x repetido.');

  /* ── Sistema tridiagonal para c[1]…c[n-2] ────────────── */
  /* c[0] = c[n-1] = 0  (spline natural)                    */
  const unkn = n - 2;
  const c    = Array(n).fill(0);

  if (unkn > 0) {
    /* Término independiente */
    const rhs = Array.from({ length: unkn }, (_, k) => {
      const i = k + 1;
      return 3 * ((pts[i + 1].y - pts[i].y) / h[i] - (pts[i].y - pts[i - 1].y) / h[i - 1]);
    });

    /* Diagonal principal: 2(hᵢ₋₁ + hᵢ) */
    const diagM = Array.from({ length: unkn }, (_, k) => 2 * (h[k] + h[k + 1]));

    /* Sub/súper-diagonal: hᵢ */
    const diagO = Array.from({ length: unkn - 1 }, (_, k) => h[k + 1]);

    /* Algoritmo de Thomas — pasada hacia adelante */
    const cp = [...diagM], dp = [...rhs];
    for (let i = 1; i < unkn; i++) {
      const w = diagO[i - 1] / cp[i - 1];
      cp[i] -= w * diagO[i - 1];
      dp[i] -= w * dp[i - 1];
    }

    /* Sustitución hacia atrás */
    const sol = Array(unkn).fill(0);
    sol[unkn - 1] = dp[unkn - 1] / cp[unkn - 1];
    for (let i = unkn - 2; i >= 0; i--)
      sol[i] = (dp[i] - diagO[i] * sol[i + 1]) / cp[i];

    for (let i = 0; i < unkn; i++) c[i + 1] = sol[i];
  }

  /* ── Calcular b y d a partir de c ────────────────────── */
  const segs = Array.from({ length: m }, (_, i) => {
    const a = pts[i].y;
    const b = (pts[i + 1].y - pts[i].y) / h[i] - (h[i] / 3) * (2 * c[i] + c[i + 1]);
    const d = (c[i + 1] - c[i]) / (3 * h[i]);
    return { seg: i, xi: pts[i].x, xi1: pts[i + 1].x, h: h[i], a, b, c: c[i], d };
  });

  return { segs, c };
}

function _splineFind(segs, x) {
  /* Segmento activo para evaluar en x */
  if (x <= segs[0].xi)              return segs[0];
  if (x >= segs[segs.length - 1].xi1) return segs[segs.length - 1];
  for (let i = 0; i < segs.length; i++)
    if (x >= segs[i].xi && x <= segs[i].xi1) return segs[i];
  return segs[segs.length - 1];
}

function _splineEval(segs, x) {
  const s  = _splineFind(segs, x);
  const dx = x - s.xi;
  return s.a + s.b * dx + s.c * dx * dx + s.d * dx * dx * dx;
}

function _splineCurve(segs, xs) {
  return xs.map(x => _splineEval(segs, x));
}

/* ================================================================
   PUNTO DE ENTRADA PRINCIPAL
================================================================ */
function runModule3() {
  let inp;
  try { inp = getM3Inputs(); }
  catch (e) { _m3Error(e.message); return; }

  const { alg, pts, evalX, density } = inp;

  /* Puntos equiespaciados para la curva interpolada */
  const xMin   = pts[0].x;
  const xMax   = pts[pts.length - 1].x;
  const xRange = xMax - xMin;
  const xCurve = Array.from({ length: density }, (_, i) => xMin + (i / (density - 1)) * xRange);

  let result;
  try {
    if (alg === 'lagrange') {
      const evalRes = _lagrangeEval(pts, evalX);
      const yCurve  = _lagrangeCurve(pts, xCurve);
      result = { ...evalRes, yCurve, xCurve };

    } else if (alg === 'newton') {
      const dd      = _buildDD(pts);
      const evalRes = _newtonEval(pts, dd, evalX);
      const yCurve  = _newtonCurve(pts, dd, xCurve);
      result = { ...evalRes, dd, yCurve, xCurve };

    } else { /* spline */
      const { segs, c } = _buildSplines(pts);
      const value       = _splineEval(segs, evalX);
      const activeSeg   = _splineFind(segs, evalX);
      const yCurve      = _splineCurve(segs, xCurve);
      result = { value, segs, c, activeSeg, yCurve, xCurve };
    }
  } catch (e) {
    _m3Error(`Error en ${_m3Label(alg)}: ${e.message}`);
    return;
  }

  _m3RenderTable(result, pts, alg, evalX);
  _m3RenderChart(result, pts, alg, evalX);
  _m3RenderInterp(result, pts, alg, evalX);
  _m3ShowTab('m3-tbl');
}

/* ================================================================
   RENDERIZADO: TABLA DE COEFICIENTES / PROCESO
================================================================ */
function _m3RenderTable(result, pts, alg, evalX) {
  const out = document.getElementById('m3-table-out');
  const n   = pts.length;
  let html  = '';

  /* ── LAGRANGE: tabla de bases Lᵢ ─────────────────────── */
  if (alg === 'lagrange') {
    const { basis, value } = result;
    const sumL = basis.reduce((s, b) => s + b.Li, 0);

    html += `<p class="section-label">Bases de Lagrange evaluadas en x* = ${evalX}</p>
    <div class="table-responsive">
      <table class="table table-sm table-hover table-dark mb-0">
        <thead><tr>
          <th>i</th>
          <th>xᵢ (día)</th>
          <th>yᵢ = f(xᵢ) (Bs)</th>
          <th>Lᵢ(x* = ${evalX})</th>
          <th>yᵢ · Lᵢ(x*)</th>
        </tr></thead>
        <tbody>
          ${basis.map(b => `<tr>
            <td>${b.i}</td>
            <td class="font-mono">${_n4(b.xi)}</td>
            <td class="font-mono">${_n4(b.yi)}</td>
            <td class="font-mono" style="color:#8b5cf6">${_n6(b.Li)}</td>
            <td class="font-mono">${_n6(b.contrib)}</td>
          </tr>`).join('')}
          <tr class="table-success fw-semibold">
            <td colspan="2">Verificación Σ Lᵢ</td>
            <td></td>
            <td class="font-mono">${_n6(sumL)}</td>
            <td></td>
          </tr>
          <tr class="table-success fw-bold">
            <td colspan="3">P(x* = ${evalX}) = Σ yᵢ·Lᵢ</td>
            <td colspan="2" class="font-mono" style="font-size:.9rem">${_n4(value)} Bs</td>
          </tr>
        </tbody>
      </table>
    </div>
    <p class="text-muted mt-1" style="font-size:.7rem">
      Σ Lᵢ debe ser ≈ 1 (propiedad de partición de la unidad). Valor: ${_n6(sumL)}.
    </p>`;

  /* ── NEWTON: TDD + términos en x* ────────────────────── */
  } else if (alg === 'newton') {
    const { dd, terms, value } = result;

    /* Tabla de diferencias divididas (triangular) */
    const maxCols = Math.min(n, 7);   /* evitar tabla demasiado ancha */
    const showCols = Math.min(n, maxCols);

    html += `<p class="section-label">Tabla de Diferencias Divididas (coeficientes = fila superior)</p>
    <div class="table-responsive mb-3">
      <table class="table table-sm table-hover table-dark mb-0">
        <thead><tr>
          <th>xᵢ</th>
          ${Array.from({ length: showCols }, (_, j) =>
            `<th ${j===0?'':'style="color:#f59e0b"'}>f[·]${j>0?'<sup>'+_sp(j)+'</sup>':''}</th>`
          ).join('')}
        </tr></thead>
        <tbody>`;

    for (let i = 0; i < n; i++) {
      html += `<tr>`;
      html += `<td class="font-mono">${_n4(pts[i].x)}</td>`;
      for (let j = 0; j < showCols; j++) {
        if (j < n - i) {
          const isCoeff = i === 0;       /* primera fila → coeficientes de Newton */
          html += `<td class="font-mono${isCoeff ? '" style="color:#f59e0b;font-weight:700' : ''}">${_n6(dd[i][j])}</td>`;
        } else {
          html += `<td class="text-muted">—</td>`;
        }
      }
      html += `</tr>`;
    }

    html += `</tbody></table></div>`;
    if (n > maxCols)
      html += `<p class="text-muted" style="font-size:.7rem">Se muestran ${maxCols} de ${n} órdenes. Todos los coeficientes se usan en la evaluación.</p>`;

    /* Términos del polinomio en x* */
    html += `<p class="section-label">Evaluación de P(x* = ${evalX}) — Términos del polinomio</p>
    <div class="table-responsive">
      <table class="table table-sm table-hover table-dark mb-0">
        <thead><tr>
          <th>Orden k</th>
          <th>Coef. f[x₀,…,xₖ]</th>
          <th>ω<sub>k</sub>(x*)</th>
          <th>Contribución</th>
        </tr></thead>
        <tbody>
          ${terms.map(t => `<tr>
            <td>${t.order}</td>
            <td class="font-mono" style="color:#f59e0b">${_n6(t.coeff)}</td>
            <td class="font-mono">${_n6(t.omega)}</td>
            <td class="font-mono">${_n6(t.contrib)}</td>
          </tr>`).join('')}
          <tr class="table-success fw-bold">
            <td colspan="3">P(${evalX}) = Σ contribuciones</td>
            <td class="font-mono">${_n4(value)} Bs</td>
          </tr>
        </tbody>
      </table>
    </div>`;

  /* ── SPLINES: coeficientes + evaluación ──────────────── */
  } else {
    const { segs, activeSeg, value } = result;
    const actIdx = activeSeg.seg;
    const dx     = evalX - activeSeg.xi;

    html += `<p class="section-label">Coeficientes de los Splines Cúbicos Naturales — S_i(x) = aᵢ + bᵢΔ + cᵢΔ² + dᵢΔ³</p>
    <div class="table-responsive mb-3">
      <table class="table table-sm table-hover table-dark mb-0">
        <thead><tr>
          <th>Seg.</th><th>Intervalo</th>
          <th>aᵢ</th><th>bᵢ</th><th>cᵢ</th><th>dᵢ</th>
        </tr></thead>
        <tbody>
          ${segs.map(s => `<tr class="${s.seg === actIdx ? 'table-warning' : ''}">
            <td>${s.seg}${s.seg === actIdx ? ' ★' : ''}</td>
            <td class="font-mono">[${_n4(s.xi)}, ${_n4(s.xi1)}]</td>
            <td class="font-mono">${_n6(s.a)}</td>
            <td class="font-mono">${_n6(s.b)}</td>
            <td class="font-mono">${_n6(s.c)}</td>
            <td class="font-mono">${_n6(s.d)}</td>
          </tr>`).join('')}
        </tbody>
      </table>
    </div>
    <p class="text-muted" style="font-size:.7rem">
      ★ Segmento activo para x* = ${evalX} (Δx = ${_n6(dx)})
    </p>`;

    /* Evaluación paso a paso */
    html += `<p class="section-label">Evaluación S<sub>${actIdx}</sub>(x* = ${evalX}) — con Δx = x* − x<sub>${actIdx}</sub> = ${_n6(dx)}</p>
    <div class="table-responsive">
      <table class="table table-sm table-dark mb-0">
        <thead><tr><th>Término</th><th>Cálculo</th><th>Valor (Bs)</th></tr></thead>
        <tbody>
          <tr><td>a<sub>${actIdx}</sub></td><td>y<sub>${actIdx}</sub></td><td class="font-mono">${_n6(activeSeg.a)}</td></tr>
          <tr><td>b<sub>${actIdx}</sub> · Δx</td>
              <td class="font-mono">${_n6(activeSeg.b)} × ${_n6(dx)}</td>
              <td class="font-mono">${_n6(activeSeg.b * dx)}</td></tr>
          <tr><td>c<sub>${actIdx}</sub> · Δx²</td>
              <td class="font-mono">${_n6(activeSeg.c)} × ${_n6(dx*dx)}</td>
              <td class="font-mono">${_n6(activeSeg.c * dx * dx)}</td></tr>
          <tr><td>d<sub>${actIdx}</sub> · Δx³</td>
              <td class="font-mono">${_n6(activeSeg.d)} × ${_n6(dx*dx*dx)}</td>
              <td class="font-mono">${_n6(activeSeg.d * dx * dx * dx)}</td></tr>
          <tr class="table-success fw-bold">
            <td colspan="2">S(x* = ${evalX}) = Σ términos</td>
            <td class="font-mono">${_n4(value)} Bs</td>
          </tr>
        </tbody>
      </table>
    </div>`;
  }

  out.innerHTML = html;
}

/* ================================================================
   RENDERIZADO: GRÁFICO Chart.js (línea + scatter mixto)
================================================================ */
function _m3RenderChart(result, pts, alg, evalX) {
  const ctx = document.getElementById('m3-chart').getContext('2d');
  if (_m3Chart) { _m3Chart.destroy(); _m3Chart = null; }

  const { xCurve, yCurve, value } = result;
  const clrMap = { lagrange: '#8b5cf6', newton: '#3b82f6', spline: '#10b981' };
  const clr    = clrMap[alg] ?? '#8b5cf6';

  _m3Chart = new Chart(ctx, {
    type: 'scatter',
    data: {
      datasets: [
        /* 1 — Curva interpolada (línea densa) */
        {
          type: 'line',
          label: `Curva — ${_m3Label(alg)}`,
          data: xCurve.map((x, i) => ({ x: +x.toFixed(5), y: +yCurve[i].toFixed(5) })),
          borderColor: clr,
          backgroundColor: clr + '12',
          borderWidth: 2.2,
          pointRadius: 0,
          fill: true,
          tension: .35,
          order: 3
        },
        /* 2 — Nodos originales (datos observados) */
        {
          type: 'scatter',
          label: 'Datos observados (nodos)',
          data: pts.map(p => ({ x: p.x, y: p.y })),
          backgroundColor: '#f59e0b',
          borderColor: '#78350f',
          borderWidth: 1.5,
          pointRadius: 7,
          pointHoverRadius: 9,
          order: 1
        },
        /* 3 — Punto evaluado P(x*) */
        {
          type: 'scatter',
          label: `P(${evalX}) = ${_n4(value)} Bs`,
          data: [{ x: evalX, y: value }],
          backgroundColor: '#10b981',
          borderColor: '#065f46',
          borderWidth: 2,
          pointRadius: 11,
          pointHoverRadius: 13,
          pointStyle: 'triangle',
          order: 0
        }
      ]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: { duration: 400 },
      parsing: false,
      interaction: { mode: 'nearest', intersect: false },
      plugins: {
        legend: {
          labels: { color: '#94a3b8', font: { size: 11 }, padding: 12, boxWidth: 12 }
        },
        title: {
          display: true,
          text: `Interpolación ${_m3Label(alg)} — Precios de Alimentos Básicos (Bolivia)`,
          color: '#e2e8f0', font: { size: 12, weight: '600' },
          padding: { top: 4, bottom: 12 }
        },
        tooltip: {
          backgroundColor: '#1e293b', borderColor: '#334155', borderWidth: 1,
          titleColor: '#f1f5f9', bodyColor: '#94a3b8',
          titleFont: { size: 11 }, bodyFont: { size: 11 }, padding: 10,
          callbacks: {
            label: ctx => ` ${ctx.dataset.label}: día ${_n4(ctx.parsed.x)} → ${_n4(ctx.parsed.y)} Bs`
          }
        }
      },
      scales: {
        x: {
          type: 'linear',
          ticks: { color: '#64748b', font: { size: 10 }, maxTicksLimit: 10 },
          grid: { color: 'rgba(255,255,255,.04)' },
          title: { display: true, text: 'Día del mes', color: '#64748b', font: { size: 10 } }
        },
        y: {
          ticks: { color: '#64748b', font: { size: 10 } },
          grid: { color: 'rgba(255,255,255,.04)' },
          title: { display: true, text: 'Precio (Bs)', color: '#64748b', font: { size: 10 } }
        }
      }
    }
  });
}

/* ================================================================
   RENDERIZADO: INTERPRETACIÓN AUTOMÁTICA
================================================================ */
function _m3RenderInterp(result, pts, alg, evalX) {
  const out            = document.getElementById('m3-interp-out');
  const { value, yCurve } = result;
  const n              = pts.length;
  const xMin           = pts[0].x;
  const xMax           = pts[n - 1].x;
  const dataYMin       = Math.min(...pts.map(p => p.y));
  const dataYMax       = Math.max(...pts.map(p => p.y));
  const curveYMin      = Math.min(...yCurve);
  const curveYMax      = Math.max(...yCurve);
  const isExtrapolated = evalX < xMin || evalX > xMax;

  /* Tendencia lineal simple sobre los datos */
  const slopeData = (pts[n-1].y - pts[0].y) / (pts[n-1].x - pts[0].x);
  const trendTxt  = slopeData > 0.1 ? 'alcista (inflación)' :
                    slopeData < -0.1 ? 'bajista (deflación)' : 'estable';
  const trendPct  = (((pts[n-1].y - pts[0].y) / pts[0].y) * 100).toFixed(1);

  /* Detección del fenómeno de Runge: oscilaciones > 50% del rango de datos */
  const dataRange   = dataYMax - dataYMin;
  const rungeOver   = curveYMax > dataYMax + 0.5 * dataRange;
  const rungeUnder  = curveYMin < dataYMin - 0.5 * dataRange;
  const hasRunge    = (alg === 'lagrange' || alg === 'newton') && n >= 5 && (rungeOver || rungeUnder);

  /* ── Texto técnico por algoritmo ─────────────────────── */
  const algText = {
    lagrange: `<strong>Lagrange</strong> construye un único polinomio de grado ≤ ${n-1}
      usando todos los ${n} nodos como base. La suma de los ${n} polinomios Lᵢ(x) siempre
      es 1 (partición de la unidad), garantizando que P(xᵢ) = yᵢ para todo nodo.
      ${hasRunge ? 'Con ' + n + ' nodos, el fenómeno de Runge produce oscilaciones artificiales entre nodos.' :
        n <= 4 ? 'Con ' + n + ' nodos, las oscilaciones de Runge son menores.' : ''}`,

    newton: `<strong>Newton</strong> es algebraicamente equivalente a Lagrange (mismo polinomio)
      pero usa diferencias divididas de orden 0 a ${n-1}. La ventaja es que añadir un nodo nuevo
      solo requiere calcular una diferencia adicional, sin rehacer toda la tabla.
      Los coeficientes (fila superior de la TDD) son ${_n6(result.terms?.[0]?.coeff ?? 0)}, ${_n6(result.terms?.[1]?.coeff ?? 0)}…`,

    spline: `<strong>Splines Cúbicos</strong> usan ${n-1} polinomios cúbicos distintos, uno por
      cada intervalo entre nodos consecutivos. La continuidad C² (segunda derivada continua) y las
      condiciones de frontera natural S''(x₀) = S''(xₙ) = 0 eliminan el fenómeno de Runge.
      Se resolvió un sistema tridiagonal de ${Math.max(0, n-2)} ecuaciones con el Algoritmo de Thomas.`
  }[alg];

  /* ── Métricas ─────────────────────────────────────────── */
  const metrics = [
    { label: 'Algoritmo',             value: _m3Label(alg) },
    { label: 'Nodos de interpolación',value: `${n} puntos` },
    { label: `P(x* = ${evalX})`,      value: `${_n4(value)} Bs` },
    { label: 'Rango de datos',        value: `[${_n4(dataYMin)}, ${_n4(dataYMax)}] Bs` },
    { label: 'Tendencia',             value: `${trendTxt} (${trendPct > 0 ? '+' : ''}${trendPct}%)` },
    { label: 'Dominio observado',     value: `Día ${_n4(xMin)} al ${_n4(xMax)}` },
    { label: 'Tipo de estimación',    value: isExtrapolated ? '⚠ Extrapolación' : '✓ Interpolación' },
  ];

  if (alg === 'spline' && result.segs) {
    const actSeg = result.activeSeg;
    metrics.push({ label: 'Segmento activo', value: `S${actSeg.seg}(x) en [${_n4(actSeg.xi)}, ${_n4(actSeg.xi1)}]` });
  }

  /* ── HTML final ──────────────────────────────────────── */
  out.innerHTML = `
    <div class="i-result">
      <span class="i-big">${_n4(value)} <small>Bs</small></span>
      <span>Precio estimado — Día ${evalX} — ${_m3Label(alg)}</span>
    </div>

    <div class="row g-2 mt-2">
      ${metrics.map(m => `
        <div class="col-sm-6 col-lg-4">
          <div class="i-metric">
            <div class="i-metric-lbl">${m.label}</div>
            <div class="i-metric-val">${m.value}</div>
          </div>
        </div>`).join('')}
    </div>

    <p style="font-size:.81rem;color:#94a3b8;margin-top:1rem;line-height:1.75">
      ${algText}<br><br>
      Los datos muestran una tendencia <strong>${trendTxt}</strong> en el período del día
      ${_n4(xMin)} al ${_n4(xMax)}: el precio pasó de <strong>${_n4(pts[0].y)} Bs</strong>
      a <strong>${_n4(pts[n-1].y)} Bs</strong> (variación del ${trendPct > 0 ? '+' : ''}${trendPct}%).
      En el contexto de la crisis de abastecimiento boliviana, este comportamiento refleja la presión
      inflacionaria sobre productos básicos de la canasta familiar.
    </p>

    ${hasRunge ? `
      <div class="i-warning mt-2">
        <i class="bi bi-exclamation-triangle-fill me-2"></i>
        <strong>Fenómeno de Runge detectado:</strong> con ${n} nodos, el polinomio de grado ${n-1}
        oscila fuera del rango de datos [${_n4(dataYMin)}, ${_n4(dataYMax)}] Bs
        (máx. curva: ${_n4(curveYMax)} Bs).
        Considere usar <strong>Splines Cúbicos</strong> para mayor estabilidad numérica.
      </div>` : ''}

    ${isExtrapolated ? `
      <div class="i-warning mt-2">
        <i class="bi bi-exclamation-triangle-fill me-2"></i>
        <strong>Extrapolación:</strong> x* = ${evalX} está fuera del dominio observado
        [${_n4(xMin)}, ${_n4(xMax)}]. Los resultados son menos fiables fuera de los datos.
      </div>` : ''}`;
}

/* ================================================================
   HELPERS INTERNOS
================================================================ */
function _m3Error(msg) {
  document.getElementById('m3-table-out').innerHTML =
    `<div class="i-warning">
       <i class="bi bi-exclamation-triangle-fill me-2"></i>
       <strong>Error:</strong> ${msg}
     </div>`;
}

function _m3ShowTab(paneId) {
  ['m3-tbl', 'm3-cht', 'm3-int'].forEach(id => {
    const p = document.getElementById(id);
    if (p) {
      p.classList.toggle('show',   id === paneId);
      p.classList.toggle('active', id === paneId);
    }
  });
  document.querySelectorAll(
    '[data-bs-target="#m3-tbl"],[data-bs-target="#m3-cht"],[data-bs-target="#m3-int"]'
  ).forEach(btn => btn.classList.toggle('active', btn.dataset.bsTarget === `#${paneId}`));
}

/* Formateo numérico adaptativo */
function _n4(v) {
  if (!isFinite(v) || isNaN(v)) return '—';
  return parseFloat(v.toFixed(4)).toString();
}
function _n6(v) {
  if (!isFinite(v) || isNaN(v)) return '—';
  const a = Math.abs(v);
  if (a >= 1e5 || (a > 0 && a < 1e-4)) return v.toExponential(4);
  return parseFloat(v.toFixed(6)).toString();
}

/* Nombre legible */
function _m3Label(alg) {
  return { lagrange: 'Lagrange', newton: 'Newton', spline: 'Splines Cúbicos' }[alg] ?? alg;
}

/* Superíndice para encabezado de TDD */
function _sp(n) {
  return String(n).replace(/\d/g, d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d]);
}

/* ================================================================
   INICIALIZACIÓN: resize al cambiar de pestaña
================================================================ */
document.addEventListener('DOMContentLoaded', () => {
  document.querySelectorAll('[data-bs-target="#m3-cht"]').forEach(btn => {
    btn.addEventListener('shown.bs.tab', () => { if (_m3Chart) _m3Chart.resize(); });
  });
});
