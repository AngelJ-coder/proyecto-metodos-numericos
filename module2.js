/* ================================================================
   module2.js — Módulo 2: Ecuaciones Diferenciales Ordinarias
   Escenario B: Vaciado de Reservas de Combustible — Bolivia
   Algoritmos: Euler · Heun (Euler Mejorado) · Runge-Kutta 4 (RK4)
================================================================ */

'use strict';

/* ── Instancia singleton del gráfico ─────────────────────── */
let _m2Chart = null;

/* ================================================================
   LECTURA Y VALIDACIÓN DE ENTRADAS
================================================================ */
function getM2Inputs() {
  const alg     = document.getElementById('m2-alg').value;
  const funcStr = document.getElementById('m2-func').value.trim();
  const t0      = parseFloat(document.getElementById('m2-t0').value);
  const y0      = parseFloat(document.getElementById('m2-y0').value);
  const tend    = parseFloat(document.getElementById('m2-tend').value);
  const h       = parseFloat(document.getElementById('m2-h').value);
  const compare = document.getElementById('m2-compare').checked;

  if ([t0, y0, tend, h].some(isNaN))
    throw new Error('Todos los parámetros numéricos deben ser válidos.');
  if (h <= 0)
    throw new Error('El paso h debe ser positivo.');
  if (tend <= t0)
    throw new Error('t_final debe ser mayor que t₀.');

  const nSteps = Math.ceil((tend - t0) / h);
  if (nSteps > 5000)
    throw new Error(`Demasiados pasos (≈ ${nSteps}). Aumente h o reduzca el intervalo de tiempo.`);

  const f = _m2ParseF(funcStr);
  return { alg, f, funcStr, t0, y0, tend, h, compare };
}

/* Compila la expresión del usuario a función JS evaluable.
   Inyecta Math.* en el scope para que el usuario escriba
   sin prefijo: sin(x), exp(x), etc.                          */
function _m2ParseF(expr) {
  if (!expr) throw new Error('La función f(t,y) no puede estar vacía.');
  let fn;
  try {
    fn = new Function('t', 'y', `
      const {sin,cos,tan,exp,log,sqrt,abs,PI,pow,min,max,floor,ceil,sign,sinh,cosh,tanh} = Math;
      return (${expr});
    `);
  } catch (e) {
    throw new Error(`Sintaxis inválida en f(t,y): ${e.message}`);
  }
  const testVal = fn(0, 1);
  if (!isFinite(testVal))
    throw new Error('f(t=0, y=1) devuelve un valor no finito. Revise la expresión.');
  return fn;
}

/* ================================================================
   ALGORITMO 1 — EULER (Método explícito de primer orden)
   y_{n+1} = y_n + h · f(t_n, y_n)
   Error local: O(h²)   ·   Error global: O(h)
================================================================ */
function _runEuler(f, t0, y0, tend, h) {
  /* pts[i] almacena el estado ANTES del paso i */
  const pts = [];
  let t = t0, y = y0, depleted = null;

  while (t < tend - h * 1e-9) {
    const k1  = f(t, y);
    const yN  = y + h * k1;

    pts.push({ n: pts.length, t, y, k1, yNew: yN });

    /* Interpolación lineal para estimar cruce de y = 0 */
    if (depleted === null && y >= 0 && yN < 0)
      depleted = { tCross: t + h * (y / (y - yN)) };

    t = _nextT(t, h);
    y = yN;
  }

  /* Último punto (sin paso siguiente) */
  pts.push({ n: pts.length, t, y, k1: f(t, y), yNew: null });

  return { pts, depleted, method: 'euler' };
}

/* ================================================================
   ALGORITMO 2 — HEUN (Euler Mejorado · Predictor–Corrector)
   Predictor:  ŷ    = y_n + h · k₁           (Euler)
   k₁ = f(t_n, y_n)
   k₂ = f(t_n + h, ŷ)
   Corrector:  y_{n+1} = y_n + (h/2)(k₁ + k₂)
   Error local: O(h³)   ·   Error global: O(h²)
================================================================ */
function _runHeun(f, t0, y0, tend, h) {
  const pts = [];
  let t = t0, y = y0, depleted = null;

  while (t < tend - h * 1e-9) {
    const k1    = f(t, y);
    const yPred = y + h * k1;           /* predictor */
    const k2    = f(t + h, yPred);
    const yN    = y + (h / 2) * (k1 + k2); /* corrector */

    pts.push({ n: pts.length, t, y, k1, yPred, k2, yNew: yN });

    if (depleted === null && y >= 0 && yN < 0)
      depleted = { tCross: t + h * (y / (y - yN)) };

    t = _nextT(t, h);
    y = yN;
  }

  pts.push({ n: pts.length, t, y, k1: f(t, y), yPred: null, k2: null, yNew: null });

  return { pts, depleted, method: 'heun' };
}

/* ================================================================
   ALGORITMO 3 — RUNGE-KUTTA 4 (RK4) — Estándar de facto
   k₁ = f(t_n,          y_n)
   k₂ = f(t_n + h/2,    y_n + (h/2)·k₁)
   k₃ = f(t_n + h/2,    y_n + (h/2)·k₂)
   k₄ = f(t_n + h,      y_n + h·k₃)
   y_{n+1} = y_n + (h/6)(k₁ + 2k₂ + 2k₃ + k₄)
   Error local: O(h⁵)   ·   Error global: O(h⁴)
================================================================ */
function _runRK4(f, t0, y0, tend, h) {
  const pts = [];
  let t = t0, y = y0, depleted = null;

  while (t < tend - h * 1e-9) {
    const k1 = f(t,          y);
    const k2 = f(t + h / 2,  y + (h / 2) * k1);
    const k3 = f(t + h / 2,  y + (h / 2) * k2);
    const k4 = f(t + h,      y + h * k3);
    const yN = y + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4);

    pts.push({ n: pts.length, t, y, k1, k2, k3, k4, yNew: yN });

    if (depleted === null && y >= 0 && yN < 0)
      depleted = { tCross: t + h * (y / (y - yN)) };

    t = _nextT(t, h);
    y = yN;
  }

  pts.push({ n: pts.length, t, y, k1: f(t, y), k2: null, k3: null, k4: null, yNew: null });

  return { pts, depleted, method: 'rk4' };
}

/* ── Evita acumulación de error de punto flotante en t ────── */
function _nextT(t, h) { return parseFloat((t + h).toFixed(12)); }

/* ── Despacho por nombre ─────────────────────────────────── */
function _m2Dispatch(alg, f, t0, y0, tend, h) {
  if (alg === 'euler') return _runEuler(f, t0, y0, tend, h);
  if (alg === 'heun')  return _runHeun(f, t0, y0, tend, h);
  if (alg === 'rk4')   return _runRK4(f, t0, y0, tend, h);
  throw new Error('Algoritmo desconocido: ' + alg);
}

/* ================================================================
   PUNTO DE ENTRADA PRINCIPAL — llamado desde el botón HTML
================================================================ */
function runModule2() {
  /* 1 · Leer y validar */
  let inp;
  try { inp = getM2Inputs(); }
  catch (e) { _m2Error(e.message); return; }

  const { alg, f, t0, y0, tend, h, compare } = inp;

  /* 2 · Ejecutar algoritmo principal */
  let result;
  try { result = _m2Dispatch(alg, f, t0, y0, tend, h); }
  catch (e) { _m2Error(`Error durante la integración: ${e.message}`); return; }

  /* 3 · Comparación opcional con los otros dos métodos */
  let cmp = null;
  if (compare) {
    try {
      cmp = {
        euler: _m2Dispatch('euler', f, t0, y0, tend, h),
        heun:  _m2Dispatch('heun',  f, t0, y0, tend, h),
        rk4:   _m2Dispatch('rk4',   f, t0, y0, tend, h)
      };
    } catch (_) { /* no bloquear la ejecución principal */ }
  }

  /* 4 · Renderizar los tres paneles */
  _m2RenderTable(result, inp);
  _m2RenderChart(result, inp, cmp);
  _m2RenderInterp(result, inp, cmp);

  /* 5 · Mostrar la pestaña de datos */
  _m2ShowTab('m2-tbl');
}

/* ================================================================
   RENDERIZADO: TABLA DE PASOS
================================================================ */
function _m2RenderTable(result, { alg }) {
  const out = document.getElementById('m2-table-out');
  const { pts } = result;

  /* ── Esquema de columnas según método ───────────────────── */
  let heads, buildRow;

  if (alg === 'euler') {
    heads    = ['n', 'tₙ', 'y(tₙ)', 'k₁ = f(t,y)', 'y_{n+1}'];
    buildRow = p => [p.n, _fT(p.t), _fY(p.y), _fY(p.k1), p.yNew != null ? _fY(p.yNew) : '—'];

  } else if (alg === 'heun') {
    heads    = ['n', 'tₙ', 'y(tₙ)', 'k₁', 'ŷ (pred.)', 'k₂', 'y_{n+1}'];
    buildRow = p => [
      p.n, _fT(p.t), _fY(p.y),
      _fY(p.k1),
      p.yPred != null ? _fY(p.yPred) : '—',
      p.k2    != null ? _fY(p.k2)    : '—',
      p.yNew  != null ? _fY(p.yNew)  : '—'
    ];

  } else { /* rk4 */
    heads    = ['n', 'tₙ', 'y(tₙ)', 'k₁', 'k₂', 'k₃', 'k₄', 'y_{n+1}'];
    buildRow = p => [
      p.n, _fT(p.t), _fY(p.y),
      _fY(p.k1),
      p.k2   != null ? _fY(p.k2)   : '—',
      p.k3   != null ? _fY(p.k3)   : '—',
      p.k4   != null ? _fY(p.k4)   : '—',
      p.yNew != null ? _fY(p.yNew) : '—'
    ];
  }

  /* ── Muestra representativa de filas ──────────────────── */
  const sample = _m2Sample(pts, 40);

  const thHtml = `<thead><tr>${heads.map(h => `<th>${h}</th>`).join('')}</tr></thead>`;

  const tbHtml = sample.map(({ item: p, isLast, isSep }) => {
    if (isSep) {
      return `<tr class="text-muted">
        <td colspan="${heads.length}" class="text-center py-1" style="font-size:.72rem">
          ⋮ pasos intermedios omitidos ⋮
        </td></tr>`;
    }
    const rowCls = isLast ? 'table-success'
                 : p.y < 0 ? 'table-danger'
                 : '';
    return `<tr class="${rowCls}">
      ${buildRow(p).map(c => `<td class="font-mono">${c}</td>`).join('')}
    </tr>`;
  }).join('');

  const noteHtml = pts.length > 40
    ? `<p class="text-muted mt-1" style="font-size:.7rem">
         Muestra representativa de <strong>${pts.length}</strong> pasos.
         El gráfico muestra la curva completa.
       </p>`
    : '';

  out.innerHTML = `
    <div class="table-responsive">
      <table class="table table-sm table-hover table-dark mb-0">
        ${thHtml}<tbody>${tbHtml}</tbody>
      </table>
    </div>${noteHtml}`;
}

/* ================================================================
   RENDERIZADO: GRÁFICO Chart.js
================================================================ */
function _m2RenderChart(result, { alg, t0, tend }, cmp) {
  const ctx = document.getElementById('m2-chart').getContext('2d');
  if (_m2Chart) { _m2Chart.destroy(); _m2Chart = null; }

  const COLOR = { euler: '#ef4444', heun: '#f59e0b', rk4: '#3b82f6' };
  const toXY  = r => r.pts.map(p => ({ x: +p.t.toFixed(6), y: +p.y.toFixed(6) }));

  const datasets = [];

  /* ── Curvas de solución ───────────────────────────────── */
  if (cmp) {
    /* Modo comparación: tres curvas superpuestas */
    datasets.push({
      label: 'Euler',
      data: toXY(cmp.euler),
      borderColor: COLOR.euler,
      backgroundColor: 'transparent',
      borderWidth: 1.8, borderDash: [7, 4],
      pointRadius: 0, tension: .3
    });
    datasets.push({
      label: 'Heun (Euler Mejorado)',
      data: toXY(cmp.heun),
      borderColor: COLOR.heun,
      backgroundColor: 'transparent',
      borderWidth: 1.8, borderDash: [3, 3],
      pointRadius: 0, tension: .3
    });
    datasets.push({
      label: 'RK4 (referencia)',
      data: toXY(cmp.rk4),
      borderColor: COLOR.rk4,
      backgroundColor: 'rgba(59,130,246,.1)',
      borderWidth: 2.8, borderDash: [],
      pointRadius: 0, fill: true, tension: .3
    });
  } else {
    /* Modo individual */
    const c = COLOR[alg] ?? '#3b82f6';
    datasets.push({
      label: `${_m2Label(alg)} — Reserva y(t)`,
      data: toXY(result),
      borderColor: c,
      backgroundColor: c + '18',
      borderWidth: 2.5,
      pointRadius: result.pts.length <= 40 ? 4 : 0,
      pointHoverRadius: 5,
      fill: true, tension: .35
    });
  }

  /* ── Línea de umbral crítico y = 0 ───────────────────── */
  datasets.push({
    label: 'Umbral crítico — Reserva agotada (y = 0)',
    data: [{ x: t0, y: 0 }, { x: tend, y: 0 }],
    borderColor: 'rgba(239,68,68,.7)',
    borderDash: [6, 4], borderWidth: 1.5,
    pointRadius: 0, fill: false
  });

  const chartTitle = cmp
    ? 'Comparación Euler vs Heun vs RK4 — Reservas de Combustible'
    : `${_m2Label(alg)} — Evolución de Reservas de Combustible (Bolivia)`;

  _m2Chart = new Chart(ctx, {
    type: 'line',
    data: { datasets },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: { duration: 400 },
      parsing: false,
      interaction: { mode: 'index', intersect: false },
      plugins: {
        legend: {
          labels: { color: '#94a3b8', font: { size: 11 }, padding: 12, boxWidth: 14 }
        },
        title: {
          display: true, text: chartTitle,
          color: '#e2e8f0', font: { size: 12, weight: '600' },
          padding: { top: 4, bottom: 12 }
        },
        tooltip: {
          backgroundColor: '#1e293b',
          borderColor: '#334155', borderWidth: 1,
          titleColor: '#f1f5f9', bodyColor: '#94a3b8',
          titleFont: { size: 11 }, bodyFont: { size: 11 }, padding: 10,
          callbacks: {
            title: items => `Día ${items[0].parsed.x}`,
            label: ctx => ` ${ctx.dataset.label}: ${_fY(ctx.parsed.y)} L`
          }
        }
      },
      scales: {
        x: {
          type: 'linear',
          ticks: { color: '#64748b', font: { size: 10 }, maxTicksLimit: 10 },
          grid:  { color: 'rgba(255,255,255,0.04)' },
          title: { display: true, text: 'Tiempo t (días)', color: '#64748b', font: { size: 10 } }
        },
        y: {
          ticks: { color: '#64748b', font: { size: 10 } },
          grid:  { color: 'rgba(255,255,255,0.04)' },
          title: { display: true, text: 'Reserva y(t) (litros)', color: '#64748b', font: { size: 10 } }
        }
      }
    }
  });
}

/* ================================================================
   RENDERIZADO: INTERPRETACIÓN AUTOMÁTICA
================================================================ */
function _m2RenderInterp(result, { alg, funcStr, t0, y0, tend, h }, cmp) {
  const out = document.getElementById('m2-interp-out');
  const { pts, depleted } = result;

  const finalY  = pts[pts.length - 1].y;
  const avgRate = (finalY - y0) / (tend - t0);

  /* Valor mínimo y en qué momento ocurre */
  let minY = y0, minT = t0;
  pts.forEach(p => { if (p.y < minY) { minY = p.y; minT = p.t; } });

  /* ── Métricas cuantitativas ──────────────────────────── */
  const metrics = [
    { label: 'Algoritmo',            value: _m2Label(alg) },
    { label: 'Paso h',               value: `${h} días — ${pts.length} pasos totales` },
    { label: 'Reserva inicial y₀',   value: `${_fY(y0)} L` },
    { label: 'Reserva final y(tₓ)',  value: `${_fY(finalY)} L (día ${_fT(tend)})` },
    { label: 'Tasa media de cambio', value: `${_fY(avgRate)} L / día` },
    { label: 'Mínimo registrado',    value: `${_fY(minY)} L (día ${_fT(minT)})` },
    {
      label: 'Agotamiento estimado',
      value: depleted ? `≈ Día ${_fT(depleted.tCross)}` : 'No ocurre en el período analizado'
    },
  ];

  /* ── Texto narrativo por método ──────────────────────── */
  const errLoc  = `O(h${_sup(parseInt({euler:2,heun:3,rk4:5}[alg]))})`;
  const errGlob = `O(h${_sup(parseInt({euler:1,heun:2,rk4:4}[alg]))})`;

  const methodText = {
    euler: `<strong>Euler</strong> avanza usando únicamente la pendiente al inicio del paso
      (k₁ = f(tₙ, yₙ)). El error local es ${errLoc} y el error global acumulado es ${errGlob}.
      Con h = ${h} días, errores pequeños se suman en cada uno de los ${pts.length - 1} pasos,
      pudiendo producir desviaciones visibles al final del horizonte.`,

    heun: `<strong>Heun</strong> aplica un ciclo predictor–corrector: predice con Euler (ŷ = yₙ + h·k₁)
      y luego corrige promediando las pendientes inicial y final del paso (k₁ + k₂)/2.
      Error local ${errLoc}, error global ${errGlob}. Con la misma h = ${h} días
      es significativamente más preciso que Euler con solo una evaluación adicional de f(t,y) por paso.`,

    rk4: `<strong>RK4</strong> pondera cuatro evaluaciones de pendiente (k₁, k₂, k₃, k₄) con coeficientes
      (1, 2, 2, 1)/6. Error local ${errLoc}, error global ${errGlob}. Con h = ${h} días
      es el método más preciso de los tres y la elección estándar para simular la dinámica
      de reservas de combustible en escenarios reales.`
  }[alg];

  /* ── Tabla comparativa si compare está activo ────────── */
  let cmpBlock = '';
  if (cmp) {
    const fyE = cmp.euler.pts[cmp.euler.pts.length - 1].y;
    const fyH = cmp.heun.pts[cmp.heun.pts.length  - 1].y;
    const fyR = cmp.rk4.pts[cmp.rk4.pts.length   - 1].y;
    const dE  = Math.abs(fyE - fyR).toFixed(3);
    const dH  = Math.abs(fyH - fyR).toFixed(3);

    const depStr = r => r.depleted
      ? `Agota ≈ día ${_fT(r.depleted.tCross)}`
      : 'No se agota';

    cmpBlock = `
      <div class="i-metric mt-3" style="border-left:3px solid #8b5cf6;padding:1rem 1.2rem">
        <div class="i-metric-lbl mb-2">Comparación de reservas en t = ${_fT(tend)} días</div>
        <div class="row g-2 text-center">
          <div class="col-4">
            <div style="color:#ef4444;font-weight:700;font-size:.82rem;margin-bottom:.25rem">Euler</div>
            <div class="font-mono" style="font-size:.88rem">${_fY(fyE)} L</div>
            <div style="font-size:.68rem;color:#94a3b8;margin-top:.2rem">Δ vs RK4 = ${dE} L</div>
            <div style="font-size:.68rem;color:#94a3b8">${depStr(cmp.euler)}</div>
          </div>
          <div class="col-4">
            <div style="color:#f59e0b;font-weight:700;font-size:.82rem;margin-bottom:.25rem">Heun</div>
            <div class="font-mono" style="font-size:.88rem">${_fY(fyH)} L</div>
            <div style="font-size:.68rem;color:#94a3b8;margin-top:.2rem">Δ vs RK4 = ${dH} L</div>
            <div style="font-size:.68rem;color:#94a3b8">${depStr(cmp.heun)}</div>
          </div>
          <div class="col-4">
            <div style="color:#3b82f6;font-weight:700;font-size:.82rem;margin-bottom:.25rem">RK4 ✓</div>
            <div class="font-mono" style="font-size:.88rem">${_fY(fyR)} L</div>
            <div style="font-size:.68rem;color:#94a3b8;margin-top:.2rem">Referencia</div>
            <div style="font-size:.68rem;color:#94a3b8">${depStr(cmp.rk4)}</div>
          </div>
        </div>
        <p style="font-size:.75rem;color:#64748b;margin-top:.75rem;margin-bottom:0">
          Euler acumula un error de <strong style="color:#ef4444">${dE} L</strong> respecto a RK4
          con h = ${h} días. Reducir h a la mitad divide este error por 2 (Euler) o por 4 (Heun)
          o por 16 (RK4).
        </p>
      </div>`;
  }

  /* ── HTML final ──────────────────────────────────────── */
  out.innerHTML = `
    <div class="i-result">
      <span class="i-big">${_fY(finalY)} <small>L — día ${_fT(tend)}</small></span>
      <span>Reserva final — ${_m2Label(alg)}</span>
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

    ${cmpBlock}

    <p style="font-size:.81rem;color:#94a3b8;margin-top:1rem;line-height:1.75">
      ${methodText}<br><br>
      La EDO
      <code style="background:rgba(255,255,255,.08);padding:.1rem .45rem;border-radius:4px">
        dy/dt = ${funcStr}
      </code>
      modela la tasa de consumo neto de combustible. Los términos senoidales representan
      la demanda estacional (picos en días festivos y laborales de Bolivia) y el término
      proporcional a <em>y</em> simula pérdidas estructurales del depósito de almacenamiento.
    </p>

    ${depleted ? `
      <div class="i-warning mt-2">
        <i class="bi bi-exclamation-triangle-fill me-2"></i>
        <strong>Alerta crítica:</strong> las reservas se estiman agotadas en el
        <strong>día ${_fT(depleted.tCross)}</strong>.
        Se requiere acción de reabastecimiento antes de esa fecha para evitar el colapso del suministro.
      </div>` : ''}`;
}

/* ================================================================
   HELPERS INTERNOS
================================================================ */

/* Muestra error en el panel de tabla */
function _m2Error(msg) {
  document.getElementById('m2-table-out').innerHTML =
    `<div class="i-warning">
       <i class="bi bi-exclamation-triangle-fill me-2"></i>
       <strong>Error:</strong> ${msg}
     </div>`;
}

/* Activa la pestaña indicada y desactiva las demás */
function _m2ShowTab(paneId) {
  ['m2-tbl', 'm2-cht', 'm2-int'].forEach(id => {
    const pane = document.getElementById(id);
    if (pane) {
      pane.classList.toggle('show',   id === paneId);
      pane.classList.toggle('active', id === paneId);
    }
  });
  document.querySelectorAll(
    '[data-bs-target="#m2-tbl"],[data-bs-target="#m2-cht"],[data-bs-target="#m2-int"]'
  ).forEach(btn => {
    btn.classList.toggle('active', btn.dataset.bsTarget === `#${paneId}`);
  });
}

/* Selecciona una muestra representativa de filas para la tabla.
   Conserva las primeras ~75% y las últimas 5 cuando hay demasiadas. */
function _m2Sample(arr, maxRows = 40) {
  if (arr.length <= maxRows) {
    return arr.map((item, i) => ({ item, isLast: i === arr.length - 1, isSep: false }));
  }
  const headN = Math.floor(maxRows * 0.75);
  const tailN = 5;
  return [
    ...arr.slice(0, headN).map(item        => ({ item, isLast: false, isSep: false })),
    { item: null, isLast: false, isSep: true },
    ...arr.slice(-tailN).map((item, i, a)  => ({ item, isLast: i === a.length - 1, isSep: false }))
  ];
}

/* Formatea tiempo con 4 decimales */
function _fT(v) {
  if (!isFinite(v)) return '—';
  return parseFloat(v.toFixed(4)).toString();
}

/* Formatea valor numérico de y con escala adaptativa */
function _fY(v) {
  if (!isFinite(v) || isNaN(v)) return '—';
  const a = Math.abs(v);
  if (a >= 1e5 || (a > 0 && a < 1e-3)) return v.toExponential(4);
  return parseFloat(v.toFixed(4)).toString();
}

/* Nombre legible del algoritmo */
function _m2Label(alg) {
  return { euler: 'Euler', heun: 'Heun (Euler Mejorado)', rk4: 'Runge-Kutta 4 (RK4)' }[alg] ?? alg;
}

/* Superíndice unicode */
function _sup(n) {
  return String(n).replace(/\d/g, d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d]);
}

/* ================================================================
   INICIALIZACIÓN: resize de chart al activar su pestaña
================================================================ */
document.addEventListener('DOMContentLoaded', () => {
  document.querySelectorAll('[data-bs-target="#m2-cht"]').forEach(btn => {
    btn.addEventListener('shown.bs.tab', () => { if (_m2Chart) _m2Chart.resize(); });
  });
});
