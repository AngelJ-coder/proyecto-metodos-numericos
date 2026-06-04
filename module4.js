/* ================================================================
   module4.js — Módulo 4: Integración Numérica
   Escenario D: Costo Acumulado Canasta Básica — Bolivia
   Algoritmos: Trapecio · Simpson 1/3 · Simpson 3/8 · Comparación
================================================================ */

'use strict';

/* ── Instancia singleton del gráfico ─────────────────────── */
let _m4Chart = null;

/* ================================================================
   LECTURA Y VALIDACIÓN DE ENTRADAS
================================================================ */
function getM4Inputs() {
  const alg     = document.getElementById('m4-alg').value;
  const funcStr = document.getElementById('m4-func').value.trim();
  const a       = parseFloat(document.getElementById('m4-a').value);
  const b       = parseFloat(document.getElementById('m4-b').value);
  let   n       = parseInt(document.getElementById('m4-n').value);

  if ([a, b, n].some(isNaN)) throw new Error('Parámetros numéricos inválidos.');
  if (b <= a)    throw new Error('El límite superior b debe ser mayor que a.');
  if (n < 2)     throw new Error('El número de subintervalos n debe ser ≥ 2.');
  if (n > 10000) throw new Error('n no debe superar 10 000 (rendimiento).');

  /* Ajuste automático de n para métodos con restricción */
  const nOrig = n;
  if ((alg === 'simpson13') && n % 2 !== 0) n++;
  if ((alg === 'simpson38') && n % 3 !== 0) n = Math.ceil(n / 3) * 3;

  const f = _m4ParseF(funcStr);
  return { alg, f, funcStr, a, b, n, nOrig };
}

/* Compila la expresión string a función JS evaluable */
function _m4ParseF(expr) {
  if (!expr.trim()) throw new Error('La función f(x) no puede estar vacía.');
  let fn;
  try {
    fn = new Function('x', `
      const {sin,cos,tan,exp,log,sqrt,abs,PI,pow,min,max,floor,ceil,sign,sinh,cosh} = Math;
      return (${expr});
    `);
  } catch (e) {
    throw new Error(`Sintaxis inválida en f(x): ${e.message}`);
  }
  const test = fn((1));
  if (!isFinite(test)) throw new Error('f(x=1) devuelve un valor no finito. Revise la expresión.');
  return fn;
}

/* ================================================================
   ALGORITMO 1 — REGLA DEL TRAPECIO
   ∫ f dx ≈ (h/2)[f(x₀) + 2f(x₁) + … + 2f(xₙ₋₁) + f(xₙ)]
   Pesos: 1 en extremos, 2 en interiores
   Error global: O(h²)
================================================================ */
function _runTrapecio(f, a, b, n) {
  const h   = (b - a) / n;
  const pts = _evalNodes(f, a, h, n);

  pts.forEach((p, i) => {
    p.coeff    = (i === 0 || i === n) ? 1 : 2;
    p.weighted = p.coeff * p.fx;
  });

  const sumW   = pts.reduce((s, p) => s + p.weighted, 0);
  const result = (h / 2) * sumW;

  return { result, pts, h, n, sumW, alg: 'trapecio' };
}

/* ================================================================
   ALGORITMO 2 — SIMPSON 1/3
   ∫ f dx ≈ (h/3)[f(x₀) + 4f(x₁) + 2f(x₂) + 4f(x₃) + … + f(xₙ)]
   Pesos: 1 en extremos, 4 en impares interiores, 2 en pares interiores
   n debe ser par   ·   Error global: O(h⁴)
================================================================ */
function _runSimpson13(f, a, b, n) {
  if (n % 2 !== 0) n++;
  const h   = (b - a) / n;
  const pts = _evalNodes(f, a, h, n);

  pts.forEach((p, i) => {
    if      (i === 0 || i === n) p.coeff = 1;
    else if (i % 2 === 1)        p.coeff = 4;
    else                         p.coeff = 2;
    p.weighted = p.coeff * p.fx;
  });

  const sumW   = pts.reduce((s, p) => s + p.weighted, 0);
  const result = (h / 3) * sumW;

  return { result, pts, h, n, sumW, alg: 'simpson13' };
}

/* ================================================================
   ALGORITMO 3 — SIMPSON 3/8
   ∫ f dx ≈ (3h/8)[f(x₀) + 3f(x₁) + 3f(x₂) + 2f(x₃) + 3f(x₄) + … + f(xₙ)]
   Pesos: 1 en extremos, 2 en múltiplos de 3 interiores, 3 en el resto
   n debe ser múltiplo de 3   ·   Error global: O(h⁴)
================================================================ */
function _runSimpson38(f, a, b, n) {
  if (n % 3 !== 0) n = Math.ceil(n / 3) * 3;
  const h   = (b - a) / n;
  const pts = _evalNodes(f, a, h, n);

  pts.forEach((p, i) => {
    if      (i === 0 || i === n) p.coeff = 1;
    else if (i % 3 === 0)        p.coeff = 2;
    else                         p.coeff = 3;
    p.weighted = p.coeff * p.fx;
  });

  const sumW   = pts.reduce((s, p) => s + p.weighted, 0);
  const result = (3 * h / 8) * sumW;

  return { result, pts, h, n, sumW, alg: 'simpson38' };
}

/* ── Genera y evalúa los nodos del intervalo ─────────────── */
function _evalNodes(f, a, h, n) {
  return Array.from({ length: n + 1 }, (_, i) => {
    const x  = a + i * h;
    const fx = f(x);
    return { i, x, fx, coeff: 0, weighted: 0 };
  });
}

/* ── Integral de referencia de alta precisión (n=10000) ──── */
function _reference(f, a, b) {
  const n = 10000;
  const h = (b - a) / n;
  let sum = f(a) + f(b);
  for (let i = 1; i < n; i++) sum += 2 * f(a + i * h);
  return (h / 2) * sum;
}

/* ── Nombre legible ──────────────────────────────────────── */
function _m4Label(alg) {
  return {
    trapecio:  'Regla del Trapecio',
    simpson13: 'Simpson 1/3',
    simpson38: 'Simpson 3/8',
    all:       'Comparación (3 métodos)'
  }[alg] ?? alg;
}

/* ================================================================
   PUNTO DE ENTRADA PRINCIPAL
================================================================ */
function runModule4() {
  let inp;
  try { inp = getM4Inputs(); }
  catch (e) { _m4Error(e.message); return; }

  const { alg, f, a, b, n, nOrig } = inp;

  /* Ejecutar algoritmos */
  let res = {};
  let ref;
  try {
    ref = _reference(f, a, b);
    if (alg === 'trapecio'  || alg === 'all') res.trapecio  = _runTrapecio(f, a, b, n);
    if (alg === 'simpson13' || alg === 'all') res.simpson13 = _runSimpson13(f, a, b, n);
    if (alg === 'simpson38' || alg === 'all') res.simpson38 = _runSimpson38(f, a, b, n);
  } catch (e) {
    _m4Error(`Error al evaluar f(x): ${e.message}`);
    return;
  }

  /* Resultado primario para la tabla de detalle */
  const primary = res[alg === 'all' ? 'simpson13' : alg];

  /* Aviso de ajuste de n */
  if (nOrig !== primary.n) {
    const note = document.createElement('div');
    note.className = 'i-warning mb-2';
    note.innerHTML = `<i class="bi bi-info-circle-fill me-2"></i>
      n ajustado de ${nOrig} a <strong>${primary.n}</strong> para cumplir la restricción de ${_m4Label(alg)}.`;
    document.getElementById('m4-table-out').prepend?.(note);
  }

  _m4RenderTable(res, alg, inp, primary);
  _m4RenderChart(res, alg, inp, ref);
  _m4RenderInterp(res, primary, alg, inp, ref);
  _m4ShowTab('m4-tbl');
}

/* ================================================================
   RENDERIZADO: TABLA
================================================================ */
function _m4RenderTable(res, alg, { a, b }, primary) {
  const out = document.getElementById('m4-table-out');
  let html  = '';

  /* ── Modo comparación: tabla resumen + detalle S-1/3 ──── */
  if (alg === 'all') {
    const rows = [
      { key:'trapecio',  label:'Regla del Trapecio', order:'O(h²)', color:'#3b82f6', factor:'h/2' },
      { key:'simpson13', label:'Simpson 1/3',         order:'O(h⁴)', color:'#10b981', factor:'h/3' },
      { key:'simpson38', label:'Simpson 3/8',         order:'O(h⁴)', color:'#f59e0b', factor:'3h/8' }
    ];

    html += `<p class="section-label">Tabla comparativa — ∫ f(x)dx en [${a}, ${b}]</p>
    <div class="table-responsive mb-4">
      <table class="table table-sm table-hover table-dark mb-0">
        <thead><tr>
          <th>Método</th><th>n</th><th>h</th>
          <th>Factor</th><th>Σ ponderada</th>
          <th>Resultado (Bs)</th><th>Error global</th>
        </tr></thead>
        <tbody>
          ${rows.map(r => {
            const m = res[r.key];
            return `<tr>
              <td style="color:${r.color};font-weight:700">${r.label}</td>
              <td class="font-mono">${m.n}</td>
              <td class="font-mono">${_v4(m.h)}</td>
              <td class="font-mono">${r.factor}</td>
              <td class="font-mono">${_v6(m.sumW)}</td>
              <td class="font-mono fw-bold">${_v4(m.result)} Bs</td>
              <td><code style="font-size:.7rem">${r.order}</code></td>
            </tr>`;
          }).join('')}
        </tbody>
      </table>
    </div>`;

    /* Detalle del método con menor error (Simpson 1/3 por defecto) */
    html += _m4BuildDetailTable(res.simpson13, 'Detalle — Simpson 1/3 (mayor precisión)');

  /* ── Modo individual: solo la tabla de ese método ─────── */
  } else {
    html = _m4BuildDetailTable(primary, `${_m4Label(alg)} — Evaluaciones de f(x) en [${a}, ${b}]`);
  }

  out.innerHTML = html;
}

/* Genera la tabla de evaluaciones para un método ──────────────── */
function _m4BuildDetailTable(r, title) {
  const { pts, sumW, result, h, alg: m } = r;
  const factorStr  = m === 'trapecio' ? '(h/2)' : m === 'simpson13' ? '(h/3)' : '(3h/8)';
  const factorVal  = m === 'trapecio' ? h/2     : m === 'simpson13' ? h/3     : 3*h/8;

  /* Coeficiente pattern hint */
  const patternHint = {
    trapecio:  '1, 2, 2, …, 2, 1',
    simpson13: '1, 4, 2, 4, …, 4, 1',
    simpson38: '1, 3, 3, 2, 3, 3, …, 1'
  }[m] ?? '';

  const sample   = _m4Sample(pts, 40);
  const nSampled = pts.length > 40;

  const thHtml = `<thead><tr>
    <th>i</th><th>xᵢ</th><th>f(xᵢ) (Bs)</th>
    <th>Coef.</th><th>Coef.·f(xᵢ)</th>
  </tr></thead>`;

  const tbHtml = sample.map(({ item: p, isLast, isSep }) => {
    if (isSep)
      return `<tr class="text-muted">
        <td colspan="5" class="text-center py-1" style="font-size:.72rem">⋮ evaluaciones intermedias ⋮</td>
      </tr>`;

    const isEndpt  = p.i === 0 || p.i === pts.length - 1;
    const rowClass = isEndpt ? 'table-active' : '';
    return `<tr class="${rowClass}">
      <td class="font-mono">${p.i}</td>
      <td class="font-mono">${_v4(p.x)}</td>
      <td class="font-mono">${_v4(p.fx)}</td>
      <td class="font-mono fw-bold" style="color:#f59e0b">${p.coeff}</td>
      <td class="font-mono">${_v4(p.weighted)}</td>
    </tr>`;
  }).join('');

  return `
    <p class="section-label">${title}</p>
    <p class="text-muted mb-2" style="font-size:.7rem">
      h = ${_v4(h)} · Patrón de coeficientes: ${patternHint} · ${factorStr} × Σ
    </p>
    <div class="table-responsive">
      <table class="table table-sm table-hover table-dark mb-0">
        ${thHtml}<tbody>
          ${tbHtml}
          <tr class="table-info">
            <td colspan="3">Σ ponderada</td>
            <td colspan="2" class="font-mono fw-semibold">${_v6(sumW)}</td>
          </tr>
          <tr class="table-success fw-bold">
            <td colspan="3">${factorStr} × Σ = Integral estimada</td>
            <td colspan="2" class="font-mono">${_v4(result)} Bs</td>
          </tr>
        </tbody>
      </table>
    </div>
    ${nSampled ? `<p class="text-muted mt-1" style="font-size:.7rem">
      Muestra de <strong>${pts.length}</strong> evaluaciones totales. Todas se usan en el cálculo.
    </p>` : ''}`;
}

/* ================================================================
   RENDERIZADO: GRÁFICO Chart.js
================================================================ */
function _m4RenderChart(res, alg, { f, a, b }, ref) {
  const ctx = document.getElementById('m4-chart').getContext('2d');
  if (_m4Chart) { _m4Chart.destroy(); _m4Chart = null; }

  /* ── Modo comparación: gráfico de barras ─────────────── */
  if (alg === 'all') {
    const clrs = {
      trapecio:  { bg:'rgba(59,130,246,.7)',  bd:'#3b82f6'  },
      simpson13: { bg:'rgba(16,185,129,.7)',  bd:'#10b981'  },
      simpson38: { bg:'rgba(245,158,11,.7)',  bd:'#f59e0b'  }
    };
    const methods = ['trapecio','simpson13','simpson38'];
    const labels  = ['Trapecio', 'Simpson 1/3', 'Simpson 3/8'];
    const values  = methods.map(m => +res[m].result.toFixed(6));
    const refVal  = +ref.toFixed(6);

    _m4Chart = new Chart(ctx, {
      type: 'bar',
      data: {
        labels,
        datasets: [
          {
            label: 'Integral estimada (Bs)',
            data:  values,
            backgroundColor: methods.map(m => clrs[m].bg),
            borderColor:     methods.map(m => clrs[m].bd),
            borderWidth: 2, borderRadius: 6, borderSkipped: false
          },
          {
            type: 'line',
            label: `Referencia (n = 10 000): ${_v4(refVal)} Bs`,
            data:  Array(3).fill(refVal),
            borderColor: '#ef4444',
            borderDash: [7, 4], borderWidth: 2,
            pointRadius: 0, fill: false
          }
        ]
      },
      options: {
        responsive: true,
        maintainAspectRatio: false,
        animation: { duration: 400 },
        plugins: {
          legend: { labels: { color:'#94a3b8', font:{size:11}, padding:12, boxWidth:12 } },
          title: {
            display: true,
            text: `Comparación de Métodos — ∫ f(x)dx en [${a}, ${b}]`,
            color: '#e2e8f0', font:{ size:12, weight:'600' },
            padding:{ top:4, bottom:12 }
          },
          tooltip: {
            backgroundColor:'#1e293b', borderColor:'#334155', borderWidth:1,
            titleColor:'#f1f5f9', bodyColor:'#94a3b8',
            titleFont:{size:11}, bodyFont:{size:11}, padding:10,
            callbacks: {
              label: ctx => ` ${ctx.dataset.label}: ${_v4(ctx.parsed.y)} Bs`
            }
          }
        },
        scales: {
          x: { ticks:{color:'#64748b',font:{size:11}}, grid:{color:'rgba(255,255,255,.04)'} },
          y: {
            ticks:{color:'#64748b',font:{size:10}},
            grid:{color:'rgba(255,255,255,.04)'},
            title:{display:true,text:'Costo acumulado (Bs)',color:'#64748b',font:{size:10}}
          }
        }
      }
    });

  /* ── Modo individual: curva f(x) con área sombreada ──── */
  } else {
    const r       = res[alg];
    const evalPts = r.pts;
    const densN   = 250;
    const xDense  = Array.from({length: densN}, (_, i) => a + (i/(densN-1)) * (b-a));
    const yDense  = xDense.map(x => f(x));

    const clrMap  = { trapecio:'#3b82f6', simpson13:'#10b981', simpson38:'#f59e0b' };
    const clr     = clrMap[alg] ?? '#3b82f6';

    /* Marca de subintervalos verticales (segmentos verticales grises) */
    const vSegData = [];
    evalPts.forEach(p => {
      vSegData.push({ x: p.x, y: 0 });
      vSegData.push({ x: p.x, y: p.fx });
      vSegData.push({ x: p.x, y: null }); /* romper línea */
    });

    _m4Chart = new Chart(ctx, {
      type: 'line',
      data: {
        datasets: [
          /* Área bajo la curva */
          {
            label: `f(x) — Costo diario (Bs)   ∫ ≈ ${_v4(r.result)} Bs`,
            data:  xDense.map((x, i) => ({ x: +x.toFixed(5), y: +yDense[i].toFixed(5) })),
            borderColor: clr,
            backgroundColor: clr + '28',
            borderWidth: 2.4,
            pointRadius: 0,
            fill: 'origin',
            tension: .3,
            order: 2
          },
          /* Subintervalos verticales (nodos xᵢ) */
          {
            label: `Nodos xᵢ (n = ${evalPts.length - 1} subintervalos)`,
            data:  vSegData,
            type: 'line',
            borderColor: 'rgba(255,255,255,.18)',
            borderWidth: 1,
            pointRadius: 0,
            fill: false,
            spanGaps: false,
            tension: 0,
            order: 3
          },
          /* Puntos de evaluación */
          {
            label: `Evaluaciones f(xᵢ) (${evalPts.length} puntos)`,
            data:  evalPts.map(p => ({ x: +p.x.toFixed(5), y: +p.fx.toFixed(5) })),
            type: 'scatter',
            backgroundColor: '#f59e0b',
            borderColor: '#78350f',
            borderWidth: 1,
            pointRadius: evalPts.length <= 20 ? 5 : evalPts.length <= 50 ? 3 : 1.5,
            pointHoverRadius: 7,
            order: 1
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
          legend: { labels: { color:'#94a3b8', font:{size:11}, padding:12, boxWidth:12 } },
          title: {
            display: true,
            text: `${_m4Label(alg)} — Área bajo f(x) en [${a}, ${b}]`,
            color: '#e2e8f0', font:{ size:12, weight:'600' },
            padding:{ top:4, bottom:12 }
          },
          tooltip: {
            backgroundColor:'#1e293b', borderColor:'#334155', borderWidth:1,
            titleColor:'#f1f5f9', bodyColor:'#94a3b8',
            titleFont:{size:11}, bodyFont:{size:11}, padding:10,
            callbacks: {
              title: items => `x = ${items[0].parsed.x}`,
              label: ctx => ` ${ctx.dataset.label}: ${_v4(ctx.parsed.y)} Bs`
            }
          }
        },
        scales: {
          x: {
            type: 'linear',
            ticks:{ color:'#64748b', font:{size:10}, maxTicksLimit:10 },
            grid: { color:'rgba(255,255,255,.04)' },
            title:{ display:true, text:'Día del mes (x)', color:'#64748b', font:{size:10} }
          },
          y: {
            ticks:{ color:'#64748b', font:{size:10} },
            grid: { color:'rgba(255,255,255,.04)' },
            title:{ display:true, text:'Costo diario f(x) (Bs)', color:'#64748b', font:{size:10} }
          }
        }
      }
    });
  }
}

/* ================================================================
   RENDERIZADO: INTERPRETACIÓN AUTOMÁTICA
================================================================ */
function _m4RenderInterp(res, primary, alg, { funcStr, a, b }, ref) {
  const out  = document.getElementById('m4-interp-out');
  const main = primary.result;
  const dAbs = Math.abs(main - ref);
  const dRel = Math.abs(dAbs / ref) * 100;
  const fAvg = main / (b - a);           /* costo promedio diario */

  /* ── Cálculo de cuánto más preciso es Simpson vs Trapecio ── */
  let ratioHtml = '';
  if (alg === 'all' && res.trapecio && res.simpson13) {
    const eTrap = Math.abs(res.trapecio.result  - ref);
    const eS13  = Math.abs(res.simpson13.result - ref);
    const eS38  = Math.abs(res.simpson38.result - ref);
    const ratio = eTrap > 0 ? (eTrap / Math.max(eS13, 1e-15)).toFixed(1) : '∞';
    ratioHtml = ` Simpson 1/3 es <strong>${ratio}×</strong> más preciso que el Trapecio con el mismo n.`;
  }

  /* ── Texto narrativo según el modo ──────────────────────── */
  let narr;

  if (alg === 'all') {
    const rT  = res.trapecio.result;
    const rS1 = res.simpson13.result;
    const rS8 = res.simpson38.result;
    const eT  = Math.abs(rT  - ref);
    const eS1 = Math.abs(rS1 - ref);
    const eS8 = Math.abs(rS8 - ref);
    const best = eS1 <= eS8 ? 'Simpson 1/3' : 'Simpson 3/8';

    narr = `La comparación de los tres métodos sobre [${a}, ${b}] con la misma configuración muestra:<br>
      &nbsp;&nbsp;· <strong style="color:#3b82f6">Trapecio</strong>: ${_v4(rT)} Bs
        — Error ${_v6(eT)} Bs — O(h²)<br>
      &nbsp;&nbsp;· <strong style="color:#10b981">Simpson 1/3</strong>: ${_v4(rS1)} Bs
        — Error ${_v6(eS1)} Bs — O(h⁴)<br>
      &nbsp;&nbsp;· <strong style="color:#f59e0b">Simpson 3/8</strong>: ${_v4(rS8)} Bs
        — Error ${_v6(eS8)} Bs — O(h⁴)<br><br>
      <strong>${best}</strong> ofrece la mayor precisión en este caso.${ratioHtml}
      Reducir h a la mitad divide el error del Trapecio por <strong>4</strong> y el de Simpson por <strong>16</strong>.`;

  } else if (alg === 'trapecio') {
    narr = `La <strong>Regla del Trapecio</strong> aproxima cada subintervalo como un trapecio de base h = ${_v4(primary.h)}.
      Los extremos reciben coeficiente 1 y los puntos interiores coeficiente 2.
      El error global es O(h²): con h = ${_v4(primary.h)}, el error real calculado es
      <strong>${_v6(dAbs)} Bs</strong> (${dRel.toFixed(4)}% relativo).
      Para el mismo n, Simpson 1/3 reduciría este error por un factor ≈ h² ≈ ${_v4(primary.h*primary.h)}.`;

  } else if (alg === 'simpson13') {
    narr = `<strong>Simpson 1/3</strong> ajusta parábolas a pares de subintervalos (n = ${primary.n}, par).
      Los coeficientes siguen el patrón 1·4·2·4·…·4·1, dando mayor peso a los puntos impares.
      Error global O(h⁴): con h = ${_v4(primary.h)}, el error real es
      <strong>${_v6(dAbs)} Bs</strong> (${dRel.toFixed(4)}% relativo).
      Es el método más eficiente por evaluación de función para la mayoría de funciones continuas.`;

  } else { /* simpson38 */
    narr = `<strong>Simpson 3/8</strong> ajusta polinomios cúbicos a triadas de subintervalos (n = ${primary.n}, múltiplo de 3).
      Los coeficientes siguen el patrón 1·3·3·2·3·3·…·1, con los puntos de unión entre grupos obteniendo coeficiente 2.
      Error global O(h⁴): con h = ${_v4(primary.h)}, el error real es
      <strong>${_v6(dAbs)} Bs</strong> (${dRel.toFixed(4)}% relativo).
      Útil cuando n debe ser múltiplo de 3 por la naturaleza del problema de muestreo.`;
  }

  /* ── Métricas ─────────────────────────────────────────── */
  const metrics = [
    { label: 'Método',                  value: _m4Label(alg) },
    { label: 'Intervalo [a, b]',        value: `[${a}, ${b}] días` },
    { label: 'Subintervalos n',         value: `${primary.n}  (h = ${_v4(primary.h)} días)` },
    { label: '∫ f(x)dx estimada',       value: `${_v4(main)} Bs` },
    { label: 'Referencia n = 10 000',   value: `${_v4(ref)} Bs` },
    { label: 'Error absoluto |Δ|',      value: `${_v6(dAbs)} Bs` },
    { label: 'Error relativo',          value: `${dRel.toFixed(4)} %` },
    { label: 'Costo promedio diario',   value: `${_v4(fAvg)} Bs / día` },
  ];

  /* ── HTML final ──────────────────────────────────────── */
  out.innerHTML = `
    <div class="i-result">
      <span class="i-big">${_v4(main)} <small>Bs</small></span>
      <span>Gasto acumulado estimado en [${a}, ${b}] días — ${_m4Label(alg)}</span>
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
      ${narr}<br><br>
      La función
      <code style="background:rgba(255,255,255,.08);padding:.1rem .45rem;border-radius:4px">
        f(x) = ${funcStr}
      </code>
      representa el costo diario de la canasta básica en Bolivia (Bs/día).
      La integral <strong>∫<sub>${a}</sub><sup>${b}</sup> f(x) dx ≈ ${_v4(main)} Bs</strong>
      cuantifica el gasto acumulado total en el período —
      equivalente a la <em>pérdida real del poder adquisitivo</em> de una familia promedio
      durante la crisis de abastecimiento.
      El costo promedio diario resultante es <strong>${_v4(fAvg)} Bs/día</strong>.
    </p>

    ${dRel > 1 ? `
      <div class="i-warning mt-2">
        <i class="bi bi-exclamation-triangle-fill me-2"></i>
        Error relativo del <strong>${dRel.toFixed(2)}%</strong>.
        Aumente n para mayor precisión.
        ${alg === 'trapecio' ? 'Use <strong>Simpson 1/3</strong> para reducir el error al mismo costo computacional.' : ''}
      </div>` : ''}`;
}

/* ================================================================
   HELPERS INTERNOS
================================================================ */
function _m4Error(msg) {
  document.getElementById('m4-table-out').innerHTML =
    `<div class="i-warning">
       <i class="bi bi-exclamation-triangle-fill me-2"></i>
       <strong>Error:</strong> ${msg}
     </div>`;
}

function _m4ShowTab(paneId) {
  ['m4-tbl', 'm4-cht', 'm4-int'].forEach(id => {
    const p = document.getElementById(id);
    if (p) {
      p.classList.toggle('show',   id === paneId);
      p.classList.toggle('active', id === paneId);
    }
  });
  document.querySelectorAll(
    '[data-bs-target="#m4-tbl"],[data-bs-target="#m4-cht"],[data-bs-target="#m4-int"]'
  ).forEach(btn => btn.classList.toggle('active', btn.dataset.bsTarget === `#${paneId}`));
}

/* Muestra representativa de filas */
function _m4Sample(arr, maxRows = 40) {
  if (arr.length <= maxRows) {
    return arr.map((item, i) => ({ item, isLast: i === arr.length - 1, isSep: false }));
  }
  const headN = Math.floor(maxRows * 0.75);
  return [
    ...arr.slice(0, headN).map(item       => ({ item, isLast: false, isSep: false })),
    { item: null, isLast: false, isSep: true },
    ...arr.slice(-5).map((item, i, a) => ({ item, isLast: i === a.length - 1, isSep: false }))
  ];
}

/* Formateo numérico */
function _v4(v) {
  if (!isFinite(v) || isNaN(v)) return '—';
  return parseFloat(v.toFixed(4)).toString();
}
function _v6(v) {
  if (!isFinite(v) || isNaN(v)) return '—';
  const a = Math.abs(v);
  if (a >= 1e6 || (a > 0 && a < 1e-5)) return v.toExponential(4);
  return parseFloat(v.toFixed(6)).toString();
}

/* ================================================================
   INICIALIZACIÓN: resize al cambiar de pestaña
================================================================ */
document.addEventListener('DOMContentLoaded', () => {
  document.querySelectorAll('[data-bs-target="#m4-cht"]').forEach(btn => {
    btn.addEventListener('shown.bs.tab', () => { if (_m4Chart) _m4Chart.resize(); });
  });
});
