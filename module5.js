'use strict';

let _m5Chart = null;

// ── Function parser ──────────────────────────────────────────────────────────
function _m5ParseF(expr) {
  try {
    const fn = new Function('x',
      'const {sin,cos,tan,exp,log,sqrt,abs,PI,pow,min,max,floor,ceil,sign,sinh,cosh,tanh}=Math;' +
      'return (' + expr + ');');
    fn(1);
    return fn;
  } catch (e) {
    throw new Error('Error en expresión: ' + e.message);
  }
}

// ── Bisection ────────────────────────────────────────────────────────────────
function _runBiseccion(f, a, b, tol, maxIter) {
  var fa0 = f(a), fb0 = f(b);
  if (!isFinite(fa0) || !isFinite(fb0))
    throw new Error('f(a) o f(b) no es finita. Verifique la función y el intervalo.');
  if (fa0 * fb0 > 0)
    throw new Error('f(a) y f(b) deben tener signos opuestos (Teorema de Bolzano).');

  var iters = [];
  var an = a, bn = b, converged = false;

  for (var k = 1; k <= maxIter; k++) {
    var c  = (an + bn) / 2;
    var fa = f(an), fb = f(bn), fc = f(c);
    var err = (bn - an) / 2;
    iters.push({ k: k, a: an, b: bn, c: c, fa: fa, fb: fb, fc: fc, error: err });

    if (Math.abs(fc) <= tol || err <= tol) { converged = true; break; }
    if (fa * fc < 0) bn = c; else an = c;
  }

  return { root: iters[iters.length - 1].c, iters: iters, converged: converged, iterCount: iters.length };
}

// ── Newton-Raphson ───────────────────────────────────────────────────────────
function _runNewton(f, fp, x0, tol, maxIter) {
  var iters = [];
  var x = x0, converged = false;

  for (var k = 1; k <= maxIter; k++) {
    var fx  = f(x);
    var fpx = fp(x);
    if (Math.abs(fpx) < 1e-14)
      throw new Error("f'(x) ≈ 0 en x = " + x.toFixed(6) + ". División por cero — elija otro x₀.");
    var dx   = fx / fpx;
    var xNew = x - dx;
    var err  = Math.abs(dx);
    iters.push({ k: k, x: x, fx: fx, fpx: fpx, dx: dx, xNew: xNew, error: err });
    x = xNew;
    if (err <= tol || Math.abs(fx) <= tol) { converged = true; break; }
  }

  return { root: x, iters: iters, converged: converged, iterCount: iters.length };
}

// ── Secant ───────────────────────────────────────────────────────────────────
function _runSecante(f, x0, x1, tol, maxIter) {
  var iters = [];
  var xPrev = x0, xCurr = x1, converged = false;

  for (var k = 1; k <= maxIter; k++) {
    var fPrev = f(xPrev);
    var fCurr = f(xCurr);
    var denom = fCurr - fPrev;
    if (Math.abs(denom) < 1e-14)
      throw new Error('f(xn) - f(xn-1) ≈ 0 en iteración ' + k + '. Método estancado.');
    var xNew = xCurr - fCurr * (xCurr - xPrev) / denom;
    var err  = Math.abs(xNew - xCurr);
    iters.push({ k: k, x0: xPrev, x1: xCurr, fx0: fPrev, fx1: fCurr, x2: xNew, error: err });
    xPrev = xCurr;
    xCurr = xNew;
    if (err <= tol || Math.abs(fCurr) <= tol) { converged = true; break; }
  }

  return { root: xCurr, iters: iters, converged: converged, iterCount: iters.length };
}

// ── Main entry ───────────────────────────────────────────────────────────────
function runModule5() {
  var alg      = document.getElementById('m5-alg').value;
  var funcStr  = document.getElementById('m5-func').value.trim();
  var derivStr = document.getElementById('m5-deriv').value.trim();
  var xa       = parseFloat(document.getElementById('m5-xa').value);
  var xb       = parseFloat(document.getElementById('m5-xb').value);
  var tol      = parseFloat(document.getElementById('m5-tol').value);
  var maxIter  = parseInt(document.getElementById('m5-maxiter').value, 10);

  if (!funcStr) { alert('Ingrese la función f(x).'); return; }
  if (isNaN(xa)) { alert('Ingrese un valor válido para x0 / a.'); return; }
  if (alg !== 'newton' && isNaN(xb)) { alert('Ingrese un valor válido para x1 / b.'); return; }
  if (alg === 'biseccion' && xa >= xb) { alert('Para Bisección se requiere a < b.'); return; }
  if (tol <= 0 || isNaN(tol)) { alert('La tolerancia debe ser un número positivo.'); return; }
  if (maxIter < 1) { alert('Max. iteraciones debe ser >= 1.'); return; }

  var f, fp;
  try {
    f = _m5ParseF(funcStr);
    if (alg === 'newton') {
      if (!derivStr) { alert("Ingrese la derivada f'(x) para Newton-Raphson."); return; }
      fp = _m5ParseF(derivStr);
    }
  } catch (e) { alert(e.message); return; }

  var result;
  try {
    if      (alg === 'biseccion') result = _runBiseccion(f, xa, xb, tol, maxIter);
    else if (alg === 'newton')    result = _runNewton(f, fp, xa, tol, maxIter);
    else                          result = _runSecante(f, xa, xb, tol, maxIter);
  } catch (e) { alert(e.message); return; }

  var inp = { alg: alg, funcStr: funcStr, derivStr: derivStr, xa: xa, xb: xb, tol: tol, maxIter: maxIter, f: f, fp: fp };

  _m5RenderTable(result, inp);
  _m5RenderChart(result, inp);
  _m5RenderInterp(result, inp);
  _m5ActivateTab('m5-tbl');
}

// ── Table ────────────────────────────────────────────────────────────────────
function _m5Sample(iters) {
  if (iters.length <= 40) return iters.map(function(r) { return { item: r, isSep: false }; });
  var cutoff = Math.floor(iters.length * 0.75);
  var head = iters.slice(0, cutoff).map(function(r) { return { item: r, isSep: false }; });
  var tail = iters.slice(-5).map(function(r) { return { item: r, isSep: false }; });
  return head.concat([{ item: null, isSep: true }], tail);
}

function _m5RenderTable(result, inp) {
  var alg = inp.alg;
  var iters = result.iters, converged = result.converged, root = result.root, iterCount = result.iterCount;
  var sampled  = _m5Sample(iters);
  var lastItem = iters[iters.length - 1];
  var headers  = [];

  if (alg === 'biseccion') {
    headers = ['n', 'a', 'b', 'c = (a+b)/2', 'f(a)', 'f(b)', 'f(c)', '|b-a|/2', 'Subintervalo'];
  } else if (alg === 'newton') {
    headers = ['n', 'xn', 'f(xn)', "f'(xn)", 'dx = f/f\'', 'xn+1', '|dx|'];
  } else {
    headers = ['n', 'xn-1', 'xn', 'f(xn-1)', 'f(xn)', 'xn+1', '|error|'];
  }

  var rows = sampled.map(function(entry) {
    if (entry.isSep) return null;
    var r = entry.item;
    if (alg === 'biseccion') {
      var subint = (r.fa * r.fc < 0) ? '[a, c]' : '[c, b]';
      return [r.k, _r6(r.a), _r6(r.b), '<strong>' + _r6(r.c) + '</strong>',
              _r6(r.fa), _r6(r.fb), _r6(r.fc), _rE(r.error), subint];
    }
    if (alg === 'newton') {
      return [r.k, _r6(r.x), _r6(r.fx), _r6(r.fpx),
              _r6(r.dx), '<strong>' + _r6(r.xNew) + '</strong>', _rE(r.error)];
    }
    return [r.k, _r6(r.x0), _r6(r.x1),
            _r6(r.fx0), _r6(r.fx1), '<strong>' + _r6(r.x2) + '</strong>', _rE(r.error)];
  });

  var th = headers.map(function(h) { return '<th>' + h + '</th>'; }).join('');
  var tbody = sampled.map(function(entry, i) {
    if (entry.isSep) {
      return '<tr class="text-secondary"><td colspan="' + headers.length + '" style="text-align:center">&#8942;</td></tr>';
    }
    var isLast = entry.item === lastItem;
    var cls = isLast ? ' class="table-success"' : '';
    return '<tr' + cls + '>' + rows[i].map(function(c) { return '<td>' + c + '</td>'; }).join('') + '</tr>';
  }).join('');

  var convBadge = converged
    ? '<span class="badge bg-success ms-2">Convergió — ' + iterCount + ' iteraciones</span>'
    : '<span class="badge bg-warning text-dark ms-2">No convergió (' + iterCount + ' iter.)</span>';

  var theoryId = 'm5-theory-' + alg;
  var residualStr = _rE(Math.abs(inp.f(root)));

  document.getElementById('m5-table-out').innerHTML =
    '<div class="theory-card mb-3">' +
      '<button class="theory-toggle" type="button" data-bs-toggle="collapse" data-bs-target="#' + theoryId + '">' +
        '<i class="bi bi-book-half me-2"></i>Fundamento teórico — ' + _m5Label(alg) +
        '<i class="bi bi-chevron-down ms-auto"></i>' +
      '</button>' +
      '<div class="collapse" id="' + theoryId + '">' +
        '<div class="theory-body">' + _m5Theory(alg) + '</div>' +
      '</div>' +
    '</div>' +
    '<div class="d-flex align-items-center mb-2">' +
      '<span class="section-label">Tabla de Iteraciones</span>' + convBadge +
    '</div>' +
    '<div class="table-responsive">' +
      '<table class="table table-sm table-hover table-dark mb-0">' +
        '<thead><tr>' + th + '</tr></thead>' +
        '<tbody>' + tbody + '</tbody>' +
      '</table>' +
    '</div>' +
    '<div class="mt-2 text-end" style="font-size:.8rem;color:var(--text-lo)">' +
      'Raíz estimada: <strong style="color:var(--m5)">' + _r8(root) + '</strong>' +
      ' &nbsp;|&nbsp; |f(raíz)| = ' + residualStr +
    '</div>';
}

// ── Chart ────────────────────────────────────────────────────────────────────
function _m5RenderChart(result, inp) {
  var alg = inp.alg, f = inp.f, xa = inp.xa, xb = inp.xb;
  var iters = result.iters, root = result.root;

  // Determine plot domain
  var lo, hi, margin;
  if (alg === 'biseccion') {
    lo = Math.min(xa, xb);
    hi = Math.max(xa, xb);
  } else {
    lo = xa; hi = xa;
    if (alg === 'secante') {
      lo = Math.min(xa, xb);
      hi = Math.max(xa, xb);
    }
    if (isFinite(root)) {
      lo = Math.min(lo, root);
      hi = Math.max(hi, root);
    }
    margin = (hi - lo) * 0.4 || 3;
    lo -= margin;
    hi += margin;
  }
  if (!isFinite(lo) || !isFinite(hi) || hi - lo < 0.01) {
    lo = xa - 5; hi = xa + 5;
  }

  // f(x) curve
  var N = 300;
  var step = (hi - lo) / N;
  var curvePts = [];
  var yVals = [];
  for (var i = 0; i <= N; i++) {
    var cx = lo + i * step;
    var cy;
    try { cy = f(cx); } catch (e) { cy = NaN; }
    if (isFinite(cy) && Math.abs(cy) < 1e9) {
      curvePts.push({ x: cx, y: cy });
      yVals.push(cy);
    }
  }

  // Iteration points: (xn, f(xn))
  var iterPts = [];
  for (var j = 0; j < iters.length; j++) {
    var r = iters[j];
    if (alg === 'biseccion')       iterPts.push({ x: r.c,  y: r.fc });
    else if (alg === 'newton')     iterPts.push({ x: r.x,  y: r.fx });
    else                           iterPts.push({ x: r.x1, y: r.fx1 });
  }

  // Color gradient orange → green for iteration convergence
  var nc = iterPts.length;
  var iterColors = iterPts.map(function(_, idx) {
    var t = nc <= 1 ? 1 : idx / (nc - 1);
    var r2 = Math.round(245 + (34  - 245) * t);
    var g2 = Math.round(158 + (197 - 158) * t);
    var b2 = Math.round(11  + (94  - 11)  * t);
    return 'rgba(' + r2 + ',' + g2 + ',' + b2 + ',0.9)';
  });

  var yMin = yVals.length ? Math.min.apply(null, yVals.concat([0])) : -1;
  var yMax = yVals.length ? Math.max.apply(null, yVals.concat([0])) :  1;
  var yPad = (yMax - yMin) * 0.12 || 1;

  var datasets = [
    {
      label: 'f(x)',
      type: 'line',
      data: curvePts,
      borderColor: 'rgba(96,165,250,0.85)',
      backgroundColor: 'transparent',
      borderWidth: 2,
      pointRadius: 0,
      tension: 0,
      parsing: false,
      order: 4
    },
    {
      label: 'y = 0',
      type: 'line',
      data: [{ x: lo, y: 0 }, { x: hi, y: 0 }],
      borderColor: 'rgba(255,255,255,0.18)',
      borderWidth: 1,
      borderDash: [6, 4],
      pointRadius: 0,
      parsing: false,
      order: 5
    },
    {
      label: 'Iteraciones (xn, f(xn))',
      type: 'scatter',
      data: iterPts,
      backgroundColor: iterColors,
      borderColor: iterColors,
      pointRadius: 5,
      pointHoverRadius: 7,
      parsing: false,
      order: 2
    },
    {
      label: 'Raíz ≈ ' + _r6(root),
      type: 'scatter',
      data: [{ x: root, y: 0 }],
      backgroundColor: 'rgba(52,211,153,1)',
      borderColor: '#ffffff',
      borderWidth: 2,
      pointRadius: 10,
      pointStyle: 'rectRot',
      parsing: false,
      order: 1
    }
  ];

  var ctx = document.getElementById('m5-chart').getContext('2d');
  if (_m5Chart) { _m5Chart.destroy(); _m5Chart = null; }

  _m5Chart = new Chart(ctx, {
    type: 'scatter',
    data: { datasets: datasets },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: { duration: 400 },
      plugins: {
        legend: {
          labels: { color: '#cbd5e1', font: { size: 11 }, usePointStyle: true }
        },
        tooltip: {
          callbacks: {
            label: function(ctx) {
              var p = ctx.raw;
              return '(' + _r6(p.x) + ', ' + _r6(p.y) + ')';
            }
          }
        }
      },
      scales: {
        x: {
          type: 'linear',
          title: { display: true, text: 'x', color: '#94a3b8' },
          ticks: { color: '#64748b' },
          grid: { color: 'rgba(255,255,255,0.05)' },
          min: lo,
          max: hi
        },
        y: {
          type: 'linear',
          title: { display: true, text: 'f(x)', color: '#94a3b8' },
          ticks: { color: '#64748b' },
          grid: { color: 'rgba(255,255,255,0.05)' },
          suggestedMin: yMin - yPad,
          suggestedMax: yMax + yPad
        }
      }
    }
  });
}

// ── Interpretation ───────────────────────────────────────────────────────────
function _m5RenderInterp(result, inp) {
  var root = result.root, iters = result.iters, converged = result.converged, iterCount = result.iterCount;
  var alg = inp.alg, f = inp.f, tol = inp.tol;
  var residual = Math.abs(f(root));
  var lastIter = iters[iters.length - 1];

  var convRates = {
    biseccion: 'Lineal (orden 1) — cada iteración gana ~1 dígito decimal',
    newton:    'Cuadrática (orden 2) — los dígitos correctos se duplican por iteración',
    secante:   'Superlineal (orden ≈ 1.618, φ) — sin necesidad de derivada analítica'
  };
  var convRate = convRates[alg] || '';

  var scenarioText = converged
    ? 'El análisis del Escenario E identifica el <strong>umbral crítico en x ≈ ' + _r6(root) + '</strong>. ' +
      'En el contexto de la crisis de suministros en Bolivia (Bs), este valor puede representar ' +
      'el día exacto en que el costo acumulado de la canasta básica supera el ingreso mensual mínimo, ' +
      'o la tasa de reabastecimiento de combustible que equilibra el consumo diario de reservas. ' +
      'Conocer este umbral permite anticipar intervenciones antes de que el sistema alcance el punto de quiebre.'
    : 'El método <strong>' + _m5Label(alg) + '</strong> no convergió en ' + iterCount + ' iteraciones ' +
      'con tolerancia ' + tol + '. Considere: ampliar el intervalo de búsqueda, reducir la tolerancia, ' +
      'elegir una aproximación inicial más próxima a la raíz, o verificar que la función sea continua en el dominio.';

  var metrics = [
    { label: 'Raíz hallada x*',       value: _r8(root) },
    { label: '|f(x*)| residuo',       value: _rE(residual) },
    { label: 'Iteraciones totales',   value: '' + iterCount },
    { label: 'Convergió',             value: converged ? '✓ Sí' : '✗ No' },
    { label: 'Error final',           value: _rE(lastIter.error) },
    { label: 'Orden de convergencia', value: convRate.split(' ')[0] }
  ];

  var metricsHtml = metrics.map(function(m) {
    return '<div class="i-metric">' +
             '<div class="i-metric-lbl">' + m.label + '</div>' +
             '<div class="i-metric-val">' + m.value + '</div>' +
           '</div>';
  }).join('');

  var warning = !converged
    ? 'El método no convergió. Verifique las condiciones iniciales o amplíe el máx. de iteraciones.'
    : residual > tol * 1000
    ? 'El residuo |f(x*)| es alto en relación a la tolerancia. Considere mayor precisión.'
    : '';

  var warnHtml = warning
    ? '<div class="i-warning mt-3"><i class="bi bi-exclamation-triangle-fill me-2"></i>' + warning + '</div>'
    : '';

  var rowBis = (alg === 'biseccion') ? ' class="table-active"' : '';
  var rowNwt = (alg === 'newton')    ? ' class="table-active"' : '';
  var rowSec = (alg === 'secante')   ? ' class="table-active"' : '';

  var cmpTable =
    '<table class="table table-sm table-dark table-bordered mt-3" style="font-size:.8rem">' +
      '<thead><tr><th>Método</th><th>Orden</th><th>Garantía</th><th>Costo/iter.</th></tr></thead>' +
      '<tbody>' +
        '<tr' + rowBis + '><td>Bisección</td><td>1</td><td>Siempre (Bolzano)</td><td>1 eval f</td></tr>' +
        '<tr' + rowNwt + '><td>Newton-Raphson</td><td>2</td><td>Local (x₀ cercano)</td><td>1 eval f + f\'</td></tr>' +
        '<tr' + rowSec + '><td>Secante</td><td>≈1.618</td><td>Local</td><td>1 eval f</td></tr>' +
      '</tbody>' +
    '</table>';

  document.getElementById('m5-interp-out').innerHTML =
    '<div class="i-result">' +
      '<span class="i-big">' + _r6(root) + '</span>' +
      '<span>Umbral crítico — Escenario E: Crisis de Suministros Bolivia</span>' +
    '</div>' +
    '<div class="row g-2 mt-2">' + metricsHtml + '</div>' +
    '<hr style="border-color:var(--border);margin:1rem 0">' +
    '<h6 style="color:var(--m5);font-size:.8rem;text-transform:uppercase;letter-spacing:.5px">' +
      '<i class="bi bi-lightning-charge me-1"></i>Orden de Convergencia' +
    '</h6>' +
    '<p style="font-size:.85rem;line-height:1.6;color:var(--text-hi)">' + convRate + '.</p>' +
    cmpTable +
    '<h6 style="color:var(--m5);font-size:.8rem;text-transform:uppercase;letter-spacing:.5px;margin-top:1rem">' +
      '<i class="bi bi-geo-alt me-1"></i>Interpretación Económica' +
    '</h6>' +
    '<p style="font-size:.85rem;line-height:1.6;color:var(--text-hi)">' + scenarioText + '</p>' +
    warnHtml;
}

// ── Theory blocks ────────────────────────────────────────────────────────────
function _m5Theory(alg) {
  if (alg === 'biseccion') {
    return '<p>El <strong>Método de Bisección</strong> divide sucesivamente el intervalo [a, b] a la mitad, ' +
           'seleccionando el subintervalo donde la función cambia de signo (Teorema de Bolzano).</p>' +
           '<p><strong>Iteración:</strong> c = (a + b) / 2. ' +
           'Si f(a)·f(c) &lt; 0 → nuevo intervalo [a, c]; si no → [c, b].</p>' +
           '<p><strong>Cota de error:</strong> |x* − c<sub>n</sub>| ≤ (b − a) / 2<sup>n</sup>.<br>' +
           '<strong>Convergencia:</strong> Lineal (orden 1), siempre garantizada si f(a)·f(b) &lt; 0.</p>';
  }
  if (alg === 'newton') {
    return '<p>El <strong>Método de Newton-Raphson</strong> reemplaza la curva f por su recta tangente en x<sub>n</sub> ' +
           'y toma el cero de dicha recta como siguiente aproximación.</p>' +
           '<p><strong>Fórmula:</strong> x<sub>n+1</sub> = x<sub>n</sub> − f(x<sub>n</sub>) / f\'(x<sub>n</sub>)</p>' +
           '<p><strong>Convergencia:</strong> Cuadrática (orden 2) cerca de una raíz simple — el número de ' +
           'dígitos correctos se duplica en cada paso. Requiere f\'(x<sub>n</sub>) ≠ 0 y x₀ suficientemente cercano.</p>';
  }
  return '<p>El <strong>Método de la Secante</strong> aproxima f\'(x<sub>n</sub>) mediante la pendiente de la ' +
         'secante entre los dos últimos puntos, eliminando la necesidad de calcular la derivada analítica.</p>' +
         '<p><strong>Fórmula:</strong> x<sub>n+1</sub> = x<sub>n</sub> − f(x<sub>n</sub>) · ' +
         '(x<sub>n</sub> − x<sub>n-1</sub>) / (f(x<sub>n</sub>) − f(x<sub>n-1</sub>))</p>' +
         '<p><strong>Convergencia:</strong> Superlineal con orden φ ≈ 1.618 (número áureo). ' +
         'Más rápida que Bisección, marginalmente más lenta que Newton, sin requerir derivada.</p>';
}

// ── Tab activation ───────────────────────────────────────────────────────────
function _m5ActivateTab(paneId) {
  var panes = ['m5-tbl', 'm5-cht', 'm5-int'];
  for (var i = 0; i < panes.length; i++) {
    var id   = panes[i];
    var pane = document.getElementById(id);
    var btn  = document.querySelector('[data-bs-target="#' + id + '"]');
    if (!pane || !btn) continue;
    var active = id === paneId;
    pane.classList.toggle('show',   active);
    pane.classList.toggle('active', active);
    btn.classList.toggle('active',  active);
  }
}

// ── Formatters ───────────────────────────────────────────────────────────────
function _r6(v) {
  if (!isFinite(v)) return '—';
  return parseFloat(v.toPrecision(6)).toString();
}
function _r8(v) {
  if (!isFinite(v)) return '—';
  return parseFloat(v.toPrecision(8)).toString();
}
function _rE(v) {
  if (!isFinite(v)) return '—';
  if (v === 0) return '0';
  if (Math.abs(v) < 1e-3 || Math.abs(v) >= 1e6) return v.toExponential(4);
  return parseFloat(v.toPrecision(4)).toString();
}
function _m5Label(alg) {
  var labels = { biseccion: 'Bisección', newton: 'Newton-Raphson', secante: 'Secante' };
  return labels[alg] || alg;
}

// ── Chart resize on tab show ─────────────────────────────────────────────────
document.addEventListener('DOMContentLoaded', function() {
  var btns = document.querySelectorAll('[data-bs-target="#m5-cht"]');
  for (var i = 0; i < btns.length; i++) {
    (function(btn) {
      btn.addEventListener('shown.bs.tab', function() { if (_m5Chart) _m5Chart.resize(); });
      btn.addEventListener('click', function() {
        setTimeout(function() { if (_m5Chart) _m5Chart.resize(); }, 50);
      });
    })(btns[i]);
  }
});
