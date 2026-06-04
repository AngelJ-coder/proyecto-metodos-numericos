/* ================================================================
   module1.js — Módulo 1: Sistemas de Ecuaciones Lineales
   Escenario A: Distribución de combustible — Bolivia
   Algoritmos: LU · Jacobi · Gauss-Seidel · SOR · Gradiente Conjugado
================================================================ */

'use strict';

/* ── Instancia singleton del gráfico ─────────────────────── */
let _m1Chart = null;

/* ================================================================
   LECTURA DE ENTRADAS DESDE EL DOM
================================================================ */
function getM1Inputs() {
  const n       = parseInt(document.getElementById('m1-size').value);
  const alg     = document.getElementById('m1-alg').value;
  const tol     = parseFloat(document.getElementById('m1-tol').value)     || 1e-6;
  const maxIter = parseInt(document.getElementById('m1-maxiter').value)   || 100;
  const omega   = parseFloat(document.getElementById('m1-omega').value)   || 1.25;

  const A = [], b = [];
  for (let i = 0; i < n; i++) {
    A.push([]);
    for (let j = 0; j < n; j++) {
      const v = parseFloat(document.getElementById(`m1-a-${i}-${j}`).value);
      if (isNaN(v)) throw new Error(`Valor inválido en A[${i+1}][${j+1}]`);
      A[i].push(v);
    }
    const bi = parseFloat(document.getElementById(`m1-b-${i}`).value);
    if (isNaN(bi)) throw new Error(`Valor inválido en b[${i+1}]`);
    b.push(bi);
  }
  return { n, A, b, alg, tol, maxIter, omega };
}

/* ================================================================
   ÁLGEBRA LINEAL — UTILIDADES
================================================================ */
const _mv   = (A, x) => A.map(row => row.reduce((s, a, j) => s + a * x[j], 0));
const _vsub = (a, b) => a.map((v, i) => v - b[i]);
const _vadd = (a, b) => a.map((v, i) => v + b[i]);
const _vscl = (v, s) => v.map(x => x * s);
const _vdot = (a, b) => a.reduce((s, v, i) => s + v * b[i], 0);
const _vnrm = v => Math.sqrt(_vdot(v, v));

function _isDiagDominant(A, n) {
  for (let i = 0; i < n; i++) {
    const diag = Math.abs(A[i][i]);
    const off  = A[i].reduce((s, v, j) => j !== i ? s + Math.abs(v) : s, 0);
    if (diag <= off) return false;
  }
  return true;
}

function _isSymmetric(A, n, eps = 1e-9) {
  for (let i = 0; i < n; i++)
    for (let j = i + 1; j < n; j++)
      if (Math.abs(A[i][j] - A[j][i]) > eps) return false;
  return true;
}

/* ================================================================
   ALGORITMO 1: FACTORIZACIÓN LU — Doolittle (sin pivoteo parcial)
   A = L · U
   Ly = b  →  sustitución hacia adelante
   Ux = y  →  sustitución hacia atrás
================================================================ */
function _solveLU(A, b, n) {
  /* Copias para no mutar entradas */
  const U = A.map(row => [...row]);
  const L = Array.from({ length: n }, (_, i) =>
    Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))
  );
  const steps = []; /* registro pedagógico de eliminaciones */

  /* ── Factorización ───────────────────────────────────── */
  for (let k = 0; k < n; k++) {
    if (Math.abs(U[k][k]) < 1e-14)
      throw new Error(
        `Pivote ≈ 0 en posición (${k+1},${k+1}). Reordene las ecuaciones o use pivoteo.`
      );
    for (let i = k + 1; i < n; i++) {
      const m  = U[i][k] / U[k][k];
      L[i][k]  = m;
      for (let j = k; j < n; j++) U[i][j] -= m * U[k][j];
      U[i][k]  = 0; /* exactitud numérica */
      steps.push({ paso: steps.length + 1, fila: i + 1, pivote: k + 1, m });
    }
  }

  /* ── Sustitución adelante: Ly = b ────────────────────── */
  const y = Array(n).fill(0);
  for (let i = 0; i < n; i++) {
    y[i] = b[i] - L[i].slice(0, i).reduce((s, v, j) => s + v * y[j], 0);
    /* L[i][i] = 1, no dividir */
  }

  /* ── Sustitución atrás: Ux = y ───────────────────────── */
  const x = Array(n).fill(0);
  for (let i = n - 1; i >= 0; i--) {
    x[i] = (y[i] - U[i].slice(i + 1)
               .reduce((s, v, j) => s + v * x[i + 1 + j], 0)) / U[i][i];
  }

  const residual = _vnrm(_vsub(_mv(A, x), b));
  return { solution: x, L, U, y, steps, residual, converged: true, iterCount: n };
}

/* ================================================================
   ALGORITMO 2: JACOBI
   x_i^(k+1) = ( b_i − Σ_{j≠i} a_ij · x_j^(k) ) / a_ii
================================================================ */
function _solveJacobi(A, b, n, tol, maxIter) {
  let x = Array(n).fill(0);
  const iters = [];

  for (let k = 0; k < maxIter; k++) {
    const xNew = Array(n).fill(0);
    for (let i = 0; i < n; i++) {
      xNew[i] = (b[i] - A[i].reduce((s, a, j) => j !== i ? s + a * x[j] : s, 0)) / A[i][i];
    }
    const err = _vnrm(_vsub(xNew, x)) / (_vnrm(xNew) + 1e-15);
    iters.push({ k: k + 1, x: [...xNew], error: err });
    x = xNew;
    if (err < tol) return { solution: x, iters, converged: true, iterCount: k + 1 };
  }
  return { solution: x, iters, converged: false, iterCount: maxIter };
}

/* ================================================================
   ALGORITMO 3: GAUSS-SEIDEL
   x_i^(k+1) = ( b_i − Σ_{j<i} a_ij · x_j^(k+1) − Σ_{j>i} a_ij · x_j^(k) ) / a_ii
   Usa los valores más recientes dentro del mismo barrido
================================================================ */
function _solveGaussSeidel(A, b, n, tol, maxIter) {
  let x = Array(n).fill(0);
  const iters = [];

  for (let k = 0; k < maxIter; k++) {
    const xOld = [...x];
    for (let i = 0; i < n; i++) {
      x[i] = (b[i] - A[i].reduce((s, a, j) => j !== i ? s + a * x[j] : s, 0)) / A[i][i];
    }
    const err = _vnrm(_vsub(x, xOld)) / (_vnrm(x) + 1e-15);
    iters.push({ k: k + 1, x: [...x], error: err });
    if (err < tol) return { solution: x, iters, converged: true, iterCount: k + 1 };
  }
  return { solution: x, iters, converged: false, iterCount: maxIter };
}

/* ================================================================
   ALGORITMO 4: SOR — Sobre-Relajación Sucesiva
   x_i^(k+1) = (1−ω)·x_i^(k)  +  ω · x_i^GS
   ω ∈ (0,1): sub-relajación | ω ∈ (1,2): sobre-relajación
================================================================ */
function _solveSOR(A, b, n, tol, maxIter, omega) {
  let x = Array(n).fill(0);
  const iters = [];

  for (let k = 0; k < maxIter; k++) {
    const xOld = [...x];
    for (let i = 0; i < n; i++) {
      const xGS = (b[i] - A[i].reduce((s, a, j) => j !== i ? s + a * x[j] : s, 0)) / A[i][i];
      x[i] = (1 - omega) * x[i] + omega * xGS;
    }
    const err = _vnrm(_vsub(x, xOld)) / (_vnrm(x) + 1e-15);
    iters.push({ k: k + 1, x: [...x], error: err });
    if (err < tol) return { solution: x, iters, converged: true, iterCount: k + 1 };
  }
  return { solution: x, iters, converged: false, iterCount: maxIter };
}

/* ================================================================
   ALGORITMO 5: GRADIENTE CONJUGADO (método de Krylov)
   Requiere A simétrica definida positiva (SPD)
   Minimiza f(x) = ½xᵀAx − bᵀx en el subespacio de Krylov
================================================================ */
function _solveCG(A, b, n, tol, maxIter) {
  let x    = Array(n).fill(0);
  let r    = _vsub(b, _mv(A, x));   /* r₀ = b − Ax₀ */
  let p    = [...r];                 /* p₀ = r₀ */
  let rr   = _vdot(r, r);
  const iters = [];

  for (let k = 0; k < maxIter; k++) {
    const Ap  = _mv(A, p);
    const pAp = _vdot(p, Ap);
    if (Math.abs(pAp) < 1e-15) break; /* convergido o A singular */

    const alpha = rr / pAp;
    x = _vadd(x, _vscl(p, alpha));
    r = _vsub(r, _vscl(Ap, alpha));

    const rrNew   = _vdot(r, r);
    const residNm = Math.sqrt(rrNew);
    const beta    = rrNew / (rr + 1e-15);

    iters.push({ k: k + 1, x: [...x], error: residNm, alpha, beta });

    if (residNm < tol)
      return { solution: x, iters, converged: true, iterCount: k + 1 };

    p  = _vadd(r, _vscl(p, beta));
    rr = rrNew;
  }
  return { solution: x, iters, converged: false, iterCount: iters.length };
}

/* ================================================================
   PUNTO DE ENTRADA PRINCIPAL — llamado desde el botón HTML
================================================================ */
function runModule1() {
  /* 1 · Leer entradas */
  let inp;
  try { inp = getM1Inputs(); }
  catch (e) { _m1Error(e.message); return; }

  const { n, A, b, alg, tol, maxIter, omega } = inp;

  /* 2 · Validaciones previas */
  const warns = [];
  if (['jacobi','gauss-seidel','sor'].includes(alg) && !_isDiagDominant(A, n))
    warns.push('La matriz no es estrictamente diagonal dominante — convergencia no garantizada para este método.');
  if (alg === 'cg' && !_isSymmetric(A, n))
    warns.push('La matriz no parece simétrica. El Gradiente Conjugado requiere una matriz SPD para converger.');

  /* 3 · Ejecutar algoritmo */
  let result;
  try {
    if      (alg === 'lu')           result = _solveLU(A, b, n);
    else if (alg === 'jacobi')       result = _solveJacobi(A, b, n, tol, maxIter);
    else if (alg === 'gauss-seidel') result = _solveGaussSeidel(A, b, n, tol, maxIter);
    else if (alg === 'sor')          result = _solveSOR(A, b, n, tol, maxIter, omega);
    else if (alg === 'cg')           result = _solveCG(A, b, n, tol, maxIter);
  } catch (e) { _m1Error(e.message); return; }

  /* Calcular residual si no viene incluido */
  result.residual = result.residual ?? _vnrm(_vsub(_mv(A, result.solution), b));
  result.warnings = warns;

  /* 4 · Renderizar */
  _m1RenderTable(result, inp);
  _m1RenderChart(result, inp);
  _m1RenderInterp(result, inp);

  /* 5 · Activar pestaña de iteraciones */
  _m1ActivateTab('m1-tbl');
}

/* ================================================================
   RENDERIZADO: TABLA DE ITERACIONES / FACTORIZACIÓN
================================================================ */
function _m1RenderTable(result, { alg, n }) {
  const out = document.getElementById('m1-table-out');
  let html  = '';

  /* ── LU: mostrar L, U y sustitución ──────────────────── */
  if (alg === 'lu') {
    const { L, U, y, solution, steps } = result;

    /* Tabla de multiplicadores */
    html += `<p class="section-label">Paso 1 — Multiplicadores de eliminación (entradas de L)</p>
    <div class="table-responsive mb-3">
      <table class="table table-sm table-dark mb-0">
        <thead><tr><th>#</th><th>Fila obj.</th><th>Col. pivote</th><th>m<sub>ik</sub> = U[i][k] / U[k][k]</th></tr></thead>
        <tbody>
          ${steps.map(s => `<tr>
            <td>${s.paso}</td>
            <td>F${s.fila}</td>
            <td>C${s.pivote}</td>
            <td class="font-mono">${_fmt(s.m)}</td>
          </tr>`).join('')}
        </tbody>
      </table>
    </div>`;

    /* Matrices L y U lado a lado */
    const matHtml = (M, label) => `
      <div class="col-6">
        <p class="section-label">${label}</p>
        <table class="table table-sm table-dark mb-0">
          <tbody>
            ${M.map(row => `<tr>${row.map(v =>
              `<td class="font-mono text-center">${_fmt(v)}</td>`).join('')}</tr>`).join('')}
          </tbody>
        </table>
      </div>`;

    html += `<p class="section-label">Paso 2 — Descomposición A = L · U</p>
    <div class="row g-3 mb-3">
      ${matHtml(L, 'Matriz L (triangular inferior)')}
      ${matHtml(U, 'Matriz U (triangular superior)')}
    </div>`;

    /* Sustitución Ly = b y Ux = y */
    html += `<p class="section-label">Paso 3 — Sustitución (L·y = b → U·x = y)</p>
    <div class="table-responsive">
      <table class="table table-sm table-dark mb-0">
        <thead>
          <tr>
            <th>Var.</th>
            <th>y<sub>i</sub> (sust. adelante)</th>
            <th>x<sub>i</sub> (sust. atrás) — <span class="text-success">Solución</span></th>
          </tr>
        </thead>
        <tbody>
          ${Array.from({length: n}, (_, i) => `
            <tr class="${i === n-1 ? 'table-success' : ''}">
              <td><strong>x${_sub(i+1)}</strong></td>
              <td class="font-mono">${_fmt(y[i])}</td>
              <td class="font-mono fw-bold">${_fmt(solution[i])}</td>
            </tr>`).join('')}
        </tbody>
      </table>
    </div>`;

  /* ── Métodos iterativos ───────────────────────────────── */
  } else {
    const { iters } = result;
    const isCG = alg === 'cg';

    if (!iters || iters.length === 0) {
      out.innerHTML = `<div class="empty-state"><i class="bi bi-exclamation-circle"></i><p>Sin iteraciones generadas.</p></div>`;
      return;
    }

    /* Encabezados */
    const xCols = Array.from({length: n}, (_, i) => `x${_sub(i+1)}`);
    const heads  = isCG
      ? ['k', ...xCols, 'α', 'β', '‖r‖']
      : ['k', ...xCols, '‖e<sub>k</sub>‖'];

    /* Limitar filas visibles: primeras 25 + últimas 5 si hay más de 35 */
    let visible = iters;
    let trimmed = false;
    if (iters.length > 35) {
      visible = [...iters.slice(0, 25), null, ...iters.slice(-5)];
      trimmed = true;
    }

    const thHtml = `<thead><tr>${heads.map(h => `<th>${h}</th>`).join('')}</tr></thead>`;
    const tbHtml = visible.map((it, idx) => {
      const isLast = idx === visible.length - 1;
      if (it === null)
        return `<tr class="text-muted"><td colspan="${heads.length}" class="text-center py-1" style="font-size:.75rem">⋮ iteraciones intermedias ⋮</td></tr>`;

      const cells = [it.k, ...it.x.map(_fmt)];
      if (isCG) { cells.push(_fmtSci(it.alpha), _fmtSci(it.beta ?? 0), _fmtSci(it.error)); }
      else       { cells.push(_fmtSci(it.error)); }

      return `<tr class="${isLast ? 'table-success fw-semibold' : ''}">
        ${cells.map((c, ci) => `<td class="font-mono">${c}</td>`).join('')}
      </tr>`;
    }).join('');

    html = `<div class="table-responsive">
      <table class="table table-sm table-hover table-dark mb-0">
        ${thHtml}<tbody>${tbHtml}</tbody>
      </table>
    </div>`;

    if (trimmed) {
      html += `<p class="text-muted mt-1" style="font-size:.7rem">
        Mostrando 25 primeras y 5 últimas de <strong>${iters.length}</strong> iteraciones totales.
      </p>`;
    }
  }

  out.innerHTML = html;
}

/* ================================================================
   RENDERIZADO: GRÁFICO Chart.js
================================================================ */
function _m1RenderChart(result, { alg, n, A, b }) {
  const ctx = document.getElementById('m1-chart').getContext('2d');
  if (_m1Chart) { _m1Chart.destroy(); _m1Chart = null; }

  const sol    = result.solution;
  const labels = Array.from({length: n}, (_, i) => `Ruta ${i+1}`);

  /* ── LU: comparar Ax vs b (verificación) ─────────────── */
  if (alg === 'lu') {
    const Ax = _mv(A, sol);
    _m1Chart = new Chart(ctx, {
      type: 'bar',
      data: {
        labels,
        datasets: [
          {
            label: 'Ax — Flujo calculado (L/día)',
            data:  Ax.map(v => +v.toFixed(4)),
            backgroundColor: 'rgba(59,130,246,.75)',
            borderColor: '#3b82f6',
            borderWidth: 2, borderRadius: 5
          },
          {
            label: 'b — Demanda objetivo (L/día)',
            data:  b.map(v => +v.toFixed(4)),
            backgroundColor: 'rgba(16,185,129,.55)',
            borderColor: '#10b981',
            borderWidth: 2, borderRadius: 5
          }
        ]
      },
      options: _m1Opts(
        'Verificación Ax ≈ b — Distribución de Combustible (LU)',
        'Ruta de transporte',
        'Litros / día'
      )
    });

  /* ── Iterativos: convergencia del error ───────────────── */
  } else {
    const { iters } = result;
    const clrMap = { jacobi: '#3b82f6', 'gauss-seidel': '#10b981', sor: '#8b5cf6', cg: '#f59e0b' };
    const clr    = clrMap[alg] ?? '#3b82f6';
    const kVals  = iters.map(it => it.k);
    const logErr = iters.map(it => it.error > 1e-16 ? +Math.log10(it.error).toFixed(4) : -16);

    /* Dataset 2: solución en barras en segundo eje */
    _m1Chart = new Chart(ctx, {
      type: 'line',
      data: {
        labels: kVals,
        datasets: [
          {
            label: `log₁₀(‖e‖) — ${_algLabel(alg)}`,
            data:  logErr,
            borderColor: clr,
            backgroundColor: clr + '18',
            borderWidth: 2.5,
            pointRadius: iters.length > 50 ? 0 : 3,
            pointHoverRadius: 5,
            fill: true,
            tension: .35,
            yAxisID: 'y'
          }
        ]
      },
      options: _m1Opts(
        `Convergencia del Residuo — ${_algLabel(alg)}`,
        'Iteración k',
        'log₁₀(‖eₖ‖)'
      )
    });
  }
}

/* ================================================================
   RENDERIZADO: INTERPRETACIÓN AUTOMÁTICA
================================================================ */
function _m1RenderInterp(result, { alg, n, A, b, tol, omega }) {
  const out   = document.getElementById('m1-interp-out');
  const sol   = result.solution;
  const res   = result.residual;
  const conv  = result.converged;
  const iCnt  = result.iterCount ?? n;

  const maxV  = Math.max(...sol);
  const maxI  = sol.indexOf(maxV) + 1;
  const minV  = Math.min(...sol);
  const minI  = sol.indexOf(minV) + 1;

  /* ── Calidad del residuo ─────────────────────────────── */
  const resQual = res < 1e-10 ? '✓ precisión de máquina'
                : res < 1e-6  ? '✓ excelente'
                : res < 1e-3  ? '✓ aceptable'
                :               '⚠ revisar condicionamiento';

  /* ── Métricas ────────────────────────────────────────── */
  const metrics = [
    { label: 'Algoritmo',              value: _algLabel(alg) },
    { label: '‖Ax − b‖ (residuo)',     value: `${_fmtSci(res)} — ${resQual}` },
    { label: 'Ruta de mayor flujo',    value: `Ruta ${maxI}: ${_fmt(maxV)} L/día` },
    { label: 'Ruta de menor flujo',    value: `Ruta ${minI}: ${_fmt(minV)} L/día` },
  ];

  if (alg !== 'lu') {
    const maxIt = document.getElementById('m1-maxiter').value;
    metrics.push({ label: 'Iteraciones usadas', value: `${iCnt} / ${maxIt}` });
    metrics.push({ label: 'Estado',             value: conv ? '✓ Convergió' : '✗ No convergió (máx. alcanzado)' });
  }
  if (alg === 'sor')
    metrics.push({ label: 'Factor ω', value: `${omega} — ${omega > 1 ? 'sobre-relajación' : 'sub-relajación'}` });

  /* ── Texto narrativo contextualizado ─────────────────── */
  let narr = '';
  if (alg === 'lu') {
    narr = `La <strong>Factorización LU</strong> resuelve el sistema <em>en un solo paso</em>
      descomponiendo A en L·U. El residuo <strong>${_fmtSci(res)}</strong> confirma que
      la distribución de combustible fue calculada con precisión numérica.`;
  } else if (alg === 'jacobi') {
    narr = `<strong>Jacobi</strong> actualiza todas las rutas simultáneamente en cada barrido usando
      únicamente valores de la iteración anterior. Esto lo hace más conservador pero más fácil
      de paralelizar que Gauss-Seidel. ${conv ? `Convergió en <strong>${iCnt} iteraciones</strong>.` : 'No convergió — verifique dominancia diagonal.'}`;
  } else if (alg === 'gauss-seidel') {
    narr = `<strong>Gauss-Seidel</strong> usa los valores más recientes dentro del mismo barrido,
      acelerando la convergencia respecto a Jacobi con la misma estructura de costo.
      ${conv ? `Alcanzó tolerancia <strong>${tol}</strong> en <strong>${iCnt} iteraciones</strong>.` : 'No convergió — verifique dominancia diagonal.'}`;
  } else if (alg === 'sor') {
    narr = `<strong>SOR</strong> combina Gauss-Seidel con el factor ω=${omega} para
      ${omega > 1 ? 'acelerar la convergencia (sobre-relajación)' : 'estabilizar sistemas difíciles (sub-relajación)'}.
      ${conv ? `Convergió en <strong>${iCnt} iteraciones</strong>` : 'No convergió'} — compare con Gauss-Seidel para evaluar la elección de ω.`;
  } else if (alg === 'cg') {
    narr = `El <strong>Gradiente Conjugado</strong> minimiza la función cuadrática f(x) = ½xᵀAx − bᵀx
      en el subespacio de Krylov generado por los residuos. Para matrices SPD de tamaño n,
      converge en exactamente n iteraciones en aritmética exacta.
      ${conv ? `Convergió en <strong>${iCnt}</strong> iteraciones.` : 'No convergió — verifique que A sea SPD.'}`;
  }

  /* ── Advertencias ────────────────────────────────────── */
  const warns = (result.warnings || []).map(w =>
    `<div class="i-warning mt-2"><i class="bi bi-exclamation-triangle-fill me-2"></i>${w}</div>`
  ).join('');
  const noConvWarn = !conv && alg !== 'lu'
    ? `<div class="i-warning mt-2"><i class="bi bi-exclamation-triangle-fill me-2"></i>
         El método no alcanzó la tolerancia ${_fmtSci(tol)}. Aumente el máximo de iteraciones
         o considere un método directo (LU).</div>`
    : '';

  /* ── Solución formateada ──────────────────────────────── */
  const solLine = sol.map((v, i) =>
    `<span class="font-mono">x${_sub(i+1)} = <strong>${_fmt(v)}</strong></span>`
  ).join(' &nbsp;·&nbsp; ');

  /* ── HTML final ──────────────────────────────────────── */
  out.innerHTML = `
    <div class="i-result">
      <span class="i-big">Solución <small>vector x (L/día por ruta)</small></span>
      <span>${solLine}</span>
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
      En el contexto de la crisis de abastecimiento boliviana, la
      <strong>Ruta ${maxI}</strong> transporta el mayor volumen
      (<strong>${_fmt(maxV)} L/día</strong>), siendo el tramo crítico de la red de distribución.
      La Ruta ${minI} opera con el flujo mínimo de <strong>${_fmt(minV)} L/día</strong>.
    </p>

    ${warns}${noConvWarn}`;
}

/* ================================================================
   HELPERS INTERNOS
================================================================ */
function _m1Error(msg) {
  document.getElementById('m1-table-out').innerHTML =
    `<div class="i-warning">
       <i class="bi bi-exclamation-triangle-fill me-2"></i>
       <strong>Error:</strong> ${msg}
     </div>`;
}

function _m1ActivateTab(paneId) {
  /* Desactivar todas las pestañas del módulo 1 */
  document.querySelectorAll('#m1-tabs-nav button').forEach(btn => {
    btn.classList.toggle('active', btn.dataset.bsTarget === `#${paneId}`);
  });
  document.querySelectorAll('#m1-tbl, #m1-cht, #m1-int').forEach(pane => {
    const active = pane.id === paneId;
    pane.classList.toggle('show', active);
    pane.classList.toggle('active', active);
  });
}

/* Formateo numérico: cifras significativas adaptativas */
function _fmt(v) {
  if (!isFinite(v) || isNaN(v)) return '—';
  if (v === 0) return '0';
  const a = Math.abs(v);
  if (a >= 1e4 || (a < 1e-3 && a > 0)) return v.toExponential(4);
  return parseFloat(v.toFixed(6)).toString();
}

/* Notación científica compacta */
function _fmtSci(v) {
  if (!isFinite(v) || isNaN(v)) return '—';
  if (v === 0) return '0';
  return v.toExponential(3);
}

/* Subíndices unicode */
function _sub(n) {
  return String(n).replace(/\d/g, d => '₀₁₂₃₄₅₆₇₈₉'[d]);
}

/* Nombres legibles de algoritmos */
function _algLabel(alg) {
  return {
    lu: 'Factorización LU',
    jacobi: 'Jacobi',
    'gauss-seidel': 'Gauss-Seidel',
    sor: 'SOR',
    cg: 'Gradiente Conjugado'
  }[alg] ?? alg;
}

/* Opciones globales de Chart.js con tema oscuro */
function _m1Opts(title, xLabel, yLabel) {
  return {
    responsive: true,
    maintainAspectRatio: false,
    animation: { duration: 400 },
    plugins: {
      legend: {
        labels: { color: '#94a3b8', font: { size: 11 }, padding: 14, boxWidth: 14 }
      },
      title: {
        display: true, text: title,
        color: '#e2e8f0',
        font: { size: 12, weight: '600' },
        padding: { top: 4, bottom: 14 }
      },
      tooltip: {
        backgroundColor: '#1e293b',
        borderColor: '#334155', borderWidth: 1,
        titleColor: '#f1f5f9', bodyColor: '#94a3b8',
        titleFont: { size: 11 }, bodyFont: { size: 11 },
        padding: 10
      }
    },
    scales: {
      x: {
        ticks: { color: '#64748b', font: { size: 10 }, maxRotation: 0 },
        grid:  { color: 'rgba(255,255,255,0.04)' },
        title: { display: true, text: xLabel, color: '#64748b', font: { size: 10 } }
      },
      y: {
        ticks: { color: '#64748b', font: { size: 10 } },
        grid:  { color: 'rgba(255,255,255,0.05)' },
        title: { display: true, text: yLabel, color: '#64748b', font: { size: 10 } }
      }
    }
  };
}

/* ================================================================
   INICIALIZACIÓN: redimensionar chart cuando se muestra la pestaña
================================================================ */
document.addEventListener('DOMContentLoaded', () => {
  document.querySelectorAll('#m1-tabs-nav [data-bs-toggle="tab"]').forEach(btn => {
    btn.addEventListener('shown.bs.tab', () => {
      if (_m1Chart) _m1Chart.resize();
    });
  });
});
