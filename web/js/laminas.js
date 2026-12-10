/* laminas.js · Gráficas de las láminas de resultados de web/index.html (13 a 15).
 *
 * Lee los mismos CSV que resultados.html (web/resultados/datos.js, que escribe `make web`),
 * los agrega con modelo.js y los dibuja con graficas.js: aquí no se escribe ninguna cifra
 * a mano. Sin datos.js, cada gráfica dice que falta `make web`. Las cifras de v5 que no
 * están en esos CSV (precisión y warps, de resultados/medicion_v5/) van en index.html.
 *
 * Todas las láminas muestran el mismo equipo y la misma distribución, con N = 200 000 y
 * θ = 0,5 (el protocolo de la fase 6). Los botones de cualquier .selector los cambian.
 * Script clásico (no módulo) para que funcione abierto con file://.
 */
(function () {
  'use strict';
  const { modelo: M, graficas: G } = window.GraviTree;
  const $ = s => document.querySelector(s);
  const DIST = { uniforme: 'uniforme', cumulos: 'cúmulos' };
  const ANCHO = 640; // ancho del viewBox de cada gráfica; el CSS la escala

  /* ---------- datos: igual que vista.js ---------- */

  const filas = [];
  const equipos = new Map(); // equipo → { nucleos, hilos }
  for (const { archivo, texto } of window.GRAVITREE_DATOS || []) {
    const r = M.parsearCsv(texto, archivo);
    if (r.tipo === 'equipos') r.filas.forEach(f => equipos.set(f.e, f));
    else filas.push(...r.filas);
  }
  const medidas = M.agregar(filas);
  const sel = { e: 'pc1-karen', dist: 'cumulos', N: 200000, theta: 0.5 };

  if (!medidas.length) {
    document.querySelectorAll('.grafica, .selector').forEach(el => {
      el.innerHTML = '<p class="sin-datos">Faltan los datos: corran <code>make web</code> y vuelvan a abrir la página.</p>';
    });
    return;
  }
  const listaEquipos = M.opciones(medidas, sel).equipos; // los de CPU, en orden alfabético
  if (!listaEquipos.includes(sel.e)) sel.e = listaEquipos[0];

  const coma = (x, d = 2) => x.toFixed(d).replace('.', ',');
  const nucleos = () => equipos.get(sel.e) || {};
  /* Speedup de la versión k con p, contra su propia p = 1 (null si no se midió). */
  const speedup = (k, p) => {
    const x = M.serie(medidas, sel, k, 'propia').find(q => q.p === p);
    return x && x.s != null ? x.s : null;
  };
  /* Una fila de barrasFases a partir de una medida de modelo.agregar. */
  const fila = (etiqueta, m) => ({ etiqueta, fases: m.fases, total: m.total });

  /* ---------- lámina 13: speedup frente a p ---------- */

  function dibujarEscalado() {
    const { nucleos: nuc, hilos } = nucleos();
    const series = M.PARALELAS.map(k => ({
      k,
      nombre: M.POR_CLAVE.get(k).n,
      puntos: M.serie(medidas, sel, k, 'propia').filter(x => x.s != null).map(x => ({ p: x.p, y: x.s })),
    })).filter(s => s.puntos.length);
    const svg = $('#g-escalado');
    svg.setAttribute('viewBox', `0 0 ${ANCHO} 360`);
    svg.innerHTML = G.escalado({
      ancho: ANCHO, alto: 360, metrica: 'speedup', referencia: 'propia',
      series, horizontales: [], nucleos: nuc, hilos, resaltada: null,
    });

    /* Tabla: speedup con p = núcleos, p = hilos (si son distintos) y p = 16. */
    const ps = [...new Set([nuc, hilos, 16].filter(Boolean))];
    const nombreP = p => (p === nuc ? `p = ${p}<br><small>núcleos</small>` : p === hilos ? `p = ${p}<br><small>hilos</small>` : `p = ${p}`);
    const celdas = k => ps.map(p => {
      const s = speedup(k, p);
      return `<td class="n">${s == null ? '—' : coma(s) + '×'}</td>`;
    }).join('');
    $('#t-escalado').innerHTML =
      `<thead><tr><th>Speedup</th>${ps.map(p => `<th>${nombreP(p)}</th>`).join('')}</tr></thead><tbody>` +
      M.PARALELAS.map(k => `<tr><td>${M.POR_CLAVE.get(k).n}</td>${celdas(k)}</tr>`).join('') + '</tbody>';
  }

  /* ---------- lámina 14: fases de OpenMP y MPI ---------- */

  function dibujarFases() {
    const { nucleos: nuc, hilos } = nucleos();
    const filasFases = [];
    /* OpenMP: p = 1, núcleos e hilos. MPI, además, p = 4 y 6, donde salta la comunicación. */
    for (const [k, ps] of [['omp', [1, nuc, hilos]], ['mpi', [1, 4, 6, nuc, hilos]]]) {
      for (const p of [...new Set(ps.filter(Boolean))].sort((a, b) => a - b)) {
        const m = M.buscar(medidas, sel, k, p);
        if (m) filasFases.push(fila(`${M.POR_CLAVE.get(k).n} · p = ${p}`, m));
      }
    }
    $('#g-fases').innerHTML = G.barrasFases({ ancho: ANCHO, filas: filasFases, normalizar: true });
  }

  /* ---------- lámina 15: la GPU frente a la CPU, y sus fases ---------- */

  function dibujarGpu() {
    const base = M.buscar(medidas, sel, 'base_c', 1);
    const omp = M.serie(medidas, sel, 'omp', 'propia');
    const mejor = omp.length ? omp.reduce((a, b) => (b.t < a.t ? b : a)) : null;
    const cuda = M.medidaCuda(medidas, sel);
    const comparar = [];
    if (base) comparar.push(fila(`Base C · ${sel.e}`, base));
    if (mejor) comparar.push(fila(`OpenMP p = ${mejor.p}`, mejor.m));
    if (cuda) comparar.push(fila(`CUDA · ${cuda.m.e}`, cuda.m));
    $('#g-gpu').innerHTML = G.barrasFases({ ancho: ANCHO, filas: comparar });
    $('#x-gpu').textContent = cuda && base && mejor
      ? `Un paso en la T4 es ${coma(base.total / cuda.m.total, 1)} veces más rápido que Base C y ` +
        `${coma(mejor.t / cuda.m.total, 1)} veces más rápido que OpenMP con p = ${mejor.p} en ${sel.e}.`
      : 'Faltan mediciones para comparar con este equipo.';

    /* Fracción de cada fase en la GPU: N = 20 000 frente a 200 000, las tres distribuciones. */
    const enGpu = [];
    for (const N of [20000, 200000]) {
      for (const dist of ['uniforme', 'cumulos', 'concentrado']) {
        const m = medidas.find(x => x.v === 'cuda' && x.N === N && x.dist === dist && x.theta === sel.theta);
        if (m) enGpu.push(fila(`${dist === 'cumulos' ? 'cúmulos' : dist} · N = ${N === 20000 ? '20 000' : '200 000'}`, m));
      }
    }
    $('#g-cuda').innerHTML = G.barrasFases({ ancho: ANCHO, filas: enGpu, normalizar: true });
  }

  /* ---------- selectores, leyendas y arranque ---------- */

  function pintarSelectores() {
    const boton = (campo, valor, texto) =>
      `<button type="button" data-campo="${campo}" data-valor="${valor}" aria-pressed="${sel[campo] === valor}">${G.esc(texto)}</button>`;
    const html =
      `<span>Equipo</span>${listaEquipos.map(e => {
        const q = equipos.get(e);
        return boton('e', e, q ? `${e} · ${q.nucleos}/${q.hilos}` : e);
      }).join('')}` +
      `<span>Distribución</span>${Object.keys(DIST).map(d => boton('dist', d, DIST[d])).join('')}`;
    document.querySelectorAll('.selector').forEach(el => (el.innerHTML = html));
  }

  function dibujarTodo() {
    pintarSelectores();
    dibujarEscalado();
    dibujarFases();
    dibujarGpu();
    document.querySelectorAll('.texto-seleccion').forEach(el => {
      const q = nucleos();
      el.textContent = `${sel.e} (${q.nucleos ?? '?'} núcleos, ${q.hilos ?? '?'} hilos) · ${DIST[sel.dist]} · N = 200 000 · θ = 0,5`;
    });
    dispatchEvent(new Event('resize')); // en modo presentación, presentacion.js reajusta la escala
  }

  document.addEventListener('click', ev => {
    const b = ev.target.closest('.selector button');
    if (!b) return;
    sel[b.dataset.campo] = b.dataset.valor;
    b.blur(); // así espacio y Enter vuelven a pasar de lámina
    dibujarTodo();
  });

  const nombres = { orden: 'Morton y orden', construccion: 'Construcción', recorrido: 'Recorrido (fuerzas)', integracion: 'Integración', comunicacion: 'Comunicación' };
  document.querySelectorAll('.leyenda').forEach(el => {
    el.innerHTML = M.FASES.map(f => `<span><i style="background:${G.COLOR_FASE[f]}"></i>${nombres[f]}</span>`).join('');
  });
  dibujarTodo();
})();
