/* modelo.js · Datos y cálculos de la página de resultados. Sin DOM: se prueba con node.
 *
 * Lee dos tipos de CSV:
 *  - tiempos (contrato común): version,equipo,N,p,theta,paso,fase,segundos
 *  - equipos (opcional, solo para la página): equipo,nucleos,hilos,descripcion
 *
 * El contrato no trae ni el lenguaje de "secuencial" ni la distribución, así que
 * los dos salen del NOMBRE DEL ARCHIVO: base_c_… o base_python_…, y uno de
 * uniforme, cumulos o concentrado (p. ej. openmp_pc1-karen_cumulos_50000_p4.csv).
 */
(function (raiz) {
  'use strict';

  /* ref: contra qué base secuencial se compara la versión (null = es una base). */
  const VERSIONES = [
    { k: 'base_py', n: 'Base Python', lg: 'Python · secuencial', ref: null },
    { k: 'mp', n: 'Multiprocessing', lg: 'Python · procesos', ref: 'base_py' },
    { k: 'mpi', n: 'MPI', lg: 'Python · mpi4py', ref: 'base_py' },
    { k: 'base_c', n: 'Base C', lg: 'C · secuencial', ref: null },
    { k: 'omp', n: 'OpenMP', lg: 'C · directivas', ref: 'base_c' },
    { k: 'pth', n: 'pthreads', lg: 'C · hilos explícitos', ref: 'base_c' },
    { k: 'cuda', n: 'CUDA', lg: 'C · GPU', ref: 'base_c' },
  ];
  const POR_CLAVE = new Map(VERSIONES.map(v => [v.k, v]));
  /* Las que se miden con varios p y van en la gráfica de escalado. */
  const PARALELAS = ['mp', 'mpi', 'omp', 'pth'];

  const FASES = ['orden', 'construccion', 'recorrido', 'integracion', 'comunicacion'];
  /* Las que toda versión completa mide (comunicacion solo aplica a MPI). */
  const FASES_CALCULO = FASES.slice(0, 4);
  const DISTRIBUCIONES = ['uniforme', 'cumulos', 'concentrado'];
  const SIN_DIST = 'sin indicar';
  const SIN_EQUIPO = 'sin equipo';

  const NOMBRES = new Map([
    ['multiprocessing', 'mp'],
    ['mpi', 'mpi'],
    ['openmp', 'omp'],
    ['pthreads', 'pth'],
    ['cuda', 'cuda'],
    ['base_c', 'base_c'],
    ['base_python', 'base_py'],
  ]);

  /* ---------- nombre del archivo ---------- */

  function palabras(archivo) {
    return String(archivo || '')
      .toLowerCase()
      .replace(/\.csv$/, '')
      .split(/[^a-z0-9]+/)
      .filter(Boolean);
  }

  function distribucionDe(archivo) {
    return palabras(archivo).find(t => DISTRIBUCIONES.includes(t)) || SIN_DIST;
  }

  /* Clave interna de la versión; null si no se reconoce o si "secuencial" es ambiguo. */
  function claveVersion(version, archivo) {
    const v = String(version).trim().toLowerCase().replace(/^v\d_/, '');
    if (NOMBRES.has(v)) return NOMBRES.get(v);
    if (v !== 'secuencial') return null;
    const t = palabras(archivo);
    const py = t.includes('python') || t.includes('py');
    const c = t.includes('c');
    if (py === c) return null;
    return py ? 'base_py' : 'base_c';
  }

  /* ---------- lectura ---------- */

  function parsearCsv(texto, archivo) {
    const lineas = String(texto)
      .split(/\r?\n/)
      .map(l => l.trim())
      .filter(l => l && !l.startsWith('#'));
    if (!lineas.length) return { tipo: 'vacio', filas: [], avisos: [`${archivo}: está vacío.`] };
    const cab = lineas[0].split(',').map(s => s.trim().toLowerCase());
    const col = nombre => cab.indexOf(nombre);
    return col('nucleos') >= 0
      ? parsearEquipos(lineas, col, archivo)
      : parsearTiempos(lineas, col, archivo);
  }

  function parsearTiempos(lineas, col, archivo) {
    const faltan = ['version', 'equipo', 'n', 'p', 'paso', 'fase', 'segundos'].filter(c => col(c) < 0);
    if (faltan.length) {
      return { tipo: 'tiempos', filas: [], avisos: [`${archivo}: faltan las columnas ${faltan.join(', ')}.`] };
    }
    const dist = distribucionDe(archivo);
    const filas = [];
    const desconocidas = new Set();
    let malas = 0;
    for (const linea of lineas.slice(1)) {
      const c = linea.split(',').map(s => s.trim());
      const v = claveVersion(c[col('version')], archivo);
      if (!v) {
        desconocidas.add(c[col('version')]);
        continue;
      }
      const theta = col('theta') >= 0 && c[col('theta')] !== '' ? Number(c[col('theta')]) : null;
      const fila = {
        v,
        e: c[col('equipo')] || SIN_EQUIPO,
        dist,
        N: Number(c[col('n')]),
        p: Number(c[col('p')]),
        theta: Number.isFinite(theta) ? theta : null,
        paso: Number(c[col('paso')]),
        f: c[col('fase')],
        s: Number(c[col('segundos')]),
      };
      const numeros = [fila.N, fila.p, fila.paso, fila.s].every(Number.isFinite);
      if (!numeros || fila.p < 1 || !FASES.includes(fila.f)) {
        malas++;
        continue;
      }
      filas.push(fila);
    }
    return { tipo: 'tiempos', filas, avisos: avisosTiempos(archivo, filas, desconocidas, malas, dist) };
  }

  function avisosTiempos(archivo, filas, desconocidas, malas, dist) {
    const avisos = [];
    for (const v of desconocidas) {
      avisos.push(
        v === 'secuencial'
          ? `${archivo}: no se sabe si "secuencial" es C o Python; nombren el archivo base_c_… o base_python_….`
          : `${archivo}: versión desconocida "${v}"; sus filas se ignoraron.`
      );
    }
    if (malas) avisos.push(`${archivo}: ${malas} fila${malas > 1 ? 's' : ''} con números o fases inválidos se ignoraron.`);
    if (filas.length && dist === SIN_DIST) {
      avisos.push(`${archivo}: el nombre no dice la distribución (uniforme, cumulos o concentrado).`);
    }
    return avisos;
  }

  function parsearEquipos(lineas, col, archivo) {
    if (col('equipo') < 0) return { tipo: 'equipos', filas: [], avisos: [`${archivo}: falta la columna equipo.`] };
    const entero = x => (/^\d+$/.test(x || '') && Number(x) > 0 ? Number(x) : null);
    const filas = lineas.slice(1).map(linea => {
      const c = linea.split(',').map(s => s.trim());
      return {
        e: c[col('equipo')],
        nucleos: entero(c[col('nucleos')]),
        hilos: col('hilos') >= 0 ? entero(c[col('hilos')]) : null,
        desc: col('descripcion') >= 0 ? c[col('descripcion')] || '' : '',
      };
    });
    return { tipo: 'equipos', filas: filas.filter(f => f.e), avisos: [] };
  }

  /* ---------- agregación: una medida por (versión, equipo, distribución, N, p, θ) ---------- */

  const claveGrupo = r => [r.v, r.e, r.dist, r.N, r.p, r.theta].join('|');

  /* Tiempo por paso de cada fase = promedio de sus filas. Si hay pasos >= 1 se usan
   * solo esos: el paso 0 es el cálculo inicial de fuerzas, sin integración. */
  function agregar(filas) {
    const grupos = new Map();
    for (const r of filas) {
      const k = claveGrupo(r);
      if (!grupos.has(k)) grupos.set(k, []);
      grupos.get(k).push(r);
    }
    return [...grupos.values()].map(medida);
  }

  function medida(rs) {
    const usadas = rs.some(r => r.paso >= 1) ? rs.filter(r => r.paso >= 1) : rs;
    const suma = {};
    const cuenta = {};
    for (const r of usadas) {
      suma[r.f] = (suma[r.f] || 0) + r.s;
      cuenta[r.f] = (cuenta[r.f] || 0) + 1;
    }
    const fases = Object.fromEntries(Object.keys(suma).map(f => [f, suma[f] / cuenta[f]]));
    const { v, e, dist, N, p, theta } = rs[0];
    return {
      v, e, dist, N, p, theta, fases,
      total: Object.values(fases).reduce((a, b) => a + b, 0),
      pasos: new Set(usadas.map(r => r.paso)).size,
      faltan: FASES_CALCULO.filter(f => !(f in fases)),
    };
  }

  /* ---------- consultas ---------- */

  /* sel = { e, dist, N, theta }: lo que la persona eligió en la página. */
  const coincide = (m, sel) => m.e === sel.e && m.dist === sel.dist && m.N === sel.N && m.theta === sel.theta;

  function buscar(medidas, sel, v, p) {
    return medidas.find(m => m.v === v && m.p === p && coincide(m, sel)) || null;
  }

  function valoresP(medidas, sel, v) {
    return unicos(medidas.filter(m => m.v === v && coincide(m, sel)).map(m => m.p)).sort((a, b) => a - b);
  }

  /* modo 'propia': T(p=1) de la misma versión; 'base': T de su base secuencial. */
  function tiempoReferencia(medidas, sel, v, modo) {
    const k = modo === 'base' ? POR_CLAVE.get(v).ref : v;
    const m = k ? buscar(medidas, sel, k, 1) : null;
    return m ? m.total : null;
  }

  function serie(medidas, sel, v, modo) {
    const t1 = tiempoReferencia(medidas, sel, v, modo);
    return valoresP(medidas, sel, v).map(p => {
      const m = buscar(medidas, sel, v, p);
      const s = t1 && m.total ? t1 / m.total : null;
      return { p, t: m.total, s, ef: s == null ? null : s / p, m };
    });
  }

  /* CUDA se mide en otro equipo (Colab): misma distribución y N, de preferencia el
   * mismo θ; el speedup es contra base C del equipo elegido. */
  function medidaCuda(medidas, sel) {
    const cands = medidas
      .filter(m => m.v === 'cuda' && m.dist === sel.dist && m.N === sel.N)
      .sort((a, b) => (a.theta === sel.theta ? 0 : 1) - (b.theta === sel.theta ? 0 : 1) || a.e.localeCompare(b.e));
    if (!cands.length) return null;
    const m = cands[0];
    const base = buscar(medidas, sel, 'base_c', 1);
    return {
      m,
      mismoTheta: m.theta === sel.theta,
      speedup: base && m.total ? base.total / m.total : null,
    };
  }

  /* Opciones de los selectores en cascada: equipo → distribución → N → θ. */
  function opciones(medidas, sel) {
    const cpu = medidas.filter(m => m.v !== 'cuda');
    const equipos = unicos(cpu.map(m => m.e)).sort();
    const delEquipo = cpu.filter(m => m.e === sel.e);
    const dists = ordenarDists(unicos(delEquipo.map(m => m.dist)));
    const deDist = delEquipo.filter(m => m.dist === sel.dist);
    const Ns = unicos(deDist.map(m => m.N)).sort((a, b) => a - b);
    const thetas = unicos(deDist.filter(m => m.N === sel.N).map(m => m.theta)).sort((a, b) => (a ?? -1) - (b ?? -1));
    return { equipos, dists, Ns, thetas };
  }

  function ordenarDists(ds) {
    const orden = [...DISTRIBUCIONES, SIN_DIST];
    return ds.sort((a, b) => orden.indexOf(a) - orden.indexOf(b));
  }

  /* p con el que se reporta la eficiencia: los núcleos físicos si se midieron,
   * si no el mayor p medido que no los pase, y sin núcleos conocidos, el mayor p. */
  function pDeReferencia(ps, nucleos) {
    if (!ps.length) return null;
    if (!nucleos) return ps[ps.length - 1];
    const bajo = ps.filter(p => p <= nucleos);
    return bajo.length ? bajo[bajo.length - 1] : ps[0];
  }

  function unicos(xs) {
    return [...new Set(xs)];
  }

  const api = {
    VERSIONES, POR_CLAVE, PARALELAS, FASES, FASES_CALCULO, DISTRIBUCIONES, SIN_DIST, SIN_EQUIPO,
    distribucionDe, claveVersion, parsearCsv, agregar,
    buscar, valoresP, serie, medidaCuda, opciones, pDeReferencia,
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else raiz.GraviTree = Object.assign(raiz.GraviTree || {}, { modelo: api });
})(this);
