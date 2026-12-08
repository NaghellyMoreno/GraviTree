/* muestra.js · Datos de EJEMPLO (modelo de Amdahl), solo para ver la página sin mediciones.
 * La página lo dice en pantalla mientras se usan. Devuelve filas como las de
 * modelo.parsearCsv, así pasan por el mismo modelo.agregar que los datos reales. */
(function (raiz) {
  'use strict';

  const EQUIPOS = [
    { e: 'pc1-karen', nucleos: 6, hilos: 12, desc: 'ejemplo', rapidez: 1 },
    { e: 'pc2-camila', nucleos: 6, hilos: 12, desc: 'ejemplo', rapidez: 0.8 },
  ];
  const NS = [20000, 50000, 100000, 200000];
  const PS = [1, 2, 4, 6, 8, 12, 16];
  /* Costo relativo y desbalance de cada distribución. */
  const DISTS = { uniforme: [1, 0], cumulos: [1.25, 0.04], concentrado: [1.6, 0.08] };
  /* Segundos por paso con N = 200 000, fracción serial y costo de comunicación por proceso. */
  const VERS = {
    multiprocessing: { t: 3.1, serial: 0.11, com: 0.012 },
    mpi: { t: 3.0, serial: 0.05, com: 0.02 },
    openmp: { t: 0.92, serial: 0.035, com: 0 },
    pthreads: { t: 0.9, serial: 0.045, com: 0 },
  };
  const REPARTO = { orden: 0.08, construccion: 0.14, recorrido: 0.74, integracion: 0.04 };

  /* Unidades de cálculo efectivas: lineal hasta los núcleos, poco más con los hilos
   * virtuales y algo de pérdida al pasarse de los hilos. */
  function efectivos(p, eq) {
    if (p <= eq.nucleos) return p;
    if (p <= eq.hilos) return eq.nucleos + 0.22 * (p - eq.nucleos);
    const tope = eq.nucleos + 0.22 * (eq.hilos - eq.nucleos);
    return tope * (1 - 0.04 * (p - eq.hilos));
  }

  function filas() {
    const out = [];
    const fila = (version, e, dist, N, p, theta, f, s) =>
      out.push({ v: version, e, dist, N, p, theta, paso: 1, f, s });
    for (const [dist, [costo, desbalance]] of Object.entries(DISTS)) {
      for (const N of NS) {
        const escala = (costo * N * Math.log2(N)) / (200000 * Math.log2(200000));
        for (const eq of EQUIPOS) {
          const k = escala / eq.rapidez;
          for (const [f, w] of Object.entries(REPARTO)) {
            fila('base_c', eq.e, dist, N, 1, 0.5, f, 0.88 * k * w);
            fila('base_py', eq.e, dist, N, 1, 0.5, f, 3.0 * k * w);
          }
          for (const [nombre, c] of Object.entries(VERS)) {
            const v = { multiprocessing: 'mp', mpi: 'mpi', openmp: 'omp', pthreads: 'pth' }[nombre];
            for (const p of PS) {
              const base = c.t * k;
              const paralelo = (base * (1 - c.serial)) / efectivos(p, eq) * (1 + desbalance * Math.log2(p));
              fila(v, eq.e, dist, N, p, 0.5, 'orden', 0.08 * paralelo);
              fila(v, eq.e, dist, N, p, 0.5, 'construccion', base * c.serial + 0.1 * paralelo);
              fila(v, eq.e, dist, N, p, 0.5, 'recorrido', 0.78 * paralelo);
              fila(v, eq.e, dist, N, p, 0.5, 'integracion', 0.04 * paralelo);
              fila(v, eq.e, dist, N, p, 0.5, 'comunicacion', p > 1 ? c.com * p * escala : 0);
            }
          }
        }
        const gpu = 0.034 * escala;
        for (const [f, w] of [['orden', 0.18], ['construccion', 0.22], ['recorrido', 0.55], ['integracion', 0.05]]) {
          fila('cuda', 'colab-t4', dist, N, 1, 0.5, f, gpu * w);
        }
      }
    }
    return out;
  }

  const api = { filas, equipos: () => EQUIPOS.map(({ e, nucleos, hilos, desc }) => ({ e, nucleos, hilos, desc })) };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else raiz.GraviTree = Object.assign(raiz.GraviTree || {}, { muestra: api });
})(this);
