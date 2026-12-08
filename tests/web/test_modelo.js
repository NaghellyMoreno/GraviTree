// test_modelo.js · Pruebas de web/js/modelo.js (lectura de CSV y cálculos de la página).
// Se corren con `node --test tests/web/` (make test-web). Solo usan node:test y node:assert.
'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const M = require('../../web/js/modelo.js');

const CAB = 'version,equipo,N,p,theta,paso,fase,segundos';

// Un CSV de tiempos con `pasos` pasos (0..pasos) y el mismo tiempo por fase en cada paso.
function csv(version, equipo, n, p, tiempos, pasos = 2, theta = 0.5) {
  const filas = [CAB];
  for (let paso = 0; paso <= pasos; paso++) {
    for (const f of M.FASES) {
      const s = paso === 0 && f === 'integracion' ? 0 : tiempos[f] || 0;
      filas.push([version, equipo, n, p, theta, paso, f, s].join(','));
    }
  }
  return filas.join('\n');
}
const T = { orden: 0.1, construccion: 0.2, recorrido: 0.6, integracion: 0.1 };

test('W1 versiones del contrato y nombres con prefijo', () => {
  assert.equal(M.claveVersion('openmp', 'x.csv'), 'omp');
  assert.equal(M.claveVersion('pthreads', 'x.csv'), 'pth');
  assert.equal(M.claveVersion('v3_openmp', 'x.csv'), 'omp');
  assert.equal(M.claveVersion('mpi', 'x.csv'), 'mpi');
  assert.equal(M.claveVersion('multiprocessing', 'x.csv'), 'mp');
  assert.equal(M.claveVersion('cuda', 'x.csv'), 'cuda');
  assert.equal(M.claveVersion('base_c', 'x.csv'), 'base_c');
  assert.equal(M.claveVersion('base_python', 'x.csv'), 'base_py');
  assert.equal(M.claveVersion('constructor', 'x.csv'), null);
  assert.equal(M.claveVersion('desconocida', 'x.csv'), null);
});

test('W2 "secuencial" se distingue por el nombre del archivo', () => {
  assert.equal(M.claveVersion('secuencial', 'base_c_pc1-karen_uniforme_20000.csv'), 'base_c');
  assert.equal(M.claveVersion('secuencial', 'base_python_pc1-karen_cumulos_20000.csv'), 'base_py');
  assert.equal(M.claveVersion('secuencial', 'secuencial_pc2-camila.csv'), null);
  assert.equal(M.claveVersion('secuencial', 'c_y_python.csv'), null);
});

test('W3 la distribución sale del nombre del archivo', () => {
  assert.equal(M.distribucionDe('openmp_pc1_cumulos_50000_p4.csv'), 'cumulos');
  assert.equal(M.distribucionDe('pthreads-concentrado-N20000.csv'), 'concentrado');
  assert.equal(M.distribucionDe('openmp_pc1_uniforme.csv'), 'uniforme');
  assert.equal(M.distribucionDe('openmp_pc1.csv'), M.SIN_DIST);
});

test('W4 lectura del CSV de tiempos con avisos', () => {
  const r = M.parsearCsv(csv('secuencial', 'pc1', 2000, 1, T), 'secuencial_pc1.csv');
  assert.equal(r.filas.length, 0);
  assert.match(r.avisos.join(' '), /base_c/);
  const ok = M.parsearCsv(csv('openmp', 'pc1', 2000, 2, T) + '\nopenmp,pc1,x,2,0.5,1,orden,1', 'openmp_pc1_uniforme.csv');
  assert.equal(ok.filas.length, 3 * 5);
  assert.equal(ok.filas[0].dist, 'uniforme');
  assert.match(ok.avisos.join(' '), /1 fila/);
  const falta = M.parsearCsv('version,equipo,N\nopenmp,pc1,3', 'a.csv');
  assert.match(falta.avisos.join(' '), /faltan las columnas/);
  const vacio = M.parsearCsv('# solo comentario\n\n', 'v.csv');
  assert.equal(vacio.filas.length, 0);
});

test('W5 equipo vacío del contrato', () => {
  const r = M.parsearCsv(csv('openmp', '', 2000, 1, T), 'openmp_uniforme.csv');
  assert.equal(r.filas[0].e, M.SIN_EQUIPO);
});

test('W6 CSV de equipos', () => {
  const r = M.parsearCsv('equipo,nucleos,hilos,descripcion\npc1-karen,6,12,Ryzen 5\npc2,4,,', 'equipos.csv');
  assert.equal(r.tipo, 'equipos');
  assert.deepEqual(r.filas[0], { e: 'pc1-karen', nucleos: 6, hilos: 12, desc: 'Ryzen 5' });
  assert.equal(r.filas[1].hilos, null);
});

test('W7 el tiempo por paso promedia los pasos >= 1 (el 0 es el arranque)', () => {
  const tiempos = { ...T };
  const texto = csv('openmp', 'pc1', 2000, 2, tiempos).replace(/,0,recorrido,0.6/, ',0,recorrido,9');
  const [m] = M.agregar(M.parsearCsv(texto, 'openmp_uniforme.csv').filas);
  assert.ok(Math.abs(m.total - 1.0) < 1e-12);
  assert.equal(m.pasos, 2);
  assert.deepEqual(m.faltan, []);
});

test('W8 repeticiones de la misma corrida se promedian, no se suman', () => {
  const a = M.parsearCsv(csv('openmp', 'pc1', 2000, 2, T), 'openmp_pc1_uniforme_r1.csv').filas;
  const doble = Object.fromEntries(Object.entries(T).map(([f, s]) => [f, 3 * s]));
  const b = M.parsearCsv(csv('openmp', 'pc1', 2000, 2, doble), 'openmp_pc1_uniforme_r2.csv').filas;
  const med = M.agregar([...a, ...b]);
  assert.equal(med.length, 1);
  assert.ok(Math.abs(med[0].total - 2.0) < 1e-12);
});

test('W9 solo paso 0 y fases que faltan (notebook de CUDA)', () => {
  const texto = [CAB, 'cuda,colab-t4,2000,1,0,0,orden,0.002'].join('\n');
  const [m] = M.agregar(M.parsearCsv(texto, 'cuda_colab_uniforme.csv').filas);
  assert.equal(m.total, 0.002);
  assert.deepEqual(m.faltan, ['construccion', 'recorrido', 'integracion']);
});

// Base C 4 s; OpenMP 2 s con p = 1, 1 s con p = 2 y 0.8 s con p = 4.
function medidasEjemplo() {
  const t = s => Object.fromEntries(Object.entries(T).map(([f, v]) => [f, v * s]));
  const textos = [
    ['base_c_pc1_uniforme.csv', csv('secuencial', 'pc1', 2000, 1, t(4))],
    ['openmp_pc1_uniforme_p1.csv', csv('openmp', 'pc1', 2000, 1, t(2))],
    ['openmp_pc1_uniforme_p2.csv', csv('openmp', 'pc1', 2000, 2, t(1))],
    ['openmp_pc1_uniforme_p4.csv', csv('openmp', 'pc1', 2000, 4, t(0.8))],
    ['openmp_pc1_cumulos_p1.csv', csv('openmp', 'pc1', 2000, 1, t(5))],
    ['cuda_colab_uniforme.csv', csv('cuda', 'colab-t4', 2000, 1, t(0.1), 1)],
  ];
  return M.agregar(textos.flatMap(([a, x]) => M.parsearCsv(x, a).filas));
}
const SEL = { e: 'pc1', dist: 'uniforme', N: 2000, theta: 0.5 };
const cerca = (a, b) => Math.abs(a - b) < 1e-9;

test('W10 speedup y eficiencia contra su propia p = 1', () => {
  const s = M.serie(medidasEjemplo(), SEL, 'omp', 'propia');
  assert.deepEqual(s.map(x => x.p), [1, 2, 4]);
  assert.ok(cerca(s[1].s, 2) && cerca(s[1].ef, 1));
  assert.ok(cerca(s[2].s, 2.5) && cerca(s[2].ef, 0.625));
});

test('W11 speedup contra la base secuencial', () => {
  const s = M.serie(medidasEjemplo(), SEL, 'omp', 'base');
  assert.ok(cerca(s[0].s, 2) && cerca(s[2].s, 5));
  const sinBase = M.serie(medidasEjemplo(), { ...SEL, dist: 'cumulos' }, 'omp', 'base');
  assert.equal(sinBase[0].s, null);
});

test('W12 la distribución separa las series', () => {
  const s = M.serie(medidasEjemplo(), { ...SEL, dist: 'cumulos' }, 'omp', 'propia');
  assert.deepEqual(s.map(x => x.p), [1]);
  assert.ok(cerca(s[0].t, 5));
});

test('W13 CUDA contra base C del equipo elegido', () => {
  const c = M.medidaCuda(medidasEjemplo(), SEL);
  assert.equal(c.m.e, 'colab-t4');
  assert.ok(cerca(c.speedup, 40));
  assert.equal(M.medidaCuda(medidasEjemplo(), { ...SEL, dist: 'cumulos' }), null);
});

test('W14 opciones en cascada: equipos sin CUDA, distribuciones del equipo', () => {
  const med = medidasEjemplo();
  const o = M.opciones(med, { e: 'pc1', dist: 'cumulos', N: 2000 });
  assert.deepEqual(o.equipos, ['pc1']);
  assert.deepEqual(o.dists, ['uniforme', 'cumulos']);
  assert.deepEqual(o.Ns, [2000]);
  assert.deepEqual(o.thetas, [0.5]);
});

test('W15 p de referencia para la eficiencia según los núcleos', () => {
  assert.equal(M.pDeReferencia([1, 2, 4, 6, 8, 12], 6), 6);
  assert.equal(M.pDeReferencia([1, 2, 4, 8], 6), 4);
  assert.equal(M.pDeReferencia([1, 2, 4, 8], null), 8);
  assert.equal(M.pDeReferencia([], 6), null);
});
