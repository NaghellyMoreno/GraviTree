// test_graficas.js · Pruebas de barrasFases de web/js/graficas.js (barras por fase de las
// láminas de resultados). Se corren con `make test-web`.
'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const G = require('../../web/js/graficas.js');

// Ancho de cada rectángulo de fase, en el orden en que aparece en el SVG.
const anchos = svg => [...svg.matchAll(/<rect [^>]*data-fase="(\w+)"[^>]*width="([\d.]+)"/g)].map(m => [m[1], Number(m[2])]);

const A = { etiqueta: 'OpenMP p = 1', fases: { orden: 1, construccion: 1, recorrido: 8, integracion: 0 }, total: 10 };
const B = { etiqueta: 'OpenMP p = 8', fases: { orden: 0.5, recorrido: 4.5 }, total: 5 };

test('G1 las barras son proporcionales al tiempo y sus fases al tiempo de cada fase', () => {
  const svg = G.barrasFases({ ancho: 600, filas: [A, B] });
  const a = anchos(svg);
  // Las fases con 0 s no se dibujan, y van en el orden de modelo.FASES.
  assert.deepEqual(a.map(x => x[0]), ['orden', 'construccion', 'recorrido', 'orden', 'recorrido']);
  const fila = (desde, hasta) => a.slice(desde, hasta).reduce((s, x) => s + x[1], 0);
  const largoA = fila(0, 3);
  const largoB = fila(3, 5);
  // B tarda la mitad que A; cada fase pierde a lo sumo 2 px por el espacio entre segmentos.
  assert.ok(Math.abs(largoB / largoA - 0.5) < 0.02, `${largoB} / ${largoA}`);
  assert.ok(a[2][1] > 7 * a[0][1]); // recorrido (8 s) frente a orden (1 s)
});

test('G2 normalizada: todas las barras llenan el mismo ancho', () => {
  const svg = G.barrasFases({ ancho: 600, filas: [A, B], normalizar: true });
  const a = anchos(svg);
  const largoA = a.slice(0, 3).reduce((s, x) => s + x[1], 0);
  const largoB = a.slice(3, 5).reduce((s, x) => s + x[1], 0);
  assert.ok(Math.abs(largoA - largoB) < 3, `${largoA} frente a ${largoB}`);
});

test('G3 el alto crece con las filas y cada fila dice su etiqueta y su tiempo', () => {
  const una = G.barrasFases({ ancho: 600, filas: [A] });
  const dos = G.barrasFases({ ancho: 600, filas: [A, B] });
  const alto = s => Number(s.match(/viewBox="0 0 \d+ (\d+)"/)[1]);
  assert.ok(alto(dos) > alto(una));
  assert.match(dos, />OpenMP p = 8</);
  assert.match(dos, />10.00 s</);
  assert.match(dos, />5.00 s</);
});

test('G4 las etiquetas se escapan y cada fase lleva su tiempo para el tooltip', () => {
  const svg = G.barrasFases({ ancho: 600, filas: [{ ...B, etiqueta: '<b>x</b>' }] });
  assert.match(svg, /&lt;b&gt;x&lt;\/b&gt;/);
  assert.match(svg, /<title>recorrido: 4.50 s<\/title>/);
});

test('G5 sin filas dibuja un aviso en vez de barras', () => {
  const svg = G.barrasFases({ ancho: 600, filas: [] });
  assert.equal(anchos(svg).length, 0);
  assert.match(svg, /Sin datos/);
});
