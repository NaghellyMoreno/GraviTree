/* graficas.js · Dibujos en SVG de la página de resultados. Solo arma texto SVG a partir
 * de números: no lee datos ni toca el DOM. */
(function (raiz) {
  'use strict';

  /* Color, marcador y trazo de cada versión (claves de modelo.VERSIONES). */
  const ESTILO = {
    base_py: { c: '#8a9ba0', m: 'circle', d: '1 4' },
    mp: { c: '#0d3440', m: 'circle', d: '' },
    mpi: { c: '#09637E', m: 'square', d: '6 4' },
    base_c: { c: '#4a727c', m: 'square', d: '1 4' },
    omp: { c: '#088395', m: 'tri', d: '' },
    pth: { c: '#5d9ea3', m: 'diamond', d: '2 3' },
    cuda: { c: '#7AB2B2', m: 'star', d: '' },
  };
  /* Fases vecinas en las barras con claridad bien distinta (revisado con un simulador de
   * daltonismo); comunicacion en ámbar: es la única que no es cálculo. */
  const COLOR_FASE = {
    orden: '#0d3440',
    construccion: '#5fb3bd',
    recorrido: '#09637E',
    integracion: '#a9d3d6',
    comunicacion: '#c77d2a',
  };
  const GRIS = '#4a727c';
  const LINEA = '#d3e6ea';

  const esc = s =>
    String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' })[c]);

  function marca(m, x, y, r, c) {
    const camino = d => `<path d="${d}" fill="${c}"/>`;
    switch (m) {
      case 'circle':
        return `<circle cx="${x}" cy="${y}" r="${r}" fill="${c}"/>`;
      case 'square':
        return `<rect x="${x - r}" y="${y - r}" width="${2 * r}" height="${2 * r}" fill="${c}"/>`;
      case 'tri':
        return camino(`M${x} ${y - r * 1.2}L${x + r * 1.1} ${y + r * 0.8}L${x - r * 1.1} ${y + r * 0.8}Z`);
      case 'diamond':
        return camino(`M${x} ${y - r * 1.3}L${x + r * 1.1} ${y}L${x} ${y + r * 1.3}L${x - r * 1.1} ${y}Z`);
      default: {
        const puntas = [];
        for (let i = 0; i < 10; i++) {
          const a = -Math.PI / 2 + (i * Math.PI) / 5;
          const rr = i % 2 ? r * 0.6 : r * 1.4;
          puntas.push(`${(x + rr * Math.cos(a)).toFixed(2)} ${(y + rr * Math.sin(a)).toFixed(2)}`);
        }
        return camino(`M${puntas.join('L')}Z`);
      }
    }
  }

  function formatoTiempo(s) {
    if (s == null || !Number.isFinite(s)) return '—';
    if (s === 0) return '0';
    if (s < 1) return (s * 1000).toFixed(s < 0.01 ? 2 : 0) + ' ms';
    return s.toFixed(2) + ' s';
  }

  /* Valor “redondo” para el tope del eje: 1, 2, 5 × 10^k. */
  function tope(v) {
    if (!(v > 0)) return 1;
    const m = Math.pow(10, Math.floor(Math.log10(v)));
    const r = v / m;
    return (r <= 1 ? 1 : r <= 2 ? 2 : r <= 5 ? 5 : 10) * m;
  }

  function etiquetaEje(y, metrica) {
    if (metrica === 'tiempo') return formatoTiempo(y);
    if (metrica === 'eficiencia') return Math.round(y) + ' %';
    return +y.toFixed(1) + '×';
  }

  /* o = { ancho, alto, metrica, series: [{k, nombre, puntos: [{p, y}]}],
   *       horizontales: [{k, nombre, y}], nucleos, hilos, resaltada }
   * Eje x en log2(p). Devuelve el contenido del <svg>. */
  function escalado(o) {
    const angosto = o.ancho < 520;
    const L = angosto ? 46 : 62, R = angosto ? 74 : 124, T = 16, B = 42;
    const cw = Math.max(10, o.ancho - L - R), ch = Math.max(10, o.alto - T - B);
    const ps = [...new Set(o.series.flatMap(s => s.puntos.map(q => q.p)))].sort((a, b) => a - b);
    if (!ps.length) return `<text x="${o.ancho / 2}" y="${o.alto / 2}" text-anchor="middle" font-size="15" fill="${GRIS}">Sin datos de versiones paralelas para esta selección</text>`;
    const pmax = Math.max(2, ...ps);
    const X = p => L + (Math.log2(p) / Math.log2(pmax)) * cw;
    let ymax = Math.max(...o.series.flatMap(s => s.puntos.map(q => q.y)), ...o.horizontales.map(h => h.y));
    if (o.metrica === 'speedup') ymax = Math.max(ymax, Math.min(pmax, ymax * 1.6));
    if (o.metrica === 'eficiencia') ymax = Math.max(100, ymax);
    ymax = tope(ymax * 1.05);
    const Y = y => T + ch - (y / ymax) * ch;
    let g = '';
    for (let i = 0; i <= 4; i++) {
      const y = (ymax * i) / 4;
      g += `<line x1="${L}" x2="${L + cw}" y1="${Y(y)}" y2="${Y(y)}" stroke="${LINEA}"/>`;
      g += `<text x="${L - 8}" y="${Y(y) + 4}" text-anchor="end" font-size="13" fill="${GRIS}">${etiquetaEje(y, o.metrica)}</text>`;
    }
    ps.forEach((p, i) => {
      if (angosto && ps.length > 5 && i % 2) return;
      g += `<text x="${X(p)}" y="${T + ch + 22}" text-anchor="middle" font-size="13" fill="${GRIS}">${p}</text>`;
    });
    g += `<text x="${L + cw / 2}" y="${o.alto - 4}" text-anchor="middle" font-size="13" fill="${GRIS}">procesos o hilos (p)</text>`;
    g += guias(o, X, Y, T, ch, L, cw, pmax, ymax);
    g += horizontales(o, Y, L, cw);
    g += lineas(o, X, Y);
    return g;
  }

  function guias(o, X, Y, T, ch, L, cw, pmax, ymax) {
    let g = '';
    if (o.metrica === 'speedup' && o.referencia === 'propia') {
      const pe = Math.min(pmax, ymax);
      g += `<line x1="${X(1)}" y1="${Y(1)}" x2="${X(pe)}" y2="${Y(pe)}" stroke="#7AB2B2" stroke-dasharray="5 5"/>`;
      g += `<text x="${X(pe) + 6}" y="${Y(pe) + 4}" font-size="13" fill="${GRIS}">ideal</text>`;
    }
    if (o.metrica === 'eficiencia') {
      g += `<line x1="${L}" x2="${L + cw}" y1="${Y(100)}" y2="${Y(100)}" stroke="#7AB2B2" stroke-dasharray="5 5"/>`;
    }
    const vertical = (p, texto, dy) =>
      p > 1 && p <= pmax
        ? `<line x1="${X(p)}" x2="${X(p)}" y1="${T}" y2="${T + ch}" stroke="#09637E" stroke-opacity=".4" stroke-dasharray="2 4"/>` +
          `<text x="${X(p) + 5}" y="${T + dy}" font-size="12" fill="#09637E">${texto}</text>`
        : '';
    g += vertical(o.nucleos, `núcleos (${o.nucleos})`, 12);
    if (o.hilos && o.hilos !== o.nucleos) g += vertical(o.hilos, `hilos (${o.hilos})`, 28);
    return g;
  }

  /* Tiempo de las bases secuenciales como línea horizontal (solo en la métrica tiempo). */
  function horizontales(o, Y, L, cw) {
    return o.horizontales
      .map(h => {
        const e = ESTILO[h.k];
        return `<line x1="${L}" x2="${L + cw}" y1="${Y(h.y)}" y2="${Y(h.y)}" stroke="${e.c}" stroke-width="2" stroke-dasharray="${e.d}"/>` +
          `<text x="${L + cw + 8}" y="${Y(h.y) + 4}" font-size="13" font-weight="600" fill="${e.c}">${esc(h.nombre)}</text>`;
      })
      .join('');
  }

  function lineas(o, X, Y) {
    let g = '';
    const finales = [];
    for (const s of o.series) {
      const e = ESTILO[s.k];
      const activa = !o.resaltada || o.resaltada === s.k;
      const pts = s.puntos.map(q => [X(q.p), Y(q.y)]);
      g += `<g opacity="${activa ? 1 : 0.18}"><polyline points="${pts.map(q => q.join(',')).join(' ')}" fill="none" stroke="${e.c}" stroke-width="${o.resaltada === s.k ? 3.5 : 2.5}" stroke-dasharray="${e.d}" stroke-linejoin="round"/>`;
      g += pts.map(q => marca(e.m, q[0], q[1], 4, e.c)).join('') + '</g>';
      const ult = pts[pts.length - 1];
      if (ult) finales.push({ x: ult[0], y: ult[1], s, activa });
    }
    finales.sort((a, b) => a.y - b.y);
    for (let i = 1; i < finales.length; i++) {
      if (finales[i].y - finales[i - 1].y < 16) finales[i].y = finales[i - 1].y + 16;
    }
    for (const f of finales) {
      const nombre = o.ancho < 520 ? f.s.nombre.slice(0, 6) : f.s.nombre;
      g += `<text x="${f.x + 10}" y="${f.y + 4}" font-size="13" font-weight="600" fill="${ESTILO[f.s.k].c}" opacity="${f.activa ? 1 : 0.3}">${esc(nombre)}</text>`;
    }
    return g;
  }

  /* Mini gráfica de speedup de una tarjeta; la diagonal punteada es el ideal. */
  function miniatura(puntos, k) {
    const W = 200, H = 46;
    const validos = puntos.filter(q => q.s != null);
    if (!validos.length) return '';
    const pmax = Math.max(2, ...puntos.map(q => q.p));
    const mx = Math.max(pmax, ...validos.map(q => q.s));
    const X = p => 4 + (Math.log2(p) / Math.log2(pmax)) * (W - 8);
    const Y = s => H - 4 - (s / mx) * (H - 8);
    const linea = validos.map(q => `${X(q.p).toFixed(1)},${Y(q.s).toFixed(1)}`).join(' ');
    return `<svg class="sp" viewBox="0 0 ${W} ${H}" preserveAspectRatio="none" aria-hidden="true">` +
      `<path d="M${X(1)} ${Y(1)}L${X(pmax)} ${Y(pmax)}" stroke="${LINEA}" stroke-dasharray="3 3" fill="none"/>` +
      `<polyline points="${linea}" fill="none" stroke="${ESTILO[k].c}" stroke-width="2.5" stroke-linejoin="round"/></svg>`;
  }

  /* Barras horizontales de un paso partido en fases (láminas de resultados).
   * o = { ancho, filas: [{ etiqueta, fases: {orden: s, …}, total }], normalizar }
   * Sin normalizar, el largo de cada barra es su tiempo frente a la fila más lenta; con
   * normalizar, todas llenan el ancho y se leen las fracciones. A la derecha, el tiempo
   * total del paso. Devuelve el <svg> completo: su alto depende del número de filas. */
  function barrasFases(o) {
    const L = 190, R = 84, FILA = 30, SEP = 12;
    const alto = Math.max(1, o.filas.length) * (FILA + SEP);
    const cw = o.ancho - L - R;
    let g = '';
    if (!o.filas.length) {
      g = `<text x="${o.ancho / 2}" y="${alto / 2 + 5}" text-anchor="middle" font-size="15" fill="${GRIS}">Sin datos para esta selección</text>`;
    }
    const mx = Math.max(...o.filas.map(f => f.total), 1e-12);
    o.filas.forEach((f, i) => {
      const y = i * (FILA + SEP);
      const largo = o.normalizar ? cw : (f.total / mx) * cw;
      g += `<text x="${L - 10}" y="${y + FILA / 2 + 5}" text-anchor="end" font-size="15" fill="#0d3440">${esc(f.etiqueta)}</text>`;
      let x = L;
      for (const fase of Object.keys(COLOR_FASE)) {
        const s = f.fases[fase] || 0;
        if (s <= 0) continue;
        const w = (s / f.total) * largo;
        // 2 px de blanco entre segmentos; un segmento muy angosto queda de 1 px.
        g += `<rect data-fase="${fase}" x="${x.toFixed(1)}" y="${y}" width="${Math.max(1, w - 2).toFixed(1)}" height="${FILA}" rx="3" fill="${COLOR_FASE[fase]}">` +
          `<title>${fase}: ${formatoTiempo(s)}</title></rect>`;
        x += w;
      }
      g += `<text x="${L + largo + 8}" y="${y + FILA / 2 + 5}" font-size="15" fill="${GRIS}">${formatoTiempo(f.total)}</text>`;
    });
    return `<svg viewBox="0 0 ${o.ancho} ${alto}" role="img" aria-label="Tiempo de un paso por fase">${g}</svg>`;
  }

  const api = { ESTILO, COLOR_FASE, esc, marca, formatoTiempo, escalado, miniatura, barrasFases };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else raiz.GraviTree = Object.assign(raiz.GraviTree || {}, { graficas: api });
})(this);
