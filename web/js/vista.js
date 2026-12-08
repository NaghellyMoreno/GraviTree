/* vista.js · Conecta la página con modelo.js y graficas.js: estado, controles y dibujo.
 * Fuente de datos, en orden: web/resultados/datos.js (lo genera `make web`), los CSV
 * que se carguen o peguen a mano y, si no hay nada, los datos de ejemplo de muestra.js. */
(function () {
  'use strict';
  const { modelo: M, graficas: G, muestra } = window.GraviTree;
  const $ = s => document.querySelector(s);
  const esc = G.esc;

  const estado = {
    medidas: [],
    equipos: new Map(), // equipo → { nucleos, hilos, desc }
    avisos: [],
    sel: { e: null, dist: null, N: null, theta: null },
    metrica: 'speedup',
    referencia: 'propia',
    resaltada: null,
  };

  /* ---------- carga ---------- */

  /* textos = [{ archivo, texto }]. Si no hay ninguna fila de tiempos, no cambia nada. */
  function cargar(textos, fuente, esMuestra) {
    const filas = [];
    const equipos = new Map();
    const avisos = [];
    for (const { archivo, texto } of textos) {
      const r = M.parsearCsv(texto, archivo);
      avisos.push(...r.avisos);
      if (r.tipo === 'equipos') r.filas.forEach(f => equipos.set(f.e, f));
      else filas.push(...r.filas);
    }
    if (!filas.length) {
      mostrarError(avisos.concat('Ningún archivo trajo filas de tiempos válidas.').join(' '));
      return false;
    }
    usar(M.agregar(filas), equipos, avisos, fuente, esMuestra);
    return true;
  }

  function usar(medidas, equipos, avisos, fuente, esMuestra) {
    Object.assign(estado, { medidas, equipos, avisos });
    $('#fuente').textContent = fuente;
    $('#fuente').classList.toggle('muestra', esMuestra);
    mostrarError('');
    llenarSelectores();
    dibujarTodo();
  }

  function cargarMuestra() {
    const equipos = new Map(muestra.equipos().map(f => [f.e, f]));
    usar(M.agregar(muestra.filas()), equipos, [],
      'Datos de ejemplo (modelo de Amdahl): corran `make web` o carguen los CSV de resultados/ para ver los reales.', true);
  }

  function mostrarError(texto) {
    $('#err').textContent = texto;
  }

  /* ---------- selectores ---------- */

  /* Corrige la selección de arriba hacia abajo: equipo → distribución → N → θ. */
  function ajustarSeleccion() {
    const s = estado.sel;
    let o = M.opciones(estado.medidas, s);
    if (!o.equipos.includes(s.e)) s.e = o.equipos[0] ?? null;
    o = M.opciones(estado.medidas, s);
    if (!o.dists.includes(s.dist)) s.dist = o.dists[0] ?? null;
    o = M.opciones(estado.medidas, s);
    if (!o.Ns.includes(s.N)) s.N = o.Ns[o.Ns.length - 1] ?? null;
    o = M.opciones(estado.medidas, s);
    if (!o.thetas.includes(s.theta)) s.theta = o.thetas.includes(0.5) ? 0.5 : o.thetas[0] ?? null;
    return o;
  }

  function llenarSelectores() {
    const o = ajustarSeleccion();
    const s = estado.sel;
    const opcion = (valor, texto, elegido) =>
      `<option value="${esc(valor)}"${elegido ? ' selected' : ''}>${esc(texto)}</option>`;
    $('#eq').innerHTML = o.equipos.map(e => opcion(e, e, e === s.e)).join('');
    $('#dist').innerHTML = o.dists.map(d => opcion(d, d, d === s.dist)).join('');
    $('#nn').innerHTML = o.Ns.map(n => opcion(n, n.toLocaleString('es-CO'), n === s.N)).join('');
    $('#th').innerHTML = o.thetas.map((t, i) => opcion(i, t == null ? '—' : String(t), t === s.theta)).join('');
    $('#th-campo').hidden = o.thetas.length < 2;
    estado.thetas = o.thetas;
    const n = nucleosDe(s.e);
    $('#nuc').value = n.nucleos ?? '';
  }

  /* Núcleos e hilos del equipo: lo escrito en la página manda sobre equipos.csv. */
  function nucleosDe(e) {
    const f = estado.equipos.get(e) || {};
    let propio = null;
    try {
      propio = Number(localStorage.getItem('gravitree.nucleos.' + e)) || null;
    } catch (_) {
      /* file:// sin almacenamiento: se usa solo equipos.csv */
    }
    return { nucleos: propio ?? f.nucleos ?? null, hilos: f.hilos ?? null };
  }

  /* ---------- dibujo ---------- */

  function dibujarTodo() {
    if (!estado.sel.e) {
      ['#cards', '#ph', '#chart'].forEach(id => ($(id).innerHTML = ''));
      $('#finding').textContent = 'No hay mediciones de CPU en los datos cargados.';
      dibujarAvisos([]);
      return;
    }
    const nuc = nucleosDe(estado.sel.e);
    const datos = M.VERSIONES.map(v => datosVersion(v, nuc));
    $('#cards').innerHTML = datos.map(tarjeta).join('');
    document.querySelectorAll('.card[data-par]').forEach(c => {
      c.addEventListener('mouseenter', () => resaltar(c.dataset.k));
      c.addEventListener('mouseleave', () => resaltar(null));
    });
    $('#finding').textContent = hallazgo(datos);
    dibujarGrafica();
    dibujarFases(datos);
    dibujarAvisos(datos);
  }

  /* Todo lo que la página muestra de una versión con la selección actual. */
  function datosVersion(v, nuc) {
    const sel = estado.sel;
    if (v.k === 'cuda') {
      const c = M.medidaCuda(estado.medidas, sel);
      return { v, tipo: 'cuda', c, m: c && c.m };
    }
    if (!v.ref) return { v, tipo: 'base', m: M.buscar(estado.medidas, sel, v.k, 1) };
    const S = M.serie(estado.medidas, sel, v.k, estado.referencia);
    if (!S.length) return { v, tipo: 'paralela', S };
    const mejor = S.reduce((a, b) => (b.t < a.t ? b : a));
    const pRef = M.pDeReferencia(S.map(x => x.p), nuc.nucleos);
    const enRef = S.find(x => x.p === pRef);
    return { v, tipo: 'paralela', S, mejor, enRef, m: enRef.m };
  }

  function tarjeta(d) {
    const { v } = d;
    const e = G.ESTILO[v.k];
    const cabeza = `<div class="nm"><svg class="mk" width="16" height="16" viewBox="0 0 16 16">${G.marca(e.m, 8, 8, 5, e.c)}</svg>${esc(v.n)}</div><div class="lg">${esc(v.lg)}</div>`;
    const vacia = texto => `<article class="card vacia" data-k="${v.k}">${cabeza}<div class="nada">${texto}</div></article>`;
    const fila = (txt, val, fr) =>
      `<div class="row"><span>${txt}</span><b>${val}</b></div>` +
      (fr == null ? '' : `<div class="meter"><i style="width:${Math.max(0, Math.min(100, fr * 100))}%"></i></div>`);
    const nota = d.m && d.m.faltan.length ? `<div class="falta">Faltan fases: ${d.m.faltan.join(', ')}</div>` : '';

    if (d.tipo === 'cuda') {
      if (!d.c) return vacia('Sin datos de CUDA para esta distribución y N');
      const sp = d.c.speedup;
      const theta = d.c.mismoTheta ? '' : ` · θ = ${d.c.m.theta ?? '—'}`;
      return `<article class="card" data-k="${v.k}">${cabeza}<div class="big">${G.formatoTiempo(d.c.m.total)} <small>por paso en ${esc(d.c.m.e)}${theta}</small></div>` +
        fila('Speedup frente a Base C', sp ? sp.toFixed(1) + '×' : 'sin Base C', sp ? Math.min(1, sp / 60) : null) + nota + '</article>';
    }
    if (d.tipo === 'base') {
      if (!d.m) return vacia('Sin datos para este equipo, distribución y N');
      return `<article class="card" data-k="${v.k}">${cabeza}<div class="big">${G.formatoTiempo(d.m.total)} <small>por paso, p = 1</small></div>` +
        fila('Rol', 'referencia del speedup', null) + nota + '</article>';
    }
    if (!d.S.length) return vacia('Sin datos para este equipo, distribución y N');
    const sp = d.mejor.s == null ? 'sin referencia' : d.mejor.s.toFixed(1) + '×';
    const ef = d.enRef.ef == null ? '—' : Math.round(d.enRef.ef * 100) + ' %';
    return `<article class="card${estado.resaltada === v.k ? ' hl' : ''}" data-k="${v.k}" data-par>${cabeza}` +
      `<div class="big">${G.formatoTiempo(d.mejor.t)} <small>por paso, mejor con p = ${d.mejor.p}</small></div>` +
      fila(`Speedup ${sp} · eficiencia con p = ${d.enRef.p}`, ef, d.enRef.ef ?? 0) + G.miniatura(d.S, v.k) + nota + '</article>';
  }

  function hallazgo(datos) {
    const { e, N, dist } = estado.sel;
    const par = datos.filter(d => d.tipo === 'paralela' && d.S.length);
    if (!par.length) return `En ${e} (${dist}, N = ${N.toLocaleString('es-CO')}) todavía no hay versiones paralelas medidas.`;
    const rapida = par.reduce((a, b) => (b.mejor.t < a.mejor.t ? b : a));
    const conS = par.filter(d => d.mejor.s != null);
    let txt = `En ${e} con ${dist} y N = ${N.toLocaleString('es-CO')}, la CPU más rápida es ${rapida.v.n} (${G.formatoTiempo(rapida.mejor.t)} por paso con p = ${rapida.mejor.p})`;
    if (conS.length) {
      const escala = conS.reduce((a, b) => (b.mejor.s > a.mejor.s ? b : a));
      const contra = estado.referencia === 'base' ? 'contra su base secuencial' : 'contra su propia p = 1';
      txt += `; el mayor speedup ${contra} es de ${escala.v.n}, ${escala.mejor.s.toFixed(1)}×`;
    }
    const cu = datos.find(d => d.tipo === 'cuda');
    if (cu && cu.c && cu.c.speedup && !cu.m.faltan.length) {
      txt += `. CUDA en ${cu.c.m.e} tarda ${G.formatoTiempo(cu.c.m.total)}, ${cu.c.speedup.toFixed(0)}× menos que Base C`;
    }
    return txt + '.';
  }

  const TEXTOS = {
    tiempo: ['Tiempo por paso frente a procesos o hilos', 'Más bajo es mejor. Las líneas horizontales son las bases secuenciales (p = 1). CUDA no usa p: su tiempo está en su tarjeta.'],
    speedup: ['Speedup frente a procesos o hilos', ''],
    eficiencia: ['Eficiencia frente a procesos o hilos', 'Eficiencia = speedup / p. 100 % es lo ideal; pasados los núcleos físicos cae, porque los hilos virtuales comparten unidades de cálculo.'],
  };

  function dibujarGrafica() {
    if (!estado.sel.e) return;
    const sel = estado.sel;
    const valor = x => (estado.metrica === 'tiempo' ? x.t : estado.metrica === 'speedup' ? x.s : x.ef == null ? null : x.ef * 100);
    const series = M.PARALELAS.map(k => {
      const S = M.serie(estado.medidas, sel, k, estado.referencia);
      const puntos = S.map(x => ({ p: x.p, y: valor(x) })).filter(q => Number.isFinite(q.y));
      return { k, nombre: M.POR_CLAVE.get(k).n, puntos };
    }).filter(s => s.puntos.length);
    const horizontales = estado.metrica !== 'tiempo' ? [] : ['base_c', 'base_py']
      .map(k => ({ k, nombre: M.POR_CLAVE.get(k).n, m: M.buscar(estado.medidas, sel, k, 1) }))
      .filter(h => h.m)
      .map(h => ({ k: h.k, nombre: h.nombre, y: h.m.total }));
    const fig = $('#fig');
    const nuc = nucleosDe(sel.e);
    $('#chart').innerHTML = G.escalado({
      ancho: fig.clientWidth, alto: fig.clientHeight, metrica: estado.metrica, referencia: estado.referencia,
      series, horizontales, nucleos: nuc.nucleos, hilos: nuc.hilos, resaltada: estado.resaltada,
    });
    const [titulo, sub] = TEXTOS[estado.metrica];
    $('#chtitle').textContent = titulo;
    $('#chsub').textContent = estado.metrica === 'speedup'
      ? estado.referencia === 'base'
        ? 'Speedup = T de la base secuencial (Base C para OpenMP y pthreads; Base Python para multiprocessing y MPI) / Tₚ. Incluye lo que gana o pierde la versión con un solo hilo.'
        : 'Speedup = T₁ / Tₚ de cada versión contra su propia corrida con p = 1. La diagonal es el ideal; las líneas verticales marcan núcleos e hilos del equipo.'
      : sub;
  }

  function dibujarFases(datos) {
    const items = datos
      .filter(d => d.m)
      .map(d => ({ v: d.v, m: d.m, lbl: d.tipo === 'cuda' ? 'GPU' : 'p = ' + d.m.p }));
    const mx = Math.max(...items.map(o => o.m.total), 1e-12);
    const { e, dist, N } = estado.sel;
    $('#phsub').textContent = `Tiempo de un paso por fase en ${e} con ${dist} y N = ${N.toLocaleString('es-CO')}. Las versiones paralelas, con el p de la eficiencia (los núcleos físicos si se conocen y se midieron).`;
    $('#ph').innerHTML = items.map(o => {
      const t = o.m.total;
      const trozos = M.FASES.filter(f => o.m.fases[f] > 0)
        .map(f => `<i title="${f}: ${G.formatoTiempo(o.m.fases[f])}" style="width:${(o.m.fases[f] / t) * 100}%;background:${G.COLOR_FASE[f]}"></i>`)
        .join('');
      return `<div class="r"><b>${esc(o.v.n)} <span>${o.lbl}</span></b><div class="bar" style="width:${(t / mx) * 100}%">${trozos}</div><em>${G.formatoTiempo(t)}</em></div>`;
    }).join('');
    const nombres = { orden: 'Morton y orden', construccion: 'Construcción del árbol', recorrido: 'Recorrido (fuerzas)', integracion: 'Integración', comunicacion: 'Comunicación' };
    $('#leg').innerHTML = M.FASES.map(f => `<span><i style="background:${G.COLOR_FASE[f]}"></i>${nombres[f]}</span>`).join('');
  }

  function dibujarAvisos(datos) {
    const lista = [...estado.avisos];
    for (const d of datos) {
      if (d.m && d.m.faltan.length) lista.push(`${d.v.n}: faltan las fases ${d.m.faltan.join(', ')}; su total no es comparable con las demás.`);
    }
    $('#avisos').hidden = !lista.length;
    $('#avisos ul').innerHTML = lista.map(a => `<li>${esc(a)}</li>`).join('');
  }

  function resaltar(k) {
    estado.resaltada = k;
    document.querySelectorAll('.card').forEach(c => c.classList.toggle('hl', c.dataset.k === k));
    dibujarGrafica();
  }

  /* ---------- eventos ---------- */

  function grupoDeBotones(selector, campo) {
    document.querySelectorAll(selector + ' button').forEach(b =>
      b.addEventListener('click', () => {
        estado[campo] = b.dataset.v;
        document.querySelectorAll(selector + ' button').forEach(x => x.setAttribute('aria-pressed', String(x === b)));
        dibujarTodo();
      })
    );
  }

  function conectar() {
    grupoDeBotones('#metrica', 'metrica');
    grupoDeBotones('#referencia', 'referencia');
    const cambiar = (id, leer) =>
      $(id).addEventListener('change', ev => {
        leer(ev.target.value);
        llenarSelectores();
        dibujarTodo();
      });
    cambiar('#eq', x => (estado.sel.e = x));
    cambiar('#dist', x => (estado.sel.dist = x));
    cambiar('#nn', x => (estado.sel.N = Number(x)));
    cambiar('#th', x => (estado.sel.theta = estado.thetas[Number(x)]));
    $('#nuc').addEventListener('change', ev => {
      const n = Math.floor(Number(ev.target.value));
      try {
        const clave = 'gravitree.nucleos.' + estado.sel.e;
        if (n > 0) localStorage.setItem(clave, String(n));
        else localStorage.removeItem(clave);
      } catch (_) {
        /* sin almacenamiento: el valor no se guarda entre visitas */
      }
      dibujarTodo();
    });
    $('#file').addEventListener('change', async ev => {
      const fs = [...ev.target.files];
      if (!fs.length) return;
      const textos = await Promise.all(fs.map(async f => ({ archivo: f.name, texto: await f.text() })));
      cargar(textos, 'Datos reales: ' + fs.map(f => f.name).join(', '), false);
      ev.target.value = '';
    });
    $('#usepaste').addEventListener('click', () => {
      const archivo = $('#pastename').value.trim() || 'pegado.csv';
      cargar([{ archivo, texto: $('#paste').value }], `Datos reales: pegados a mano (${archivo})`, false);
    });
    $('#muestra').addEventListener('click', cargarMuestra);
    new ResizeObserver(dibujarGrafica).observe($('#fig'));
  }

  conectar();
  const generados = Array.isArray(window.GRAVITREE_DATOS) ? window.GRAVITREE_DATOS : [];
  const nombres = generados.filter(d => !/equipos/i.test(d.archivo)).length;
  if (!generados.length) {
    cargarMuestra();
  } else if (!cargar(generados, `Datos reales: ${nombres} archivo${nombres === 1 ? '' : 's'} de resultados/ (make web)`, false)) {
    const error = $('#err').textContent;
    cargarMuestra();
    mostrarError(error);
  }
})();
