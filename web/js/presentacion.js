/* presentacion.js · Navegación de web/index.html: teclado, presentador inalámbrico y botones.
 *
 * Cada <section class="lamina"> es una diapositiva. Dos modos:
 * - Lectura (por defecto): las láminas van una debajo de otra y se pasa con scroll.
 * - Presentación (F5, P o el botón ▶): pantalla completa y una lámina a la vez, escalada
 *   para llenar la pantalla. Esc o F5 otra vez la terminan. index.html?presentar la abre sin pantalla
 *   completa (para ensayar en una ventana).
 *
 * Un presentador inalámbrico USB es un teclado: sus flechas mandan Av Pág y Re Pág, su
 * botón de inicio F5 y Esc, y el de pantalla negra, B o «.». Teclas:
 *   siguiente: → ↓ Av Pág espacio Enter     anterior: ← ↑ Re Pág Retroceso (y Mayús+espacio)
 *   Inicio y Fin: primera y última          B o «.»: pantalla negra; W o «,»: blanca
 *   T: reinicia el reloj                    ? o H: ayuda, con la última tecla recibida
 * El reloj arranca al entrar en modo presentación y se pone naranja si va más lento que el
 * plan: cada lámina dice en data-min cuántos minutos le tocan (20 en total).
 * Script clásico (no módulo) para que funcione abierto con file://.
 */
(function () {
  'use strict';
  const laminas = [...document.querySelectorAll('.lamina')];
  const $ = id => document.getElementById(id);
  const contador = $('contador');
  const reloj = $('reloj');
  const progreso = $('progreso');
  const velo = $('velo');
  const ayuda = $('ayuda');
  const ultima = $('ultima-tecla');
  const botonPresentar = $('presentar');
  const MINUTOS = 20;
  const ESCALA_MAXIMA = 1.6; // en un proyector grande, que el texto no quede enorme

  /* Minuto del plan en que termina cada lámina. */
  const finPlan = [];
  laminas.reduce((t, l, i) => (finPlan[i] = t + Number(l.dataset.min || 0)), 0);

  let actual = 0;
  let inicio = null; // Date.now() al empezar la presentación

  const presentando = () => document.body.classList.contains('presentando');

  function pintar() {
    contador.textContent = `${actual + 1} / ${laminas.length}`;
    progreso.style.width = `${(100 * (actual + 1)) / laminas.length}%`;
    try {
      history.replaceState(null, '', `#${laminas[actual].id}`);
    } catch (e) {
      /* algunos navegadores no dejan cambiar la dirección con file:// */
    }
  }

  /* Escala la lámina (desde su centro) para que llene la pantalla sin salirse: la
   * agranda en pantallas grandes y la reduce si no cabe. */
  function ajustar(l) {
    l.style.transform = '';
    const escala = Math.min(ESCALA_MAXIMA, innerHeight / l.offsetHeight, innerWidth / l.offsetWidth);
    l.style.transform = `scale(${escala.toFixed(3)})`;
  }

  function mostrar(i) {
    actual = Math.max(0, Math.min(laminas.length - 1, i));
    if (presentando()) {
      laminas.forEach((l, k) => l.classList.toggle('activa', k === actual));
      ajustar(laminas[actual]);
    } else {
      laminas[actual].scrollIntoView();
    }
    pintar();
  }

  function presentar(si) {
    document.body.classList.toggle('presentando', si);
    botonPresentar.textContent = si ? '■' : '▶';
    if (si && inicio === null) inicio = Date.now();
    if (!si) {
      laminas.forEach(l => {
        l.classList.remove('activa');
        l.style.transform = '';
      });
    }
    mostrar(actual);
  }

  /* F5, P y el botón ▶: entra o sale. Sin pantalla completa (si el navegador no la da),
   * el modo presentación funciona igual dentro de la ventana. */
  function alternar() {
    if (document.fullscreenElement) {
      document.exitFullscreen();
    } else if (presentando()) {
      presentar(false);
    } else if (document.documentElement.requestFullscreen) {
      document.documentElement.requestFullscreen().catch(() => presentar(true));
    } else {
      presentar(true);
    }
  }
  document.addEventListener('fullscreenchange', () => presentar(Boolean(document.fullscreenElement)));

  function tic() {
    if (inicio === null) return;
    const s = Math.floor((Date.now() - inicio) / 1000);
    reloj.textContent = `${Math.floor(s / 60)}:${String(s % 60).padStart(2, '0')}`;
    reloj.classList.toggle('tarde', s > finPlan[actual] * 60);
    reloj.classList.toggle('pasado', s > MINUTOS * 60);
  }
  setInterval(tic, 1000);

  /* En modo lectura, la lámina actual es la que más se ve, también con el mouse. */
  const observador = new IntersectionObserver(
    entradas => {
      if (presentando()) return;
      for (const e of entradas) {
        if (e.isIntersecting) {
          actual = laminas.indexOf(e.target);
          pintar();
        }
      }
    },
    { threshold: 0.5 }
  );
  laminas.forEach(l => observador.observe(l));

  const SIGUIENTE = ['ArrowRight', 'ArrowDown', 'PageDown', ' ', 'Enter'];
  const ANTERIOR = ['ArrowLeft', 'ArrowUp', 'PageUp', 'Backspace'];
  const NEGRO = ['b', 'B', '.'];
  const BLANCO = ['w', 'W', ','];

  document.addEventListener('keydown', e => {
    const k = e.key;
    ultima.textContent = `${k === ' ' ? 'espacio' : k} (${e.code || 'sin código'})`;
    if (e.altKey || e.ctrlKey || e.metaKey) return;
    /* Enter y espacio sobre un enlace o un botón hacen lo de siempre. */
    if ((k === 'Enter' || k === ' ') && e.target.closest('a, button')) return;
    const mover = SIGUIENTE.includes(k) || ANTERIOR.includes(k) || k === 'Home' || k === 'End';
    if (velo.className && (mover || k === 'Escape')) {
      velo.className = ''; // cualquier tecla de avance solo quita la pantalla negra
      e.preventDefault();
      return;
    }
    if (k === 'F5' || k === 'p' || k === 'P') {
      e.preventDefault(); // F5 recargaría la página
      alternar();
    } else if (k === 'Escape') {
      if (!ayuda.hidden) ayuda.hidden = true;
      else if (presentando() && !document.fullscreenElement) presentar(false);
    } else if (k === '?' || k === 'h' || k === 'H') {
      ayuda.hidden = !ayuda.hidden;
    } else if (NEGRO.includes(k) || BLANCO.includes(k)) {
      const color = NEGRO.includes(k) ? 'negro' : 'blanco';
      velo.className = velo.className === color ? '' : color;
    } else if (k === 't' || k === 'T') {
      if (inicio !== null) inicio = Date.now();
      tic();
    } else if (mover) {
      e.preventDefault();
      if (k === 'Home') mostrar(0);
      else if (k === 'End') mostrar(laminas.length - 1);
      else if (SIGUIENTE.includes(k)) mostrar(e.shiftKey && k === ' ' ? actual - 1 : actual + 1);
      else mostrar(actual - 1);
    }
  });

  /* Enlaces internos (#problema…) también en modo presentación. */
  addEventListener('hashchange', () => {
    const i = laminas.findIndex(l => `#${l.id}` === location.hash);
    if (i >= 0 && i !== actual) mostrar(i);
  });
  addEventListener('resize', () => presentando() && ajustar(laminas[actual]));

  $('anterior').addEventListener('click', () => mostrar(actual - 1));
  $('siguiente').addEventListener('click', () => mostrar(actual + 1));
  botonPresentar.addEventListener('click', alternar);
  $('ver-ayuda').addEventListener('click', () => (ayuda.hidden = !ayuda.hidden));
  $('cerrar-ayuda').addEventListener('click', () => (ayuda.hidden = true));

  /* Al abrir index.html#lamina se empieza en esa lámina, en los dos modos. */
  const desdeDireccion = laminas.findIndex(l => `#${l.id}` === location.hash);
  if (desdeDireccion >= 0) actual = desdeDireccion;
  if (new URLSearchParams(location.search).has('presentar')) presentar(true);
  else mostrar(actual);
})();
