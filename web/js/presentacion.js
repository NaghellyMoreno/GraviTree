/* presentacion.js · Navegación de web/index.html con el teclado.
 *
 * Cada <section class="lamina"> es una diapositiva. Flechas, Av Pág, Re Pág y la
 * barra espaciadora pasan a la siguiente o a la anterior; Inicio y Fin, a la primera
 * y a la última. Script clásico (no módulo) para que funcione abierto con file://.
 */
(function () {
  'use strict';
  const laminas = [...document.querySelectorAll('.lamina')];
  const contador = document.getElementById('contador');
  let actual = 0;

  function mostrar(i) {
    actual = Math.max(0, Math.min(laminas.length - 1, i));
    laminas[actual].scrollIntoView();
  }

  /* La lámina actual es la que más se ve; también al desplazarse con el mouse. */
  const observador = new IntersectionObserver(
    entradas => {
      for (const e of entradas) {
        if (e.isIntersecting) {
          actual = laminas.indexOf(e.target);
          contador.textContent = `${actual + 1} / ${laminas.length}`;
        }
      }
    },
    { threshold: 0.5 }
  );
  laminas.forEach(l => observador.observe(l));

  const SIGUIENTE = ['ArrowRight', 'ArrowDown', 'PageDown', ' '];
  const ANTERIOR = ['ArrowLeft', 'ArrowUp', 'PageUp'];
  document.addEventListener('keydown', e => {
    if (e.altKey || e.ctrlKey || e.metaKey) return;
    let destino = null;
    if (SIGUIENTE.includes(e.key)) destino = e.shiftKey ? actual - 1 : actual + 1;
    else if (ANTERIOR.includes(e.key)) destino = actual - 1;
    else if (e.key === 'Home') destino = 0;
    else if (e.key === 'End') destino = laminas.length - 1;
    if (destino === null) return;
    e.preventDefault();
    mostrar(destino);
  });

  document.getElementById('anterior').addEventListener('click', () => mostrar(actual - 1));
  document.getElementById('siguiente').addEventListener('click', () => mostrar(actual + 1));
})();
