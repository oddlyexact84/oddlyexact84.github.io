/* The pattern page: sliders, the sheet drawn on a canvas, the predictions beside it. */
(function () {
  "use strict";
  var N = 96, BUDGET_MS = 12;
  var STOPS = [[13, 18, 38], [59, 42, 90], [184, 68, 46], [255, 176, 32], [255, 241, 200]];
  var $ = function (id) { return document.getElementById(id); };
  var canvas = $("sheet"), ctx = canvas.getContext("2d"), image = ctx.createImageData(N, N);
  var sheet = null, paused = false, seed = 1;

  function colour(x) {                         // 0..1 to the ember scale, as an RGB triple
    var f = Math.min(Math.max(x, 0), 1) * (STOPS.length - 1), i = Math.min(Math.floor(f), STOPS.length - 2);
    var u = f - i, a = STOPS[i], b = STOPS[i + 1];
    return [a[0] + u * (b[0] - a[0]), a[1] + u * (b[1] - a[1]), a[2] + u * (b[2] - a[2])];
  }

  function settings() {
    return GM.params({ kappa: parseFloat($("kappa").value), Dh: parseFloat($("ratio").value) });
  }

  function fmt(x, d) { return x === null || !isFinite(x) ? "none" : x.toFixed(d); }

  function start() {
    var p = settings();
    sheet = new GM.Sheet(p, N, GM.noisyStart(p, N, seed++));
    $("kappa-value").textContent = p.kappa.toFixed(3);
    $("ratio-value").textContent = p.Dh.toFixed(1);
    var thr = GM.threshold(p), sp = GM.spacing(p);
    $("threshold").textContent = fmt(thr, 1);
    $("spacing").textContent = sp === null ? "none: the sheet stays even" : sp.toFixed(1) + " cells";
    $("verdict").textContent = p.Dh > thr
      ? "The inhibitor spreads fast enough: a pattern should appear."
      : "The inhibitor does not spread fast enough: ripples die away and the sheet stays even.";
    ["rho", "mu", "nu", "kappa", "Da", "Dh"].forEach(function (k) {
      $("p-" + k).textContent = String(+p[k].toFixed(3));
    });
  }

  function draw() {
    var A = sheet.A, lo = Infinity, hi = -Infinity, i, c, d = image.data;
    for (i = 0; i < A.length; i++) { if (A[i] < lo) lo = A[i]; if (A[i] > hi) hi = A[i]; }
    var span = Math.max(hi - lo, 0.5 * GM.steady(sheet.p)[0]);   // an even sheet looks even
    var base = 0.5 * (lo + hi) - 0.5 * span;
    for (i = 0; i < A.length; i++) {
      c = colour((A[i] - base) / span);
      d[4 * i] = c[0]; d[4 * i + 1] = c[1]; d[4 * i + 2] = c[2]; d[4 * i + 3] = 255;
    }
    ctx.putImageData(image, 0, 0);
    $("time").textContent = sheet.time().toFixed(1);
  }

  function frame() {
    if (!paused) {
      var t0 = performance.now();
      while (performance.now() - t0 < BUDGET_MS) {
        for (var k = 0; k < 10; k++) sheet.step();
      }
      draw();
    }
    requestAnimationFrame(frame);
  }

  $("kappa").addEventListener("input", start);
  $("ratio").addEventListener("input", start);
  $("restart").addEventListener("click", start);
  $("pause").addEventListener("click", function () {
    paused = !paused;
    $("pause").textContent = paused ? "Carry on" : "Pause";
  });
  start();
  draw();
  requestAnimationFrame(frame);
})();
