/*
 * The activator-inhibitor model with saturation (Gierer-Meinhardt), as in the channel's
 * turing.py: the same equations, the same five-point spreading on a wrapped sheet, the same
 * step size and the same order of arithmetic, so a run here matches a run there step for
 * step (tests/test_patterns_page.py checks it).
 *
 *   da/dt = Da ∇²a + rho a² / ((1 + kappa a²) h) + rho0 − mu a
 *   dh/dt = Dh ∇²h + rho a² − nu h
 *
 * Plain JavaScript; nothing is fetched, stored or sent.
 */
(function (root) {
  "use strict";

  var BASE = { rho: 1.0, mu: 1.0, nu: 1.5, kappa: 0.0, Da: 1.0, Dh: 20.0, rho0: 0.0 };

  function params(over) {
    var p = {}, k;
    for (k in BASE) p[k] = BASE[k];
    for (k in over || {}) p[k] = over[k];
    return p;
  }

  // The even state: where both chemicals balance everywhere (bisection, as brentq).
  function steady(p) {
    var lo = 1e-9, hi = 1e6, rho0 = p.rho0 || 0, i, m;
    for (i = 0; i < 200; i++) {
      m = 0.5 * (lo + hi);
      if (p.nu / (1 + p.kappa * m * m) + rho0 - p.mu * m > 0) lo = m; else hi = m;
    }
    var a = 0.5 * (lo + hi);
    return [a, p.rho * a * a / p.nu];
  }

  function jacobian(p) {
    var ah = steady(p), a = ah[0], h = ah[1], s = 1 + p.kappa * a * a;
    return [[2 * p.rho * a / (h * s * s) - p.mu, -p.rho * a * a / (s * h * h)],
            [2 * p.rho * a, -p.nu]];
  }

  // The smallest Dh/Da at which the even state breaks into a pattern.
  function threshold(p) {
    var J = jacobian(p), fa = J[0][0], gh = J[1][1];
    var det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
    if (fa <= 0) return Infinity;
    var b = fa * gh - 2 * det;
    return (-b + Math.sqrt(b * b - fa * fa * gh * gh)) / (fa * fa);
  }

  // Growth rate of a ripple of wavenumber k: the larger real part of J − k² D's eigenvalues.
  function growth(p, k, J) {
    J = J || jacobian(p);
    var a = J[0][0] - k * k * p.Da, d = J[1][1] - k * k * p.Dh;
    var tr = a + d, det = a * d - J[0][1] * J[1][0], disc = tr * tr / 4 - det;
    return disc > 0 ? tr / 2 + Math.sqrt(disc) : tr / 2;
  }

  // The natural spacing: the wavelength of the fastest-growing ripple (null if none grows).
  function spacing(p) {
    var J = jacobian(p), best = -Infinity, kb = 0, i, k, g;
    for (i = 0; i <= 40000; i++) {
      k = 1e-4 + i * (4.0 - 1e-4) / 40000;
      g = growth(p, k, J);
      if (g > best) { best = g; kb = k; }
    }
    return best > 0 ? 2 * Math.PI / kb : null;
  }

  // A wrapped sheet of n x n cells of size dx, stepped forward in time explicitly.
  function Sheet(p, n, A0, dx) {
    this.p = p;
    this.n = n;
    this.dx = dx || 1.0;
    this.dt = 0.2 * this.dx * this.dx / Math.max(p.Da, p.Dh);
    var ah = steady(p);
    this.A = new Float64Array(n * n);
    this.H = new Float64Array(n * n);
    for (var i = 0; i < n * n; i++) {
      this.A[i] = A0 ? A0[i] : ah[0];
      this.H[i] = ah[1];
    }
    this.nA = new Float64Array(n * n);
    this.nH = new Float64Array(n * n);
    this.steps = 0;
  }

  Sheet.prototype.step = function () {
    var p = this.p, n = this.n, A = this.A, H = this.H, nA = this.nA, nH = this.nH;
    var dt = this.dt, dx2 = this.dx * this.dx, rho0 = p.rho0 || 0;
    var r, c, up, dn, lf, rt, i, a, h, s, ra, rh, la, lh;
    for (r = 0; r < n; r++) {
      up = ((r + n - 1) % n) * n;
      dn = ((r + 1) % n) * n;
      for (c = 0; c < n; c++) {
        i = r * n + c;
        lf = r * n + (c + n - 1) % n;
        rt = r * n + (c + 1) % n;
        a = A[i];
        h = H[i];
        s = 1 + p.kappa * a * a;
        ra = p.rho * a * a / (s * h) + rho0 - p.mu * a;
        rh = p.rho * a * a - p.nu * h;
        // the order of numpy's rolls: row above, row below, left, right, then -4u
        la = A[up + c] + A[dn + c] + A[lf] + A[rt] - 4 * a;
        lh = H[up + c] + H[dn + c] + H[lf] + H[rt] - 4 * h;
        nA[i] = a + dt * (p.Da * la / dx2 + ra);
        nH[i] = h + dt * (p.Dh * lh / dx2 + rh);
      }
    }
    this.A = nA; this.nA = A;
    this.H = nH; this.nH = H;
    this.steps += 1;
  };

  Sheet.prototype.time = function () { return this.steps * this.dt; };

  // A seeded random ripple of 1% about the even state (mulberry32 and Box-Muller).
  function noisyStart(p, n, seed) {
    var t = seed >>> 0, a = steady(p)[0], out = new Float64Array(n * n);
    function rand() {
      t = (t + 0x6D2B79F5) >>> 0;
      var x = Math.imul(t ^ (t >>> 15), 1 | t);
      x = (x + Math.imul(x ^ (x >>> 7), 61 | x)) ^ x;
      return ((x ^ (x >>> 14)) >>> 0) / 4294967296;
    }
    for (var i = 0; i < n * n; i++) {
      var g = Math.sqrt(-2 * Math.log(1 - rand())) * Math.cos(2 * Math.PI * rand());
      out[i] = a * (1 + 0.01 * g);
    }
    return out;
  }

  var GM = { BASE: BASE, params: params, steady: steady, jacobian: jacobian,
             threshold: threshold, growth: growth, spacing: spacing, Sheet: Sheet,
             noisyStart: noisyStart };
  if (typeof module !== "undefined" && module.exports) module.exports = GM;
  else root.GM = GM;
})(this);
