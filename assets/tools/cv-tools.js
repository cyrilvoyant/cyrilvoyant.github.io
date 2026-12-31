/* Interactive tools of cyrilvoyant.github.io (L6, 23 October 2026). No dependency, no data sent anywhere.
   Each function reproduces a reference code and is checked against values that code produced: /tools/js-tests.html.
     bedLQ, bedLQL        LQL-Equiv-web, lqlequiv.model._lql_dose_term (one fraction a day, before proliferation)
     thyroidTg            CTD_SIMU_RAI, Demonstrateur98f.m / Demonstrateur666f.m (RAIR-Sim demonstrators)
     nice                 nice-metrics, nice_metrics.m
     blendLS              cyclostationary-forecasting-matlab, predict_P_BLEND_LS.m
     scv, forecastability solar-variability-scv, scv.m and forecastability.m
   Widgets: <div class="cvt" data-tool="lql|thyroid|nice|blend|scv"></div>, mounted on load. */
(function () {
  "use strict";
  var CVT = {};

  // ---------------------------------------------------------------- radiobiology: BED under LQ and LQL
  CVT.bedLQ = function (n, d, ab) { return n * d * (1 + d / ab); };
  CVT.bedLQL = function (n, d, ab, dt, g) {      // Astrahan's linear tail above the transition dose dt; g = gamma/alpha
    return n * (d >= dt ? dt * (1 + dt / ab) + g * (d - dt) : d * (1 + d / ab));
  };

  // ---------------------------------------------------------------- thyroid: A, N, Tg over successive RAI sessions
  // dA/dt = -a ln2 A ; dN/dt = N (ln2/Td - r0 A) ; dTg/dt = lambda N - ke Tg   (time in months)
  // A and N have closed forms within a session; Tg is integrated with RK4 (step h months).
  CVT.thyroidTg = function (o) {
    var Td = o.Td, n = o.sessions, lag = o.lag, D = o.activity, tEnd = o.tEnd || 80, h = o.h || 0.002;
    var r0 = 0.00407, a = 0.0169, lam = 3.86e-9, ke = 0.319, k = a * Math.LN2;
    var N0 = 1.12e9, Tg0 = 100, A0 = 0, out = [], grid = o.grid || null;
    function Aof(A, t) { return A * Math.exp(-k * t); }
    function Nof(Ni, Ai, t) { return Ni * Math.exp(t * Math.LN2 / Td - r0 * Ai * (1 - Math.exp(-k * t)) / k); }
    var tAbs = 0;
    for (var i = 1; i <= n; i++) {
      var Ai = D + A0, Ni = N0, tg = Tg0, len = (i === n) ? tEnd - (i - 1) * lag : lag, steps = Math.round(len / h), hh = len / steps;
      var f = function (t, y) { return lam * Nof(Ni, Ai, t) - ke * y; };
      out.push([tAbs, tg]);
      for (var s = 0; s < steps; s++) {
        var t = s * hh;
        var k1 = f(t, tg), k2 = f(t + hh / 2, tg + hh * k1 / 2), k3 = f(t + hh / 2, tg + hh * k2 / 2), k4 = f(t + hh, tg + hh * k3);
        tg += hh * (k1 + 2 * k2 + 2 * k3 + k4) / 6;
        out.push([tAbs + t + hh, tg]);
      }
      if (i < n) { N0 = Nof(Ni, Ai, lag); A0 = Aof(Ai, lag); Tg0 = tg; tAbs += lag; }
    }
    if (!grid) return out;
    return grid.map(function (g) {           // value at each requested time (first point at or after g)
      for (var j = 0; j < out.length; j++) if (out[j][0] >= g - 1e-9) return out[j][1];
      return out[out.length - 1][1];
    });
  };

  // ---------------------------------------------------------------- NICE^k against a reference forecast
  CVT.nice = function (y, yhat, yref, w) {
    w = w || [1 / 3, 1 / 3, 1 / 3];
    if (!yref) { yref = [NaN].concat(y.slice(0, -1)); }
    var e = [], r = [];
    for (var i = 0; i < y.length; i++) {
      if (isFinite(y[i]) && isFinite(yhat[i]) && isFinite(yref[i])) { e.push(y[i] - yhat[i]); r.push(y[i] - yref[i]); }
    }
    var m = { n: e.length };
    for (var k = 1; k <= 3; k++) {
      var se = 0, sr = 0;
      for (var j = 0; j < e.length; j++) { se += Math.pow(Math.abs(e[j]), k); sr += Math.pow(Math.abs(r[j]), k); }
      m["E" + k + "_model"] = Math.pow(se / e.length, 1 / k);
      m["E" + k + "_ref"] = Math.pow(sr / r.length, 1 / k);
      m["NICE" + k] = m["E" + k + "_model"] / m["E" + k + "_ref"];
    }
    m.NICE_Sigma = w[0] * m.NICE1 + w[1] * m.NICE2 + w[2] * m.NICE3;
    return m;
  };

  // ---------------------------------------------------------------- BLEND, one least-squares weight per phase
  // x_hat(t+h) = (1 - lambda) x(t+h-T) + lambda x(t), lambda clipped to [0,1], fitted on the whole series (1-based phases)
  CVT.blendLS = function (x, T, h) {
    var N = x.length, num = new Array(T).fill(0), den = new Array(T).fill(0), lam = new Array(T).fill(0);
    for (var t = T + 1; t <= N - h; t++) {                 // 1-based origins, as in the MATLAB code
      var ph = (t - 1) % T, y = x[t + h - 1], r = x[t - 1], c = x[t + h - T - 1];
      num[ph] += (y - c) * (r - c); den[ph] += (r - c) * (r - c);
    }
    for (var p = 0; p < T; p++) lam[p] = den[p] > 0 ? Math.max(0, Math.min(1, num[p] / den[p])) : 0;
    var pred = [], obs = [], se = 0;
    for (t = T + 1; t <= N - h; t++) {
      var l = lam[(t - 1) % T], v = (1 - l) * x[t + h - T - 1] + l * x[t - 1];
      pred.push(v); obs.push(x[t + h - 1]); se += Math.pow(x[t + h - 1] - v, 2);
    }
    return { lambda: lam, pred: pred, obs: obs, rmse: Math.sqrt(se / pred.length) };
  };

  // ---------------------------------------------------------------- sCV and forecastability F
  CVT.scv = function (I, Ic, d) {
    d = (d === undefined) ? 0.2 : d;
    var s2 = 0, c2 = 0, n = 0;
    for (var i = 0; i < I.length; i++) if (isFinite(I[i]) && isFinite(Ic[i])) { s2 += Math.pow(I[i] - Ic[i], 2); c2 += Ic[i] * Ic[i]; n++; }
    return Math.SQRT2 / Math.abs(d - 1) * Math.sqrt(s2 / n) / Math.sqrt(c2 / n);
  };
  function pearson(a, b, tiny) {
    if (a.length < 3) return NaN;
    var ma = 0, mb = 0, i;
    for (i = 0; i < a.length; i++) { ma += a[i]; mb += b[i]; }
    ma /= a.length; mb /= b.length;
    var sab = 0, saa = 0, sbb = 0;
    for (i = 0; i < a.length; i++) { sab += (a[i] - ma) * (b[i] - mb); saa += (a[i] - ma) * (a[i] - ma); sbb += (b[i] - mb) * (b[i] - mb); }
    var den = Math.sqrt(saa * sbb);
    return den === 0 || Math.sqrt(Math.min(saa, sbb) / a.length) <= tiny ? NaN : sab / den;
  }
  CVT.forecastability = function (I, Ic, T, n, d) {
    var s = CVT.scv(I, Ic, d), e = I.map(function (v, i) { return v - Ic[i]; });
    if (s === 0) return { F: 1, scv: 0, rho_max: NaN, lag: NaN };
    var best = -1, lagBest = NaN, top = 0;
    for (var k = 0; k < e.length; k++) if (isFinite(e[k])) top = Math.max(top, Math.abs(I[k]), Math.abs(Ic[k]));
    for (var L = n; L <= Math.floor(T / 2); L++) {
      var a = [], b = [];
      for (var i = 0; i + L < e.length; i++) if (isFinite(e[i]) && isFinite(e[i + L])) { a.push(e[i]); b.push(e[i + L]); }
      var r = Math.abs(pearson(a, b, 1e-12 * top));
      if (isFinite(r) && r > best) { best = r; lagBest = L; }
    }
    return { F: 1 + s * (best - 1), scv: s, rho_max: best, lag: lagBest };
  };

  // ---------------------------------------------------------------- small helpers for the widgets
  function el(tag, attrs, html) {
    var e = document.createElement(tag);
    for (var k in (attrs || {})) e.setAttribute(k, attrs[k]);
    if (html !== undefined) e.innerHTML = html;
    return e;
  }
  function fmt(v, p) { return (isFinite(v) ? v.toFixed(p === undefined ? 3 : p).replace(/^-(0(?:\.0*)?)$/, "$1") : "n/a"); }
  /* Pasted data: one row per time step, `count` numbers per row. Blank lines at both ends and a first row of titles are left out.
     Any other row that cannot be read stops the reading: dropping it would shift every value after it. One long line is read as a list (count = 1).
     second: words that name the second column; if the titles put it first, the two columns are swapped.
     Returns { rows: [[...], ...], titles: number of the row of titles, or 0 } or { rows: [], stop: why, line: its number, word: what is written there, n: how many values }. */
  function readSteps(text, count, second) {
    var NONE = /^(?:na|n\/a|nan|null|none|inf|infinity|undefined|-+)?$/i, SHORT = /^"?[+\-\u2212]?[1-9]\d{0,2},\d{3}"?$/;
    function bare(t) { return t.trim().replace(/^"(.*)"$/, "$1").trim(); }
    // a title is a word: not a missing value, not a damaged number (12x), not a spreadsheet error (#N/A)
    function isTitle(t) { t = bare(t); return isNaN(value(t)) && !NONE.test(t) && !/^[+\-\u2212]?[.,]?\d|^#\S*[!?\/]/.test(t); }
    function value(t) {                 // decimal point or comma; spaces only between groups of three digits
      t = bare(t).replace(/^\u2212/, "-");
      return /^[+-]?(?:\d{1,3}(?:\s\d{3})+|\d+)?(?:[.,]\d*)?(?:e[+-]?\d+)?$/i.test(t) && /^[+-]?[.,]?\d/.test(t) ? parseFloat(t.replace(/\s/g, "").replace(",", ".")) : NaN;
    }
    function stop(why, line, word, n) { return { rows: [], stop: why, line: line, word: String(word || "").slice(0, 24), n: n, want: count, list: list }; }
    function cells(t) { return sep ? t.split(sep) : t.trim().split(/\s+/); }
    function any(q) { return L.some(function (t, k) { return k >= first && q.test(t.trim()); }); }
    var L = String(text).replace(/^\ufeff/, "").split(/\r\n|\r|\n/), a = 0, b = L.length, first = 0, list = false, out = [], commas = 0, shorts = 0, unsure = null, i, j;
    while (a < b && !L[a].trim()) a++;
    while (b > a && !L[b - 1].trim()) b--;
    L = L.slice(a, b);
    var sep = L.some(function (t) { return /\t/.test(t); }) ? "\t" : L.some(function (t) { return /;/.test(t); }) ? ";" : "";
    if (count === 1 && L.length === 1 && cells(L[0]).length > 2) {
      L = cells(L[0]); list = true; a = 0; sep = "\n";
      while (L.length > 1 && !L[L.length - 1].trim()) L.pop();
    }
    var titles = L.length > 1 && /[a-z\u00e0-\u00ff\u0370-\u03ff]/i.test(L[0]) ? L[0].split(sep || /[,\s]+/).filter(function (w) { return w.trim(); }) : [];
    if (titles.length && titles.every(isTitle)) first = 1;
    if (!sep && count === 2 && any(/,/) && !any(/[^\s,]\s+[^\s,]/)) {        // 450.5,400.2 is clear; 450,400 may also be one decimal number
      if (!any(/\./) && !any(/,\s/) && !(first && /,/.test(L[0]))) return stop("comma", a + first + 1, L[first].trim());
      sep = ",";
    }
    for (i = first; i < L.length; i++) {
      var line = a + i + 1, q = cells(L[i]), v = [];
      if (!L[i].trim()) return stop("blank", line);
      while (q.length > count && !q[q.length - 1].trim()) q.pop();
      if (q.length !== count) return stop("columns", line, "", q.length);
      if (!sep && count === 2 && /^[+\-\u2212]?\d{1,3}$/.test(q[0]) && /^\d{3},\d+$/.test(q[1])) return stop("comma", line, L[i].trim());
      for (j = 0; j < count; j++) {
        var w = q[j].trim(), x = value(w);
        if (NONE.test(bare(w))) return stop("missing", line);
        if (!isFinite(x)) return stop("number", line, w);
        if (w.indexOf(",") >= 0) { commas++; if (SHORT.test(w)) { shorts++; unsure = unsure || stop("thousand", line, w); } }   // 1,234: decimal comma or thousands?
        v.push(x);
      }
      out.push(v);
    }
    if (shorts && shorts === commas) return unsure;
    titles = first ? cells(L[0]) : [];
    var swap = !!second && titles.length === 2 && second.test(titles[0]) && !second.test(titles[1]);
    if (swap) out.forEach(function (r) { r.reverse(); });
    return { rows: out, swapped: swap, titles: first ? a + 1 : 0, list: list, want: count };
  }
  function firstRow(r, en) {              // said after the number of rows read: the first one was taken for titles
    return !r.titles ? "" : " (" + (r.list ? en ? "value " : "valeur " : en ? "row " : "ligne ") + r.titles + (en ? ": title" : " : titre") + (r.want > 1 ? "s" : "") + ")";
  }
  function whyStopped(r, en) {
    var at = (r.list ? en ? "Value " : "Valeur " : en ? "Row " : "Ligne ") + r.line, w = en ? "“" + r.word + "”" : "« " + r.word + " »", c = en ? ": " : " : ";
    if (r.stop === "comma") return at + c + w + (en ? " can be read in two ways. Separate the columns with a semicolon. Nothing was computed." : " peut se lire de deux façons. Séparez les colonnes par un point-virgule. Rien n’a été calculé.");
    if (r.stop === "thousand") return at + c + w + (en ? " may be a decimal number or thousands. Write thousands without a comma, or decimals with a point. Nothing was computed."
      : " peut être un nombre à virgule ou un millier. Écrivez les milliers sans virgule, ou les décimales avec un point. Rien n’a été calculé.");
    return at + (r.stop === "blank" ? en ? " is empty." : " vide."
      : r.stop === "columns" ? c + r.n + (en ? " value" : " valeur") + (r.n > 1 ? "s" : "") + (en ? " instead of " : " au lieu de ") + r.want + "."
        : r.stop === "missing" ? c + (en ? "a value is missing." : "valeur manquante.") : c + w + (en ? " is not a number." : " n’est pas un nombre.")) +
      (en ? " Nothing was computed: each time step needs a complete row, otherwise everything after it is shifted." : " Rien n’a été calculé : il faut une ligne complète par pas de temps, sinon toute la suite est décalée.");
  }
  var FORECAST = /pr[ée]v|forecast|predict|\bfc\b/i, CLEARSKY = /clair|clear|csky|(?:^|[^a-z])cs(?:$|[^a-z])/i;   // names of the second column of NICE, of sCV
  // Says why nothing was computed (msg), or how many rows were read. Charts of the former series turn pale until the data can be read.
  function refuse(box, msg, read) {
    var en = document.documentElement.lang !== "fr", old = box.querySelector(".cvt-2x2"), n = read.rows.length, near = box.querySelector(".cvt-read");
    if (old) old.style.opacity = msg ? ".3" : "";
    if (msg) box.querySelector(".cvt-out").textContent = msg + (old ? en ? " The pale charts are the previous ones." : " Les graphiques en pâle sont les précédents." : "");
    if (near) near.textContent = msg ? msg : n + (en ? " rows read" : " lignes lues") + (read.swapped ? en ? ", columns put in the right order from their titles" : ", colonnes remises dans l’ordre d’après leurs titres" : firstRow(read, en)) + ".";
    return !!msg;
  }
  function slider(label, id, min, max, step, val, unit) {
    return '<label class="cvt-row" for="' + id + '"><span>' + label + '</span><input type="range" id="' + id + '" min="' + min + '" max="' + max +
      '" step="' + step + '" value="' + val + '"><output for="' + id + '" id="' + id + '-o">' + val + '</output> ' + (unit || "") + "</label>";
  }
  function num(label, id, val, step) {
    return '<label class="cvt-num" for="' + id + '"><span>' + label + '</span><input type="number" id="' + id + '" value="' + val + '" step="' + (step || "any") + '"></label>';
  }
  function niceStep(span) {             // 1, 2 or 5 times a power of ten, about 4 steps over the span
    var raw = span / 4, p = Math.pow(10, Math.floor(Math.log10(raw))), m = raw / p;
    return (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * p;
  }
  // top of an axis: 5 % above the largest value (1.05 times this value goes below it when every value is negative)
  function above(v) { var hi = Math.max.apply(null, v), d = hi - Math.min.apply(null, v); return hi > 0 ? hi * 1.05 : d > 0 ? hi + 0.05 * d : hi + 1; }
  // decimals of errors written side by side, in the unit of the data: base, more when the smallest is below 1 (0.063 MW must not read 0.1)
  function places(list, base) { var top = Math.max.apply(null, list), v = list.filter(function (e) { return e > 1e-9 * top; }), low = Math.min.apply(null, v); return v.length && low < 1 ? Math.min(12, base - Math.floor(Math.log10(low))) : base; }
  // Keep the usual precision unless rounding would erase a small score or turn it into a tie.
  function scoreText(v, digits, write, limit) {
    var a = Math.abs(v);
    if (!isFinite(v)) return write(v, digits);
    if (a < 1e-12) return write(0, digits);                              // rounding noise is not a score
    if (limit && Math.abs(v - limit) <= 1e-9 * limit) return write(limit, digits);
    var gap = limit ? Math.abs(limit - v) : Infinity;
    if (a < Math.pow(10, -digits)) {
      if (a < 1e-7) return v.toExponential(2).replace(".", write(1.5, 1).charAt(1));
      digits = Math.max(digits, 2 - Math.floor(Math.log10(a)));
    }
    if (gap < 0.5 * Math.pow(10, -digits) || (limit && +v.toFixed(digits) === limit)) {
      digits = Math.max(digits, Math.ceil(-Math.log10(gap)));
    }
    return write(v, digits);
  }
  function mark(v, step) {
    if (Math.abs(v) < 1e-6 * step) return 0;
    // The tick spacing decides the precision, even on a large offset.
    var digits = 1 + Math.floor(Math.log10(Math.abs(v))) - Math.floor(Math.log10(step) + 1e-9);
    return +v.toPrecision(Math.min(17, Math.max(6, digits)));
  }
  // the gap to the clear sky never changes, but for the rounding of its decimals: it has no memory to measure
  function steady(I, C) { var lo = Infinity, hi = -Infinity, top = 0; for (var i = 0; i < I.length; i++) { var e = I[i] - C[i]; if (e < lo) lo = e; if (e > hi) hi = e; top = Math.max(top, Math.abs(I[i]), Math.abs(C[i])); } return hi - lo <= 1e-12 * top; }
  function lineChart(series, opt) {     // series: [{pts:[[x,y]], color, label, dash}]
    var W = 640, H = 300, L = 70, R = 14, Tm = 14, B = 42, xs = [], ys = [];
    series.forEach(function (s) { s.pts.forEach(function (p) { xs.push(p[0]); ys.push(p[1]); }); });
    var x0 = opt.xmin !== undefined ? opt.xmin : Math.min.apply(null, xs), x1 = opt.xmax !== undefined ? opt.xmax : Math.max.apply(null, xs);
    var y0 = opt.ymin !== undefined ? opt.ymin : Math.min(0, Math.min.apply(null, ys)), y1 = above(ys);
    if (opt.ymax !== undefined) y1 = opt.ymax;
    if (!(y1 - y0 > 1e-12)) y1 = y0 + 1;     // errors of 1e-14 are rounding: a plain axis
    var s0 = niceStep(y1 - y0), far = 0; for (var u = Math.ceil(y0 / s0) * s0; u <= y1 + 1e-9 * s0; u += s0) far = Math.max(far, String(mark(u, s0)).length); if (far > 5) L = 30 + 12 * far;   // room for long numbers
    function X(v) { return L + (v - x0) / (x1 - x0) * (W - L - R); }
    function Y(v) { return H - B - (Math.min(v, y1) - y0) / (y1 - y0) * (H - Tm - B); }
    var g = '<svg viewBox="0 0 ' + W + " " + H + '" class="cvt-chart" role="img" aria-label="' + (opt.aria || "") + '">';
    var sy = niceStep(y1 - y0), sx = niceStep(x1 - x0), v;
    for (v = Math.ceil(y0 / sy) * sy; v <= y1 + 1e-9 * sy; v += sy) {
      g += '<line x1="' + L + '" x2="' + (W - R) + '" y1="' + Y(v) + '" y2="' + Y(v) + '" class="grid"/>';
      g += '<text x="' + (L - 8) + '" y="' + (Y(v) + 4) + '" text-anchor="end">' + dc(mark(v, sy)) + "</text>";
    }
    for (v = Math.ceil(x0 / sx) * sx; v <= x1 + 1e-9 * sx; v += sx) {
      g += '<text x="' + X(v) + '" y="' + (H - B + 17) + '" text-anchor="middle">' + dc(mark(v, sx)) + "</text>";
    }
    g += '<line x1="' + L + '" x2="' + (W - R) + '" y1="' + (H - B) + '" y2="' + (H - B) + '" stroke="#9fb0c0"/>';
    g += '<text x="' + Math.min((L + W - R) / 2, 348) + '" y="' + (H - 6) + '" text-anchor="middle" class="ax">' + opt.xlabel + "</text>";
    g += '<text transform="translate(14 ' + ((Tm + H - B) / 2) + ') rotate(-90)" text-anchor="middle" class="ax">' + opt.ylabel + "</text>";
    series.forEach(function (s) {
      if (s.marker) { g += '<circle cx="' + X(s.pts[0][0]) + '" cy="' + Y(s.pts[0][1]) + '" r="5" fill="' + s.color + '"/>'; return; }
      var d = s.pts.map(function (p, j) { return (j ? "L" : "M") + X(p[0]).toFixed(1) + " " + Y(p[1]).toFixed(1); }).join(" ");
      g += '<path d="' + d + '" fill="none" stroke="' + s.color + '" stroke-width="2"' + (s.dash ? ' stroke-dasharray="' + (s.dash === "dotted" ? "2 4" : "5 4") + '"' : "") + "/>";
    });
    g += "</svg>";
    var leg = '<p class="cvt-legend">' + series.filter(function (s) { return s.label; }).map(function (s) {
      var swatch = s.marker ? "width:8px;height:8px;border-radius:50%;background:" + s.color
        : s.dash ? "height:0;background:none;border-top:2px " + (s.dash === "dotted" ? "dotted " : "dashed ") + s.color
        : "background:" + s.color;
      return '<span><i aria-hidden="true" style="' + swatch + '"></i>' + s.label + "</span>"; }).join("") + "</p>";
    return leg + g;
  }
  var FR = document.documentElement.lang === "fr";                         // the page is in English or in French
  function dc(s) { return FR ? String(s).replace(".", ",") : String(s); }   // decimal comma in French
  var TESTS = FR ? '<p class="cvt-note">Calcul vérifié face au code de référence : <a href="/tools/js-tests-fr.html">page de vérification</a>. Tout se passe dans votre navigateur ; rien n’est envoyé.</p>'
    : '<p class="cvt-note">Checked against the reference code: <a href="/tools/js-tests.html">test page</a>. Everything runs in your browser; nothing is sent.</p>';

  // ---------------------------------------------------------------- widget: LQ / LQL dose slider
  function mountLQL(box) {
    function tr(f, e) { return FR ? f : e; }
    box.innerHTML = '<div class="cvt-grid">' + slider(tr("Dose par fraction d", "Dose per fraction d"), "lq-d", 0.5, 25, 0.1, 15, "Gy") + slider(tr("Nombre de fractions n", "Number of fractions n"), "lq-n", 1, 40, 1, 1) +
      '</div><div class="cvt-grid">' + num("α/β (Gy)", "lq-ab", 3.9) + num(tr("Dose de transition d<sub>T</sub> (Gy)", "Transition dose d<sub>T</sub> (Gy)"), "lq-dt", 7.8) + num(tr("γ/α (pente, sans unité)", "γ/α (dimensionless tail slope)"), "lq-g", 5) +
      '</div><p class="cvt-hint">' + tr("Valeurs de départ : rectum dans LQL-Equiv (α/β = 3,9 Gy, d<sub>T</sub> = 7,8 Gy, γ/α = 5). BED avant prolifération, une fraction par jour.", "Defaults: rectum in LQL-Equiv (α/β = 3.9 Gy, d<sub>T</sub> = 7.8 Gy, γ/α = 5). BED before proliferation, one fraction a day.") + '</p>' +
      '<div class="cvt-out" aria-live="polite"></div><div class="cvt-plot"></div>' + TESTS;
    function upd() {
      var d = +box.querySelector("#lq-d").value, n = +box.querySelector("#lq-n").value, ab = +box.querySelector("#lq-ab").value,
          dt = +box.querySelector("#lq-dt").value, g = +box.querySelector("#lq-g").value;
      box.querySelector("#lq-d-o").textContent = dc(d.toFixed(1)); box.querySelector("#lq-n-o").textContent = n;
      var lq = CVT.bedLQ(n, d, ab), lql = CVT.bedLQL(n, d, ab, dt, g);
      box.querySelector(".cvt-out").innerHTML = "<p><strong>" + n + " × " + dc(d.toFixed(1)) + tr(" Gy</strong> : BED<sub>LQ</sub> = <strong>", " Gy</strong>: BED<sub>LQ</sub> = <strong>") + dc(fmt(lq, 1)) +
        " Gy</strong>, BED<sub>LQL</sub> = <strong>" + dc(fmt(lql, 1)) + " Gy</strong>" + (d > dt ? tr(" (LQ donne une valeur plus haute de ", " (LQ overestimates by ") + fmt(100 * (lq / lql - 1), 0) + tr(" %)", "%)") : tr(" (identiques sous d<sub>T</sub>)", " (identical below d<sub>T</sub>)")) + ".</p>";
      var a = [], b = [];
      for (var x = 0.5; x <= 25.001; x += 0.25) { a.push([x, CVT.bedLQ(n, x, ab)]); b.push([x, CVT.bedLQL(n, x, ab, dt, g)]); }
      box.querySelector(".cvt-plot").innerHTML = lineChart([{ pts: a, color: "#b4513a", label: "LQ" }, { pts: b, color: "#07569a", label: "LQL" },
        { pts: [[d, lql]], color: "#07569a", marker: true }], { xlabel: tr("dose par fraction (Gy)", "dose per fraction (Gy)"), ylabel: "BED (Gy)", xmin: 0, xmax: 25, aria: tr("BED selon la dose par fraction, modèles LQ et LQL", "BED against dose per fraction, LQ and LQL") });
    }
    box.addEventListener("input", upd); upd();
  }

  // ---------------------------------------------------------------- widget: thyroid protocol explorer
  function mountThyroid(box) {
    var fr = document.documentElement.lang === "fr";
    function tr(f, e) { return fr ? f : e; }
    function local(v, digits) { var s = fmt(v, digits); return fr ? s.replace(".", ",") : s; }
    box.innerHTML = '<div class="cvt-grid"><label class="cvt-row" for="th-p"><span>' + tr("Profil du patient", "Patient profile") + '</span><select id="th-p"><option value="9.8">' +
      tr("réfractaire (T<sub>d</sub> = 9,8 mois)", "refractory (T<sub>d</sub> = 9.8 months)") + '</option>' +
      '<option value="66.6">' + tr("répondeur (T<sub>d</sub> = 66,6 mois)", "responding (T<sub>d</sub> = 66.6 months)") + '</option></select></label>' + slider(tr("Séances", "Sessions"), "th-n", 1, 8, 1, 4) +
      slider(tr("Mois entre les séances", "Months between sessions"), "th-l", 1, 8, 1, 3) + slider(tr("Activité par séance", "Activity per session"), "th-a", 1, 8, 0.1, 3.7, "GBq") +
      '</div><div class="cvt-out" aria-live="polite"></div><div class="cvt-plot"></div>' +
      '<p class="cvt-hint">' + tr("Paramètres des démonstrateurs publics RAIR-Sim (Fusella Giuntini et al.). Sorties du modèle pour deux archétypes, et non prédictions pour un patient.",
        "Parameters of the public RAIR-Sim demonstrators (Fusella Giuntini et al.). Model outputs for two archetypes, not predictions for a patient.") + '</p>' +
      (fr ? '<p class="cvt-note">Comparé au code de référence : <a href="/tools/js-tests.html">cas de vérification</a>. Le calcul se fait dans votre navigateur ; aucune donnée n’est envoyée.</p>' : TESTS);
    function upd() {
      var Td = +box.querySelector("#th-p").value, n = +box.querySelector("#th-n").value, l = +box.querySelector("#th-l").value, A = +box.querySelector("#th-a").value;
      box.querySelector("#th-n-o").textContent = n; box.querySelector("#th-l-o").textContent = l; box.querySelector("#th-a-o").textContent = local(A, 1);
      var pts = CVT.thyroidTg({ Td: Td, sessions: n, lag: l, activity: A, h: 0.01 }), last = pts[pts.length - 1][1];
      var peak = Math.max.apply(null, pts.map(function (p) { return p[1]; }));
      box.querySelector(".cvt-out").innerHTML = "<p>" + tr("Thyroglobuline après 80 mois : ", "Thyroglobulin after 80 months: ") + "<strong>" + local(last, 1) + " ng/mL</strong> " +
        tr("(départ à 100 ng/mL, comme dans les simulations de l’article). ", "(start 100 ng/mL, as in the article's simulations). ") +
        (Td < 30 ? tr("Profil réfractaire de l’article (27,5 % des 40 patients classés : 11 réfractaires, 29 répondeurs ; cohorte de 50) : la thyroglobuline diminue d’abord, puis remonte si le protocole n’est pas intensifié.",
                      "Refractory profile of the article (27.5% of the 40 classified patients: 11 refractory, 29 responders; cohort of 50): thyroglobulin first decreases, then rises again unless the protocol is intensified.")
                 : tr("Profil répondeur de l’article (72,5 % des 40 patients classés : 29 répondeurs et 11 réfractaires ; cohorte de 50) : la thyroglobuline diminue progressivement ; l’objectif est l’activité efficace minimale.",
                      "Responding profile of the article (72.5% of the 40 classified patients: 29 responders, 11 refractory; cohort of 50): thyroglobulin decreases progressively; the aim is the minimal effective activity.")) + "</p>";
      var thin = pts.filter(function (p, i) { return i % 20 === 0; });
      box.querySelector(".cvt-plot").innerHTML = lineChart([{ pts: thin, color: "#b4513a", label: "Tg (ng/mL)" }],
        { xlabel: tr("mois", "months"), ylabel: tr("thyroglobuline (ng/mL)", "thyroglobulin (ng/mL)"), xmin: 0, xmax: 80, ymin: 0, ymax: Math.max(110, peak * 1.05), aria: tr("Thyroglobuline sur 80 mois", "Thyroglobulin over 80 months") });
    }
    box.addEventListener("input", upd); upd();
  }

  // ---------------------------------------------------------------- data widgets (NICE, BLEND, sCV/F): demo data or pasted columns
  function demo() {                  // 20 synthetic days, hourly: clear sky, cloudy signal, a forecast (deterministic generator)
    var T = 24, N = 20 * T, s = 7, cs = [], x = [], f = [];
    function rnd() { s = (s * 16807) % 2147483647; return s / 2147483647; }
    var c = 1;
    for (var t = 1; t <= N; t++) {
      var k = Math.max(0, 1000 * Math.sin(2 * Math.PI * t / T)); c = 0.8 * c + 0.2 * (0.25 + 0.85 * rnd());
      cs.push(+k.toFixed(1)); x.push(+(k * Math.min(1, c)).toFixed(1));
    }
    for (t = 0; t < N; t++) f.push(+Math.max(0, 0.6 * (t ? x[t - 1] : x[0]) + 0.4 * cs[t] * 0.8).toFixed(1));
    return { T: T, cs: cs, x: x, f: f };
  }
  function dataBox(id, cols, hint) {
    var d = demo(), rows = d.x.map(function (v, i) { return cols.map(function (c) { return d[c][i]; }).join("\t"); }).join("\n");
    return '<label class="cvt-data" for="' + id + '"><span>' + hint + '</span><textarea id="' + id + '" rows="6" spellcheck="false">' + rows + '</textarea></label><p class="cvt-hint cvt-read"></p>';
  }
  function mountNICE(box) {
    var fr = document.documentElement.lang === "fr";
    var local = function (v, digits) { var s = fmt(v, digits); return fr ? s.replace(".", ",") : s; };
    var nv = function (v) { return isFinite(v) && v > 1 + 1e-9 ? "&gt; 1" : scoreText(v, 3, local, 1); };
    var tests = fr
      ? '<p class="cvt-note">Comparé au code de référence : <a href="/tools/js-tests.html">cas de vérification</a>. Le calcul se fait dans votre navigateur ; aucune donnée n’est envoyée.</p>'
      : TESTS;
    box.innerHTML = dataBox("ni-d", ["x", "f"], fr
      ? "Deux colonnes : observation y(t), prévision émise n pas plus tôt pour cette date cible. Démonstration chargée (n = 1) ; vous pouvez coller vos données."
      : "Two columns: observation y(t), forecast of y(t) issued n steps earlier (one row per time step). Demo data loaded (n = 1); paste your own.") +
      '<div class="cvt-grid">' + num(fr ? "Horizon de prévision n (pas)" : "Forecast horizon n (steps)", "ni-n", 1, 1) + "</div>" +
      (fr
        ? '<p class="cvt-hint">La référence est la persistance simple : l’observation n pas plus tôt, ŷ(t) = y(t − nΔt). Modèle et référence sont évalués aux mêmes dates cibles.</p>'
        : '<p class="cvt-hint">The reference is always simple persistence: the observation n steps earlier, ŷ(t) = y(t − nΔt) (Eqs. 2 and 11 of the article).</p>') +
      '<div class="cvt-out" aria-live="polite"></div>' + tests;
    var ta = box.querySelector("#ni-d"), demoText = ta.value, demoLag = 1;
    function demoFor(n) {          // demo forecast issued n steps ahead: it may only use observations up to t - n
      var d = demo();
      return d.x.map(function (v, t) { return v + "\t" + (+Math.max(0, 0.6 * d.x[Math.max(0, t - n)] + 0.32 * d.cs[t]).toFixed(1)); }).join("\n");
    }
    function upd() {
      var lag = Math.max(1, Math.round(+box.querySelector("#ni-n").value || 1));
      if (ta.value === demoText && lag !== demoLag) { demoText = ta.value = demoFor(lag); demoLag = lag; }
      var read = readSteps(ta.value, 2, FORECAST), rows = read.rows, y = rows.map(function (r) { return r[0]; }), f = rows.map(function (r) { return r[1]; });
      var ref = y.map(function (v, i) { return i >= lag ? y[i - lag] : NaN; });
      if (refuse(box, read.stop ? whyStopped(read, document.documentElement.lang !== "fr") : y.length < lag + 3 ? (fr ? "Il faut au moins n + 3 lignes." : "Paste at least n + 3 rows.") : "", read)) return;
      var m = CVT.nice(y, f, ref), dE = places([m.E1_model, m.E2_model, m.E3_model, m.E1_ref, m.E2_ref, m.E3_ref], 2);
      box.querySelector(".cvt-out").innerHTML = '<table class="cvt-table"><tr><th></th><th>k = 1 (MAE)</th><th>k = 2 (RMSE)</th><th>k = 3</th></tr>' +
        "<tr><th>" + (fr ? "Erreur du modèle" : "model error") + " E<sub>k</sub></th><td>" + local(m.E1_model, dE) + "</td><td>" + local(m.E2_model, dE) + "</td><td>" + local(m.E3_model, dE) + "</td></tr>" +
        "<tr><th>" + (fr ? "Erreur de persistance simple" : "simple persistence error") + "</th><td>" + local(m.E1_ref, dE) + "</td><td>" + local(m.E2_ref, dE) + "</td><td>" + local(m.E3_ref, dE) + "</td></tr>" +
        "<tr><th>NICE<sup>k</sup></th><td>" + nv(m.NICE1) + "</td><td>" + nv(m.NICE2) + "</td><td>" + nv(m.NICE3) + "</td></tr></table>" +
        (fr
          ? "<p>NICE<sup>Σ</sup> = <strong>" + nv(m.NICE_Sigma) + "</strong> sur " + m.n + " observations (poids égaux). " +
            (!isFinite(m.NICE_Sigma)
              ? "Rapport indéfini : vérifiez que l’erreur de persistance n’est pas nulle et que les séries ont les mêmes dates cibles."
              : m.NICE_Sigma <= 1
                ? "Échelle utile : 0 = prévision parfaite, 1 = persistance simple. Ici, l’erreur du modèle vaut " + nv(m.NICE_Sigma) + " fois celle de la persistance."
                : "Hors de l’échelle utile 0–1 : ce modèle fait plus d’erreur que la persistance simple.") + "</p>"
          : "<p>NICE<sup>Σ</sup> = <strong>" + nv(m.NICE_Sigma) + "</strong> on " + m.n + " samples (equal weights). " +
            (!isFinite(m.NICE_Sigma) ? "Undefined ratio: check that the reference error is nonzero and that valid data share the same target dates." : m.NICE_Sigma <= 1 ? "Reference points: 0 = perfect forecast, 1 = simple persistence; ratios can exceed 1. Here the error of the model is " + nv(m.NICE_Sigma) + " times that of persistence."
              : "Above 1, the forecast is worse than simple persistence: as the article notes, such a model is of questionable use. Check that the forecast column is aligned with the horizon n.") + "</p>");
    }
    box.addEventListener("input", upd); upd();
  }
  function layoutStyle() {            // sticky control bar and 2×2 charts, injected once (BLEND explorer)
    if (document.getElementById("cvt-layout")) return;
    var st = document.createElement("style"); st.id = "cvt-layout";
    st.textContent = ".cvt-sticky{position:sticky;top:0;z-index:5;background:rgba(255,255,255,.95);-webkit-backdrop-filter:blur(4px);backdrop-filter:blur(4px);border:1px solid #d8e0e8;border-radius:10px;padding:8px 12px;margin:8px 0;box-shadow:0 2px 8px rgba(23,37,54,.06)}" +
      ".cvt-sticky{width:min(1280px,calc(100vw - 32px));margin-left:calc(50% - min(640px,calc(50vw - 16px)));box-sizing:border-box}.cvt-sticky .cvt-grid{margin:0;display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:4px 16px}.cvt-sticky .cvt-hint{margin:4px 0 0}.cvt-datadet{margin:6px 0}.cvt-datadet summary{cursor:pointer;font-weight:600}" +
      '[data-tool="blend"] .cvt-sticky{top:calc(var(--xs-h,0px) + 52px);z-index:12}' +
      ".cvt-2x2{display:grid;grid-template-columns:1fr 1fr;gap:12px;width:min(1280px,calc(100vw - 32px));position:relative;left:50%;transform:translateX(-50%)}" +
      ".cvt-cell{border:1px solid #d8e0e8;border-radius:10px;padding:10px;background:#fff;min-width:0}.cvt-cell h3{margin:0 0 4px;font-size:1rem}" +
      "@media (max-width:900px){.cvt-2x2{grid-template-columns:1fr;width:auto;left:0;transform:none}.cvt-sticky{width:auto;margin-left:0}.cvt-sticky .cvt-grid{grid-template-columns:repeat(2,minmax(0,1fr))}}" +
      '@media (max-width:600px){[data-tool="blend"] .cvt-sticky{padding:6px 8px}' +
      '[data-tool="blend"] .cvt-sticky .cvt-grid{gap:4px 10px}' +
      '[data-tool="blend"] .cvt-sticky :is(.cvt-num,.cvt-row){font-size:.83rem;line-height:1.2}' +
      '[data-tool="blend"] .cvt-sticky .cvt-row{grid-template-columns:minmax(0,1fr) auto;gap:2px 4px}' +
      '[data-tool="blend"] .cvt-sticky .cvt-row output{min-width:0}' +
      '[data-tool="blend"] .cvt-sticky .cvt-num input{width:3.8em;min-width:0}' +
      '[data-tool="blend"] .bl-real{font-size:.8rem;line-height:1.2;padding:5px 9px}}';
    document.head.appendChild(st);
  }
  function mountBLEND(box) {
    layoutStyle();
    var fr = document.documentElement.lang === "fr";
    function tr(f, e) { return fr ? f : e; }
    function local(v, digits) { var s = fmt(v, digits); return fr ? s.replace(".", ",") : s; }
    var tests = fr
      ? '<p class="cvt-note">Comparé au code de référence : <a href="/tools/js-tests.html">cas de vérification</a>. Calcul local dans le navigateur.</p>'
      : TESTS;
    box.innerHTML = '<details class="cvt-datadet"><summary>' + tr("Données : démo, PV réel ou les vôtres", "Data: demo, real PV or your own") + '</summary>' +
      dataBox("bl-d", ["x"], tr("Une colonne : signal régulièrement échantillonné (une ligne par pas de temps). Exemple horaire chargé ; vous pouvez coller vos données.", "One column: the signal, regularly sampled (one row per time step). Demo data loaded (hourly); paste your own.")) + "</details>" +
      '<div class="cvt-sticky"><div class="cvt-grid">' + num(tr("Période T (pas)", "Period T (steps)"), "bl-T", 24, 1) +
      slider(tr("Horizon h (pas)", "Horizon h (steps)"), "bl-h", 1, 24, 1, 1, "") +
      slider(tr("Fenêtre affichée (période)", "Window shown (period)"), "bl-w", 1, 30, 1, 1, "") +
      slider(tr("Départ dans le cycle", "Start within the cycle"), "bl-ph", 1, 24, 1, 1, "") +
      slider(tr("Votre λ", "Your λ"), "bl-l", 0, 1, 0.01, 0.5, "") + "</div>" +
      '<p class="cvt-hint"><button type="button" class="cvt-btn bl-real">' + tr("Charger les données PV de Palaiseau", "Load Palaiseau PV data") + '</button> <span class="bl-src"></span></p></div>' +
      '<div class="cvt-out" aria-live="polite"></div><div class="cvt-2x2">' +
      '<div class="cvt-cell"><h3>' + tr("1. Trois périodes entières, de nuit à nuit", "1. Three whole periods, night to night") + '</h3><p class="cvt-hint">' +
      tr("Le mélange manuel utilise votre λ pour toute la fenêtre. BLEND garde son poids ajusté séparément à chaque position du cycle.",
         "The manual forecast uses your λ throughout the window. BLEND keeps its own fitted weight for each position in the cycle.") +
      '</p><div class="cvt-plot bl-p1"></div></div>' +
      '<div class="cvt-cell"><h3>' + tr("2. Réglez λ vous-même", "2. Set λ yourself") + '</h3><p class="cvt-hint">' +
      tr("Pour chaque cible, on mélange la mesure prise une période avant cette cible et la dernière mesure connue au départ. λ est le poids de cette dernière mesure. L’erreur quadratique moyenne est une parabole en λ ; la RMSE affichée a le même minimum. λ = 0 donne la persistance cyclique, λ = 1 la persistance, et BLEND prend le minimum des moindres carrés dans [0, 1].",
         "For each target, blend the observation one period before the target with the latest observation available at the start. λ is the weight of that latest observation. Its mean squared error is a parabola in λ; the RMSE shown is its square root and has the same minimum. λ = 0 is cyclic persistence, λ = 1 is persistence, and BLEND takes the least-squares minimum within [0, 1].") + '</p>' +
      '<div class="cvt-out bl-o2" aria-live="polite"></div><div class="cvt-plot bl-p2"></div></div>' +
      '<div class="cvt-cell"><h3>' + tr("Le poids de BLEND selon le départ", "BLEND weight by forecast start") + '</h3><p class="cvt-hint">' +
      tr("Le départ est l’instant de la dernière mesure connue. La position 1 est le premier pas du cycle. Dans les données de Palaiseau, c’est minuit UTC : la position 5 correspond à 02 h 00. La cible est h pas après le départ.",
         "A forecast starts at the latest known observation. Position 1 is the first step in the cycle. In the Palaiseau data that is midnight UTC, so position 5 is 02:00 UTC. The target is h steps after the start.") +
      '</p><div class="cvt-plot bl-p3"></div></div>' +
      '<div class="cvt-cell"><h3>' + tr("3. Ce que le mélange apporte, horizon par horizon", "3. What blending adds, horizon by horizon") + '</h3><div class="cvt-plot bl-p4"></div><div class="cvt-out bl-o4"></div></div></div>' +
      '<p class="cvt-hint">' + tr("Poids ajustés sur toute la série : diagnostic sur les données d’ajustement, comme dans le code de référence par défaut. Pour évaluer une prévision, ajustez sur une période d’entraînement et testez sur une autre période.",
        "Weights fitted on the whole series (an in-sample diagnostic, as the default of the reference code); to evaluate, fit on a training period and test on the rest.") + '</p>' + tests;
    var lastKey = "", real = null;
    function errs(x, T, h) {                // RMSE of persistence, cyclic persistence and BLEND on the same targets
      var b = CVT.blendLS(x, T, h), sp = 0, sc = 0, so = 0, k = 0;
      for (var t = T + 1; t <= x.length - h; t++, k++) { sp += Math.pow(x[t + h - 1] - x[t - 1], 2); sc += Math.pow(x[t + h - 1] - x[t + h - T - 1], 2); so += x[t + h - 1]; }
      return { b: b, p: Math.sqrt(sp / k), c: Math.sqrt(sc / k), m: so / k };   // m: mean of the targets, nRMSE = RMSE / m
    }
    function nightStart(x, T) {             // middle of the longest low stretch of the mean profile, so that the window shows whole days
      var prof = new Array(T).fill(0), cnt = new Array(T).fill(0), i, q;
      for (i = 0; i < x.length; i++) { prof[i % T] += x[i]; cnt[i % T]++; }
      for (q = 0; q < T; q++) prof[q] /= cnt[q];
      var mx = Math.max.apply(null, prof), lo = prof.map(function (v) { return v <= 0.02 * mx; }), bestLen = 0, bestMid = prof.indexOf(Math.min.apply(null, prof));
      for (q = 0; q < T; q++) {
        if (!lo[q] || lo[(q + T - 1) % T]) continue;
        var n = 0; while (n < T && lo[(q + n) % T]) n++;
        if (n > bestLen) { bestLen = n; bestMid = (q + Math.floor(n / 2)) % T; }
      }
      return bestMid;
    }
    function upd() {
      var read = readSteps(box.querySelector("#bl-d").value, 1), x = read.rows.map(function (r) { return r[0]; }), T = Math.round(+box.querySelector("#bl-T").value), hEl = box.querySelector("#bl-h");
      hEl.max = Math.max(1, T); var h = +hEl.value; box.querySelector("#bl-h-o").textContent = h;
      if (refuse(box, read.stop ? whyStopped(read, document.documentElement.lang !== "fr") : !(T >= 2) || x.length < 3 * T || h > T ? tr("Il faut au moins trois périodes de données et h ≤ T.", "Need at least three periods of data and h ≤ T.") : "", read)) return;
      var e = errs(x, T, h), best = Math.min(e.p, e.c), gain = best > 0 && e.m > 0 ? (best - e.b.rmse) / e.m : NaN, dE = places([e.b.rmse, e.p, e.c], 1);
      box.querySelector(".cvt-out").innerHTML = "<p>" + tr("RMSE sur les mêmes cibles", "RMSE on the same targets") + tr(" : ", ": ") + "BLEND <strong>" + local(e.b.rmse, dE) + "</strong> · " + tr("persistance", "persistence") + " " + local(e.p, dE) +
        " · " + tr("persistance cyclique", "cyclic persistence") + " " + local(e.c, dE) + ".</p>" + (h === T
        ? "<p>" + tr("À h = T, les deux persistances donnent la même prévision pour chaque cible. Modifier λ ne change alors aucune prévision.",
          "At h = T, both persistence forecasts coincide at every target. Changing λ has no effect on the forecasts.") + "</p>"
        : isFinite(gain) ? "<p>" + tr("nRMSE (RMSE divisée par la moyenne des cibles, sans unité)", "nRMSE (RMSE divided by the mean of the targets, no unit)") + tr(" : ", ": ") + "BLEND <strong>" + scoreText(e.b.rmse / e.m, 3, local) + "</strong>, " + tr("contre", "against") + " " + scoreText(best / e.m, 3, local) + " " +
        (e.p < e.c ? tr("pour la persistance, la meilleure des deux à cet horizon", "for persistence, the better of the two at this horizon") : tr("pour la persistance cyclique, la meilleure des deux à cet horizon", "for cyclic persistence, the better of the two at this horizon")) + ". " + tr("Gain :", "Gain:") + " <strong>" + scoreText(gain, 3, local) + "</strong>.</p>" : "");
      // 1. the forecast itself over three whole periods, starting in the middle of the night
      var q0 = nightStart(x, T), k0 = ((q0 - T - h) % T + 2 * T) % T, nper = Math.max(1, Math.floor((e.b.pred.length - k0) / T) - 2), wEl = box.querySelector("#bl-w");
      wEl.max = nper; if (+wEl.value > nper) wEl.value = nper;
      var w = +wEl.value; box.querySelector("#bl-w-o").textContent = w;
      var lu = +box.querySelector("#bl-l").value;
      var i0 = k0 + (w - 1) * T, P = [], C = [], B = [], O = [], M = [];
      for (var k = i0; k < Math.min(e.b.pred.length, i0 + 3 * T + 1); k++) {
        var t = T + 1 + k, s = (k - i0) / T;
        var latest = x[t - 1], previousCycle = x[t + h - T - 1];
        O.push([s, x[t + h - 1]]);
        P.push([s, latest]); C.push([s, previousCycle]); B.push([s, e.b.pred[k]]);
        M.push([s, (1 - lu) * previousCycle + lu * latest]);
      }
      box.querySelector(".bl-p1").innerHTML = lineChart([
        { pts: O, color: "#172536", label: "observation" },
        { pts: M, color: "#7252a3", label: tr("mélange manuel", "manual forecast") + " (λ = " + local(lu, 2) + ")", dash: "dotted" },
        { pts: P, color: "#ad5200", label: tr("persistance (dernière valeur)", "persistence (last value)"), dash: true },
        { pts: C, color: "#8a96a3", label: tr("persistance cyclique (une période plus tôt)", "cyclic persistence (one period earlier)"), dash: true }, { pts: B, color: "#3c8d5a", label: "BLEND" }],
        { xlabel: tr("périodes dans la fenêtre (chaque graduation : milieu de la nuit)", "periods in the window (each tick: middle of the night)"), ylabel: "signal", xmin: 0, xmax: 3, aria: tr("Prévisions et observation sur trois périodes entières", "Forecasts and observation over three whole periods") });
      // 2. the parabola at one phase, with the reader's lambda and the least-squares one
      var phEl = box.querySelector("#bl-ph"), key = T + "|" + h + "|" + x.length + "|" + x[0];
      phEl.max = T;
      if (key !== lastKey) {                // new data, period or horizon: start at the phase where BLEND mixes most (lambda closest to 0.5)
        var bp = 0; e.b.lambda.forEach(function (l, p) { if (Math.abs(l - 0.5) < Math.abs(e.b.lambda[bp] - 0.5)) bp = p; });
        phEl.value = bp + 1; lastKey = key;
      }
      var p = +phEl.value - 1, ls = e.b.lambda[p], ys = [], rs = [], cs = [];
      box.querySelector("#bl-ph-o").textContent = p + 1; box.querySelector("#bl-l-o").textContent = local(lu, 2);
      for (t = T + 1; t <= x.length - h; t++) if ((t - 1) % T === p) { ys.push(x[t + h - 1]); rs.push(x[t - 1]); cs.push(x[t + h - T - 1]); }
      var big = ys.concat(cs, rs).reduce(function (m, v) { return Math.max(m, Math.abs(v)); }, 0);
      function E(l) { var s2 = 0; for (var i = 0; i < ys.length; i++) s2 += Math.pow(ys[i] - (1 - l) * cs[i] - l * rs[i], 2); var e2 = Math.sqrt(s2 / ys.length); return e2 > 1e-12 * big ? e2 : 0; }
      var par = []; for (var j = 0; j <= 50; j++) par.push([j / 50, E(j / 50)]);
      var dF = places([E(0), E(1), E(lu), E(ls)], 1);
      box.querySelector(".bl-o2").innerHTML = "<p>" + tr("Départ au pas", "Start at step") + " " + (p + 1) + " (" + ys.length + " " + tr("cibles) : ", "targets): ") + tr("persistance cyclique", "cyclic persistence") + " (λ = 0) " + local(E(0), dF) + " · " + tr("persistance", "persistence") + " (λ = 1) " + local(E(1), dF) +
        " · " + tr("votre λ", "your λ") + " = " + local(lu, 2) + tr(" : <strong>", ": <strong>") + local(E(lu), dF) + "</strong> · BLEND λ = " + local(ls, 2) + tr(" : <strong>", ": <strong>") + local(E(ls), dF) + "</strong>.</p>";
      box.querySelector(".bl-p2").innerHTML = lineChart([{ pts: par, color: "#3c8d5a", label: tr("RMSE de cette phase selon λ", "RMSE at this phase against λ") },
        { pts: [[lu, E(lu)]], color: "#7252a3", marker: true, label: tr("votre λ", "your λ") }, { pts: [[ls, E(ls)]], color: "#3c8d5a", marker: true, label: tr("λ de BLEND", "BLEND λ") }],
        { xlabel: tr("λ (0 = période précédente, 1 = dernière valeur)", "λ (0 = one period earlier, 1 = latest value)"), ylabel: "RMSE", xmin: 0, xmax: 1, ymin: 0.8 * E(ls), aria: tr("Erreur à une phase selon le poids du mélange", "Error at one phase against the blending weight") });
      box.querySelector(".bl-p3").innerHTML = lineChart([{ pts: e.b.lambda.map(function (l, i) { return [i + 1, l]; }), color: "#3c8d5a", label: tr("BLEND λ à chaque phase (point : phase ci-dessus)", "BLEND λ at every phase (the dot: the phase above)") },
        { pts: [[p + 1, ls]], color: "#3c8d5a", marker: true }],
        { xlabel: tr("pas de départ dans le cycle", "start step within the cycle"), ylabel: "λ", xmin: 1, xmax: T, ymin: 0, ymax: 1, aria: tr("Poids BLEND selon la phase", "BLEND weight by phase") });
      // 3. gain over the better persistence, for every horizon up to one period
      var G = [], cross = 0;
      for (var hh = 1; hh <= T; hh++) { var r = errs(x, T, hh), refError = Math.min(r.p, r.c); if (refError > 0 && r.m > 0) G.push([hh, (refError - r.b.rmse) / r.m]); if (!cross && r.c <= r.p) cross = hh; }
      var gainSeries = [{ pts: G, color: "#3c8d5a", label: tr("Gain de BLEND sur la meilleure persistance (différence de nRMSE)", "BLEND gain over the better persistence (difference of nRMSE)") }];
      if (isFinite(gain)) gainSeries.push({ pts: [[h, gain]], color: "#3c8d5a", marker: true });
      box.querySelector(".bl-p4").innerHTML = G.length ? lineChart(gainSeries,
        { xlabel: tr("horizon h (pas)", "horizon h (steps)"), ylabel: tr("gain (nRMSE)", "gain (nRMSE)"), xmin: 1, xmax: T, ymin: 0, aria: tr("Gain de BLEND selon l’horizon", "Gain of BLEND against horizon") }) : "<p>" + tr("Le gain n’est pas défini ici : l’erreur de référence est nulle, ou la moyenne du signal n’est pas positive. Lire les RMSE ci-dessus.", "The gain is not defined here: the reference error is zero, or the mean of the signal is not positive. Read the RMSE above.") + "</p>";
      box.querySelector(".bl-o4").innerHTML = "<p>" + (cross ? tr("Premier horizon où la persistance cyclique égale ou bat la persistance : h = ", "First horizon where cyclic persistence matches or beats persistence: h = ") + cross + tr(" pas. Ce résultat ne vaut pas nécessairement à tous les horizons suivants.", " steps. This need not hold at every later horizon.")
        : tr("La persistance a la RMSE la plus faible à chaque horizon testé.", "Persistence has lower RMSE at every tested horizon.")) + " " + tr("Le mélange est utile lorsque les deux références sont proches. Le gain calculé ici ne peut être négatif car les poids sont ajustés et évalués sur ces mêmes données.", "Blending matters most where neither wins clearly. Never negative here, since the weights are fitted on these same data.") + "</p>";
    }
    box.querySelector(".bl-real").addEventListener("click", function () {
      function load(j) {
        real = j; box.querySelector("#bl-d").value = j.x.join("\n"); box.querySelector("#bl-T").value = j.T; box.querySelector("#bl-h").value = 2;
        box.querySelector(".bl-src").innerHTML = tr("Puissance CA (W), depuis le ", "AC power (W), from ") + j.start_utc.slice(0, 10) + tr(" (UTC) ; phase 1 = 00 h 00, un pas = 30 min. <a href=\"https://doi.org/", ", UTC; phase 1 = 00:00, one step = 30 min. <a href=\"https://doi.org/") + j.doi + "\">PV_ELM_pred</a>, " + tr("exemple public.", "public example.");
        upd();
      }
      if (real) { load(real); return; }
      fetch("/assets/tools/blend-palaiseau.json").then(function (r) { return r.json(); }).then(load).catch(function () { box.querySelector(".bl-src").textContent = tr("Impossible de charger les données.", "The data could not be loaded."); });
    });
    box.addEventListener("input", upd); upd();
  }
  function mountSCV(box) {
    var fr = document.documentElement.lang === "fr";
    var fmtLocale = function (v) { var s = fmt(v); return fr ? s.replace(".", ",") : s; };
    var tests = fr
      ? '<p class="cvt-note">Vérifié par comparaison avec le code de référence : <a href="/tools/js-tests.html">cas de test</a>. Tout s’exécute dans votre navigateur ; aucune donnée n’est envoyée.</p>'
      : TESTS;
    box.innerHTML = dataBox("sc-d", ["x", "cs"], fr
      ? "Deux colonnes : irradiance mesurée puis irradiance de ciel clair (une ligne par pas de temps). Série d’exemple : 20 jours simulés, heure par heure, avec des nuages qui durent quelques heures. Vous pouvez coller vos données."
      : "Two columns: measured irradiance, clear-sky irradiance (one row per time step). Example series: 20 simulated days, hour by hour, with clouds that last a few hours. You can paste your own data.") +
      '<div class="cvt-grid">' + num(fr ? "Pas de temps par jour T" : "Steps per day T", "sc-T", 24, 1) + slider(fr ? "Horizon n" : "Horizon n", "sc-n", 1, 12, 1, 1, fr ? "pas" : "steps") + num(fr ? "Plancher diffus d (fraction de lumière restant sous un nuage épais)" : "Diffuse floor d (fraction of light left under thick cloud)", "sc-dd", 0.2, 0.05) + "</div>" +
      '<div class="cvt-out" aria-live="polite"></div>' + tests;
    function upd() {
      var read = readSteps(box.querySelector("#sc-d").value, 2, CLEARSKY), rows = read.rows, I = rows.map(function (r) { return r[0]; }), C = rows.map(function (r) { return r[1]; });
      var T = Math.round(+box.querySelector("#sc-T").value), n = +box.querySelector("#sc-n").value, d = +box.querySelector("#sc-dd").value;
      box.querySelector("#sc-n-o").textContent = n;
      if (refuse(box, read.stop ? whyStopped(read, document.documentElement.lang !== "fr") : I.length <= T / 2 + 2 || n > T / 2 || !(d >= 0 && d < 1) ? (fr ? "Il faut plus de lignes que T/2 + 2, un horizon n ≤ T/2 et une fraction diffuse 0 ≤ d < 1." : "Need more rows than T/2 + 2, n ≤ T/2 and 0 ≤ d < 1.") : "", read)) return;
      var r = CVT.forecastability(I, C, T, n, d);
      if (refuse(box, !isFinite(r.scv) ? (fr ? "sCV indéfini : le ciel clair est nul sur toutes les lignes." : "sCV is undefined: the clear sky is zero on every row.") : r.scv > 0 && (!(r.rho_max >= 0) || steady(I, C)) ? (fr ? "F indéfini : l’écart au ciel clair est constant sur les lignes comparées, il n’a pas d’autocorrélation. sCV = " : "F is undefined: the gap to the clear sky is constant on the rows compared, so it has no autocorrelation. sCV = ") + (fr ? fmtLocale(r.scv) : fmt(r.scv)) + "." : "", read)) return;
      if (r.scv === 0) { box.querySelector(".cvt-out").innerHTML = fr ? "<p>sCV = <strong>0</strong> · F = <strong>1</strong> : aucun écart au ciel clair, donc rien dont mesurer la mémoire.</p>" : "<p>sCV = <strong>0</strong> · F = <strong>1</strong>: no gap to the clear sky, so there is no memory to measure.</p>"; return; }
      box.querySelector(".cvt-out").innerHTML = fr
        ? "<p>sCV = <strong>" + fmtLocale(r.scv) + "</strong> (0 : ciel clair ; 1 : alternance aléatoire entre ciel clair et couvert) · " +
          "ρ<sub>max</sub> = " + fmtLocale(r.rho_max) + " au retard " + r.lag + " · F = <strong>" + fmtLocale(r.F) + "</strong> (plus F est élevé, plus cet horizon est prévisible selon l’indice).</p>"
        : "<p>sCV = <strong>" + fmt(r.scv) + "</strong> (0: clear sky; 1: a sky switching at random between clear and overcast) · " +
          "ρ<sub>max</sub> = " + fmt(r.rho_max) + " at lag " + r.lag + " · F = <strong>" + fmt(r.F) + "</strong> (higher: easier to forecast " + n + " step" + (n > 1 ? "s" : "") + " ahead).</p>";
    }
    box.addEventListener("input", upd); upd();
  }

  // ---------------------------------------------------------------- γ-index (Voyant, International Journal of Forecasting 2026, Eqs 1-2)
  // pred: forecast map at time index tp, array of ny rows of nx values; obs: array of nt observed maps (same grid), spacing dx (km), dt (min).
  // γ(x,y,t) = min over |x-x'|,|y-y'| ≤ 1.5 DTA and |t-t'| ≤ 1.5 TTA of sqrt(d²/DTA² + Δt²/TTA² + ΔI²/IDT²); GPR = share of γ ≤ 1 (Eq. 2).
  CVT.gamma = function (pred, obs, o) {
    var ny = pred.length, nx = pred[0].length, nt = obs.length, rs = Math.floor(1.5 * o.DTA / o.dx + 1e-9), rt = Math.floor(1.5 * o.TTA / o.dt + 1e-9);
    var map = [], sum = 0, pass = 0, max = -Infinity, n = 0, se = 0;
    for (var i = 0; i < ny; i++) {
      var row = [];
      for (var j = 0; j < nx; j++) {
        var p = pred[i][j], best = Infinity;
        for (var k = Math.max(0, o.tp - rt); k <= Math.min(nt - 1, o.tp + rt); k++) {
          var tt = Math.pow((k - o.tp) * o.dt / o.TTA, 2), F = obs[k];
          if (tt >= best * best) continue;
          for (var a = Math.max(0, i - rs); a <= Math.min(ny - 1, i + rs); a++) {
            var dyy = Math.pow((a - i) * o.dx / o.DTA, 2);
            for (var b = Math.max(0, j - rs); b <= Math.min(nx - 1, j + rs); b++) {
              var g2 = dyy + Math.pow((b - j) * o.dx / o.DTA, 2) + tt + Math.pow((p - F[a][b]) / o.IDT, 2);
              if (g2 < best * best) best = Math.sqrt(g2);
            }
          }
        }
        row.push(best); sum += best; n++; if (best <= 1) pass++; if (best > max) max = best;
        se += Math.pow(p - obs[o.tp][i][j], 2);
      }
      map.push(row);
    }
    return { map: map, mean: sum / n, max: max, gpr: 100 * pass / n, rmse: Math.sqrt(se / n) };
  };
  // the synthetic scene of the explorer and of the tests: clear sky I0 with one cloud (Gaussian dimming) moving east at speed v (km/min)
  CVT.cloudScene = function (o) {
    function frame(cx, cy, depth) {
      var F = [];
      for (var i = 0; i < o.n; i++) {
        var r = [];
        for (var j = 0; j < o.n; j++) {
          var d2 = Math.pow(j * o.dx - cx, 2) + Math.pow(i * o.dx - cy, 2);
          r.push(o.I0 - depth * Math.exp(-d2 / (2 * o.sigma * o.sigma)));
        }
        F.push(r);
      }
      return F;
    }
    var obs = [];
    for (var k = 0; k < o.nt; k++) obs.push(frame(o.cx + o.v * (k - o.tp) * o.dt, o.cy, o.depth));
    var pred = frame(o.cx + o.shift + o.v * (-o.lag), o.cy + (o.shiftY || 0), o.depth * o.scale);   // forecast: displaced (x along the motion, y across), late or early, deeper
    if (o.bias) pred = pred.map(function (r) { return r.map(function (v) { return v + o.bias; }); });
    return { obs: obs, pred: pred };
  };

  // ---------------------------------------------------------------- widget: γ-index explorer (one cloud, forecast displaced, late or biased)
  function mountGamma(box) {
    var fr = document.documentElement.lang === "fr";
    function tr(f, e) { return fr ? f : e; }
    function local(v, digits) { var s = fmt(v, digits); return fr ? s.replace(".", ",") : s; }
    box.innerHTML = '<p class="cvt-hint"><strong>' + tr("L’erreur de prévision", "The forecast error") + '</strong></p><div class="cvt-grid">' +
      slider(tr("Décalage du nuage vers le nord", "Cloud displaced north by (across its motion)"), "gm-s", 0, 6, 0.25, 2, "km") +
      slider(tr("Retard (+) ou avance (−)", "Forecast late (+) or early (−) by"), "gm-l", -30, 30, 5, 0, "min") +
      slider(tr("Biais d’intensité", "Intensity bias"), "gm-b", -80, 80, 5, 0, "W/m²") +
      '</div><p class="cvt-hint"><strong>' + tr("Les tolérances (équation 1)", "The tolerances (Eq. 1)") + '</strong></p><div class="cvt-grid">' +
      slider(tr("DTA (distance to agreement), espace", "DTA (distance to agreement), spatial"), "gm-dta", 0.5, 3, 0.5, 2, "km") +
      slider(tr("TTA (time to agreement), temps", "TTA (time to agreement), temporal"), "gm-tta", 5, 30, 5, 30, "min") +
      slider(tr("IDT (intensity difference threshold), intensité", "IDT (intensity difference threshold), intensity"), "gm-idt", 10, 100, 5, 50, "W/m²") +
      '</div><div class="btns"><button type="button" class="cvt-btn" id="gm-art">' + tr("Tolérances de l’article (2 km, 30 min, 50 W/m²)", "Tolerances of the article (2 km, 30 min, 50 W/m²)") + '</button>' +
      '<button type="button" class="cvt-btn" id="gm-play" aria-pressed="false">▶ ' + tr("Éloigner le nuage prévu", "Move the forecast cloud away") + '</button></div>' +
      '<div class="cvt-maps"><figure><canvas width="40" height="40" id="gm-obs"></canvas><figcaption>' + tr("Observation à l’instant t", "Observed at time t") + '</figcaption></figure>' +
      '<figure><canvas width="40" height="40" id="gm-pred"></canvas><figcaption>' + tr("Prévision pour l’instant t", "Forecast for time t") + '</figcaption></figure>' +
      '<figure><canvas width="40" height="40" id="gm-err"></canvas><figcaption>' + tr("Erreur ponctuelle |prévision − observation|", "Pointwise error |forecast − observed|") + '</figcaption></figure>' +
      '<figure><canvas width="40" height="40" id="gm-g"></canvas><figcaption>' + tr("Carte γ : vert γ ≤ 1, rouge γ &gt; 1", "γ map: green γ ≤ 1 (accepted), red γ &gt; 1") + '</figcaption></figure></div>' +
      '<div class="cvt-out" aria-live="polite"></div>' +
      '<p class="cvt-hint">' + tr(
        "Scène synthétique : ciel clair à 800 W/m², nuage atténuant l’irradiance de 500 W/m² et se déplaçant vers l’est à 12 km/h ; maille de 0,5 km sur 20 km, observations toutes les 5 min. γ suit l’équation (1) de l’article. Le GPR affiché est la part des pixels acceptés de cette carte 2D. Illustration pédagogique, pas un résultat de l’article. Le terme temporel suit l’article ; la fonction MATLAB archivée le traite différemment (voir la note sur les unités).",
        "Synthetic scene: clear sky 800 W/m², one cloud dimming by 500 W/m² and moving east at 12 km/h, grid of 0.5 km over 20 km, observed images every 5 min. γ follows Eq. (1) of the article; the displayed GPR is the share of accepted pixels on this 2D map. An illustration of the definition, not a result of the article. The temporal term follows the article; the archived MATLAB function treats it differently (see the note on units)."
      ) + '</p>' + (fr ? '<p class="cvt-note">Comparé au code de référence : <a href="/tools/js-tests.html">cas de vérification</a>.</p>' : TESTS);
    var timer = null, N = 40, DX = 0.5, DT = 5, NT = 19, TP = 9;
    function val(id) { return +box.querySelector("#" + id).value; }
    function paint(id, M, f) {
      var c = box.querySelector("#" + id), ctx = c.getContext("2d"), img = ctx.createImageData(N, N);
      for (var i = 0; i < N; i++) for (var j = 0; j < N; j++) { var k = (i * N + j) * 4, col = f(M[i][j]); img.data[k] = col[0]; img.data[k + 1] = col[1]; img.data[k + 2] = col[2]; img.data[k + 3] = 255; }
      ctx.putImageData(img, 0, 0);
    }
    function sky(v) { var t = Math.max(0, Math.min(1, (v - 250) / 600)); return [60 + 190 * t, 90 + 160 * t, 140 + 105 * t]; }
    function err(v) { var t = Math.min(1, v / 300); return [255 - 75 * t, 255 - 200 * t, 255 - 220 * t]; }
    function gcol(g) { if (g <= 1) { var t = g; return [220 - 160 * (1 - t), 240 - 60 * (1 - t), 220 - 140 * (1 - t)]; } var u = Math.min(1, (g - 1) / 2); return [235 - 40 * u, 150 - 110 * u, 130 - 100 * u]; }
    function upd() {
      var o = { n: N, nt: NT, tp: TP, dx: DX, dt: DT, I0: 800, depth: 500, sigma: 3, v: 0.2, cx: 7, cy: 10, shift: 0, shiftY: -val("gm-s"), lag: val("gm-l"), scale: 1, bias: val("gm-b"),
                DTA: val("gm-dta"), TTA: val("gm-tta"), IDT: val("gm-idt") };
      [["gm-s", 2], ["gm-l", 0], ["gm-b", 0], ["gm-dta", 1], ["gm-tta", 0], ["gm-idt", 0]].forEach(function (x) { box.querySelector("#" + x[0] + "-o").textContent = local(val(x[0]), x[1]); });
      var s = CVT.cloudScene(o), g = CVT.gamma(s.pred, s.obs, o), obs = s.obs[TP];
      var E = s.pred.map(function (r, i) { return r.map(function (v, j) { return Math.abs(v - obs[i][j]); }); }), bad = 0;
      E.forEach(function (r) { r.forEach(function (v) { if (v > o.IDT) bad++; }); });
      paint("gm-obs", obs, sky); paint("gm-pred", s.pred, sky); paint("gm-err", E, err); paint("gm-g", g.map, gcol);
      box.querySelector(".cvt-out").innerHTML = "<p>GPR = <strong>" + local(g.gpr, 1) + tr(" %", "%") + "</strong>" +
        tr(" des pixels acceptés", " of the pixels accepted") + " (γ ≤ 1) · γ̄ = " + local(g.mean, 2) + " · γ<sub>max</sub> = " + local(g.max, 2) +
        "</p><p>" + tr("Vue ponctuelle", "Pointwise view") + tr(" : ", ": ") + "RMSE = <strong>" + local(g.rmse, 0) + " W/m²</strong>, " +
        local(100 * bad / (N * N), 1) + tr(" % des pixels dépassent IDT. ", "% of the pixels differ by more than IDT. ") +
        (o.shiftY !== 0 && o.bias === 0 && o.lag === 0 ? tr("Un nuage décalé crée deux zones d’erreur ponctuelle. γ tient compte du déplacement dans les tolérances choisies.", "A displaced cloud creates two pointwise-error regions. γ accounts for that displacement within the chosen tolerances.") :
         o.lag !== 0 && o.shiftY === 0 ? tr("Un nuage en avance ou en retard est un déplacement temporel : TTA intervient dans son acceptation.", "A late or early cloud is a displacement in time: TTA contributes to its acceptance.") :
         o.bias !== 0 && o.shiftY === 0 && o.lag === 0 ? tr("Le biais d’intensité intervient dans IDT. La recherche de voisinage peut trouver une intensité plus proche : inspectez la carte.", "Intensity bias contributes through IDT. A spatial or temporal search can find a closer intensity; inspect the map.") :
         tr("Les erreurs se combinent dans une distance normalisée selon les tolérances retenues.", "Errors combine in a normalized distance under the selected tolerances.")) + "</p>";
    }
    box.querySelector("#gm-art").addEventListener("click", function () { box.querySelector("#gm-dta").value = 2; box.querySelector("#gm-tta").value = 30; box.querySelector("#gm-idt").value = 50; upd(); });
    box.querySelector("#gm-play").addEventListener("click", function () {
      var b = this;
      if (timer) { clearInterval(timer); timer = null; b.textContent = "▶ " + tr("Éloigner le nuage prévu", "Move the forecast cloud away"); b.setAttribute("aria-pressed", "false"); return; }
      b.textContent = "❚❚ " + tr("Arrêter", "Stop"); b.setAttribute("aria-pressed", "true");
      var s = box.querySelector("#gm-s"); s.value = 0; box.querySelector("#gm-l").value = 0; box.querySelector("#gm-b").value = 0;
      timer = setInterval(function () { var v = +s.value + 0.25; if (v > 6) { clearInterval(timer); timer = null; b.textContent = "▶ " + tr("Éloigner le nuage prévu", "Move the forecast cloud away"); b.setAttribute("aria-pressed", "false"); return; } s.value = v; upd(); }, 220);
    });
    box.addEventListener("input", upd); upd();
  }

  // ---------------------------------------------------------------- widget: ARTU coefficients (Voyant et al., Renewable Energy 2022)
  // The tables M(R) of the ARTU repository (K_alpha.zip), interpolated like MATLAB interp2 'linear': K[i][j], i = rho(h), j = rho(2h).
  CVT.artuLookup = function (tables, rh, r2h, R) {
    var T = tables.tables[String(R)], g = tables.grid, n = g.n - 1;
    if (!T || !(rh >= -1 && rh <= 1 && r2h >= -1 && r2h <= 1)) return { K: NaN, alpha: NaN };
    function bil(M) {
      var fi = (rh - g.start) / g.step, fj = (r2h - g.start) / g.step;
      var i = Math.min(Math.floor(fi + 1e-9), n - 1), j = Math.min(Math.floor(fj + 1e-9), n - 1), u = fi - i, v = fj - j;
      return (1 - u) * (1 - v) * M[i][j] + u * (1 - v) * M[i + 1][j] + (1 - u) * v * M[i][j + 1] + u * v * M[i + 1][j + 1];
    }
    var K = bil(T.K), a = bil(T.alpha);
    return { K: K, alpha: a, S: a + K, P: a * K };
  };
  function mountARTU(box) {
    box.innerHTML = '<p class="cvt-hint">Loading the coefficient tables of the ARTU repository…</p>';
    fetch("/assets/artu/artu-tables.json").then(function (r) { return r.json(); }).then(function (tab) { buildARTU(box, tab); })
      .catch(function () { box.innerHTML = '<p class="cvt-hint">The tables could not be loaded.</p>'; });
  }
  function buildARTU(box, tab) {
    var RS = ["0", "0.01", "0.05", "0.1"];
    box.innerHTML = '<div class="cvt-grid">' + slider("Autocorrelation at lag h, ρ(h)", "ar-1", -0.95, 0.95, 0.01, 0.4) +
      slider("Autocorrelation at lag 2h, ρ(2h)", "ar-2", -0.95, 0.95, 0.01, 0.3) + "</div>" +
      '<fieldset class="cvt-seg"><legend>Measurement quality R = σ<sub>v</sub>² / σ<sub>x</sub>² (noise variance over signal variance)</legend>' +
      RS.map(function (r) { return '<label><input type="radio" name="ar-R" value="' + r + '"' + (r === "0.05" ? " checked" : "") + "> " + r + (r === "0.05" ? " (article)" : "") + "</label>"; }).join("") +
      '<button type="button" class="cvt-btn" id="ar-play" aria-pressed="false">▶ Let R grow</button></fieldset>' +
      '<div class="cvt-artu"><div class="cvt-map"><div class="cvt-seg small" role="group" aria-label="Map shown">' +
      '<label><input type="radio" name="ar-m" value="K" checked> map of K</label><label><input type="radio" name="ar-m" value="alpha"> map of α</label></div>' +
      '<div class="cvt-mapbox"><canvas width="200" height="200" aria-hidden="true"></canvas><svg viewBox="0 0 200 200" class="cvt-over" role="img" aria-label="Coefficient map against rho(h) and rho(2h); click to choose a point"></svg></div>' +
      '<p class="cvt-scale"><span>−1</span><i></i><span>+1</span></p>' +
      '<p class="cvt-hint">Horizontal: ρ(h); vertical: ρ(2h). Click or drag on the map. Solid lines: ρ(h) = 0 and the parabola ρ(2h) = ρ(h)², which bound the four areas of K described in the article. ' +
      'Grey zone: ρ(2h) &lt; 2ρ(h)² − 1, out of reach for a stationary series (a general property of autocorrelations, not a result of the article).</p></div>' +
      '<div class="cvt-res"><div class="cvt-out" aria-live="polite"></div><div class="cvt-w"></div></div></div>' +
      '<p class="cvt-hint">Tables M(R) of the <a href="https://github.com/cyrilvoyant/ARTU">ARTU repository</a> (step 0.05), interpolated linearly as <code>K_alpha.m</code> does. ' +
      'Example of the article (h = 1, ρ(1) = 0.4, ρ(2) = 0.3, R = 0.05): α = 0.59, K = −0.25, forecast 0.34 y(t) + 0.15 y(t−1) + 0.51 ȳ.</p>' + TESTS;
    var cv = box.querySelector("canvas"), ctx = cv.getContext("2d"), svg = box.querySelector(".cvt-over"), mapKey = "", timer = null;
    function R() { return box.querySelector('input[name="ar-R"]:checked').value; }
    function which() { return box.querySelector('input[name="ar-m"]:checked').value; }
    function color(v) {                      // diverging: blue below 0, white at 0, terracotta above, clipped at +-1
      var t = Math.max(-1, Math.min(1, v)), a = Math.abs(t), c = t < 0 ? [7, 86, 154] : [180, 81, 58];
      return [255 + (c[0] - 255) * a, 255 + (c[1] - 255) * a, 255 + (c[2] - 255) * a];
    }
    function drawMap() {
      var key = R() + which();
      if (key === mapKey) return;
      mapKey = key;
      var img = ctx.createImageData(200, 200), M = which();
      for (var py = 0; py < 200; py++) for (var px = 0; px < 200; px++) {
        var r1 = -1 + 2 * (px + 0.5) / 200, r2 = 1 - 2 * (py + 0.5) / 200, k = (py * 200 + px) * 4;
        var v = CVT.artuLookup(tab, r1, r2, R())[M], c = color(v);
        if (r2 < 2 * r1 * r1 - 1) c = [c[0] * 0.55 + 205 * 0.45, c[1] * 0.55 + 210 * 0.45, c[2] * 0.55 + 216 * 0.45];
        img.data[k] = c[0]; img.data[k + 1] = c[1]; img.data[k + 2] = c[2]; img.data[k + 3] = 255;
      }
      ctx.putImageData(img, 0, 0);
    }
    function X(r) { return (r + 1) * 100; }
    function Y(r) { return (1 - r) * 100; }
    function upd() {
      var r1 = +box.querySelector("#ar-1").value, r2 = +box.querySelector("#ar-2").value, Rv = R();
      box.querySelector("#ar-1-o").textContent = r1.toFixed(2); box.querySelector("#ar-2-o").textContent = r2.toFixed(2);
      drawMap();
      var par = "", fea = "";
      for (var x = -1; x <= 1.0001; x += 0.02) { par += (par ? "L" : "M") + X(x).toFixed(1) + " " + Y(x * x).toFixed(1); fea += (fea ? "L" : "M") + X(x).toFixed(1) + " " + Y(2 * x * x - 1).toFixed(1); }
      svg.innerHTML = '<line x1="100" x2="100" y1="0" y2="200" stroke="#172536" stroke-width="1"/><path d="' + par + '" fill="none" stroke="#172536" stroke-width="1.2"/>' +
        '<path d="' + fea + '" fill="none" stroke="#6b7c8c" stroke-width="1" stroke-dasharray="3 3"/>' +
        '<circle cx="' + X(r1) + '" cy="' + Y(r2) + '" r="5" fill="#fff" stroke="#172536" stroke-width="2"/>';
      var c = CVT.artuLookup(tab, r1, r2, Rv), out = box.querySelector(".cvt-out");
      if (r2 < 2 * r1 * r1 - 1) {
        out.innerHTML = "<p>This pair of autocorrelations cannot come from a stationary series (ρ(2h) &lt; 2ρ(h)² − 1). Choose a point outside the grey zone.</p>";
        box.querySelector(".cvt-w").innerHTML = ""; return;
      }
      var wy = c.S, wl = -c.P, wm = 1 + c.P - c.S;
      out.innerHTML = "<p>R = <strong>" + Rv + "</strong>: α = <strong>" + fmt(c.alpha, 2) + "</strong>, K = <strong>" + fmt(c.K, 2) + "</strong>, so S = α + K = " + fmt(c.S, 2) + " and P = αK = " + fmt(c.P, 2) + ".</p>" +
        '<p class="cvt-eq">ŷ(t + h) = <strong>' + fmt(wy, 2) + "</strong> y(t) " + (wl < 0 ? "− " : "+ ") + "<strong>" + fmt(Math.abs(wl), 2) + "</strong> y(t − h) " + (wm < 0 ? "− " : "+ ") +
        "<strong>" + fmt(Math.abs(wm), 2) + "</strong> ȳ</p><p class=\"cvt-hint\">Only S and P enter the forecast, so K and α can exchange their roles (as at R = 0) without changing it. The three weights sum to 1.</p>";
      var bars = [["latest value y(t)", wy, "#07569a"], ["value h earlier y(t − h)", wl, "#3c8d5a"], ["training mean ȳ", wm, "#b4513a"]], g = '<svg viewBox="0 0 340 112" class="cvt-chart" role="img" aria-label="Weights of the ARTU forecast">';
      var Z = 170, U = 120;
      g += '<line x1="' + Z + '" x2="' + Z + '" y1="4" y2="108" stroke="#9fb0c0"/>';
      bars.forEach(function (b, k) {
        var w = Math.max(-1.35, Math.min(1.35, b[1])) * U, y = 10 + k * 34;
        g += '<rect x="' + (w < 0 ? Z + w : Z) + '" y="' + y + '" width="' + Math.abs(w) + '" height="16" fill="' + b[2] + '" rx="2"/>' +
          '<text x="' + (w < 0 ? Z + 6 : Z - 6) + '" y="' + (y + 12) + '" text-anchor="' + (w < 0 ? "start" : "end") + '">' + b[0] + "</text>" +
          '<text x="' + (w < 0 ? Z + w - 4 : Z + w + 4) + '" y="' + (y + 12) + '" text-anchor="' + (w < 0 ? "end" : "start") + '" class="ax">' + fmt(b[1], 2) + "</text>";
      });
      box.querySelector(".cvt-w").innerHTML = g + "</svg>";
    }
    function pick(e) {
      var r = svg.getBoundingClientRect(), p = e.touches ? e.touches[0] : e;
      var r1 = Math.max(-0.95, Math.min(0.95, -1 + 2 * (p.clientX - r.left) / r.width)), r2 = Math.max(-0.95, Math.min(0.95, 1 - 2 * (p.clientY - r.top) / r.height));
      box.querySelector("#ar-1").value = r1.toFixed(2); box.querySelector("#ar-2").value = r2.toFixed(2); upd();
    }
    var down = false;
    svg.addEventListener("pointerdown", function (e) { down = true; svg.setPointerCapture && svg.setPointerCapture(e.pointerId); pick(e); });
    svg.addEventListener("pointermove", function (e) { if (down) pick(e); });
    svg.addEventListener("pointerup", function () { down = false; });
    box.querySelector("#ar-play").addEventListener("click", function () {
      var b = this;
      if (timer) { clearInterval(timer); timer = null; b.textContent = "▶ Let R grow"; b.setAttribute("aria-pressed", "false"); return; }
      b.textContent = "❚❚ Stop"; b.setAttribute("aria-pressed", "true");
      function step() {
        var k = (RS.indexOf(R()) + 1) % RS.length;
        box.querySelector('input[name="ar-R"][value="' + RS[k] + '"]').checked = true; upd();
      }
      step(); timer = setInterval(step, 1400);
    });
    box.addEventListener("input", upd); box.addEventListener("change", upd); upd();
  }

  function stickyControls(box) {      // the first block of controls of every tool stays in view while scrolling (Cyril, 25/10)
    layoutStyle();
    if (box.querySelector(".cvt-sticky")) return;
    var g = box.querySelector(".cvt-grid");
    if (!g) {                          // tools that build their controls later (ARTU loads its tables first)
      if (window.MutationObserver && !box.dataset.waitSticky) {
        box.dataset.waitSticky = "1";
        var mo = new MutationObserver(function () { if (box.querySelector(".cvt-grid")) { mo.disconnect(); stickyControls(box); } });
        mo.observe(box, { childList: true, subtree: true });
      }
      return;
    }
    var w = document.createElement("div"); w.className = "cvt-sticky";
    g.parentNode.insertBefore(w, g); w.appendChild(g);
  }
  var MOUNT = { lql: mountLQL, thyroid: mountThyroid, nice: mountNICE, blend: mountBLEND, scv: mountSCV, artu: mountARTU, gamma: mountGamma };
  function init() {
    [].forEach.call(document.querySelectorAll(".cvt[data-tool]"), function (box) {
      var f = MOUNT[box.getAttribute("data-tool")];
      if (f && !box.dataset.ready) { box.dataset.ready = "1"; f(box); stickyControls(box); }
    });
  }
  CVT.readSteps = readSteps; CVT.whyStopped = whyStopped; CVT.firstRow = firstRow; CVT.FORECAST = FORECAST; CVT.CLEARSKY = CLEARSKY;
  window.CVT = CVT;
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init); else init();
})();
