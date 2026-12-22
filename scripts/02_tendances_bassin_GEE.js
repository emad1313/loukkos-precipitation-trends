/**********************************************************************
 * MONITORING V - Tendances des précipitations du bassin du Loukkos
 * (exutoire Larache), 1991-2020, CHIRPS v3 / ERA5-Land / TerraClimate.
 *
 * PHASE 3 - TESTS DE TENDANCE DANS GEE (JavaScript, sans Python).
 * Lit l'asset 'climat' créé par la phase 1 du script
 * Loukkos_BV_precipitations_GEE.js (MODE = 'calcul'). Il n'y a donc RIEN
 * à recalculer : ce script ne fait que lire 360 lignes.
 *
 * Calculs : Mann-Kendall (S, Z, p bilatérale, tau), pente de Sen avec IC 95 %,
 * correction d'autocorrélation de Hamed et Rao (annuel et mensuel), MK
 * saisonnier de Hirsch (12 mois), correction de Benjamini-Hochberg sur les
 * 36 tests mensuels, MK sur deux sous-périodes (COUPURE).
 *
 * Sortie : Console (tableaux + graphiques) et CSV dans Mon Drive.
 * Seule la section 0 est à modifier.
 **********************************************************************/

// ====================================================================
// 0. PARAMÈTRES
// ====================================================================

var ASSET_CLIMAT = 'projects/ee-emadbouyzillan1/assets/TP_loukkos_bv_climat';
var Y0 = 1991, Y1 = 2019;     // années hydrologiques 1991-92 à 2019-20 (septembre-août)
var COUPURE = 2005;           // sous-périodes : 1991-2004 puis 2005-2019 (même valeur dans tout le chapitre)
var ALPHA = 0.05;
var EXPORT_FOLDER = 'Monitoring_Loukkos_BV';   // dossier Drive à créer avant

var KEYS = ['p_chirps', 'p_era5', 'p_terra'];
var LAB = {p_chirps: 'CHIRPS v3', p_era5: 'ERA5-Land', p_terra: 'TerraClimate'};
var MOIS = ['Jan', 'Fév', 'Mar', 'Avr', 'Mai', 'Juin', 'Juil', 'Août', 'Sep', 'Oct', 'Nov', 'Déc'];
var ORDRE_HYDRO = [9, 10, 11, 12, 1, 2, 3, 4, 5, 6, 7, 8];

// ====================================================================
// OUTILS STATISTIQUES (JavaScript côté client : séries courtes, 29 ou 30 valeurs)
// ====================================================================

function normCdf(z) {   // loi normale centrée réduite (Abramowitz et Stegun 7.1.26)
  var t = 1 / (1 + 0.3275911 * Math.abs(z) / Math.SQRT2);
  var y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t
    - 0.284496736) * t + 0.254829592) * t * Math.exp(-z * z / 2);
  return z >= 0 ? 0.5 * (1 + y) : 0.5 * (1 - y);
}
function median(a) {
  var s = a.slice().sort(function (p, q) { return p - q; }), n = s.length;
  return n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2;
}
function mean(a) { return a.reduce(function (s, v) { return s + v; }, 0) / a.length; }
function sd(a) {
  var m = mean(a);
  return Math.sqrt(a.reduce(function (s, v) { return s + (v - m) * (v - m); }, 0) / (a.length - 1));
}
function tieCounts(x) {
  var c = {};
  x.forEach(function (v) { c[v] = (c[v] || 0) + 1; });
  return Object.keys(c).map(function (k) { return c[k]; });
}
function varS(x) {
  var n = x.length, v = n * (n - 1) * (2 * n + 5);
  tieCounts(x).forEach(function (k) { v -= k * (k - 1) * (2 * k + 5); });
  return v / 18;
}
function pairSlopes(x) {
  var out = [];
  for (var i = 0; i < x.length - 1; i++)
    for (var j = i + 1; j < x.length; j++) out.push((x[j] - x[i]) / (j - i));
  return out;
}
function sen(x) {   // pente de Sen et IC à 95 % (Sen, 1968)
  var sl = pairSlopes(x).sort(function (p, q) { return p - q; }), N = sl.length;
  var C = 1.959964 * Math.sqrt(varS(x));
  var lo = Math.max(Math.floor((N - C) / 2), 0), hi = Math.min(Math.ceil((N + C) / 2), N - 1);
  return {sen: median(sl), lo: sl[lo], hi: sl[hi]};
}
function ranks(x) {   // rangs moyens
  var idx = x.map(function (v, i) { return i; }).sort(function (a, b) { return x[a] - x[b]; });
  var r = new Array(x.length), i = 0;
  while (i < idx.length) {
    var j = i;
    while (j + 1 < idx.length && x[idx[j + 1]] === x[idx[i]]) j++;
    for (var k = i; k <= j; k++) r[idx[k]] = (i + j) / 2 + 1;
    i = j + 1;
  }
  return r;
}
function hamedRaoFactor(x) {   // facteur n/n* (Hamed et Rao, 1998), borné à 1
  var n = x.length, b = median(pairSlopes(x));
  var r = ranks(x.map(function (v, i) { return v - b * i; }));
  var m = mean(r); r = r.map(function (v) { return v - m; });
  var den = r.reduce(function (s, v) { return s + v * v; }, 0), lim = 1.959964 / Math.sqrt(n), s = 0;
  for (var k = 1; k < n - 1; k++) {
    var num = 0;
    for (var i = 0; i < n - k; i++) num += r[i] * r[i + k];
    var rho = num / den;
    if (Math.abs(rho) > lim) s += (n - k) * (n - k - 1) * (n - k - 2) * rho;
  }
  return Math.max(1, 1 + 2 / (n * (n - 1) * (n - 2)) * s);
}
function mk(x, hr) {   // Mann-Kendall bilatéral
  var n = x.length, S = 0;
  for (var i = 0; i < n - 1; i++)
    for (var j = i + 1; j < n; j++) S += Math.sign(x[j] - x[i]);
  var v = varS(x) * (hr ? hamedRaoFactor(x) : 1);
  var z = S === 0 ? 0 : (S - Math.sign(S)) / Math.sqrt(v);
  return {S: S, Z: z, p: 2 * (1 - normCdf(Math.abs(z))), tau: S / (n * (n - 1) / 2)};
}
function acf1(x) {
  var m = mean(x), num = 0, den = 0;
  for (var i = 0; i < x.length; i++) {
    den += (x[i] - m) * (x[i] - m);
    if (i < x.length - 1) num += (x[i] - m) * (x[i + 1] - m);
  }
  return num / den;
}
function benjaminiHochberg(p) {
  var n = p.length, o = p.map(function (v, i) { return i; })
    .sort(function (a, b) { return p[a] - p[b]; }), q = new Array(n), prev = 1;
  for (var r = n; r >= 1; r--) { prev = Math.min(prev, p[o[r - 1]] * n / r); q[o[r - 1]] = prev; }
  return q;
}
function rd(v, d) { return Math.round(v * Math.pow(10, d)) / Math.pow(10, d); }


// ====================================================================
// ANALYSE (JavaScript pur : testable hors GEE)
// ====================================================================

function analyse(rows) {
  var out = {annuel: [], mensuel: [], saison: [], sous: [], series: []};

  // --- Années hydrologiques complètes (12 mois) ---
  var hys = [];
  for (var y = Y0; y <= Y1; y++) hys.push(y);
  var annualRows = [];
  hys.forEach(function (y) {
    var sub = rows.filter(function (r) { return r.hy === y; });
    var o = {hy: y, annee: y + '-' + String(y + 1).slice(2), n: sub.length};
    KEYS.forEach(function (k) {
      var v = sub.map(function (r) { return r[k]; });
      var ok = v.length === 12 && v.every(function (a) { return a !== null && a !== undefined; });
      o[k] = ok ? v.reduce(function (s, a) { return s + a; }, 0) : null;
    });
    annualRows.push(o);
  });
  annualRows = annualRows.filter(function (o) {
    return KEYS.every(function (k) { return o[k] !== null; });
  });
  out.series = annualRows;

  // --- Annuel ---
  KEYS.forEach(function (k) {
    var x = annualRows.map(function (o) { return o[k]; });
    var t = mk(x, false), h = mk(x, true), s = sen(x);
    var imin = x.indexOf(Math.min.apply(null, x)), imax = x.indexOf(Math.max.apply(null, x));
    out.annuel.push({Produit: LAB[k], n: x.length, Moyenne_mm: rd(mean(x), 1),
      CV_pct: rd(100 * sd(x) / mean(x), 1), Annee_seche: annualRows[imin].annee,
      Annee_humide: annualRows[imax].annee, tau: rd(t.tau, 3), Z: rd(t.Z, 3),
      p_MK: rd(t.p, 3), ACF1: rd(acf1(x), 3), Facteur_HR: rd(hamedRaoFactor(x), 3),
      p_MK_HR: rd(h.p, 3), Sen_mm_an: rd(s.sen, 2), IC95_bas: rd(s.lo, 2),
      IC95_haut: rd(s.hi, 2), Significatif: h.p < ALPHA ? 'oui' : 'non'});
  });

  // --- Mensuel : 12 mois x 3 produits, calendrier 1991-2020 (30 valeurs par mois) ---
  var pvals = [], idx = [];
  var mensuel = [];
  KEYS.forEach(function (k) {
    ORDRE_HYDRO.forEach(function (m) {
      var sub = rows.filter(function (r) { return r.month === m; })
        .sort(function (a, b) { return a.t - b.t; });
      var x = sub.map(function (r) { return r[k]; });
      var t = mk(x, false), h = mk(x, true), s = sen(x);
      mensuel.push({Produit: LAB[k], Mois: MOIS[m - 1], n: x.length, Moyenne_mm: rd(mean(x), 1),
        tau: rd(t.tau, 3), p_MK: rd(t.p, 3), p_MK_HR: rd(h.p, 3), Sen_mm_an: rd(s.sen, 2),
        IC95_bas: rd(s.lo, 2), IC95_haut: rd(s.hi, 2), _p: h.p});
    });
  });
  var q = benjaminiHochberg(mensuel.map(function (r) { return r._p; }));
  mensuel.forEach(function (r, i) {
    r.q_BH = rd(q[i], 3);
    r.Significatif = r._p < ALPHA ? 'oui' : 'non';
    delete r._p;
  });
  out.mensuel = mensuel;

  // --- MK saisonnier (Hirsch et al., 1982) : somme des S mensuels ---
  KEYS.forEach(function (k) {
    var S = 0, V = 0;
    for (var m = 1; m <= 12; m++) {
      var x = rows.filter(function (r) { return r.month === m; })
        .sort(function (a, b) { return a.t - b.t; }).map(function (r) { return r[k]; });
      var r1 = mk(x, false);
      S += r1.S; V += varS(x);
    }
    var z = S === 0 ? 0 : (S - Math.sign(S)) / Math.sqrt(V);
    out.saison.push({Produit: LAB[k], S: S, Z: rd(z, 3), p: rd(2 * (1 - normCdf(Math.abs(z))), 3),
      Significatif: 2 * (1 - normCdf(Math.abs(z))) < ALPHA ? 'oui' : 'non'});
  });

  // --- Sous-périodes ---
  var periodes = [['1991-' + (COUPURE - 1), function (o) { return o.hy < COUPURE; }],
                  [COUPURE + '-' + Y1, function (o) { return o.hy >= COUPURE; }]];
  KEYS.forEach(function (k) {
    periodes.forEach(function (pp) {
      var x = annualRows.filter(pp[1]).map(function (o) { return o[k]; });
      var h = mk(x, true), s = sen(x);
      out.sous.push({Produit: LAB[k], Periode: pp[0], n: x.length, Moyenne_mm: rd(mean(x), 1),
        Sen_mm_an: rd(s.sen, 2), IC95_bas: rd(s.lo, 2), IC95_haut: rd(s.hi, 2),
        p_MK_HR: rd(h.p, 3), Significatif: h.p < ALPHA ? 'oui' : 'non'});
    });
  });
  return out;
}

if (typeof module !== 'undefined') { module.exports = {analyse: analyse}; }


// ====================================================================
// LECTURE DE L'ASSET ET AFFICHAGE (GEE uniquement)
// ====================================================================

function ligne(o, cols) {
  return cols.map(function (c) { var v = String(o[c]); return v; }).join('  |  ');
}
function afficher(titre, lst) {
  print('=== ' + titre + ' ===');
  var cols = Object.keys(lst[0]);
  print(cols.join('  |  '));
  lst.forEach(function (o) { print(ligne(o, cols)); });
}
function versFeatures(lst) {
  return ee.FeatureCollection(lst.map(function (o) { return ee.Feature(null, o); }));
}
function exporter(lst, nom) {
  Export.table.toDrive({collection: versFeatures(lst), description: nom,
    folder: EXPORT_FOLDER, fileFormat: 'CSV', selectors: Object.keys(lst[0])});
}

if (typeof ee !== 'undefined' && typeof Export !== 'undefined') {
  var monthly = ee.FeatureCollection(ASSET_CLIMAT).sort('t');
  monthly.evaluate(function (fc, err) {
    if (err) { print('Erreur de lecture de l\'asset :', err); return; }
    var rows = fc.features.map(function (f) {
      var p = f.properties;
      return {t: p.t, month: p.month, hy: p.hy, date: p.date,
        p_chirps: p.p_chirps, p_era5: p.p_era5, p_terra: p.p_terra};
    });
    print('Lignes mensuelles lues (attendu : 360)', rows.length);
    var res = analyse(rows);
    print('Années hydrologiques complètes retenues (attendu : 29)', res.series.length);

    afficher('1. TENDANCES ANNUELLES (années hydrologiques, Mann-Kendall + Sen)', res.annuel);
    afficher('2. MK SAISONNIER (12 mois, Hirsch et al. 1982)', res.saison);
    afficher('3. TENDANCES MENSUELLES (36 tests, FDR de Benjamini-Hochberg)', res.mensuel);
    var nsig = res.mensuel.filter(function (r) { return r.Significatif === 'oui'; }).length;
    print('Tests mensuels significatifs à 5 % (p avec Hamed-Rao) : ' + nsig + ' sur 36');
    afficher('4. SOUS-PÉRIODES (coupure ' + COUPURE + ')', res.sous);
    print('Rappel : une tendance non significative ne prouve pas l\'absence de baisse ' +
      '(faible puissance du test sur 29 ans).');

    // Graphique annuel avec droite de tendance (régression, indicatif)
    var annualFC = versFeatures(res.series.map(function (o) {
      return {annee: o.annee, p_chirps: o.p_chirps, p_era5: o.p_era5, p_terra: o.p_terra};
    }));
    print(ui.Chart.feature.byFeature(annualFC, 'annee', KEYS).setChartType('LineChart')
      .setSeriesNames([LAB.p_chirps, LAB.p_era5, LAB.p_terra])
      .setOptions({title: 'Précipitations annuelles (mm) et droites de tendance (indicatives)',
        vAxis: {title: 'mm'}, hAxis: {slantedText: true}, pointSize: 3, lineWidth: 1,
        colors: ['2166AC', 'A6A6A6', 'E08214'],
        trendlines: {0: {color: '2166AC'}, 1: {color: '7F7F7F'}, 2: {color: 'E08214'}}}));

    exporter(res.annuel, 'LOUKKOS_BV_tendances_annuelles');
    exporter(res.saison, 'LOUKKOS_BV_mk_saisonnier');
    exporter(res.mensuel, 'LOUKKOS_BV_tendances_mensuelles');
    exporter(res.sous, 'LOUKKOS_BV_sous_periodes');
    print('4 exports CSV prêts : onglet Tasks > Run.');
  });
}
