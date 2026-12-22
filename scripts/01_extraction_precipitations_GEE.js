/**********************************************************************
 * MONITORING V — Précipitations dans le bassin versant du Loukkos
 * CHIRPS v3, ERA5-Land, TerraClimate, 1991-2020 (niveau C)
 * Exutoire : Larache. Structure reprise de TP_Monitoring_Neige.js.
 *
 * Problématique : les trois produits s'accordent-ils sur l'existence, le
 * sens et l'ampleur des tendances des précipitations (annuelles et
 * mensuelles) sur 1991-2020 ? Les tests de Mann-Kendall et la pente de Sen
 * sont faits en Python (notebook) à partir des CSV exportés par la phase 2.
 *
 * FONCTIONNEMENT EN DEUX PHASES (économie de quota GEE)
 *   Phase 1, MODE = 'calcul'  : deux tâches enregistrent en assets le
 *     bassin et les séries mensuelles des trois produits.
 *   Phase 2, MODE = 'analyse' : relit les assets, construit les années
 *     hydrologiques (septembre-août), compare les produits deux à deux
 *     (R, R sur anomalies, écart, RMSE, RMSE relatif, rang de cohérence)
 *     et exporte les CSV.
 *
 * Contour : HydroBASINS (exutoire à Larache + tout l'amont). Seule la section 0 est à modifier.
 **********************************************************************/


// ====================================================================
// 0. PARAMÈTRES
// ====================================================================

var MODE = 'calcul';  // 'calcul' (phase 1) puis 'analyse' (phase 2)

var ASSET_ROOT = 'projects/ee-emadbouyzillan1/assets/';
var CODE = 'loukkos_bv';   // préfixe des assets (nouveau : n'écrase pas les anciens)

// Exutoire : Larache (embouchure du Loukkos). Coordonnées approchées :
// vérifier sur la carte que le point tombe dans le sous-bassin de l'embouchure.
var OUTLET = ee.Geometry.Point([-6.1437, 35.2021]);   // exutoire calculé (accumulation maximale), près de Larache
var BASIN_NAME = 'Loukkos (exutoire Larache)';
var HYBAS_LEVEL = 8;        // essayer 8, 9, 10 : viser ~3 740 km2
var N_ITER_UPSTREAM = 80;


// Période : mois de janvier 1991 à décembre 2020 (fin exclue).
// Années hydrologiques septembre-août : 1991-92 à 2019-20 (29 années complètes).
var LONG_START = '1991-01-01', LONG_END = '2021-01-01';
var Y0 = 1991, Y1 = 2019;   // premier et dernier début d'année hydrologique

var EXPORT_FOLDER = 'Monitoring_Loukkos_BV';  // créer ce dossier dans Mon Drive AVANT les exports
var CSV_DECIMAL = '.';     // '.' pour Python ; ',' pour Excel en français

function assetId(name) { return ASSET_ROOT + 'TP_' + CODE + '_' + name; }


// ====================================================================
// OUTILS (repris du script neige)
// ====================================================================

function monthList(start, end) {
  var s = ee.Date(start);
  var n = ee.Date(end).difference(s, 'month').round();
  return ee.List.sequence(0, n.subtract(1)).map(function (i) {
    return s.advance(i, 'month');
  });
}

function hydroYear(d) {
  d = ee.Date(d);
  return ee.Number(ee.Algorithms.If(d.get('month').gte(9),
    d.get('year'), d.get('year').subtract(1)));
}

// Collection vide -> image masquée (un mois sans donnée donne null)
function safe(col, band) {
  return col.map(function (im) { return im.toFloat(); }).merge(
    ee.ImageCollection([ee.Image.constant(0).toFloat().rename(band).updateMask(0)]));
}

function monthKeys(months, prefix) {
  return months.map(function (d) {
    return ee.String(prefix).cat(ee.Date(d).format('YYYYMM'));
  });
}

function stack(months, fn, prefix) {
  return ee.ImageCollection(months.map(function (d) { return fn(ee.Date(d)); }))
    .toBands().rename(monthKeys(months, prefix));
}

function rankTable(rows, key) {
  var sorted = ee.FeatureCollection(rows).sort(key, false);
  var lst = sorted.toList(sorted.size());
  return ee.FeatureCollection(ee.List.sequence(0, lst.size().subtract(1)).map(function (i) {
    return ee.Feature(lst.get(i)).set('Rang_coherence', ee.Number(i).add(1));
  }));
}

// Anomalies mensuelles : valeur moins la moyenne du même mois calendaire
function withAnom(fc, props) {
  fc = fc.map(function (f) {
    return f.set('mm', ee.Number.parse(ee.String(f.get('date')).slice(5, 7)));
  });
  return fc.map(function (f) {
    var same = fc.filter(ee.Filter.eq('mm', f.get('mm')));
    var out = f;
    props.forEach(function (p) {
      out = out.set(p + '_a', ee.Number(f.get(p)).subtract(same.aggregate_mean(p)));
    });
    return out;
  });
}

// Seuil de significativité à 5 % d'une corrélation (n valeurs, sans correction
// d'autocorrélation) : t / sqrt(ddl + t^2), t ~ 1,96 + 2,5/ddl
function rThreshold(n) {
  var ddl = ee.Number(n).subtract(2).max(1);
  var t = ee.Number(1.96).add(ee.Number(2.5).divide(ddl));
  return t.divide(ddl.add(t.multiply(t)).sqrt());
}

// Comparaison deux à deux. withAnomalies = true pour le pas mensuel.
function pairwise(fc, props, labels, variable, echelle, withAnomalies) {
  var rows = [];
  for (var i = 0; i < props.length; i++) {
    for (var j = i + 1; j < props.length; j++) {
      var a = props[i], b = props[j];
      var sub = fc.filter(ee.Filter.notNull([a, b]));
      if (withAnomalies) sub = withAnom(sub, [a, b]);
      var sA = ee.Number(sub.aggregate_sum(a)), sB = ee.Number(sub.aggregate_sum(b));
      var mAB = ee.Number(sub.aggregate_mean(a)).add(sub.aggregate_mean(b)).divide(2);
      var rmse = ee.Number(sub.map(function (f) {
        var e = ee.Number(f.get(b)).subtract(f.get(a));
        return f.set('se', e.multiply(e));
      }).aggregate_mean('se')).sqrt();
      var r = sub.reduceColumns(ee.Reducer.pearsonsCorrelation(), [a, b]).get('correlation');
      var ra = withAnomalies ?
        sub.reduceColumns(ee.Reducer.pearsonsCorrelation(), [a + '_a', b + '_a']).get('correlation') : r;
      rows.push(ee.Feature(null, {Bassin: BASIN_NAME, Variable: variable, Echelle: echelle,
        Produit_A: labels[a], Produit_B: labels[b], n: sub.size(),
        R: r, R_anom: ra, R_seuil_5pct: rThreshold(sub.size()),
        Ecart_B_vs_A_pct: sB.subtract(sA).divide(sA).multiply(100), RMSE: rmse,
        RMSE_rel_pct: rmse.divide(mAB).multiply(100)}));
    }
  }
  return ee.FeatureCollection(rows);
}

function toAscii(s) {
  s = ee.String(s);
  [['[àâä]', 'a'], ['[ÀÂÄ]', 'A'], ['[éèêë]', 'e'], ['[ÉÈÊË]', 'E'], ['[îï]', 'i'],
   ['[ôö]', 'o'], ['[ùûü]', 'u'], ['ç', 'c'], ['Ç', 'C'], ['°', ' deg'], ['²', '2'],
   ['[·−–]', '-'], ['[«»]', '']].forEach(function (p) { s = s.replace(p[0], p[1], 'g'); });
  return s;
}

function exportCSV(fc, spec, description) {
  var clean = ee.FeatureCollection(fc).map(function (f) {
    var props = {};
    spec.forEach(function (c) {
      var v = f.get(c[1]);
      var isNull = ee.Algorithms.IsEqual(v, null);
      var txt;
      if (c[2] === null) {
        txt = toAscii(ee.Algorithms.String(ee.Algorithms.If(isNull, '', v)));
      } else {
        txt = ee.Number(ee.Algorithms.If(isNull, 0, v)).format('%.' + c[2] + 'f');
        if (CSV_DECIMAL === ',') txt = ee.String(txt).replace('\\.', ',');
      }
      props[c[0]] = ee.Algorithms.If(isNull, '', txt);
    });
    return ee.Feature(null, props);
  });
  Export.table.toDrive({collection: clean, description: description,
    folder: EXPORT_FOLDER, fileFormat: 'CSV',
    selectors: spec.map(function (c) { return c[0]; })});
}


// ====================================================================
// PRODUITS (échelle native de chaque produit)
// ====================================================================

var CHIRPS = ee.ImageCollection('UCSB-CHC/CHIRPS/V3/PENTAD').select('precipitation');
var ERA5 = ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_AGGR').select('total_precipitation_sum');
var TERRA = ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE').select('pr');

var SCALE = {chirps: 5566, era5: 11132, terra: 4638};   // m, résolution native

function chirpsImg(d) {   // cumul des pentades du mois (mm)
  return safe(CHIRPS.filterDate(d, d.advance(1, 'month')), 'precipitation').sum();
}
function era5Img(d) {     // m -> mm
  return safe(ERA5.filterDate(d, d.advance(1, 'month')), 'total_precipitation_sum')
    .mean().multiply(1000);
}
function terraImg(d) {    // mm
  return safe(TERRA.filterDate(d, d.advance(1, 'month')), 'pr').mean();
}


// ====================================================================
// PHASE 1 — CALCUL ET ENREGISTREMENT EN ASSETS
// ====================================================================

if (MODE === 'calcul') {

  // --- Bassin : exutoire + amont HydroBASINS, ou contour de l'asset ---
  var hybas = ee.FeatureCollection('WWF/HydroSHEDS/v1/Basins/hybas_' + HYBAS_LEVEL)
    .filterBounds(OUTLET.buffer(400000));
  var outletBasin = ee.Feature(hybas.filterBounds(OUTLET).first());
  var upstreamIds = ee.List(ee.List.sequence(1, N_ITER_UPSTREAM).iterate(
    function (i, acc) {
      acc = ee.List(acc);
      var up = hybas.filter(ee.Filter.inList('NEXT_DOWN', acc)).aggregate_array('HYBAS_ID');
      return acc.cat(up).distinct();
    }, ee.List([outletBasin.get('HYBAS_ID')])));
  var basinFC = hybas.filter(ee.Filter.inList('HYBAS_ID', upstreamIds));
  var BASIN = basinFC.union(100).geometry();
  var OUT = OUTLET;

  // Contrôle : la superficie attendue est ~3 740 km2 (3 727 au niveau 8)
  print('Superficie du bassin (km2), HydroBASINS niveau ' + HYBAS_LEVEL,
    BASIN.area(100).divide(1e6));
  print('Nombre de sous-bassins', basinFC.size());

  var dem = ee.ImageCollection('COPERNICUS/DEM/GLO30').select('DEM')
    .filterBounds(BASIN).mosaic();
  var demStats = dem.reduceRegion({
    reducer: ee.Reducer.minMax().combine(ee.Reducer.mean(), '', true),
    geometry: BASIN, scale: 90, maxPixels: 1e10, bestEffort: true});

  var basinOut = ee.FeatureCollection([ee.Feature(BASIN, {
    nom: BASIN_NAME, source: 'hybas', niveau_hybas: HYBAS_LEVEL,
    HYBAS_ID_exutoire: outletBasin.get('HYBAS_ID'), n_sous_bassins: basinFC.size(),
    superficie_km2: BASIN.area(100).divide(1e6),
    perimetre_km: BASIN.perimeter(100).divide(1e3),
    alt_min: demStats.get('DEM_min'), alt_max: demStats.get('DEM_max'),
    alt_moy: demStats.get('DEM_mean')})]);
  Export.table.toAsset({collection: basinOut, description: 'TP_' + CODE + '_bassin',
    assetId: assetId('bassin')});

  // Géométrie obligatoire pour un export en asset : on utilise l'exutoire
  function monthFeature(d, dicts) {
    d = ee.Date(d);
    var k = d.format('YYYYMM');
    return ee.Feature(OUT, {date: d.format('YYYY-MM'), t: d.millis(),
      month: d.get('month'), hy: hydroYear(d),
      p_chirps: dicts.c.get(ee.String('c').cat(k), null),
      p_era5: dicts.e.get(ee.String('e').cat(k), null),
      p_terra: dicts.t.get(ee.String('t').cat(k), null)});
  }

  // --- Tâche 2 : trois produits, une réduction par produit (échelle native) ---
  var months = monthList(LONG_START, LONG_END);
  var red = function (img, scale) {
    return img.reduceRegion({reducer: ee.Reducer.mean(), geometry: BASIN,
      scale: scale, maxPixels: 1e10, tileScale: 4});
  };
  var dicts = {
    c: red(stack(months, chirpsImg, 'c'), SCALE.chirps),
    e: red(stack(months, era5Img, 'e'), SCALE.era5),
    t: red(stack(months, terraImg, 't'), SCALE.terra)};
  var climFC = ee.FeatureCollection(months.map(function (d) {
    return monthFeature(d, dicts);
  }));
  Export.table.toAsset({collection: climFC, description: 'TP_' + CODE + '_climat',
    assetId: assetId('climat')});

  print('Phase 1 : lancer les 2 tâches (bassin, climat) dans l\'onglet Tasks.');
  Map.centerObject(BASIN, 9);
  Map.addLayer(BASIN, {color: '1F3B63'}, 'Bassin');
  Map.addLayer(OUT, {color: 'red'}, 'Exutoire retenu');
}


// ====================================================================
// PHASE 2 — ANALYSE À PARTIR DES ASSETS
// ====================================================================

if (MODE === 'analyse') {

  var basinOut = ee.FeatureCollection(assetId('bassin'));
  var BASIN = basinOut.geometry();

  var monthly = ee.FeatureCollection(assetId('climat')).map(function (f) {
    return ee.Feature(null, {date: f.get('date'), t: f.get('t'), month: f.get('month'),
      hy: f.get('hy'), hyk: ee.Number(f.get('hy')).int().format('%d'),
      p_chirps: f.get('p_chirps'), p_era5: f.get('p_era5'), p_terra: f.get('p_terra')});
  }).sort('t');

  var P = ['p_chirps', 'p_era5', 'p_terra'];
  var LAB = {p_chirps: 'CHIRPS v3', p_era5: 'ERA5-Land', p_terra: 'TerraClimate'};

  // --- 1. Bassin ---
  print('=== 1. BASSIN : ' + BASIN_NAME + ' ===');
  print('Description (superficie, périmètre, altitudes)', basinOut.first().toDictionary());
  Map.centerObject(BASIN, 9);
  var dem = ee.ImageCollection('COPERNICUS/DEM/GLO30').select('DEM').mosaic();
  Map.addLayer(dem.clip(BASIN), {min: 0, max: 1700,
    palette: ['1a9850', '91cf60', 'd9ef8b', 'fee08b', 'fc8d59', 'd73027', 'ffffff']}, 'Altitude');
  Map.addLayer(ee.Image().paint(basinOut, 0, 2), {palette: '000000'}, 'Bassin');

  // --- 2. Années hydrologiques (septembre-août), 12 mois requis ---
  var years = ee.List.sequence(Y0, Y1);
  var annual = ee.FeatureCollection(years.map(function (y) {
    y = ee.Number(y).int();
    var sub = monthly.filter(ee.Filter.eq('hyk', y.format('%d')));
    var sumIf = function (prop) {
      var s = sub.filter(ee.Filter.notNull([prop]));
      return ee.Algorithms.If(s.size().eq(12), s.aggregate_sum(prop), null);
    };
    return ee.Feature(null, {hy: y,
      annee: y.format('%d').cat('-').cat(y.add(1).format('%d').slice(2)),
      n_mois: sub.size(), p_chirps: sumIf('p_chirps'), p_era5: sumIf('p_era5'),
      p_terra: sumIf('p_terra')});
  }));

  // --- 3. Comparaison des produits (niveau C : deux à deux, rang de cohérence) ---
  var pairM = pairwise(monthly, P, LAB, 'Précipitations (mensuel, 1991-2020)', 'mensuelle', true);
  var pairA = pairwise(annual, P, LAB, 'Précipitations (annuel, années hydrologiques)', 'annuelle', false);
  var pairs = pairM.merge(pairA);

  var perf = rankTable(P.map(function (p) {
    var rel = pairM.filter(ee.Filter.or(ee.Filter.eq('Produit_A', LAB[p]),
      ee.Filter.eq('Produit_B', LAB[p])));
    return ee.Feature(null, {Bassin: BASIN_NAME, Variable: 'Précipitations',
      Produit: LAB[p], Echelle: 'mensuelle, 1991-2020', Niveau: 'C',
      n: monthly.size(), R_moyen: rel.aggregate_mean('R'),
      R_anom_moyen: rel.aggregate_mean('R_anom')});
  }), 'R_anom_moyen');

  print('=== 2. ÉVALUATION DES PRÉCIPITATIONS (niveau C) ===');
  print('Niveau C : pas de référence. Le rang de cohérence (R moyen sur anomalies ' +
    'avec les deux autres produits) désigne le produit le plus proche des autres, ' +
    'pas le plus exact. Ne jamais prendre la moyenne des produits comme référence.');
  print('Tableau 2 : rang de cohérence', perf);
  print('Tableau 2 bis : comparaison deux à deux', pairs);

  // --- 4. Contrôles et graphiques ---
  print('=== 3. SÉRIES ===');
  print('Années hydrologiques (n_mois doit valoir 12)', annual);
  print('Années complètes retenues', annual.filter(ee.Filter.notNull(['p_chirps'])).size());
  print(ui.Chart.feature.byFeature(annual, 'annee', P).setChartType('ColumnChart')
    .setSeriesNames([LAB.p_chirps, LAB.p_era5, LAB.p_terra])
    .setOptions({title: 'Précipitations annuelles (année hydrologique, mm)',
      vAxis: {title: 'mm'}, colors: ['2166AC', 'A6A6A6', 'E08214']}));
  print(ui.Chart.feature.byFeature(monthly, 'date', P).setChartType('LineChart')
    .setSeriesNames([LAB.p_chirps, LAB.p_era5, LAB.p_terra])
    .setOptions({title: 'Précipitations mensuelles du bassin (mm)',
      hAxis: {title: 'Mois', slantedText: true, showTextEvery: 24},
      vAxis: {title: 'mm'}, lineWidth: 1, colors: ['2166AC', 'A6A6A6', 'E08214']}));

  // --- 5. Exports CSV ---
  var fiche = ee.FeatureCollection([
    ee.Feature(null, {Produit: 'CHIRPS', Version: 'v3', Variable: 'Precipitations',
      Resolution: '0,05 deg', Pas_de_temps: 'pentade (agregee au mois)',
      Periode: '1981-present (1991-2020 utilisee)',
      Acces: 'GEE UCSB-CHC/CHIRPS/V3/PENTAD', Licence: 'domaine public'}),
    ee.Feature(null, {Produit: 'ERA5-Land', Version: 'agregats mensuels',
      Variable: 'Precipitations totales (total_precipitation_sum)',
      Resolution: '0,1 deg', Pas_de_temps: 'mensuel',
      Periode: '1950-present (1991-2020 utilisee)',
      Acces: 'GEE ECMWF/ERA5_LAND/MONTHLY_AGGR', Licence: 'Copernicus'}),
    ee.Feature(null, {Produit: 'TerraClimate', Version: '-', Variable: 'Precipitations (pr)',
      Resolution: '1/24 deg (~4,6 km)', Pas_de_temps: 'mensuel',
      Periode: '1958-2024 (1991-2020 utilisee)',
      Acces: 'GEE IDAHO_EPSCOR/TERRACLIMATE', Licence: 'a verifier'})]);
  exportCSV(fiche, [['Produit', 'Produit', null], ['Version', 'Version', null],
    ['Variable', 'Variable', null], ['Resolution', 'Resolution', null],
    ['Pas_de_temps', 'Pas_de_temps', null], ['Periode', 'Periode', null],
    ['Acces', 'Acces', null], ['Licence', 'Licence', null]], 'LOUKKOS_BV_tableau_1_fiche_produit');
  exportCSV(perf, [['Bassin', 'Bassin', null], ['Variable', 'Variable', null],
    ['Produit', 'Produit', null], ['Echelle', 'Echelle', null], ['Niveau', 'Niveau', null],
    ['n', 'n', 0], ['R_moyen', 'R_moyen', 3], ['R_anom_moyen', 'R_anom_moyen', 3],
    ['Rang_coherence', 'Rang_coherence', 0]], 'LOUKKOS_BV_tableau_2_precipitations');
  exportCSV(pairs, [['Variable', 'Variable', null], ['Echelle', 'Echelle', null],
    ['Produit_A', 'Produit_A', null], ['Produit_B', 'Produit_B', null], ['n', 'n', 0],
    ['R', 'R', 3], ['R_anom', 'R_anom', 3], ['R_seuil_5pct', 'R_seuil_5pct', 3],
    ['Ecart_B_vs_A_pct', 'Ecart_B_vs_A_pct', 1], ['RMSE_mm', 'RMSE', 1],
    ['RMSE_rel_pct', 'RMSE_rel_pct', 0]], 'LOUKKOS_BV_comparaison_deux_a_deux');
  exportCSV(monthly, [['mois', 'date', null], ['mois_num', 'month', 0],
    ['annee_hydro_debut', 'hy', 0], ['P_CHIRPS_mm', 'p_chirps', 2],
    ['P_ERA5_mm', 'p_era5', 2], ['P_TERRACLIMATE_mm', 'p_terra', 2]],
    'LOUKKOS_BV_serie_mensuelle');
  exportCSV(annual, [['annee_hydro', 'annee', null], ['n_mois', 'n_mois', 0],
    ['P_CHIRPS_mm', 'p_chirps', 2], ['P_ERA5_mm', 'p_era5', 2],
    ['P_TERRACLIMATE_mm', 'p_terra', 2]], 'LOUKKOS_BV_indices_annuels');
  Export.table.toDrive({collection: basinOut, description: 'LOUKKOS_BV_contour_bassin',
    folder: EXPORT_FOLDER, fileFormat: 'SHP'});
  exportCSV(basinOut, [['nom', 'nom', null], ['source', 'source', null],
    ['niveau_hybas', 'niveau_hybas', 0], ['HYBAS_ID_exutoire', 'HYBAS_ID_exutoire', 0],
    ['n_sous_bassins', 'n_sous_bassins', 0], ['superficie_km2', 'superficie_km2', 1],
    ['perimetre_km', 'perimetre_km', 1], ['alt_min', 'alt_min', 0],
    ['alt_max', 'alt_max', 0], ['alt_moy', 'alt_moy', 0]], 'LOUKKOS_BV_fiche_bassin');
}
