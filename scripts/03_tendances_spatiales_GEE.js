/**********************************************************************
 * MONITORING V - Tendances SPATIALES des précipitations, bassin du Loukkos
 * (exutoire Larache), années hydrologiques 1991-92 à 2019-20,
 * CHIRPS v3 / ERA5-Land / TerraClimate.
 *
 * Pour chaque pixel du bassin et chaque produit (échelle native) :
 *   - pente de Sen (mm/an)         : ee.Reducer.sensSlope
 *   - tau et p de Mann-Kendall     : ee.Reducer.kendallsCorrelation
 * puis part du bassin (en % des pixels) à tendance significative
 * (p < ALPHA), à la baisse ou à la hausse, et accord entre produits.
 *
 * Prérequis : l'asset 'bassin' de la phase 1 du script
 * Loukkos_BV_precipitations_GEE.js (TP_loukkos_bv_bassin).
 * Seule la section 0 est à modifier.
 *
 * Limites à déclarer dans le chapitre : le test est fait pixel par pixel
 * sans correction d'autocorrélation ni de significativité de champ
 * (multiplicité des tests, pixels voisins corrélés). Les pixels ERA5-Land
 * (~11 km) sont peu nombreux sur 3 727 km2 : lecture prudente.
 **********************************************************************/

// ====================================================================
// 0. PARAMÈTRES
// ====================================================================

var BASSIN_ASSET = 'projects/ee-emadbouyzillan1/assets/TP_loukkos_bv_bassin';
var Y0 = 1991, Y1 = 2019;          // débuts des années hydrologiques (septembre-août)
var ALPHA = 0.05;
var EXPORT_FOLDER = 'Monitoring_Loukkos_BV';
var EXPORT_RASTERS = true;         // GeoTIFF de la pente de Sen et de p, par produit

var BASIN = ee.FeatureCollection(BASSIN_ASSET).geometry();
Map.centerObject(BASIN, 9);

// ====================================================================
// PRODUITS (mêmes définitions que le script principal)
// ====================================================================

var CHIRPS = ee.ImageCollection('UCSB-CHC/CHIRPS/V3/PENTAD').select('precipitation');
var ERA5 = ee.ImageCollection('ECMWF/ERA5_LAND/MONTHLY_AGGR').select('total_precipitation_sum');
var TERRA = ee.ImageCollection('IDAHO_EPSCOR/TERRACLIMATE').select('pr');

function chirpsMonth(d) {
  return CHIRPS.filterDate(d, d.advance(1, 'month')).sum().rename('P');
}
function era5Month(d) {   // m -> mm
  return ERA5.filterDate(d, d.advance(1, 'month')).mean().multiply(1000).rename('P');
}
function terraMonth(d) {
  return TERRA.filterDate(d, d.advance(1, 'month')).mean().rename('P');
}

var PRODUITS = [
  {nom: 'CHIRPS v3', fn: chirpsMonth, scale: 5566, code: 'CHIRPS'},
  {nom: 'ERA5-Land', fn: era5Month, scale: 11132, code: 'ERA5'},
  {nom: 'TerraClimate', fn: terraMonth, scale: 4638, code: 'TERRACLIMATE'}];

// Cumul annuel (septembre y -> août y+1) : une image par année hydrologique
function annualCollection(monthFn) {
  var years = ee.List.sequence(Y0, Y1);
  return ee.ImageCollection(years.map(function (y) {
    y = ee.Number(y).int();
    var start = ee.Date.fromYMD(y, 9, 1);
    var months = ee.List.sequence(0, 11).map(function (i) {
      return monthFn(start.advance(i, 'month'));
    });
    var P = ee.ImageCollection(months).sum().toFloat().rename('P');
    return ee.Image.cat(ee.Image.constant(y).toFloat().rename('year'), P)
      .set('year', y).set('system:time_start', start.millis());
  }));
}

// ====================================================================
// TENDANCE PAR PIXEL
// ====================================================================

function trendImages(col) {
  var xy = col.select(['year', 'P']);
  var sen = xy.reduce(ee.Reducer.sensSlope()).select([0], ['sen']);                 // mm/an
  var kd = xy.reduce(ee.Reducer.kendallsCorrelation()).select([0, 1], ['tau', 'p']);
  return sen.addBands(kd).clip(BASIN);
}

var PAL = ['b2182b', 'ef8a62', 'fddbc7', 'f7f7f7', 'd1e5f0', '67a9cf', '2166ac'];  // rouge = baisse
var resumes = [];
var tendanceSig = {};

PRODUITS.forEach(function (pr) {
  var col = annualCollection(pr.fn);
  var T = trendImages(col);
  var sig = T.select('p').lt(ALPHA);
  var neg = sig.and(T.select('sen').lt(0));
  var pos = sig.and(T.select('sen').gt(0));
  tendanceSig[pr.code] = {sen: T.select('sen'), sig: sig};

  Map.addLayer(T.select('sen'), {min: -20, max: 20, palette: PAL},
    'Sen (mm/an) - ' + pr.nom, pr.code === 'CHIRPS');
  Map.addLayer(sig.selfMask(), {palette: ['000000'], opacity: 0.6},
    'Pixels significatifs (p<' + ALPHA + ') - ' + pr.nom, false);

  var stats = T.select('sen').rename('sen_moy')
    .addBands(T.select('sen').lt(0).rename('part_pente_negative'))
    .addBands(neg.rename('part_signif_baisse'))
    .addBands(pos.rename('part_signif_hausse'))
    .addBands(sig.rename('part_signif'))
    .addBands(T.select('sen').multiply(0).add(1).rename('n_pixels'))
    .reduceRegion({reducer: ee.Reducer.mean().forEach(
        ['sen_moy', 'part_pente_negative', 'part_signif_baisse', 'part_signif_hausse', 'part_signif'])
      .combine(ee.Reducer.sum().forEach(['n_pixels']), '', false),
      geometry: BASIN, scale: pr.scale, maxPixels: 1e9, tileScale: 4});
  var minmax = T.select('sen').reduceRegion({
    reducer: ee.Reducer.minMax(), geometry: BASIN, scale: pr.scale, maxPixels: 1e9});

  resumes.push(ee.Feature(null, {
    Produit: pr.nom,
    n_pixels: stats.get('n_pixels'),
    Sen_moyen_pixels_mm_an: stats.get('sen_moy'),
    Sen_min_mm_an: minmax.get('sen_min'), Sen_max_mm_an: minmax.get('sen_max'),
    Part_pentes_negatives_pct: ee.Number(stats.get('part_pente_negative')).multiply(100),
    Part_signif_baisse_pct: ee.Number(stats.get('part_signif_baisse')).multiply(100),
    Part_signif_hausse_pct: ee.Number(stats.get('part_signif_hausse')).multiply(100),
    Part_signif_totale_pct: ee.Number(stats.get('part_signif')).multiply(100)}));

  if (EXPORT_RASTERS) {
    Export.image.toDrive({image: T.select(['sen', 'tau', 'p']).toFloat(),
      description: 'LOUKKOS_BV_tendance_pixel_' + pr.code, folder: EXPORT_FOLDER,
      region: BASIN, scale: pr.scale, crs: 'EPSG:4326', maxPixels: 1e9, fileFormat: 'GeoTIFF'});
  }
});

// ====================================================================
// ACCORD ENTRE PRODUITS : signe de la pente de Sen (ré-échantillonné à la grille de TerraClimate)
// ====================================================================

var grille = ee.Image.constant(1).reproject({crs: 'EPSG:4326', scale: 4638});
function signe(code) {
  return tendanceSig[code].sen.resample('bilinear').gt(0).rename(code);
}
var s3 = signe('CHIRPS').addBands(signe('ERA5')).addBands(signe('TERRACLIMATE'));
var somme = s3.reduce(ee.Reducer.sum());
var accord = somme.eq(0).or(somme.eq(3)).rename('accord_signe').clip(BASIN);
Map.addLayer(accord.selfMask(), {palette: ['1a9850'], opacity: 0.6},
  'Pixels où les 3 produits ont le même signe de pente', false);
var partAccord = accord.reduceRegion({reducer: ee.Reducer.mean(), geometry: BASIN,
  scale: 4638, maxPixels: 1e9});

Map.addLayer(ee.Image().paint(ee.FeatureCollection(BASSIN_ASSET), 0, 2), {palette: '000000'}, 'Bassin');

// ====================================================================
// SORTIES
// ====================================================================

var resFC = ee.FeatureCollection(resumes);
print('=== TENDANCES SPATIALES (par pixel, années hydrologiques 1991-92 à 2019-20) ===');
print('Résumé par produit', resFC);
print('Part du bassin où les trois produits ont le même signe de pente (0-1)', partAccord.get('accord_signe'));
print('Lecture : rouge = baisse, bleu = hausse (carte « Sen »). ' +
  'Les couches de pixels significatifs sont décochées par défaut (panneau Layers).');
print('Rappel : une tendance non significative ne prouve pas l\'absence de baisse.');

Export.table.toDrive({collection: resFC, description: 'LOUKKOS_BV_tendances_spatiales_resume',
  folder: EXPORT_FOLDER, fileFormat: 'CSV'});
