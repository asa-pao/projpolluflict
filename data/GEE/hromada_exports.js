// =============================== SETTINGS ===================================

var HROMADAS_ASSET = 'projects/ukr-tropomi-516417/assets/hromada';  // <-- change

var OBLAST_FIELD = 'adm1_name';     //field holding the oblast name
var OBLAST_NAME  = 'Donetska';    //value for Donetsk (someimtes is written differently)
var ID_FIELD     = 'adm3_pcode';  //hromada id
var NAME_FIELD   = 'adm3_name';     //hromada name

// decided to move to a 2019-2021 pre-war baseline, while 2022-2023 are the study years.
var START_DATE = '2019-01-01';
var N_MONTHS   = 60;              // (Jan 2019 to Dec 2023)

// one shot code bc looping is rough, starting with NO2 to see if its even worth it?
var POLLUTANT = 'NO2';            // 'NO2', 'CO' or 'AER_AI'

var PRODUCTS = {
  NO2:    {collection: 'COPERNICUS/S5P/OFFL/L3_NO2',
           band: 'tropospheric_NO2_column_number_density'},
  CO:     {collection: 'COPERNICUS/S5P/OFFL/L3_CO',
           band: 'CO_column_number_density'},
  AER_AI: {collection: 'COPERNICUS/S5P/OFFL/L3_AER_AI',
           band: 'absorbing_aerosol_index'}
};

var SCALE = 1113.2;  // metres or meters? but meters

// ============================ HROMADAS ===================================

var hromadas = ee.FeatureCollection(HROMADAS_ASSET)
  .filter(ee.Filter.eq(OBLAST_FIELD, OBLAST_NAME))
  .select([ID_FIELD, NAME_FIELD]);

print(hromadas.size());
print(hromadas.first());

Map.centerObject(hromadas, 8);

// ========================== MONTHLY MEAN PER HROMADA =====================

var product    = PRODUCTS[POLLUTANT];
var collection = ee.ImageCollection(product.collection).select(product.band);
var start      = ee.Date(START_DATE);

// 2 nums per hromada, mean/valid pixels
var reducer = ee.Reducer.mean().combine({
  reducer2: ee.Reducer.count(),
  sharedInputs: true
});

var monthlyTables = ee.List.sequence(0, N_MONTHS - 1).map(function (i) {
  var monthStart = start.advance(ee.Number(i), 'month');
  var monthEnd   = monthStart.advance(1, 'month');

  // mean satellite pass in this month into one image.
  var monthImage = collection.filterDate(monthStart, monthEnd).mean();

  // mean that image inside each hromada
  var stats = monthImage.reduceRegions({
    collection: hromadas,
    reducer: reducer,
    scale: SCALE,
    tileScale: 4          // i dont wanna run out of mem
  });

  // row tagging with year-month
  return stats.map(function (f) {
    return f.set('month', monthStart.format('YYYY-MM'));
  });
});

var table = ee.FeatureCollection(monthlyTables).flatten();

// ================================ MAP ====================================
var vis = {
  NO2:    {min: 0, max: 0.0001, palette: ['black', 'blue', 'purple', 'cyan', 'green', 'yellow', 'red']},
  CO:     {min: 0, max: 0.05,   palette: ['black', 'blue', 'purple', 'cyan', 'green', 'yellow', 'red']},
  AER_AI: {min: -1, max: 2.0,   palette: ['black', 'blue', 'purple', 'cyan', 'green', 'yellow', 'red']}
};

var checkImage = collection.filterDate('2022-03-01', '2022-04-01').mean()
  .clip(hromadas.geometry());
Map.addLayer(checkImage, vis[POLLUTANT], POLLUTANT + ' mean, March 2022');
Map.addLayer(ee.Image().paint(hromadas, 0, 1), {palette: 'white'}, 'Hromada outlines');

// =============================== EXPORT =====================================

Export.table.toDrive({
  collection: table,
  description: 'donetsk_hromada_' + POLLUTANT + '_monthly',
  folder: 'GEE_exports',
  fileFormat: 'CSV',
  selectors: [ID_FIELD, NAME_FIELD, 'month', 'mean', 'count']   // no geometry column
});
