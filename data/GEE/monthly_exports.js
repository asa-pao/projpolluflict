// ---- settings ---------------------------------------------------
var start   = ee.Date('2021-01-01');
var nMonths = 36;                 // Jan 2021 – Dec 2023
var region  = table.geometry();

var products = {
  NO2:  {id: 'COPERNICUS/S5P/OFFL/L3_NO2', // offline is faster somehow
         band: 'tropospheric_NO2_column_number_density', // or 'NO2_column_number_density' (total column)
         scale: 1113.2},
  CO:   {id: 'COPERNICUS/S5P/OFFL/L3_CO',
         band: 'CO_column_number_density',
         scale: 1113.2},
  SO2:  {id: 'COPERNICUS/S5P/OFFL/L3_SO2',
         band: 'SO2_column_number_density',
         scale: 1113.2},
  PM25: {id: 'ECMWF/CAMS/NRT',
         band: 'particulate_matter_d_less_than_25_um_surface', // kg/m^3
         scale: 44528}  // ~0.4 deg native grid
};

// 36-band monthly-mean image for one pollutant
function monthlyStack(name, p) {
  var col = ee.ImageCollection(p.id)
    .select(p.band)
    .filterBounds(region);

  var idx = ee.List.sequence(0, nMonths - 1);

  var monthly = idx.map(function (i) {
    var s = start.advance(i, 'month');
    var e = s.advance(1, 'month');
    var filtered = col.filterDate(s, e);
    // guard against an empty month
    var img = ee.Image(ee.Algorithms.If(
      filtered.size().gt(0),
      filtered.mean(),
      ee.Image.constant(0).updateMask(0)
    ));
    return img.toFloat();
  });

  var names = idx.map(function (i) {
    return ee.String(name + '_').cat(start.advance(i, 'month').format('YYYY_MM'));
  });

  return ee.ImageCollection.fromImages(monthly)
    .toBands()
    .rename(names)
    .clip(region);
}

//single multi-band export per pollutant
Object.keys(products).forEach(function (name) {
  var p = products[name];
  Export.image.toDrive({
    image: monthlyStack(name, p),
    description: name + '_monthly_2021_2023',
    folder: 'donetsk_airquality',
    region: region,
    scale: p.scale,
    crs: 'EPSG:4326',
    maxPixels: 1e13
  });
});

// viz check
var no2 = monthlyStack('NO2', products.NO2);
Map.addLayer(no2.select('NO2_2023_06'),
  {min: 0, max: 0.0002, palette: ['black','blue','purple','cyan','green','yellow','red']},
  'NO2 June 2023');
Map.addLayer(table, {color: 'red', fillColor: '00000000'}, 'donetsk_buff');
Map.setCenter(37.7, 48, 7);
