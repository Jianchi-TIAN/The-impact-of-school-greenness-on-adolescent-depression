// Google Earth Engine（GEE）JavaScript
var table = ee.FeatureCollection('projects/humaneco/assets/schools_with_time');

var landsat = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'));

var bands = ['EVI'];

var empty = ee.Image.constant(0)
  .rename(bands)
  .toFloat()
  .selfMask();

function addEVI(img) {
  var clear = img.select('QA_PIXEL').bitwiseAnd(63).eq(0);

  var saturation = img.select('QA_RADSAT');
  var redNirOK = saturation.bitwiseAnd((1 << 3) | (1 << 4)).eq(0);
  var blueOK = saturation.bitwiseAnd(1 << 1).eq(0);

  var sr = img.select(['SR_B2', 'SR_B4', 'SR_B5'])
    .multiply(0.0000275)
    .add(-0.2)
    .updateMask(clear);

  var blue = sr.select('SR_B2');
  var red = sr.select('SR_B4');
  var nir = sr.select('SR_B5');

  var diff = nir.subtract(red);
  var eviDen = nir.add(red.multiply(6))
    .subtract(blue.multiply(7.5))
    .add(1);

  var evi = diff.multiply(2.5).divide(eviDen)
    .updateMask(redNirOK.and(blueOK).and(eviDen.abs().gt(1e-6)))
    .rename('EVI');

  return evi.toFloat();
}

function perSchoolSummer(ft) {
  var year = ee.Number(ft.get('time_year'));
  var start = ee.Date.fromYMD(year, 6, 1);
  var end = ee.Date.fromYMD(year, 9, 1); 
  var roi = ft.geometry();

  var summerMean = landsat
    .filterDate(start, end)
    .filterBounds(roi)
    .map(addEVI)
    .merge(ee.ImageCollection.fromImages([empty]))
    .mean();

  var stats = summerMean.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: roi,
    scale: 30,
    maxPixels: 1e7
  });

  return ee.Feature(null, stats).set('UID', ft.get('UID'));
}

Export.table.toDrive({
  collection: table.map(perSchoolSummer),
  description: 'School_EVI_JunAug',
  fileFormat: 'CSV',
  selectors: ['UID', 'EVI']
});
