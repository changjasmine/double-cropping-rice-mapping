/**
 * step1 sample time series | Google Earth Engine JavaScript
 * Paste this entire file into the Earth Engine Code Editor.
 * Requires access to the private assets listed below; replace their IDs for reuse.
 * Run exports manually from Tasks. Set destination asset IDs before asset exports.
 * Read RELEASE_NOTES.txt for scientific changes and validation limitations.
 * LWSI is retained as the legacy property name for LSWI.
 */

var world = ee.FeatureCollection("projects/ee-guoziyannj/assets/worldcounty");
var table2 = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/cropref_count2_updata");

var years = [2010, 2011, 2012, 2013, 2016];
var bands = ['EVI', 'NDWI', 'LWSI', 'CIWI', 'EVIACIWI'];
var day_size = 23;

function getDifferenceMatrix(inputMatrix, order) {
  var rowCount = ee.Number(inputMatrix.length().get([0]));
  var left = inputMatrix.slice(0, 0, rowCount.subtract(1));
  var right = inputMatrix.slice(0, 1, rowCount);
  if (order > 1) {
    return getDifferenceMatrix(left.subtract(right), order - 1);
  }
  return left.subtract(right);
}

function whittakerSmoothing(imageCollection, lambda, order) {
  lambda = lambda || 0.1;   
  order = order || 10;      
  var ic = imageCollection.map(function (image) {
    var t = image.get('system:time_start');
    return ee.Image(image).toFloat().set('system:time_start', t);
  });
  var n = ic.size();
  var identity = ee.Array.identity(n);
  var D = getDifferenceMatrix(identity, order);
  var hat = D.transpose().matrixMultiply(D).multiply(ee.Number(lambda)).add(identity);
  var y = ic.toArray();
  var fitted = ee.Image(hat).matrixSolve(y);
  var bandName = ee.String(ee.Image(ic.first()).bandNames().get(0));
  var times = ic.aggregate_array('system:time_start');
  var smoothed = ee.List.sequence(0, n.subtract(1)).map(function (i) {
    i = ee.Number(i);
    return ee.Image(fitted.arraySlice(0, i, i.add(1)).arrayProject([1]).arrayFlatten([[bandName]]))
      .rename([bandName.cat('_fitted')])
      .set('system:time_start', times.get(i));
  });
  return ee.ImageCollection(smoothed);
}

function addAllIndices(image) {
  var evi = image.expression('2.5 * ((NIR - RED) / (NIR + 2.4 * RED + 1))', {
    NIR: image.select('sur_refl_b02').multiply(0.0001),
    RED: image.select('sur_refl_b01').multiply(0.0001)
  }).rename('EVI');
  var lwsi = image.normalizedDifference(['sur_refl_b02', 'sur_refl_b06']).rename('LWSI');
  var ndwi = image.normalizedDifference(['sur_refl_b04', 'sur_refl_b02']).rename('NDWI');
  var ciwi = image.expression(
    '((((CH2-CH1)/(CH2+CH1))+(CH7/CH5)-0.85)-0.5)*2', {
      CH1: image.select('sur_refl_b01').multiply(0.0001),
      CH2: image.select('sur_refl_b02').multiply(0.0001),
      CH5: image.select('sur_refl_b05').multiply(0.0001),
      CH7: image.select('sur_refl_b07').multiply(0.0001)
    }).rename('CIWI');
  var eviaciwi = evi.add(ciwi).rename('EVIACIWI');
  return image.addBands(evi).addBands(lwsi).addBands(ndwi).addBands(ciwi).addBands(eviaciwi);
}

var table_type = table2.filter(ee.Filter.eq('type', 15))
  .merge(table2.filter(ee.Filter.eq('type', 10)))
  .map(function (feature) {
    return feature.select(['year', 'count', 'lat', 'lon', 'id', 'type', 'month', 'water']);
  });

var read_all = bands.map(function (band) {
  var smooth_band = band + '_fitted';

  var read_band = function (year) {
    print('band: ' + band + ', year: ' + year);
    var start_date = ee.Date.fromYMD(year, 1, 1);
    var end_date = ee.Date.fromYMD(year + 1, 1, 1);

    var MOD = ee.ImageCollection(ee.ImageCollection("MODIS/061/MOD09A1")
        .filterBounds(world).filterDate(start_date, end_date).sort('system:time_start')
        .toList(46).slice(0, -1, 2))
      .map(addAllIndices)
      .select(band);

    var mean_value = MOD.mean();
    var smooth = whittakerSmoothing(MOD.map(function (img) { return img.unmask(mean_value); }));
    var series = smooth.toList(day_size).map(function (img) {
      return ee.Image(img).select(smooth_band).rename(band);
    });

    var series_23 = ee.Image(series.get(0)).select(band).toFloat().rename(band + '1');
    for (var i = 1; i < day_size; i++) {
      series_23 = series_23.addBands(ee.Image(series.get(i)).select(band).toFloat().rename(band + (i + 1)));
    }

    return series_23.reduceRegions({
      collection: table_type.filter(ee.Filter.eq('year', year)),
      reducer: ee.Reducer.mean(),
      scale: 500,
      tileScale: 16
    });
  };

  var point_year_list = years.map(read_band);
  var point_all = ee.FeatureCollection(ee.List(point_year_list).get(0));
  for (var i = 1; i < years.length; i++) {
    point_all = point_all.merge(ee.FeatureCollection(ee.List(point_year_list).get(i)));
  }

  Export.table.toDrive({
    collection: point_all,
    folder: "guoziyan",
    description: "cropref_count2_update-add" + band + "-type1015"
  });

});
