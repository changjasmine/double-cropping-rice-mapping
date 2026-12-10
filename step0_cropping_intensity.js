/**
 * step0 cropping intensity | Google Earth Engine JavaScript
 * Paste this entire file into the Earth Engine Code Editor.
 * Requires access to the private assets listed below; replace their IDs for reuse.
 * Run exports manually from Tasks. Set destination asset IDs before asset exports.
 * Read RELEASE_NOTES.txt for scientific changes and validation limitations.
 * LWSI is retained as the legacy property name for LSWI.
 */

var world = ee.FeatureCollection("projects/ee-guoziyannj/assets/worldcounty");
var table = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/cropref_rice2_count2");

var EVI_THRESHOLD = 0.4;   
var NDVI_THRESHOLD = 0.3;  
var MID_MIN = 4;           
var MID_MAX = 8;
var node_size = 69;        
var year_size = 23;        
var years = [2010, 2011, 2012, 2013, 2016];

var MM_REGION = null; 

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

function addIndices(image) {
  var evi = image.expression('2.5 * ((NIR - RED) / (NIR + 2.4 * RED + 1))', {
    NIR: image.select('sur_refl_b02').multiply(0.0001),
    RED: image.select('sur_refl_b01').multiply(0.0001)
  }).rename('EVI');
  var ndvi = image.normalizedDifference(['sur_refl_b02', 'sur_refl_b01']).rename('NDVI');
  var lwsi = image.normalizedDifference(['sur_refl_b02', 'sur_refl_b06']).rename('LWSI');
  return image.addBands(evi).addBands(ndvi).addBands(lwsi);
}

var delta = ee.Image(0.5);
if (MM_REGION) {
  delta = delta.where(ee.Image(1).clipToCollection(ee.FeatureCollection(MM_REGION)), 0.6);
}

var read_peak = function (year) {
  print('year: ' + year);
  
  var start_date = ee.Date.fromYMD(year - 1, 1, 1);
  var end_date = ee.Date.fromYMD(year + 2, 1, 1);

  var MOD = ee.ImageCollection(ee.ImageCollection("MODIS/061/MOD09A1")
      .filterBounds(world).filterDate(start_date, end_date).sort('system:time_start')
      .toList(138).slice(0, -1, 2))
    .map(addIndices);

  function smoothBand(bandName) {
    var ic = MOD.select(bandName);
    var mean_value = ic.mean();
    var smooth = whittakerSmoothing(ic.map(function (img) { return img.unmask(mean_value); }));
    return smooth.toList(node_size).map(function (img) {
      return ee.Image(img).select(bandName + '_fitted').rename(bandName);
    });
  }
  var eviList = smoothBand('EVI');
  var ndviList = smoothBand('NDVI');
  var lwsiList = smoothBand('LSWI');

  var P = ee.Image(0);
  var V = ee.Image(0);
  for (var i = 1; i < node_size - 1; i++) {
    var evi = ee.Image(eviList.get(i));
    var prev = ee.Image(eviList.get(i - 1));
    var next = ee.Image(eviList.get(i + 1));
    var isPeak = evi.gt(prev).and(evi.gt(next))
      .and(evi.gt(EVI_THRESHOLD))
      .and(ee.Image(ndviList.get(i)).gt(NDVI_THRESHOLD));
    var isValley = evi.lt(prev).and(evi.lt(next))
      .and(ee.Image(lswiList.get(i)).add(delta).gt(evi));
    P = P.add(isPeak);
    V = V.add(isValley);
  }

  var diff = P.subtract(V);
  var midr3 = P.where(diff.gt(1), V);
  var countImage = midr3.int();                        
  var potential = midr3.gte(MID_MIN).and(midr3.lte(MID_MAX)); 

  Export.image.toDrive({
    image: countImage,
    description: "countImage_qiu_EVI2_16d_005_ws" + year + "_turn5_world",
    folder: "guoziyan",
    scale: 500,
    maxPixels: 1e13,
    region: world.geometry().bounds(100)
  });
  Export.image.toDrive({
    image: potential.int(),
    description: "potential_qiu_EVI2_16d_ws" + year + "_turn5_world",
    folder: "guoziyan",
    scale: 500,
    maxPixels: 1e13,
    region: world.geometry().bounds(100)
  });

  var features = ee.Image(eviList.get(0)).select('EVI').toFloat().rename('EVI1');
  for (var i = 1; i < node_size; i++) {
    features = features.addBands(ee.Image(eviList.get(i)).select('EVI').toFloat().rename('EVI' + (i + 1)));
  }
  features = features.addBands(countImage.rename('count'));

  var points = features.reduceRegions({
    collection: table.filter(ee.Filter.eq('year', year)),
    reducer: ee.Reducer.mean(),
    scale: 500,
    tileScale: 16
  });
  return points;
};

var point_year_list = years.map(read_peak);

var point_all = ee.FeatureCollection(ee.List(point_year_list).get(0));
for (var i = 1; i < years.length; i++) {
  point_all = point_all.merge(ee.FeatureCollection(ee.List(point_year_list).get(i)));
}

var table_potential = point_all.filter(ee.Filter.gte('count', MID_MIN))
                               .filter(ee.Filter.lte('count', MID_MAX));
print(table_potential);

Export.table.toDrive({
  collection: table_potential,
  folder: "guoziyan",
  description: 'cropref_rice2_count2_qiu_EVI2_16d_005_ws_t6'
});
Export.table.toAsset({
  collection: table_potential,
  description: 'cropref_rice2_count2_qiu_EVI2_16d_005_ws_t6'
});

for (var i = 1; i < 17; i++) {
  var tab = table_potential.filter(ee.Filter.eq('type', i));
  print(tab);
  Export.table.toDrive({
    collection: tab,
    folder: "guoziyan",
    description: "cropref_count2_qiu_EVI2_16d_005_ws_worldpoint_t5_type" + i,
    fileNamePrefix: "cropref_count2_qiu_EVI2_16d_005_ws_worldpoint_t5_type" + i
  });
}
