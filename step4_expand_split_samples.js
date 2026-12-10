/**
 * step4 expand split samples | Google Earth Engine JavaScript
 * Paste this entire file into the Earth Engine Code Editor.
 * Requires access to the private assets listed below; replace their IDs for reuse.
 * Run exports manually from Tasks. Set destination asset IDs before asset exports.
 * Read RELEASE_NOTES.txt for scientific changes and validation limitations.
 * LWSI is retained as the legacy property name for LSWI.
 */

var area = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/turn6-area");
var table = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/cropref-count2-mask-updata");
var table2 = ee.FeatureCollection("users/guoziyannj/my-ca-vi-ta-la");

var band = 'EVI';
var smooth_band = 'EVI_fitted';
var node_size = 23;                                    
var year_n = 2010;                                     
var years = [2007, 2011, 2012, 2013, 2014, 2015, 2017, 2016, 2019, 2018];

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

function dtwDistance(seriesA, seriesB, m) {
  var dist = seriesA.map(function (a) {
    return seriesB.map(function (b) {
      return ee.Image(a).subtract(ee.Image(b)).abs();
    });
  });
  var D = dist.map(function (row) {
    return ee.List(row).map(function () { return ee.Image(0); });
  });
  D = ee.List(D).set(0, ee.List(D.get(0)).set(0, ee.List(dist.get(0)).get(0)));
  var i, j, d;
  for (j = 1; j < m; j++) {
    d = ee.Image(ee.List(D.get(0)).get(j - 1)).add(ee.Image(ee.List(dist.get(0)).get(j)));
    D = ee.List(D).set(0, ee.List(D.get(0)).set(j, d));
  }
  for (i = 1; i < m; i++) {
    d = ee.Image(ee.List(D.get(i - 1)).get(0)).add(ee.Image(ee.List(dist.get(i)).get(0)));
    D = ee.List(D).set(i, ee.List(D.get(i)).set(0, d));
  }
  for (i = 1; i < m; i++) {
    for (j = 1; j < m; j++) {
      d = ee.Image(ee.List(D.get(i - 1)).get(j))
        .min(ee.Image(ee.List(D.get(i)).get(j - 1)))
        .min(ee.Image(ee.List(D.get(i - 1)).get(j - 1)))
        .add(ee.Image(ee.List(dist.get(i)).get(j)));
      D = ee.List(D).set(i, ee.List(D.get(i)).set(j, d));
    }
  }
  return ee.Image(ee.List(D.get(m - 1)).get(m - 1));
}

function yearlySeries(year) {
  var start_date = ee.Date.fromYMD(year, 1, 1);
  var end_date = ee.Date.fromYMD(year + 1, 1, 1);
  var MOD = ee.ImageCollection("MODIS/061/MOD09A1").filterDate(start_date, end_date).sort('system:time_start')
    .map(function (image) {
      
      var evi = image.expression('2.5 * ((NIR - RED) / (NIR + 2.4 * RED + 1))', {
        NIR: image.select('sur_refl_b02').multiply(0.0001),
        RED: image.select('sur_refl_b01').multiply(0.0001)
      }).rename('EVI');
      return image.addBands(evi);
    })
    .select(band);
  MOD = ee.ImageCollection.fromImages(MOD.toList(46).slice(0, 46, 2));
  var mean_value = MOD.mean();
  var smooth = whittakerSmoothing(MOD.map(function (img) { return img.unmask(mean_value); }));
  return smooth.toList(smooth.size()).map(function (img) {
    return ee.Image(img).select(smooth_band).rename(band);
  }); 
}

var series_n = yearlySeries(year_n);

var point_stable = years.map(function (year) {
  print('compare year: ' + year_n + ' vs ' + year);
  var series_y = yearlySeries(year);

  var dtw_image = dtwDistance(series_n, series_y, node_size).toFloat().rename('DTW');
  var dtw_mask = dtw_image.lt(1);

  var point_y = table.filter(ee.Filter.eq('year', year)).map(function (feature) {
    return feature.select(['year', 'count', 'lat', 'lon', 'id', 'type', 'month', 'water'])
      .set('year', year_n);
  });

  var point_yy = dtw_mask.reduceRegions({
    collection: point_y,
    reducer: ee.Reducer.mean(),
    scale: 500,
    tileScale: 16
  });
  
  return point_yy.filter(ee.Filter.eq('mean', 1));
});

var point_n = table.filter(ee.Filter.eq('year', year_n)).map(function (feature) {
  return feature.select(['year', 'count', 'lat', 'lon', 'id', 'type', 'month', 'water']);
});

var point_add = ee.FeatureCollection(ee.List(point_stable).get(0));
for (var i = 1; i < years.length; i++) {
  point_add = point_add.merge(ee.FeatureCollection(ee.List(point_stable).get(i)));
}

Export.table.toDrive({
  collection: point_n.filter(ee.Filter.bounds(table2)),
  folder: "guoziyan",
  description: "point_n" + year_n
});
Export.table.toDrive({
  collection: point_add.filter(ee.Filter.bounds(table2)),
  folder: "guoziyan",
  description: "point_add" + year_n
});

var point_new = point_n.merge(point_add).filterBounds(table2.geometry()).map(function(f) {
  var xy = f.geometry().coordinates();
  return f.set('site_key', ee.Number(xy.get(0)).format('%.6f').cat('_').cat(ee.Number(xy.get(1)).format('%.6f')));
});
Map.addLayer(point_new);

Export.table.toAsset({
  collection: point_new,
  description: "cropref-count2-update-" + year_n + "-add",
  assetId: "projects/YOUR_PROJECT/assets/turn6/cropref-count2-update-" + year_n + "-add"
});
Export.table.toDrive({
  collection: point_new.filter(ee.Filter.bounds(table2)),
  folder: "guoziyan",
  description: "point_new" + year_n
});

var ratio = 0.3;
var vali = point_new.filterMetadata("type", "equals", 1).randomColumn('random', 42, 'uniform', ['site_key'])
  .filter(ee.Filter.lte("random", ratio));
var trai = point_new.filterMetadata("type", "equals", 1).randomColumn('random', 42, 'uniform', ['site_key'])
  .filter(ee.Filter.gt("random", ratio));

for (var j = 2; j < 17; j++) {
  var point_j = point_new.filterMetadata("type", "equals", j).randomColumn('random', 42, 'uniform', ['site_key']);
  vali = vali.merge(point_j.filter(ee.Filter.lte("random", ratio)));
  trai = trai.merge(point_j.filter(ee.Filter.gt("random", ratio)));
}

Export.table.toAsset({
  collection: vali,
  description: "cropref-count2-update-" + year_n + "-add-vali",
  assetId: "projects/YOUR_PROJECT/assets/turn6/cropref-count2-update-" + year_n + "-add-vali"
});
Export.table.toAsset({
  collection: trai,
  description: "cropref-count2-update-" + year_n + "-add-tral",
  assetId: "projects/YOUR_PROJECT/assets/turn6/cropref-count2-update-" + year_n + "-add-tral"
});
