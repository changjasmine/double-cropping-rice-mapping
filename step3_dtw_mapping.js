/**
 * step3 dtw mapping | Google Earth Engine JavaScript
 * Paste this entire file into the Earth Engine Code Editor.
 * Requires access to the private assets listed below; replace their IDs for reuse.
 * Run exports manually from Tasks. Set destination asset IDs before asset exports.
 * Read RELEASE_NOTES.txt for scientific changes and validation limitations.
 * LWSI is retained as the legacy property name for LSWI.
 */

var area = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/turn6-area");
var table  = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/cropref_count2_rice2_qiu_EVI_16d_005_ws_t6_mask-lines-mpts1-jl5-lines-mpts1-jl4");
var table2 = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/cropref_count2_rice2_qiu_LWSI_16d_005_ws_t6_mask-lines-mpts1-jl4-lines-mpts1-jl3");
var table3 = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/cropref_count2_rice2_qiu_NDWI_16d_005_ws_t6_mask-lines-mpts1-jl4-lines-mpts1-jl3");
var table4 = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/cropref_count2_rice2_qiu_CIWI_16d_005_ws_t6_mask-lines-mpts1-jl4");
var mask = ee.Image("projects/ee-guoziyan-cropref/assets/turn6/mask-w-v-t-f-s-c-2014-turn6");

var study_year = 2014;
var node_size = 23;      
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

function addIndices(image) {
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
  return image.addBands(evi).addBands(lwsi).addBands(ndwi).addBands(ciwi);
}

var table_points = [table, table2, table3, table4];
var table_names = ["EVI", "LWSI", "NDWI", "CIWI"];

for (var num = 0; num < table_points.length; num++) {
  var band = table_names[num];
  var smooth_band = band + '_fitted';
  var band_lines = table_points[num].toList(table_points[num].size());

  var prop_list = [];
  for (var i = 1; i <= day_size; i++) {
    prop_list[i - 1] = band + i;
  }

  var start_date = ee.Date.fromYMD(study_year, 1, 1);
  var end_date = ee.Date.fromYMD(study_year + 1, 1, 1);
  var MOD = ee.ImageCollection("MODIS/061/MOD09A1").filterDate(start_date, end_date).sort('system:time_start')
    .map(addIndices)
    .select(band);

  MOD = ee.ImageCollection.fromImages(MOD.toList(46).slice(0, 46, 2));
  var mean_value = MOD.mean();
  var smooth = whittakerSmoothing(MOD.map(function (img) { return img.unmask(mean_value); }));
  var node_list = smooth.toList(smooth.size()).map(function (img) {
    return ee.Image(img).select(smooth_band).rename(band);
  });
  var band_image_list = node_list; 

  var dtw_images = band_lines.map(function (band_line) {
    band_line = ee.Feature(band_line);
    
    var ref_series = ee.List(prop_list).map(function (p) {
      return ee.Image.constant(ee.Number(band_line.get(p)));
    });
    return dtwDistance(band_image_list, ref_series, node_size)
      .toFloat().rename('DTW');
  });

  var dtw_min_image = ee.ImageCollection(dtw_images).min().where(mask, 0);

  Export.image.toDrive({
    image: dtw_min_image.clipToCollection(area),
    description: "dtw_modis_" + study_year + "_" + band + "_xz_min_mask_turn6",
    folder: "guoziyan",
    scale: 500,
    maxPixels: 1e13,
    region: area.geometry().bounds(100)
  });
  Export.image.toAsset({
    image: dtw_min_image.clipToCollection(area),
    description: "dtw_modis_" + study_year + "_" + band + "_xz_min_mask_turn6",
    scale: 500,
    maxPixels: 1e13,
    region: area.geometry().bounds(100)
  });
}
