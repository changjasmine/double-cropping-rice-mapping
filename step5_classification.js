/**
 * step5 classification | Google Earth Engine JavaScript
 * Paste this entire file into the Earth Engine Code Editor.
 * Requires access to the private assets listed below; replace their IDs for reuse.
 * Run exports manually from Tasks. Set destination asset IDs before asset exports.
 * Read RELEASE_NOTES.txt for scientific changes and validation limitations.
 * LWSI is retained as the legacy property name for LSWI.
 */

var area_of_interest = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/turn6-area");
var image  = ee.Image("projects/ee-guoziyan-cropref/assets/turn6/dtw_modis_2018_CIWI_xz_min_mask_turn6");
var image2 = ee.Image("projects/ee-guoziyan-cropref/assets/turn6/dtw_modis_2018_EVI_xz_min_mask_turn6");
var image3 = ee.Image("projects/ee-guoziyan-cropref/assets/turn6/dtw_modis_2018_LWSI_xz_min_mask_turn6");
var image4 = ee.Image("projects/ee-guoziyan-cropref/assets/turn6/dtw_modis_2018_NDWI_xz_min_mask_turn6");
var table = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/cropref-count2-update-2018-add-tral");
var mask = ee.Image("projects/ee-guoziyan-cropref/assets/turn6/mask-w-v-t-f-s-c-2018-turn6");
var count = ee.Image("projects/ee-guoziyan-cropref/assets/turn6/count2_qiu_EVI2_16d_005_ws2018_turn6");

var study_year = 2018;
var day_size = 23;
var trainpoints = table;

var dem = ee.Image("JAXA/ALOS/AW3D30/V2_2").select("AVE_DSM");
var slope = ee.Terrain.slope(dem);

var start_date = ee.Date.fromYMD(study_year, 1, 1);
var end_date = ee.Date.fromYMD(study_year + 1, 1, 1);
var MOD = ee.ImageCollection(ee.ImageCollection("MODIS/061/MOD09A1")
    .filterDate(start_date, end_date).sort('system:time_start')
    .toList(46).slice(0, -1, 2))
  .map(function (image) {
    
    var evi = image.expression('2.5 * ((NIR - RED) / (NIR + 2.4 * RED + 1))', {
      NIR: image.select('sur_refl_b02').multiply(0.0001),
      RED: image.select('sur_refl_b01').multiply(0.0001)
    }).rename('EVI');
    return image.addBands(evi);
  })
  .select('EVI')
  .toList(day_size);

var features = ee.Image(MOD.get(0)).select('EVI').rename('EVI1');
for (var i = 1; i < day_size; i++) {
  features = features.addBands(ee.Image(MOD.get(i)).select('EVI').rename('EVI' + (i + 1)));
}
features = features
  .addBands(image.rename('b1'))   
  .addBands(image2.rename('b2'))  
  .addBands(image3.rename('b3'))  
  .addBands(image4.rename('b4'))  
  .addBands(dem.rename('dem'))
  .addBands(slope.rename('slope'));

var readdtw = features.reduceRegions({
  collection: table,
  reducer: ee.Reducer.mean(),
  scale: 500,
  tileScale: 16
});

var bands2 = ['b1', 'b2', 'b3', 'b4', 'dem', 'slope'];

var bands3 = ['dem', 'slope', 'EVI1', 'EVI3', 'EVI5', 'EVI7', 'EVI9', 'EVI11',
  'EVI13', 'EVI15', 'EVI17', 'EVI19', 'EVI21', 'EVI23'];

var training = features.sampleRegions({
  collection: trainpoints,
  properties: ["type"],
  scale: 500
});

var nonPotential = count.lt(4).or(count.gt(8));
function classifyAndExport(classifier, featureSet, tag, asInt) {
  var classified = features.classify(classifier);
  if (asInt) { classified = classified.int(); } 
  var crop_result = classified.where(mask.eq(1), 0).where(nonPotential, 0);
  print(tag, crop_result);
  Export.image.toDrive({
    image: crop_result.clipToCollection(area_of_interest),
    description: 'cropref_turn6_' + study_year + '_' + tag,
    folder: "guoziyan",
    scale: 500,
    maxPixels: 1e13,
    region: area_of_interest.geometry().bounds(100)
  });
  
}

classifyAndExport(
  ee.Classifier.smileCart().train({features: training, classProperty: "type", inputProperties: bands2}),
  bands2, 'CART_16type_cs2');
classifyAndExport(
  ee.Classifier.smileCart().train({features: training, classProperty: "type", inputProperties: bands3}),
  bands3, 'CART_16type_cs3');

var rfs = [10, 30, 50, 80, 100];
rfs.map(function (rf) {
  classifyAndExport(
    ee.Classifier.smileRandomForest(rf).train({features: training, classProperty: "type", inputProperties: bands3}),
    bands3, 'RF' + rf + '_16type_cs3', true);
  classifyAndExport(
    ee.Classifier.smileRandomForest(rf).train({features: training, classProperty: "type", inputProperties: bands2}),
    bands2, 'RF' + rf + '_16type_cs2', true);
});
