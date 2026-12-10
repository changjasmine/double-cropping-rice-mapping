/**
 * step2 exclusion mask | Google Earth Engine JavaScript
 * Paste this entire file into the Earth Engine Code Editor.
 * Requires access to the private assets listed below; replace their IDs for reuse.
 * Run exports manually from Tasks. Set destination asset IDs before asset exports.
 * Read RELEASE_NOTES.txt for scientific changes and validation limitations.
 * LWSI is retained as the legacy property name for LSWI.
 */

var point_test = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/cropref_all_clip_2010");
var table = ee.FeatureCollection("projects/ee-guoziyannj/assets/worldcounty");
var table2 = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/cropref_count2_qiu_EVI2_16d_005_ws_worldpoint_t5");

var years = [2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018];
var imageNum = 46; 

var table_type = table2.map(function (feature) {
  return feature.select(['year', 'count', 'lat', 'lon', 'id', 'type']);
});

var dem = ee.Image("JAXA/ALOS/AW3D30/V2_2").select("AVE_DSM");
var slope = ee.Terrain.slope(dem);

var fnf_forest = ee.ImageCollection('JAXA/ALOS/PALSAR/YEARLY/FNF')
  .filterBounds(table).select('fnf').mode().eq(1);

var built_pre2000 = ee.Image('JRC/GHSL/P2023A/GHS_BUILT_S/2000').select('built_surface').gt(0);

var mask = years.map(function (year) {
  var start_date = ee.Date.fromYMD(year, 1, 1);
  var end_date = ee.Date.fromYMD(year, 12, 31);

  var MOD = ee.ImageCollection("MODIS/061/MOD09A1").filterBounds(table).filterDate(start_date, end_date).sort('system:time_start');

  var withIndices = MOD.map(function (image) {
    var ndvi = image.normalizedDifference(['sur_refl_b02', 'sur_refl_b01']).rename('NDVI');
    var lwsi = image.normalizedDifference(['sur_refl_b02', 'sur_refl_b06']).rename('LWSI');
    var ndsi = image.normalizedDifference(['sur_refl_b04', 'sur_refl_b06']).rename('NDSI');
    return image.addBands(ndvi).addBands(lwsi).addBands(ndsi);
  });

  var mcd12q1 = ee.ImageCollection("MODIS/061/MCD12Q1")
    .filterBounds(table).filterDate(start_date, end_date).sort('system:time_start')
    .first().select('LC_Type1');
  var mask_noncult = mcd12q1.neq(12).and(mcd12q1.neq(14)).clipToCollection(table);

  var jrc_perm = ee.ImageCollection('JRC/GSW1_4/YearlyHistory')
    .filterBounds(table).filterDate(start_date, end_date)
    .map(function (img) { return ee.Image(img).eq(3); })
    .max().clipToCollection(table);
  
  var mask_water_modis = withIndices.map(function (image) {
    var ndvi = ee.Image(image).select('NDVI');
    var lwsi = ee.Image(image).select('LWSI');
    return ndvi.lt(0.1).multiply(ndvi.lt(lwsi)).rename('water_or');
  }).sum().gt(10).clipToCollection(table);
  var mask_water = jrc_perm.eq(1).or(mask_water_modis);

  var mask_vegetation_1 = withIndices.map(function (image) {
    return ee.Image(image).select('NDVI').gt(0.7);
  }).sum().gt(20); 
  var mask_vegetation_2 = withIndices.map(function (image) {
    return ee.Image(image).select('LWSI').gt(0.15);
  }).sum().eq(imageNum); 
  var mask_vegetation = fnf_forest.clipToCollection(table)
    .or(mask_vegetation_1).or(mask_vegetation_2);

  var mask_built = built_pre2000.clipToCollection(table);

  var mask_terrain = dem.gt(2000).or(slope.gt(30)).clipToCollection(table);
  
  var mask_snow = withIndices.map(function (image) {
    var mask1 = ee.Image(image).select('NDSI').gt(0.4);
    var mask2 = ee.Image(image).select('sur_refl_b02').multiply(0.0001).gt(0.11);
    return mask1.and(mask2).rename('snow_or');
  }).sum().neq(0).clipToCollection(table);

  var mask_all = mask_noncult.or(mask_water).or(mask_vegetation).or(mask_built)
    .or(mask_terrain).or(mask_snow);
  Export.image.toDrive({
    image: mask_all,
    folder: 'guoziyan',
    description: "mask-w-v-t-f-s-c-" + year + "-world",
    scale: 500,
    maxPixels: 1e13,
    region: table.geometry().bounds(100)
  });

  var point_year = mask_all.reduceRegions({
    collection: table_type.filter(ee.Filter.eq('year', year)),
    reducer: ee.Reducer.mean(),
    scale: 500,
    tileScale: 16
  });
  return point_year.filter(ee.Filter.eq('mean', 0));
});

var point_year_list = ee.List(mask);
var point_all = ee.FeatureCollection(point_year_list.get(0));
for (var i = 1; i < years.length; i++) {
  point_all = point_all.merge(ee.FeatureCollection(point_year_list.get(i)));
}
