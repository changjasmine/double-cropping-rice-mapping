/**
 * step2 1 clean samples | Google Earth Engine JavaScript
 * Paste this entire file into the Earth Engine Code Editor.
 * Requires access to the private assets listed below; replace their IDs for reuse.
 * Run exports manually from Tasks. Set destination asset IDs before asset exports.
 * Read RELEASE_NOTES.txt for scientific changes and validation limitations.
 * LWSI is retained as the legacy property name for LSWI.
 */

var image  = ee.Image("projects/ee-guoziyan-cropref/assets/mask-w-v-t-f-s-c-2010-world");
var image2 = ee.Image("projects/ee-guoziyan-cropref/assets/mask-w-v-t-f-s-c-2011-world");
var image3 = ee.Image("projects/ee-guoziyan-cropref/assets/mask-w-v-t-f-s-c-2012-world");
var image4 = ee.Image("projects/ee-guoziyan-cropref/assets/mask-w-v-t-f-s-c-2013-world");
var image5 = ee.Image("projects/ee-guoziyan-cropref/assets/mask-w-v-t-f-s-c-2014-world");
var image6 = ee.Image("projects/ee-guoziyan-cropref/assets/mask-w-v-t-f-s-c-2015-world");
var image7 = ee.Image("projects/ee-guoziyan-cropref/assets/mask-w-v-t-f-s-c-2016-world");
var image8 = ee.Image("projects/ee-guoziyan-cropref/assets/mask-w-v-t-f-s-c-2017-world");
var image9 = ee.Image("projects/ee-guoziyan-cropref/assets/mask-w-v-t-f-s-c-2018-world");

var table2 = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/cropref_rice1_count2_m8910");

var years = [2010, 2011, 2012, 2013, 2014, 2015, 2016, 2017, 2018];
var tiffs = [image, image2, image3, image4, image5, image6, image7, image8, image9];

var table_type = table2.map(function (feature) {
  return feature.select(['year', 'count', 'lat', 'lon', 'id', 'type', 'month', 'water']);
});

var mask = function (i) {
  var year = years[i - 1];
  var tiff = tiffs[i - 1];
  var point_year = tiff.reduceRegions({
    collection: table_type.filter(ee.Filter.eq('year', year)),
    reducer: ee.Reducer.mean(),
    scale: 500,
    tileScale: 16
  });
  return point_year.filter(ee.Filter.eq('mean', 0));
};

var point_year_list = ee.List([1, 2, 3, 4, 5, 6, 7, 8, 9].map(mask));

var point_all = ee.FeatureCollection(point_year_list.get(0));
for (var i = 1; i < 9; i++) {
  point_all = point_all.merge(ee.FeatureCollection(point_year_list.get(i)));
}

print(point_all);

Export.table.toDrive({
  collection: point_all,
  folder: "guoziyan",
  description: 'cropref_count2_point_world_mask'
});
Export.table.toAsset({
  collection: point_all,
  description: 'cropref_rice1_count2_m8910_mask'
});
