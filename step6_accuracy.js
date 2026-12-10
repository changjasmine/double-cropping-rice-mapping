/**
 * step6 accuracy | Google Earth Engine JavaScript
 * Paste this entire file into the Earth Engine Code Editor.
 * Requires access to the private assets listed below; replace their IDs for reuse.
 * Run exports manually from Tasks. Set destination asset IDs before asset exports.
 * Read RELEASE_NOTES.txt for scientific changes and validation limitations.
 * LWSI is retained as the legacy property name for LSWI.
 */

var image  = ee.Image("projects/ee-guoziyan-cropref/assets/turn6/cropref_turn6_2010_CART_16type_cs2");
var image2 = ee.Image("projects/ee-guoziyan-cropref/assets/turn6/cropref_turn6_2010_RF80_16type_cs2");
var image4 = ee.Image("projects/ee-guoziyan-cropref/assets/turn6/cropref_turn6_2010_RF80_16type_cs3");
var table2 = ee.FeatureCollection("projects/ee-guoziyan-cropref/assets/turn6/cropref-count2-update-2010-add-vali");

var validationImage = image4;

var validation = validationImage.reduceRegions({
  collection: table2,
  reducer: ee.Reducer.mean(),
  scale: 500
});
print('Total reference samples', table2.size());
print('Samples without prediction', validation.filter(ee.Filter.notNull(['mean']).not()).size());
print(validation);

var types = ee.List.sequence(0, 16);
var confusion_array = ee.Array(types.map(function (t) {
  return types.map(function (c) {
    return ee.Number(ee.FeatureCollection(validation)
      .filter(ee.Filter.eq('type', t))
      .filter(ee.Filter.eq('mean', c))
      .size());
  });
}));

var confusion_matrix = ee.ConfusionMatrix(confusion_array);
print('accuracy', confusion_matrix.accuracy());
print('consumersAccuracy', confusion_matrix.consumersAccuracy());
print('producersAccuracy', confusion_matrix.producersAccuracy());
print('kappa', confusion_matrix.kappa());
