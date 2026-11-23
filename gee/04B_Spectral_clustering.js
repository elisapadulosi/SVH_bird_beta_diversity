
// ============================================================================
// 04B_Spectral_clustering.js
// Common 30-class multispectral classification for P1 and P2
//
// Requires COMPLETED assets from 04A.
// ============================================================================

// 1. SETTINGS

var assetRoot = 'projects/p3-landsat-spectral/assets/';
var exportFolder = 'GEE_RS_revision';

var country = ee.FeatureCollection('FAO/GAUL/2015/level0')
  .filter(ee.Filter.eq('ADM0_NAME', 'Czech Republic'));
var region = country.geometry();

var nClusters = 30;
var trainingPixelsPerPeriod = 20000;
var seed = 123;

var bands = ['blue', 'green', 'red', 'nir', 'swir1', 'swir2'];
var indices = ['NDVI', 'NDMI', 'NBR'];
var features = bands.concat(indices);

var zBands = features.map(function(b) {
  return 'z_' + b;
});

// 2. LOAD SAVED COMPOSITES

var p1 = ee.Image(assetRoot + 'RS04A_composite_P1').select(bands);
var p2 = ee.Image(assetRoot + 'RS04A_composite_P2').select(bands);

// 3. CALCULATE SPECTRAL INDICES

function addIndices(image) {

  image = ee.Image(image);

  function index(a, b, name) {
    var x = image.select(a);
    var y = image.select(b);
    var denominator = x.add(y);

    return x.subtract(y)
      .divide(denominator)
      .rename(name)
      .updateMask(denominator.abs().gt(0.0001));
  }

  var ndvi = index('nir', 'red', 'NDVI');
  var ndmi = index('nir', 'swir1', 'NDMI');
  var nbr  = index('nir', 'swir2', 'NBR');

  var all = image.addBands([ndvi, ndmi, nbr]);

  var validIndices = all.select(indices)
    .reduce(ee.Reducer.min()).gte(-1)
    .and(all.select(indices)
      .reduce(ee.Reducer.max()).lte(1));

  return all.updateMask(validIndices).select(features);
}

var featuresP1 = addIndices(p1);
var featuresP2 = addIndices(p2);

// 4. SAMPLE TRAINING PIXELS FROM BOTH PERIODS

function samplePeriod(image, label, sampleSeed) {

  return image.sample({
    region: region,
    scale: 30,
    numPixels: trainingPixelsPerPeriod,
    seed: sampleSeed,
    tileScale: 4,
    geometries: false
  }).map(function(f) {
    return f.set('period', label);
  });
}

var trainingP1 = samplePeriod(featuresP1, 'P1', seed);
var trainingP2 = samplePeriod(featuresP2, 'P2', seed + 1);

var training = trainingP1.merge(trainingP2);

print('P1 training pixels:', trainingP1.size());
print('P2 training pixels:', trainingP2.size());

// 5. COMMON STANDARDIZATION PARAMETERS

var means = {};
var sds = {};
var parameterRows = [];

features.forEach(function(band) {

  var stats = training.reduceColumns({
    reducer: ee.Reducer.mean()
      .combine({
        reducer2: ee.Reducer.stdDev(),
        sharedInputs: true
      }),
    selectors: [band]
  });

  var mean = ee.Number(stats.get('mean'));
  var sd = ee.Number(stats.get('stdDev'));
  var safeSD = ee.Number(ee.Algorithms.If(sd.gt(0), sd, 1));

  means[band] = mean;
  sds[band] = safeSD;

  parameterRows.push(ee.Feature(null, {
    feature: band,
    mean: mean,
    sd: sd,
    normalization_sd: safeSD
  }));
});

// 6. STANDARDIZE TRAINING DATA

var trainingZ = training.map(function(f) {

  var result = ee.Feature(f);

  features.forEach(function(band) {
    var z = ee.Number(f.get(band))
      .subtract(means[band])
      .divide(sds[band]);

    result = result.set('z_' + band, z);
  });

  return result;
});

// 7. STANDARDIZE BOTH IMAGES

function standardizeImage(image) {

  image = ee.Image(image);

  var zImages = features.map(function(band) {
    return image.select(band)
      .subtract(means[band])
      .divide(sds[band])
      .rename('z_' + band);
  });

  return ee.Image.cat(zImages).select(zBands);
}

// 8. TRAIN ONE COMMON CLASSIFIER

var clusterer = ee.Clusterer.wekaKMeans({
  nClusters: nClusters,
  seed: seed
}).train({
  features: trainingZ,
  inputProperties: zBands
});

var classesP1 = standardizeImage(featuresP1)
  .cluster(clusterer)
  .rename('spectral_class')
  .toInt8();

var classesP2 = standardizeImage(featuresP2)
  .cluster(clusterer)
  .rename('spectral_class')
  .toInt8();

// 9. EXPORT CLASS MAPS AS ASSETS

Export.image.toAsset({
  image: classesP1,
  description: 'RS04B_classes_P1',
  assetId: assetRoot + 'RS04B_classes_P1',
  region: region,
  crs: 'EPSG:3035',
  scale: 30,
  maxPixels: 1e13
});

Export.image.toAsset({
  image: classesP2,
  description: 'RS04B_classes_P2',
  assetId: assetRoot + 'RS04B_classes_P2',
  region: region,
  crs: 'EPSG:3035',
  scale: 30,
  maxPixels: 1e13
});

// 10. EXPORT STANDARDIZATION PARAMETERS

Export.table.toDrive({
  collection: ee.FeatureCollection(parameterRows),
  description: 'RS04B_normalization_parameters',
  folder: exportFolder,
  fileNamePrefix: 'RS04B_normalization_parameters',
  fileFormat: 'CSV'
});

print('04B: Export both class maps and normalization parameters.');
