
// ============================================================================
// 04A_Landsat_composites.js
// Czech bird beta diversity - revised remote sensing workflow
//
// P1: 1985-1989, Landsat 5 TM
// P2: 2014-2017, Landsat 8 OLI
//
// Annual summer median -> median across annual composites.
// No additional cross-sensor radiometric transformation.
// ============================================================================

// 1. SETTINGS

// Replace with your own Google Earth Engine project ID.
var geeProject = 'YOUR_GEE_PROJECT_ID';

var assetRoot = 'projects/' + geeProject + '/assets/';
var country = ee.FeatureCollection('FAO/GAUL/2015/level0')
  .filter(ee.Filter.eq('ADM0_NAME', 'Czech Republic'));
var region = country.geometry();

var scale = 30;
var minValidYears = 3;

var bands = ['blue', 'green', 'red', 'nir', 'swir1', 'swir2'];

var periods = [
  {
    name: 'P1',
    start: 1985,
    end: 1989,
    collection: 'LANDSAT/LT05/C02/T1_L2',
    source: ['SR_B1', 'SR_B2', 'SR_B3',
             'SR_B4', 'SR_B5', 'SR_B7']
  },
  {
    name: 'P2',
    start: 2014,
    end: 2017,
    collection: 'LANDSAT/LC08/C02/T1_L2',
    source: ['SR_B2', 'SR_B3', 'SR_B4',
             'SR_B5', 'SR_B6', 'SR_B7']
  }
];

// 2. PREPROCESS LANDSAT IMAGES

function preprocess(image, sourceBands) {

  image = ee.Image(image);

  var qa = image.select('QA_PIXEL');

  var clear = qa.bitwiseAnd(1 << 0).eq(0)
    .and(qa.bitwiseAnd(1 << 1).eq(0))
    .and(qa.bitwiseAnd(1 << 2).eq(0))
    .and(qa.bitwiseAnd(1 << 3).eq(0))
    .and(qa.bitwiseAnd(1 << 4).eq(0))
    .and(qa.bitwiseAnd(1 << 5).eq(0));

  var unsaturated = image.select('QA_RADSAT').eq(0);

  var sr = image.select(sourceBands, bands)
    .multiply(0.0000275)
    .add(-0.2);

  var validRange = sr.reduce(ee.Reducer.min()).gte(-0.1)
    .and(sr.reduce(ee.Reducer.max()).lte(1.2));

  return sr
    .updateMask(clear)
    .updateMask(unsaturated)
    .updateMask(validRange)
    .copyProperties(image, ['system:time_start']);
}

// 3. BUILD ANNUAL AND PERIOD COMPOSITES

function buildComposite(cfg) {

  var annualImages = [];

  for (var year = cfg.start; year <= cfg.end; year++) {

    var collection = ee.ImageCollection(cfg.collection)
      .filterBounds(region)
      .filterDate(
        ee.Date.fromYMD(year, 6, 1),
        ee.Date.fromYMD(year, 9, 1)
      )
      .map(function(image) {
        return preprocess(image, cfg.source);
      });

    var annualMedian = collection
      .median()
      .select(bands)
      .set('year', year);

    annualImages.push(annualMedian);
  }

  var annualCollection = ee.ImageCollection.fromImages(annualImages);

  var validYears = annualCollection
    .select('red')
    .count()
    .rename('valid_years')
    .unmask(0)
    .toInt8();

  var periodMedian = annualCollection
    .median()
    .select(bands)
    .updateMask(validYears.gte(minValidYears));

  return periodMedian
    .addBands(validYears)
    .clip(region);
}

// 4. CREATE AND EXPORT BOTH PERIODS

var compositeP1 = buildComposite(periods[0]);
var compositeP2 = buildComposite(periods[1]);

print('P1 composite:', compositeP1);
print('P2 composite:', compositeP2);


Export.image.toAsset({
  image: compositeP1,
  description: 'RS04A_composite_P1',
  assetId: assetRoot + 'RS04A_composite_P1',
  region: region,
  crs: 'EPSG:3035',
  scale: 30,
  maxPixels: 1e13
});

Export.image.toAsset({
  image: compositeP2,
  description: 'RS04A_composite_P2',
  assetId: assetRoot + 'RS04A_composite_P2',
  region: region,
  crs: 'EPSG:3035',
  scale: 30,
  maxPixels: 1e13
});


// 5. PREVIEW

Map.centerObject(country, 7);

var rgb = {
  bands: ['red', 'green', 'blue'],
  min: 0.02,
  max: 0.35
};

//Map.addLayer(compositeP1, rgb, 'P1 RGB', false);
//Map.addLayer(compositeP2, rgb, 'P2 RGB', false);

print('04A: Run the two image-to-asset export tasks.');
