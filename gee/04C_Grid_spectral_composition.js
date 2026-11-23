// ============================================================================
// 04C_Grid_spectral_composition.js
//
// Project: Spectral Variation Hypothesis and bird beta diversity
//
// Purpose:
// Calculate the proportional composition of 30 multispectral classes
// within each 10 x 10 km Czech breeding bird atlas grid cell.
//
// Input assets:
//   RS04B_classes_P1
//   RS04B_classes_P2
//
// Output:
//   RS04C_multispectral_composition_grid.csv
//
// Periods:
//   P1 = 1985–1989 (Landsat 5 TM)
//   P2 = 2014–2017 (Landsat 8 OLI)
//
// Important:
//   - Both periods use the same 30-class k-means classification.
//   - Class proportions are calculated using histogram frequencies.
//   - Spectral coverage is calculated separately.
//   - Cells with low coverage are flagged, not automatically excluded.
// ============================================================================


// ============================================================================
// 1. SETTINGS
// ============================================================================
// Replace with your own Google Earth Engine project ID.
var geeProject = 'YOUR_GEE_PROJECT_ID';

var assetRoot = 'projects/' + geeProject + '/assets/';

var exportFolder = 'GEE_RS_revision';

var scale = 30;

var crs = 'EPSG:3035';

var nClusters = 30;

// Coverage threshold used for diagnostic purposes only.
// It does not automatically exclude grid cells.

var minimumCoverage = 0.80;


// ============================================================================
// 2. LOAD ATLAS GRID
// ============================================================================

var grid = ee.FeatureCollection(
  assetRoot + 'grid_clean'
);

// Czech Republic boundary.
// Used to define the potential area for valid spectral observations.

var country = ee.FeatureCollection(
  'FAO/GAUL/2015/level0'
).filter(
  ee.Filter.eq('ADM0_NAME', 'Czech Republic')
);

var region = country.geometry();

print('Number of atlas grid cells:', grid.size());


// ============================================================================
// 3. LOAD CLASSIFIED MULTISPECTRAL IMAGES
// ============================================================================

var classesP1 = ee.Image(
  assetRoot + 'RS04B_classes_P1'
).select('spectral_class');

var classesP2 = ee.Image(
  assetRoot + 'RS04B_classes_P2'
).select('spectral_class');

// Check the projection of both classified images.

print(
  'P1 image projection:',
  classesP1.projection()
);

print(
  'P2 image projection:',
  classesP2.projection()
);


// ============================================================================
// 4. FUNCTION: CALCULATE GRID-CELL SPECTRAL COMPOSITION
// ============================================================================

function summarizeClasses(classImage, period) {

  classImage = ee.Image(classImage);


  // ==========================================================================
  // 4.1 CLASS FREQUENCY HISTOGRAM
  // ==========================================================================

  // Rename the class band explicitly to ensure that
  // the histogram output can be retrieved consistently.

  var histogramImage = classImage.rename('histogram');

  // Calculate the frequency of each spectral class
  // within every atlas grid cell.

  var histFC = histogramImage.reduceRegions({

    collection: grid,

    reducer: ee.Reducer.frequencyHistogram(),

    scale: scale,

    crs: crs,

    tileScale: 4

  });


  // ==========================================================================
  // 4.2 VALID AND POTENTIAL PIXEL COUNTS
  // ==========================================================================

  // Valid pixels:
  // Pixels successfully assigned to one of the 30 spectral classes.

  var validImage = classImage
    .rename('valid_pixel');


  // Potential pixels:
  // Pixels located inside Czechia, irrespective of whether
  // they have valid multispectral information.

  var potentialImage = ee.Image.constant(1)
    .rename('potential_pixel')
    .clip(region);


  // Combine both images.

  var countImage = validImage.addBands(
    potentialImage
  );


  // Count valid and potential pixels for each atlas cell.

  var countFC = countImage.reduceRegions({

    collection: grid,

    reducer: ee.Reducer.count(),

    scale: scale,

    crs: crs,

    tileScale: 4

  });


  // ==========================================================================
  // 4.3 JOIN HISTOGRAM AND PIXEL COUNTS
  // ==========================================================================

  // Join results using siteID.
  // Each siteID must uniquely identify one atlas grid cell.

  var joined = ee.Join.saveFirst({

    matchKey: 'pixel_counts'

  }).apply({

    primary: histFC,

    secondary: countFC,

    condition: ee.Filter.equals({

      leftField: 'siteID',

      rightField: 'siteID'

    })

  });


  // ==========================================================================
  // 4.4 CALCULATE COMPOSITION FOR EACH GRID CELL
  // ==========================================================================

  var composition = ee.FeatureCollection(joined).map(function(f) {

    f = ee.Feature(f);


    // ------------------------------------------------------------------------
    // Retrieve valid and potential pixel counts
    // ------------------------------------------------------------------------

    var countFeature = ee.Feature(
      f.get('pixel_counts')
    );

    var valid = ee.Number(
      countFeature.get('valid_pixel')
    );

    var potential = ee.Number(
      countFeature.get('potential_pixel')
    );


    // ------------------------------------------------------------------------
    // Calculate valid spectral coverage
    // ------------------------------------------------------------------------

    var fraction = ee.Number(
      ee.Algorithms.If(

        potential.gt(0),

        valid.divide(potential),

        0

      )
    );


    // ------------------------------------------------------------------------
    // Retrieve spectral class histogram
    // ------------------------------------------------------------------------

    var hist = ee.Dictionary(
      ee.Algorithms.If(

        f.get('histogram'),

        f.get('histogram'),

        ee.Dictionary({})

      )
    );


    // ------------------------------------------------------------------------
    // Calculate total histogram frequency
    // ------------------------------------------------------------------------

    // IMPORTANT:
    // The sum of histogram frequencies is used as the denominator
    // for spectral class proportions.
    //
    // This ensures consistency between numerator and denominator,
    // including possible fractional contributions at cell boundaries.

    var histogramTotal = ee.Number(

      ee.List.sequence(0, nClusters - 1)

        .map(function(k) {

          var classKey = ee.Number(k).format('%d');

          return ee.Number(
            hist.get(classKey, 0)
          );

        })

        .reduce(ee.Reducer.sum())

    );


    // ------------------------------------------------------------------------
    // Create output feature
    // ------------------------------------------------------------------------

    var result = ee.Feature(null, {

      siteID: f.get('siteID'),

      period: period,

      valid_pixels: valid,

      potential_pixels: potential,

      valid_fraction: fraction,

      coverage_ok: fraction.gte(minimumCoverage),

      histogram_total: histogramTotal

    });


    // ------------------------------------------------------------------------
    // Calculate proportions for the 30 multispectral classes
    // ------------------------------------------------------------------------

    var classSum = ee.Number(0);

    // Weka k-means produces class IDs 0–29.

    for (var k = 0; k < nClusters; k++) {

      var classID = ee.Number(k);

      // Output column names:
      // spec_class_01, ..., spec_class_30.

      var className = ee.String('spec_class_')
        .cat(
          classID.add(1).format('%02d')
        );


      // Number or weighted frequency of pixels in class k.

      var classCount = ee.Number(

        hist.get(
          classID.format('%d'),
          0
        )

      );


      // Calculate proportion relative to all histogram frequencies.

      var proportion = ee.Number(

        ee.Algorithms.If(

          histogramTotal.gt(0),

          classCount.divide(histogramTotal),

          0

        )

      );


      // Add the proportion to the output feature.

      result = result.set(
        className,
        proportion
      );


      // Accumulate proportions for quality control.

      classSum = classSum.add(
        proportion
      );

    }


    // ------------------------------------------------------------------------
    // Add quality-control variables
    // ------------------------------------------------------------------------

    var classSumOK = ee.Algorithms.If(

      histogramTotal.gt(0),

      classSum.subtract(1).abs().lt(0.0001),

      true

    );


    result = result.set({

      class_sum: classSum,

      class_sum_ok: classSumOK,

      has_valid_spectral_data: histogramTotal.gt(0)

    });


    return result;

  });


  return composition;

}


// ============================================================================
// 5. CALCULATE P1 AND P2 COMPOSITIONS
// ============================================================================

print('Calculating P1 spectral composition...');

var compositionP1 = summarizeClasses(
  classesP1,
  'P1'
);


print('Calculating P2 spectral composition...');

var compositionP2 = summarizeClasses(
  classesP2,
  'P2'
);


// Merge both periods.

var compositionAll = compositionP1.merge(
  compositionP2
);


print(
  'P1 composition rows:',
  compositionP1.size()
);

print(
  'P2 composition rows:',
  compositionP2.size()
);

print(
  'Total composition rows:',
  compositionAll.size()
);


// ============================================================================
// 6. QUALITY CONTROL
// ============================================================================

// =========================================================================
// 6.1 CHECK CLASS PROPORTIONS
// =========================================================================

// Identify cells where the 30 proportions do not sum to 1.

var failedClassSum = compositionAll.filter(

  ee.Filter.eq(
    'class_sum_ok',
    false
  )

);

print(
  'Cells failing class-sum check:',
  failedClassSum.size()
);


// =========================================================================
// 6.2 CHECK CELLS WITHOUT VALID SPECTRAL DATA
// =========================================================================

var noValidPixelsP1 = compositionP1.filter(

  ee.Filter.eq(
    'has_valid_spectral_data',
    false
  )

);

var noValidPixelsP2 = compositionP2.filter(

  ee.Filter.eq(
    'has_valid_spectral_data',
    false
  )

);


print(
  'P1 cells without valid spectral data:',
  noValidPixelsP1.size()
);

print(
  'P2 cells without valid spectral data:',
  noValidPixelsP2.size()
);


// =========================================================================
// 6.3 CHECK SPECTRAL COVERAGE
// =========================================================================

// The 80% threshold is used only to describe coverage.
// Cells are not removed from the exported dataset.

var lowCoverageP1 = compositionP1.filter(

  ee.Filter.lt(
    'valid_fraction',
    minimumCoverage
  )

);

var lowCoverageP2 = compositionP2.filter(

  ee.Filter.lt(
    'valid_fraction',
    minimumCoverage
  )

);


print(
  'P1 cells with coverage below 80%:',
  lowCoverageP1.size()
);

print(
  'P2 cells with coverage below 80%:',
  lowCoverageP2.size()
);


// =========================================================================
// 6.4 PREVIEW
// =========================================================================

print(
  'Spectral composition preview:',
  compositionAll.limit(5)
);


// ============================================================================
// 7. DEFINE OUTPUT COLUMNS
// ============================================================================

// Generate class column names in JavaScript.

var spectralClassColumns = [];

for (var i = 1; i <= nClusters; i++) {

  var classNumber = ('0' + i).slice(-2);

  spectralClassColumns.push(
    'spec_class_' + classNumber
  );

}


// Metadata and quality-control columns.

var metadataColumns = [

  'siteID',

  'period',

  'valid_pixels',

  'potential_pixels',

  'valid_fraction',

  'coverage_ok',

  'has_valid_spectral_data',

  'histogram_total',

  'class_sum',

  'class_sum_ok'

];


// Final column order.

var outputColumns = metadataColumns.concat(
  spectralClassColumns
);


// ============================================================================
// 8. EXPORT FINAL TABLE
// ============================================================================

Export.table.toDrive({

  collection: compositionAll,

  description: 'RS04C_multispectral_composition_grid',

  folder: exportFolder,

  fileNamePrefix: 'RS04C_multispectral_composition_grid',

  fileFormat: 'CSV',

  selectors: outputColumns

});


print(
  '04C completed: export the final multispectral composition CSV.'
);