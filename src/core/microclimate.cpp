
#include "microclimate.h"

#include "resourceunit.h"
#include "species.h"
#include "tree.h"
#include "snag.h"
#include "deadtree.h"
#include "modelcontroller.h"
#include "dem.h"
#include "climate.h"

#include <cmath>
#include <algorithm>
#include <QTextStream>

Microclimate::MicroClimateSettings Microclimate::mSettings = {true, true, true, false};


Microclimate::Microclimate(const ResourceUnit *ru)
{
    mRU = ru;
    mCells = new MicroclimateCell[cHeightPerRU*cHeightPerRU];
    mIsSetup = false;
    // setup of effect switches (static variable)
    mSettings.barkbeetle_effect = GlobalSettings::instance()->settings().valueBool("model.climate.microclimate.barkbeetle");
    mSettings.decomposition_effect = GlobalSettings::instance()->settings().valueBool("model.climate.microclimate.decomposition");
    mSettings.establishment_effect = GlobalSettings::instance()->settings().valueBool("model.climate.microclimate.establishment");
    mSettings.sapling_growth_effect = GlobalSettings::instance()->settings().valueBool("model.climate.microclimate.saplingGrowth", false);
    
    mPNWCells = nullptr;
    
    if (Model::settings().microclimatePNW) {
      mPNWCells = new PNWMicroclimateCell[
      cHeightPerRU * cHeightPerRU
      ];
    }
}

Microclimate::~Microclimate()
{
    delete[] mCells;
    delete[] mPNWCells;
}

static PNWSeason pnwSeason(int month)
{
  // month is zero-based: January = 0
  
  if (month >= 2 && month <= 4)
    return PNWSeason::PNWSpring;
  
  if (month >= 5 && month <= 7)
    return PNWSeason::PNWSummer;
  
  if (month >= 8 && month <= 10)
    return PNWSeason::PNWFall;
  
  return PNWSeason::PNWWinter;
}

void Microclimate::calculateMonthlyClimatePNW()
{
  double sum_vpd[12] = {};
  double sum_trange[12] = {};
  double sum_tmin[12] = {};
  double sum_rad[12] = {};
  
  int n[12] = {};
  
  const ClimateDay *cday;
  
  for (cday = mRU->climate()->begin();
       cday != mRU->climate()->end(); ++cday) {
    
    // Convert calendar month (1-12) to array index (0-11).
    int month = cday->month - 1;
    
    sum_rad[month] += cday->radiation;
    sum_vpd[month] += cday->vpd;
    sum_trange[month] += cday->max_temperature - cday->min_temperature;
    sum_tmin[month] += cday->min_temperature;
    
    ++n[month];
  }
  
  for (int m=0; m<12; ++m) {
    
    if (n[m] == 0)
      throw IException("Missing monthly climate data.");
    
    mPNWClimate[m].rad = limit(sum_rad[m] / n[m], 1.5, 29.8);
    mPNWClimate[m].vpd = limit(sum_vpd[m] / n[m], 0.01, 2.3);
    mPNWClimate[m].trange = limit(sum_trange[m] / n[m], 1.3, 21.3);
    mPNWClimate[m].tmin = limit(sum_tmin[m] / n[m], -5.4, 16.4);
  }
}

void Microclimate::calculateCrownCoverPNW()
{
  Model *model = GlobalSettings::instance()->model();
  
  FloatGrid *crownGrid = model->pnwCrownGrid();
  
  if (!crownGrid)
    throw IException("PNW crown cover grid is not initialized.");
  
  // Calculate 10m crown cover
  for (int i=0; i<cHeightPerRU*cHeightPerRU; ++i) {
    
    PNWMicroclimateCell &c = mPNWCells[i];
    
    if (!c.valid) {
      c.canopy_cover_10 = 0.;
      continue;
    }
    
    QPointF p = cellCoord(i);
    
    QRectF cellRect(
        p.x() - 5.,
        p.y() - 5.,
        10.,
        10.
    );
    
    double covered_area = 0.;
    double valid_area = 0.;
    
    GridRunner<float> runner(crownGrid, cellRect);
    
    while (float *gv = runner.next()) {
      
      if (model->heightGridValue(
          runner.currentIndex().x(),
          runner.currentIndex().y()).isValid()) {
        
        valid_area += cPxSize * cPxSize;
        
        if (*gv >= 0.5f)
          covered_area += cPxSize * cPxSize;
      }
    }
    
    c.canopy_cover_10 =
      valid_area > 0.
      ? limit(covered_area / valid_area, 0., 1.)
        : 0.;
  }
  
  // Calculate 100m crown cover
  double covered_area = 0.;
  
  GridRunner<float> runner(
      crownGrid,
      mRU->boundingBox()
  );
  
  while (float *gv = runner.next()) {
    
    if (model->heightGridValue(
        runner.currentIndex().x(),
        runner.currentIndex().y()).isValid()) {
      
      if (*gv >= 0.5f)
        covered_area += cPxSize * cPxSize;
    }
  }
  
  double crown_cover_ru = 0.;
  
  if (mRU->stockableArea() > 0.) {
    crown_cover_ru =
      limit(covered_area / mRU->stockableArea(), 0., 1.);
  }
  
  // Assign RU-level value to all 10m cells
  for (int i=0; i<cHeightPerRU*cHeightPerRU; ++i) {
    
    mPNWCells[i].canopy_cover_100 = crown_cover_ru;
  }
}

void Microclimate::calculateSnagsPNW(double live_biomass_kg)
{
  double snag_biomass_kg = 0.;
  
  const QVector<DeadTree> &deadTrees =
    mRU->snag()->deadTrees();
  
  for (const DeadTree &tree : deadTrees) {
    
    // Include only standing snags >=25 cm DBH.
    if (!tree.isStanding())
      continue;
    
    if (tree.dbh() < 25.)
      continue;
    
    // Current remaining stem biomass, in kg.
    snag_biomass_kg += tree.biomass();
  }
  
  // Proportion of total standing live + large-snag biomass.
  const double total_biomass_kg = snag_biomass_kg + live_biomass_kg;
  
  const double snag_prop =
    total_biomass_kg > 0.
    ? snag_biomass_kg / total_biomass_kg
    : 0.;
  
  // Both predictors are calculated at RU resolution.
  for (int i=0; i<cHeightPerRU*cHeightPerRU; ++i) {
    
    mPNWCells[i].snag_biomass_100 = limit(snag_biomass_kg, 235., 86824.);
    mPNWCells[i].snag_prop_100 = snag_prop;
  }
}

void Microclimate::calculateVegetation()
{
  if (Model::settings().microclimatePNW) {
    calculateVegetationPNW();
  } else {
    calculateVegetationBase();
  }
}

void Microclimate::calculateVegetationBase()
{
    QVector<double> ba_total(cHeightPerRU*cHeightPerRU, 0.);
    QVector<double> lai_total(cHeightPerRU*cHeightPerRU, 0.);
    QVector<double> shade_tol(cHeightPerRU*cHeightPerRU, 0.);

    if (!mIsSetup)
        // calculate (only once) northness and other factors that only depend on elevation model
        calculateFixedFactors();

    // loop over trees and calculate aggregate values
    for ( QVector<Tree>::const_iterator t = mRU->constTrees().constBegin(); t != mRU->constTrees().constEnd(); ++t) {
        int idx = cellIndex(t->position());
        ba_total[idx] += t->basalArea();
        lai_total[idx] += t->leafArea();
        // shade-tolerance uses species parameter light response class
        shade_tol[idx] += t->species()->lightResponseClass() * t->basalArea();
    }

    // now write back to the microclimate store
    for (int i=0;i<cHeightPerRU*cHeightPerRU; ++i) {
        double lai = limit(lai_total[i] / cHeightPixelArea, 0.3, 9.4); // m2/m2
        double stol = limit(ba_total[i] > 0. ? shade_tol[i] / ba_total[i] : 0., 1., 5.);
        cell(i).setLAI( lai ); // calculate m2/m2
        cell(i).setShadeToleranceMean( stol);
    }

    // do additionally calculate and buffer values on RU resolution for performance reasons
    calculateRUMeanValuesBase();

}

void Microclimate::calculateVegetationPNW()
{
  const int nCells = cHeightPerRU * cHeightPerRU;
  
  QVector<double> ba_total(nCells, 0.);
  QVector<double> lai_total(nCells, 0.);
  QVector<double> biomass_total(nCells, 0.);
  
  QVector<double> height_total(nCells, 0.);
  QVector<double> height_sq_total(nCells, 0.);
  QVector<double> height_max(nCells, 0.);
  
  QVector<double> shade_total(nCells, 0.);
  QVector<double> shade_sq_total(nCells, 0.);
  
  QVector<double> form_total(nCells, 0.);
  QVector<double> form_sq_total(nCells, 0.);
  
  QVector<double> decid_ba(nCells, 0.);
  QVector<int> tree_count(nCells, 0);
  
  if (!mIsSetup)
    calculateFixedFactorsPNW();
  
  // Tree aggregation
  for (QVector<Tree>::const_iterator t = mRU->constTrees().constBegin(); t != mRU->constTrees().constEnd(); ++t) {
    
    int idx = cellIndex(t->position());
    double ba = t->basalArea();
    double height = t->height();
    double biomass = t->biomassStem() + t->biomassBranch(); 
    double shade = t->species()->lightResponseClass();
    double form = t->species()->formFactor();
    
    ba_total[idx] += ba;
    lai_total[idx] += t->leafArea();
    biomass_total[idx] += biomass;
    height_total[idx] += height;
    height_sq_total[idx] += height * height;
    height_max[idx] = std::max(height_max[idx], height);
    shade_total[idx] += shade * ba;
    shade_sq_total[idx] += shade * shade * ba;
    form_total[idx] += form * ba;
    form_sq_total[idx] += form * form * ba;
    
    if (!t->species()->isConiferous())
      decid_ba[idx] += ba;
    
    tree_count[idx]++;
  }
  
  for (int i=0; i<nCells; ++i) {
    
    PNWMicroclimateCell &c = mPNWCells[i];
    c.lai_10 = limit(lai_total[i] / cHeightPixelArea, 0., 12.);
    c.live_biomass_10 = limit(biomass_total[i], 0., 7281.);
    c.live_ba_10 = limit(ba_total[i], 0., 0.01035); 
    c.ht_max_10 = limit(height_max[i], 0., 78.);
    c.live_density_10 = limit(tree_count[i], 0, 29);
    c.decid_prop_10 = limit(decid_ba[i] / ba_total[i], 0., 0.34);
    
    if (ba_total[i] > 0.) {
      
      double shade_mean = shade_total[i] / ba_total[i];
      
      double shade_var =
        shade_sq_total[i] / ba_total[i]
      - shade_mean * shade_mean;
      
      c.shade_sd_10 = limit(sqrt(std::max(0., shade_var)), 0.08291, 1.0814);
      c.form_mean_10 = limit(form_total[i] / ba_total[i], 0.50, 0.57); 
      c.shade_mean_10 = limit(shade_total[i] / ba_total[i], 2.7, 4.2);
    }
  }
  
  double ru_leaf_area = 0.;
  double ru_biomass = 0.;
  double ru_basal_area = 0.;
  double ru_decid_ba = 0.;
  double ru_height_sum = 0.;
  double ru_height_sq_sum = 0.;
  double ru_height_max = 0.;
  double ru_shade_sum = 0.;
  double ru_form_sum = 0.;
  double ru_form_sq_sum = 0.;
  
  int ru_tree_count = 0;
  
  for (int i=0; i<nCells; ++i) {
    
    ru_leaf_area += lai_total[i];
    ru_biomass += biomass_total[i];
    ru_basal_area += ba_total[i];
    ru_decid_ba += decid_ba[i];
    ru_height_sum += height_total[i];
    ru_height_sq_sum += height_sq_total[i];
    ru_height_max = std::max(ru_height_max, height_max[i]);
    ru_shade_sum += shade_total[i];
    ru_form_sum += form_total[i];
    ru_form_sq_sum += form_sq_total[i];
    ru_tree_count += tree_count[i];
  }
  
  for (int i=0; i<nCells; ++i) {
    
    PNWMicroclimateCell &c = mPNWCells[i];
    c.lai_100 = limit(ru_leaf_area / 10000., 0., 7.7);
    c.live_biomass_100 = limit(ru_biomass, 0., 622107.);
    c.live_density_100 = limit(ru_tree_count, 0, 1702);
    c.ht_max_100 = limit(ru_height_max, 0., 92.);
    c.live_ba_100 = limit(ru_basal_area, 0., 84.);
    
    if (ru_tree_count > 0) {
      
      c.ht_mean_100 = limit(ru_height_sum / ru_tree_count, 0., 46.);
      
      double height_var = ru_height_sq_sum / ru_tree_count
      - c.ht_mean_100 * c.ht_mean_100;
      
      c.ht_sd_100 = limit(sqrt(std::max(0., height_var)), 0., 23.);
    }
    
    if (ru_basal_area > 0.) {
      
      c.decid_prop_100 = limit(ru_decid_ba / ru_basal_area, 0., 0.2);
      c.shade_mean_100 = limit(ru_shade_sum / ru_basal_area, 2.8, 4.1);
      
      double form_mean = ru_form_sum / ru_basal_area;
      
      double form_var =
        ru_form_sq_sum / ru_basal_area
      - form_mean * form_mean;
      
      c.form_sd_100 = limit(sqrt(std::max(0., form_var)), 0.013, 0.98);
    }
  }
  
  // Calculate 10m and 100m canopy cover
  calculateCrownCoverPNW();
  
  // Calculate snag biomass and proportion
  calculateSnagsPNW(ru_biomass);
  
  calculateMonthlyClimatePNW();
  calculateRUMeanValuesPNW();
}

void Microclimate::calculateRUMeanValuesBase()
{


    // run over the year
    double buffer_min;
    double buffer_max;
    int n;
    const ClimateDay *cday;
    double mean_tmin[12];
    double mean_tmax[12];

    for (int i=0;i<12;++i) {
        mean_tmin[i] = 0.;
        mean_tmax[i] = 0.;
    }
    // calculate mean min / max temperature
    for (cday = mRU->climate()->begin(); cday != mRU->climate()->end(); ++cday) {
        mean_tmin[cday->month - 1] += cday->min_temperature;
        mean_tmax[cday->month - 1] += cday->max_temperature;
    }
    for (int i=0;i<12;++i) {
        mean_tmin[i] /= mRU->climate()->days(i);
        mean_tmax[i] /= mRU->climate()->days(i);
        // limit to values in statistical model
        mean_tmin[i] = limit(mean_tmin[i], -12.4, 16.5);
        mean_tmax[i] = limit(mean_tmax[i], -5.4, 44.9);
    }

    // run calculations
    for (int m=0;m<12;++m) {
        // loop over all cells and calculate buffering
        buffer_min=0.;
        buffer_max=0.;
        n=0;
        for (int i=0;i < cHeightPerRU*cHeightPerRU; ++i) {
            if (mCells[i].valid()) {

                buffer_min += mCells[i].minimumMicroclimateBuffering(mean_tmin[m]);
                buffer_max += mCells[i].maximumMicroclimateBuffering(mean_tmax[m]);
                ++n;
            }
        }

        // calculate mean values for RU and save for later
        buffer_min = n>0 ? buffer_min / n : 0.;
        buffer_max = n>0 ? buffer_max / n : 0.;
        if (abs(buffer_min) > 15 || abs(buffer_max)>15) {
            qDebug() << "Microclimate: dubious buffering: RU: " << mRU->id() << ", buffer_min:" << buffer_min << ", buffermax:" << buffer_max;
            buffer_min = 0.;
            buffer_max = 0.; // just make sure nothing bad happens downstream
        }
        // make sure that min-temp is not exceeding max temp of the month
        //double buffer_mean = (buffer_min + buffer_max) / 2.;
        //if (buffer_min > buffer_max) {
        //    buffer_min = buffer_mean;
        //    buffer_max = buffer_mean;
        //}


        mRUvalues[m] = QPair<float, float>(static_cast<float>(buffer_min),
                                             static_cast<float>(buffer_max));

    }

}

double Microclimate::minimumMicroclimateBufferingRU(int month) const
{
    return mRUvalues[month].first;
}


double Microclimate::maximumMicroclimateBufferingRU(int month) const
{
    return mRUvalues[month].second;
 }

double Microclimate::meanMicroclimateBufferingRU(int month) const
{
    // calculate mean value of min and max buffering
    double buffer = ( minimumMicroclimateBufferingRU(month) +
                     maximumMicroclimateBufferingRU(month) ) / 2.;
    return buffer;
}



int Microclimate::cellIndex(const QPointF &coord) const
{
    // convert to index
    QPointF local = coord - mRU->boundingBox().topLeft();
    Q_ASSERT(local.x()>=0 && local.x()<100 && local.y()>=0 && local.y() < 100);

    int index = ( int( local.y() / cHeightPerRU) ) * cHeightPerRU + ( int( local.x() / cHeightPerRU ) );
    return index;
}

QPointF Microclimate::cellCoord(int index) const
{
    QPointF local( ( (index % cHeightPerRU) + 0.5) * cHeightPerRU, ((index/cHeightPerRU) + 0.5) * cHeightPerRU );
    return local + mRU->boundingBox().topLeft();
}

void Microclimate::calculateFixedFactorsPNW()
{
  const DEM *dem = GlobalSettings::instance()->model()->dem();
  
  if (!dem)
    throw IException(
        "The PNW Microclimate module requires a DEM.");
  
  HeightGrid *hg = GlobalSettings::instance()->model()->heightGrid();
  
  for (int i=0; i<cHeightPerRU*cHeightPerRU; ++i) {
    
    QPointF p = cellCoord(i);
    
    PNWMicroclimateCell &c = mPNWCells[i];
    
    // Check whether this is a valid, stockable cell.
    if (!hg->constValueAt(p).isValid()) {
      c.valid = false;
      continue;
    }
    
    c.valid = true;
    
    // ---------------------------------
    // Elevation
    // ---------------------------------
    
    c.elevation_mean_10 = limit(dem->elevationMean(p, 10), 459., 1527.);
    c.elevation_mean_100 = limit(dem->elevationMean(p, 100), 476., 1525.);
    c.elevation_mean_500 = limit(dem->elevationMean(p, 500), 503., 1465.);
    c.elevation_mean_250 = limit(dem->elevationMean(p, 250), 489., 1512.);
    c.elevation_sd_500 = limit(dem->elevationSD(p, 500), 23., 118.);
    
    // ---------------------------------
    // Slope
    // ---------------------------------
    
    c.slope_mean_100 = limit(dem->slopeMean(p, 100), 5.6, 37.6);
    c.slope_mean_250 = limit(dem->slopeMean(p, 250), 8.8, 34.9);
    c.slope_sd_100 = limit(dem->slopeSD(p, 100), 0.96, 12.7);
    c.slope_sd_250 = limit(dem->slopeSD(p, 250), 1.49, 12.9);
    
    // ---------------------------------
    // Northness
    // ---------------------------------
    
    c.northness_mean_10 = dem->northness(p, 10);
    c.northness_mean_100 = dem->northness(p, 100);
    c.northness_mean_250 = dem->northness(p, 250);
    c.northness_sd_100 = dem->northnessSD(p, 100);
    c.northness_sd_250 = dem->northnessSD(p, 250);
    c.northness_sd_500 = dem->northnessSD(p, 500);
    
    // ---------------------------------
    // Eastness
    // ---------------------------------
    
    c.eastness_mean_10 = dem->eastness(p, 10);
    c.eastness_mean_100 = dem->eastness(p, 100);
    c.eastness_mean_500 = dem->eastness(p, 500);
    c.eastness_sd_500 = dem->eastnessSD(p, 500);
    
    // ---------------------------------
    // TPI
    // ---------------------------------
    
    c.tpi_100 = limit(dem->topographicPositionIndex(p, 100), -20., 28.);
    c.tpi_250 = limit(dem->topographicPositionIndex(p, 250), -45., 59.);
    c.tpi_500 = limit(dem->topographicPositionIndex(p, 500), -70., 113.);
    
    // ---------------------------------
    // HPI
    // ---------------------------------
    
    // HPI: landscape-position index
    // Derived from an external 100m raster,
    // sampled onto the 10m DEM grid.
    
    // 100m neighborhood
    DEM::NeighborhoodStats hpi100 = dem->hpiStats(p, 100);
    c.hpi_mean_100 = hpi100.mean;
    
    // 250m neighborhood
    DEM::NeighborhoodStats hpi250 = dem->hpiStats(p, 250);
    c.hpi_mean_250 = hpi250.mean;
    c.hpi_sd_250 = hpi250.sd;
    
    // 500m neighborhood
    DEM::NeighborhoodStats hpi500 = dem->hpiStats(p, 500);
    c.hpi_mean_500 = hpi500.mean;
    c.hpi_sd_500 = hpi500.sd;
    
    // 10m neighborhood
    DEM::NeighborhoodStats hpi10 = dem->hpiStats(p, 10);
    c.hpi_sd_10 = hpi10.sd;
  }
  
  mIsSetup = true;
}


void Microclimate::calculateFixedFactors()
{
    if (!GlobalSettings::instance()->model()->dem())
        throw IException("The iLand Microclimate module requires a digital elevation model (DEM).");

    // extract fixed factors from DEM
    const DEM *dem =  GlobalSettings::instance()->model()->dem();

    HeightGrid *hg = GlobalSettings::instance()->model()->heightGrid();

    for (int i=0;i<cHeightPerRU*cHeightPerRU; ++i) {
        QPointF p = cellCoord(i);

        double aspect = dem->aspectGrid()->constValueAt(p)*M_PI / 180.;
        double northness = cos(aspect);

        // slope
        //double slope = dem->slopeGrid()->constValueAt(p); // percentage of degrees, i.e. 1 = 45 degrees
        //slope = atan(slope) * 180./M_PI; // convert degree, thanks Kristin for spotting the error in a previous version

        // topographic position
        const int radius = 500;
        double tpi = dem->topographicPositionIndex(p, radius);

        // limit values to range of predictors in statistical model
        //northness = limit(northness, -1, 1)
        tpi = limit(tpi, -105., 67.);

        cell(i).setNorthness(northness);
        cell(i).setTopographicPositionIndex(tpi);

        // we only process cells that are stockable
        if (!hg->constValueAt(p).isValid())
            cell(i).setInvalid();

    }

    mIsSetup = true;
}

MicroclimateVisualizer *MicroclimateVisualizer::mVisualizer = nullptr;

MicroclimateVisualizer::MicroclimateVisualizer(QObject *parent)
    :QObject(parent)
{
    Q_UNUSED(parent);
}

MicroclimateVisualizer::~MicroclimateVisualizer()
{
    GlobalSettings::instance()->controller()->removePaintLayers(mVisualizer);
    mVisualizer = nullptr;
}

void MicroclimateVisualizer::setupVisualization()
{
    // add agent to UI
    if (mVisualizer)
        delete mVisualizer;

    mVisualizer = new MicroclimateVisualizer();

    QStringList varlist = {"Microclimate - LAI", "Microclimate - ShadeTol", // 0,1
                           "Microclimate - TPI", "Microclimate - Northness",  // 2,3
                           "Microclimate - Min.Buffer(June)", "Microclimate - Min.Buffer(Dec)", // 4,5
                           "Microclimate - Max.Buffer(June)", "Microclimate - Max.Buffer(Dec)"};  // 6,7

    QVector<GridViewType> paint_types = {GridViewTurbo, GridViewTurbo, GridViewTurbo,
                                         GridViewTurbo, GridViewTurbo,
                                         GridViewTurbo, GridViewTurbo,
                                         GridViewTurbo, GridViewTurbo};
    GlobalSettings::instance()->controller()->addPaintLayers(mVisualizer, varlist, paint_types);

}

Grid<double> *MicroclimateVisualizer::paintGrid(QString what, QStringList &names, QStringList &colors)
{
    Q_UNUSED(names)
    Q_UNUSED(colors)
  
    if (mGrid.isEmpty()) {
        // setup grid with the dimensions of the iLand height grid
        mGrid.setup(GlobalSettings::instance()->model()->heightGrid()->metricRect(),
                    GlobalSettings::instance()->model()->heightGrid()->cellsize());
        mGrid.wipe(0.);
    }
    int index = 0;
    if (what == "Microclimate - LAI") index = 0;
    if (what == "Microclimate - ShadeTol") index = 1;
    if (what == "Microclimate - TPI") index = 2;
    if (what == "Microclimate - Northness") index = 3;
    if (what == "Microclimate - Min.Buffer(June)") index=4;
    if (what == "Microclimate - Min.Buffer(Dec)") index=5;
    if (what == "Microclimate - Max.Buffer(June)") index=6;
    if (what == "Microclimate - Max.Buffer(Dec)") index=7;

    // fill the grid with the expected variable

    foreach (ResourceUnit *ru, GlobalSettings::instance()->model()->ruList()) {
        const Microclimate *clim = ru->microClimate();
        GridRunner<double> runner(mGrid, ru->boundingBox());
        int cell_index = 0;
        double value;
        while (double *gridptr = runner.next()) {
            switch (index) {
            case 0: value = clim->constCell(cell_index).LAI(); break;
            case 1: value = clim->constCell(cell_index).shadeToleranceMean(); break;
            case 2: value = clim->constCell(cell_index).topographicPositionIndex(); break;
            case 3: value = clim->constCell(cell_index).northness(); break;
                // buffering capacity: minimum summer
            case 4:
              value = clim->cellMicroclimateBuffering(
                cell_index, 5, false);
              break;
                
            case 5:
              value = clim->cellMicroclimateBuffering(
                cell_index, 11, false);
              break;
                
            case 6:
              value = clim->cellMicroclimateBuffering(
                cell_index, 5, true);
              break;
                
            case 7:
              value = clim->cellMicroclimateBuffering(
                cell_index, 11, true);
              break;
            }

            *gridptr = value;
            ++cell_index;
        }
    }
    return &mGrid;
}

Grid<double> *MicroclimateVisualizer::grid(QString what, int month)
{
    Grid<double> *grid = new Grid<double>(GlobalSettings::instance()->model()->heightGrid()->metricRect(),
                                         GlobalSettings::instance()->model()->heightGrid()->cellsize());
  
    grid->wipe(0.);
    int index = -1;
    if (what == "LAI") index = 0;
    if (what == "ShadeTol") index = 1;
    if (what == "TPI") index = 2;
    if (what == "Northness") index = 3;
    if (what == "MinTBuffer") index=4;
    if (what == "MaxTBuffer") index=5;

    if (index < 0)
        throw IException("Microclimate: invalid grid name");


    // fill the grid with the expected variable

    foreach (ResourceUnit *ru, GlobalSettings::instance()->model()->ruList()) {
        const Microclimate *clim = ru->microClimate();
        GridRunner<double> runner(grid, ru->boundingBox());
        int cell_index = 0;
        double value;
        while (double *gridptr = runner.next()) {
            switch (index) {
            case 0: value = clim->constCell(cell_index).LAI(); break;
            case 1: value = clim->constCell(cell_index).shadeToleranceMean(); break;
            case 2: value = clim->constCell(cell_index).topographicPositionIndex(); break;
            case 3: value = clim->constCell(cell_index).northness(); break;
            case 4:
              value = clim->cellMicroclimateBuffering(
                cell_index, month, false);
              break;
                
            case 5:
              value = clim->cellMicroclimateBuffering(
                cell_index, month, true);
              break;
            }

            *gridptr = value;
            ++cell_index;
        }
    }
    return grid;
}

MicroclimateCell::MicroclimateCell(double lai,
                                   double shade_tol,
                                   double tpi,
                                   double northness)
{
    setLAI(lai);
    setShadeToleranceMean(shade_tol);
    setTopographicPositionIndex(tpi);
    setNorthness(northness);
}

//double MicroclimateCell::growingSeasonIndex(const ResourceUnit *ru, int dayofyear) const
//{
//    const int pheno_broadleaved = 1;
//    const Phenology &pheno = ru->climate()->phenology(pheno_broadleaved );

//    int rDay, rMonth;
//    ru->climate()->toDate(dayofyear, &rDay, &rMonth);

//    double gsi = pheno.monthArray()[rMonth];
//    return gsi;
//}

double MicroclimateCell::minimumMicroclimateBuffering(const ResourceUnit *ru, int month) const
{
    Q_ASSERT(month>=0 && month<12);
    int n_days = ru->climate()->days(month);
    double mean_temp = 0.;
    for (int i=0;i< n_days;++i)
        mean_temp += ru->climate()->day(month, i)->min_temperature;
    mean_temp /= static_cast<double>(n_days);

    return minimumMicroclimateBuffering( mean_temp);
}

double MicroclimateCell::maximumMicroclimateBuffering(const ResourceUnit *ru, int month) const
{
    Q_ASSERT(month>=0 && month<12);
    int n_days = ru->climate()->days(month);
    double mean_temp = 0.;
    for (int i=0;i< n_days;++i)
        mean_temp += ru->climate()->day(month, i)->max_temperature;
    mean_temp /= static_cast<double>(n_days);

    return maximumMicroclimateBuffering(mean_temp);
}

double MicroclimateCell::minimumMicroclimateBuffering(double macro_t_min) const
{
    // old: "Minimum temperature buffer ~ -1.7157325 - 0.0187969*North + 0.0161997*RelEmin500 + 0.0890564*lai + 0.3414672*stol + 0.8302521*GSI + 0.0208083*prop_evergreen - 0.0107308*GSI:prop_evergreen"
    // Buffer_minT = 0.6077 – 0.0088 * Macroclimate_minT + 0.3548 * Northness  + 0.0872 * Slope + 0.0202 * TPI - 0.0330 * LAI + 0.0502 * STol – 0.7601 * Evergreen – 0.8385 * GSI:Evergreen
    // version nov 2023: Tminbuffer = 1.4570 - 0.0248 × Tminmacroclimate + 0.2627 × Northness + 0.0158 × TPI + 0.0227 × LAI - 0.2031 × STol
    double buf = 1.4570 +
                 -0.0248 *macro_t_min +
                 0.2627*northness() +
                 0.0158*topographicPositionIndex() +
                 0.0227*LAI() +
                 -0.2031*shadeToleranceMean() ;
    if (abs(buf)>10)
        buf=0;
    return buf;

}

double MicroclimateCell::maximumMicroclimateBuffering(double macro_t_max) const
{
    // old: "Maximum temperature buffer ~ 1.9058391 - 0.2528409*North - 0.0027037*RelEmin500 - 0.1549061*lai - 0.3806543*stol - 1.2863341*GSI - 0.8070951*prop_evergreen + 0.5004421*GSI:prop_evergreen"
    // Buffer_maxT = 2.7839 – 0.2729 * Macroclimate_maxT - 0.5403 * Northness  - 0.1127 * Slope + 0.0155 * TPI – 0.3182 * LAI + 0.1403 * STol – 1.1039 * Evergreen + 6.9670 * GSI:Evergreen
    // version nov 23: Tmaxbuffer = 0.9767 - 0.1932 × Tmaxmacroclimate - 0.5729 × Northness + 0.0140 × TPI - 0.3948 × LAI + 0.4419 × STol
    double buf = 0.9767 +
                 -0.1932*macro_t_max +
                 -0.5729*northness() +
                 0.0140*topographicPositionIndex() +
                 -0.3948*LAI() +
                 0.4419*shadeToleranceMean();

    if (abs(buf)>10)
        buf=0;
    return buf;
}

double Microclimate::maximumMicroclimateBufferingPNW(
    const PNWMicroclimateCell &c,
    PNWSeason season,
    int month) const
{
  const PNWMonthlyClimate &cl = mPNWClimate[month];
  
  double buffer = 0.;
  
  switch (season) {
  
  case PNWSeason::PNWSpring:
    
    buffer =
      11.07632 +
      0.1409 * cl.tmin +
      -1.3828 * c.hpi_mean_250 +
      -0.001912 * c.elevation_mean_500 +
      0.02947 * c.slope_mean_100 +
      -0.6305 * c.northness_mean_10 +
      -0.4619 * c.eastness_mean_100 +
      2.4164 * c.hpi_sd_500 +
      -0.04817 * c.slope_sd_100 + 
      -0.5251 * c.northness_sd_250 +
      -1.7801 * c.eastness_sd_500 +
      0.01219 * c.tpi_500 +
      -0.008975 * c.ht_mean_100 +
      -0.03649 * c.ht_sd_100 +
      -0.1646 * c.lai_100 +
      -1.9713 * c.canopy_cover_100 +
      0.000007044 * c.snag_biomass_100 +
      -0.00009174 * c.live_biomass_10 +
      -0.0002775 * c.live_density_100 +
      3.9952 * c.decid_prop_100 +
      -0.4595 * c.shade_sd_10 +
      -10.6015 * c.form_mean_10 +
      -9.1291 * c.form_sd_100;
    break;
    
  case PNWSeason::PNWSummer:
    
    buffer =
      16.04841 +
      -1.0082 * cl.vpd +
      -0.8384 * c.hpi_mean_500
      -0.001139 * c.elevation_mean_500 +
      0.02065 * c.slope_mean_100 +
      -0.8996 * c.northness_mean_100 +
      -0.5501 * c.eastness_mean_100 +
      2.4658 * c.hpi_sd_10 +
      -0.04065 * c.slope_sd_100 +
      0.3313 * c.northness_sd_500 +
      -1.7484 * c.eastness_sd_500 +
      0.02620 * c.tpi_100 +
      0.003906 * c.ht_max_10 +
      -0.008699 * c.ht_mean_100 +
      -0.01824 * c.ht_sd_100 +
      -0.3447 * c.lai_100 +
      -2.0033 * c.canopy_cover_100 +
      0.000004990 * c.snag_biomass_100 +
      -0.00002170 * c.live_biomass_10 +
      -0.007913 * c.live_density_10 +
      -1.3386 * c.decid_prop_10 +
      -0.2073 * c.shade_sd_10 +
      -17.9535 * c.form_mean_10 +
      -12.7466 * c.form_sd_100;
    break;
    
  case PNWSeason::PNWFall:
    
    buffer =
      2.8090 +
      -0.09543 * cl.trange +
      -1.1207 * c.hpi_mean_250 +
      -0.001461 * c.elevation_mean_100 +
      0.04715 * c.slope_mean_100 +
      -1.1343 * c.northness_mean_100 +
      -1.0123 * c.eastness_mean_500 +
      3.7069 * c.hpi_sd_500 +
      -0.04727 * c.slope_sd_100 +
      -0.7310 * c.northness_sd_250 +
      0.01577 * c.tpi_500 +
      -0.03809 * c.ht_sd_100 +
      -2.5262 * c.canopy_cover_100 +
      0.000002673 * c.snag_biomass_100 + 
      -9.3188 * c.form_sd_100;
    break;
    
  case PNWSeason::PNWWinter:
    
    buffer =
      5.5742 +
      -0.3749 * cl.trange +
      -0.8323 * c.hpi_mean_250 +
      -0.002287 * c.elevation_mean_100 +
      0.04653 * c.slope_mean_100 +
      -0.7797 * c.northness_mean_250 +
      3.1134 * c.hpi_sd_500 +
      0.005172 * c.elevation_sd_500 +
      -0.02841 * c.slope_sd_100 +
      -0.6006 * c.northness_sd_100 +
      -2.3058 * c.eastness_sd_500 +
      0.01699 * c.tpi_500 +
      -0.01075 * c.ht_max_10 +
      0.03198 * c.ht_mean_100 +
      -0.05421 * c.ht_sd_100 +
      -3.4561 * c.canopy_cover_100 +
      -0.0000001218 * c.snag_biomass_100 +
      -0.00008707 * c.live_biomass_10 +
      -0.0005399 * c.live_density_100 +
      0.01088 * c.live_ba_100 +
      0.6895 * c.shade_mean_10 +
      -1.1622 * c.shade_sd_10;
    break;
    
  default:
    throw IException("Invalid PNW season.");
  }
  
  return buffer;
}

double Microclimate::minimumMicroclimateBufferingPNW(
    const PNWMicroclimateCell &c,
    PNWSeason season,
    int month) const
{
  const PNWMonthlyClimate &cl = mPNWClimate[month];
  
  double buffer = 0.;
  
  switch (season) {
  
  case PNWSeason::PNWSpring:
    
    buffer =
      -0.8840 +
      0.09854 * cl.trange +
      0.001085 * c.elevation_mean_250 +
      0.044878 * c.slope_mean_250 +
      -1.5303 * c.hpi_sd_250 +
      -0.9628 * c.northness_sd_250 +
      -1.8353 * c.eastness_sd_500 +
      0.005252 * c.tpi_500 +
      0.1610 * c.lai_100 +
      0.4262 * c.canopy_cover_100 +
      0.000001473 * c.snag_biomass_100 +
      -0.8111 * c.shade_sd_10 +
      5.6111 * c.form_sd_100;
    break;
    
  case PNWSeason::PNWSummer:
    
    buffer =
      1.06468 +
      -0.09950 * cl.tmin +
      0.001080 * c.elevation_mean_100 +
      0.02956 * c.slope_mean_250 +
      -1.2895 * c.northness_sd_250 +
      -2.3779 * c.eastness_sd_500 +
      0.006786 * c.tpi_500 +
      0.03198 * c.ht_mean_100 +
      -0.03021 * c.ht_sd_100 +
      0.1663 * c.lai_100 +
      0.3874 * c.canopy_cover_10 +
      0.0000006244 * c.snag_biomass_100 +
      -0.5887 * c.shade_sd_10 +
      7.1781 * c.form_sd_100;
    break;
    
  case PNWSeason::PNWFall:
    
    buffer =
      -0.4523 +
      0.06391 * cl.trange +
      0.001039 * c.elevation_mean_250 +
      0.03101 * c.slope_mean_250 +
      -1.1990 * c.northness_sd_250 +
      -2.2178 * c.eastness_sd_500 +
      0.006988 * c.tpi_500 +
      0.02567 * c.ht_mean_100 +
      -0.02196 * c.ht_sd_100 +
      0.1585 * c.lai_100 +
      0.2577 * c.canopy_cover_10 +
      0.0000004951 * c.snag_biomass_100 +
      -0.4804 * c.shade_sd_10;
    break;
    
  case PNWSeason::PNWWinter:
    
    buffer =
      -0.8478 +
      0.1844 * cl.trange +
      0.01163 * c.slope_mean_100 +
      -0.1908 * c.northness_mean_250 +
      0.08424 * c.eastness_mean_10 +
      0.01136 * c.elevation_sd_500 +
      -0.3244 * c.northness_sd_100 +
      -1.7717 * c.eastness_sd_500 +
      0.006020 * c.tpi_500 +
      0.01975 * c.ht_mean_100 +
      -0.02857 * c.ht_sd_100 +
      0.1137 * c.lai_100 +
      -0.8550 * c.canopy_cover_100 +
      -0.0000006753 * c.snag_biomass_100 +
      -0.0002274 * c.live_density_100 +
      0.3992 * c.shade_mean_100 +
      -0.5936 * c.shade_sd_10;
    break;
    
  default:
    throw IException("Invalid PNW season.");
  }
  
  return buffer;
}

void Microclimate::calculateRUMeanValuesPNW()
{
  // Calculate each month separately
  for (int month=0; month<12; ++month) {
    
    PNWSeason season = pnwSeason(month);
    
    double buffer_min = 0.;
    double buffer_max = 0.;
    int n = 0;
    
    for (int i=0; i<cHeightPerRU*cHeightPerRU; ++i) {
      
      if (mPNWCells[i].valid) {
        
        buffer_min +=
          minimumMicroclimateBufferingPNW(
            mPNWCells[i], season, month);
        
        buffer_max +=
          maximumMicroclimateBufferingPNW(
            mPNWCells[i], season, month);
        
        ++n;
      }
    }
    
    buffer_min = n>0 ? buffer_min / n : 0.;
    buffer_max = n>0 ? buffer_max / n : 0.;
    
    // Check for nonfinite predictions
    if (!std::isfinite(buffer_min) ||
        !std::isfinite(buffer_max)) {
        
        throw IException(
            "Nonfinite PNW microclimate prediction.");
    }
    
    mRUvalues[month] = QPair<float, float>(
      static_cast<float>(buffer_min),
      static_cast<float>(buffer_max));
  }
}

double Microclimate::cellMicroclimateBuffering(
    int index,
    int month,
    bool maximum) const
{
  if (!Model::settings().microclimatePNW) {
    
    return maximum
    ? mCells[index].maximumMicroclimateBuffering(mRU, month)
      : mCells[index].minimumMicroclimateBuffering(mRU, month);
  }
  
  PNWSeason season = pnwSeason(month);
  
  return maximum
  ? maximumMicroclimateBufferingPNW(
      mPNWCells[index], season, month)
    : minimumMicroclimateBufferingPNW(
        mPNWCells[index], season, month);
}

bool Microclimate::isCellValid(int index) const
{
  const int nCells = cHeightPerRU * cHeightPerRU;
  
  if (index < 0 || index >= nCells)
    return false;
  
  if (!mIsSetup)
    return false;
  
  if (Model::settings().microclimatePNW) {
    return mPNWCells != nullptr &&
      mPNWCells[index].valid;
  }
  
  return mCells != nullptr &&
    mCells[index].valid();
}

double Microclimate::meanMicroclimateBufferingCell(
    int index,
    int month) const
{
  Q_ASSERT(month >= 0 && month < 12);
  
  if (!isCellValid(index))
    return 0.;
  
  const double offset_min =
    cellMicroclimateBuffering(index, month, false);
  
  const double offset_max =
    cellMicroclimateBuffering(index, month, true);
  
  const double offset_mean =
    (offset_min + offset_max) / 2.;
  
  if (!std::isfinite(offset_mean)) {
    throw IException(
        "Nonfinite microclimate mean temperature offset.");
  }
  
  return offset_mean;
}

void Microclimate::exportPredictorsPNW(QTextStream &out, int month) const
{
  // All vegetation and terrain predictors used in the PNW
  // microclimate regressions.
#define PNW_FIELDS(X)     \
  X(lai_10)               \
    X(lai_100)            \
    X(live_biomass_10)    \
    X(live_biomass_100)   \
    X(live_ba_10)         \
    X(live_density_100)   \
    X(snag_biomass_100)   \
    X(snag_prop_100)      \
    X(ht_max_10)          \
    X(ht_max_100)         \
    X(ht_mean_100)        \
    X(ht_sd_100)          \
    X(shade_sd_10)        \
    X(shade_mean_100)     \
    X(form_mean_10)       \
    X(form_sd_100)        \
    X(decid_prop_100)     \
    X(canopy_cover_10)    \
    X(canopy_cover_100)   \
    X(elevation_mean_10)  \
    X(elevation_mean_100) \
    X(elevation_mean_250) \
    X(elevation_sd_500)   \
    X(slope_mean_100)     \
    X(slope_mean_250)     \
    X(slope_sd_100)       \
    X(slope_sd_250)       \
    X(northness_mean_10)  \
    X(northness_mean_100) \
    X(northness_sd_100)   \
    X(northness_sd_250)   \
    X(eastness_mean_100)  \
    X(eastness_mean_500)  \
    X(eastness_sd_500)    \
    X(tpi_100)            \
    X(tpi_250)            \
    X(tpi_500)            \
    X(hpi_mean_100)       \
    X(hpi_mean_250)       \
    X(hpi_mean_500)       \
    X(hpi_sd_10)          \
    X(hpi_sd_250)
  
  const PNWMonthlyClimate &cl = mPNWClimate[month];
  
  const int nCells = cHeightPerRU * cHeightPerRU;
  
  for (int i = 0; i < nCells; ++i) {
    
    const PNWMicroclimateCell &c = mPNWCells[i];
    
    if (!c.valid)
      continue;
    
    const QPointF p = cellCoord(i);
    
    out << mRU->id() << ","
        << i << ","
        << p.x() << ","
        << p.y() << ","
        << month + 1;
    
#define WRITE_FIELD(name) out << "," << c.name;
    PNW_FIELDS(WRITE_FIELD)
#undef WRITE_FIELD
      
      out << "," << cl.rad
          << "," << cl.vpd
          << "," << cl.trange
          << "," << cl.tmin
          << "\n";
  }
  
#undef PNW_FIELDS
}