
#ifndef MICROCLIMATE_H
#define MICROCLIMATE_H

#include "grid.h"

class ResourceUnit; // forward
class QTextStream;

// data structure for a single cell with 10m size
// the MicroclimateCell stores vegetation information
struct MicroclimateCell {
public:
    MicroclimateCell() { clear(); }
    MicroclimateCell(double lai, double shade_tol, double tpi, double northness);
    void clear() { mLAI = 0; mTPI=0; mNorthness=0; }
    bool valid() const { return mNorthness> std::numeric_limits<short int>().min(); }
    void setInvalid() {mNorthness = std::numeric_limits<short int>().min(); }

    /// set conifer share on the cell (0..1)
    //void setEvergreenShare(double share) { mEvergreenShare = static_cast<short unsigned int>(share * 1000.); /* save as short int */ }
    /// conifer share from 0 (=0%) to 1 (=100%). Empty cells have a share of 0.
    //double evergreenShare() const { return static_cast<double>(mEvergreenShare) / 1000.; }

    /// set conifer share on the cell (0..1)
    void setLAI(double lai) { mLAI = static_cast<short unsigned int>(lai * 1000.); /* save as short int */ }
    /// conifer share from 0 (=0%) to 1 (=100%). Empty cells have a share of 0.
    double LAI() const { return static_cast<double>(mLAI) / 1000.; }

    void setShadeToleranceMean(double stol) {mShadeTol = static_cast<short unsigned int>(stol*10000.); /*stol: 1-5*/}
    /// basal area weighted shade tolerance class (iLand species parameter)
    double shadeToleranceMean() const { return static_cast<double>(mShadeTol) / 10000.; }

    /// northness (= cos(aspect) ) [-1 .. 1]
    double northness() const {  return mNorthness > std::numeric_limits<short int>().min() ? static_cast<double>(mNorthness) / 10000. : 0.; }
    void setNorthness(double value)  { mNorthness = static_cast<short int>(value * 10000); }

    /// slope in (abs) degrees (0..90)
    //double slope() const {  return  static_cast<double>(mSlope) / 500. ; }
    //void setSlope(double value)  { mSlope = static_cast<short int>(value * 500); }

    /// topographic Position Index (~ differece between elevation and average elevation in with a radius)
    double topographicPositionIndex() const { return static_cast<double>(mTPI) / 10.; }
    void setTopographicPositionIndex(double value)  { mTPI = static_cast<short int>(value * 10); }

    /// minimum microclimate buffering
    /// for a given resource unit and month (0..1)
    double minimumMicroclimateBuffering(const ResourceUnit *ru, int month) const;
    /// maximum microclimate buffering
    /// for a given resource unit and month (0..1)
    double maximumMicroclimateBuffering(const ResourceUnit *ru, int month) const;

    /// faster calculation minimum microclimate buffering, when growingseasonindex is known
    double minimumMicroclimateBuffering(double macro_t_min) const;
    double maximumMicroclimateBuffering(double macro_t_max) const;

private:
    // use 16 bit per value
    //short unsigned int mEvergreenShare;
    short unsigned int mLAI;
    short unsigned int mShadeTol;
    short int mTPI;
    short int mNorthness;
    //short unsigned int mSlope;
};

enum class PNWSeason {
    PNWSpring = 0,
    PNWSummer = 1,
    PNWFall = 2,
    PNWWinter = 3
};

struct PNWMicroclimateCell {
  
  // NOTE - some of these cannot default to zero
  // without out-of-sample prediction consequences
  // this refers to "index" predictors i.e.
  // form factor and shade tolerance
  // for these predictors, we default to the median value from the HJA
  // training set. this introduces its own biases but at least keeps predictions
  // in-sample.
  
  // 10m vegetation predictors
  double lai_10 = 0.;
  double canopy_cover_10 = 0.;
  double live_biomass_10 = 0.;
  double live_ba_10 = 0.;
  double ht_max_10 = 0.;
  double form_mean_10 = 0.536;
  double shade_mean_10 = 3.367; 
  double shade_sd_10 = 0.917;
  double live_density_10 = 0.;
  double decid_prop_10 = 0.;
  
  // 100m vegetation predictors
  double lai_100 = 0.;
  double canopy_cover_100 = 0.;
  double live_biomass_100 = 0.;
  double live_density_100 = 0.;
  double live_ba_100 = 0.;
  double snag_biomass_100 = 0.;
  double snag_prop_100 = 0.;
  double decid_prop_100 = 0.;
  double ht_max_100 = 0.;
  double ht_mean_100 = 0.;
  double ht_sd_100 = 0.;
  double shade_mean_100 = 3.36;
  double form_sd_100 = 0.0431;
  
  // Topographic predictors
  double hpi_mean_100 = 0.44;
  double hpi_mean_250 = 0.45;
  double hpi_mean_500 = 0.47;
  
  double hpi_sd_10 = 0.016;
  double hpi_sd_250 = 0.;
  double hpi_sd_500 = 0.;
  
  double elevation_mean_10 = 0.;
  double elevation_mean_100 = 0.;
  double elevation_mean_500 = 0.;
  double elevation_mean_250 = 0.;
  double elevation_sd_500 = 0.;
  
  double slope_mean_100 = 0.;
  double slope_mean_250 = 0.;
  double slope_sd_100 = 0.;
  double slope_sd_250 = 0.;
  
  double northness_mean_10 = 0.;
  double northness_mean_100 = 0.;
  double northness_mean_250 = 0.;
  double northness_sd_100 = 0.;
  double northness_sd_250 = 0.;
  double northness_sd_500 = 0.;
  
  double eastness_mean_10 = 0.;
  double eastness_mean_100 = 0.;
  double eastness_mean_500 = 0.;
  double eastness_sd_500 = 0.;
  
  double tpi_100 = 0.;
  double tpi_250 = 0.;
  double tpi_500 = 0.;
  
  bool valid = true;
};

struct PNWMonthlyClimate {
  double rad = 0.;
  double vpd = 0.;
  double trange = 0.;
  double tmin = 0.;
};

class Microclimate
{
public:
    Microclimate(const ResourceUnit *ru);
    ~Microclimate();

    /// analyze vegetation on resource unit and calculate indices
    void calculateVegetation();
    void calculateVegetationBase();
    void calculateRUMeanValuesBase();
    
    // PNW seasonal implementation
    void calculateVegetationPNW();
    void calculateRUMeanValuesPNW();
    void exportPredictorsPNW(QTextStream &out, int month) const;

    // get resource unit aggregates

    //void microclimateBuffering;
    /// average minimum buffering, i.e. actual min temperature = min_temp + buffering
    /// month is 0..11
    double minimumMicroclimateBufferingRU(int month) const;


    /// average maximum buffering, i.e. actual max temperature = max_temp + buffering
    /// month is 0..11
    double maximumMicroclimateBufferingRU(int month) const;

    /// mean buffering per RU for month [0..11]
    double meanMicroclimateBufferingRU(int month) const;
    
    double maximumMicroclimateBufferingPNW(
        const PNWMicroclimateCell &c,
        PNWSeason season,
        int month) const;
    
    double minimumMicroclimateBufferingPNW(
        const PNWMicroclimateCell &c,
        PNWSeason season,
        int month) const;


    MicroclimateCell &cell(int index) { Q_ASSERT(index>=0 && index < 100); return mCells[index]; }
    const MicroclimateCell &constCell(int index) const { Q_ASSERT(index>=0 && index < 100); return mCells[index]; }
    /// get the cell located at a given metric location
    int cellIndex(const QPointF &coord) const;
    QPointF cellCoord(int index) const;

    // settings struct
    struct MicroClimateSettings {
        bool barkbeetle_effect;
        bool decomposition_effect;
        bool establishment_effect;
        bool sapling_growth_effect;
    };
    const MicroClimateSettings &settings() const { return mSettings; }
    
    double cellMicroclimateBuffering(
        int index,
        int month,
        bool maximum) const;
    
    /// Returns whether a 10m microclimate cell is valid.
    bool isCellValid(int index) const;
    
    /// Mean monthly temperature offset of a 10m cell.
    /// Month is zero-based (0-11).
    double meanMicroclimateBufferingCell(
        int index,
        int month) const;
    
private:
    void calculateFixedFactors();
    void calculateRUMeanValues();
    const ResourceUnit *mRU;
    MicroclimateCell *mCells;
    QPair<float, float> mRUvalues[12]; // save min/max buffering per month
    bool mIsSetup;

    static MicroClimateSettings mSettings;
    
    PNWMicroclimateCell *mPNWCells = nullptr;
    
    PNWMonthlyClimate mPNWClimate[12];
    
    void calculateCrownCoverPNW();
    void calculateSnagsPNW(double live_biomass_kg);
    //void calculateVegetationPNW();
    void calculateFixedFactorsPNW();
    void calculateMonthlyClimatePNW();
    //void calculateRUMeanValuesPNW();
};


/// Helper class to visualize microclimate data
class MicroclimateVisualizer: public QObject {
    Q_OBJECT
public:
    MicroclimateVisualizer(QObject *parent = nullptr);
    ~MicroclimateVisualizer();
    static void setupVisualization();
public slots:
    //QJSValue grid(); ///< return a copy of the underlying grid
    Grid<double> *paintGrid(QString what, QStringList &names, QStringList &colors); ///< function called from iLand visualization

    static Grid<double> *grid(QString what, int month);
private:
    Grid<double> mGrid;
    static MicroclimateVisualizer *mVisualizer;


};

#endif // MICROCLIMATE_H
