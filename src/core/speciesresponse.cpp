/********************************************************************************************
**    iLand - an individual based forest landscape and disturbance model
**    https://iland-model.org
**    Copyright (C) 2009-  Werner Rammer, Rupert Seidl
**
**    This program is free software: you can redistribute it and/or modify
**    it under the terms of the GNU General Public License as published by
**    the Free Software Foundation, either version 3 of the License, or
**    (at your option) any later version.
**
**    This program is distributed in the hope that it will be useful,
**    but WITHOUT ANY WARRANTY; without even the implied warranty of
**    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
**    GNU General Public License for more details.
**
**    You should have received a copy of the GNU General Public License
**    along with this program.  If not, see <http://www.gnu.org/licenses/>.
********************************************************************************************/

/** @class SpeciesResponse
  @ingroup core
    Environmental responses relevant for production of a tree species on resource unit level.
    SpeciesResponse combines data from different sources and converts information about the environment
    into responses of a species. The spatial level is the "ResourceUnit", where homogenetiy of environmental factors
    is assumed. The temporal aggregation depends on the factor, but usually, the daily environmental data is
    aggregated to monthly response values (which subsequently are used during 3PG production).
 Sources are:
    - vapour pressure deficit (dryness of atmosphere): directly from climate data (daily)
    - soil water status (dryness of soil)(daily)
    - temperature: directly from climate data (daily)
    - phenology: @sa Phenology, combines several sources (quasi-monthly)
    - CO2: @sa SpeciesSet::co2Response() based on ambient CO2 level (climate data), nitrogen and soil water responses (yearly)
    - nitrogen: based on the amount of available nitrogen (yearly)
*/
#include "speciesresponse.h"
#include "resourceunit.h"
#include "species.h"
#include "resourceunitspecies.h"
#include "climate.h"
#include "model.h"
#include "watercycle.h"
#include "debugtimer.h"
#include "microclimate.h"
#include <cmath>

SpeciesResponse::SpeciesResponse()
{
    mSpecies=0;
    mRu=0;
}
void SpeciesResponse::clear()
{
    for (int i=0;i<12;i++)
        mCO2Response[i]=mSoilWaterResponse[i]=mTempResponse[i]=mRadiation[i]=mUtilizableRadiation[i]=mVpdResponse[i]=0.;

    mNitrogenResponse = 0.;
    mTotalRadiation = 0.;
    mTotalUtilizeableRadiation = 0.;

}
void SpeciesResponse::setup(ResourceUnitSpecies *rus)
{
    mSpecies = rus->species();
    mRu = rus->ru();
    clear();
}

/// calculate responses for VPD and Soil Water. Return the minimum of those responses
/// @param psi_kPa psi of the soil in kPa
/// @param vpd vapor pressure deficit in kPa
/// @return minimum of soil water and vpd response
void SpeciesResponse::soilAtmosphereResponses(const double psi_kPa, const double vpd, double &rMinResponse) const
{
    double water_resp = mSpecies->soilwaterResponse(psi_kPa);
    double vpd_resp = mSpecies->vpdResponse( vpd );
    rMinResponse = qMin(water_resp, vpd_resp);
}


/// Main function that calculates monthly / annual species responses
void SpeciesResponse::calculate()
{
    DebugTimer tpg("SpeciesResponse::calculate");

    clear(); // reset values

    // calculate yearly responses
    const WaterCycle *water = mRu->waterCycle();
    const Phenology &pheno = mRu->climate()->phenology(mSpecies->phenologyClass());
    int veg_begin = pheno.vegetationPeriodStart();
    int veg_end = pheno.vegetationPeriodEnd();

    // yearly response
    const double nitrogen = mRu->resouceUnitVariables().nitrogenAvailable + mRu->resouceUnitVariables().nitrogenAvailableDelta;
    // Nitrogen response: a yearly value based on available nitrogen
    mNitrogenResponse = mSpecies->nitrogenResponse( nitrogen );
    const double ambient_co2 = mRu->climate()->begin()->co2; // CO2 level of first day of year (co2 is static)

    double water_resp, vpd_resp, temp_resp, min_resp;
    double  utilizeable_radiation;
    int doy=0;
    int month;
    const ClimateDay *end = mRu->climate()->end();
    for (const ClimateDay *day=mRu->climate()->begin(); day!=end; ++day) {
        month = day->month - 1;
        // environmental responses
        water_resp = mSpecies->soilwaterResponse(water->psi_kPa(doy));
        vpd_resp = mSpecies->vpdResponse( day->vpd );
        temp_resp = mSpecies->temperatureResponse(day->temp_delayed);
        mSoilWaterResponse[month] += water_resp;
        mTempResponse[month] += temp_resp;
        mVpdResponse[month] += vpd_resp;
        mRadiation[month] += day->radiation;

        if (doy>=veg_begin && doy<=veg_end) {
            // environmental responses for the day
            // combine responses
            min_resp = qMin(qMin(vpd_resp, temp_resp), water_resp);
            // calculate utilizable radiation, Eq. 4, https://iland-model.org/primary+production
            utilizeable_radiation = day->radiation * min_resp;

        } else {
            utilizeable_radiation = 0.; // no utilizable radiation outside of vegetation period
            min_resp = 0.;
        }
        mUtilizableRadiation[month]+= utilizeable_radiation;
        doy++;
        //DBGMODE(
            if (GlobalSettings::instance()->isDebugEnabled(GlobalSettings::dDailyResponses) && mRu->shouldCreateDebugOutput()) {
                DebugList &out = GlobalSettings::instance()->debugList(day->id(), GlobalSettings::dDailyResponses);
                // climatic variables
                out << mSpecies->id() << day->id() << mRu->index() << mRu->id(); // date << day->temperature << day->vpd << day->preciptitation << day->radiation;
                out << water_resp << temp_resp << vpd_resp << day->radiation << utilizeable_radiation;
            }
        //); // DBGMODE()

    }
    mTotalRadiation = mRu->climate()->totalRadiation();
    // monthly values
    for (int i=0;i<12;i++) {
        double days = mRu->climate()->days(i);
        mTotalUtilizeableRadiation += mUtilizableRadiation[i];
        mSoilWaterResponse[i]/=days;
        mTempResponse[i]/=days;
        mVpdResponse[i]/=days;
        mCO2Response[i] = mSpecies->speciesSet()->co2Response(ambient_co2,
                                                           mNitrogenResponse,
                                                           mSoilWaterResponse[i]);
    }

}

double SpeciesResponse::calculateSaplingMicroclimateResponse(
    int microclimate_index) const
{
  const Microclimate *mc = mRu->microClimate();
  
  if (!mc || !mc->isCellValid(microclimate_index)) {
    throw IException(
        "Invalid microclimate cell in sapling growth.");
  }
  
  const Climate *climate = mRu->climate();
  const WaterCycle *water = mRu->waterCycle();
  
  // ---------------------------------------------
  // 1. Retrieve the 12 monthly temperature offsets
  // ---------------------------------------------
  
  double monthly_offset[12] = {};
  
  for (int m = 0; m < 12; ++m) {
    monthly_offset[m] =
      mc->meanMicroclimateBufferingCell(
          microclimate_index, m);
  }
  
  // ---------------------------------------------
  // 2. Retrieve the existing vegetation period
  // ---------------------------------------------
  
  const Phenology &pheno =
    climate->phenology(
        mSpecies->phenologyClass());
  
  const int veg_begin =
    pheno.vegetationPeriodStart();
  
  const int veg_end =
    pheno.vegetationPeriodEnd();
  
  // ---------------------------------------------
  // 3. Initialize the delayed temperature offset
  // ---------------------------------------------
  
  const double tau =
    Model::settings().temperatureTau;
  
  if (!std::isfinite(tau) || tau <= 0.) {
    throw IException(
        "Invalid temperatureTau in sapling growth.");
  }
  
  double delayed_offset = monthly_offset[0];
  
  // Monthly sum of utilizable radiation.
  double micro_utilizable_rad[12] = {};
  
  // ---------------------------------------------
  // 4. Calculate daily physiological responses
  // ---------------------------------------------
  
  int doy = 0;
  
  for (const ClimateDay *day = climate->begin();
       day != climate->end();
       ++day, ++doy) {
    
    const int month = day->month - 1;
    
    // Apply the existing iLand temperature delay
    // formulation to the local microclimate offset.
    delayed_offset +=
      (monthly_offset[month] - delayed_offset)
      / tau;
    
    const double micro_temp_delayed =
    day->temp_delayed + delayed_offset;
    
    // No usable radiation outside the species'
    // vegetation period.
    if (doy < veg_begin || doy > veg_end)
      continue;
    
    // Existing macroclimate-driven responses.
    const double water_resp =
      mSpecies->soilwaterResponse(
          water->psi_kPa(doy));
    
    const double vpd_resp =
      mSpecies->vpdResponse(day->vpd);
    
    // NEW: microclimate-driven temperature response.
    const double temp_resp =
      mSpecies->temperatureResponse(
          micro_temp_delayed);
    
    // Preserve the existing limiting-factor approach.
    const double min_resp =
      qMin(qMin(vpd_resp, temp_resp), water_resp);
    
    micro_utilizable_rad[month] +=
      day->radiation * min_resp;
  }
  
  // ---------------------------------------------
  // 5. Calculate annual physiological production
  // ---------------------------------------------
  
  const double epsilon_0 =
    Model::settings().epsilon;
  
  double f_sum = 0.;
  
  for (int m = 0; m < 12; ++m) {
    
    // Reuse the previously calculated nitrogen
    // and monthly CO2 responses.
    const double epsilon_eff =
      epsilon_0 *
      mNitrogenResponse *
      mCO2Response[m];
    
    f_sum +=
      micro_utilizable_rad[m] * epsilon_eff;
  }
  
  // ---------------------------------------------
  // 6. Calculate the environmental growth modifier
  // ---------------------------------------------
  
  const double perf_factor =
    mSpecies->saplingGrowthParameters()
    .referenceRatio;
    
    const double denominator =
    epsilon_0 *
    mTotalRadiation *
    perf_factor;
    
    if (!std::isfinite(denominator) ||
        denominator <= 0.) {
      
      throw IException(
          "Invalid denominator for sapling "
          "microclimate growth response.");
    }
    
    const double f_env_micro =
      f_sum / denominator;
    
    if (!std::isfinite(f_env_micro)) {
      throw IException(
          "Nonfinite sapling microclimate "
          "growth response.");
    }
    
    // The environmental modifier remains between 0 and 1.
    return qBound(0., f_env_micro, 1.);
}
