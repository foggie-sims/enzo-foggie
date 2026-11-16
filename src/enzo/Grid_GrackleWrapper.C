/***********************************************************************
/
/  GRID CLASS (WRAP THE GRACKLE CHEMISTRY SOLVER)
/
/  written by: Britton Smith
/  date:       April, 2013
/  modified1:
/
/  PURPOSE: Solve chemistry and cooling with grackle.
/
/  RETURNS:
/    SUCCESS or FAIL
/
************************************************************************/

#include "preincludes.h"
#include "performance.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "CosmologyParameters.h"
#include "phys_constants.h"

/* function prototypes */

int CosmologyComputeExpansionFactor(FLOAT time, FLOAT *a, FLOAT *dadt);
int GetUnits(float *DensityUnits, float *LengthUnits,
	     float *TemperatureUnits, float *TimeUnits,
	     float *VelocityUnits, FLOAT Time);
int FindField(int field, int farray[], int numfields);
           
int grid::GrackleWrapper()
{

#ifdef USE_GRACKLE
  if (grackle_data->use_grackle == FALSE)
    return SUCCESS;

  if (ProcessorNumber != MyProcessorNumber)
    return SUCCESS;

  LCAPERF_START("grid_GrackleWrapper");

  int DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum, HMNum, H2INum, H2IINum,
      DINum, DIINum, HDINum, DensNum, GENum, Vel1Num, Vel2Num, Vel3Num, TENum;

  double dt_cool = dtFixed;
#ifdef TRANSFER
  dt_cool = (grackle_data->radiative_transfer_intermediate_step == TRUE) ? dtPhoton : dtFixed;
#endif

  
  /* Compute the size of the fields. */
 
  int i;
  int size = 1;
  for (int dim = 0; dim < GridRank; dim++)
    size *= GridDimension[dim];

  Eint32 *g_grid_dimension, *g_grid_start, *g_grid_end;
  g_grid_dimension = new Eint32[GridRank];
  g_grid_start = new Eint32[GridRank];
  g_grid_end = new Eint32[GridRank];
  for (i = 0; i < GridRank; i++) {
    g_grid_dimension[i] = (Eint32) GridDimension[i];
    g_grid_start[i] = (Eint32) GridStartIndex[i];
    g_grid_end[i] = (Eint32) GridEndIndex[i];
  }
 
  /* Find fields: density, total energy, velocity1-3. */
 
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num,
				       Vel3Num, TENum) == FAIL) {
    ENZO_FAIL("Error in IdentifyPhysicalQuantities.\n");
  }
 
  /* Find Multi-species fields. */

  DeNum = HINum = HIINum = HeINum = HeIINum = HeIIINum = HMNum = H2INum = 
    H2IINum = DINum = DIINum = HDINum = 0;
 
  if (MultiSpecies)
    if (IdentifySpeciesFields(DeNum, HINum, HIINum, HeINum, HeIINum, HeIIINum,
		      HMNum, H2INum, H2IINum, DINum, DIINum, HDINum) == FAIL) {
      ENZO_FAIL("Error in grid->IdentifySpeciesFields.\n");
    }
 
  /* Get easy to handle pointers for each variable. */
 
  float *density     = BaryonField[DensNum];
  float *totalenergy = BaryonField[TENum];
  float *gasenergy   = BaryonField[GENum];
  float *velocity1   = BaryonField[Vel1Num];
  float *velocity2   = BaryonField[Vel2Num];
  float *velocity3   = BaryonField[Vel3Num];

  float *volumetric_heating_rate = NULL;
  float *specific_heating_rate   = NULL;

  /* Compute the cooling time. */

  FLOAT a = 1.0, dadt;
  float TemperatureUnits = 1, DensityUnits = 1, LengthUnits = 1,
    VelocityUnits = 1, TimeUnits = 1, aUnits = 1;

  GetUnits(&DensityUnits, &LengthUnits, &TemperatureUnits,
	   &TimeUnits, &VelocityUnits, Time);
  if (ComovingCoordinates) {
    CosmologyComputeExpansionFactor(Time+0.5*dt_cool, &a, &dadt);
 
    aUnits = 1.0/(1.0 + InitialRedshift);
  } else if (RadiationFieldRedshift > -1){
    a        = 1.0 / (1.0 + RadiationFieldRedshift);
    aUnits   = 1.0;
  }
  float afloat = float(a);

  /* Update units. */

  code_units grackle_units;
  grackle_units.comoving_coordinates = (Eint32) ComovingCoordinates;
  grackle_units.density_units        = (double) DensityUnits;
  grackle_units.length_units         = (double) LengthUnits;
  grackle_units.time_units           = (double) TimeUnits;
  grackle_units.velocity_units       = (double) VelocityUnits;
  grackle_units.a_units              = (double) aUnits;
  grackle_units.a_value              = (double) a;

  /* Metal cooling codes. */
 
  int MetalNum = 0, SNColourNum = 0;
  int MetalFieldPresent = FALSE;

  // First see if there's a metal field (so we can conserve species in
  // the solver)
  MetalNum = FindField(Metallicity, FieldType, NumberOfBaryonFields);
  SNColourNum = FindField(SNColour, FieldType, NumberOfBaryonFields);
  MetalFieldPresent = (MetalNum != -1 || SNColourNum != -1);

  // Double check if there's a metal field when we have metal cooling
  if (MetalCooling && MetalFieldPresent == FALSE) {
    ENZO_FAIL("Metal cooling is on, but no metal field present.");
  }

  /* Species-tracked dust derives the metal density from its six components
     (grid::SpeciesConsistent below); a separate SN_Colour metal field would
     be left out of that sum. */
  if (UseDustSpeciesTrack && SNColourNum != -1)
    ENZO_FAIL("UseDustSpeciesTrack = 1 cannot be used with an SN_Colour field.\n");

  /* If both metal fields (Pop I/II and III) exist, create a field
     that contains their sum */

  float *MetalPointer = NULL;
  float *TotalMetals = NULL;

  if (MetalNum != -1 && SNColourNum != -1) {
    TotalMetals = new float[size];
    for (i = 0; i < size; i++)
      TotalMetals[i] = BaryonField[MetalNum][i] + BaryonField[SNColourNum][i];
    MetalPointer = TotalMetals;
  } // ENDIF both metal types
  else {
    if (MetalNum != -1)
      MetalPointer = BaryonField[MetalNum];
    else if (SNColourNum != -1)
      MetalPointer = BaryonField[SNColourNum];
  } // ENDELSE both metal types

  /* Species-tracked dust: the metal density Grackle sees is the sum of C,
     O, Mg, Si, Fe and the other metals. grid::SpeciesConsistent also
     applies the cap below, scaling the six down with the metal density. */
  if (UseDustSpeciesTrack && MetalPointer != NULL)
    if (this->SpeciesConsistent(MetalPointer) == FAIL)
      ENZO_FAIL("Error in grid->SpeciesConsistent.\n");

  /*
    Cap the metal density at 90% of the gas density.
    This was historically in Enzo, then Grackle and was removed in
    Grackle PR #121 (https://github.com/grackle-project/grackle/pull/121)
  */
  if (MetalPointer != NULL) {
    for (i = 0; i < size; i++) {
      MetalPointer[i] = min(MetalPointer[i], 0.9 * BaryonField[DensNum][i]);
    }
  }
 
  int temp_thermal = FALSE;
  float *thermal_energy;
  if ( UseMHD ){
    iBx = FindField(Bfield1, FieldType, NumberOfBaryonFields);
    iBy = FindField(Bfield2, FieldType, NumberOfBaryonFields);
    iBz = FindField(Bfield3, FieldType, NumberOfBaryonFields);  
  }

  if (HydroMethod==Zeus_Hydro) {
    thermal_energy = BaryonField[TENum];
  }
  else if (DualEnergyFormalism) {
    thermal_energy = BaryonField[GENum];
  }
  else {
    temp_thermal = TRUE;
    thermal_energy = new float[size];
    for (i = 0; i < size; i++) {
      thermal_energy[i] = BaryonField[TENum][i] - 
        0.5 * POW(BaryonField[Vel1Num][i], 2.0);
      if(GridRank > 1)
        thermal_energy[i] -= 0.5 * POW(BaryonField[Vel2Num][i], 2.0);
      if(GridRank > 2)
        thermal_energy[i] -= 0.5 * POW(BaryonField[Vel3Num][i], 2.0);

      if( UseMHD ) {
        thermal_energy[i] -= 0.5 * (POW(BaryonField[iBx][i], 2.0) + 
                                    POW(BaryonField[iBy][i], 2.0) + 
                                    POW(BaryonField[iBz][i], 2.0)) / 
          BaryonField[DensNum][i];
      }
    } // for (int i = 0; i < size; i++)
  }

  //
  // Put code here to assign fields to volumetric or specific
  // heating rate pointers
  //

  /* set up grackle fields object */
  grackle_field_data my_fields;

  /* NULL every field pointer first so that fields Enzo does not supply
     (e.g. the metal species or the RT metal rates) are never left
     uninitialized. */
  gr_initialize_field_data(&my_fields);

  my_fields.grid_rank = (Eint32) GridRank;
  my_fields.grid_dimension = g_grid_dimension;
  my_fields.grid_start     = g_grid_start;
  my_fields.grid_end       = g_grid_end;
  my_fields.grid_dx        = this->CellWidth[0][0];

  /* now add in the baryon fields */
  my_fields.density         = density;
  my_fields.internal_energy = thermal_energy;
  my_fields.x_velocity      = velocity1;
  my_fields.y_velocity      = velocity2;
  my_fields.z_velocity      = velocity3;
  my_fields.HI_density      = BaryonField[HINum];
  my_fields.HII_density     = BaryonField[HIINum];
  my_fields.HeI_density     = BaryonField[HeINum];
  my_fields.HeII_density    = BaryonField[HeIINum];
  my_fields.HeIII_density   = BaryonField[HeIIINum];
  my_fields.e_density       = BaryonField[DeNum];

  my_fields.HM_density      = BaryonField[HMNum];
  my_fields.H2I_density     = BaryonField[H2INum];
  my_fields.H2II_density    = BaryonField[H2IINum];

  my_fields.DI_density      = BaryonField[DINum];
  my_fields.DII_density     = BaryonField[DIINum];
  my_fields.HDI_density     = BaryonField[HDINum];

  my_fields.metal_density   = MetalPointer;

  /* Dust density field — passed in same code density units as gas density */
  int DustDensityNum = FindField(DustDensity, FieldType, NumberOfBaryonFields);
  if (DustDensityNum != -1)
    my_fields.dust_density = BaryonField[DustDensityNum];
  else
    my_fields.dust_density = NULL;

  float *TotalDust = NULL, *TotalSilicate = NULL;
#ifdef GRACKLE_NEW_DUST_MODEL
  /* Species-resolved dust tracking (dust_species_track = 1): 5 gas-phase
     element fields (subsets of metal_density) and 3 dust species fields.
     The bulk dust density and the silicate sum are not carried as baryon
     fields; Grackle only reads them as the current sum of the species and
     re-derives them on output (make_consistent Phase E), so they are
     reconstructed here in scratch buffers and discarded after the solve. */
  my_fields.metal_density_carbon      = NULL;
  my_fields.metal_density_oxygen      = NULL;
  my_fields.metal_density_magnesium   = NULL;
  my_fields.metal_density_silicon     = NULL;
  my_fields.metal_density_iron        = NULL;
  my_fields.dust_density_silicate     = NULL;
  my_fields.dust_density_mg_silicate  = NULL;
  my_fields.dust_density_fe_silicate  = NULL;
  my_fields.dust_density_carbonaceous = NULL;
  if (UseDustSpeciesTrack) {
    int MetalCNum  = FindField(MetalDensityCarbon,     FieldType, NumberOfBaryonFields);
    int MetalONum  = FindField(MetalDensityOxygen,     FieldType, NumberOfBaryonFields);
    int MetalMgNum = FindField(MetalDensityMagnesium,  FieldType, NumberOfBaryonFields);
    int MetalSiNum = FindField(MetalDensitySilicon,    FieldType, NumberOfBaryonFields);
    int MetalFeNum = FindField(MetalDensityIron,       FieldType, NumberOfBaryonFields);
    int DustMgNum  = FindField(DustDensityMgSilicate,  FieldType, NumberOfBaryonFields);
    int DustFeNum  = FindField(DustDensityFeSilicate,  FieldType, NumberOfBaryonFields);
    int DustCNum   = FindField(DustDensityCarbonaceous,FieldType, NumberOfBaryonFields);
    if (DustMgNum == -1 || DustFeNum == -1 || DustCNum == -1)
      ENZO_FAIL("UseDustSpeciesTrack = 1 but a dust species field is missing.\n");
    if (MetalCNum  != -1) my_fields.metal_density_carbon      = BaryonField[MetalCNum];
    if (MetalONum  != -1) my_fields.metal_density_oxygen      = BaryonField[MetalONum];
    if (MetalMgNum != -1) my_fields.metal_density_magnesium   = BaryonField[MetalMgNum];
    if (MetalSiNum != -1) my_fields.metal_density_silicon     = BaryonField[MetalSiNum];
    if (MetalFeNum != -1) my_fields.metal_density_iron        = BaryonField[MetalFeNum];
    my_fields.dust_density_mg_silicate  = BaryonField[DustMgNum];
    my_fields.dust_density_fe_silicate  = BaryonField[DustFeNum];
    my_fields.dust_density_carbonaceous = BaryonField[DustCNum];
    TotalDust     = new float[size];
    TotalSilicate = new float[size];
    for (i = 0; i < size; i++) {
      TotalSilicate[i] = BaryonField[DustMgNum][i] + BaryonField[DustFeNum][i];
      TotalDust[i]     = TotalSilicate[i] + BaryonField[DustCNum][i];
    }
    my_fields.dust_density          = TotalDust;
    my_fields.dust_density_silicate = TotalSilicate;
  }
#endif

  my_fields.volumetric_heating_rate = volumetric_heating_rate;
  my_fields.specific_heating_rate   = specific_heating_rate;

#ifdef GRACKLE_NEW_DUST_MODEL
  /* SN rate field (use_sne_field = 1). The field is populated by
     star_feedback2 each timestep as SNe per code volume. */
  if (UseSNeRateField) {
    int SNeRateNum = FindField(SNeRate, FieldType, NumberOfBaryonFields);
    if (SNeRateNum == -1)
      ENZO_FAIL("UseSNeRateField = 1 but SNeRate field is missing.\n");
    my_fields.sne_rate = BaryonField[SNeRateNum];
  } else {
    my_fields.sne_rate = NULL;
  }

  /* Per-cell dust destruction timescale field (use_tau_dest_field = 1) — NULL if not used */
  my_fields.tau_dest  = NULL;

  /* Grackle non-equilibrium metal chemistry (metal_chemistry = 1): the 19
     metal species, in Grackle's order (MetalChemistrySpecies.h). */
  if (UseMetalChemistry) {
    int MetalChemNum[NUM_METAL_CHEMISTRY_SPECIES];
    if (IdentifyMetalChemistrySpeciesFields(MetalChemNum) == FAIL)
      ENZO_FAIL("Error in grid->IdentifyMetalChemistrySpeciesFields.\n");
    my_fields.CI_density     = BaryonField[MetalChemNum[MC_CI]];
    my_fields.CII_density    = BaryonField[MetalChemNum[MC_CII]];
    my_fields.CO_density     = BaryonField[MetalChemNum[MC_CO]];
    my_fields.CO2_density    = BaryonField[MetalChemNum[MC_CO2]];
    my_fields.OI_density     = BaryonField[MetalChemNum[MC_OI]];
    my_fields.OH_density     = BaryonField[MetalChemNum[MC_OH]];
    my_fields.H2O_density    = BaryonField[MetalChemNum[MC_H2O]];
    my_fields.O2_density     = BaryonField[MetalChemNum[MC_O2]];
    my_fields.SiI_density    = BaryonField[MetalChemNum[MC_SiI]];
    my_fields.SiOI_density   = BaryonField[MetalChemNum[MC_SiOI]];
    my_fields.SiO2I_density  = BaryonField[MetalChemNum[MC_SiO2I]];
    my_fields.CH_density     = BaryonField[MetalChemNum[MC_CH]];
    my_fields.CH2_density    = BaryonField[MetalChemNum[MC_CH2]];
    my_fields.COII_density   = BaryonField[MetalChemNum[MC_COII]];
    my_fields.OII_density    = BaryonField[MetalChemNum[MC_OII]];
    my_fields.OHII_density   = BaryonField[MetalChemNum[MC_OHII]];
    my_fields.H2OII_density  = BaryonField[MetalChemNum[MC_H2OII]];
    my_fields.H3OII_density  = BaryonField[MetalChemNum[MC_H3OII]];
    my_fields.O2II_density   = BaryonField[MetalChemNum[MC_O2II]];
  }
#endif

#ifdef TRANSFER
  /* Find RT fields */
  int kphHINum, kphHeINum, kphHeIINum, kdissH2INum,
        gammaNum, kphHMNum, kdissH2IINum;

  IdentifyRadiativeTransferFields(kphHINum, gammaNum, kphHeINum,
                                  kphHeIINum, kdissH2INum, kphHMNum, kdissH2IINum);

  /* unit conversion from Enzo RT units to CGS */
  float rtunits = erg_eV / TimeUnits;

  if( RadiativeTransfer ){
    my_fields.RT_HI_ionization_rate   = BaryonField[kphHINum];

    if (RadiativeTransferHydrogenOnly == FALSE){
      my_fields.RT_HeI_ionization_rate  = BaryonField[kphHeINum];
      my_fields.RT_HeII_ionization_rate = BaryonField[kphHeIINum];
    }

    if (MultiSpecies > 1)
      my_fields.RT_H2_dissociation_rate = BaryonField[kdissH2INum];

    /* need to convert to CGS units */
    for( i = 0; i < size; i++) BaryonField[gammaNum][i] *= rtunits;

    my_fields.RT_heating_rate = BaryonField[gammaNum];
    

  }
#endif // TRANSFER

  float *k_diss_H2_grid = NULL;
  float *k_det_HM_grid = NULL;
  float *k_diss_CO_grid = NULL;
  float *k_ion_CI_grid = NULL;
  float *k_ion_OI_grid = NULL;
  float *isrf_grid = NULL;
  float *EmptyRtArray = NULL;

  //fprintf(stdout, "UseLocalStellarRadiation  = %"ISYM"\n", UseLocalStellarRadiation);
  if (UseLocalStellarRadiation){
    /* Estimate local radiation field from new Stars - CWT 06/07/26 */
    /* Sets the k_*_grid_sum and isrf_grid_sum grid attributes */
    if (this->ComputeLocalStellarRadiation() == FAIL) {
      ENZO_FAIL("Error in grid->ComputeLocalStellarRadiation.\n");
    }

    /* Define Grid */
    k_diss_H2_grid  = new float[size];
    k_det_HM_grid  = new float[size];
    k_diss_CO_grid  = new float[size];
    k_ion_CI_grid  = new float[size];
    k_ion_OI_grid  = new float[size];
    isrf_grid = new float[size];

    for (int i = 0; i < size; i++){
      k_diss_H2_grid[i] = k_diss_H2I_grid_sum;
      k_det_HM_grid[i] = k_det_HM_grid_sum; 
      k_diss_CO_grid[i] = k_diss_COI_grid_sum;
      k_ion_CI_grid[i] = k_ion_CI_grid_sum;
      k_ion_OI_grid[i] = k_ion_OI_grid_sum;
      isrf_grid[i] = isrf_grid_sum;
    }

    my_fields.RT_H2_dissociation_rate =  k_diss_H2_grid;
#ifdef HM_GRACKLE
    my_fields.RT_HM_detachment_rate   =  k_det_HM_grid; //Feeds in Britton's Grackle Branch (foggie-sf) only
    //The following rates are commented out for now, but will feed into the newchem-cpp branch of grackle when ready
    //my_fields.RT_CO_dissociation_rate =  k_diss_CO_grid; 
    //my_fields.RT_CI_ionization_rate   =  k_ion_CI_grid; 
    //my_fields.RT_OI_ionization_rate   =  k_ion_OI_grid; 
#endif
    if (grackle_data->use_isrf_field){
      my_fields.isrf_habing = isrf_grid;
      //fprintf(stdout, " setting isrf_habing  = %"ESYM" (Habing Units)\n", isrf_grid[0]);

    }

    // Need to set the other fields to the same 0 array for now
    EmptyRtArray  = new float[size];


    for (int i = 0; i < size; i++){
      EmptyRtArray[i] = 0;
    }

    my_fields.RT_HI_ionization_rate   = EmptyRtArray;
    my_fields.RT_HeI_ionization_rate  = EmptyRtArray;
    my_fields.RT_HeII_ionization_rate = EmptyRtArray;
    my_fields.RT_heating_rate = EmptyRtArray;
  } // UseLocalStellarRadiation
  /*                                              */

  //fprintf(stdout, "Calling Grackle - %"ISYM"\n", UseLocalStellarRadiation);

  /* Call the chemistry solver. */
  if (solve_chemistry(&grackle_units, &my_fields, (double) dt_cool) == FAIL){
    fprintf(stderr, "Error in Grackle solve_chemistry.\n");
    delete [] TotalDust;
    delete [] TotalSilicate;
    return FAIL;
  }

  if (HydroMethod != Zeus_Hydro) {
    for (i = 0; i < size; i++) {
      BaryonField[TENum][i] = thermal_energy[i] +
        0.5 * POW(BaryonField[Vel1Num][i], 2.0);
      if(GridRank > 1)
        BaryonField[TENum][i] += 0.5 * POW(BaryonField[Vel2Num][i], 2.0);
      if(GridRank > 2)
        BaryonField[TENum][i] += 0.5 * POW(BaryonField[Vel3Num][i], 2.0);

      if( UseMHD ) {
        BaryonField[TENum][i] += 0.5 * (POW(BaryonField[iBx][i], 2.0) + 
                                        POW(BaryonField[iBy][i], 2.0) + 
                                        POW(BaryonField[iBz][i], 2.0)) / 
          BaryonField[DensNum][i];
      }

    } // for (int i = 0; i < size; i++)
  } // if (HydroMethod != Zeus_Hydro)

  if (temp_thermal == TRUE) {
    delete [] thermal_energy;
  }

#ifdef TRANSFER
  if (RadiativeTransfer){
    /* convert the RT units back to Enzo */
    for(i = 0; i < size; i ++) BaryonField[gammaNum][i] /= rtunits;

  }
#endif TRANSFER


  delete [] TotalMetals;
  delete [] TotalDust;
  delete [] TotalSilicate;
  delete [] g_grid_dimension;
  delete [] g_grid_start;
  delete [] g_grid_end;

    if (UseLocalStellarRadiation){
      delete[] k_diss_H2_grid;
      delete[] k_det_HM_grid;
      delete[] k_diss_CO_grid;
      delete[] k_ion_CI_grid;
      delete[] k_ion_OI_grid;
      delete[] isrf_grid;
      delete[] EmptyRtArray;
    }


  LCAPERF_STOP("grid_GrackleWrapper");

#endif
  return SUCCESS;
}
