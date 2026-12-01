/***********************************************************************
/
/  GRID CLASS (CHECK THAT MORE BARYON FIELDS CAN BE ADDED)
/
/  written by: Harrison Lo
/  date:       November 2026
/
/  PURPOSE: Check that the new fields fit and leave the slot at index
/           NumberOfBaryonFields free after insertion. StarParticleHandler
/           uses that slot for the refinement flag field.
/
/  RETURNS:
/    SUCCESS (or throws via ENZO_VFAIL)
/
************************************************************************/

#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"

int grid::CheckBaryonFieldCapacity(int NumberToAdd, const char *Description)
{

  if (NumberOfBaryonFields + NumberToAdd >= MAX_NUMBER_OF_BARYON_FIELDS) {
    ENZO_VFAIL("Cannot add %"ISYM" baryon field(s) (%s): %"ISYM" already "
               "present plus one scratch slot exceeds "
               "MAX_NUMBER_OF_BARYON_FIELDS = %"ISYM". Rebuild with "
               "make max-baryons-###.\n",
               NumberToAdd, Description, NumberOfBaryonFields,
               (int) MAX_NUMBER_OF_BARYON_FIELDS)
  }

  return SUCCESS;
}
