#ifndef ALBEDO_H
#define ALBEDO_H
#include "structs.h"

struct world_albedos
{
  long double bond;		// share of all starlight reflected, in all directions
  long double geometric;	// brightness in visible light when full, against a flat white disk
  long double spherical;	// share of visible light reflected, in all directions
};

world_albedos get_albedos(planet *);
long double bare_rock_factor(planet *);
long double bare_ice_albedo(planet *);
#endif
