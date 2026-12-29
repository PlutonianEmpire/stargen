#ifndef TIDES_H
#define TIDES_H

#include <string>
#include "structs.h"

void set_tidal_heat(planet *, long double);
long double warm_by_tides(planet *, long double);
long double habitable_zone_position(planet *);
bool is_too_volcanic(planet *);
bool has_noticeable_tides(planet *);
string tidal_heat_effect(planet *);
string hidden_ocean_description(planet *);

#endif
