#ifndef CELESTIA_ATMOSPHERE_H
#define CELESTIA_ATMOSPHERE_H
#include "structs.h"

// The Atmosphere settings of Celestia 1.7. Lengths are in km and coefficients are per km.
struct celestia_atmosphere
{
  bool exists;			// false if the world gets no Atmosphere block
  bool from_gases;		// true if worked out from the world's own gases
  const char *based_on;		// the Solar System world it was matched to
  long double height;
  long double rayleigh[3];	// red, green, blue
  long double rayleigh_scale_height;	// 0 means the same as mie_scale_height
  long double mie;
  long double mie_anisotropy;
  long double mie_scale_height;
  long double absorption[3];	// red, green, blue
  long double cloud_height;
  bool has_opaque_haze;		// draw a haze like Titan's at the cloud height
  long double cloud_shadow_depth;
};

celestia_atmosphere get_celestia_atmosphere(planet *);
#endif
