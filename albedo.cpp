#include "albedo.h"
#include <algorithm>
#include <cmath>
#include "const.h"
#include "enviro.h"
#include "own_random.h"
#include "stargen.h"

using namespace std;

/*--------------------------------------------------------------------------*/
/* How bright worlds are                                                    */
/*                                                                          */
/* StarGen's own albedo is the Bond albedo: the share of all the starlight  */
/* that a world reflects. It sets the temperature. How bright a world looks */
/* is something else, because it depends on color and on direction:         */
/*                                                                          */
/*   spherical albedo = geometric albedo * phase integral                   */
/*                                                                          */
/* Both of those are for visible light here. For worlds with air, the ratio */
/* of geometric to Bond albedo and the phase integral are those measured    */
/* for the most similar world of the Solar System:                          */
/*                                                                          */
/*          Bond   geometric  phase integral                                */
/* Venus    0.76   0.689      -                                             */
/* Earth    0.30   0.242      1.22                                          */
/* Mars     0.25   0.170      -                                             */
/* Titan    0.265  0.22       -                                             */
/* Jupiter  0.503  0.538      0.92                                          */
/* Saturn   0.41   0.499      1.42                                          */
/* Uranus   0.349  0.488      1.36                                          */
/* Neptune  0.290  0.442      1.35                                          */
/*                                                                          */
/* Geometric: Mallama et al. 2017 (arXiv:1609.05048), except for Earth and  */
/*   Titan: Robinson 2025 (arXiv:2507.22258), who found that the usual      */
/*   0.434 and 0.367 for Earth are far too high.                            */
/* Bond: Haus et al. 2016 (doi:10.1016/j.icarus.2016.02.048) for Venus, the */
/*   NASA fact sheets for Earth and Mars, Creecy et al. 2021                */
/*   (doi:10.1029/2021GL095356) for Titan, Li et al. 2018                   */
/*   (doi:10.1038/s41467-018-06107-2) for Jupiter, Wang et al. 2024         */
/*   (doi:10.1038/s41467-024-48969-9) for Saturn, Irwin et al. 2025         */
/*   (arXiv:2502.18971) for Uranus, and Pearl & Conrath 1991                */
/*   (doi:10.1029/91JA01087) for Neptune.                                   */
/* Phase integral: Robinson 2025 for Earth, Irwin et al. 2025 for Uranus,   */
/*   and the table in Heng et al. 2025 (arXiv:2511.18497) for the others.   */
/*   It takes Saturn's from Hanel et al. 1983 and Neptune's from Pearl &    */
/*   Conrath 1991. Those of Saturn, Uranus and Neptune are for all          */
/*   sunlight, not just visible light.                                      */
/*                                                                          */
/* Worlds without air have dark edges and a bright peak when full. For icy  */
/* ones and large rocky ones, the phase integral is 0.336 p + 0.479, where  */
/* p is the geometric albedo (Brucker et al. 2009, arXiv:0812.4290, from    */
/* icy moons). For asteroids it is 0.359 + 0.47 p (Shevchenko et al. 2019,  */
/* arXiv:1905.09827).                                                       */
/*                                                                          */
/* Our own choices: Earth's phase integral for Venus, Mars and Titan, which */
/* world each StarGen type is like, and Jupiter's numbers for all gas       */
/* planets that are warmer than Jupiter.                                    */
/*--------------------------------------------------------------------------*/

#define ALBEDO_RANDOM_USE	-1	/* rings use the planet's number, which is never negative */
#define EARTH_PHASE_INTEGRAL	1.22

// Mercury is redder than sunlight, so it reflects less visible light than infrared. This is its
// 0.142 * 0.478, against a Bond albedo of 0.088 (Mallama 2017, arXiv:1703.02670).
#define BARE_ROCK_VISIBLE_RATIO	((0.142 * 0.478) / 0.088)

// From -1 to 1, and most often near 0
static long double spread(planet *the_planet, bool for_ice)
{
  own_random random;
  random.add((unsigned long long)flag_seed);
  random.add((unsigned long long)ALBEDO_RANDOM_USE);
  random.add((double)the_planet->getA());
  random.add((double)the_planet->getMass());
  long double rock = random.number(-0.5, 0.5) + random.number(-0.5, 0.5);
  long double ice = random.number(-0.5, 0.5) + random.number(-0.5, 0.5);
  return for_ice ? ice : rock;
}

/*--------------------------------------------------------------------------*/
/* Rock without air had an albedo of exactly 0.07. Now it is from 0.023 to  */
/* 0.21, like dark and bright asteroids (0.061 * 0.35 and 0.45 * 0.54 in    */
/* Shevchenko et al. 2019), with Mercury's 0.088 near the middle. Carbon    */
/* worlds are half as bright.                                               */
/*--------------------------------------------------------------------------*/
long double bare_rock_factor(planet *the_planet)
{
  long double factor = pow(3.0L, spread(the_planet, false));
  return the_planet->getCmf() >= 0.75 ? factor / 2.0 : factor;
}

/*--------------------------------------------------------------------------*/
/* Ice without air had an albedo of exactly 0.5, but dirty ice is darker,   */
/* and fresh frost is brighter. Now it is from 0.1 to 0.8, up to that of    */
/* Enceladus (0.81, Howett et al. 2010, doi:10.1016/j.icarus.2009.07.016).  */
/* With a trace of air, frost keeps falling. That ice had 0.7, and now it   */
/* is from 0.41 to 0.99, like Pluto (0.41) and Eris (0.99; both Verbiscer   */
/* et al. 2022, doi:10.3847/PSJ/ac63a6).                                    */
/*--------------------------------------------------------------------------*/
long double bare_ice_albedo(planet *the_planet)
{
  if (the_planet->getSurfPressure() > 0.0)
  {
    return ICE_ALBEDO + (0.29 * spread(the_planet, true));
  }
  return 0.45 + (0.35 * spread(the_planet, true));
}

// The geometric albedo p, from the spherical albedo p * (constant + slope * p)
static long double airless_geometric_albedo(long double spherical, long double constant, long double slope)
{
  return (sqrt((constant * constant) + (4.0 * slope * spherical)) - constant) / (2.0 * slope);
}

static world_albedos gas_planet_albedos(planet *the_planet)
{
  static const struct
  {
    long double temp, visible_ratio, phase_integral;
  }
  giants[] = {
    {TEMPERATURE_NEPTUNE,	0.442 / 0.290,	1.35},
    {TEMPERATURE_URANUS,	0.488 / 0.349,	1.36},
    {TEMPERATURE_SATURN,	0.499 / 0.41,	1.42},
    {TEMPERATURE_JUPITER,	0.538 / 0.503,	0.92},
  };
  const int LAST = 3;
  long double temp = min(max(the_planet->getEstimatedTemp(), (long double)TEMPERATURE_NEPTUNE), (long double)TEMPERATURE_JUPITER);
  int i = 0;
  while (i < LAST - 1 && temp > giants[i + 1].temp)
  {
    i++;
  }
  long double share = (temp - giants[i].temp) / (giants[i + 1].temp - giants[i].temp);
  long double visible_ratio = giants[i].visible_ratio + (share * (giants[i + 1].visible_ratio - giants[i].visible_ratio));
  long double phase_integral = giants[i].phase_integral + (share * (giants[i + 1].phase_integral - giants[i].phase_integral));
  
  // Red stars give out more infrared, which gas absorbs, so the Bond albedo is lower there. The
  // color of the planet is the same, so work out what it would have been for the sun.
  world_albedos result;
  result.bond = the_planet->getAlbedo();
  result.geometric = result.bond * sunlight_albedo_ratio(the_planet) * visible_ratio;
  result.spherical = result.geometric * phase_integral;
  return result;
}

world_albedos get_albedos(planet *the_planet)
{
  world_albedos result;
  result.bond = the_planet->getAlbedo();
  
  if (is_gas_planet(the_planet))
  {
    result = gas_planet_albedos(the_planet);
  }
  else if (the_planet->getSurfPressure() < 1.0) // millibars
  {
    bool small_rock = the_planet->getRadius() < 450.0 && the_planet->getImf() <= 0.5 && the_planet->getIceCover() < 0.5;
    long double ice = min(max(the_planet->getIceCover(), 0.0L), 1.0L);
    result.spherical = result.bond * (ice + ((1.0 - ice) * BARE_ROCK_VISIBLE_RATIO));
    result.geometric = small_rock ? airless_geometric_albedo(result.spherical, 0.359, 0.47) : airless_geometric_albedo(result.spherical, 0.479, 0.336);
  }
  else
  {
    long double visible_ratio;
    if (the_planet->getGreenhouseEffect() || the_planet->getType() == tVenusian)
    {
      visible_ratio = 0.689 / 0.76;
    }
    else if (the_planet->getType() == tMartian)
    {
      visible_ratio = 0.170 / 0.25;
    }
    else if (the_planet->getType() == tOil)
    {
      visible_ratio = 0.22 / 0.265;
    }
    else
    {
      visible_ratio = 0.242 / 0.30;
    }
    result.geometric = result.bond * visible_ratio;
    result.spherical = result.geometric * EARTH_PHASE_INTEGRAL;
  }
  result.spherical = min(result.spherical, 1.0L);
  return result;
}
