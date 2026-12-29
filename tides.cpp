#include <algorithm>
#include <cmath>
#include <complex>
#include <string>
#include "const.h"
#include "enviro.h"
#include "structs.h"
#include "tides.h"
#include "utils.h"

using namespace std;

/*--------------------------------------------------------------------------*/
/* Tidal heating                                                            */
/*                                                                          */
/* A world on an eccentric orbit is squeezed and stretched once per orbit,  */
/* and the friction inside it makes heat. The power is                      */
/*                                                                          */
/*   3 * (k2/Q) * S(e) * (n * R)^5 / G,  with S(e) = 3.5 * e^2 for small e  */
/*                                                                          */
/* where n is the orbit's angular speed and R the world's radius. k2/Q says */
/* how much a world yields to tides and how much of that turns into heat.   */
/* It depends on what the inside is like, which depends on the heat, so     */
/* each world settles where it loses as much heat as it makes:              */
/*                                                                          */
/* Rock: hot rock makes the most heat just as it begins to melt, and rock   */
/* that melts further makes less. That keeps the heat within limits, unlike */
/* a fixed k2/Q. (Henning et al. 2009, arXiv:0912.1907; Dobos & Turner      */
/* 2015, arXiv:1502.07090; the numbers are those of Barr et al. 2018,       */
/* arXiv:1712.05641.)                                                       */
/*                                                                          */
/* Ice over an ocean: the shell of ice gets thinner the more heat has to    */
/* get out through it. Its tides are those of Beuthe 2015 for a thin shell  */
/* over an ocean and a rigid inside (arXiv:1504.04574).                     */
/*                                                                          */
/* Results for real moons, in W per m2 of surface (check these after        */
/* changing anything here):                                                 */
/*   Io         1.8. Measured: 1.6 +- 0.8 (k2/Q of Park et al. 2025, Nature */
/*              638, 69), 2.2 +- 0.4 (k2/Q of Lainey et al. 2009)           */
/*   Europa     0.010, and 0.008 from its rock, through 35 km of ice.       */
/*              Measured: 0.015 to 0.035 through 29 +- 10 km (PMC12827049)  */
/*   Enceladus  0.028 through 31 km of ice. Measured: up to 0.068 through   */
/*              21 to 28 km (PMC12594170)                                   */
/*   Mimas      0.18 through 5 km of ice, too much: 20 to 30 km is likely   */
/*                                                                          */
/* The eccentricity is taken as it is. Tides also make orbits rounder, but  */
/* that is up to the code that makes the orbits.                            */
/*                                                                          */
/* Left out: the heat of a world that still spins faster than it orbits     */
/* (for Earth, about 0.007 W/m2), of tides in open oceans, and of gas       */
/* planets, which have no surface to warm.                                  */
/*--------------------------------------------------------------------------*/

static const double GRAVITY = 6.6743E-11;		// m3/kg/s2
static const double STEFAN_BOLTZMANN = 5.670374E-8;	// W/m2/K4
static const double GAS_CONSTANT = 8.314463;		// J/mol/K
static const double SOLAR_CONSTANT = 1361.0;		// W/m2

// Rock, all from Barr et al. except where it says otherwise
static const double ROCK_RIGIDITY = 5.0E10;		// Pa
static const double ROCK_VISCOSITY = 2.13E6;		// Pa s
static const double ROCK_ACTIVATION = 3.33E5;		// J/mol
static const double ROCK_SOLIDUS = 1600.0;		// K, where it begins to melt
static const double ROCK_BREAKDOWN = 1800.0;		// K, where half is molten, and it stops being solid
static const double ROCK_LIQUIDUS = 2000.0;		// K
static const double ROCK_CONDUCTIVITY = 3.2;		// W/m/K
static const double ROCK_EXPANSION = 3.0E-5;		// 1/K
static const double ROCK_HEAT_CAPACITY = 1200.0;	// J/kg/K
// How fast melt softens rock. Published values are 10 to 40. This one was picked to come close to both
// Io's heat and Europa's, whose rock doesn't seem to be partly molten.
static const double ROCK_MELT_SOFTENING = 36.0;
// Q of cold rock. Between those of the Moon (about 38) and of the solid Earth (about 280), and near that of Mars.
static const double COLD_ROCK_Q = 100.0;
// Smaller balls of rock cool too fast to melt: it takes a billion years for heat to get out of 560 km.
static const double MIN_MOLTEN_ROCK_RADIUS = 5.6E5;	// m
// Small cores under an ocean are loose rock with water in it. Choblet et al. 2017 (Nature Astronomy 1, 841)
// needed 1E7 to 1E8 Pa and 0.2 to 0.8 to explain the heat of Enceladus.
static const double LOOSE_ROCK_RIGIDITY = 5.0E7;	// Pa
static const double LOOSE_ROCK_FRICTION = 0.5;

// Ice, from Barr et al. except where it says otherwise
static const double ICE_RIGIDITY = 3.3E9;		// Pa
static const double ICE_MELTING_VISCOSITY = 1.0E14;	// Pa s, in the middle of the usual 1E13 to 1E15
static const double ICE_ACTIVATION = 5.94E4;		// J/mol
static const double ICE_POISSON_RATIO = 0.33;
static const double ICE_CONDUCTIVITY = 651.0;		// W/m, divided by the temperature (Petrenko & Whitworth 1999)
static const double WATER_DENSITY = 1000.0;		// kg/m3
// Deeper down, ice turns into denser kinds that sink, so an ocean's lid can't be thicker than this
static const double MAX_ICE_PRESSURE = 2.09E8;		// Pa
static const double ICE_MELTING_DROP = 22.0;		// K, how much lower ice melts at that pressure
static const double MIN_ICE_SHELL = 100.0;		// m

// Io, from its measured k2/Q of 0.015 (Lainey et al. 2009, Nature 459, 957)
static const double IO_HEAT = 2.24;			// W/m2
// Limits for life of Barnes et al. 2009 (arXiv:0906.1785)
static const double MAX_HABITABLE_TIDES = 2.0;		// W/m2, volcanoes all over, as on Io
static const double MIN_TECTONIC_HEAT = 0.04;		// W/m2, when Mars seems to have gone quiet
static const double NOTICEABLE_TIDES = 0.001;		// W/m2, less warms no world by even 1 degree

struct layer
{
  double mass;		// kg, including everything below
  double radius;	// m
  double density;	// kg/m3
  double gravity;	// m/s2
  double stiffness;	// what the rigidity has to be compared with, in Pa
};

static layer make_layer(double mass, double radius)
{
  layer result;
  result.mass = mass;
  result.radius = radius;
  result.density = mass / (4.0 / 3.0 * PI * radius * radius * radius);
  result.gravity = GRAVITY * mass / (radius * radius);
  result.stiffness = result.density * result.gravity * radius;
  return result;
}

// S(e) for any eccentricity, from Leconte et al. 2010 (arXiv:1004.0463), for a world without axial tilt
// that turns "turns" times per orbit.
static double tidal_shape(double e, double turns)
{
  const double e2 = e * e;
  const double q = 1.0 - e2;
  const double na = (1.0 + e2 * (31.0 / 2.0 + e2 * (255.0 / 8.0 + e2 * (185.0 / 16.0 + e2 * 25.0 / 64.0)))) / pow(q, 7.5);
  const double n = (1.0 + e2 * (15.0 / 2.0 + e2 * (45.0 / 8.0 + e2 * 5.0 / 16.0))) / pow(q, 6.0);
  const double omega = (1.0 + e2 * (3.0 + e2 * 3.0 / 8.0)) / pow(q, 4.5);
  return max(0.0, na - 2.0 * n * turns + omega * turns * turns);
}

// Viscosity (Pa s) and rigidity (Pa) of rock at a temperature between the solidus and the breakdown
static double rock_viscosity(double temp)
{
  const double melt = max(0.0, (temp - ROCK_SOLIDUS) / (ROCK_LIQUIDUS - ROCK_SOLIDUS));
  return ROCK_VISCOSITY * exp(ROCK_ACTIVATION / (GAS_CONSTANT * temp) - ROCK_MELT_SOFTENING * melt);
}

static double rock_rigidity(double temp)
{
  return temp <= ROCK_SOLIDUS ? ROCK_RIGIDITY : min(ROCK_RIGIDITY, pow(10.0, 8.2E4 / temp - 40.6));
}

// k2/Q of a ball that flows like honey when pushed slowly, and springs back when pushed fast
static double maxwell_dissipation(const layer &ball, double viscosity, double rigidity, double speed)
{
  const double flow = viscosity * speed;
  const double resistance = (1.0 + 19.0 * rigidity / (2.0 * ball.stiffness)) * flow / rigidity;
  return 57.0 * flow / (4.0 * ball.stiffness * (1.0 + resistance * resistance));
}

// Heat that moving rock carries to the top of a mantle, in W/m2 (Solomatov & Moresi 2000, as in Barr et al.)
static double rock_cooling(const layer &ball, double temp)
{
  const double softening = ROCK_ACTIVATION / (GAS_CONSTANT * temp * temp);
  const double diffusivity = ROCK_CONDUCTIVITY / (ball.density * ROCK_HEAT_CAPACITY);
  return 0.53 * pow(softening, -4.0 / 3.0) * cbrt(ball.density * ball.gravity * ROCK_EXPANSION * pow(ROCK_CONDUCTIVITY, 3.0) / (diffusivity * rock_viscosity(temp)));
}

// Heat of a ball of rock per m2 of its surface. "forcing" is that heat for a k2/Q of 1.
static double rock_heat(const layer &rock, double forcing, double speed)
{
  const double cold = forcing * 1.5 / (1.0 + 19.0 * ROCK_RIGIDITY / (2.0 * rock.stiffness)) / COLD_ROCK_Q;
  // Smaller balls of rock melt too if tides heat them faster than the heat can seep out
  if (rock.radius < MIN_MOLTEN_ROCK_RADIUS && cold < ROCK_CONDUCTIVITY * ROCK_SOLIDUS / rock.radius)
  {
    return cold;
  }
  // The hottest balance is the stable one: any hotter, and the rock would lose more heat than it makes.
  const double step = 2.0;
  double too_hot = ROCK_BREAKDOWN;
  for (double temp = ROCK_BREAKDOWN; temp >= ROCK_SOLIDUS; temp -= step)
  {
    if (forcing * maxwell_dissipation(rock, rock_viscosity(temp), rock_rigidity(temp), speed) >= rock_cooling(rock, temp))
    {
      double too_cold = temp;
      for (int i = 0; i < 20; i++)
      {
	const double middle = (too_hot + too_cold) / 2.0;
	if (forcing * maxwell_dissipation(rock, rock_viscosity(middle), rock_rigidity(middle), speed) >= rock_cooling(rock, middle))
	{
	  too_cold = middle;
	}
	else
	{
	  too_hot = middle;
	}
      }
      return rock_cooling(rock, too_cold);
    }
    too_hot = temp;
  }
  return cold;
}

// Heat of a small core of loose, wet rock per m2 of its surface
static double loose_rock_heat(const layer &rock, double forcing)
{
  const complex<double> rigidity = LOOSE_ROCK_RIGIDITY * complex<double>(sqrt(1.0 - LOOSE_ROCK_FRICTION * LOOSE_ROCK_FRICTION), LOOSE_ROCK_FRICTION);
  const complex<double> love_number = 1.5 / (1.0 + rigidity * 19.0 / (2.0 * rock.stiffness));
  // It can't make more heat than rock that is about to fall apart can get rid of
  return min(forcing * fabs(love_number.imag()), rock_cooling(rock, ROCK_BREAKDOWN));
}

// Heat from rock decaying, in W/kg, the usual mix of meteorites. Mordasini et al. 2012 (arXiv:1206.3303)
static double radioactive_heat(double age)
{
  const double billions = age / 1.0E9;
  return 3.723E-11 * exp(-0.543 * billions) + 2.899E-12 * exp(-0.155 * billions) + 1.441E-12 * exp(-0.0495 * billions);
}

static double ice_melting_point(const layer &world, double thickness)
{
  return FREEZING_POINT_OF_WATER - ICE_MELTING_DROP * min(1.0, WATER_DENSITY * world.gravity * thickness / MAX_ICE_PRESSURE);
}

// Heat of a shell of ice that floats on an ocean, per m2 of the world's surface
static double ice_shell_heat(const layer &world, double forcing, double speed, double surface_temp, double thickness)
{
  const double bottom_temp = ice_melting_point(world, thickness);
  const int slices = 40;
  complex<double> rigidity = 0.0;
  for (int i = 0; i < slices; i++)
  {
    // Ice conducts heat better the colder it is, which gives this shape
    const double temp = surface_temp * pow(bottom_temp / surface_temp, (i + 0.5) / slices);
    const double viscosity = ICE_MELTING_VISCOSITY * exp(min(60.0, ICE_ACTIVATION / GAS_CONSTANT * (1.0 / temp - 1.0 / FREEZING_POINT_OF_WATER)));
    const complex<double> flow(0.0, viscosity * speed);
    rigidity += ICE_RIGIDITY * flow / (ICE_RIGIDITY + flow) / (double)slices;
  }
  const double share = WATER_DENSITY / world.density;
  const complex<double> spring = 8.0 * (1.0 + ICE_POISSON_RATIO) / (5.0 + ICE_POISSON_RATIO) * rigidity * thickness / (WATER_DENSITY * world.gravity * world.radius * world.radius);
  const double free_height = 5.0 / (5.0 - 3.0 * share);
  const complex<double> height = free_height / (1.0 + free_height * spring);
  return forcing * 0.6 * share * norm(height) * spring.imag();
}

/*--------------------------------------------------------------------------*/
/* Finds the tidal heat of a world, and whether that and the radioactive    */
/* heat of its rock keep an ocean liquid under its ice. Needs the world's   */
/* size, composition, orbit and day, and the mass that it orbits.           */
/*--------------------------------------------------------------------------*/

void set_tidal_heat(planet *the_planet, long double surface_temp)
{
  the_planet->setTidalHeat(0);
  the_planet->setIceShell(0);
  
  const bool is_moon = the_planet->getMoonA() > 0.0;
  const double period = the_planet->getOrbPeriod() * 24.0 * SECONDS_PER_HOUR;
  const double e = min(0.95L, is_moon ? the_planet->getMoonE() : the_planet->getE());
  if (!is_gas_planet(the_planet) && period > 0.0 && the_planet->getMass() > 0.0 && the_planet->getRadius() > 0.0)
  {
    const layer world = make_layer(the_planet->getMass() * SOLAR_MASS_IN_KILOGRAMS, the_planet->getRadius() * 1000.0);
    const double speed = 2.0 * PI / period;
    const double turns = the_planet->getResonantPeriod() && the_planet->getDay() > 0.0 ? the_planet->getOrbPeriod() * 24.0 / the_planet->getDay() : 1.0;
    // The orbit's speed stands for the mass that raises the tides. That is only right if the world is much
    // lighter than what it orbits, so correct it for the rest.
    const double parent_mass = the_planet->getTideMass() * SOLAR_MASS_IN_KILOGRAMS;
    const double parent_share = parent_mass > 0.0 ? parent_mass / (parent_mass + world.mass) : 1.0;
    const double shape = 3.0 * tidal_shape(e, turns) * parent_share * parent_share * pow(speed, 5.0) / (GRAVITY * 4.0 * PI);
    
    const double ice_fraction = the_planet->getImf();
    double rock_radius = world.radius;
    if (ice_fraction >= 1.0)
    {
      rock_radius = 0.0;
    }
    else if (ice_fraction > 0.0)
    {
      rock_radius = 1000.0 * radius_improved(the_planet->getMass() * (1.0 - ice_fraction), 0.0, the_planet->getRmf() / (1.0 - ice_fraction), the_planet->getCmf(), false, the_planet->getOrbitZone(), the_planet);
      rock_radius = min(rock_radius, world.radius);
    }
    
    double dry_heat = 0.0;	// without an ocean, per m2 of the surface
    double wet_heat = 0.0;	// of the rock under an ocean, the same
    double other_heat = 0.0;
    if (rock_radius > 0.0)
    {
      const layer rock = make_layer(world.mass * (1.0 - ice_fraction), rock_radius);
      const double forcing = shape * pow(rock.radius, 3.0);
      const double area = pow(rock.radius / world.radius, 2.0);
      const double total = rock_heat(rock, forcing, speed);
      dry_heat = area * total;
      if (ice_fraction > 0.0)
      {
	// Water above the rock evens out some of the pull, but its own gravity adds to it
	const double pull = max(0.0, 1.0 - WATER_DENSITY / rock.density) / (1.0 - 0.6 * min(1.0, WATER_DENSITY / world.density));
	wet_heat = area * (rock.radius < MIN_MOLTEN_ROCK_RADIUS ? loose_rock_heat(rock, forcing * pull * pull) : rock_heat(rock, forcing * pull * pull, speed));
      }
      other_heat = radioactive_heat(the_planet->getTheSun().getAge()) * rock.mass / (4.0 * PI * world.radius * world.radius);
    }
    
    double heat = dry_heat;
    const double ice_depth = min(world.radius - rock_radius, MAX_ICE_PRESSURE / (WATER_DENSITY * world.gravity));
    if (ice_fraction > 0.0 && surface_temp >= FREEZING_POINT_OF_WATER)
    {
      heat = wet_heat;
    }
    else if (ice_fraction > 0.0 && surface_temp > 0.0 && the_planet->getRadius() >= round_threshold(the_planet->getDensity()))
    {
      // Make the ice thicker until it lets out no more heat than there is
      const double forcing = shape * pow(world.radius, 3.0);
      double step = 1.25;
      double thickness = MIN_ICE_SHELL;
      while (thickness < ice_depth)
      {
	const double shell_heat = ice_shell_heat(world, forcing, speed, surface_temp, thickness);
	const double lost = ICE_CONDUCTIVITY * log(ice_melting_point(world, thickness) / surface_temp) / thickness;
	if (shell_heat + wet_heat + other_heat < lost)
	{
	  thickness *= step;
	}
	else if (step > 1.001 && thickness > MIN_ICE_SHELL)
	{
	  // Too thick now, so go back and look closer
	  thickness /= step;
	  step = sqrt(step);
	  thickness *= step;
	}
	else
	{
	  heat = shell_heat + wet_heat;
	  the_planet->setIceShell(thickness / 1000.0);
	  break;
	}
      }
    }
    the_planet->setTidalHeat(heat);
  }
  the_planet->setHzd(calcHzd(the_planet));
}

// Adds the tidal heat to what a world would have from sunlight alone, given and returned as a temperature
long double warm_by_tides(planet *the_planet, long double temp)
{
  const long double heat = the_planet->getTidalHeat();
  return has_noticeable_tides(the_planet) ? pow1_4(pow(temp, 4.0L) + heat / STEFAN_BOLTZMANN) : temp;
}

/*--------------------------------------------------------------------------*/
/* Where a world is for the habitable zone, in AU. Heat from inside warms   */
/* a world like more sunlight does (Heller & Barnes 2013, arXiv:1209.5323), */
/* so this is where sunlight alone would give it as much heat.              */
/*--------------------------------------------------------------------------*/

long double habitable_zone_position(planet *the_planet)
{
  const long double heat = the_planet->getTidalHeat();
  if (!has_noticeable_tides(the_planet))
  {
    return the_planet->getA();
  }
  sun &the_sun = the_planet->getTheSun();
  const long double light = the_sun.getIsCircumbinary() ? the_sun.getCombinedLuminosity() : the_sun.getLuminosity();
  const long double sunlight = SOLAR_CONSTANT * light / pow2(the_planet->getA()) * (1.0 - EARTH_ALBEDO) / 4.0;
  return the_planet->getA() / sqrt(1.0 + heat / sunlight);
}

bool is_too_volcanic(planet *the_planet)
{
  return the_planet->getTidalHeat() > MAX_HABITABLE_TIDES;
}

bool has_noticeable_tides(planet *the_planet)
{
  return the_planet->getTidalHeat() >= NOTICEABLE_TIDES;
}

string tidal_heat_effect(planet *the_planet)
{
  const long double heat = the_planet->getTidalHeat();
  string text = toString(heat / IO_HEAT, 3) + " times Io's";
  if (the_planet->getIceShell() > 0.0)
  {
    return text;
  }
  if (heat >= IO_HEAT / 2.0)
  {
    text += ", volcanoes all over";
  }
  else if (heat >= MIN_TECTONIC_HEAT)
  {
    text += ", enough for volcanoes";
  }
  return text;
}

string hidden_ocean_description(planet *the_planet)
{
  return "Likely, under about " + toString(the_planet->getIceShell(), 1) + " km of ice";
}
