#include "rings.h"
#include <cmath>
#include <cstring>
#include <string>
#include "const.h"
#include "enviro.h"
#include "stargen.h"

using namespace std;

/*--------------------------------------------------------------------------*/
/* Planetary rings                                                          */
/*                                                                          */
/* Measured or worked out by others:                                        */
/*                                                                          */
/* Outer edge: ring material can't gather into moons where it is less dense */
/* than the Roche critical density, 3M / (1.6 a^3). At the edges of the     */
/* real main rings that is about 0.4 g/cc for Saturn, 0.8 for Neptune, 1.2  */
/* for Uranus and 1.7 for Jupiter (Tiscareno et al. 2013,                   */
/* doi:10.1088/2041-8205/765/2/L28).                                        */
/*                                                                          */
/* Dense rings: all those known around the giant planets are between Saturn */
/* and Uranus, where the ring material is near 70 K. Ice may be too weak    */
/* there to gather into moons (Hedman 2015,                                 */
/* doi:10.1088/2041-8205/801/2/L33, who calls it a hypothesis).             */
/*                                                                          */
/* Rock instead of ice: a block of ice loses 1 m in a billion years at 114  */
/* K, 15 times that at 120 K and 700 times that at 130 K. This follows from */
/* the vapour pressure in Murphy & Koop 2005 (doi:10.1256/qj.04.94) and the */
/* rate of evaporation into a vacuum. Closer planets can have rocky rings   */
/* (Schlichting & Chang 2011, doi:10.1088/0004-637X/734/2/117).             */
/*                                                                          */
/* Big rings are rare close to the star: fewer than 2% of planets there     */
/* have rings wider than 1.8 planet radii (Umetani et al. 2024,             */
/* doi:10.1093/pasj/psae101).                                               */
/*                                                                          */
/* Small worlds: the rings of Chariklo, Haumea and Quaoar are 3.2 to 7.9    */
/* radii out (Sicardy et al. 2024, arXiv:2411.07026). They are near where   */
/* the world turns three times per orbit (Morgado et al. 2023,              */
/* doi:10.1038/s41586-022-05629-6), but StarGen's small worlds turn too     */
/* slowly to use that: it would put rings about 20 radii out.               */
/*                                                                          */
/* Our own estimates: every chance in ring_chances, the ranges of density   */
/* around the measured ones, the size of dusty rings, and the 1400 K limit. */
/* The only planets known to have rings are four giants, and all four of    */
/* them do, so there is little to go on.                                    */
/*--------------------------------------------------------------------------*/

#define RING_EDGE_CONSTANT		1.6	/* gamma in Tiscareno et al. 2013 */
#define RING_ICE_LIMIT			114.0	/* K, warmer rings are rocky */
#define RING_WEAK_ICE_MIN		60.0	/* K, for a black body; Uranus is at 64 */
#define RING_WEAK_ICE_MAX		100.0	/* K, for a black body; Saturn is at 90 */
#define RING_HOT_LIMIT			500.0	/* K */
#define RING_ROCK_LIMIT			1400.0	/* K, no rings closer to the star than this */
#define RING_MIN_INNER			1.1	/* planet radii; Saturn's D ring starts here */
#define RING_MIN_WIDTH			0.03	/* of the outer edge */
#define RING_SMALL_WORLD_RADIUS		1200.0	/* km */
#define RING_SMALL_WORLD_CHANCE		0.1
#define RING_SMALL_WORLD_MIN		3.2	/* planet radii, for Haumea's ring */
#define RING_SMALL_WORLD_MAX		7.9	/* planet radii, for Quaoar's outer ring */
#define SMALL_GAS_PLANET_MASS		10.0	/* earth masses */

bool do_rings = true;

enum ring_type { ringsBroad, ringsNarrow, ringsFaint, ringsDusty, ringSingle };
enum ring_material { ringsIcy, ringsDark, ringsRocky, ringsDust };

/*--------------------------------------------------------------------------*/
/* What rings can look like. Each look is a texture for Celestia and a      */
/* picture for the web pages, both drawn by                                 */
/* tools/ring_graphics/make_ring_graphics.py, which has the same opacities  */
/* and shapes. An optical depth of 1 lets 37% of the light through.         */
/*--------------------------------------------------------------------------*/

struct ring_look
{
  const char *name;		// of the files
  ring_type type;
  ring_material material;
  long double inner_to_outer;	// inner edge / outer edge
  const char *opacity;		// optical depth
  long double inner;		// km, only for real rings
  long double outer;
  const char *parts;
};

static const ring_look ring_looks[] =
{
  // Real rings, from the vital statistics tables of the PDS Ring-Moon Systems
  // Node (https://pds-rings.seti.org) and, for Jupiter, de Pater et al. 2018
  // (arXiv:1707.00806). See knownRings in planets.cpp.
  {"jupiter", ringsDusty, ringsDust, 0.451, "0.00000001 to 0.000005", 100000.0, 221900.0, "halo, main ring and the gossamer rings of Amalthea and Thebe"},
  {"saturn", ringsBroad, ringsIcy, 0.476, "0.00001 to 5", 66900.0, 140612.0, "D ring, C ring, B ring, Cassini Division, A ring and F ring"},
  {"uranus", ringsNarrow, ringsDark, 0.738, "0.1 to 2.3", 37850.0, 51300.0, "zeta, 6, 5, 4, alpha, beta, eta, gamma, delta, lambda and epsilon"},
  {"neptune", ringsFaint, ringsDark, 0.649, "0.0001 to 0.1", 41000.0, 63200.0, "Galle, Le Verrier, Lassell, Arago and Adams"},
  // Made up
  {"ice-broad1", ringsBroad, ringsIcy, 0.55, "0.05 to 3", 0, 0, ""},
  {"ice-broad2", ringsBroad, ringsIcy, 0.62, "0.05 to 3", 0, 0, ""},
  {"ice-broad3", ringsBroad, ringsIcy, 0.50, "0.05 to 3", 0, 0, ""},
  {"ice-broad4", ringsBroad, ringsIcy, 0.68, "0.05 to 3", 0, 0, ""},
  {"ice-broad5", ringsBroad, ringsIcy, 0.58, "0.05 to 3", 0, 0, ""},
  {"dark-broad1", ringsBroad, ringsDark, 0.60, "0.05 to 2", 0, 0, ""},
  {"dark-broad2", ringsBroad, ringsDark, 0.68, "0.05 to 2", 0, 0, ""},
  {"rock-broad1", ringsBroad, ringsRocky, 0.60, "0.05 to 2", 0, 0, ""},
  {"rock-broad2", ringsBroad, ringsRocky, 0.68, "0.05 to 2", 0, 0, ""},
  {"rock-broad3", ringsBroad, ringsRocky, 0.55, "0.05 to 2", 0, 0, ""},
  {"ice-narrow1", ringsNarrow, ringsIcy, 0.75, "0.3 to 2", 0, 0, ""},
  {"ice-narrow2", ringsNarrow, ringsIcy, 0.68, "0.3 to 2", 0, 0, ""},
  {"dark-narrow1", ringsNarrow, ringsDark, 0.80, "0.3 to 2", 0, 0, ""},
  {"dark-narrow2", ringsNarrow, ringsDark, 0.72, "0.3 to 2", 0, 0, ""},
  {"dark-narrow3", ringsNarrow, ringsDark, 0.66, "0.3 to 2", 0, 0, ""},
  {"rock-narrow1", ringsNarrow, ringsRocky, 0.78, "0.3 to 2", 0, 0, ""},
  {"rock-narrow2", ringsNarrow, ringsRocky, 0.70, "0.3 to 2", 0, 0, ""},
  {"dark-faint1", ringsFaint, ringsDark, 0.65, "0.0001 to 0.1", 0, 0, ""},
  {"dark-faint2", ringsFaint, ringsDark, 0.72, "0.0001 to 0.1", 0, 0, ""},
  {"dark-faint3", ringsFaint, ringsDark, 0.60, "0.0001 to 0.1", 0, 0, ""},
  {"rock-faint1", ringsFaint, ringsRocky, 0.65, "0.0001 to 0.1", 0, 0, ""},
  {"rock-faint2", ringsFaint, ringsRocky, 0.72, "0.0001 to 0.1", 0, 0, ""},
  {"dust1", ringsDusty, ringsDust, 0.50, "0.00000001 to 0.00001", 0, 0, ""},
  {"dust2", ringsDusty, ringsDust, 0.62, "0.00000001 to 0.00001", 0, 0, ""},
  {"dust3", ringsDusty, ringsDust, 0.56, "0.00000001 to 0.00001", 0, 0, ""},
  {"ice-single", ringSingle, ringsIcy, 0.97, "0.3 to 0.7", 0, 0, ""},
  {"dark-single", ringSingle, ringsDark, 0.97, "0.3 to 0.7", 0, 0, ""}
};

static const int ring_look_count = sizeof(ring_looks) / sizeof(ring_looks[0]);

/*--------------------------------------------------------------------------*/
/* The chance of each type of ring. What is left is the chance of none.     */
/*--------------------------------------------------------------------------*/

struct ring_chance
{
  long double broad, narrow, faint, dusty;
};

static const ring_chance giants_with_weak_ice = {0.35, 0.35, 0.20, 0.10};
static const ring_chance other_icy_giants = {0.05, 0.10, 0.45, 0.30};
static const ring_chance warm_giants = {0.015, 0.05, 0.15, 0.50};
static const ring_chance hot_giants = {0.005, 0.01, 0.04, 0.15};
static const ring_chance solid_planets = {0.005, 0.01, 0.01, 0.03};

/*--------------------------------------------------------------------------*/
/* Rings have random numbers of their own, so that adding them did not      */
/* change the planets and moons of any seed. The numbers depend only on the */
/* seed and the planet, so they are also the same for any -cores.           */
/* This is Sebastiano Vigna's splitmix64, which is in the public domain.    */
/*--------------------------------------------------------------------------*/

class ring_random
{
private:
  unsigned long long state;
  unsigned long long next()
  {
    unsigned long long z = (state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  void add(unsigned long long value)
  {
    state ^= value;
    state = next();
  }
  void add(double value)
  {
    unsigned long long bits = 0;
    memcpy(&bits, &value, sizeof(value));
    add(bits);
  }
public:
  ring_random(long seed, int planet_no, planet *the_planet) : state(0)
  {
    add((unsigned long long)seed);
    add((unsigned long long)planet_no);
    add((double)the_planet->getA());
    add((double)the_planet->getMass());
  }
  long double number(long double low, long double high)
  {
    return low + ((high - low) * ((next() >> 11) / 9007199254740992.0L));	// 2^53
  }
};

// The distance in km at which material of this density (g/cc) can gather into moons
static long double ring_edge(planet *the_planet, long double density)
{
  return pow((3.0 * the_planet->getMass() * SOLAR_MASS_IN_GRAMS) / (RING_EDGE_CONSTANT * density), 1.0 / 3.0) / CM_PER_KM;
}

/*--------------------------------------------------------------------------*/
/* How far out a moon leaves room for rings, in km. A moon clears the       */
/* orbits within 1.3 a (m/M)^(2/7) of its own (Wisdom 1980,                 */
/* doi:10.1086/112778).                                                     */
/*--------------------------------------------------------------------------*/

static long double room_inside_moon(planet *the_planet, planet *moon)
{
  long double distance = moon->getMoonA() * KM_PER_AU;
  return distance * (1.0 - moon->getMoonE() - (1.3 * pow(moon->getMass() / the_planet->getMass(), 2.0 / 7.0)));
}

static int pick_look(ring_type type, ring_material material, long double random)
{
  int matches = 0;
  for (int pass = 0; pass < 2; pass++)
  {
    int wanted = (int)(random * matches);
    int found = 0;
    for (int i = 0; i < ring_look_count; i++)
    {
      if (ring_looks[i].type == type && ring_looks[i].material == material && ring_looks[i].outer == 0)
      {
	if (pass == 1 && found == wanted)
	{
	  return i;
	}
	found++;
      }
    }
    matches = found;
  }
  return -1;
}

static int find_look(const string &name)
{
  for (int i = 0; i < ring_look_count; i++)
  {
    if (name == ring_looks[i].name)
    {
      return i;
    }
  }
  return -1;
}

void generate_rings(planet *the_planet, sun &the_sun, int planet_no, bool do_moons)
{
  the_planet->setRings(-1, 0, 0);
  if (!do_rings)
  {
    return;
  }
  
  // The Solar System's rings are known, and so is where there are none
  if (the_planet->getOnlyKnownMoons())
  {
    int known = find_look(the_planet->getKnownRings());
    if (known >= 0)
    {
      the_planet->setRings(known, ring_looks[known].inner, ring_looks[known].outer);
    }
    return;
  }
  
  // Always take the same numbers, so that a change to one choice leaves the others alone
  ring_random random(flag_seed, planet_no, the_planet);
  long double type_number = random.number(0.0, 1.0);
  long double material_number = random.number(0.0, 1.0);
  long double density_number = random.number(0.0, 1.0);
  long double size_number = random.number(0.0, 1.0);
  long double look_number = random.number(0.0, 1.0);
  
  long double luminosity = the_sun.getIsCircumbinary() ? the_sun.getCombinedLuminosity() : the_sun.getLuminosity();
  long double temperature = 278.5 * pow(luminosity, 0.25) / sqrt(the_planet->getA());	// of a black body
  bool icy = temperature < RING_ICE_LIMIT;
  if (the_planet->getType() == tAsteroids || temperature > RING_ROCK_LIMIT)
  {
    return;
  }
  
  ring_type type;
  if (icy && !is_gas_planet(the_planet) && the_planet->getRadius() < RING_SMALL_WORLD_RADIUS)
  {
    if (type_number >= RING_SMALL_WORLD_CHANCE)
    {
      return;
    }
    type = ringSingle;
  }
  else
  {
    ring_chance chances = solid_planets;
    if (is_gas_planet(the_planet))
    {
      if (temperature >= RING_WEAK_ICE_MIN && temperature <= RING_WEAK_ICE_MAX)
      {
	chances = giants_with_weak_ice;
      }
      else if (icy)
      {
	chances = other_icy_giants;
      }
      else if (temperature < RING_HOT_LIMIT)
      {
	chances = warm_giants;
      }
      else
      {
	chances = hot_giants;
      }
      if ((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) < SMALL_GAS_PLANET_MASS)
      {
	type_number *= 2.0;	// half the chance of each type
      }
    }
    
    if ((type_number -= chances.broad) < 0.0)
    {
      type = ringsBroad;
    }
    else if ((type_number -= chances.narrow) < 0.0)
    {
      type = ringsNarrow;
    }
    else if ((type_number -= chances.faint) < 0.0)
    {
      type = ringsFaint;
    }
    else if ((type_number -= chances.dusty) < 0.0)
    {
      type = ringsDusty;
    }
    else
    {
      return;
    }
  }
  
  // What the rings are made of, and how dense that is in g/cc
  ring_material material;
  long double density;
  if (type == ringsDusty)
  {
    material = ringsDust;
    density = 0;
  }
  else if (!icy)
  {
    material = ringsRocky;
    density = 1.5 + (1.5 * density_number);
  }
  else if ((type == ringsBroad && material_number < 0.85) || (type == ringsNarrow && material_number < 0.25) || (type == ringSingle && material_number < 0.5))
  {
    material = ringsIcy;
    density = 0.35 + (0.15 * density_number);
  }
  else
  {
    material = ringsDark;
    density = 0.8 + (0.6 * density_number);
  }
  
  int look = pick_look(type, material, look_number);
  if (look < 0)
  {
    return;
  }
  
  long double planet_radius = the_planet->getEquatrorialRadius();
  long double outer;
  if (type == ringsDusty)
  {
    // Dust comes off small moons, so it isn't limited to where moons can't form.
    outer = planet_radius * (1.7 + (0.9 * size_number));
  }
  else if (type == ringSingle)
  {
    outer = planet_radius * (RING_SMALL_WORLD_MIN + ((RING_SMALL_WORLD_MAX - RING_SMALL_WORLD_MIN) * size_number));
  }
  else
  {
    outer = ring_edge(the_planet, density);
  }
  long double full_size = outer;
  
  // The star pulls away what is too far out, and moons clear the space around them
  outer = min(outer, max_moon_distance(the_planet, the_sun));
  if (do_moons)
  {
    for (planet *moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
    {
      outer = min(outer, room_inside_moon(the_planet, moon));
    }
  }
  if (type == ringSingle && outer < full_size)
  {
    return;	// a moon or the star would pull it apart
  }
  
  long double inner = max(outer * ring_looks[look].inner_to_outer, planet_radius * RING_MIN_INNER);
  if (!(outer - inner >= outer * RING_MIN_WIDTH * 0.99))	// also if either isn't a number
  {
    return;
  }
  the_planet->setRings(look, inner, outer);
}

bool has_rings(planet *the_planet)
{
  return the_planet->getRingLook() >= 0;
}

string ring_description(planet *the_planet)
{
  const ring_look &look = ring_looks[the_planet->getRingLook()];
  string material = "dusty";
  if (look.material == ringsIcy)
  {
    material = "icy";
  }
  else if (look.material == ringsDark)
  {
    material = "dark icy";
  }
  else if (look.material == ringsRocky)
  {
    material = "rocky";
  }
  
  switch (look.type)
  {
    case ringsBroad:
      return "Broad " + material + " rings";
    case ringsNarrow:
      return "Narrow " + material + " rings";
    case ringsFaint:
      return "Faint " + material + " rings";
    case ringSingle:
      return "Single " + material + " ring";
    default:
      return "Thin dusty rings";
  }
}

string ring_opacity(planet *the_planet)
{
  return ring_looks[the_planet->getRingLook()].opacity;
}

string ring_parts(planet *the_planet)
{
  return ring_looks[the_planet->getRingLook()].parts;
}

string ring_picture(planet *the_planet)
{
  return string("Rings-") + ring_looks[the_planet->getRingLook()].name + ".png";
}

string ring_texture(planet *the_planet)
{
  return string("stargen-rings-") + ring_looks[the_planet->getRingLook()].name + ".*";
}

// Thin and transparent rings are drawn wider and less transparent than they are
bool rings_are_exaggerated(planet *the_planet)
{
  return ring_looks[the_planet->getRingLook()].type != ringsBroad;
}

/*--------------------------------------------------------------------------*/
/* The width of the picture of the rings / the width of the planet's. It is */
/* the real one, unless the rings in the picture would touch the planet.    */
/*--------------------------------------------------------------------------*/

long double ring_picture_scale(planet *the_planet, bool square_root)
{
  long double scale = the_planet->getRingOuter() / the_planet->getEquatrorialRadius();
  if (square_root)
  {
    scale = sqrt(scale);
  }
  return max(scale, 1.08 / ring_looks[the_planet->getRingLook()].inner_to_outer);
}
