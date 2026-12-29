#include "belts.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include "accrete.h"
#include "comets.h"
#include "const.h"
#include "display.h"
#include "enviro.h"
#include "own_random.h"
#include "spaceengine.h"
#include "planets.h"
#include "stargen.h"
#include "utils.h"

using namespace std;

/*--------------------------------------------------------------------------*/
/* Asteroid and Kuiper belts, for the -belts option                         */
/*                                                                          */
/* WHERE BELTS ARE                                                          */
/* A planet clears the orbits near its own: 1.2 a (m/M)^0.28 on the inside  */
/* and 1.7 a (m/M)^0.31 on the outside (Morrison & Malhotra 2015,           */
/* arXiv:1411.1378). A belt needs a place that no planet clears.            */
/*                                                                          */
/* Asteroid belts: just inside a gas planet that has a smaller neighbour.   */
/* The gas planet keeps the bodies there from growing into a planet (Martin */
/* & Livio 2013, arXiv:1211.0023). A giant also empties what is outside its */
/* 2:1 resonance and inside its 4:1 resonance, which are the edges of our   */
/* own belt, 3.27 and 2.06 AU. Between two gas planets there is no belt:    */
/* planets throw out nearly everything there within 100 million years (see  */
/* Malhotra et al. 2000, arXiv:astro-ph/9901155).                           */
/*                                                                          */
/* A belt can also be between a gas planet and a smaller planet outside it. */
/* Gas planets stir up both sides of their orbit, but this has been studied */
/* less, so only some of those places get a belt. It starts at the 3:2      */
/* resonance, like our Kuiper belt, and reaches the orbits that the smaller */
/* planet clears. If it is cold enough for ice, it is called a Kuiper belt. */
/*                                                                          */
/* Kuiper belts: outside the outermost planet. Outside a gas planet they    */
/* start at its 3:2 resonance, like our own. Their distances follow r^-1.7, */
/* which fits the discs that Herschel found around Sun-like stars, and also */
/* those it missed (Sibthorpe et al. 2018, arXiv:1803.00072). The width is  */
/* 0.71 of the distance on average (REASONS survey, Matra et al. 2025,      */
/* arXiv:2501.09058).                                                       */
/*                                                                          */
/* HOW HEAVY THEY ARE                                                       */
/* Kuiper belts start with masses that spread by a factor of 14 (1.14 dex)  */
/* either way (Wyatt et al. 2007, arXiv:astro-ph/0703608). Asteroid belts   */
/* keep only a small part of the dust that was there: ours is 1000 to 10000 */
/* times lighter than that (Raymond & Nesvorny 2022, arXiv:2012.07932).     */
/* After that the bodies grind each other down, with equations 9 to 13 of   */
/* Wyatt et al. 2007 and the strength of rock and ice in Benz & Asphaug     */
/* 1999 (arXiv:astro-ph/9907117). That is why old belts close to a star     */
/* are gone.                                                                */
/*                                                                          */
/* WHAT IS IN THEM                                                          */
/* The number of bodies of each size is that of our own belts: 680          */
/* asteroids above 50 km and 220 above 100 km (Bottke et al. 2005, Icarus   */
/* 175, 111), and about 31000 Kuiper belt objects above 100 km (Petit et    */
/* al. 2023, arXiv:2309.01530), with Ceres and Pluto as the largest. Stony  */
/* bodies are inside the snow line and dark carbon-rich ones outside it     */
/* (DeMeo & Carry 2013, arXiv:1307.2424, which also has their densities and */
/* albedos). Bodies above 900 km are dwarf planets: those of 400 to 1000 km */
/* are still between porous and solid (Grundy et al. 2019, Icarus 334, 30). */
/*                                                                          */
/* Our own belts have masses of 0.0004 and 0.0197 Earths (Pitjeva & Pitjev  */
/* 2018, arXiv:1811.05191).                                                 */
/*                                                                          */
/* Our own estimates: the typical Kuiper belt mass (with 0.02 Earths,       */
/* Herschel would see a disc around 16 to 20% of Sun-like stars, and it saw */
/* one around 17%, Sibthorpe et al. 2018), the chances of belts between a   */
/* gas planet and a smaller planet outside it, the widths of the gaps, and  */
/* the colors of all bodies and the albedos and densities of icy ones.      */
/*--------------------------------------------------------------------------*/

#define BELT_INNER_REACH	1.2	/* Morrison & Malhotra 2015, inside a planet's orbit */
#define BELT_INNER_POWER	0.28
#define BELT_OUTER_REACH	1.7	/* the same outside it */
#define BELT_OUTER_POWER	0.31
#define BELT_GUARD_MASS		10.0	/* Earth masses; a gas planet that keeps planets from forming next to it */
#define BELT_GIANT_MASS		95.0	/* Earth masses; Saturn. These have gaps and edges at their resonances */
#define BELT_OUTSIDE_GIANT	0.5	/* chance of a belt between a giant and a smaller planet outside it */
#define BELT_OUTSIDE_GUARD	0.25	/* the same for lighter gas planets, which stir up less */
#define BELT_LEAST_WIDTH	1.15	/* outer / inner edge */
#define BELT_LEAST_MASS		1.0E-6	/* Earth masses; 1/400 of our asteroid belt */
#define BELT_MOST_MASS		100.0	/* Earth masses; Krivov & Wyatt 2021 (arXiv:2008.07406) */
#define BELT_SNOW_LINE		2.7	/* AU for the Sun, times mass^(1/3); Martin & Livio 2013 */
#define BELT_ICE_LIMIT		114.0	/* K, for a black body; warmer ice evaporates, see rings.cpp */
#define BELT_ROCK_LIMIT		1400.0	/* K */
#define BELT_ASTEROID_SHARE	-3.5	/* log10 of the dust that is left in asteroid belts */
#define BELT_ASTEROID_SPREAD	1.0	/* dex */
#define BELT_KUIPER_MASS	0.02	/* Earth masses, for a star like the Sun */
#define BELT_KUIPER_SPREAD	1.02	/* dex; with the 0.5 of DISK_MASS_SPREAD that makes 1.14 */
#define BELT_RADIUS_POWER	-1.7	/* Sibthorpe et al. 2018 */
#define BELT_WIDTH		0.71	/* width / distance; Matra et al. 2025 */
#define BELT_WIDTH_SPREAD	0.67	/* natural log; makes 70% of belts wider than 0.5, as they found */
#define BELT_WIDEST		1.2
#define BELT_LEAST_TILT		1.0	/* degrees, root mean square; Matra et al. 2025 */
#define BELT_MOST_TILT		20.0
#define BELT_LARGEST_BODY	2400.0	/* km; Pluto is 2377 */
#define BELT_SMALLEST_BODY	1.0	/* km, for adding up the mass */
#define BELT_BREAK		100.0	/* km; the number of larger bodies falls faster with size */
#define DWARF_PLANET_DIAMETER	900.0	/* km; Grundy et al. 2019 */
#define BELT_BODIES_ON_PAGE	10

bool do_belts = false;
int belt_bodies_arg = DEFAULT_BELT_BODIES;

// Two stars can have planets of their own, so belts are kept for each set of planets
static map<planet *, vector<belt> > belts_of_planets;

// How the number of bodies depends on their size: N(>D) = N(>100 km) (D / 100 km)^-power
struct size_law
{
  long double above_break;
  long double below_break;
};

static const size_law asteroid_sizes = {2.41, 1.63};	// Bottke et al. 2005 and Ceres
static const size_law kuiper_sizes = {3.27, 2.0};	// Petit et al. 2023 and Pluto

struct gap
{
  const char *name;
  long double turns;		// orbits of the giant / orbits of an asteroid
  long double half_width;	// of the distance, for a planet like Jupiter
};

static const gap gaps[] =
{
  {"3:1", 1.0 / 3.0, 0.014},
  {"5:2", 2.0 / 5.0, 0.013},
  {"7:3", 3.0 / 7.0, 0.007}
};

static const int gap_count = sizeof(gaps) / sizeof(gaps[0]);

/*--------------------------------------------------------------------------*/
/* Sizes and masses                                                         */
/*--------------------------------------------------------------------------*/

static const size_law &sizes_of(const belt &a_belt)
{
  return a_belt.kind == beltKuiper ? kuiper_sizes : asteroid_sizes;
}

static long double size_power(const size_law &law, bool large)
{
  return large ? law.above_break : law.below_break;
}

static long double bodies_larger(const size_law &law, long double bodies_100km, long double diameter)
{
  return bodies_100km * pow(diameter / BELT_BREAK, -size_power(law, diameter > BELT_BREAK));
}

static long double diameter_of_number(const size_law &law, long double bodies_100km, long double number)
{
  return BELT_BREAK * pow(bodies_100km / number, 1.0 / size_power(law, number < bodies_100km));
}

// In g/cc. Gravity squeezes the holes out of bodies between 400 and 900 km.
static long double body_density(belt_material material, long double diameter)
{
  if (material == beltStony)
  {
    return 2.72;
  }
  long double porous = material == beltCarbon ? 1.33 : 1.0;
  long double solid = material == beltCarbon ? 2.16 : 1.9;	// Ceres and Pluto
  long double part = min(max((diameter - 400.0L) / (DWARF_PLANET_DIAMETER - 400.0L), 0.0L), 1.0L);
  return porous + ((solid - porous) * part);
}

// In Earth masses
static long double body_mass(long double diameter, long double density)
{
  return (PI / 6.0) * pow3(diameter * CM_PER_KM) * density / EARTH_MASS_IN_GRAMS;
}

static long double temperature_at(sun &the_sun, long double a)
{
  long double luminosity = the_sun.getIsCircumbinary() ? the_sun.getCombinedLuminosity() : the_sun.getLuminosity();
  return 278.5 * pow(luminosity, 0.25) / sqrt(a);	// of a black body
}

long double star_mass(sun &the_sun)
{
  return the_sun.getIsCircumbinary() ? the_sun.getCombinedMass() : the_sun.getMass();
}

static bool is_icy(sun &the_sun, long double inner, long double outer)
{
  return temperature_at(the_sun, AVE(inner, outer)) < BELT_ICE_LIMIT;
}

// The rest are dark and rich in carbon. In our belt the change is around 2.7 AU.
static long double stony_share(sun &the_sun, long double a)
{
  long double snow_line = BELT_SNOW_LINE * pow(star_mass(the_sun), 1.0 / 3.0);
  return 1.0 / (1.0 + exp(((a / snow_line) - 1.0) / 0.1));
}

static long double mean_density(sun &the_sun, long double inner, long double outer, long double diameter)
{
  if (is_icy(the_sun, inner, outer))
  {
    return body_density(beltIcy, diameter);
  }
  long double stony = stony_share(the_sun, AVE(inner, outer));
  return (stony * body_density(beltStony, diameter)) + ((1.0 - stony) * body_density(beltCarbon, diameter));
}

// The mass of all bodies above 1 km, in Earth masses
static long double mass_of_bodies(sun &the_sun, const belt &a_belt, long double bodies_100km, long double largest)
{
  const size_law &law = sizes_of(a_belt);
  const int steps = 60;
  long double total = 0;
  long double step = log(largest / BELT_SMALLEST_BODY) / steps;
  if (step <= 0)
  {
    return 0;
  }
  for (int i = 0; i < steps; i++)
  {
    long double diameter = BELT_SMALLEST_BODY * exp((i + 0.5) * step);
    long double number = bodies_larger(law, bodies_100km, diameter) * size_power(law, diameter > BELT_BREAK) * step;
    total += number * body_mass(diameter, mean_density(the_sun, a_belt.inner, a_belt.outer, diameter));
  }
  return total;
}

static long double largest_diameter(const belt &a_belt, long double bodies_100km, long double limit)
{
  return min(diameter_of_number(sizes_of(a_belt), bodies_100km, 1.0), limit);
}

// How many bodies above 100 km add up to this mass
static long double count_bodies(sun &the_sun, const belt &a_belt, long double mass, long double limit)
{
  long double low = -12.0;
  long double high = 15.0;
  for (int i = 0; i < 50; i++)
  {
    long double middle = AVE(low, high);
    long double number = pow(10.0L, middle);
    if (mass_of_bodies(the_sun, a_belt, number, largest_diameter(a_belt, number, limit)) < mass)
    {
      low = middle;
    }
    else
    {
      high = middle;
    }
  }
  return pow(10.0L, low);
}

/*--------------------------------------------------------------------------*/
/* The most mass that a belt can have left at its age, in Earth masses.     */
/* Equations 9 to 13 of Wyatt et al. 2007, with the strength of the largest */
/* body from Benz & Asphaug 1999, table 3.                                  */
/*--------------------------------------------------------------------------*/

static long double most_mass_left(sun &the_sun, const belt &a_belt, long double diameter)
{
  bool icy = is_icy(the_sun, a_belt.inner, a_belt.outer);
  long double radius = diameter * CM_PER_KM / 2.0;
  long double strength;		// J/kg
  if (icy)
  {
    strength = 1.0E-4 * ((1.6E7 * pow(radius, -0.39L)) + (1.2 * ICE_DENSITY * pow(radius, 1.26L)));
  }
  else
  {
    strength = 1.0E-4 * ((3.5E7 * pow(radius, -0.38L)) + (0.3 * 2.7 * pow(radius, 1.36L)));
  }
  long double r = belt_middle(a_belt);
  long double excitement = a_belt.tilt * PI / 180.0;	// both e and i
  long double q = 11.0 / 6.0;
  long double smallest = 1.3E-3 * pow(strength * r / (star_mass(the_sun) * 2.25 * pow2(excitement)), 1.0L / 3.0L);
  if (smallest >= 1.0)
  {
    return INCREDIBLY_LARGE_NUMBER;	// the bodies hit too gently to break the largest one
  }
  long double hits = (pow(smallest, 5.0 - (3.0 * q)) - 1.0) + (((6.0 * q) - 10.0) / ((3.0 * q) - 4.0) * (pow(smallest, 4.0 - (3.0 * q)) - 1.0)) + (((3.0 * q) - 5.0) / ((3.0 * q) - 3.0) * (pow(smallest, 3.0 - (3.0 * q)) - 1.0));
  long double density = mean_density(the_sun, a_belt.inner, a_belt.outer, diameter) * 1000.0;
  long double million_years = max(the_sun.getAge() / 1.0E6L, 1.0L);
  return 3.8E-6 * density * pow(r, 3.5L) * ((a_belt.outer - a_belt.inner) / r) * diameter / (sqrt(star_mass(the_sun)) * million_years) * ((12.0 * q) - 20.0) / (sqrt(2.25) * (18.0 - (9.0 * q)) * hits);
}

/*--------------------------------------------------------------------------*/
/* The largest bodies                                                       */
/*--------------------------------------------------------------------------*/

static long double gap_distance(const belt &a_belt, const gap &a_gap)
{
  return a_belt.gap_planet_a * pow(a_gap.turns, 2.0 / 3.0);
}

static bool is_in_gap(const belt &a_belt, sun &the_sun, long double a)
{
  if (a_belt.gap_planet_a <= 0)
  {
    return false;
  }
  // Resonances are wider for heavier planets, with the square root of their mass
  long double width = sqrt((a_belt.gap_planet_mass / star_mass(the_sun)) * SUN_MASS_IN_EARTH_MASSES / JUPITER_MASS);
  for (int i = 0; i < gap_count; i++)
  {
    long double middle = gap_distance(a_belt, gaps[i]);
    if (fabs(a - middle) < middle * gaps[i].half_width * width)
    {
      return true;
    }
  }
  return false;
}

static belt_body make_body(const belt &a_belt, sun &the_sun, own_random &random, int number, long double diameter)
{
  belt_body body;
  body.number = number;
  body.diameter = diameter;
  
  for (int tries = 0; tries < 100; tries++)
  {
    body.a = random.number(a_belt.inner, a_belt.outer);
    if (!is_in_gap(a_belt, the_sun, body.a))
    {
      break;
    }
  }
  long double excitement = a_belt.tilt * PI / 180.0;
  long double most_e = max(min(1.0 - (a_belt.nearest / body.a), (a_belt.farthest / body.a) - 1.0), 0.0L);
  body.e = random.rayleigh(excitement);
  for (int tries = 0; tries < 20 && body.e > most_e; tries++)
  {
    body.e = random.rayleigh(excitement);
  }
  if (body.e > most_e)
  {
    body.e = random.number(0.0, most_e);
  }
  body.inclination = min(random.rayleigh(a_belt.tilt), 180.0L);
  body.ascending_node = random.number(0.0, 360.0);
  body.longitude_of_pericenter = random.number(0.0, 360.0);
  body.mean_longitude = random.number(0.0, 360.0);
  body.period = sqrt(pow3(body.a) / star_mass(the_sun));
  
  long double stony = random.number(0.0, 1.0);
  long double shade = exp(random.normal(0.2));
  if (is_icy(the_sun, a_belt.inner, a_belt.outer))
  {
    body.material = beltIcy;
    // The largest ones can hold on to bright frost
    long double frost = min(max((diameter - 900.0L) / 1000.0L, 0.0L), 1.0L);
    body.albedo = min(0.08 * shade * pow(8.0L, frost), 0.95L);
  }
  else if (stony < stony_share(the_sun, body.a))
  {
    body.material = beltStony;
    body.albedo = 0.23 * shade;
  }
  else
  {
    body.material = beltCarbon;
    body.albedo = 0.06 * shade;
  }
  body.density = body_density(body.material, diameter);
  body.mass = body_mass(diameter, body.density);
  
  // Turns per day follow a Maxwell distribution, with an average between the 3.0 and 1.8 that
  // Pravec et al. 2002 (Asteroids III) found for asteroids of about 200 and 100 km
  long double turns = 0;
  for (int i = 0; i < 3; i++)
  {
    long double part = random.normal(1.5);
    turns += part * part;
  }
  turns = sqrt(turns);
  body.day = 24.0 / min(max(turns, 0.2L), 8.0L);
  body.axis_inclination = acos(random.number(-1.0, 1.0)) * 180.0 / PI;
  body.axis_node = random.number(0.0, 360.0);
  return body;
}

static void make_bodies(belt &a_belt, sun &the_sun, own_random &random, long double mass, long double limit)
{
  const size_law &law = sizes_of(a_belt);
  a_belt.bodies_100km = count_bodies(the_sun, a_belt, mass, limit);
  
  // No body has more than half of the belt's mass
  long double half = pow((mass / 2.0) * EARTH_MASS_IN_GRAMS / ((PI / 6.0) * 2.0), 1.0L / 3.0L) / CM_PER_KM;
  long double number = bodies_larger(law, a_belt.bodies_100km, min(limit, half));
  int count = max(belt_bodies_arg, BELT_BODIES_ON_PAGE);
  for (int i = 1; i <= count; i++)
  {
    // The expected number of bodies that are larger than the next one
    number += random.waiting_time();
    a_belt.bodies.push_back(make_body(a_belt, the_sun, random, i, diameter_of_number(law, a_belt.bodies_100km, number)));
  }
}

/*--------------------------------------------------------------------------*/
/* The belts of a system                                                    */
/*--------------------------------------------------------------------------*/

static bool is_guard(planet *the_planet)
{
  return is_gas_planet(the_planet) && the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES >= BELT_GUARD_MASS;
}

static bool is_giant(planet *the_planet)
{
  return is_gas_planet(the_planet) && the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES >= BELT_GIANT_MASS;
}

// The nearest and farthest orbits that a planet clears
static long double clears_from(planet *the_planet, sun &the_sun)
{
  return the_planet->getA() * (1.0 - the_planet->getE()) * (1.0 - (BELT_INNER_REACH * pow(the_planet->getMass() / star_mass(the_sun), BELT_INNER_POWER)));
}

static long double clears_to(planet *the_planet, sun &the_sun)
{
  return the_planet->getA() * (1.0 + the_planet->getE()) * (1.0 + (BELT_OUTER_REACH * pow(the_planet->getMass() / star_mass(the_sun), BELT_OUTER_POWER)));
}

static own_random belt_random(sun &the_sun, long tag, planet *neighbour)
{
  own_random random;
  random.add((unsigned long long)flag_seed);
  random.add((unsigned long long)tag);
  random.add((double)star_mass(the_sun));
  if (neighbour != NULL)
  {
    random.add((double)neighbour->getA());
    random.add((double)neighbour->getMass());
  }
  return random;
}

static belt empty_belt()
{
  belt a_belt;
  a_belt.kind = beltAsteroid;
  a_belt.number = 0;
  a_belt.known = false;
  a_belt.inner = a_belt.outer = a_belt.nearest = a_belt.farthest = 0;
  a_belt.mass = a_belt.tilt = a_belt.bodies_100km = 0;
  a_belt.gap_planet_a = a_belt.gap_planet_mass = 0;
  return a_belt;
}

// Lets the bodies of a new belt grind each other down, and adds the belt if enough is left
static void finish_belt(vector<belt> &belts, belt a_belt, sun &the_sun, own_random &random, long double first_mass)
{
  first_mass = min(first_mass, (long double)BELT_MOST_MASS);
  if (!(first_mass >= BELT_LEAST_MASS) || temperature_at(the_sun, a_belt.inner) > BELT_ROCK_LIMIT)
  {
    return;
  }
  long double first_count = count_bodies(the_sun, a_belt, first_mass, BELT_LARGEST_BODY);
  long double most = most_mass_left(the_sun, a_belt, largest_diameter(a_belt, first_count, BELT_LARGEST_BODY));
  a_belt.mass = 1.0 / ((1.0 / first_mass) + (1.0 / most));
  if (!(a_belt.mass >= BELT_LEAST_MASS))
  {
    return;
  }
  make_bodies(a_belt, the_sun, random, a_belt.mass, BELT_LARGEST_BODY);
  belts.push_back(a_belt);
}

static long double random_tilt(own_random &random)
{
  return BELT_LEAST_TILT * pow(BELT_MOST_TILT / BELT_LEAST_TILT, random.number(0.0, 1.0));
}

// The belt between a gas planet and the planet inside it, which can be NULL
static void make_asteroid_belt(vector<belt> &belts, planet *inside, planet *guard, sun &the_sun, bool made_disk)
{
  own_random random = belt_random(the_sun, 1, guard);
  long double tilt = random_tilt(random);
  long double share = pow(10.0L, BELT_ASTEROID_SHARE + random.normal(BELT_ASTEROID_SPREAD));
  
  belt a_belt = empty_belt();
  a_belt.tilt = tilt;
  a_belt.nearest = the_sun.getIsCircumbinary() ? nearest_forming_planet(the_sun) : nearest_planet(star_mass(the_sun), 0.3);
  if (inside != NULL)
  {
    a_belt.nearest = max(a_belt.nearest, clears_to(inside, the_sun));
  }
  a_belt.farthest = clears_from(guard, the_sun);
  a_belt.inner = a_belt.nearest;
  a_belt.outer = a_belt.farthest;
  if (is_giant(guard))
  {
    a_belt.gap_planet_a = guard->getA();
    a_belt.gap_planet_mass = guard->getMass();
    a_belt.inner = max(a_belt.inner, guard->getA() * pow(1.0 / 4.0, 2.0 / 3.0));
    a_belt.outer = min(a_belt.outer, guard->getA() * pow(1.0 / 2.0, 2.0 / 3.0));
  }
  if (a_belt.outer < a_belt.inner * BELT_LEAST_WIDTH)
  {
    return;
  }
  finish_belt(belts, a_belt, the_sun, random, share * disk_solids(a_belt.inner, a_belt.outer, the_sun, made_disk));
}

// The belt between a gas planet and a smaller planet outside it
static void make_outside_belt(vector<belt> &belts, planet *guard, planet *outside, sun &the_sun, bool made_disk)
{
  own_random random = belt_random(the_sun, 5, guard);
  long double chance = random.number(0.0, 1.0);
  long double tilt = random_tilt(random);
  long double share = pow(10.0L, BELT_ASTEROID_SHARE + random.normal(BELT_ASTEROID_SPREAD));
  if (chance >= (is_giant(guard) ? BELT_OUTSIDE_GIANT : BELT_OUTSIDE_GUARD))
  {
    return;
  }
  
  belt a_belt = empty_belt();
  a_belt.tilt = tilt;
  a_belt.nearest = clears_to(guard, the_sun);
  a_belt.farthest = clears_from(outside, the_sun);
  if (the_sun.getIsCircumbinary())
  {
    a_belt.nearest = max(a_belt.nearest, nearest_forming_planet(the_sun));
  }
  a_belt.inner = max(a_belt.nearest, guard->getA() * pow(3.0L / 2.0L, 2.0L / 3.0L));
  a_belt.outer = a_belt.farthest;
  if (a_belt.outer < a_belt.inner * BELT_LEAST_WIDTH)
  {
    return;
  }
  a_belt.kind = is_icy(the_sun, a_belt.inner, a_belt.outer) ? beltKuiper : beltAsteroid;
  finish_belt(belts, a_belt, the_sun, random, share * disk_solids(a_belt.inner, a_belt.outer, the_sun, made_disk));
}

static void make_kuiper_belt(vector<belt> &belts, planet *outermost, sun &the_sun, bool made_disk, long double limit)
{
  own_random random = belt_random(the_sun, 2, outermost);
  long double tilt = random_tilt(random);
  long double place = random.number(0.0, 1.0);
  long double width = min(BELT_WIDTH * exp(random.normal(BELT_WIDTH_SPREAD)), (long double)BELT_WIDEST);
  long double first_mass = BELT_KUIPER_MASS * star_mass(the_sun) * relative_disk_mass(made_disk) * pow(10.0L, random.normal(BELT_KUIPER_SPREAD));
  
  belt a_belt = empty_belt();
  a_belt.tilt = tilt;
  a_belt.nearest = the_sun.getIsCircumbinary() ? nearest_forming_planet(the_sun) : nearest_planet(star_mass(the_sun), 0.3);
  if (outermost != NULL)
  {
    a_belt.nearest = max(a_belt.nearest, clears_to(outermost, the_sun));
  }
  a_belt.farthest = limit;
  long double edge = a_belt.nearest;
  if (outermost != NULL && is_gas_planet(outermost))
  {
    edge = max(edge, outermost->getA() * pow(3.0L / 2.0L, 2.0L / 3.0L));
  }
  if (limit < edge * BELT_LEAST_WIDTH)
  {
    return;
  }
  long double power = BELT_RADIUS_POWER + 1.0;
  long double middle = pow(pow(edge, power) + (place * (pow(limit, power) - pow(edge, power))), 1.0 / power);
  a_belt.inner = middle * (1.0 - (width / 2.0));
  a_belt.outer = middle * (1.0 + (width / 2.0));
  if (a_belt.inner < edge)
  {
    a_belt.outer *= edge / a_belt.inner;
    a_belt.inner = edge;
  }
  if (a_belt.outer > limit)
  {
    a_belt.outer = limit;
    a_belt.inner = max(edge, min(a_belt.inner, limit / BELT_LEAST_WIDTH));
  }
  a_belt.kind = is_icy(the_sun, a_belt.inner, a_belt.outer) ? beltKuiper : beltAsteroid;
  finish_belt(belts, a_belt, the_sun, random, first_mass);
}

static bool is_in_belt(const belt &a_belt, planet *the_planet)
{
  return the_planet->getA() >= a_belt.inner && the_planet->getA() <= a_belt.outer;
}

// Our own belts, without the bodies that StarGen has as planets
static void make_known_belt(vector<belt> &belts, planet *innermost_planet, sun &the_sun, belt_kind kind)
{
  belt a_belt = empty_belt();
  bool kuiper = kind == beltKuiper;
  a_belt.kind = kind;
  a_belt.known = true;
  a_belt.inner = kuiper ? 39.4 : 2.06;
  a_belt.outer = kuiper ? 47.7 : 3.27;
  a_belt.nearest = kuiper ? 30.0 : 1.7;
  a_belt.farthest = kuiper ? 60.0 : 4.1;
  a_belt.mass = kuiper ? 0.0197 : 0.0004008;
  a_belt.tilt = 9.0;		// also gives an average eccentricity of 0.14, as in Malhotra & Wang 2017 (arXiv:1611.05826)
  long double left = a_belt.mass;
  for (planet *the_planet = innermost_planet; the_planet != NULL; the_planet = the_planet->next_planet)
  {
    if (is_in_belt(a_belt, the_planet))
    {
      left -= the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES;
    }
    if (!kuiper && is_giant(the_planet) && a_belt.gap_planet_a == 0)
    {
      a_belt.gap_planet_a = the_planet->getA();
      a_belt.gap_planet_mass = the_planet->getMass();
    }
  }
  own_random random = belt_random(the_sun, kuiper ? 4 : 3, NULL);
  // As large as Vesta and Makemake
  make_bodies(a_belt, the_sun, random, max(left, (long double)BELT_LEAST_MASS), kuiper ? 1430.0 : 525.0);
  belts.push_back(a_belt);
}

static bool is_closer(const belt &first, const belt &second)
{
  return belt_middle(first) < belt_middle(second);
}

void clear_belts()
{
  belts_of_planets.clear();
}

void generate_belts(planet *innermost_planet, sun &the_sun, bool made_disk, long double outer_planet_limit)
{
  // Comets come from the belts, also when those aren't shown
  if ((!do_belts && !do_comets) || innermost_planet == NULL)
  {
    return;
  }
  vector<belt> belts;
  if (!made_disk && innermost_planet == mercury)
  {
    make_known_belt(belts, innermost_planet, the_sun, beltAsteroid);
    make_known_belt(belts, innermost_planet, the_sun, beltKuiper);
  }
  else
  {
    // Dwarf planets don't clear their orbits, so they are part of a belt and not its neighbours
    planet *inside = NULL;
    for (planet *the_planet = innermost_planet; the_planet != NULL; the_planet = the_planet->next_planet)
    {
      if (get_body_class(the_planet) != bcPlanet)
      {
	continue;
      }
      if (is_guard(the_planet) && (inside == NULL || !is_guard(inside)))
      {
	make_asteroid_belt(belts, inside, the_planet, the_sun, made_disk);
      }
      if (inside != NULL && is_guard(inside) && !is_guard(the_planet))
      {
	make_outside_belt(belts, inside, the_planet, the_sun, made_disk);
      }
      inside = the_planet;
    }
    long double limit = stellar_dust_limit(star_mass(the_sun));
    if (!the_sun.getIsCircumbinary() && outer_planet_limit > 0 && outer_planet_limit < limit)
    {
      limit = outer_planet_limit;	// farther out, the companion star pulls everything away
    }
    make_kuiper_belt(belts, inside, the_sun, made_disk, limit);
  }
  
  sort(belts.begin(), belts.end(), is_closer);
  for (size_t i = 0; i < belts.size(); i++)
  {
    int number = 1;
    for (planet *the_planet = innermost_planet; the_planet != NULL; the_planet = the_planet->next_planet, number++)
    {
      if (is_in_belt(belts[i], the_planet) && get_body_class(the_planet) != bcPlanet)
      {
	stringstream ss;
	ss << the_sun.getWidePair().letter << number;
	belt_member member;
	member.anchor = ss.str();
	member.name = the_planet->getDesignation();
	belts[i].members.push_back(member);
      }
    }
  }
  // Belts are numbered through a whole system, which can have two stars with planets of their own
  int number = 1;
  for (map<planet *, vector<belt> >::const_iterator it = belts_of_planets.begin(); it != belts_of_planets.end(); ++it)
  {
    number += it->second.size();
  }
  for (size_t i = 0; i < belts.size(); i++)
  {
    belts[i].number = number++;
  }
  
  // Belts of the same kind take turns with the numbers, so that each body has a name of its own,
  // and the same name for any -belts#
  int belts_of_kind[2] = {0, 0};
  for (size_t i = 0; i < belts.size(); i++)
  {
    belts_of_kind[belts[i].kind]++;
  }
  int turn[2] = {0, 0};
  for (size_t i = 0; i < belts.size(); i++)
  {
    turn[belts[i].kind]++;
    for (size_t j = 0; j < belts[i].bodies.size(); j++)
    {
      belts[i].bodies[j].number = (j * belts_of_kind[belts[i].kind]) + turn[belts[i].kind];
    }
  }
  belts_of_planets[innermost_planet] = belts;
}

const vector<belt> &get_belts(planet *innermost_planet)
{
  static const vector<belt> none;
  if (!do_belts)
  {
    return none;
  }
  map<planet *, vector<belt> >::const_iterator found = belts_of_planets.find(innermost_planet);
  return found == belts_of_planets.end() ? none : found->second;
}

// The Kuiper belts outside this distance, in Earth masses. Also works without -belts.
long double kuiper_belt_mass(planet *innermost_planet, long double outside)
{
  long double mass = 0;
  map<planet *, vector<belt> >::const_iterator found = belts_of_planets.find(innermost_planet);
  for (size_t i = 0; found != belts_of_planets.end() && i < found->second.size(); i++)
  {
    if (found->second[i].kind == beltKuiper && belt_middle(found->second[i]) > outside)
    {
      mass += found->second[i].mass;
    }
  }
  return mass;
}

/*--------------------------------------------------------------------------*/
/* Descriptions                                                             */
/*--------------------------------------------------------------------------*/

long double belt_middle(const belt &a_belt)
{
  return AVE(a_belt.inner, a_belt.outer);
}

string belt_name(const belt &a_belt)
{
  return a_belt.kind == beltKuiper ? "Kuiper Belt" : "Asteroid Belt";
}

string belt_material_name(belt_material material)
{
  switch (material)
  {
    case beltStony:
      return "Stony";
    case beltCarbon:
      return "Carbonaceous";
    default:
      return "Icy";
  }
}

string belt_composition(const belt &a_belt, sun &the_sun)
{
  if (is_icy(the_sun, a_belt.inner, a_belt.outer))
  {
    return "Icy";
  }
  int stony = (int)round(100.0 * stony_share(the_sun, belt_middle(a_belt)));
  stringstream ss;
  ss << stony << "% stony, " << (100 - stony) << "% carbonaceous";
  return ss.str();
}

// With the star in front, like the names of planets, such as "Hadeus Asteroid 1"
string belt_body_name(const belt &a_belt, const belt_body &body, sun &the_sun)
{
  stringstream ss;
  if (!the_sun.getDesignation().empty())
  {
    ss << the_sun.getDesignation() << " ";
  }
  ss << (a_belt.kind == beltKuiper ? "KBO " : "Asteroid ") << body.number;
  return ss.str();
}

bool is_dwarf_planet(const belt_body &body)
{
  return body.diameter >= DWARF_PLANET_DIAMETER;
}

// A number with this many digits that matter
static string digits(long double number, int count)
{
  stringstream ss;
  ss << setprecision(count) << number;
  return ss.str();
}

// The same without an exponent, for large numbers of bodies
static string round_number(long double number)
{
  if (number < 1.0)
  {
    return "fewer than 1";
  }
  long double unit = pow(10.0L, floor(log10(number)) - 1.0L);
  stringstream ss;
  ss << "about " << fixed << setprecision(0) << round(round(number / unit) * unit);
  return ss.str();
}

static string gap_list(const belt &a_belt)
{
  stringstream ss;
  for (int i = 0; i < gap_count && a_belt.gap_planet_a > 0; i++)
  {
    long double a = gap_distance(a_belt, gaps[i]);
    if (a > a_belt.inner && a < a_belt.outer)
    {
      ss << (ss.str().empty() ? "" : ", ") << digits(a, 4) << " AU (" << gaps[i].name << ")";
    }
  }
  return ss.str();
}

static long double orbit_days(sun &the_sun, long double a)
{
  return period(a, 0.0, star_mass(the_sun));
}

/*--------------------------------------------------------------------------*/
/* Web pages                                                                */
/*--------------------------------------------------------------------------*/

void html_belt_thumbnail(const belt &a_belt, string url_path, string page, fstream &the_file)
{
  // As large as the picture that small worlds get for their mass
  int pixels = (int)(25.0 + (5.0 * log(a_belt.mass / ASTEROID_MASS_LIMIT)));
  pixels = min(max(pixels, 10), 63);
  the_file << "\t<td bgcolor='" << BGSPACE << "' align=center><a href='" << page << "#belt" << a_belt.number << "' title='Belt " << a_belt.number << " - " << belt_name(a_belt) << ": " << digits(a_belt.mass, 3) << " EM, " << digits(a_belt.inner, 3) << " to " << digits(a_belt.outer, 3) << " AU'>";
  the_file << "<img alt='" << belt_name(a_belt) << "' src='" << url_path << "ref/AsteroidsPlanet-old.gif' width=" << pixels << " height=" << pixels << " border=0></a></td>\n";
}

void html_belt_overview(const belt &a_belt, string url_path, fstream &the_file)
{
  the_file << "<tr align=right>\n\t<td><a href='#belt" << a_belt.number << "'>Belt&nbsp;" << a_belt.number << "</a></td>\n";
  the_file << "\t<td width=1 style='padding:0'><img alt='" << belt_name(a_belt) << "' src='" << url_path << "ref/Asteroids-old.gif' width=20 height=20 style='display:block'></td>\n";
  the_file << "\t<td colspan=3>" << belt_name(a_belt) << "</td>\n";
  the_file << "\t<td>" << toString(a_belt.inner, 4) << " to " << toString(a_belt.outer, 4) << "  AU</td>\n";
  the_file << "\t<td>" << digits(a_belt.mass, 4) << " EM</td>\n\t<td>&nbsp;</td></tr>\n";
}

void html_describe_belt(const belt &a_belt, sun &the_sun, string url_path, fstream &the_file)
{
  // The same columns as the tables of planets
  the_file << "<p>\n<a name='belt" << a_belt.number << "'></a><table border=3 cellspacing=2 cellpadding=2 align=center ";
  the_file << "bgcolor='" << BGTABLE << "' width='95%' style='table-layout:fixed;min-width:1080px'>\n";
  the_file << "<colgroup span=1 width='17%' align=left valign=middle>\n";
  the_file << "<colgroup span=1 width='38%' align=left valign=middle>\n";
  the_file << "<colgroup span=1 width='45%' align=left valign=middle>\n";
  the_file << "<tr><th colspan=3 bgcolor='" << BGHEADER << "' align=center>\n";
  the_file << "<font size='+2' color='" << TXHEADER << "'>Belt " << a_belt.number << " Statistics</font></th></tr>\n";
  the_file << "<tr><th>Belt type</th><td colspan=2><img alt='" << belt_name(a_belt) << "' src='" << url_path << "ref/Asteroids-old.gif' align=middle width=20 height=20>" << belt_name(a_belt) << "</td></tr>\n";
  the_file << "<tr><th>Inner edge</th><td>" << toString(a_belt.inner * KM_PER_AU) << " KM</td><td>" << toString(a_belt.inner) << " AU</td></tr>\n";
  the_file << "<tr><th>Outer edge</th><td>" << toString(a_belt.outer * KM_PER_AU) << " KM</td><td>" << toString(a_belt.outer) << " AU</td></tr>\n";
  the_file << "<tr><th>Mass</th><td>" << toString(a_belt.mass * EARTH_MASS_IN_GRAMS / 1000.0) << " Kg</td><td>" << toString(a_belt.mass) << " Earth masses</td></tr>\n";
  the_file << "<tr><th>Composition</th><td>" << belt_composition(a_belt, the_sun) << "</td><td></td></tr>\n";
  the_file << "<tr><th>Bodies over 100 km</th><td>" << round_number(a_belt.bodies_100km) << "</td><td></td></tr>\n";
  the_file << "<tr><th>Typical inclination</th><td>" << toString(a_belt.tilt) << "&deg;</td><td></td></tr>\n";
  the_file << "<tr><th>Length of year</th><td>" << toString(orbit_days(the_sun, a_belt.inner)) << " to<br>" << toString(orbit_days(the_sun, a_belt.outer)) << " Earth days</td>";
  the_file << "<td>" << toString(orbit_days(the_sun, a_belt.inner) / DAYS_IN_A_YEAR) << " to<br>" << toString(orbit_days(the_sun, a_belt.outer) / DAYS_IN_A_YEAR) << " Earth years</td></tr>\n";
  if (!gap_list(a_belt).empty())
  {
    the_file << "<tr><th>Gaps</th><td colspan=2>" << gap_list(a_belt) << "</td></tr>\n";
  }
  if (!a_belt.members.empty())
  {
    the_file << "<tr><th>Listed as planets</th><td colspan=2>";
    for (size_t i = 0; i < a_belt.members.size(); i++)
    {
      the_file << (i == 0 ? "" : ", ") << "<a href='#" << a_belt.members[i].anchor << "'>" << a_belt.members[i].name << "</a>";
    }
    the_file << "</td></tr>\n";
  }
  the_file << "<tr><th>Largest" << (a_belt.members.empty() ? "" : " other") << " bodies</th><td colspan=2><table width='100%' style='table-layout:fixed'>\n";
  the_file << "\t<tr align=right><th align=left width='22%'>Name</th><th align=left width='19%'>Type</th><th>Diameter</th><th>Mass</th><th>Distance</th><th>Eccentricity</th><th>Inclination</th><th>Day</th></tr>\n";
  for (size_t i = 0; i < a_belt.bodies.size() && i < BELT_BODIES_ON_PAGE; i++)
  {
    const belt_body &body = a_belt.bodies[i];
    stringstream ss;
    ss << fixed << "\t<tr align=right><td align=left>" << belt_body_name(a_belt, body, the_sun) << "</td><td align=left>" << belt_material_name(body.material) << (is_dwarf_planet(body) ? " dwarf planet" : "") << "</td>";
    ss << setprecision(body.diameter < 10.0 ? 1 : 0) << "<td>" << body.diameter << " Km</td><td>" << scientific << setprecision(2) << body.mass << fixed << " EM</td>";
    ss << setprecision(2) << "<td>" << body.a << " AU</td><td>" << body.e << "</td>";
    ss << setprecision(1) << "<td>" << body.inclination << "&deg;</td><td>" << body.day << " hours</td></tr>\n";
    the_file << ss.str();
  }
  the_file << "</table></td></tr>\n";
  the_file << "</table>\n\n</p>\n<br>\n\n";
}

/*--------------------------------------------------------------------------*/
/* Text and spreadsheets                                                    */
/*--------------------------------------------------------------------------*/

void text_describe_belts(planet *innermost_planet)
{
  const vector<belt> &belts = get_belts(innermost_planet);
  if (belts.empty())
  {
    return;
  }
  sun the_sun = innermost_planet->getTheSun();
  for (size_t i = 0; i < belts.size(); i++)
  {
    const belt &a_belt = belts[i];
    cout << "Belt " << a_belt.number << "\t" << belt_name(a_belt) << endl;
    cout << "   Inner edge:\t\t\t" << toString(a_belt.inner) << " AU" << endl;
    cout << "   Outer edge:\t\t\t" << toString(a_belt.outer) << " AU" << endl;
    cout << "   Mass:\t\t\t" << toString(a_belt.mass) << " Earth masses" << endl;
    cout << "   Composition:\t\t\t" << belt_composition(a_belt, the_sun) << endl;
    cout << "   Bodies over 100 Km:\t\t" << round_number(a_belt.bodies_100km) << endl;
    cout << "   Typical inclination:\t\t" << toString(a_belt.tilt) << " degrees" << endl;
    if (!gap_list(a_belt).empty())
    {
      cout << "   Gaps:\t\t\t" << gap_list(a_belt) << endl;
    }
    for (size_t j = 0; j < a_belt.members.size(); j++)
    {
      cout << "   Also in this belt:\t\t" << a_belt.members[j].name << endl;
    }
    cout << "   Largest" << (a_belt.members.empty() ? "" : " other") << " bodies:" << endl;
    for (size_t j = 0; j < a_belt.bodies.size() && j < BELT_BODIES_ON_PAGE; j++)
    {
      const belt_body &body = a_belt.bodies[j];
      cout << "      " << belt_body_name(a_belt, body, the_sun) << "\t" << digits(body.diameter, 4) << " Km\t" << digits(body.a, 4) << " AU\t" << belt_material_name(body.material) << (is_dwarf_planet(body) ? " dwarf planet" : "") << endl;
    }
    cout << endl << endl;
  }
}

void csv_describe_belts(fstream &the_file, planet *innermost_planet)
{
  const vector<belt> &belts = get_belts(innermost_planet);
  if (belts.empty())
  {
    return;
  }
  sun the_sun = innermost_planet->getTheSun();
  the_file << "'Belt #', 'Type', 'Inner Edge', 'Outer Edge', 'Total Mass', 'Composition', 'Bodies over 100 km', 'Typical Inclination', 'Largest Body', 'Diameter of Largest Body', 'Gaps'\n";
  for (size_t i = 0; i < belts.size(); i++)
  {
    const belt &a_belt = belts[i];
    // Like the planets, this has its mass in solar masses
    the_file << "'" << the_sun.getName() << " Belt " << a_belt.number << "', '" << belt_name(a_belt) << "', " << toString(a_belt.inner) << ", " << toString(a_belt.outer) << ", " << toString(a_belt.mass / SUN_MASS_IN_EARTH_MASSES) << ", '" << belt_composition(a_belt, the_sun) << "', " << toString(a_belt.bodies_100km) << ", " << toString(a_belt.tilt) << ", '" << belt_body_name(a_belt, a_belt.bodies[0], the_sun) << "', " << toString(a_belt.bodies[0].diameter) << ", '" << gap_list(a_belt) << "'\n";
  }
}

/*--------------------------------------------------------------------------*/
/* Celestia has no belts of its own, so a belt is a crowd of its largest    */
/* bodies. The texture and the shapes come with Celestia.                   */
/*--------------------------------------------------------------------------*/

static void body_color(const belt_body &body, long double &red, long double &green, long double &blue)
{
  red = 0.75;
  green = 0.65;
  blue = 0.55;
  if (body.material == beltCarbon)
  {
    red = 0.47;
    green = 0.45;
    blue = 0.43;
  }
  else if (body.material == beltIcy)
  {
    // dark ones are red, bright frost is nearly white
    long double frost = min(body.albedo, 0.6L) / 0.6;
    red = 0.72 + (0.22 * frost);
    green = 0.56 + (0.34 * frost);
    blue = 0.45 + (0.39 * frost);
  }
}

static void celestia_describe_body(const belt &a_belt, const belt_body &body, sun &the_sun, string parent)
{
  long double red, green, blue;
  body_color(body, red, green, blue);
  stringstream ss;
  ss << setprecision(10);
  ss << "\"" << belt_body_name(a_belt, body, the_sun) << "\" \"" << parent << "\" {\n";
  ss << "    Class \"" << (is_dwarf_planet(body) ? "dwarfplanet" : "asteroid") << "\"\n";
  ss << "    Radius<km> " << (body.diameter / 2.0) << "\n";
  ss << "    Mass<mE> " << body.mass << "\n";
  // The phase integral of asteroids: Shevchenko et al. 2019 (arXiv:1905.09827)
  const string bond_albedo = digits(min(body.albedo * (0.359 + (0.47 * body.albedo)), 1.0L), 3);
  ss << "    BondAlbedo " << bond_albedo << "\n";
  ss << "    GeomAlbedo " << digits(body.albedo, 3) << "\n";
  ss << "    SphAlbedo " << bond_albedo << "\n";
  ss << "    Reflectivity " << bond_albedo << "\n";	// what Celestia called SphAlbedo before June 2026
  ss << "    Texture \"asteroid.*\"\n";
  if (body.diameter < 200.0)
  {
    ss << "    Mesh \"asteroid.cms\"\n";
  }
  else if (!is_dwarf_planet(body))
  {
    ss << "    Mesh \"roughsphere.cms\"\n";
  }
  ss << "    Color [ " << digits(red, 3) << " " << digits(green, 3) << " " << digits(blue, 3) << " ]\n";
  ss << "    BlendTexture true\n";
  ss << "    OrbitFrame {\n";
  ss << "        MeanEquator {\n";
  ss << "            Center \"" << parent << "\"\n";
  ss << "        }\n";
  ss << "    }\n";
  ss << "    EllipticalOrbit {\n";
  ss << "        Period<y>         " << body.period << "\n";
  ss << "        SemiMajorAxis<AU> " << body.a << "\n";
  ss << "        Eccentricity      " << body.e << "\n";
  ss << "        Inclination       " << body.inclination << "\n";
  ss << "        AscendingNode     " << body.ascending_node << "\n";
  ss << "        LongOfPericenter  " << body.longitude_of_pericenter << "\n";
  ss << "        MeanLongitude     " << body.mean_longitude << "\n";
  ss << "    }\n";
  ss << "    BodyFrame {\n";
  ss << "        MeanEquator {\n";
  ss << "            Center \"" << parent << "\"\n";
  ss << "        }\n";
  ss << "    }\n";
  ss << "    UniformRotation {\n";
  ss << "        Period<h>     " << body.day << "\n";
  ss << "        Inclination   " << body.axis_inclination << "\n";
  ss << "        AscendingNode " << body.axis_node << "\n";
  ss << "        MeridianAngle " << body.mean_longitude << "\n";
  ss << "    }\n";
  ss << "}\n\n";
  cout << ss.str();
}

// The facts of a belt as comments, which start with this
static void describe_belt_facts(const belt &a_belt, sun &the_sun, size_t count, string comment)
{
  cout << comment << " Belt " << a_belt.number << ": " << belt_name(a_belt) << endl;
  cout << comment << "   Edges:                " << digits(a_belt.inner, 6) << " to " << digits(a_belt.outer, 6) << " AU" << endl;
  cout << comment << "   Mass:                 " << digits(a_belt.mass, 6) << " Earth masses" << endl;
  cout << comment << "   Composition:          " << belt_composition(a_belt, the_sun) << endl;
  cout << comment << "   Bodies over 100 km:   " << round_number(a_belt.bodies_100km) << endl;
  cout << comment << "   Typical inclination:  " << digits(a_belt.tilt, 3) << " degrees" << endl;
  if (!gap_list(a_belt).empty())
  {
    cout << comment << "   Gaps:                 " << gap_list(a_belt) << endl;
  }
  for (size_t j = 0; j < a_belt.members.size(); j++)
  {
    cout << comment << "   Also in this belt:    " << a_belt.members[j].name << endl;
  }
  if (count > 0)
  {
    cout << comment << "   Its " << count << " largest bodies follow. Use -belts# for a different number." << endl;
  }
}

void celestia_describe_belts(planet *innermost_planet, string designation)
{
  const vector<belt> &belts = get_belts(innermost_planet);
  if (belts.empty())
  {
    return;
  }
  sun the_sun = innermost_planet->getTheSun();
  for (size_t i = 0; i < belts.size(); i++)
  {
    const belt &a_belt = belts[i];
    size_t count = min(a_belt.bodies.size(), (size_t)belt_bodies_arg);
    describe_belt_facts(a_belt, the_sun, count, "#");
    cout << endl;
    for (size_t j = 0; j < count; j++)
    {
      celestia_describe_body(a_belt, a_belt.bodies[j], the_sun, designation);
    }
  }
}

/*--------------------------------------------------------------------------*/
/* SpaceEngine has no belts of its own either                               */
/*--------------------------------------------------------------------------*/

static void spaceengine_describe_body(const belt &a_belt, const belt_body &body, sun &the_sun, string star_name)
{
  long double red, green, blue;
  body_color(body, red, green, blue);
  const bool icy = body.material == beltIcy;
  // SpaceEngine only makes round worlds out of the other classes
  const string body_class = body.diameter < 400.0 ? "Asteroid" : (icy ? "Aquaria" : "Terra");
  cout << (is_dwarf_planet(body) ? "DwarfPlanet" : "Asteroid") << " \"" << spaceengine_name(belt_body_name(a_belt, body, the_sun)) << "\" {" << endl;
  spaceengine_setting("ParentBody", "\"" + spaceengine_name(star_name) + "\"");
  spaceengine_setting("Class", "\"" + body_class + "\"");
  spaceengine_value("Mass", body.mass);
  spaceengine_value("Radius", body.diameter / 2.0);
  spaceengine_setting("AlbedoBond", digits(min(body.albedo * (0.359 + (0.47 * body.albedo)), 1.0L), 3));	// as in celestia_describe_body()
  spaceengine_setting("AlbedoGeom", digits(body.albedo, 3));
  spaceengine_setting("Color", spaceengine_color(red, green, blue));
  spaceengine_bare_body();
  spaceengine_setting("NoCometTail", "true");
  cout << "    Orbit {" << endl;
  spaceengine_setting("RefPlane", the_sun.getIsCircumbinary() ? "\"Extrasolar\"" : "\"Equator\"", 2);
  spaceengine_value("Period", body.period, 2);
  spaceengine_value("SemiMajorAxis", body.a, 2);
  spaceengine_value("Eccentricity", body.e, 2);
  spaceengine_value("Inclination", body.inclination, 2);
  spaceengine_value("AscendingNode", body.ascending_node, 2);
  spaceengine_value("LongOfPericenter", body.longitude_of_pericenter, 2);
  spaceengine_value("MeanLongitude", body.mean_longitude, 2);
  cout << "    }" << endl;
  spaceengine_value("RotationPeriod", body.day);
  spaceengine_value("Obliquity", body.axis_inclination);
  spaceengine_value("EqAscendNode", body.axis_node);
  spaceengine_value("RotationOffset", body.mean_longitude);
  cout << "}" << endl << endl;
}

void spaceengine_describe_belts(planet *innermost_planet, string star_name)
{
  const vector<belt> &belts = get_belts(innermost_planet);
  if (belts.empty())
  {
    return;
  }
  sun the_sun = innermost_planet->getTheSun();
  for (size_t i = 0; i < belts.size(); i++)
  {
    const belt &a_belt = belts[i];
    size_t count = min(a_belt.bodies.size(), (size_t)belt_bodies_arg);
    describe_belt_facts(a_belt, the_sun, count, "//");
    cout << endl;
    for (size_t j = 0; j < count; j++)
    {
      spaceengine_describe_body(a_belt, a_belt.bodies[j], the_sun, star_name);
    }
  }
}
