#include "moons.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
#include "const.h"
#include "elements.h"
#include "enviro.h"
#include "names.h"
#include "own_random.h"
#include "stargen.h"
#include "utils.h"

using namespace std;

/*--------------------------------------------------------------------------*/
/* Moons                                                                    */
/*                                                                          */
/* Measured or worked out by others:                                        */
/*                                                                          */
/* Giant planets: the moons of Jupiter, Saturn and Uranus weigh 1.1 to 2.5  */
/* ten-thousandths of their planet. They grow in a disk around the young    */
/* planet, which swallows those that get too heavy, so it is the same for   */
/* any mass of planet. Simulated systems had 0.7 to 6 ten-thousandths, with */
/* usually 4 large moons (Canup & Ward 2006, doi:10.1038/nature04860).      */
/* Disks of planets up to 12 Jupiters agree (Heller & Pudritz 2015,         */
/* arXiv:1410.5802), and so do ice giants (Szulagyi et al. 2018,            */
/* arXiv:1811.06574). In another study 85% of the systems were lighter than */
/* Jupiter's (Cilibrasi et al. 2021, arXiv:2011.11513).                     */
/*                                                                          */
/* Spacing: large neighbors are 15 to 18 mutual Hill radii apart around     */
/* Jupiter, Saturn and Uranus, and 17 in simulations (Canup & Ward 2006).   */
/* Growing moons clear about 10 (Ida et al. 2020, arXiv:2003.13582).        */
/*                                                                          */
/* One or several large moons: a planet like Jupiter has a magnetic field   */
/* strong enough to stop its moons before they fall in, so it keeps several */
/* close together. One like Saturn keeps one or two (Fujii et al. 2026,     */
/* doi:10.1038/s41550-026-02820-x). Moons that stop at such an edge are     */
/* mostly in 2:1 resonances (Ogihara & Ida 2012, arXiv:1205.0301).          */
/*                                                                          */
/* Ice giants: the outer moons are the heaviest (Ida et al. 2020).          */
/*                                                                          */
/* Small moons inside a large one get heavier with distance, as its 3.9th   */
/* power (Crida & Charnoz 2012, doi:10.1126/science.1226477).               */
/*                                                                          */
/* Rocky and icy planets: large moons come from giant impacts. About 1 in   */
/* 12 rocky planets above half an Earth mass gets one of at least half the  */
/* Moon's mass; it could be 1 in 45 or 1 in 4 (Elser et al. 2011,           */
/* arXiv:1105.4616). The debris is at most 6% of the planet, and about half */
/* of it ends up in the moon (Barr & Bruck Syal 2017, arXiv:1701.02705).    */
/* On rocky planets above 6 Earth masses, and icy ones above 1, it is all   */
/* vapor and falls back before a large moon can form (Nakajima et al. 2022, */
/* doi:10.1038/s41467-022-28063-8). They think the same of mini-Neptunes.   */
/*                                                                          */
/* Icy dwarf planets: all six of the largest have a moon, with 0.04% to 12% */
/* of their mass (Arakawa et al. 2019, arXiv:1906.10833).                   */
/*                                                                          */
/* Tides: a moon above a planet that turns slower than the moon orbits      */
/* spirals in (Barnes & O'Brien 2002, arXiv:astro-ph/0205035). That is why  */
/* Mercury and Venus have none, and planets close to small stars can't keep */
/* large ones (Patel et al. 2025, arXiv:2511.03625). Above a faster planet  */
/* a moon moves out. Tides in the moon make its orbit round, unless a       */
/* resonance keeps stretching it (Goldreich & Soter 1966,                   */
/* doi:10.1016/0019-1035(66)90051-0).                                       */
/*                                                                          */
/* Our own estimates: every other chance and range below.                   */
/*--------------------------------------------------------------------------*/

// Giant planets
#define DISK_PLANET_MASS		10.0	/* Earth masses, for planets with gas; Uranus has 14.5 */
#define USUAL_MOON_SHARE		1.5e-4	/* mass of all moons / mass of the planet */
#define MOON_SHARE_SPREAD		0.25	/* powers of ten */
#define LEAST_MOON_SHARE		3.0e-5
#define MOST_MOON_SHARE			6.0e-4
#define SATURN_LIKE_FROM		40.0	/* Earth masses, between Neptune and Saturn */
#define JUPITER_LIKE_FROM		174.0	/* Earth masses, between Saturn and Jupiter */
#define SATURN_LIKE_CHANCE		0.8	/* of having one or two large moons */
#define OTHER_ONE_MOON_CHANCE		0.15
#define RESONANCE_CHANCE		0.5	/* for the inner large moons of a planet like Jupiter */
#define AVERAGE_MOONLETS		5.0

// Spacing, in mutual Hill radii
#define USUAL_SPACING			17.0
#define SPACING_SPREAD			0.25	/* natural logarithm */
#define LEAST_SPACING			10.0
#define RESONANT_SPACING		5.0	/* a resonance keeps closer moons apart */
#define LEAST_DISTANCE_RATIO		1.05	/* for moons too light for the above to matter */

// Rocky and icy planets
#define VAPOR_LIMIT_ROCK		6.0	/* Earth masses */
#define VAPOR_LIMIT_ICE			1.0	/* Earth masses, for as much ice as below */
#define VAPOR_LIMIT_ICE_SHARE		0.7
#define IMPACT_MOON_CHANCE		0.2	/* makes 1 in 12 rocky planets have at least half a Moon */
#define IMPACT_MOON_LEAST		1.0e-3	/* of the planet's mass */
#define IMPACT_MOON_MOST		3.0e-2
#define MOONLETS_CHANCE			0.3	/* small moons like those of Mars */
#define VAPOR_MOONS_CHANCE		0.6	/* small moons of planets above the limit */
#define ICE_DWARF_MASS			0.01	/* Earth masses; Pluto has 0.0022 */
#define ICE_DWARF_MOON_CHANCE		0.8
#define ICE_DWARF_MOON_LEAST		4.0e-4
#define ICE_DWARF_MOON_MOST		0.12

// Tides
#define SOLID_LOVE_NUMBER		0.3	/* Earth */
#define SOLID_LEAST_Q			10.0	/* Earth's average has been about 34, and it is 12 now */
#define SOLID_MOST_Q			200.0
#define GAS_LOVE_NUMBER_PER_Q		(0.51 / 1.0e5)	/* Barnes & O'Brien 2002 */
#define MOON_Q				100.0
#define HOT_MOON_LOVE_NUMBER_PER_Q	0.015	/* Io; Lainey et al. 2009, doi:10.1038/nature08108 */
#define ICE_RIGIDITY			4.0e9	/* Pa */
#define ROCK_RIGIDITY			5.0e10	/* Pa */

#define G_SI				(GRAV_CONSTANT * 1.0e-3)	/* m3 / (kg s2) */
#define EARTH_KG			(EARTH_MASS_IN_GRAMS / 1000.0)
#define MOONLET_LEAST			(1.0e16 / EARTH_KG)	/* Earth masses; about 13 km in radius */
#define MOONLET_MOST			(1.0e19 / EARTH_KG)	/* about 130 km */

struct new_moon
{
  long double mass;		// Earth masses
  long double distance;		// km
  bool in_resonance;		// with a neighbor
  bool from_impact;		// starts near the planet, and tides move it out
};

// What the moons need to know about their planet
struct host
{
  long double mass;		// Earth masses
  long double radius;		// km
  long double nearest;		// km, where ice can gather into a moon
  long double farthest;		// km, for moons that form in a disk
  long double stable;		// km, where the star takes moons away
  long double love_number_per_q;
  long double age;		// seconds
  long double spin_period;	// seconds
};

static long double log_uniform(own_random &random, long double low, long double high)
{
  return low * pow(high / low, random.number(0.0, 1.0));
}

static int random_count(own_random &random, long double average)
{
  int count = 0;
  for (long double sum = random.waiting_time(); sum < average; sum += random.waiting_time())
  {
    count++;
  }
  return count;
}

// How far a moon with this share of its planet's mass has to be from another, in average distances
static long double mutual_hill(long double share1, long double share2)
{
  return pow((share1 + share2) / 3.0, 1.0 / 3.0);
}

// The next distance outward that is this many mutual Hill radii away
static long double next_distance(long double distance, long double share1, long double share2, long double spacing)
{
  long double half = min(0.9L, spacing * mutual_hill(share1, share2) / 2.0L);
  return distance * (1.0 + half) / (1.0 - half);
}

static long double random_spacing(own_random &random)
{
  return max((long double)LEAST_SPACING, USUAL_SPACING * exp(random.normal(SPACING_SPREAD)));
}

static bool too_close(host &home, long double mass1, long double distance1, long double mass2, long double distance2, long double spacing)
{
  long double gap = fabs(distance1 - distance2);
  long double reach = mutual_hill(mass1 / home.mass, mass2 / home.mass) * AVE(distance1, distance2);
  return gap < spacing * reach || max(distance1, distance2) < LEAST_DISTANCE_RATIO * min(distance1, distance2);
}

static void add_moon(vector<new_moon> &moons, long double mass, long double distance, bool in_resonance = false, bool from_impact = false)
{
  new_moon moon = {mass, distance, in_resonance, from_impact};
  moons.push_back(moon);
}

// Small moons such as Amalthea and Puck, or Phobos and Deimos
static void add_moonlets(vector<new_moon> &moons, own_random &random, int count, long double least, long double most, long double inner, long double outer)
{
  for (int i = 0; i < count; i++)
  {
    long double mass = log_uniform(random, least, most);
    long double distance = log_uniform(random, inner, outer);
    if (inner < outer)
    {
      add_moon(moons, mass, distance);
    }
  }
}

// Moons that grew in a disk, from the inside out. Returns the distance of the outermost one.
static long double add_chain(vector<new_moon> &moons, own_random &random, host &home, vector<long double> &masses, long double distance, int resonant)
{
  long double last = distance;
  for (size_t i = 0; i < masses.size(); i++)
  {
    bool in_resonance = (int)i < resonant;
    long double spacing = random_spacing(random);
    if (i > 0)
    {
      // Moons in a 2:1 resonance are 2^(2/3) times as far out as the last one
      last = in_resonance ? last * pow(2.0L, 2.0L / 3.0L) : next_distance(last, masses[i - 1] / home.mass, masses[i] / home.mass, spacing);
    }
    add_moon(moons, masses[i], last, in_resonance);
  }
  return last;
}

static void plan_giant_moons(vector<new_moon> &moons, own_random &random, host &home)
{
  long double share = USUAL_MOON_SHARE * pow(10.0L, random.normal(MOON_SHARE_SPREAD));
  long double total = home.mass * min((long double)MOST_MOON_SHARE, max((long double)LEAST_MOON_SHARE, share));
  bool jupiter_like = home.mass >= JUPITER_LIKE_FROM;
  bool ice_giant = home.mass < SATURN_LIKE_FROM;
  bool one_moon = random.number(0.0, 1.0) < (jupiter_like || ice_giant ? OTHER_ONE_MOON_CHANCE : SATURN_LIKE_CHANCE);
  vector<long double> masses;
  long double first;
  long double outermost;
  
  if (one_moon)
  {
    // Like Titan, with 96% of the mass
    first = home.radius * log_uniform(random, 12.0, 25.0);
    long double second = random.number(0.0, 1.0) < 0.35 ? random.number(0.1, 0.4) : 0.0;
    masses.push_back(total * (1.0 - second) * random.number(0.92, 0.99));
    if (second > 0.0)
    {
      masses.push_back(total * second);
    }
    outermost = add_chain(moons, random, home, masses, first, 0);
    // Like Mimas to Rhea
    long double distance = home.radius * random.number(3.0, 4.5);
    while (distance < first)
    {
      long double mass = home.mass * 4.0e-6 * pow(distance / (8.7 * home.radius), 3.9L) * pow(10.0L, random.normal(0.3));
      add_moon(moons, min(mass, total * random.number(0.01, 0.03)), distance);
      distance *= random.number(1.2, 1.6);
    }
  }
  else
  {
    long double number = random.number(0.0, 1.0);
    int count = number < 0.25 ? 3 : number < 0.65 ? 4 : number < 0.9 ? 5 : 6;
    long double sum = 0.0;
    for (int i = 0; i < count; i++)
    {
      long double mass = pow(10.0L, random.normal(0.2));
      if (ice_giant)
      {
	mass *= pow(3.0L, (long double)i / (count - 1));
      }
      masses.push_back(mass);
      sum += mass;
    }
    for (long double &mass : masses)
    {
      mass *= total / sum;
    }
    int resonant = jupiter_like && random.number(0.0, 1.0) < RESONANCE_CHANCE ? 2 + (int)random.number(0.0, 2.0) : 0;
    first = home.radius * log_uniform(random, 4.5, 8.0);
    outermost = add_chain(moons, random, home, masses, first, min(resonant, count));
    // Like Miranda
    if (random.number(0.0, 1.0) < 0.5)
    {
      add_moon(moons, home.mass * log_uniform(random, 1.0e-7, 2.0e-6), first * random.number(0.6, 0.8));
    }
  }
  // Like Iapetus
  if (random.number(0.0, 1.0) < 0.4)
  {
    add_moon(moons, home.mass * log_uniform(random, 1.0e-8, 4.0e-6), outermost * random.number(1.5, 3.0));
  }
  add_moonlets(moons, random, random_count(random, AVERAGE_MOONLETS), MOONLET_LEAST, MOONLET_MOST, home.nearest * 1.1, first * 0.9);
}

static void plan_solid_moons(vector<new_moon> &moons, own_random &random, host &home, bool vapor, bool ice_dwarf)
{
  long double number = random.number(0.0, 1.0);
  if (vapor)
  {
    if (number < VAPOR_MOONS_CHANCE)
    {
      long double total = home.mass * log_uniform(random, 1.0e-6, 1.0e-4);
      int count = 1 + (int)random.number(0.0, 4.0);
      vector<long double> masses;
      long double sum = 0.0;
      for (int i = 0; i < count; i++)
      {
	masses.push_back(pow(10.0L, random.normal(0.3) + (0.3 * i)));
	sum += masses[i];
      }
      for (long double &mass : masses)
      {
	mass *= total / sum;
      }
      add_chain(moons, random, home, masses, home.radius * log_uniform(random, 4.0, 9.0), 0);
    }
    return;
  }
  long double moon_chance = ice_dwarf ? ICE_DWARF_MOON_CHANCE : IMPACT_MOON_CHANCE;
  if (number < moon_chance)
  {
    long double share = ice_dwarf ? log_uniform(random, ICE_DWARF_MOON_LEAST, ICE_DWARF_MOON_MOST) : log_uniform(random, IMPACT_MOON_LEAST, IMPACT_MOON_MOST);
    add_moon(moons, home.mass * share, home.nearest * random.number(1.2, 1.8), false, true);
  }
  else if (!ice_dwarf && number < moon_chance + MOONLETS_CHANCE)
  {
    add_moonlets(moons, random, 1 + (int)random.number(0.0, 3.0), home.mass * 1.0e-9, home.mass * 1.0e-6, home.nearest * 1.1, home.radius * 20.0);
  }
}

/*--------------------------------------------------------------------------*/
/* Moves a moon to where tides leave it at the system's age, from equation  */
/* 7 of Barnes & O'Brien 2002. Returns false if it's gone.                  */
/*--------------------------------------------------------------------------*/

static bool move_by_tides(host &home, new_moon &moon)
{
  long double planet_kg = home.mass * EARTH_KG;
  long double moon_kg = moon.mass * EARTH_KG;
  long double radius = home.radius * 1000.0;
  long double distance = moon.distance * 1000.0;
  // Where a moon orbits as fast as the planet turns
  long double synchronous = pow(G_SI * planet_kg * pow2(home.spin_period / (2.0 * PI)), 1.0 / 3.0);
  long double change = 6.5 * 3.0 * home.love_number_per_q * moon_kg * pow(radius, 5.0) * sqrt(G_SI / planet_kg) * home.age;
  
  if (synchronous > home.stable * 1000.0)
  {
    // The star has slowed the planet down, so even the farthest moon spirals in
    long double left = pow(distance, 6.5L) - change;
    if (moon.from_impact)
    {
      // It moved out first, while the planet was still turning fast
      left = pow(home.stable * 1000.0, 6.5L) - change;
    }
    if (left <= pow(home.nearest * 1000.0, 6.5L))
    {
      return false;
    }
    if (moon.from_impact)
    {
      moon.distance = pow(left, 1.0L / 6.5L) / 1000.0;
    }
  }
  else if (moon.from_impact)
  {
    moon.distance = pow(pow(distance, 6.5L) + change, 1.0L / 6.5L) / 1000.0;
    // It stops when the planet always shows it the same side, as Pluto does. The planet has turned
    // at about a third of its fastest possible rate at first, like Earth (5 hours).
    long double share = moon.mass / home.mass;
    long double momentum = 0.1 + (share * sqrt(distance / radius));
    moon.distance = min(moon.distance, home.radius * pow2(momentum / share));
  }
  return true;
}

/*--------------------------------------------------------------------------*/
/* How stretched a moon's orbit still is. It starts out as stretched as     */
/* those of Titan and Iapetus, and tides in the moon make it round. Only a  */
/* resonance can prevent that, and the heat this makes in the moon can't be */
/* more than the planet's tides supply (this gives Io about 0.0046, and it  */
/* has 0.0041).                                                             */
/*--------------------------------------------------------------------------*/

static long double moon_eccentricity(own_random &random, host &home, planet *moon, new_moon &plan)
{
  long double start = random.rayleigh(plan.from_impact ? 0.03 : 0.02);
  long double pumped = random.rayleigh(plan.in_resonance ? 0.006 : 0.0002);
  
  long double planet_kg = home.mass * EARTH_KG;
  long double moon_kg = plan.mass * EARTH_KG;
  long double distance = plan.distance * 1000.0;
  long double moon_radius = moon->getRadius() * 1000.0;
  long double motion = sqrt(G_SI * (planet_kg + moon_kg) / pow3(distance));
  long double weight = moon->getDensity() * 1000.0 * (G_SI * moon_kg / pow2(moon_radius)) * moon_radius;
  long double rigidity = moon->getImf() > 0.2 ? ICE_RIGIDITY : ROCK_RIGIDITY;
  long double love_number_per_q = 1.5 / (1.0 + (9.5 * rigidity / weight)) / MOON_Q;
  long double damping_time = (2.0 / 21.0) / love_number_per_q * (moon_kg / planet_kg) * pow(distance / moon_radius, 5.0) / motion;
  long double left = start * exp(-home.age / damping_time);
  
  if (plan.in_resonance)
  {
    long double supply = 1.5 * home.love_number_per_q * motion * G_SI * pow2(moon_kg) * pow(home.radius * 1000.0, 5.0) / pow(distance, 6.0);
    long double heat = 10.5 * HOT_MOON_LOVE_NUMBER_PER_Q * pow(motion * moon_radius, 5.0) / G_SI;
    pumped = min(pumped, (long double)sqrt(supply / heat));
  }
  return min(0.1L, (long double)sqrt(pow2(left) + pow2(pumped)));
}

static bool is_heavier(const new_moon &a, const new_moon &b)
{
  return a.mass > b.mass;
}

/*--------------------------------------------------------------------------*/
/* Real moons, and those of planets in stories, are in the planet's list    */
/* from first_moon_backup on. Before them are the small worlds that hit the */
/* planet while it formed. Those used to become moons as they were, with up */
/* to the mass of the planet itself.                                        */
/*--------------------------------------------------------------------------*/

static void remove_captured_worlds(planet *the_planet)
{
  while (the_planet->first_moon != NULL && the_planet->first_moon != the_planet->first_moon_backup)
  {
    planet *next = the_planet->first_moon->next_planet;
    delete the_planet->first_moon;
    the_planet->first_moon = next;
  }
}

// Removes all moons after this one, or all if it's NULL
static void remove_moons_after(planet *the_planet, planet *last)
{
  planet *moon = last != NULL ? last->next_planet : the_planet->first_moon;
  if (last != NULL)
  {
    last->next_planet = NULL;
  }
  else
  {
    the_planet->first_moon = NULL;
  }
  while (moon != NULL)
  {
    planet *next = moon->next_planet;
    if (moon->getDeletable())	// the others belong to a table
    {
      if (moon == the_planet->first_moon_backup)
      {
	the_planet->first_moon_backup = NULL;
      }
      delete moon;
    }
    moon = next;
  }
}

// Finds a place for a moon that a story doesn't give a distance for
static long double find_place(own_random &random, host &home, long double mass, vector<new_moon> &others, long double inner)
{
  long double outer = home.farthest;
  long double distance = 0;
  if (inner >= outer)
  {
    return 0.0;
  }
  // Heavy moons don't always fit with the usual spacing
  for (long double spacing = LEAST_SPACING; spacing > 1.0; spacing *= 0.8)
  {
    for (int tries = 0; tries < 50; tries++)
    {
      distance = log_uniform(random, inner, outer);
      bool good = true;
      for (new_moon &other : others)
      {
	good = good && !too_close(home, mass, distance, other.mass, other.distance, spacing);
      }
      if (good)
      {
	return distance;
      }
    }
  }
  return distance;
}

// Tilts the orbits and thins out the air where there is too much, now that all moons are known
static void finish_moons(planet *the_planet, sun &the_sun, host &home, string planet_id, bool do_gases)
{
  long double total = 0.0;
  int number = 1;
  for (planet *moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
  {
    total += moon->getMass();
  }
  for (planet *moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet, number++)
  {
    string moon_id = planet_id + "-" + toString(number);
    moon->setPlanetNo(number);
    
    // Light moons and distant ones have more tilted orbits
    moon->setInclination(((moon->getMoonA() * KM_PER_AU) / home.farthest) * pow(total / moon->getMass(), 0.2) * moon->getInclination());
    
    // we don't want moons with too thick an atmosphere
    if (moon->getGasMass() == 0 && moon->getSurfPressure() > 6000)
    {
      moon->setType(tUnknown);
      moon->setSurfPressure(calcPhlPressure(moon) * EARTH_SURF_PRES_IN_MILLIBARS);
      while (moon->getSurfPressure() > 6000)
      {
	moon->setSurfPressure(moon->getSurfPressure() - 1.0);
      }
      iterate_surface_temp(moon, do_gases);
      if (do_gases)
      {
	moon->clearGases();
	calculate_gases(the_sun, moon, moon_id);
      }
      assign_type(the_sun, moon, moon_id, true, do_gases, false);
    }
    
    moon->setHzc(calcHzc(moon));
    moon->setHza(calcHza(moon));
    moon->setEsi(calcEsi(moon));
    moon->setSph(calcSph(moon));
  }
}

// What a moon's distance and tides depend on
static void set_size(planet *moon, planet *the_planet, sun &the_sun)
{
  moon->setA(the_planet->getA());
  moon->setE(the_planet->getE());
  moon->setOrbitZone(the_planet->getOrbitZone());
  moon->setHzd(the_planet->getHzd());
  assign_composition(moon, the_sun, true);
  moon->setRadius(radius_improved(moon->getMass(), moon->getImf(), moon->getRmf(), moon->getCmf(), false, moon->getOrbitZone(), moon));
  moon->setDensity(volume_density(moon->getMass(), moon->getRadius()));
}

void generate_moons(planet *the_planet, sun &the_sun, int planet_no, bool random_tilt, string planet_id, bool do_gases, bool do_moons)
{
  own_random random;
  random.add((unsigned long long)flag_seed);
  random.add((unsigned long long)planet_no);
  random.add((double)the_planet->getA());
  random.add((double)the_planet->getMass());
  random.add((unsigned long long)0x4D4F4F4E);	// not the same numbers as for the rings
  
  remove_captured_worlds(the_planet);
  
  bool gas = is_gas_planet(the_planet);
  host home;
  home.mass = the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES;
  home.radius = the_planet->getRadius();
  home.nearest = roche_limit(the_planet, 1.0);
  home.farthest = max_moon_distance(the_planet, the_sun);
  home.stable = max_stable_moon_distance(the_planet, the_sun);
  home.love_number_per_q = gas ? GAS_LOVE_NUMBER_PER_Q : SOLID_LOVE_NUMBER / log_uniform(random, SOLID_LEAST_Q, SOLID_MOST_Q);
  home.age = the_sun.getAge() * DAYS_IN_A_YEAR * 24.0 * SECONDS_PER_HOUR;
  home.spin_period = the_planet->getDay() * SECONDS_PER_HOUR;
  
  int number = 0;
  vector<new_moon> placed;
  planet *last = NULL;
  
  // Known moons
  for (planet *moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
  {
    if (moon->getKnownMoonA() > 0)
    {
      add_moon(placed, moon->getMass() * SUN_MASS_IN_EARTH_MASSES, moon->getKnownMoonA() * KM_PER_AU);
    }
  }
  for (planet *moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
  {
    set_size(moon, the_planet, the_sun);
    new_moon plan = {moon->getMass() * SUN_MASS_IN_EARTH_MASSES, moon->getKnownMoonA() * KM_PER_AU, false, false};
    if (moon->getKnownMoonA() > 0)
    {
      moon->setMoonE(moon->getKnownMoonE());
    }
    else
    {
      plan.distance = find_place(random, home, plan.mass, placed, 1.5 * roche_limit(the_planet, moon->getDensity()));
      if (plan.distance <= 0)
      {
	// The star would take this moon and all others away
	break;
      }
      placed.push_back(plan);
      moon->setMoonE(moon_eccentricity(random, home, moon, plan));
    }
    moon->setMoonA(plan.distance / KM_PER_AU);
    last = moon;
    moon->setOrbPeriod(period(moon->getMoonA(), moon->getMass(), the_planet->getMass()));
    moon->setType(tUnknown);
    generate_planet(moon, number, the_sun, random_tilt, planet_id + "-" + toString(number + 1), do_gases, do_moons, true, the_planet->getMass());
    number++;
  }
  remove_moons_after(the_planet, last);
  
  // Made-up moons
  int made_up = 0;
  if (!the_planet->getOnlyKnownMoons())
  {
    vector<new_moon> plans;
    if (gas && home.mass >= DISK_PLANET_MASS)
    {
      plan_giant_moons(plans, random, home);
    }
    else
    {
      long double ice = min(1.0L, the_planet->getImf() / (long double)VAPOR_LIMIT_ICE_SHARE);
      long double limit = VAPOR_LIMIT_ROCK * pow(VAPOR_LIMIT_ICE / VAPOR_LIMIT_ROCK, ice);
      bool ice_dwarf = home.mass < ICE_DWARF_MASS && the_planet->getOrbitZone() == 3;
      plan_solid_moons(plans, random, home, gas || home.mass > limit, ice_dwarf);
    }
    stable_sort(plans.begin(), plans.end(), is_heavier);	// so that heavy moons get their place first
    
    for (new_moon &plan : plans)
    {
      if (!move_by_tides(home, plan) || plan.distance > (plan.from_impact ? home.stable : home.farthest))
      {
	continue;
      }
      bool good = true;
      for (new_moon &other : placed)
      {
	good = good && !too_close(home, plan.mass, plan.distance, other.mass, other.distance, plan.in_resonance && other.in_resonance ? RESONANT_SPACING : LEAST_SPACING);
      }
      if (!good)
      {
	continue;
      }
      
      planet *moon = new planet();
      moon->setPlanetNo(number + 1);
      moon->setGasGiant(false);
      moon->setDustMass(plan.mass / SUN_MASS_IN_EARTH_MASSES);
      moon->setGasMass(0);
      set_size(moon, the_planet, the_sun);
      if (plan.distance < roche_limit(the_planet, moon->getDensity()))
      {
	delete moon;	// the planet would pull it apart
	continue;
      }
      placed.push_back(plan);
      moon->setMoonA(plan.distance / KM_PER_AU);
      moon->setMoonE(moon_eccentricity(random, home, moon, plan));
      moon->setOrbPeriod(period(moon->getMoonA(), moon->getMass(), the_planet->getMass()));
      generate_planet(moon, number, the_sun, random_tilt, planet_id + "-" + toString(number + 1), do_gases, do_moons, true, the_planet->getMass());
      moon->next_planet = the_planet->first_moon;
      the_planet->first_moon = moon;
      number++;
      made_up++;
      
      if (flag_verbose & 0x1000)
      {
	cerr << "  New Moon for " << planet_id << ": (" << toString(home.mass) << " EM) " << number << " " << toString(plan.mass) << " EM" << endl;
      }
      if (flag_verbose & 0x40000)
      {
	cerr << "   Moons can orbit from " << toString(home.nearest) << " to " << toString(home.farthest) << " km" << endl;
	cerr << planet_id << "-" << number << " Moon orbit: a = " << toString(plan.distance) << " km, e = " << toString(moon->getMoonE()) << endl;
      }
    }
  }
  the_planet->setMinorMoons(made_up);
  put_moons_in_order(the_planet);
  finish_moons(the_planet, the_sun, home, planet_id, do_gases);
}
