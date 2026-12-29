#include "accrete.h"
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
#include <boost/concept_check.hpp>
#include "const.h"
#include "planets.h"
#include "stargen.h"
#include "utils.h"

using namespace std;

/* Now for some variables global to the accretion process:	    */
bool dust_left;
long double r_inner;
long double r_outer;
long double reduced_mass;
long double dust_density;
long double cloud_eccentricity;
long double disk_star_mass = 1.0;	/* Mass of the star or stars, compared with the Sun */
long double disk_mass = 1.0;	/* Compared with StarGen's old disk, which was the same for every star */
long double disk_metals = 1.0;	/* Dust for the same gas, compared with the Sun */
long double gas_lifetime = GAS_LIFETIME;	/* Years until the disk has lost its gas */
long double gas_share = 1.0;	/* Gas that is left for the planet that is growing now */
long double gas_limit_factor = 1.0;	/* How much harder it is to collect gas than around the Sun */
dust *dust_head = NULL;
planet *planet_head = NULL;
gen *hist_head = NULL;
planet *seed_moons = NULL;
string seed_letter;	// the known name of the planet that seed_moons belong to
string seed_name;

// Small stars have too little dust to grow a core that can hold gas before the gas is gone, so giants
// are rare around red dwarfs. Models by Burn et al. 2021 (arXiv 2105.04596) make none below half the
// Sun's mass. The power is set so that StarGen's red dwarfs have about as many planets above 30 Earth
// masses as Mignon et al. 2025 (arXiv 2502.06553) found.
long double small_star_gas_limit(long double stell_mass_ratio)
{
  if (stell_mass_ratio >= 1.0)
  {
    return 1.0;
  }
  return pow(stell_mass_ratio, -4.0);
}

// Every system gets its own disk. The star's metallicity decides how much dust comes with the gas,
// and so how fast cores grow. That is why stars with more metals have more giant planets.
void start_disk(sun &the_sun, long double stell_mass_ratio)
{
  // Drawn even if the metallicity is already known, so that the rest of the disk stays the same for a seed
  long double random_metallicity = gaussian(METALLICITY_SPREAD);
  if (!the_sun.hasMetallicity())
  {
    the_sun.setMetallicity(random_metallicity);
  }
  disk_star_mass = stell_mass_ratio;
  disk_metals = pow(10.0, the_sun.getMetallicity());
  disk_mass = USUAL_DISK_MASS * pow(10.0, gaussian(DISK_MASS_SPREAD));
  if (disk_mass > LARGEST_DISK_MASS)
  {
    disk_mass = LARGEST_DISK_MASS;
  }
  gas_lifetime = exponential(stell_mass_ratio > BIG_STAR_MASS ? GAS_LIFETIME_BIG_STAR : GAS_LIFETIME);
  gas_limit_factor = small_star_gas_limit(stell_mass_ratio);
}

// The clock: how much of the disk's gas is left, from 1 to 0, when a core at this distance is big
// enough to pull it in. The time a core needs to grow is equation 6 of Ida and Lin 2004
// (astro-ph/0312144), for planetesimals of 1e18 grams. It needs no steps in time, so it's quick.
long double gas_left(long double a, long double crit_mass)
{
  // Grams per cm2, from the dust that a core of this mass can reach above and below its orbit
  long double solids = 2.0 * a * capture_reach(crit_mass) * dust_density * SOLAR_MASS_IN_GRAMS / pow2(CM_PER_AU);
  long double gas = solids * (K - 1.0) / disk_metals;
  long double core_mass = CORE_MASS_BEFORE_GAS * crit_mass * SUN_MASS_IN_EARTH_MASSES;
  long double years = 1.2E5 * (10.0 / solids) * pow(a, 0.6) * pow(core_mass, 1.0 / 3.0) * pow(disk_star_mass, -1.0 / 6.0) * pow(gas / 2400.0, -0.4);
  if (years >= gas_lifetime)
  {
    return 0.0;
  }
  return 1.0 - (years / gas_lifetime);
}

// How much a belt can start with: the dust between two distances in this system's disk, in Earth
// masses. Known systems are made without a disk, so they get the usual one.
long double disk_solids(long double inner, long double outer, sun &the_sun, bool made_disk)
{
  bool two_stars = the_sun.getIsCircumbinary();
  long double star_mass = two_stars ? the_sun.getCombinedMass() : the_sun.getMass();
  long double luminosity = two_stars ? the_sun.getCombinedLuminosity() : the_sun.getLuminosity();
  long double metals = the_sun.hasMetallicity() ? pow(10.0, the_sun.getMetallicity()) : 1.0;
  long double a = AVE(inner, outer);
  long double density = (made_disk ? disk_mass : USUAL_DISK_MASS) * metals * dust_density_coeff * sqrt(star_mass) * exp(-ALPHA * pow(a, 1.0 / N));
  // As deep as the disk is in gas_left()
  long double crit_mass = small_star_gas_limit(star_mass) * B * pow(a / sqrt(luminosity), -0.75);
  long double surface_density = 2.0 * a * capture_reach(crit_mass) * density;
  return PI * (pow2(outer) - pow2(inner)) * surface_density * SUN_MASS_IN_EARTH_MASSES;
}

// This system's disk, compared with the usual one around a star of its mass
long double relative_disk_mass(bool made_disk)
{
  return made_disk ? disk_mass / USUAL_DISK_MASS : 1.0;
}

void set_initial_conditions(long double inner_limit_of_dust, long double outer_limit_of_dust)
{
  // hist_head keeps the planets of the first star while those of its companion form
  planet_head = NULL;
  
  dust_head = new dust();
  dust_head->next_band = NULL;
  dust_head->setOuterEdge(outer_limit_of_dust);
  dust_head->setInnerEdge(inner_limit_of_dust);
  dust_head->setDustPresent(true);
  dust_head->setGasPresent(true);
  dust_left = true;
  
  cloud_eccentricity = 0.2;
  //	cloud_eccentricity = 0.6;
  
  gen *hist;
  hist = new gen();
  hist->dusts = dust_head;
  hist->planets = planet_head;
  hist->next = hist_head;
  hist_head = hist;
}

long double stellar_dust_limit(long double stell_mass_ratio)
{
  return 200.0 * pow(stell_mass_ratio, 1.0 / 3.0);
}

long double nearest_planet(long double stell_mass_ratio, long double nearest_planet_factor)
{
  return nearest_planet_factor * pow(stell_mass_ratio, 1.0 / 3.0);
}

long double farthest_planet(long double stell_mass_ratio)
{
  return 50.0 * pow(stell_mass_ratio, 1.0 / 3.0);
}

// Two stars stir up the disk around them. Close to them pebbles hit each other too fast to stick,
// and stay too high above the disk for a growing planet to collect them, so rocky worlds can't form
// there (Pierens et al. 2021, arXiv 2109.14466; Pierens and Nelson 2024, arXiv 2403.04535). Farther out
// planets form as they do around one star. For science fiction, -CBr ignores all this, and then
// only the smallest stable orbit counts.
long double nearest_forming_planet(sun &the_sun)
{
  if (allow_close_rocky)
  {
    return the_sun.getMinStableDistance();
  }
  return max(the_sun.getMinStableDistance(), CB_FORMING_LIMIT * the_sun.getSeperation());
}

// False if two stars are so far apart that no planet can form around both of them
bool has_room_for_planets(sun &the_sun)
{
  return !the_sun.getIsCircumbinary() || nearest_forming_planet(the_sun) < farthest_planet(the_sun.getCombinedMass());
}

long double inner_effect_limit(long double a, long double e, long double mass)
{
  return a * (1.0 - e) * (1.0 - mass) / (1.0 + cloud_eccentricity);
}

long double outer_effect_limit(long double a, long double e, long double mass)
{
  return a * (1.0 + e) * (1.0 + mass) / (1.0 - cloud_eccentricity);
}

bool dust_available(long double inside_range, long double outside_range)
{
  dust *current_dust_band;
  bool dust_here;
  
  current_dust_band = dust_head;
  while (current_dust_band != NULL && current_dust_band->getOuterEdge() < inside_range)
  {
    current_dust_band = current_dust_band->next_band;
  }
  if (current_dust_band == NULL)
  {
    dust_here = false;
  }
  else
  {
    dust_here = current_dust_band->getDustPresent();
  }
  while (current_dust_band != NULL && current_dust_band->getInnerEdge() < outside_range)
  {
    dust_here = dust_here || current_dust_band->getDustPresent();
    current_dust_band = current_dust_band->next_band;
  }
  return dust_here;
}

void update_dust_lanes(long double min, long double max, long double mass, long double crit_mass, long double body_inner_bound, long double body_outer_bound)
{
  bool gas;
  dust *node1;
  dust *node2;
  dust *node3;
  
  dust_left = false;
  if (mass > crit_mass)
  {
    gas = false;
  }
  else
  {
    gas = true;
  }
  node1 = dust_head;
  while (node1 != NULL)
  {
    if (node1->getInnerEdge() < min && node1->getOuterEdge() > max)
    {
      node2 = new dust();
      node2->setInnerEdge(min);
      node2->setOuterEdge(max);
      if (node1->getGasPresent())
      {
	node2->setGasPresent(gas);
      }
      else
      {
	node2->setGasPresent(false);
      }
      node2->setDustPresent(false);
      node3 = new dust();
      node3->setInnerEdge(max);
      node3->setOuterEdge(node1->getOuterEdge());
      node3->setGasPresent(node1->getGasPresent());
      node3->setDustPresent(node1->getDustPresent());
      node3->next_band = node1->next_band;
      node1->next_band = node2;
      node2->next_band = node3;
      node1->setOuterEdge(min);
      node1 = node3->next_band;
    }
    else
    {
      if (node1->getInnerEdge() < max && node1->getOuterEdge() > max)
      {
	node2 = new dust();
	node2->next_band = node1->next_band;
	node2->setDustPresent(node1->getDustPresent());
	node2->setGasPresent(node1->getGasPresent());
	node2->setOuterEdge(node1->getOuterEdge());
	node2->setInnerEdge(max);
	node1->next_band = node2;
	node1->setOuterEdge(max);
	if (node1->getGasPresent())
	{
	  node1->setGasPresent(gas);
	}
	else
	{
	  node1->setGasPresent(false);
	}
	node1->setDustPresent(false);
	node1 = node2->next_band;
      }
      else
      {
	if (node1->getInnerEdge() < min && node1->getOuterEdge() > min)
	{
	  node2 = new dust();
	  node2->next_band = node1->next_band;
	  node2->setDustPresent(false);
	  if (node1->getGasPresent())
	  {
	    node2->setGasPresent(gas);
	  }
	  else
	  {
	    node2->setGasPresent(false);
	  }
	  node2->setOuterEdge(node1->getOuterEdge());
	  node2->setInnerEdge(min);
	  node1->next_band = node2;
	  node1->setOuterEdge(min);
	  node1 = node2->next_band;
	}
	else
	{
	  if (node1->getInnerEdge() >= min && node1->getOuterEdge() <= max)
	  {
	    if (node1->getGasPresent())
	    {
	      node1->setGasPresent(gas);
	    }
	    node1->setDustPresent(false);
	    node1 = node1->next_band;
	  }
	  else
	  {
	    // The band is outside the lane, or only touches its edge
	    node1 = node1->next_band;
	  }
	}
      }
    }
  }
  node1 = dust_head;
  while (node1 != NULL)
  {
    if (node1->getDustPresent() && node1->getOuterEdge() >= body_inner_bound && node1->getInnerEdge() <= body_outer_bound)
    {
      dust_left = true;
    }
    node2 = node1->next_band;
    if (node2 != NULL)
    {
      if (node1->getDustPresent() == node2->getDustPresent() && node1->getGasPresent() == node2->getGasPresent())
      {
	node1->setOuterEdge(node2->getOuterEdge());
	node1->next_band = node2->next_band;
	delete node2;
      }
    }
    node1 = node1->next_band;
  }
}

long double collect_dust(long double last_mass, long double &new_dust, long double &new_gas, long double a, long double e,  long double crit_mass, dust *dust_band)
{
  //cout << EM(last_mass) << " " << EM(new_dust) << " " << EM(new_gas) << " " << a << " " << e << " " << EM(crit_mass) << endl;
  long double mass_density;
  long double temp1;
  long double temp2;
  long double temp;
  long double temp_density;
  long double bandwidth;
  long double width;
  long double volume;
  long double gas_density = 0.0;
  long double new_mass;
  long double next_mass;
  long double next_dust = 0;
  long double next_gas = 0;
  // Metals add dust, not gas
  long double gas_ratio = 1.0 + ((K - 1.0) * gas_share / disk_metals);
  
  temp = last_mass / (1.0 + last_mass);
  reduced_mass = pow(temp,  1.0 / 4.0);
  r_inner = inner_effect_limit(a, e, reduced_mass);
  r_outer = outer_effect_limit(a, e, reduced_mass);
  
  if (r_inner < 0.0)
  {
    r_inner = 0.0;
  }
  
  if (dust_band == NULL)
  {
    return 0;
  }
  else
  {
    if (!dust_band->getDustPresent())
    {
      temp_density = 0.0;
    }
    else
    {
      temp_density = dust_density;
    }
    
    if (last_mass < crit_mass || !dust_band->getGasPresent())
    {
      mass_density = temp_density;
    }
    else
    {
      mass_density = gas_ratio * temp_density / (1.0 + sqrt(crit_mass / last_mass) * (gas_ratio - 1.0));
      gas_density = mass_density - temp_density;
    }
    
    //cout << dust_band->getOuterEdge() << " " << dust_band->getInnerEdge() << endl;
    
    if (dust_band->getOuterEdge() <= r_inner || dust_band->getInnerEdge() >= r_outer)
    {
      return collect_dust(last_mass, new_dust, new_gas, a, e, crit_mass, dust_band->next_band);
    }
    else
    {
      bandwidth = r_outer - r_inner;
      
      temp1 = r_outer - dust_band->getOuterEdge();
      if (temp1 < 0.0)
      {
	temp1 = 0.0;
      }
      width = bandwidth - temp1;
      
      temp2 = dust_band->getInnerEdge() - r_inner;
      if (temp2 < 0.0)
      {
	temp2 = 0.0;
      }
      width = width - temp2;
      
      temp = 4.0 * PI * pow(a,2.0) * reduced_mass * (1.0 - e * (temp1 - temp2) / bandwidth);
      volume = temp * width;
      
      new_mass  = volume * mass_density;
      new_gas  = volume * gas_density;
      new_dust = new_mass - new_gas;
      
      next_mass = collect_dust(last_mass, next_dust, next_gas, a, e, crit_mass, dust_band->next_band);
      
      new_gas  = new_gas + next_gas;
      new_dust = new_dust + next_dust;
      
      return new_mass + next_mass;
    }
  }
}

/*------------------------------------------------------------------------------*/
/*	Orbital radius is in AU, eccentricity is unitless, and the stellar      */
/*	luminosity ratio is with respect to the sun.  The value returned is the */
/*	mass at which the planet begins to accrete gas as well as dust, and is  */
/*	in units of solar masses.  It depends on how warm the gas is, so a      */
/*	brighter star moves the same limit outward (Fogg 1985, equation 7).     */
/*------------------------------------------------------------------------------*/

long double critical_limit(long double orb_radius, long double eccentricity, long double stell_luminosity_ratio)
{
  long double temp;
  long double perihelion_dist;
  
  perihelion_dist = orb_radius - (orb_radius * eccentricity);
  temp = perihelion_dist / sqrt(stell_luminosity_ratio);
  return gas_limit_factor * B * pow(temp, -0.75);
}

void accrete_dust(long double &seed_mass, long double &new_dust, long double &new_gas, long double a, long double e, long double crit_mass, long double body_inner_bound, long double body_outer_bound)
{
  long double new_mass = seed_mass;
  long double temp_mass;
  
  gas_share = gas_left(a, crit_mass);
  if (gas_share <= 0.0)
  {
    // Too late for gas, so keep this body below its gas limit
    crit_mass = 1.0;
  }
  
  do
  {
    temp_mass = new_mass;
    new_mass = seed_mass + collect_dust(temp_mass, new_dust, new_gas, a, e, crit_mass, dust_head);
  }
  while ((new_mass - temp_mass) >= (0.0001 * temp_mass));
  
  seed_mass += new_dust + new_gas;
  update_dust_lanes(r_inner, r_outer, seed_mass, crit_mass, body_inner_bound, body_outer_bound);
}

// How far a body's gravity reaches past its orbit, as a fraction of its distance
long double capture_reach(long double mass)
{
  return pow(mass / (1.0 + mass), 1.0 / 4.0);
}

// Two bodies collide if the reach of one overlaps the orbit of the other, from its nearest to its
// farthest point (Dole 1970).
bool bodies_collide(long double a1, long double e1, long double mass1, long double a2, long double e2, long double mass2)
{
  long double near1 = a1 * (1.0 - e1);
  long double far1 = a1 * (1.0 + e1);
  long double near2 = a2 * (1.0 - e2);
  long double far2 = a2 * (1.0 + e2);
  long double reach1 = capture_reach(mass1);
  long double reach2 = capture_reach(mass2);
  
  return (near1 * (1.0 - reach1) <= far2 && far1 * (1.0 + reach1) >= near2) || (near2 * (1.0 - reach2) <= far1 && far2 * (1.0 + reach2) >= near1);
}

// The orbit of two bodies after they merge, which keeps their energy and angular momentum
void merge_orbits(long double &a, long double &e, long double mass, long double other_a, long double other_e, long double other_mass)
{
  long double new_a = (other_mass + mass) / ((other_mass / other_a) + (mass / a));
  long double temp = other_mass * sqrt(other_a) * sqrt(1.0 - pow(other_e, 2.0));
  temp = temp + (mass * sqrt(a) * sqrt(1.0 - pow(e, 2.0)));
  temp = temp / ((other_mass + mass) * sqrt(new_a));
  temp = 1.0 - pow(temp, 2.0);
  if (temp < 0.0 || temp >= 1.0)
  {
    temp = 0.0;
  }
  a = new_a;
  e = sqrt(temp);
}

void remove_planet(planet *the_planet)
{
  if (the_planet == planet_head)
  {
    planet_head = the_planet->next_planet;
  }
  else
  {
    planet *node = planet_head;
    while (node->next_planet != the_planet)
    {
      node = node->next_planet;
    }
    node->next_planet = the_planet->next_planet;
  }
  the_planet->next_planet = NULL;
}

// Keeps the planets in order of distance
void insert_planet(planet *the_planet)
{
  if (planet_head == NULL || the_planet->getA() < planet_head->getA())
  {
    the_planet->next_planet = planet_head;
    planet_head = the_planet;
  }
  else
  {
    planet *node = planet_head;
    while (node->next_planet != NULL && node->next_planet->getA() < the_planet->getA())
    {
      node = node->next_planet;
    }
    the_planet->next_planet = node->next_planet;
    node->next_planet = the_planet;
  }
}

// Adds another body to a planet, then lets the planet sweep up the dust and gas it can now reach
void merge_into_planet(planet *the_planet, long double a, long double e, long double dust_mass, long double gas_mass, long double stell_luminosity_ratio, long double body_inner_bound, long double body_outer_bound)
{
  long double new_dust = 0;
  long double new_gas = 0;
  long double mass = dust_mass + gas_mass;
  
  merge_orbits(a, e, mass, the_planet->getA(), the_planet->getE(), the_planet->getMass());
  mass += the_planet->getMass();
  long double crit_mass = critical_limit(a, e, stell_luminosity_ratio);
  accrete_dust(mass, new_dust, new_gas, a, e, crit_mass, body_inner_bound, body_outer_bound);
  
  remove_planet(the_planet);
  the_planet->setA(a);
  the_planet->setE(e);
  the_planet->setDustMass(the_planet->getDustMass() + dust_mass + new_dust);
  the_planet->setGasMass(the_planet->getGasMass() + gas_mass + new_gas);
  if (mass >= crit_mass && the_planet->getGasMass() > 0.0)
  {
    the_planet->setGasGiant(true);
  }
  insert_planet(the_planet);
}

// A merged planet has a new orbit and a longer reach, so it can collide with its neighbors in turn
void merge_colliding_neighbors(planet *the_planet, long double stell_luminosity_ratio, long double body_inner_bound, long double body_outer_bound)
{
  planet *node = planet_head;
  while (node != NULL)
  {
    if (node == the_planet || !bodies_collide(the_planet->getA(), the_planet->getE(), the_planet->getMass(), node->getA(), node->getE(), node->getMass()))
    {
      node = node->next_planet;
    }
    else if (is_predefined_planet(node))
    {
      // Known planets keep their mass and orbit, so what hits them is lost
      remove_planet(the_planet);
      delete the_planet;
      return;
    }
    else
    {
      remove_planet(node);
      if (node->first_moon != NULL)
      {
	planet *last_moon = node->first_moon;
	while (last_moon->next_planet != NULL)
	{
	  last_moon = last_moon->next_planet;
	}
	last_moon->next_planet = the_planet->first_moon;
	the_planet->first_moon = node->first_moon;
	node->first_moon = NULL;
      }
      merge_into_planet(the_planet, node->getA(), node->getE(), node->getDustMass(), node->getGasMass(), stell_luminosity_ratio, body_inner_bound, body_outer_bound);
      delete node;
      node = planet_head;
    }
  }
}

void coalesce_planetesimals(long double a, long double e, long double mass, long double crit_mass, long double dust_mass, long double gas_mass, long double stell_luminosity_ratio, long double body_inner_bound, long double body_outer_bound, bool do_moons, bool is_seed)
{
  planet *the_planet;
  bool finished;
  
  do_moons = (flags_arg_clone & fDoMoons) != 0;
  
  finished = false;
  
  int count;
  
  // First we try to find an existing planet with an over-lapping orbit.
  // Known planets go in first, and never collide with each other.
  for (the_planet = planet_head, count = 1; the_planet != NULL && !is_seed; the_planet = the_planet->next_planet, count++)
  {
    //cout << "test2" << count << endl;
    if (bodies_collide(a, e, mass, the_planet->getA(), the_planet->getE(), the_planet->getMass()))
    {
      if (do_moons || is_predefined_planet(the_planet))
      {
	long double existing_mass = 0;
	
	if (the_planet->first_moon != NULL)
	{
	  planet *m;
	  for (m = the_planet->first_moon; m != NULL; m = m->next_planet)
	  {
	    existing_mass += m->getMass();
	  }
	}
	
	if (mass < crit_mass)
	{
	  if (((mass * SUN_MASS_IN_EARTH_MASSES) < 2.5 && (mass * SUN_MASS_IN_EARTH_MASSES) > .0001 && existing_mass < (the_planet->getMass() * 0.05) ) || is_predefined_planet(the_planet))
	  {
	    planet *the_moon;
	    the_moon = new planet();
	    
	    the_moon->setDustMass(dust_mass);
	    the_moon->setGasMass(gas_mass);
	    
	    if (the_moon->getMass() > the_planet->getMass())
	    {
	      long double temp_dust = the_planet->getDustMass();
	      long double temp_gas = the_planet->getGasMass();
	      
	      the_planet->setDustMass(the_moon->getDustMass());
	      the_planet->setGasMass(the_moon->getGasMass());
	      
	      the_moon->setDustMass(temp_dust);
	      the_moon->setGasMass(temp_gas);
	    }
	    
	    if (the_planet->first_moon == NULL)
	    {
	      the_planet->first_moon = the_moon;
	    }
	    else
	    {
	      the_moon->next_planet = the_planet->first_moon;
	      the_planet->first_moon = the_moon;
	    }
	    //the_planet->addMoon(the_moon);
	    
	    finished = true;
	    
	    if (flag_verbose & 0x0100)
	    {
	      cerr << "Moon Captured... " << toString(the_planet->getA()) << " AU (" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM) <- " << toString(mass * SUN_MASS_IN_EARTH_MASSES) << " EM" << endl;
	    }
	  }
	  else
	  {
	    if (flag_verbose & 0x0100)
	    {
	      string big_moons_message;
	      if (existing_mass < (the_planet->getMass() * 0.05))
	      {
		big_moons_message = "";
	      }
	      else
	      {
		big_moons_message = " (big moons)";
	      }
	      
	      string moon_size_message;
	      if ((mass * SUN_MASS_IN_EARTH_MASSES) >= 2.5)
	      {
		moon_size_message = ", too big";
	      }
	      else if ((mass * SUN_MASS_IN_EARTH_MASSES) <= .0001)
	      {
		moon_size_message = ", too small";
	      }
	      else
	      {
		moon_size_message = "";
	      }
	      cerr << "Moon Escapes... " << toString(the_planet->getA()) << " AU (" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM)" << big_moons_message << " " << toString(mass * SUN_MASS_IN_EARTH_MASSES) << " EM" << moon_size_message << endl;
	    }
	  }
	}
      }
      
      if (!finished && !is_predefined_planet(the_planet))
      {
	if (flag_verbose & 0x0100)
	{
	  cerr << "Collision between two planetesimals! " << toString(the_planet->getA()) << " AU (" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM) + " << toString(a) << " AU (" << toString(mass * SUN_MASS_IN_EARTH_MASSES) << " EM = " << toString(dust_mass * SUN_MASS_IN_EARTH_MASSES) << " EMd + " << toString(gas_mass * SUN_MASS_IN_EARTH_MASSES) << " EMg [" << toString(crit_mass * SUN_MASS_IN_EARTH_MASSES) << " EM])" << endl;
	}
	
	merge_into_planet(the_planet, a, e, dust_mass, gas_mass, stell_luminosity_ratio, body_inner_bound, body_outer_bound);
	merge_colliding_neighbors(the_planet, stell_luminosity_ratio, body_inner_bound, body_outer_bound);
      }
      
      finished = true;
      break;
    }
  }
  
  if (!finished) // Planetesimals didn't collide. Make it a planet.
  {
    the_planet = new planet();
    
    the_planet->setA(a);
    the_planet->setE(e);
    the_planet->setDustMass(dust_mass);
    the_planet->setGasMass(gas_mass);
    the_planet->first_moon = seed_moons;
    the_planet->first_moon_backup = seed_moons;
    if (is_seed)
    {
      the_planet->setKnownName(seed_letter, seed_name);
    }
    // Known planets are made without gas mass, so for those only the total counts
    if (mass >= crit_mass && (is_seed || the_planet->getGasMass() > 0.0))
    {
      the_planet->setGasGiant(true);
    }
    else
    {
      the_planet->setGasGiant(false);
    }
    
    insert_planet(the_planet);
  }
  // The start of the list changes when a planet forms or moves inside the innermost one,
  // so keep this up to date or free_generations() will miss every planet before the old start.
  hist_head->planets = planet_head;
}

// The known planets around two stars are mostly larger than Neptune, and orbit just outside the
// smallest stable orbit, where they can't have formed. They probably came from farther out, and
// stopped at the edge of the gap that the stars keep clear (Coleman et al. 2023, arXiv 2303.09899).
// Moving the innermost planet that has gas gives close pairs about as many planets of 4 to 10 Earth
// radii as Armstrong et al. 2014 (arXiv 1404.5617) found.
void migrate_to_binary(sun &the_sun, long double ecc_coef)
{
  long double nearest = the_sun.getMinStableDistance();
  long double a = nearest * random_number(CB_MIGRANT_NEAREST, CB_MIGRANT_FARTHEST);
  long double e = random_eccentricity(ecc_coef);
  planet *the_planet = planet_head;
  
  while (the_planet != NULL)
  {
    // The disk's gas is what moves a planet, so it must have formed before the gas was gone
    if (the_planet->getGasMass() > 0 && (the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) <= CB_MIGRANT_MOST_MASS)
    {
      break;
    }
    the_planet = the_planet->next_planet;
  }
  if (the_planet == NULL || the_planet->getA() <= a)
  {
    return;
  }
  if (calcPerihelion(a, e) < nearest)
  {
    e = 1.0 - (nearest / a);
  }
  
  // It takes the place of the worlds that it would hit there
  planet *node = planet_head;
  while (node != NULL)
  {
    planet *next = node->next_planet;
    if (node != the_planet && bodies_collide(a, e, the_planet->getMass(), node->getA(), node->getE(), node->getMass()))
    {
      remove_planet(node);
      delete node;
    }
    node = next;
  }
  remove_planet(the_planet);
  the_planet->setFormedA(the_planet->getA());
  the_planet->setA(a);
  the_planet->setE(e);
  insert_planet(the_planet);
  hist_head->planets = planet_head;
}

planet* dist_planetary_masses(sun &the_sun, long double inner_dust, long double outer_dust, long double outer_planet_limit, long double dust_density_coeff, long double ecc_coef, long double nearest_planet_factor, planet* seed_system, bool do_moons)
{
  long double stell_mass_ratio = 0;
  long double stell_luminosity_ratio = 0;
  long double a; 
  long double e; 
  long double total_mass;
  long double dust_mass;
  long double gas_mass;
  long double crit_mass; 
  long double planet_inner_bound; 
  long double planet_outer_bound;
  long double temp;
  
  do_moons = (flags_arg_clone & fDoMoons) != 0;
  planet *seeds = seed_system;
  //planet *seed_moons = NULL;
  planet *moon = NULL;
  planet *temp_moons = NULL;
  planet *new_moon = NULL;
  planet *prev_moon = NULL;
  bool is_seed = false;
  int i = 0;
  
  if (!the_sun.getIsCircumbinary())
  {
    stell_mass_ratio = the_sun.getMass();
    stell_luminosity_ratio = the_sun.getLuminosity();
    planet_inner_bound = nearest_planet(stell_mass_ratio, nearest_planet_factor);
  }
  else
  {
    stell_mass_ratio = the_sun.getCombinedMass();
    stell_luminosity_ratio = the_sun.getCombinedLuminosity();
    planet_inner_bound = nearest_forming_planet(the_sun);
    // The stars keep the middle of the disk clear
    inner_dust = max(inner_dust, the_sun.getMinStableDistance());
  }
  
  start_disk(the_sun, stell_mass_ratio);
  set_initial_conditions(inner_dust, outer_dust);
  
  // The disk went away before planets could form. See keeps_disk() in companions.cpp.
  if (the_sun.getWidePair().disk_lost)
  {
    dust_left = false;
  }
  
  if (the_sun.getIsCircumbinary())
  {
    planet_outer_bound = farthest_planet(stell_mass_ratio);
  }
  else if (is_close(outer_planet_limit, (long double)0) || outer_planet_limit <= (long double)0.0 || outer_planet_limit <= planet_inner_bound)
  {
    planet_outer_bound = farthest_planet(stell_mass_ratio);
  }
  else
  {
    // A companion that is very far away doesn't let planets form farther out than around a single star
    planet_outer_bound = min(outer_planet_limit, farthest_planet(stell_mass_ratio));
  }
  
  if (max_distance_arg < planet_outer_bound && !is_close(max_distance_arg, (long double)0))
  {
    planet_outer_bound = max_distance_arg;
  }
  
  if (planet_outer_bound <= planet_inner_bound)
  {
    planet_outer_bound = farthest_planet(stell_mass_ratio);
    if (planet_outer_bound <= planet_inner_bound)
    {
      // Only for a star from a catalog with an impossible companion; stargen() refuses the others
      planet_outer_bound = planet_inner_bound * 1.5;
    }
  }
  
  //cout << planet_inner_bound << " " << planet_outer_bound << endl;
  
  while (dust_left)
  {
    if (seeds != NULL)
    {
      a = seeds->getA();
      e = seeds->getE();
      dust_mass = seeds->getDustMass();
      gas_mass = seeds->getGasMass();
      total_mass = seeds->getMass();
      if (seeds->first_moon != NULL && do_moons)
      {
	prev_moon = NULL;
	temp_moons = new planet;
	seed_moons = temp_moons;
	for (moon = seeds->first_moon; moon != NULL; moon = moon->next_planet, temp_moons = temp_moons->next_planet)
	{
	  if (temp_moons == NULL)
	  {
	    temp_moons = new planet;
	  }
	  temp_moons->setKnownName(moon->getKnownLetter(), moon->getProperName());
	  temp_moons->setKnownMoonOrbit(moon->getKnownMoonA(), moon->getKnownMoonE());
	  if (flag_verbose &0x0100)
	  {
	    cerr << "Injecting Moon... " << toString(a) << " AU (" << toString(total_mass * SUN_MASS_IN_EARTH_MASSES) << " EM) <- " << toString(temp_moons->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM" << endl;
	  }
	  temp_moons->setDustMass(moon->getDustMass());
	  temp_moons->setGasMass(moon->getGasMass());
	  if (prev_moon != NULL)
	  {
	    prev_moon->next_planet = temp_moons;
	    prev_moon->reconnect_to = temp_moons;
	  }
	  prev_moon = temp_moons;
	}
      }
      else
      {
	seed_moons = NULL;
      }
      seed_letter = seeds->getKnownLetter();
      seed_name = seeds->getProperName();
      seeds = seeds->next_planet;
      is_seed = true;
    }
    else
    {
      a = random_number(planet_inner_bound, planet_outer_bound);
      e = random_eccentricity(ecc_coef);
      i = 0;
      while (calcPerihelion(a, e) < planet_inner_bound)
      {
	if (i > 1000)
	{
	  break;
	}
	a = random_number(planet_inner_bound, planet_outer_bound);
	e = random_eccentricity(ecc_coef);
	i++;
      }
      total_mass = PROTOPLANET_MASS;
      dust_mass = 0;
      gas_mass = 0;
      is_seed = false;
      seed_moons = NULL;
    }
    
    if (flag_verbose & 0x0200)
    {
      cerr << "Checking " << toString(a) << " AU." << endl;
    }
    if (dust_available(inner_effect_limit(a, e, total_mass), outer_effect_limit(a, e, total_mass)))
    {
      if (flag_verbose & 0x0100)
      {
	cerr << "Injecting protoplanet at " << toString(a) << " AU." << endl;
      }
      
      dust_density = disk_mass * disk_metals * dust_density_coeff * sqrt(stell_mass_ratio) * exp(-ALPHA * pow(a, 1.0 / N));
      crit_mass = critical_limit(a, e, stell_luminosity_ratio);
      if (total_mass == PROTOPLANET_MASS && is_seed == false)
      {
	//cout << "test1" << endl;
	//cout << total_mass << " " << dust_mass << " " << gas_mass << " " << a << " " << e << " " << crit_mass << " " << planet_inner_bound << " " << planet_outer_bound << endl;
	accrete_dust(total_mass, dust_mass, gas_mass, a, e, crit_mass, planet_inner_bound, planet_outer_bound);
	//cout << "test2" << endl;
	dust_mass += PROTOPLANET_MASS;
      }
      
      if (total_mass > PROTOPLANET_MASS)
      {
	if (allow_planet_migration && is_seed == false)
	{
	  long double min_distance = 0.0;
	  if (the_sun.getIsCircumbinary())
	  {
	    min_distance = planet_inner_bound;
	    if (gas_mass > 0)
	    {
	      min_distance = the_sun.getMinStableDistance();
	    }
	  }
	  else if (nearest_planet_factor != 0.3)
	  {
	    min_distance = planet_inner_bound;
	  }
	  else
	  {
	    min_distance = 0.015;
	  }
	  long double new_a = 0;
	  long double new_e = 0;
	  new_a = random_number(min_distance, a);
	  new_e = random_eccentricity(ecc_coef);
	  i = 0;
	  while (calcPerihelion(new_a, new_e) < min_distance)
	  {
	    if (i > 1000)
	    {
	      break;
	    }
	    new_a = random_number(min_distance, a);
	    new_e = random_eccentricity(ecc_coef);
	    i++;
	  }
	  if (total_mass >= ((0.7 * JUPITER_MASS) / SUN_MASS_IN_EARTH_MASSES))
	  {
	    if (((1 + rand()) % 14) == 0 && min_distance < 0.2)
	    {
	      new_a = random_number(min_distance, 0.2);
	      new_e = random_eccentricity(ecc_coef);
	      i = 0;
	      while (calcPerihelion(new_a, new_e) < min_distance)
	      {
		if (i > 1000)
		{
		  break;
		}
		new_a = random_number(min_distance, 0.2);
		new_e = random_eccentricity(ecc_coef);
		i++;
	      }
	    }
	    if (((1 + rand()) % 10) == 0 && calcPerihelion(new_a, 0.1) > min_distance)
	    {
	      while (new_e < 0.1)
	      {
		new_e = random_eccentricity(0.25);
		i = 0;
		while (calcPerihelion(new_a, new_e) < min_distance)
		{
		  if (i > 1000)
		  {
		    break;
		  }
		  new_a = random_number(min_distance, a);
		  new_e = random_eccentricity(ecc_coef);
		  i++;
		}
	      }
	    }
	  }
	  else if (total_mass >= (2.0 / SUN_MASS_IN_EARTH_MASSES) && total_mass <= (10.0 / SUN_MASS_IN_EARTH_MASSES) && a >= (4.0 * sqrt(stell_luminosity_ratio)) && (dust_mass / total_mass) >= 0.75)
	  {
	    if (((1 + rand()) % 4) == 0)
	    {
	      new_a = random_number(min_distance, a / 2.0);
	      new_e = random_eccentricity(ecc_coef);
	      int i = 0;
	      while (calcPerihelion(new_a, new_e) < planet_inner_bound)
	      {
		if (i > 1000)
		{
		  break;
		}
		new_a = random_number(min_distance, a / 2.0);
		new_e = random_eccentricity(ecc_coef);
		i++;
	      }
	    }
	  }
	  a = new_a;
	  e = new_e;
	  if (flag_verbose & 0x0200)
	  {
	    cerr << "Planet migrated to " << toString(a) << " AU with eccentricity of " << toString(e) << endl;
	  }
	}
	//cout << "test 1" << endl;
	coalesce_planetesimals(a,e,total_mass,crit_mass, dust_mass, gas_mass, stell_luminosity_ratio, planet_inner_bound,planet_outer_bound, do_moons, is_seed);
	//cout << "test 2" << endl;
      }
      else if (flag_verbose & 0x0100)
      {
	cerr << ".. failed due to large neighbor." << endl;
      }
    }
    else if (flag_verbose & 0x0200)
    {
      cerr << ".. failed." << endl;
    }
    
    if (is_seed)
    {
      temp = total_mass / (1.0 + total_mass);
      reduced_mass = pow(temp,  1.0 / 4.0);
      r_inner = inner_effect_limit(a, e, reduced_mass);
      r_outer = outer_effect_limit(a, e, reduced_mass);
      crit_mass = critical_limit(a, e, stell_luminosity_ratio);
      if (planet_inner_bound > a)
      {
	planet_inner_bound = a;
      }
      update_dust_lanes(r_inner, r_outer, total_mass, crit_mass, planet_inner_bound, planet_outer_bound);
    }
   // cout << "test 3" << endl;
  }
  if (the_sun.getIsCircumbinary() && !allow_planet_migration && seed_system == NULL)
  {
    migrate_to_binary(the_sun, ecc_coef);
  }
  return planet_head;
}

void free_dust(dust* head)
{
  dust *node;
  dust *next = NULL;
  
  for (node = head; node != NULL; node = next)
  {
    next = node->next_band;
    delete node;
    //cout << "Deleted Dust" << endl;
  }
}

void free_planet(planet* head)
{
  planet *node;
  planet *next = NULL;
  
  for (node = head; node != NULL; node = next)
  {
    next = node->next_planet;
    delete node;
    //cout << "Deleted World" << endl;
  }
}

void free_generations()
{
  gen *node;
  gen *next = NULL;
  
  for (node = hist_head; node != NULL; node = next)
  {
    next = node->next;
    
    if (node->dusts != NULL)
    {
      free_dust(node->dusts);
    }
    
    if (node->planets != NULL)
    {
      free_planet(node->planets);
    }

    delete node;
    //cout << "Deleted Generation" << endl;
  }
  
  hist_head = NULL;
  planet_head = NULL;
  dust_head = NULL;
}

bool is_predified_planet_helper(planet *the_planet, planet *predined_planet)
{
  //if (the_planet->getA() == predined_planet->getA() && the_planet->getE() == predined_planet->getE())
  if (is_close(the_planet->getA(), predined_planet->getA()) && is_close(the_planet->getE(), predined_planet->getE()))
  {
    return true;
  }
  return false;
}

bool is_predefined_planet(planet *the_planet)
{
  if (is_in_eriEps(the_planet))
  {
    return true;
  }
  else if (is_in_UMa47(the_planet))
  {
    return true;
  }
  else if (is_in_horIot(the_planet))
  {
    return true;
  }
  else if (is_in_xiumab(the_planet))
  {
    return true;
  }
  else if (is_in_51peg(the_planet))
  {
    return true;
  }
  else if (is_in_55can(the_planet))
  {
    return true;
  }
  else if (is_in_UPSAndA(the_planet))
  {
    return true;
  }
  else if (is_in_hd10180(the_planet))
  {
    return true;
  }
  else if (is_in_gliese581(the_planet))
  {
    return true;
  }
  else if (is_in_hd10647(the_planet))
  {
    return true;
  }
  else if (is_in_83leoB(the_planet))
  {
    return true;
  }
  else if (is_in_muari(the_planet))
  {
    return true;
  }
  else if (is_in_hd28185(the_planet))
  {
    return true;
  }
  else if (is_in_hd40307(the_planet))
  {
    return true;
  }
  else if (is_in_kepler22(the_planet))
  {
    return true;
  }
  else if (is_in_taucet(the_planet))
  {
    return true;
  }
  else if (is_in_alfcentb(the_planet))
  {
    return true;
  }
  else if (is_in_EPSEri(the_planet))
  {
    return true;
  }
  else if (is_cyteen(the_planet))
  {
    return true;
  }
  else if (is_in_GL849(the_planet))
  {
    return true;
  }
  else if (is_in_ILAqr(the_planet))
  {
    return true;
  }
  else if (is_in_HD20794(the_planet))
  {
    return true;
  }
  else if (is_in_BETHyi(the_planet))
  {
    return true;
  }
  else if (is_in_hd208527(the_planet))
  {
    return true;
  }
  else if (is_in_kepler11(the_planet))
  {
    return true;
  }
  else if (is_in_bajor(the_planet))
  {
    return true;
  }
  else if (is_in_gliese667C(the_planet))
  {
    return true;
  }
  else if (is_in_kepler283(the_planet))
  {
    return true;
  }
  else if (is_in_kepler62(the_planet))
  {
    return true;
  }
  else if (is_in_kepler296(the_planet))
  {
    return true;
  }
  else if (is_in_gliese180(the_planet))
  {
    return true;
  }
  else if (is_in_gliese163(the_planet))
  {
    return true;
  }
  else if (is_in_kepler61(the_planet))
  {
    return true;
  }
  else if (is_in_gliese422(the_planet))
  {
    return true;
  }
  else if (is_in_kepler298(the_planet))
  {
    return true;
  }
  else if (is_in_kepler174(the_planet))
  {
    return true;
  }
  else if (is_in_kepler186(the_planet))
  {
    return true;
  }
  else if (is_in_gliese682(the_planet))
  {
    return true;
  }
  else if (is_in_hd38529(the_planet))
  {
    return true;
  }
  else if (is_in_hd202206(the_planet))
  {
    return true;
  }
  else if (is_in_hd8673(the_planet))
  {
    return true;
  }
  else if (is_in_hd22781(the_planet))
  {
    return true;
  }
  else if (is_in_hd217786(the_planet))
  {
    return true;
  }
  else if (is_in_hd106270(the_planet))
  {
    return true;
  }
  else if (is_in_hd38801(the_planet))
  {
    return true;
  }
  else if (is_in_hd39091(the_planet))
  {
    return true;
  }
  else if (is_in_hd141937(the_planet))
  {
    return true;
  }
  else if (is_in_hd33564(the_planet))
  {
    return true;
  }
  else if (is_in_hd23596(the_planet))
  {
    return true;
  }
  else if (is_in_hd222582(the_planet))
  {
    return true;
  }
  else if (is_in_hd86264(the_planet))
  {
    return true;
  }
  else if (is_in_hd196067(the_planet))
  {
    return true;
  }
  else if (is_in_hd10697(the_planet))
  {
    return true;
  }
  else if (is_in_hd132406(the_planet))
  {
    return true;
  }
  else if (is_in_hd13908(the_planet))
  {
    return true;
  }
  else if (is_in_hd2039(the_planet))
  {
    return true;
  }
  else if (is_in_hd82943(the_planet))
  {
    return true;
  }
  else if (is_in_moa2011blg293l(the_planet))
  {
    return true;
  }
  else if (is_in_hd213240(the_planet))
  {
    return true;
  }
  return false;
}

bool is_in_eriEps(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, eriEpsI))
  {
    return true;
  }
  return false;
}

bool is_in_UMa47(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, UMa47III))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, UMa47II))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, UMa47I))
  {
    return true;
  }
  return false;
}

bool is_in_horIot(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, horIotI))
  {
    return true;
  }
  return false;
}

bool is_in_xiumab(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, xiumabb))
  {
    return true;
  }
  return false;
}

bool is_in_51peg(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, Bellerophon))
  {
    return true;
  }
  return false;
}

bool is_in_55can(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, can55d))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, can55f))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, can55c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, can55b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, can55e))
  {
    return true;
  }
  return false;
}

bool is_in_UPSAndA(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, UPSAndAe))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, UPSAndAd))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, UPSAndAc))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, UPSAndAb))
  {
    return true;
  }
  return false;
}

bool is_in_hd10180(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd10180h))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd10180g))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd10180f))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd10180j))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd10180e))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd10180d))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd10180i))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd10180c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd10180b))
  {
    return true;
  }
  return false;
}

bool is_in_gliese581(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, gliese581f))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese581d))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese581g))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese581c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese581b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese581e))
  {
    return true;
  }
  return false;
}

bool is_in_hd10647(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd10647b))
  {
    return true;
  }
  return false;
}

bool is_in_83leoB(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, leo83Bb))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, leo83Ba))
  {
    return true;
  }
  return false;
}

bool is_in_muari(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, muarie))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, muarib))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, muarid))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, muaric))
  {
    return true;
  }
  return false;
}

bool is_in_hd28185(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd28185b))
  {
    return true;
  }
  return false;
}

bool is_in_hd40307(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd40307g))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd40307f))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd40307e))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd40307d))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd40307c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd40307b))
  {
    return true;
  }
  return false;
}

bool is_in_kepler22(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, kepler22b))
  {
    return true;
  }
  return false;
}

bool is_in_taucet(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, taucetf))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, taucete))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, taucetd))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, taucetc))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, taucetb))
  {
    return true;
  }
  return false;
}

bool is_in_alfcentb(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, alfcentbb))
  {
    return true;
  }
  return false;
}

bool is_in_EPSEri(planet* the_planet)
{
  if (is_predified_planet_helper(the_planet, EPSEric))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, EPSErib))
  {
    return true;
  }
  return false;
}

bool is_cyteen(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, cyteen))
  {
    return true;
  }
  return false;
}

bool is_in_GL849(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, GL849b))
  {
    return true;
  }
  return false;
}

bool is_in_ILAqr(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, ILAqrb))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, ILAqrc))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, ILAqrd))
  {
    return true;
  }
  return false;
}

bool is_in_HD20794(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, HD20794d))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, HD20794c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, HD20794b))
  {
    return true;
  }
  return false;
}

bool is_in_BETHyi(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, BETHyib))
  {
    return true;
  }
  return false;
}

bool is_in_hd208527(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd208527b))
  {
    return true;
  }
  return false;
}

bool is_in_kepler11(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, kepler11g))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler11f))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler11e))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler11d))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler11c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler11b))
  {
    return true;
  }
  return false;
}

bool is_in_bajor(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, bajorI))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorII))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorIII))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorIV))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorV))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorVI))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorVII))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorVIII))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorIX))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorX))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorXI))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorXII))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorXIII))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, bajorXIV))
  {
    return true;
  }
  return false;
}

bool is_in_gliese667C(planet* the_planet)
{
  if (is_predified_planet_helper(the_planet, gliese667Cb))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese667Cc))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese667Cd))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese667Ce))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese667Cf))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese667Cg))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese667Ch))
  {
    return true;
  }
  return false;
}

bool is_in_kepler283(planet* the_planet)
{
  if (is_predified_planet_helper(the_planet, kepler283b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler283c))
  {
    return true;
  }
  return false;
}

bool is_in_kepler62(planet* the_planet)
{
  if (is_predified_planet_helper(the_planet, kepler62b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler62c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler62d))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler62e))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler62f))
  {
    return true;
  }
  return false;
}

bool is_in_kepler296(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, kepler296b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler296c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler296d))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler296e))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler296f))
  {
    return true;
  }
  return false;
}

bool is_in_gliese180(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, gliese180b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese180c))
  {
    return true;
  }
  return false;
}

bool is_in_gliese163(planet* the_planet)
{
  if (is_predified_planet_helper(the_planet, gliese163b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese163c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese163d))
  {
    return true;
  }
  return false;
}

bool is_in_kepler61(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, kepler61b))
  {
    return true;
  }
  return false;
}

bool is_in_gliese422(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, gliese422b))
  {
    return true;
  }
  return false;
}

bool is_in_kepler298(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, kepler298b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler298c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler298d))
  {
    return true;
  }
  return false;
}

bool is_in_kepler174(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, kepler174b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler174c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler174d))
  {
    return true;
  }
  return false;
}

bool is_in_kepler186(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, kepler186b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler186c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler186d))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler186e))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, kepler186f))
  {
    return true;
  }
  return false;
}

bool is_in_gliese682(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, gliese682b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, gliese682c))
  {
    return true;
  }
  return false;
}

bool is_in_hd38529(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd38529b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd38529c))
  {
    return true;
  }
  return false;
}

bool is_in_hd202206(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd202206b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd202206c))
  {
    return true;
  }
  return false;
}

bool is_in_hd8673(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd8673b))
  {
    return true;
  }
  return false;
}

bool is_in_hd22781(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd22781b))
  {
    return true;
  }
  return false;
}

bool is_in_hd217786(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd217786b))
  {
    return true;
  }
  return false;
}

bool is_in_hd106270(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd106270b))
  {
    return true;
  }
  return false;
}

bool is_in_hd38801(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd38801b))
  {
    return true;
  }
  return false;
}

bool is_in_hd39091(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd39091b))
  {
    return true;
  }
  return false;
}

bool is_in_hd141937(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd141937b))
  {
    return true;
  }
  return false;
}

bool is_in_hd33564(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd33564b))
  {
    return true;
  }
  return false;
}

bool is_in_hd23596(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd23596b))
  {
    return true;
  }
  return false;
}

bool is_in_hd222582(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd222582b))
  {
    return true;
  }
  return false;
}

bool is_in_hd86264(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd86264b))
  {
    return true;
  }
  return false;
}

bool is_in_hd196067(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd196067b))
  {
    return true;
  }
  return false;
}

bool is_in_hd10697(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd10697b))
  {
    return true;
  }
  return false;
}

bool is_in_hd132406(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd132406b))
  {
    return true;
  }
  return false;
}

bool is_in_hd13908(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd13908b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd13908c))
  {
    return true;
  }
  return false;
}

bool is_in_hd2039(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd2039b))
  {
    return true;
  }
  return false;
}

bool is_in_hd82943(planet* the_planet)
{
  if (is_predified_planet_helper(the_planet, hd82943b))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd82943c))
  {
    return true;
  }
  else if (is_predified_planet_helper(the_planet, hd82943d))
  {
    return true;
  }
  return false;
}

bool is_in_moa2011blg293l(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, moa2011blg293lb))
  {
    return true;
  }
  return false;
}

bool is_in_hd213240(planet *the_planet)
{
  if (is_predified_planet_helper(the_planet, hd213240b))
  {
    return true;
  }
  return false;
}

long double calcPerihelion(long double a, long double e)
{
  return a * (1.0 - e);
}