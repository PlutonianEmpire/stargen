#ifndef BELTS_H
#define BELTS_H

#include <fstream>
#include <string>
#include <vector>
#include "structs.h"

using namespace std;

#define DEFAULT_BELT_BODIES	200	/* bodies per belt in the Celestia file */
#define MOST_BELT_BODIES	10000

extern bool do_belts;		// true with the -belts option
extern int belt_bodies_arg;	// bodies per belt in the Celestia file

enum belt_kind { beltAsteroid, beltKuiper };
enum belt_material { beltStony, beltCarbon, beltIcy };

// One of the largest bodies of a belt
struct belt_body
{
  int number;			// in its name, see generate_belts()
  belt_material material;
  long double diameter;		// km
  long double density;		// g/cc
  long double mass;		// Earth masses
  long double albedo;		// geometric
  long double a;		// AU
  long double e;
  long double inclination;	// degrees, like all the angles
  long double ascending_node;
  long double longitude_of_pericenter;
  long double mean_longitude;
  long double period;		// years
  long double day;		// hours
  long double axis_inclination;
  long double axis_node;
};

// A dwarf planet or large asteroid in a belt that is listed as a planet
struct belt_member
{
  string anchor;		// on the web page
  string name;
};

struct belt
{
  int number;			// in the system, from the star outward
  belt_kind kind;
  bool known;			// a belt of the Solar System
  long double inner;		// AU
  long double outer;
  long double nearest;		// nothing in the belt comes closer to the star than this (AU)
  long double farthest;		// or goes farther out than this
  long double mass;		// Earth masses, with the dwarf planets that are listed as planets
  long double tilt;		// root mean square inclination, in degrees
  long double bodies_100km;	// number of bodies larger than 100 km
  long double gap_planet_a;	// distance of the giant that makes gaps in the belt (AU), or 0
  long double gap_planet_mass;	// solar masses
  vector<belt_member> members;
  vector<belt_body> bodies;	// from large to small
};

void clear_belts();
void generate_belts(planet *innermost_planet, sun &the_sun, bool made_disk, long double outer_planet_limit);
const vector<belt> &get_belts(planet *innermost_planet);
long double kuiper_belt_mass(planet *innermost_planet, long double outside);
long double star_mass(sun &the_sun);	// both stars, if the planets go around both
long double belt_middle(const belt &a_belt);
string belt_name(const belt &a_belt);
string belt_composition(const belt &a_belt, sun &the_sun);
string belt_material_name(belt_material material);
string belt_body_name(const belt &a_belt, const belt_body &body, sun &the_sun);
bool is_dwarf_planet(const belt_body &body);

void html_belt_thumbnail(const belt &a_belt, string url_path, string page, fstream &the_file);
void html_belt_overview(const belt &a_belt, string url_path, fstream &the_file);
void html_describe_belt(const belt &a_belt, sun &the_sun, string url_path, fstream &the_file);
void text_describe_belts(planet *innermost_planet);
void csv_describe_belts(fstream &the_file, planet *innermost_planet);
void celestia_describe_belts(planet *innermost_planet, string designation);

void spaceengine_describe_belts(planet *innermost_planet, string star_name);

#endif
