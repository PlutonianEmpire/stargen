#ifndef SPACEENGINE_H
#define SPACEENGINE_H

#include <string>
#include <vector>
#include "structs.h"

using namespace std;

#define GAUSS_CONSTANT	0.01720209895	/* gravity of the Sun, in AU^1.5 per day */

// One star of a system, with the planets around it
struct spaceengine_star
{
  sun the_sun;
  planet *planets = NULL;
};

struct spaceengine_system
{
  long seed = 0;
  bool real_star = false;	// SpaceEngine has its own stars for this system, so it only needs planets
  string world_suffix;		// for the names of the Solar System's worlds, which SpaceEngine already has
  string old_name;		// what the names of the stars and planets start with...
  string new_name;		// ...and what SpaceEngine gets instead. Empty if nothing changes.
  vector<spaceengine_star> stars;	// one, or both stars of a wide pair
};

// Where the files go that don't fit into stdout. Empty for the current folder, or what -p says
extern string spaceengine_folder;

// The planets catalog, for addons/catalogs/planets. The planets and large moons go to stdout, and the
// asteroids, comets and dwarf moons to files of their own.
void spaceengine_describe_system(spaceengine_system &system, bool do_gases, bool do_moons);
// The stars catalog, for addons/catalogs/stars. It says where the system is.
void spaceengine_describe_place(spaceengine_system &system);

// For the belts and comets, which are in files of their own
string spaceengine_name(string name);
void spaceengine_value(string name, long double value, int depth = 1, string comment = "");
void spaceengine_setting(string name, string value, int depth = 1);
void spaceengine_mass(long double earths);
void spaceengine_period(long double years);
void spaceengine_bare_body();
string spaceengine_color(long double red, long double green, long double blue);

#endif
