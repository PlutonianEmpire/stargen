#ifndef COMETS_H
#define COMETS_H

#include <fstream>
#include <string>
#include <vector>
#include "structs.h"

using namespace std;

#define DEFAULT_COMETS	10	/* comets of each star */
#define MOST_COMETS	1000

extern bool do_comets;		// true with the -comets option
extern int comets_arg;		// comets of each star

enum comet_kind { cometShort, cometHalley, cometLong, cometInterstellar };

struct comet_color
{
  string name;
  long double red;		// as sRGB, from 0 to 1
  long double green;
  long double blue;
};

struct comet
{
  comet_kind kind;
  string name;			// such as "1P" or "C/2031 A1", without the star
  long double q;		// perihelion distance, AU
  long double e;		// above 1 for a comet that never comes back
  long double inclination;	// degrees, like all the angles
  long double ascending_node;
  long double arg_of_pericenter;
  long double perihelion_date;	// Julian day
  long double diameter;		// km
  long double density;		// g/cc
  long double albedo;		// geometric
  long double day;		// hours
  bool gas_wins;		// the gas tail is easier to see than the dust tail
  bool other_tail_seen;		// the other tail can be seen too
  bool no_dust;
  bool has_sodium;		// colors the dust tail
  comet_color dust;
  comet_color gas;
  comet_color head;
};

struct comet_family
{
  vector<comet> comets;
  string steering_planet;	// the planet that keeps the short-period comets close to the star, or empty
  bool known;			// the real comets of the Solar System
  comet_family() : known(false) {}
};

void clear_comets();
// generate_belts() has to come first, because short-period comets come from the Kuiper belt
void generate_comets(planet *innermost_planet, sun &the_sun, bool made_disk, long double outer_planet_limit);
const comet_family &get_comets(planet *innermost_planet);

void html_comet_thumbnail(const comet_family &family, string letter, string url_path, string page, fstream &the_file);
void html_comet_overview(const comet_family &family, string letter, string url_path, fstream &the_file);
void html_describe_comets(const comet_family &family, sun &the_sun, string url_path, fstream &the_file);
void text_describe_comets(planet *innermost_planet);
void csv_describe_comets(fstream &the_file, planet *innermost_planet);
void celestia_describe_comets(planet *innermost_planet, string designation);

void spaceengine_describe_comets(planet *innermost_planet, string star_name);

#endif
