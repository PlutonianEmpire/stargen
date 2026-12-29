#ifndef COMPANIONS_H
#define COMPANIONS_H
#include <string>
#include "structs.h"

using namespace std;

// The other star of a wide pair, where each star has planets of its own
struct companion_star
{
  bool found = false;		// false if there is no companion that planets can be made for
  bool in_catalog = false;	// it has its own entry in the same catalog
  star the_star = star(1, 1, 5780, "G2V", 0, 0, 0, 0, 0, NULL, "", false, "");	// only means something if found is true
  string no_planets;		// why not, if StarGen knows the companion but can't make planets for it
};

// Finds the companion of a star from a catalog
companion_star find_companion(catalog &the_catalog, int sys_no);

// Makes the companion from the options -w, -j, -X and -N. What is missing comes from the main sequence.
companion_star custom_companion(long double mass, long double luminosity, long double eff_temp, string spec_type);

// The farthest stable orbit around the first star, for two stars with these masses and this orbit
long double farthest_stable_orbit(long double mass, long double companion_mass, long double distance, long double eccentricity);

// The share of stars with a companion at this distance (AU) that form planets, from 0 to 1
long double planet_chance(long double distance);

// Whether a star with a companion at this distance (AU) keeps its disk long enough to form planets. The same seed
// always gives the same answer, and no random numbers are used up.
bool keeps_disk(long double distance, long seed);

// The names of both stars of a custom pair: "Foo" gives "Foo A" and "Foo B"
void name_pair(string name, string &first, string &second);

// The letters that keep the planets of two stars apart on their page
void pair_letters(const string &first_name, const string &second_name, string &first, string &second);

// The seed for the companion's planets, so that they aren't those of the first star or of the next system
long companion_seed(long seed);

#endif
