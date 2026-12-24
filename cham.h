#ifndef CHAM_H
#define CHAM_H

#include <string>
#include "structs.h"

using namespace std;

// Is this command line option (without the "-") for one of the galaxies in cham.cpp, such as M31 or M31A:15?
bool is_cham_option(string option);

// Fills the catalog with the option's galaxy, and sets sys_no to the wanted star or to 0 for all of them.
// Returns false after printing what is wrong if there is no such galaxy or star.
bool load_cham_catalog(string option, catalog &the_catalog, int &sys_no);

// The type with a luminosity class worked out from the absolute visual magnitude, if it does not have one
string add_luminosity_class(string spec_type, long double abs_mag);

void cham_usage();

#endif
