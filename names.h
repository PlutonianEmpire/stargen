#ifndef NAMES_H
#define	NAMES_H

#include "structs.h"

std::string planet_letters(int);
std::string roman_numeral(int);
std::string planet_designation(sun &, std::string);
void name_planets(planet *, sun &);
void put_moons_in_order(planet *);
void name_moons(planet *);
std::string world_title(planet *);
std::string celestia_name(planet *, sun &);
std::string celestia_star_name(sun &, std::string);
bool is_in_star_file(sun &);

#endif
