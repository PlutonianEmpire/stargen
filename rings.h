#ifndef RINGS_H
#define RINGS_H

#include <string>
#include "structs.h"

using namespace std;

extern bool do_rings;	// false with the -norings option

void generate_rings(planet *, sun &, int, bool);
bool has_rings(planet *);
string ring_description(planet *);
string ring_opacity(planet *);
string ring_parts(planet *);
string ring_picture(planet *);
string ring_texture(planet *);
long double ring_picture_scale(planet *, bool);
bool rings_are_exaggerated(planet *);

#endif
