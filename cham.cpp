#include <cctype>
#include <cmath>
#include <iostream>
#include "cham.h"
#include "cham_tables.h"
#include "const.h"
#include "enviro.h"
#include "planets.h"

using namespace std;

struct cham_catalog
{
  const char *option;
  const char *designation;
  const cham_star *stars;
  const int *total;
  const char *description;
};

static const cham_catalog cham_catalogs[] =
{
  {"M31",	"M31",			m31_stars,			&total_m31_stars,			"the Andromeda Galaxy (M31), brighter stars"},
  {"M31A",	"M31A",			m31a_stars,			&total_m31a_stars,			"nebula A of M31"},
  {"M31B",	"M31B",			m31b_stars,			&total_m31b_stars,			"nebula B of M31"},
  {"M31C",	"M31C",			m31c_stars,			&total_m31c_stars,			"nebula C of M31"},
  {"M31D",	"M31D",			m31d_stars,			&total_m31d_stars,			"nebula D of M31"},
  {"M31E",	"M31E",			m31e_stars,			&total_m31e_stars,			"nebula E of M31"},
  {"M31F",	"M31F",			m31f_stars,			&total_m31f_stars,			"nebula F of M31"},
  {"M31G",	"M31G",			m31g_stars,			&total_m31g_stars,			"nebula G of M31"},
  {"M33",	"M33",			m33_stars,			&total_m33_stars,			"the Triangulum Galaxy (M33)"},
  {"M81",	"M81",			m81_stars,			&total_m81_stars,			"Bode's Galaxy (M81)"},
  {"M81C",	"M81 Core",		m81_core_stars,			&total_m81_core_stars,			"the core of M81"},
  {"NGC300",	"NGC 300",		ngc300_stars,			&total_ngc300_stars,			"NGC 300"},
  {"NGC404",	"NGC 404",		ngc404_stars,			&total_ngc404_stars,			"NGC 404"},
  {"RU",	"Ring Universe",	ring_universe_inner_stars,	&total_ring_universe_inner_stars,	"the core and first ring of the Ring Universe"}
};

static const int total_cham_catalogs = sizeof(cham_catalogs) / sizeof(cham_catalog);

bool is_cham_option(string option)
{
  // M is also the option for moons
  return (option.length() > 1 && option[0] == 'M' && isdigit((unsigned char) option[1])) || option.compare(0, 3, "NGC") == 0 || option.compare(0, 2, "RU") == 0;
}

// The absolute visual magnitude of a main sequence star
static long double main_sequence_magnitude(string spec_type)
{
  long double type = main_sequence_type(spec_type);
  long double luminosity = interpolate_main_sequence(msType, type, msLuminosity);
  return SUN_BOLOMETRIC_MAG - (2.5 * log10(luminosity)) - interpolate_main_sequence(msType, type, msBolometricCorrection);
}

/*--------------------------------------------------------------------------*/
/* About half of Cham's stars have no luminosity class, and without one     */
/* StarGen would take giants for dwarfs. This follows the classes that the  */
/* IC 3094 table was given: II for stars brighter than magnitude -2 and III */
/* for the rest, except that fainter O and B stars are V. The IC 3094 stars */
/* are all brighter than magnitude 0. Here, other stars that are less than  */
/* a magnitude brighter than the main sequence are V too.                   */
/*--------------------------------------------------------------------------*/

string add_luminosity_class(string spec_type, long double abs_mag)
{
  if (spec_type.empty() || spec_type.find_first_of("IV") != string::npos || string("OBAFGKMCNRS").find(spec_type[0]) == string::npos)
  {
    return spec_type; // it has a class, or is a white dwarf, a subdwarf or a Wolf-Rayet star
  }
  if (spec_type.length() == 1)
  {
    spec_type.append("0");
  }
  switch (spec_type[0])
  {
    case 'O':
      return spec_type + (abs_mag < -4 ? "III" : "V");
    case 'B':
      return spec_type + (abs_mag < -0.5 ? "III" : "V");
  }
  if (abs_mag < -2)
  {
    return spec_type + "II";
  }
  if (is_main_sequence(spec_type) && abs_mag > main_sequence_magnitude(spec_type) - 1)
  {
    return spec_type + "V";
  }
  return spec_type + "III";
}

bool load_cham_catalog(string option, catalog &the_catalog, int &sys_no)
{
  size_t colon = option.find(':');
  string galaxy = option.substr(0, colon);
  string id = (colon == string::npos) ? "" : option.substr(colon + 1);
  
  for (int i = 0; i < total_cham_catalogs; i++)
  {
    const cham_catalog &data = cham_catalogs[i];
    if (galaxy != data.option)
    {
      continue;
    }
    
    sys_no = 0;
    catalog empty;
    the_catalog = empty;
    the_catalog.setArg(galaxy + ":");
    star sol(1.0, 1.00, 5780, "G2V", 0, 0, 0, 0, 0, mercury, "Sol", true, "The Solar System");
    the_catalog.addStar(sol, "0");
    for (int j = 0; j < *data.total; j++)
    {
      const cham_star &row = data.stars[j];
      star temp(abs2luminosity(row.abs_mag), 0, 0, add_luminosity_class(row.spec_type, row.abs_mag), 0, 0, 0, 0, 0, NULL, string(data.designation) + " (" + row.id + ")", true, row.name);
      the_catalog.addStar(temp, row.id);
      if (id == row.id)
      {
	sys_no = j + 1;
      }
    }
    if (sys_no == 0 && colon != string::npos)
    {
      cerr << "There is no star " << id << " in -" << galaxy << ". Use -" << galaxy << " -l to list the stars." << endl;
      return false;
    }
    return true;
  }
  
  cerr << "There is no option -" << option << ". The galaxies are:" << endl;
  for (int i = 0; i < total_cham_catalogs; i++)
  {
    cerr << "    -" << cham_catalogs[i].option << endl;
  }
  cerr << "Put a colon before the star, such as -M31:15" << endl;
  return false;
}

void cham_usage()
{
  for (int i = 0; i < total_cham_catalogs; i++)
  {
    string option = cham_catalogs[i].option;
    option.resize(7, ' ');
    cout << "    -" << option << " Use all " << (*cham_catalogs[i].total + 1) << " fictious stars in " << cham_catalogs[i].description << " that cham generated" << endl;
  }
  cout << "    Add a colon and Cham's number for a single star, such as -M31:15, -M81:L1, -RU:15 (first ring), -RU:C15 (core) or \"-NGC404:proto A\"" << endl;
}
