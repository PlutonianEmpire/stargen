#include "star_metallicities.h"
#include <map>
#include <string>

using namespace std;

// Published metallicities, [Fe/H], of the real stars in StarGen's catalogs. A star is found by its
// designation, so stars that are in more than one catalog have the same value in each of them.
// Real stars without a published value, or where it can't tell what the star formed from (Van Maanen's
// Star is a white dwarf), are left out and get a random one, as do fictional stars.
struct star_metallicity
{
  const char *desig;
  long double metallicity;
};

static const star_metallicity star_metallicities[] =
{
  // Soubiran et al. 2022 (arXiv 2112.07545): averages of the published values in the PASTEL catalogue
  {"ALF Cen A", +0.20},
  {"ALF Cen B", +0.24},
  {"EPS Eri", -0.08},
  {"TAU Cet", -0.51},
  {"70 Oph", +0.01},
  {"ETA Cas", -0.28},
  {"SIG Dra", -0.21},
  {"36 Oph", -0.22},
  {"36 Oph B", -0.22},
  {"HD 191408", -0.52},
  {"DEL Pav", +0.35},
  {"82 Eri", -0.39},
  {"BET Hyi", -0.12},
  {"HD 219134", +0.06},
  {"HD 16160", -0.13},
  {"61 Cyg A", -0.13},
  {"40 Eri A", -0.29},
  {"70 Oph A", +0.01},
  {"KX Lib", +0.02},
  {"ETA Cas A", -0.28},
  {"XI Boo A", -0.14},
  {"HD 4628", -0.26},
  {"107 Psc", -0.04},
  {"PI3 Ori", +0.03},
  {"RHO1 Eri", -0.24},
  {"RHO2 Eri", -0.19},
  {"BET CVn", -0.20},
  {"XI UMa A", -0.26},
  {"XI UMa B", -0.31},
  {"61 Vir", -0.01},
  {"ZET Tuc", -0.21},
  {"CHI1 Ori", -0.03},
  {"CHI1 Ori B", -0.03},	// the value of Chi1 Ori A
  {"41 Ara", -0.35},
  {"HD 32147", +0.31},
  {"HD 192310", +0.03},
  {"GAM Lep", -0.08},
  {"GAM Lep B", -0.06},
  {"BET Com", +0.06},
  {"KAP1 Cet", +0.04},
  {"GAM Pav", -0.70},
  {"HD 102365", -0.31},
  {"61 UMa", -0.05},
  {"HD 100623", -0.40},
  {"12 Oph", +0.03},
  {"HD 10780", +0.03},
  {"ALF Men", +0.10},
  {"ZET1 Ret", -0.23},
  {"ZET2 Ret", -0.23},
  {"44 Boo", -0.28},
  {"47 UMa", +0.02},
  {"IOT Hor", +0.15},
  {"EPS Ind", -0.13},
  {"70 Oph B", +0.01},	// the value of 70 Oph A
  {"36 Oph A", -0.22},
  {"Gliese 667 A", -0.52},	// A and B together
  {"HD 50281", +0.02},
  {"51 Peg", +0.18},
  {"55 Cnc A", +0.32},
  {"UPS And A", +0.08},
  {"UPS And B", +0.08},	// the value of Upsilon And A
  {"ETA Cas B", -0.28},	// the value of Eta Cas A
  {"HD 10180", +0.08},
  {"HD 10647", -0.04},
  {"83 Leo A", +0.30},
  {"83 Leo B", +0.32},
  {"MU Ari", +0.29},
  {"HD 28185", +0.22},
  {"HD 40307", -0.31},
  {"HD 197027", -0.01},
  {"18 Sco", +0.03},
  {"DEL Tri", -0.44},
  {"HIP 104214", -0.13},
  {"HIP 104217", -0.21},
  {"HIP 8102", -0.51},
  {"HIP 16537", -0.08},
  {"HIP 108296", +0.15},
  {"HIP 3765", -0.26},
  {"ZET Ret", -0.23},
  {"HIP 2021", -0.12},
  {"HD 38529", +0.34},
  {"HD 202206", +0.32},
  {"HD 8673", +0.15},
  {"HD 22781", -0.39},
  {"HD 217786", -0.15},
  {"HD 106270", +0.07},
  {"HD 38801", +0.25},
  {"HD 39091", +0.09},
  {"HD 141937", +0.12},
  {"HD 33564", +0.12},
  {"HD 23596", +0.28},
  {"HD 222582", +0.01},
  {"HD 86264", +0.27},
  {"HD 196067", +0.23},
  {"HD 10697", +0.14},
  {"HD 132406", +0.13},
  {"HD 13908", +0.01},
  {"HD 2039", +0.32},
  {"HD 82943", +0.26},
  {"HD 213240", +0.15},
  {"Deneb Kaitos", +0.01},
  {"40 Eri", -0.29},
  {"ALF Boo", -0.55},
  {"KAP Del", 0.00},
  {"MU Leo", +0.27},
  {"XI Her", 0.00},
  // Soubiran et al. 2024 (arXiv 2310.11302), Gaia benchmark stars, version 3
  {"ALF Tau", -0.20},
  {"ALF CMi", -0.02},
  // Mann et al. 2015 (arXiv 1501.01635), red dwarfs
  {"55 Cnc B", +0.31},
  {"Gliese 581", -0.15},
  {"Gl 581", -0.15},
  {"GJ 180", -0.24},
  {"HIP 87937", -0.40},
  {"Ross 154", -0.18},
  {"Ross 248", +0.23},
  {"Groombridge 34 A", -0.30},
  {"Groombridge 34 B", -0.30},
  {"HIP 117473", -0.45},
  {"HIP 109388", +0.37},
  {"IL Aqr", +0.17},
  // Neves et al. 2014 (arXiv 1406.6127), red dwarfs
  {"Gliese 667 C", -0.50},
  {"GJ 667C", -0.50},
  {"GJ 163", +0.07},
  {"GJ 682", +0.10},
  {"Kapteyn", -0.85},
  {"Kapteyn's Star", -0.85},
  // Rojas-Ayala et al. 2012 (arXiv 1112.4567), red dwarfs. Kruger 60 and Ross 775 were measured as whole pairs
  {"EV Lac", -0.01},
  {"Kruger 60 A", -0.11},
  {"Kruger 60 B", -0.11},
  {"Ross 775", -0.13},
  // Schweitzer et al. 2019 (arXiv 1904.03231), red dwarfs
  {"GJ 1243", -0.11},
  // Kervella et al. 2016 (arXiv 1607.04351)
  {"Luyten 726-8 A", -0.03},
  {"Luyten 726-8 B", -0.12},
  // Rajpurohit et al. 2012 (arXiv 1208.0452), overall metals
  {"GJ 2005 A", 0.00},
  {"GJ 2005 B", 0.00},
  {"GJ 2005 C", 0.00},
  // Bonomo et al. 2023 (arXiv 2304.05773)
  {"Kepler-22", -0.255},
  // Fulton and Petigura 2018 (arXiv 1805.01453)
  {"Kepler-11", +0.05},
  {"Kepler-174", -0.56},
  // Borucki et al. 2013 (arXiv 1304.7387)
  {"Kepler-62", -0.37},
  // Ballard et al. 2013 (arXiv 1304.6726)
  {"Kepler-61", +0.03},
  // Torres et al. 2015 (arXiv 1501.01101)
  {"Kepler-186", -0.26},
  {"Kepler-296", -0.12},
  // Morton et al. 2016 (arXiv 1605.02825)
  {"Kepler-283", -0.17},
  {"Kepler-298", -0.21},
  // Erspamer and North 2003 (arXiv astro-ph/0210065), fast-spinning stars
  {"ALF Aql", -0.24},
  {"BET Cas", -0.15},
  // Holmberg et al. 2009 (arXiv 0811.3982)
  {"IOT Leo", +0.07},
  // Middle of the ten values in the PASTEL catalogue, Soubiran et al. 2016 (arXiv 1605.07384)
  {"ALF Car", -0.09},
  // Bond et al. 2017 (arXiv 1703.10625): Sirius as a whole has about 0.85 times the Sun's metals. Its surface
  // shows more iron, about +0.5, but that is only a thin layer and says little about its disk
  {"ALF CMa", -0.07},
};

void add_published_metallicities(catalog &the_catalog)
{
  static map<string, long double> table;
  if (table.empty())
  {
    for (const star_metallicity &entry : star_metallicities)
    {
      table[entry.desig] = entry.metallicity;
    }
  }
  int count = the_catalog.count();
  for (int i = 0; i < count; i++)
  {
    map<string, long double>::const_iterator found = table.find(the_catalog[i].getDesig());
    if (found != table.end())
    {
      the_catalog[i].setMetallicity(found->second);
    }
  }
}
