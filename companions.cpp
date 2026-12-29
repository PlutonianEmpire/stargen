#include "companions.h"
#include <cmath>
#include <cstdint>
#include "const.h"
#include "enviro.h"
#include "jimb.h"
#include "solstation.h"
#include "star_temps.h"
#include "utils.h"

using namespace std;

// Planets are known around both stars of some wide pairs, such as WASP-94 (Neveu-VanMalle et al. 2014,
// arXiv 1409.7566), so StarGen makes planets for both.

// Designations of the real pairs in StarGen's catalogs. Either star can be the first one.
static const char *const pairs[][2] =
{
  {"ALF Cen A", "ALF Cen B"},
  {"61 Cyg A", "61 Cyg B"},
  {"HIP 104214", "HIP 104217"},	// 61 Cygni in the AU catalog
  {"70 Oph A", "70 Oph B"},
  {"70 Oph", "70 Oph B"},
  {"36 Oph A", "36 Oph B"},
  {"36 Oph", "36 Oph B"},
  {"ETA Cas A", "ETA Cas B"},
  {"ETA Cas", "ETA Cas B"},
  {"HD 191408", "HD 191408 B"},
  {"XI Boo A", "XI Boo B"},
  {"RHO1 Eri", "RHO2 Eri"},
  {"XI UMa A", "XI UMa B"},
  {"CHI1 Ori", "CHI1 Ori B"},
  {"41 Ara", "41 Ara B"},
  {"GAM Lep", "GAM Lep B"},
  {"HD 102365", "HD 102365 B"},
  {"ZET1 Ret", "ZET2 Ret"},
  {"Gliese 667 A", "Gliese 667 B"},
  {"HD 50281", "HD 50281 B"},
  {"55 Cnc A", "55 Cnc B"},
  {"UPS And A", "UPS And B"},
  {"83 Leo A", "83 Leo B"},
  {"Kruger 60 A", "Kruger 60 B"},
  {"Groombridge 34 A", "Groombridge 34 B"},
  {"Luyten 726-8 A", "Luyten 726-8 B"},
  {"GJ 2005 B", "GJ 2005 C"},
  {"ALF Sco A", "ALF Sco B"}
};

// Companions that StarGen can't make planets for
struct unusable_companion
{
  const char *desig;
  const char *reason;
};

static const char *const two_stars = "it is two stars itself";
static const char *const white_dwarf = "it is a white dwarf, and what became of its planets is unknown";

static const unusable_companion unusable_companions[] =
{
  {"40 Eri A", two_stars},
  {"40 Eri", two_stars},
  {"KX Lib", two_stars},
  {"HD 16160", two_stars},
  {"44 Boo", two_stars},
  {"Gliese 667 C", two_stars},
  {"GJ 667C", two_stars},
  {"GJ 2005 A", two_stars},
  {"EPS Ind", "it is two brown dwarfs"},
  {"HD 100623", white_dwarf},
  {"ALF CMa", white_dwarf},
  {"ALF CMi", white_dwarf}
};

// Companions that have no entry of their own in any catalog. Absolute magnitudes and types are from the
// Gliese and Jahreiss 1991 catalogue of nearby stars (VizieR V/70A), except the type of HD 102365 B, which
// is from Raghavan et al. 2010 (arXiv 1007.0414). The masses are the ones that the first star's entry has.
static catalog &other_companions()
{
  static catalog others;
  if (others.count() == 0)
  {
    // 		L			Mass	Eff_Temp	Spec Type	Mass2			Eccen.	SMAxis	inclination	ascending node	Planets	Designation	InCel	Name
    star Cyg61B(	abs2luminosity(8.33),	0.63,	0,		"K7V",		0.70,			.49,	86.4,	132,		165,		NULL,	"61 Cyg B",	true,	"61 Cygni B");
    star HD191408B(	abs2luminosity(12.70),	0.2,	0,		"M3.5V",	0.82,			.5,	43.,	0,		0,		NULL,	"HD 191408 B",	false,	"HR 7703 B");
    star XIBooB(	abs2luminosity(7.84),	0.66,	0,		"K4V",		0.90,			0.5117,	33.6,	0,		0,		NULL,	"XI Boo B",	true,	"Xi Bootis B");
    star Ari41B(	abs2luminosity(9.29),	.6,	0,		"M0V",		0.81,			0.901,	210,	0,		0,		NULL,	"41 Ara B",	true,	"41 Arae B");
    // The 0.07 in the entry of HD 102365 is too little for its brightness, so the mass comes from that instead
    // The 15.00 of Gliese and Jahreiss is too faint. This is from Gaia DR3 (G 11.72, BP-RP 2.91, 107.42 mas).
    star HD102365B(	abs2luminosity(13.26),	0,	0,		"M4V",		0.889,			0.6,	235.,	0,		0,		NULL,	"HD 102365 B",	false,	"HR 4523 B");
    star Gliese667B(	abs2luminosity(7.90),	0.69,	0,		"K5V",		0.73,			0.58,	12.6,	0,		0,		NULL,	"Gliese 667 B",	false,	"MLO 4 (HR 6426) B");
    star HD50281B(	abs2luminosity(10.28),	0.50,	0,		"M2V",		0.80,			0.5,	500.,	0,		0,		NULL,	"HD 50281 B",	false,	"BD-05 1844 B");
    others.addStar(Cyg61B);
    others.addStar(HD191408B);
    others.addStar(XIBooB);
    others.addStar(Ari41B);
    others.addStar(HD102365B);
    others.addStar(Gliese667B);
    others.addStar(HD50281B);
  }
  return others;
}

static bool find_star(catalog &the_catalog, const string &desig, star &the_star)
{
  int count = the_catalog.count();
  for (int i = 0; i < count; i++)
  {
    if (the_catalog[i].getDesig() == desig)
    {
      the_star = the_catalog[i];
      return true;
    }
  }
  return false;
}

companion_star find_companion(catalog &the_catalog, int sys_no)
{
  companion_star result;
  star &the_star = the_catalog[sys_no];
  if (the_star.getMass2() <= .001 || the_star.getIsCircumbinary())
  {
    return result;
  }
  string desig = the_star.getDesig();
  
  for (const unusable_companion &entry : unusable_companions)
  {
    if (desig == entry.desig)
    {
      result.no_planets = entry.reason;
      return result;
    }
  }
  // The same catalog comes first, because catalogs can differ about a star
  for (const char *const (&entry)[2] : pairs)
  {
    if ((desig == entry[0] && find_star(the_catalog, entry[1], result.the_star)) || (desig == entry[1] && find_star(the_catalog, entry[0], result.the_star)))
    {
      result.found = result.in_catalog = true;
      return result;
    }
  }
  for (const char *const (&entry)[2] : pairs)
  {
    if (desig == entry[0] || desig == entry[1])
    {
      string other = (desig == entry[0]) ? entry[1] : entry[0];
      if (find_star(solstation, other, result.the_star) || find_star(jimb, other, result.the_star) || find_star(other_companions(), other, result.the_star))
      {
	result.found = true;
	return result;
      }
    }
  }
  result.no_planets = "StarGen doesn't know what kind of star it is";
  return result;
}

companion_star custom_companion(long double mass, long double luminosity, long double eff_temp, string spec_type)
{
  companion_star result;
  spec_type = my_strtoupper(spec_type);
  if (luminosity <= 0)
  {
    luminosity = mass_to_luminosity(mass, spec_type);
  }
  if (eff_temp <= 0 && spec_type.empty())
  {
    eff_temp = interpolate_main_sequence(msLuminosity, luminosity, msTemp);
  }
  // The star works out the rest
  result.the_star = star(luminosity, mass, eff_temp, spec_type, 0, 0, 0, 0, 0, NULL, "", false, "");
  result.found = true;
  return result;
}

// Equation 1 of Holman and Wiegert 1999 (astro-ph/9809315)
long double farthest_stable_orbit(long double mass, long double companion_mass, long double distance, long double eccentricity)
{
  long double mu = companion_mass / (mass + companion_mass);
  long double e = eccentricity;
  return (0.464 + (-0.380 * mu) + (-0.631 * e) + (0.586 * mu * e) + (0.150 * pow2(e)) + (-0.198 * mu * pow2(e))) * distance;
}

// The letter that a star's name ends with, such as A in "Alpha Centauri A", or empty if there is none
static string last_letter(const string &name)
{
  size_t length = name.length();
  if (length > 2 && name[length - 2] == ' ' && name[length - 1] >= 'A' && name[length - 1] <= 'C')
  {
    return name.substr(length - 1);
  }
  return "";
}

void name_pair(string name, string &first, string &second)
{
  string letter = last_letter(name);
  if (letter == "A" || letter == "B")
  {
    name.resize(name.length() - 2);
  }
  else
  {
    letter = "A";
  }
  first = name + " " + letter;
  second = name + (letter == "A" ? " B" : " A");
}

void pair_letters(const string &first_name, const string &second_name, string &first, string &second)
{
  first = last_letter(first_name);
  second = last_letter(second_name);
  if (first.empty() || second.empty() || first == second)
  {
    first = "A";
    second = "B";
  }
}

// Mixes the bits of a number (SplitMix64)
static uint64_t mix_bits(uint64_t number)
{
  number += 0x9E3779B97F4A7C15ULL;
  number = (number ^ (number >> 30)) * 0xBF58476D1CE4E5B9ULL;
  number = (number ^ (number >> 27)) * 0x94D049BB133111EBULL;
  return number ^ (number >> 31);
}

// Mixes the seed. Adding a number wouldn't do: with some random number
// generators, such as Cygwin's, all of the second star's numbers would then follow from the first's.
long companion_seed(long seed)
{
  return (long)(mix_bits((uint64_t)seed) % 1000000000) + 1;
}

// Moe and Kratter 2021 (arXiv 1912.01699) found that stars with a companion within 1 AU have no planets of their
// own, that those with one at 10 AU have planets 15% as often as single stars, and that companions beyond 200 AU
// make no difference. As in their figure 3, the share changes evenly with the logarithm of the distance in between.
long double planet_chance(long double distance)
{
  if (distance <= NO_PLANETS_DISTANCE)
  {
    return 0.0;
  }
  if (distance >= ALL_PLANETS_DISTANCE)
  {
    return 1.0;
  }
  if (distance <= FEW_PLANETS_DISTANCE)
  {
    return FEW_PLANETS_CHANCE * log(distance / NO_PLANETS_DISTANCE) / log(FEW_PLANETS_DISTANCE / NO_PLANETS_DISTANCE);
  }
  return FEW_PLANETS_CHANCE + ((1.0 - FEW_PLANETS_CHANCE) * log(distance / FEW_PLANETS_DISTANCE) / log(ALL_PLANETS_DISTANCE / FEW_PLANETS_DISTANCE));
}

// A star has either its usual planets or none, because about two thirds of the stars with a companion within
// 40 AU lose their disk in the first million years, and the others keep it longer (Kraus et al. 2012, arXiv
// 1109.4141). Planets around stars that keep it only have to fit inside the farthest stable orbit.
bool keeps_disk(long double distance, long seed)
{
  // Mixed twice, or it would follow from companion_seed()
  long double random = (long double)(mix_bits(mix_bits((uint64_t)seed)) % 1000000000) / 1000000000.0;
  return random < planet_chance(distance);
}
