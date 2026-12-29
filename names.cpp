#include <algorithm>
#include <cctype>
#include <vector>
#include "names.h"

using namespace std;

/*------------------------------------------------------------------------*/
/* Names of planets and moons.                                            */
/*                                                                        */
/* The IAU names a planet after its star, plus a lowercase letter that    */
/* starts at b, because the star itself counts as a ("51 Peg b"). Letters */
/* go by order of discovery. StarGen finds all planets of a star at once, */
/* so here they go by distance. A planet of one star of a pair also gets  */
/* the capital letter of that star ("Alpha Centauri Bb"), and a planet    */
/* around both gets both ("Kepler-34 (AB)b"). See                         */
/* https://iauarchive.eso.org/public/themes/naming_exoplanets/ (which has */
/* no space before the parentheses) and Hessman et al. 2010               */
/* (arXiv:1012.0707, which has one).                                      */
/*                                                                        */
/* The IAU has no rule yet for moons of such planets. These get Roman     */
/* numerals, as the moons of the Solar System do ("Jupiter II"), by       */
/* distance from their planet. Some papers name the possible moon         */
/* Kepler-1625b I that way too (arXiv:2005.10138).                        */
/*                                                                        */
/* Real worlds keep the names they have. Those are in planets.cpp.        */
/*------------------------------------------------------------------------*/

// b for 1, z for 25, then aa, ab and so on
string planet_letters(int number)
{
  string letters;
  for (int n = number + 1; n > 0; n = (n - 1) / 26)
  {
    letters.insert(letters.begin(), (char)('a' + ((n - 1) % 26)));
  }
  return letters;
}

string roman_numeral(int number)
{
  const int values[] = {1000, 900, 500, 400, 100, 90, 50, 40, 10, 9, 5, 4, 1};
  const char *numerals[] = {"M", "CM", "D", "CD", "C", "XC", "L", "XL", "X", "IX", "V", "IV", "I"};
  string roman;
  for (int i = 0; i < 13; i++)
  {
    while (number >= values[i])
    {
      roman += numerals[i];
      number -= values[i];
    }
  }
  return roman;
}

// Whether a star's name ends in the capital letter of one star of a pair, such as "ALF Cen B" or "GJ 667C"
static bool ends_in_component(const string &star)
{
  size_t length = star.length();
  if (length < 3 || !isupper((unsigned char)star[length - 1]))
  {
    return false;
  }
  char before = star[length - 2];
  return isdigit((unsigned char)before) || (before == ' ' && star[length - 1] <= 'H');
}

string planet_designation(sun &the_sun, string letters)
{
  string star = the_sun.getDesignation();
  if (the_sun.getIsCircumbinary())
  {
    return star + " (AB)" + letters;
  }
  return star + (ends_in_component(star) ? "" : " ") + letters;
}

// Planets must be in order of distance. Made-up planets of a star with known planets get the letters after theirs.
void name_planets(planet *innermost_planet, sun &the_sun)
{
  planet *the_planet;
  int number = 1;
  
  for (the_planet = innermost_planet; the_planet != NULL; the_planet = the_planet->next_planet)
  {
    if (!the_planet->getKnownLetter().empty())
    {
      number = max(number, the_planet->getKnownLetter()[0] - 'a' + 1);
    }
  }
  for (the_planet = innermost_planet; the_planet != NULL; the_planet = the_planet->next_planet)
  {
    string letters = the_planet->getKnownLetter();
    if (letters.empty() && !the_planet->getProperName().empty())
    {
      the_planet->setNames(the_planet->getProperName(), the_planet->getProperName());
      continue;
    }
    if (letters.empty())
    {
      letters = planet_letters(number++);
    }
    the_planet->setNames(letters, planet_designation(the_sun, letters));
  }
}

static bool is_nearer_moon(planet *a, planet *b)
{
  return a->getMoonA() < b->getMoonA();
}

// generate_planet() only sorts the moons of planets that got more moons after they formed
static void put_moons_in_order(planet *the_planet)
{
  vector<planet *> moons;
  for (planet *moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
  {
    moons.push_back(moon);
  }
  if (moons.empty())
  {
    return;
  }
  stable_sort(moons.begin(), moons.end(), is_nearer_moon);
  the_planet->first_moon = moons[0];
  for (size_t i = 0; i < moons.size(); i++)
  {
    moons[i]->next_planet = (i + 1 < moons.size()) ? moons[i + 1] : NULL;
  }
}

// Made-up moons of a planet with real moons get the numerals after theirs
void name_moons(planet *the_planet)
{
  planet *moon;
  int number = 1;
  
  put_moons_in_order(the_planet);
  for (moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
  {
    if (!moon->getProperName().empty())
    {
      number++;
    }
  }
  for (moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
  {
    if (!moon->getProperName().empty())
    {
      moon->setNames(moon->getProperName(), moon->getProperName());
      continue;
    }
    string numeral = roman_numeral(number++);
    moon->setNames(numeral, the_planet->getDesignation() + " " + numeral);
  }
}

// The full name, such as "51 Peg b (Dimidium)"
string world_title(planet *the_planet)
{
  if (!the_planet->getKnownLetter().empty() && !the_planet->getProperName().empty())
  {
    return the_planet->getDesignation() + " (" + the_planet->getProperName() + ")";
  }
  return the_planet->getDesignation();
}

// Planets that Celestia 1.7 has under another name than StarGen, such as "Gliese 876 b" for "IL Aqr b".
// All of its planets can also be found by just their letter.
static const char *const other_names_in_celestia[][2] =
{
  {"EPS Ind", "b"},
  {"HD 10647", "b"},
  {"HD 10697", "b"},
  {"HD 39091", "bcd"},
  {"HD 196067", "b"},
  {"HIP 108296", "b"},
  {"HIP 109388", "bc"},
  {"IL Aqr", "bcde"},
  {"Kepler-283", "bc"}
};

// What to call a world in an .ssc file, without its star or planet in front of the slash. Celestia 1.7 uses
// whole names too ("109 Psc b"). "Replace" only finds Celestia's own planet if it has the same name.
string celestia_name(planet *the_planet, sun &the_sun)
{
  if (the_sun.hasDesignation() && the_planet->getDesignation() != the_planet->getName())
  {
    for (const char *const (&entry)[2] : other_names_in_celestia)
    {
      if (the_sun.getDesignation() == entry[0] && the_planet->getName().length() == 1 && string(entry[1]).find(the_planet->getName()) != string::npos)
      {
	return the_planet->getName();
      }
    }
  }
  return the_planet->getDesignation();
}

// Stars that Celestia 1.7 knows by another name than StarGen. For most of these, StarGen's name for the first
// star of a pair is Celestia's name for the point that both stars go around, and planets would go around that.
static const char *const star_names_in_celestia[][2] =
{
  {"36 Oph", "36 Oph A"},
  {"40 Eri", "40 Eri A"},
  {"70 Oph", "70 Oph A"},
  {"ALF CMa", "ALF CMa A"},
  {"ALF CMi", "ALF CMi A"},
  {"ALF Sco A", "ALF Sco"},
  {"EPS Ind", "EPS Ind A"},
  {"ETA Cas", "ETA Cas A"},
  {"GAM Lep B", "AK Lep"},
  {"HD 10647", "q1 Eri A"},
  {"HD 16160", "Gliese 105 A"},
  {"HD 191408", "Gliese 783 A"},
  {"HD 191408 B", "Gliese 783 B"},
  {"IOT Leo", "IOT Leo A"},
  {"Kepler-283", "Kepler-283 A"},
  {"RHO1 Eri", "HD 10360"},	// p Eridani. Celestia's Rho Eridani are other stars, much farther away.
  {"RHO2 Eri", "HD 10361"},
  {"XI UMa A", "XI UMa Aa"},
  {"XI UMa B", "XI UMa Ba"},
  {"ZET Ret", "ZET2 Ret"}
};

// What to call a star in an .ssc file
string celestia_star_name(sun &the_sun, string designation)
{
  if (the_sun.hasDesignation())
  {
    for (const char *const (&entry)[2] : star_names_in_celestia)
    {
      if (designation == entry[0])
      {
	return entry[1];
      }
    }
  }
  return designation;
}

// Whether Celestia only has this star with celestia/extras/stargen-stars.stc
bool is_in_star_file(sun &the_sun)
{
  static const char *const stars[] = {"41 Ara B", "ALF Sco B", "CHI1 Ori B", "GJ 1243", "GJ 2005 A", "GJ 2005 B", "GJ 2005 C", "HD 102365 B", "HD 50281 B"};
  if (the_sun.hasDesignation())
  {
    for (const char *name : stars)
    {
      if (the_sun.getDesignation() == name)
      {
	return true;
      }
    }
  }
  return false;
}
