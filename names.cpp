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

// On a page with both stars of a wide pair, the short name has the star's letter too, such as "Bb"
static string planet_label(sun &the_sun, const string &letters)
{
  string star = the_sun.getDesignation();
  if (!the_sun.getWidePair().letter.empty() && ends_in_component(star))
  {
    return star.substr(star.length() - 1) + letters;
  }
  return letters;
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
      the_planet->setNames(the_planet->getProperName(), the_planet->getProperName(), the_planet->getProperName());
      continue;
    }
    if (letters.empty())
    {
      letters = planet_letters(number++);
    }
    the_planet->setNames(letters, planet_label(the_sun, letters), planet_designation(the_sun, letters));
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
      moon->setNames(moon->getProperName(), moon->getProperName(), moon->getProperName());
      continue;
    }
    string numeral = roman_numeral(number++);
    moon->setNames(numeral, the_planet->getLabel() + " " + numeral, the_planet->getDesignation() + " " + numeral);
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

// Celestia puts the star or planet in front by itself. A colon separates two names of the same world.
string celestia_name(planet *the_planet)
{
  if (!the_planet->getKnownLetter().empty() && !the_planet->getProperName().empty())
  {
    return the_planet->getName() + ":" + the_planet->getProperName();
  }
  return the_planet->getName();
}
