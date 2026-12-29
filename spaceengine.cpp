#include <algorithm>
#include <cmath>
#include <dirent.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include "albedo.h"
#include "belts.h"
#include "comets.h"
#include "companions.h"
#include "const.h"
#include "display.h"
#include "elements.h"
#include "enviro.h"
#include "own_random.h"
#include "pak.h"
#include "rings.h"
#include "spaceengine.h"
#include "stargen.h"
#include "tides.h"
#include "utils.h"

using namespace std;

/*--------------------------------------------------------------------------*/
/* Catalogs for SpaceEngine (-SE, -SEns and -SEpak).                        */
/*                                                                          */
/* SpaceEngine wants two files. The stars catalog says where a system is,   */
/* and the planets catalog has everything that is in it. What a catalog     */
/* leaves out, SpaceEngine makes up, so what StarGen knows to be missing    */
/* has to be written down too (NoOcean, NoAtmosphere and so on).            */
/*                                                                          */
/* Sources: SpaceEngine's manual, "Creating a planet" and "Creating a star" */
/* (https://spaceengine.org/manual/making-addons/), the planet classes of   */
/* https://spaceengine.org/news/blog170924/, and catalogs that SpaceEngine  */
/* exported. The Interior block isn't in the manual. Its Ices, Silicates,   */
/* Metals, Hydrogen and Helium come from catalogs that work in the game;    */
/* no example of Carbides was found.                                        */
/*--------------------------------------------------------------------------*/

#define MIN_ATMOSPHERE		1.0E-6	/* atmospheres. Less than this is written as none. */
#define MIN_OCEAN		0.0005	/* fraction of the surface */
#define SMALLEST_ROUND_BODY	200.0	/* km. SpaceEngine gives smaller worlds the class Asteroid. */
#define MOST_LINES		9999	/* SpaceEngine crashes when a file has more */
/* Of the hydrogen and helium that the Sun formed from, by mass: 0.2703 / (0.7154 + 0.2703). Asplund et al. 2009
   (arXiv:0909.0948), table 4. */
#define HELIUM_SHARE		0.2742
/* km for an ocean that covers everything. Our own choice: 71% then gives 8.3 km. */
#define OCEAN_DEPTH		11.7
#define SUN_EFF_TEMP		5772.0	/* Kelvin, IAU 2015 */
#define SUN_RADIUS_KM		695700.0	/* IAU 2015 */

/*--------------------------------------------------------------------------*/
/* Writing                                                                  */
/*--------------------------------------------------------------------------*/

static string old_name;
static string new_name;
static string world_suffix;

// In SpaceEngine, a / in a name separates two names of the same world, and a " ends it
string spaceengine_name(string name)
{
  if (!new_name.empty() && !old_name.empty() && name.compare(0, old_name.length(), old_name) == 0)
  {
    name = new_name + name.substr(old_name.length());
  }
  // The tables mix up p Eridani with Rho Eridani, which are other stars, much farther away
  if (name.compare(0, 8, "RHO1 Eri") == 0)
  {
    name = "HD 10360" + name.substr(8);
  }
  else if (name.compare(0, 8, "RHO2 Eri") == 0)
  {
    name = "HD 10361" + name.substr(8);
  }
  replace(name.begin(), name.end(), '/', ' ');
  replace(name.begin(), name.end(), '"', '\'');
  return name;
}

// The Solar System's worlds have the names of SpaceEngine's own, and a moon that only says that it belongs to
// "Jupiter" could go to the wrong one. Names in catalogs often get a $ and a few letters against that.
static string world_name(planet *the_planet)
{
  return spaceengine_name(the_planet->getDesignation()) + world_suffix;
}

static string number_string(long double value)
{
  string text = toString(value);
  // A small moon still has a mass if few decimals were asked for
  if (value != 0 && strtold(text.c_str(), NULL) == 0)
  {
    stringstream ss;
    ss << setprecision(6) << value;
    return ss.str();
  }
  return text;
}

void spaceengine_setting(string name, string value, int depth)
{
  stringstream ss;
  ss << string(depth * 4, ' ') << left << setw(max(24 - (depth * 4), 0)) << name << " " << value;
  cout << ss.str() << endl;
}

// SpaceEngine makes up what isn't there, which is better than reading "nan"
void spaceengine_value(string name, long double value, int depth, string comment)
{
  if (isfinite(value))
  {
    spaceengine_setting(name, number_string(value) + (comment.empty() ? "" : " // " + comment), depth);
  }
}

string spaceengine_color(long double red, long double green, long double blue)
{
  stringstream ss;
  ss << setprecision(3) << "(" << red << " " << green << " " << blue << ")";
  return ss.str();
}

// SpaceEngine takes masses in Earths or kilograms, and periods in years or days. The smaller unit is for the smaller values.
void spaceengine_mass(long double earths)
{
  if (earths < 0.01)
  {
    spaceengine_value("MassKg", earths * EARTH_MASS_IN_GRAMS / 1000.0, 1, "kg");
  }
  else
  {
    spaceengine_value("Mass", earths, 1, "Earth masses");
  }
}

void spaceengine_period(long double years)
{
  if (years < 1.0)
  {
    spaceengine_value("PeriodDays", years * DAYS_IN_A_JULIAN_YEAR, 2, "days");
  }
  else
  {
    spaceengine_value("Period", years, 2, "years");
  }
}

// For small bodies, which SpaceEngine could otherwise give air, rings and so on
void spaceengine_bare_body()
{
  const char *const missing[] = {"NoLife", "NoOcean", "NoClouds", "NoAtmosphere", "NoAurora", "NoRings"};
  for (const char *name : missing)
  {
    spaceengine_setting(name, "true");
  }
}

static void open_block(string name, int depth = 1)
{
  cout << string(depth * 4, ' ') << name << " {" << endl;
}

static void close_block(int depth = 1)
{
  cout << string(depth * 4, ' ') << "}" << endl;
}

static void fact(string label, string value, string unit = "")
{
  stringstream ss;
  ss << "    // " << left << setw(35) << (label + ":") << value << (unit.empty() ? "" : " " + unit);
  cout << ss.str() << endl;
}

/*--------------------------------------------------------------------------*/
/* Stars                                                                    */
/*--------------------------------------------------------------------------*/

struct star_facts
{
  string name;
  string type;
  long double mass;
  long double luminosity;
  long double temperature;
};

static star_facts facts_of(sun &the_sun, bool second)
{
  star_facts facts;
  facts.name = the_sun.getDesignation();
  if (the_sun.getIsCircumbinary())
  {
    facts.name += second ? " B" : " A";
  }
  if (second)
  {
    // What wasn't given for the second star comes from the main sequence
    star other = custom_companion(the_sun.getSecondaryMass(), the_sun.getSecondaryLuminosity(), the_sun.getSecondaryEffTemp(), the_sun.getSecondarySpecType()).the_star;
    facts.type = other.getSpecType();
    facts.mass = other.getMass();
    facts.luminosity = other.getLuminosity();
    facts.temperature = other.getEffTemp();
  }
  else
  {
    facts.type = the_sun.getSpecType();
    facts.mass = the_sun.getMass();
    facts.luminosity = the_sun.getLuminosity();
    facts.temperature = the_sun.getEffTemp();
  }
  return facts;
}

static string star_line(string name, string value)
{
  stringstream ss;
  ss << "    " << left << setw(20) << name << " " << value << "\n";
  return ss.str();
}

// In solar radii
static long double star_radius(const star_facts &facts)
{
  return sqrt(facts.luminosity) * pow(SUN_EFF_TEMP / facts.temperature, 2.0);
}

static string star_settings(star_facts facts, sun &the_sun)
{
  string text;
  // StarGen writes question marks for the type of a star that it can't classify
  if (!facts.type.empty() && facts.type.find('?') == string::npos)
  {
    text += star_line("Class", "\"" + facts.type + "\"");
  }
  // SpaceEngine's Lum is visible light, and LumBol is everything
  text += star_line("Lum", number_string(facts.luminosity / visual_to_total_luminosity(1.0, facts.temperature)));
  text += star_line("LumBol", number_string(facts.luminosity));
  text += star_line("MassSol", number_string(facts.mass));
  text += star_line("RadSol", number_string(star_radius(facts)));
  text += star_line("Teff", number_string(facts.temperature));
  if (the_sun.getAge() > 0)
  {
    text += star_line("Age", number_string(the_sun.getAge() / 1.0E9) + " // billion years");
  }
  if (the_sun.hasMetallicity())
  {
    text += star_line("FeH", number_string(the_sun.getMetallicity()));
  }
  return text;
}

static bool is_pair(spaceengine_system &system)
{
  return system.stars.size() > 1 || system.stars[0].the_sun.getIsCircumbinary();
}

// What both stars go around: "Hadeus" for "Hadeus A" and "Hadeus B"
static string pair_name(spaceengine_system &system)
{
  const string first = system.stars[0].the_sun.getDesignation();
  if (system.stars.size() < 2)
  {
    return first;
  }
  const string second = system.stars[1].the_sun.getDesignation();
  if (first.length() > 2 && first.length() == second.length() && first.substr(first.length() - 2) == " A" && first.substr(0, first.length() - 1) == second.substr(0, second.length() - 1))
  {
    return first.substr(0, first.length() - 2);
  }
  return first + " and " + second;
}

static own_random system_random(spaceengine_system &system, unsigned long long purpose)
{
  own_random random;
  random.add(0x5350414345ULL);	// so that it isn't the same as for the rings and belts
  random.add(purpose);
  random.add((unsigned long long)system.seed);
  random.add((double)system.stars[0].the_sun.getMass());
  return random;
}

static string fixed_string(long double value, int decimals)
{
  stringstream ss;
  ss << fixed << setprecision(decimals) << value;
  return ss.str();
}

// The entry for the stars catalog
static string place_entry(spaceengine_system &system)
{
  stringstream ss;
  own_random random = system_random(system, 1);
  sun &the_sun = system.stars[0].the_sun;
  ss << (is_pair(system) ? "StarBarycenter" : "Star") << " \"" << spaceengine_name(pair_name(system)) << "\" {\n";
  ss << star_line("RA", fixed_string(random.number(0.0, 24.0), 5) + " // hours");
  ss << star_line("Dec", fixed_string(asin(random.number(-1.0, 1.0)) * 180.0 / PI, 4) + " // degrees");
  ss << star_line("Dist", fixed_string(random.number(20.0, 100.0), 3) + " // parsecs");
  if (!is_pair(system))
  {
    ss << star_settings(facts_of(the_sun, false), the_sun);
    if (system.stars[0].planets == NULL)
    {
      ss << star_line("NoPlanets", "true");
    }
  }
  ss << "}\n";
  return ss.str();
}

static void print_commented(string text)
{
  stringstream ss(text);
  string line;
  while (getline(ss, line))
  {
    cout << "// " << line << endl;
  }
}

static void use_names_of(spaceengine_system &system)
{
  old_name = system.old_name;
  new_name = system.new_name;
  world_suffix = system.world_suffix;
}

/*--------------------------------------------------------------------------*/
/* Several files. SpaceEngine crashes when a file has more than 9999 lines, */
/* so the asteroids, the comets and the dwarf moons of each planet have     */
/* their own. All of them are split when they are still too long.           */
/*--------------------------------------------------------------------------*/

string spaceengine_folder;
bool spaceengine_no_stars = false;
bool spaceengine_pak = false;
static pak_writer the_pak;
static string common_title;	// for the .pak and the stars catalog
static vector<string> paks;
static vector<string> star_entries;
static set<string> described_systems;
static vector<string> file_starts;	// "Hadeus - " for each system
static int lines_in_stdout = 0;
static set<string> written_files;

// What this function writes to stdout
template <typename function> static string output_of(function write)
{
  stringstream ss;
  streambuf *const old = cout.rdbuf(ss.rdbuf());
  write();
  cout.rdbuf(old);
  return ss.str();
}

static int count_lines(const string &text)
{
  return (int)count(text.begin(), text.end(), '\n');
}

static int count_lines(const vector<string> &blocks)
{
  int lines = 0;
  for (const string &block : blocks)
  {
    lines += count_lines(block);
  }
  return lines;
}

// Windows doesn't allow some characters
static string allowed_name(string title)
{
  for (char &letter : title)
  {
    if ((unsigned char)letter < ' ' || string("<>:\"/\\|?*").find(letter) != string::npos)
    {
      letter = '_';
    }
  }
  return title;
}

// "Hadeus - asteroids" for a file, or "Hadeus" without a title
static string file_title(spaceengine_system &system, string title)
{
  const string name = spaceengine_name(pair_name(system));
  return allowed_name(title.empty() ? name : name + " - " + title);
}

static string in_folder(string name)
{
  if (spaceengine_folder.empty() || spaceengine_folder.back() == '/' || spaceengine_folder.back() == '\\')
  {
    return spaceengine_folder + name;
  }
  return spaceengine_folder + "/" + name;
}

static bool is_ours(string name)
{
  ifstream the_file(in_folder(name).c_str());
  string line;
  getline(the_file, line);
  return line.compare(0, 11, "// Stargen ") == 0;
}

static void pak_problem()
{
  cerr << "StarGen can't write the file " << in_folder(paks.back()) << ". Use -p for another folder." << endl;
  exit(EXIT_FAILURE);
}

static void next_pak()
{
  const string name = common_title + (paks.empty() ? "" : " " + toString((int)paks.size() + 1)) + ".pak";
  const string path = in_folder(name);
  paks.push_back(name);
  if (ifstream(path.c_str()).good() && !pak_starts_with(path, "// Stargen - "))
  {
    cerr << "There is a file " << path << " already that StarGen didn't make, so it isn't replaced. Use -o for another name." << endl;
    exit(EXIT_FAILURE);
  }
  if (!the_pak.open(path))
  {
    pak_problem();
  }
}

static void write_to_pak(string folder, string name, const string &text)
{
  if (the_pak.is_full())
  {
    if (!the_pak.close())
    {
      pak_problem();
    }
    next_pak();
  }
  if (!the_pak.add("catalogs/" + folder + "/" + name, text))
  {
    pak_problem();
  }
  written_files.insert(name);
}

static void write_file(string name, const string &text, string folder = "planets")
{
  if (spaceengine_pak)
  {
    write_to_pak(folder, name, text);
    return;
  }
  const string path = in_folder(name);
  if (ifstream(path.c_str()).good() && !is_ours(name))
  {
    cerr << "There is a file " << path << " already that StarGen didn't make, so it isn't replaced. Use -p for another folder." << endl;
    exit(EXIT_FAILURE);
  }
  ofstream the_file(path.c_str(), ios::trunc);
  the_file << text;
  the_file.close();
  if (!the_file)
  {
    cerr << "StarGen can't write the file " << path << ". Use -p for another folder." << endl;
    exit(EXIT_FAILURE);
  }
  written_files.insert(name);
}

static string file_header(spaceengine_system &system, string folder)
{
  stringstream ss;
  ss << "// Stargen - " << stargen_revision << "; seed=" << system.seed << "\n";
  ss << "// Part of " << spaceengine_name(pair_name(system)) << ". " << (spaceengine_pak ? "" : "This file goes into SpaceEngine's addons/catalogs/" + folder + " folder, with the others.") << "\n\n";
  return ss.str();
}

// Writes as many files as it takes, and adds their names to the list
static void write_files(spaceengine_system &system, string title, const vector<string> &blocks, size_t first, int number, vector<string> &names)
{
  title = file_title(system, title);
  const string header = spaceengine_pak && !blocks.empty() && blocks[0].compare(0, 11, "// Stargen ") == 0 ? "" : file_header(system, "planets");
  while (first < blocks.size())
  {
    string text = header;
    int lines = count_lines(header);
    do
    {
      text += blocks[first];
      lines += count_lines(blocks[first]);
      first++;
    }
    while (first < blocks.size() && lines + count_lines(blocks[first]) <= MOST_LINES);
    string name;
    do
    {
      name = title + (number > 1 ? " " + toString(number) : "") + ".sc";
      number++;
    }
    while (written_files.count(name) > 0);
    write_file(name, text);
    names.push_back(name);
  }
}

// Files from another run would add worlds that don't belong to these systems
static void warn_about_old_files()
{
  DIR *folder = opendir(spaceengine_folder.empty() ? "." : spaceengine_folder.c_str());
  if (folder == NULL)
  {
    return;
  }
  while (dirent *entry = readdir(folder))
  {
    const string name = entry->d_name;
    for (const string &start : file_starts)
    {
      if (name.compare(0, start.length(), start) == 0 && written_files.count(name) == 0 && is_ours(name))
      {
	cerr << "Delete " << in_folder(name) << " if you don't need it. It is from an earlier run and not part of this one." << endl;
	break;
      }
    }
  }
  closedir(folder);
}

// Everything between two empty lines
static vector<string> blocks_of(const string &text)
{
  vector<string> blocks;
  size_t start = 0;
  while (start < text.length())
  {
    size_t end = text.find("\n\n", start);
    end = end == string::npos ? text.length() : end + 2;
    blocks.push_back(text.substr(start, end - start));
    start = end;
  }
  return blocks;
}

static void describe_place(spaceengine_system &system)
{
  cout << "// Stargen - " << stargen_revision << "; seed=" << system.seed << endl;
  if (!spaceengine_pak)
  {
    cout << "// This file goes into SpaceEngine's addons/catalogs/stars folder. The others go into addons/catalogs/planets." << endl;
  }
  cout << "// The place (RA, Dec and Dist) is made up. Change it to put the system somewhere else." << endl;
  cout << place_entry(system) << endl;
}

/*--------------------------------------------------------------------------*/
/* Both stars of a pair. The second one has their orbit, in a BinaryOrbit   */
/* block, and SpaceEngine works out from their masses how each goes around  */
/* the middle. That block isn't in the manual, but it is in catalogs that   */
/* work in the game. Separation is the semi-major axis of the whole         */
/* orbit, which is the reference plane here. The planets of each star are   */
/* measured from its equator, so they are tilted with it. Where the stars   */
/* are in their orbit is made up.                                           */
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/* Whether a star of a close pair always shows the other the same side.     */
/* Most stars with orbits shorter than 10 days do (Lurie et al. 2017,       */
/* arXiv:1710.07339; 79% of theirs). Hot stars need to be closer: a radius  */
/* of a fifth of the distance (arXiv:2405.17608, B stars in 30 Doradus).    */
/* On eccentric orbits, stars turn faster than that. The limit for the      */
/* eccentricity is our own choice.                                          */
/*--------------------------------------------------------------------------*/

static bool is_locked_star(star_facts facts, long double distance, long double eccentricity, long double years)
{
  if (eccentricity > 0.1)
  {
    return false;
  }
  if (facts.temperature >= 10000.0)
  {
    return star_radius(facts) * SUN_RADIUS_KM / KM_PER_AU >= 0.2 * distance;
  }
  return years * DAYS_IN_A_JULIAN_YEAR < 10.0;
}

/*--------------------------------------------------------------------------*/
/* How far the equator of a star is tilted from the orbit of the pair. The  */
/* tilts have a Fisher distribution, and a smaller kappa means more tilt:   */
/* - 48 (most often about 8 degrees) up to 35 AU, and 6 (about 23 degrees)  */
/*   up to 300 AU (Poon et al. 2026, arXiv:2604.18921). That is from only   */
/*   33 pairs, and Justesen & Albrecht 2020 (arXiv:2008.12068) found the    */
/*   same data too imprecise for a trend.                                   */
/* - Random beyond 1000 AU, like the outflows of nine very young systems    */
/*   (Lee et al. 2016, arXiv:1602.07397). In between is our own estimate.   */
/* - More tilt on eccentric orbits: 46 degrees on average with an           */
/*   eccentricity above 0.7 (Marcussen et al. 2024, arXiv:2408.03072, for   */
/*   0.3 to 2.7 AU). Smith et al. 2024 (arXiv:2408.05329) found alignment   */
/*   only below 0.4, so that is where it starts here. That wider pairs do   */
/*   the same is our own estimate.                                          */
/*--------------------------------------------------------------------------*/

#define CLOSE_PAIR_KAPPA	48.0
#define WIDE_PAIR_KAPPA		6.0
#define ECCENTRIC_PAIR_KAPPA	2.7

static long double random_star_tilt(own_random &random, long double distance, long double eccentricity)
{
  long double kappa = distance < 35.0 ? CLOSE_PAIR_KAPPA : WIDE_PAIR_KAPPA;
  if (distance > 300.0)
  {
    kappa *= max(1.0L - (log(distance / 300.0L) / log(1000.0L / 300.0L)), 0.0L);
  }
  const long double part = min(max((eccentricity - 0.4L) / 0.3L, 0.0L), 1.0L);
  kappa = min(kappa, CLOSE_PAIR_KAPPA * pow(ECCENTRIC_PAIR_KAPPA / CLOSE_PAIR_KAPPA, part));
  const long double chance = random.number(0.0, 1.0);
  long double cosine = 1.0 - (2.0 * chance);
  if (kappa > 0.001)
  {
    cosine = 1.0 + (log(1.0 - chance + (chance * exp(-2.0 * kappa))) / kappa);
  }
  return acos(min(max(cosine, -1.0L), 1.0L)) * 180.0 / PI;
}

static void describe_pair_star(spaceengine_system &system, star_facts facts, sun &the_sun, bool locked, long double tilt, long double node)
{
  cout << "Star \"" << spaceengine_name(facts.name) << "\" {" << endl;
  spaceengine_setting("ParentBody", "\"" + spaceengine_name(pair_name(system)) + "\"");
  cout << star_settings(facts, the_sun);
  if (locked)
  {
    spaceengine_setting("TidalLocked", "true");
  }
  spaceengine_value("Obliquity", locked ? 0 : tilt, 1, "degrees from the orbit of the two stars");
  spaceengine_value("EqAscendNode", locked ? 0 : node);
}

static void describe_pair(spaceengine_system &system)
{
  own_random random = system_random(system, 2);
  sun &first = system.stars[0].the_sun;
  const bool wide = system.stars.size() > 1;
  sun &second = wide ? system.stars[1].the_sun : first;
  const star_facts first_facts = facts_of(first, false);
  const star_facts second_facts = facts_of(second, !wide);
  const long double distance = wide ? first.getWidePair().distance : first.getSeperation();
  const long double eccentricity = wide ? first.getWidePair().eccentricity : first.getEccentricity();
  const long double years = sqrt(pow3(distance) / (first_facts.mass + second_facts.mass));
  own_random tilts = system_random(system, 3);
  const long double first_tilt = random_star_tilt(tilts, distance, eccentricity);
  const long double first_node = tilts.number(0.0, 360.0);
  const long double second_tilt = random_star_tilt(tilts, distance, eccentricity);
  const long double second_node = tilts.number(0.0, 360.0);
  
  describe_pair_star(system, first_facts, first, is_locked_star(first_facts, distance, eccentricity, years), first_tilt, first_node);
  cout << "}" << endl << endl;
  describe_pair_star(system, second_facts, second, is_locked_star(second_facts, distance, eccentricity, years), second_tilt, second_node);
  open_block("BinaryOrbit");
  spaceengine_setting("RefPlane", "\"Extrasolar\"", 2);
  spaceengine_period(years);
  if (distance < 0.1)
  {
    spaceengine_value("SeparationKm", distance * KM_PER_AU, 2, "km");
  }
  else
  {
    spaceengine_value("Separation", distance, 2, "AU");
  }
  spaceengine_value("Eccentricity", eccentricity, 2);
  spaceengine_value("Inclination", 0, 2);
  spaceengine_value("AscendingNode", 0, 2);
  spaceengine_value("ArgOfPericenter", random.number(0.0, 360.0), 2);
  spaceengine_value("MeanAnomaly", random.number(0.0, 360.0), 2);
  close_block();
  cout << "}" << endl << endl;
}

/*--------------------------------------------------------------------------*/
/* What worlds are made of                                                  */
/*--------------------------------------------------------------------------*/

struct interior
{
  long double hydrogen, helium, ices, carbides, silicates, metals;	// percent of the mass
};

static interior interior_of(planet *the_planet)
{
  interior result = {0, 0, 0, 0, 0, 0};
  const long double mass = the_planet->getMass();
  const long double gas = (mass > 0 && is_gas_planet(the_planet)) ? (the_planet->getGasMass() / mass) * 100.0 : 0.0;
  const long double solid = 100.0 - gas;
  const long double ice = min(max(the_planet->getImf(), 0.0L), 1.0L);
  const long double rock = min(max(the_planet->getRmf(), 0.0L), 1.0L - ice);
  const long double carbon = min(max(the_planet->getCmf(), 0.0L), 1.0L);
  result.helium = gas * HELIUM_SHARE;
  result.hydrogen = gas - result.helium;
  result.ices = solid * ice;
  result.carbides = solid * rock * carbon;
  result.silicates = solid * rock * (1.0 - carbon);
  result.metals = max(solid * (1.0L - ice - rock), 0.0L);
  if (result.metals < 1.0E-9)	// rounding
  {
    result.metals = 0;
  }
  return result;
}

static void describe_interior(const interior &inside)
{
  const struct
  {
    const char *name;
    long double amount;
  } parts[] = {{"Hydrogen", inside.hydrogen}, {"Helium", inside.helium}, {"Ices", inside.ices}, {"Carbides", inside.carbides}, {"Silicates", inside.silicates}, {"Metals", inside.metals}};
  open_block("Interior");
  open_block("Composition", 2);
  for (const auto &part : parts)
  {
    if (part.amount > 0)
    {
      spaceengine_value(part.name, part.amount, 3);
    }
  }
  close_block(2);
  close_block();
}

// SpaceEngine's own rules, from https://spaceengine.org/news/blog170924/
static string class_of(planet *the_planet, const interior &inside)
{
  if (is_gas_planet(the_planet))
  {
    return inside.hydrogen + inside.helium > 25.0 ? "Jupiter" : "Neptune";
  }
  if (the_planet->getRadius() < SMALLEST_ROUND_BODY)
  {
    return "Asteroid";
  }
  if (inside.metals > 50.0)
  {
    return "Ferria";
  }
  if (inside.carbides > 25.0)
  {
    return "Carbonia";
  }
  if (inside.ices > 25.0)
  {
    return "Aquaria";
  }
  return "Terra";
}

static string kind_of(planet *the_planet, bool is_moon)
{
  if (is_moon)
  {
    return is_dwarf_moon(the_planet) ? "DwarfMoon" : "Moon";
  }
  switch (get_body_class(the_planet))
  {
    case bcAsteroid:
      return "Asteroid";
    case bcDwarfPlanet:
      return "DwarfPlanet";
    default:
      return "Planet";
  }
}

/*--------------------------------------------------------------------------*/
/* The color from far away, the same as in the Celestia files. Up close,    */
/* SpaceEngine paints its own surface.                                      */
/*--------------------------------------------------------------------------*/

static string color_of(planet *the_planet)
{
  long double rgb[3] = {0.7, 0.7, 0.7};
  switch (the_planet->getType())
  {
    case tGasGiant:
    case tSubGasGiant:
    case tSubSubGasGiant:
      if (!gas_planet_color(the_planet, rgb))
      {
	return "";
      }
      break;
    case tIce:
      rgb[0] = 1.0; rgb[1] = 0.9; rgb[2] = 0.75;
      break;
    case tWater:
      rgb[0] = 0.75; rgb[1] = 0.75; rgb[2] = 1.0;
      break;
    case tTerrestrial:
      rgb[0] = 0.9; rgb[1] = 0.9; rgb[2] = 0.95;
      break;
    case t1Face:
      rgb[0] = 0.52; rgb[1] = 0.47; rgb[2] = 0.42;
      break;
    case tRock:
    case tIron:
    case tCarbon:
      rgb[0] = 0.52; rgb[1] = 0.47; rgb[2] = 0.42;
      distance_color(the_planet, rgb);
      break;
    case tMartian:
      rgb[0] = 1.0; rgb[1] = 0.75; rgb[2] = 0.7;
      distance_color(the_planet, rgb);
      break;
    case tAsteroids:
      rgb[0] = 0.52; rgb[1] = 0.46; rgb[2] = 0.43;
      break;
    default:
      return "";
  }
  return spaceengine_color(rgb[0], rgb[1], rgb[2]);
}

/*--------------------------------------------------------------------------*/
/* Air and water                                                            */
/*--------------------------------------------------------------------------*/

// SpaceEngine's name of a gas, or empty if it isn't in the list of gases of SpaceEngine's star browser. StarGen counts single atoms (N for N2).
static string gas_symbol(int number)
{
  static const struct
  {
    int number;
    const char *symbol;
  } symbols[] = {{AN_H, "H2"}, {AN_HE, "He"}, {AN_N, "N2"}, {AN_O, "O2"}, {AN_NE, "Ne"}, {17, "Cl2"}, {AN_AR, "Ar"}, {AN_KR, "Kr"}, {AN_XE, "Xe"}, {AN_NH3, "NH3"}, {AN_H2O, "H2O"}, {AN_CO2, "CO2"}, {AN_CH4, "CH4"}};
  for (const auto &entry : symbols)
  {
    if (entry.number == number)
    {
      return entry.symbol;
    }
  }
  return "";
}

static long double gas_share(planet *the_planet, int number)
{
  long double all = 0;
  long double wanted = 0;
  for (int i = 0; i < the_planet->getNumGases(); i++)
  {
    all += the_planet->getGas(i).getSurfPressure();
    if (the_planet->getGas(i).getNum() == number)
    {
      wanted += the_planet->getGas(i).getSurfPressure();
    }
  }
  return all > 0 ? wanted / all : 0;
}

static string gas_name(int number)
{
  for (int i = 0; i < gases.count(); i++)
  {
    if (gases[i].getNum() == number)
    {
      return gases[i].getName();
    }
  }
  return "Unknown gas";
}

static void describe_gases(planet *the_planet)
{
  long double known = 0;
  string others;
  for (int i = 0; i < the_planet->getNumGases(); i++)
  {
    gas a_gas = the_planet->getGas(i);
    if (!gas_symbol(a_gas.getNum()).empty())
    {
      known += a_gas.getSurfPressure();
    }
    else if (gas_share(the_planet, a_gas.getNum()) > CELESTIA_MIN_GAS_FRACTION)
    {
      others += (others.empty() ? "" : ", ") + gas_name(a_gas.getNum()) + " " + number_string(gas_share(the_planet, a_gas.getNum()) * 100.0) + "%";
    }
  }
  if (known <= 0)
  {
    return;
  }
  open_block("Composition", 2);
  if (!others.empty())
  {
    cout << "            // Gases that SpaceEngine doesn't have: " << others << endl;
  }
  for (int i = 0; i < the_planet->getNumGases(); i++)
  {
    gas a_gas = the_planet->getGas(i);
    if (!gas_symbol(a_gas.getNum()).empty() && a_gas.getSurfPressure() > 0)
    {
      spaceengine_value(gas_symbol(a_gas.getNum()), a_gas.getSurfPressure() / known * 100.0, 3);
    }
  }
  close_block(2);
}

// The closest of the atmospheres that come with SpaceEngine. This is about the color of the sky, and is our own choice.
static string atmosphere_model(planet *the_planet, string planet_class, long double pressure)
{
  if (is_gas_planet(the_planet))
  {
    return planet_class;	// it has a Jupiter and a Neptune
  }
  if (gas_share(the_planet, 17) > 0.01)
  {
    return "Chlorine";
  }
  if (the_planet->getSurfTemp() < 150.0)
  {
    return pressure < 0.01 ? "Pluto" : "Titan";
  }
  if (the_planet->getType() == tVenusian || the_planet->getGreenhouseEffect())
  {
    return "Venus";
  }
  if (pressure < 0.1)
  {
    return "Mars";
  }
  return pressure > 10.0 ? "Thick" : "Earth";
}

// How much warmer the air makes a world than SpaceEngine would without it, from its light and albedo
static long double greenhouse_warming(planet *the_planet, sun &the_sun)
{
  const long double luminosity = the_sun.getIsCircumbinary() ? the_sun.getCombinedLuminosity() : the_sun.getLuminosity();
  const long double absorbed = max(1.0L - get_albedos(the_planet).bond, 0.0L);
  return max(the_planet->getSurfTemp() - (SUN_EQUILIBRIUM_TEMP_AT_1_AU * pow1_4(luminosity * absorbed) / sqrt(the_planet->getA())), 0.0L);
}

static void describe_ocean(planet *the_planet)
{
  // StarGen's hydrosphere is liquid water, and ice is counted apart
  if (the_planet->getHydrosphere() < MIN_OCEAN || the_planet->getSurfPressure() / EARTH_SURF_PRES_IN_MILLIBARS < MIN_ATMOSPHERE)
  {
    spaceengine_setting("NoOcean", "true");
    return;
  }
  open_block("Ocean");
  spaceengine_value("Depth", OCEAN_DEPTH * min(the_planet->getHydrosphere(), 1.0L), 2, "km, a guess from how much is covered");
  open_block("Composition", 2);
  if (the_planet->getType() == tOil)
  {
    spaceengine_value("C8H18", 100, 3);
  }
  else
  {
    spaceengine_value("H2O", 96.5, 3);
    spaceengine_value("NaCl", 3.5, 3);
  }
  close_block(2);
  close_block();
}

static void describe_air(planet *the_planet, sun &the_sun, string planet_class)
{
  const long double pressure = the_planet->getSurfPressure() / EARTH_SURF_PRES_IN_MILLIBARS;
  const bool gas_planet = is_gas_planet(the_planet);
  if (!gas_planet && !(pressure >= MIN_ATMOSPHERE))
  {
    spaceengine_setting("NoClouds", "true");
    spaceengine_setting("NoAtmosphere", "true");
    spaceengine_setting("NoAurora", "true");
    return;
  }
  if (!gas_planet)	// SpaceEngine makes the clouds of gas planets
  {
    if (the_planet->getCloudCover() > 0)
    {
      open_block("Clouds");
      spaceengine_value("Coverage", min(the_planet->getCloudCover(), 1.0L), 2);
      close_block();
    }
    else
    {
      spaceengine_setting("NoClouds", "true");
    }
  }
  open_block("Atmosphere");
  spaceengine_setting("Model", "\"" + atmosphere_model(the_planet, planet_class, pressure) + "\"", 2);
  if (!gas_planet)	// those have no surface
  {
    spaceengine_value("Pressure", pressure, 2, "atmospheres");
    spaceengine_value("Greenhouse", greenhouse_warming(the_planet, the_sun), 2, "Kelvin");
  }
  describe_gases(the_planet);
  close_block();
}

// Air that people can breathe needs plants to make its oxygen. Nothing is said if the gases aren't known.
static void describe_life(planet *the_planet)
{
  if (the_planet->getNumGases() > 0 && !is_gas_planet(the_planet) && breathability(the_planet) == BREATHABLE)
  {
    open_block("Life");
    spaceengine_setting("Class", "\"Organic\"", 2);
    spaceengine_setting("Type", "\"Multicellular\"", 2);
    spaceengine_setting("Biome", the_planet->getHydrosphere() < 1.0 ? "\"Marine/Terrestrial\"" : "\"Marine\"", 2);
    spaceengine_setting("Panspermia", "false", 2);
    close_block();
  }
  else if (the_planet->getNumGases() > 0 || the_planet->getSurfPressure() <= 0)
  {
    spaceengine_setting("NoLife", "true");
  }
}

static void describe_rings(planet *the_planet)
{
  if (!has_rings(the_planet))
  {
    spaceengine_setting("NoRings", "true");
    return;
  }
  cout << "    // " << ring_description(the_planet) << (ring_parts(the_planet).empty() ? "" : ": " + ring_parts(the_planet)) << endl;
  cout << "    // Optical depth: " << ring_opacity(the_planet) << endl;
  open_block("Rings");
  spaceengine_value("InnerRadius", the_planet->getRingInner(), 2, "km");
  spaceengine_value("OuterRadius", the_planet->getRingOuter(), 2, "km");
  // How much light the densest part stops. A catalog that works in the game has 0.0001 for the rings of Jupiter, which are fainter still.
  const string depth = ring_opacity(the_planet);
  const size_t last_number = depth.find_last_of(' ');
  const long double densest = strtold(depth.substr(last_number == string::npos ? 0 : last_number + 1).c_str(), NULL);
  spaceengine_value("Density", max(1.0L - exp(-densest), 0.0001L), 2);
  close_block();
}

/*--------------------------------------------------------------------------*/
/* Orbits                                                                   */
/*--------------------------------------------------------------------------*/

static long double full_circle(long double angle)
{
  angle = fmod(angle, 360.0L);
  return angle < 0 ? angle + 360.0 : angle;
}

// StarGen's inclinations can be a bit below 0, which is the same as a bit above 0 with the node on the other side
static void tidy_plane(long double &inclination, long double &node)
{
  inclination = full_circle(inclination);
  if (inclination > 180.0)
  {
    inclination = 360.0 - inclination;
    node += 180.0;
  }
  node = full_circle(node);
}

static void describe_orbit(planet *the_planet, sun &the_sun, bool is_moon)
{
  long double inclination = the_planet->getInclination();
  long double node = the_planet->getAscendingNode();
  tidy_plane(inclination, node);
  open_block("Orbit");
  spaceengine_setting("RefPlane", !is_moon && the_sun.getIsCircumbinary() ? "\"Extrasolar\"" : "\"Equator\"", 2);
  if (is_moon)
  {
    spaceengine_value("PeriodDays", the_planet->getOrbPeriod(), 2, "days");
    spaceengine_value("SemiMajorAxisKm", the_planet->getMoonA() * KM_PER_AU, 2, "km");
    spaceengine_value("Eccentricity", the_planet->getMoonE(), 2);
  }
  else
  {
    spaceengine_period(the_planet->getOrbPeriod() / DAYS_IN_A_JULIAN_YEAR);
    spaceengine_value("SemiMajorAxis", the_planet->getA(), 2, "AU");
    spaceengine_value("Eccentricity", the_planet->getE(), 2);
  }
  spaceengine_value("Inclination", inclination, 2);
  spaceengine_value("AscendingNode", node, 2);
  spaceengine_value("LongOfPericenter", the_planet->getLongitudeOfPericenter(), 2);
  spaceengine_value("MeanLongitude", the_planet->getMeanLongitude(), 2);
  close_block();
}

// SpaceEngine measures the axis from the same plane as the orbit, not from the orbit
static void describe_rotation(planet *the_planet)
{
  const bool locked = (int)the_planet->getDay() == (int)(the_planet->getOrbPeriod() * 24.0) && !the_planet->getResonantPeriod();
  long double obliquity = the_planet->getInclination() + (locked ? 0.0 : the_planet->getAxialTilt());
  long double node = the_planet->getAscendingNode();
  tidy_plane(obliquity, node);
  if (locked)
  {
    spaceengine_setting("TidalLocked", "true");
  }
  else
  {
    spaceengine_value("RotationPeriod", the_planet->getDay(), 1, "hours");
  }
  spaceengine_value("Obliquity", obliquity);
  spaceengine_value("EqAscendNode", node);
  if (!locked)
  {
    spaceengine_value("RotationOffset", the_planet->getMeanLongitude());
  }
}

/*--------------------------------------------------------------------------*/
/* Planets and moons                                                        */
/*--------------------------------------------------------------------------*/

static void describe_facts(planet *the_planet)
{
  const bool gas_planet = is_gas_planet(the_planet);
  fact("StarGen's type", type_string(the_planet));
  fact("ESI", toString(the_planet->getEsi()));
  fact("SPH", toString(the_planet->getSph()));
  fact("HZD", toString(the_planet->getHzd()));
  fact("HZC", toString(the_planet->getHzc()));
  fact("HZA", toString(the_planet->getHza()));
  fact("Density", toString(the_planet->getDensity()), "grams/cc");
  fact("Escape velocity", toString(the_planet->getEscVelocity() / CM_PER_KM), "km/sec");
  if (gas_planet)
  {
    fact("Estimated temperature", toString(the_planet->getEstimatedTemp() - FREEZING_POINT_OF_WATER), "degrees Celsius");
    return;
  }
  fact("Surface gravity", toString(the_planet->getSurfGrav()), "Earth gees");
  fact("Surface temperature", toString(the_planet->getSurfTemp() - FREEZING_POINT_OF_WATER), "degrees Celsius");
  if (has_noticeable_tides(the_planet))
  {
    fact("Tidal heating", toString(the_planet->getTidalHeat(), 3), "watts/m2, " + tidal_heat_effect(the_planet));
  }
  if (the_planet->getIceShell() > 0.0)
  {
    fact("Ocean under the ice", hidden_ocean_description(the_planet));
  }
  fact("Hydrosphere percentage", toString(the_planet->getHydrosphere() * 100.0));
  fact("Ice cover percentage", toString(the_planet->getIceCover() * 100.0));
  fact("Cloud cover percentage", toString(the_planet->getCloudCover() * 100.0));
  if (the_planet->getNumGases() > 0)
  {
    fact("Air", breathability_phrase[breathability(the_planet)]);
  }
}

static void describe_world(planet *the_planet, string parent, sun &the_sun, bool is_moon)
{
  const interior inside = interior_of(the_planet);
  const string planet_class = class_of(the_planet, inside);
  const world_albedos albedos = get_albedos(the_planet);
  const string color = color_of(the_planet);
  
  cout << kind_of(the_planet, is_moon) << " \"" << world_name(the_planet) << "\" {" << endl;
  spaceengine_setting("ParentBody", "\"" + parent + "\"");
  spaceengine_setting("Class", "\"" + planet_class + "\"");
  spaceengine_mass(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES);
  spaceengine_value("Radius", the_planet->getEquatrorialRadius(), 1, "km");
  if (the_planet->getOblateness() > 0)
  {
    spaceengine_value("Oblateness", the_planet->getOblateness());
  }
  if (the_sun.getAge() > 0)
  {
    spaceengine_value("Age", the_sun.getAge() / 1.0E9, 1, "billion years, the same as the star");
  }
  spaceengine_value("AlbedoBond", albedos.bond);
  spaceengine_value("AlbedoGeom", albedos.geometric);
  if (!color.empty())
  {
    spaceengine_setting("Color", color);
  }
  describe_facts(the_planet);
  describe_interior(inside);
  describe_life(the_planet);
  if (!is_gas_planet(the_planet))
  {
    describe_ocean(the_planet);
  }
  describe_air(the_planet, the_sun, planet_class);
  describe_rings(the_planet);
  spaceengine_setting("NoCometTail", "true");
  describe_orbit(the_planet, the_sun, is_moon);
  describe_rotation(the_planet);
  cout << "}" << endl << endl;
}

static void describe_star_facts(sun &the_sun)
{
  cout << "// " << spaceengine_name(the_sun.getDesignation());
  if (spaceengine_name(the_sun.getName()) != spaceengine_name(the_sun.getDesignation()))
  {
    cout << ", " << the_sun.getName();
  }
  cout << endl;
  cout << "//   Mass: " << toString(the_sun.getMass()) << " solar masses" << endl;
  cout << "//   Luminosity: " << toString(the_sun.getLuminosity()) << endl;
  cout << "//   Temperature: " << toString(the_sun.getEffTemp()) << " Kelvin" << endl;
  if (the_sun.hasMetallicity())
  {
    cout << "//   Metallicity: " << metallicity_string(the_sun) << endl;
  }
  if (the_sun.getAge() > 0)
  {
    cout << "//   Age: " << toString(the_sun.getAge() / 1.0E9) << " billion years" << endl;
  }
  if (the_sun.getIsCircumbinary())
  {
    cout << "//   Second star: " << toString(the_sun.getSecondaryMass()) << " solar masses, " << toString(the_sun.getSeperation()) << " AU away, with an orbital eccentricity of " << toString(the_sun.getEccentricity()) << endl;
  }
  else if (the_sun.getWidePair().known)
  {
    cout << "//   Companion star: ";
    if (!the_sun.getWidePair().companion.empty())
    {
      cout << spaceengine_name(the_sun.getWidePair().companion) << ", ";
    }
    cout << toString(the_sun.getWidePair().distance) << " AU away, with an orbital eccentricity of " << toString(the_sun.getWidePair().eccentricity) << endl;
  }
  cout << "//   Habitable zone: " << toString(habitable_zone_distance(the_sun, RECENT_VENUS, 1.0)) << " AU to " << toString(habitable_zone_distance(the_sun, EARLY_MARS, 1.0)) << " AU" << endl;
}

static void describe_header(spaceengine_system &system, bool do_gases, const vector<string> &names)
{
  cout << "// Stargen - " << stargen_revision << "; seed=" << system.seed << endl;
  if (!spaceengine_pak)
  {
    cout << "// This file goes into SpaceEngine's addons/catalogs/planets folder." << endl;
  }
  if (system.real_star)
  {
    cout << "// SpaceEngine needs to have " << spaceengine_name(pair_name(system)) << " already. If it doesn't, put these lines into a file in" << endl;
    cout << "// addons/catalogs/stars, without the slashes in front of them, and fill in its real place." << endl;
    cout << "//" << endl;
    print_commented(place_entry(system));
  }
  else
  {
    cout << "// The stars catalog that comes with it says where this system is." << endl;
  }
  if (!names.empty() && !spaceengine_pak)
  {
    cout << "//" << endl << "// These files belong to it, and go into the same folder:" << endl;
    for (const string &name : names)
    {
      cout << "//   " << name << endl;
    }
  }
  if (!do_gases)
  {
    cout << "//" << endl << "// Without -g, there are no gases in this file, and SpaceEngine makes them up." << endl;
  }
  for (spaceengine_star &a_star : system.stars)
  {
    cout << "//" << endl;
    describe_star_facts(a_star.the_sun);
  }
  cout << endl;
}

void spaceengine_describe_system(spaceengine_system &system, bool do_gases, bool do_moons, string title)
{
  use_names_of(system);
  const string name = spaceengine_name(pair_name(system));
  if (!described_systems.insert(name).second)
  {
    cerr << "There is a " << name << " already, so another one is left out. SpaceEngine can't have two." << endl;
    return;
  }
  if (common_title.empty())
  {
    if (spaceengine_pak && title.length() > 4 && title.substr(title.length() - 4) == ".pak")
    {
      title = title.substr(0, title.length() - 4);
    }
    common_title = allowed_name(title.empty() ? name : title);
    if (spaceengine_pak)
    {
      next_pak();
    }
  }
  vector<string> main_blocks, asteroids, comets, names;
  main_blocks.push_back("");	// for the header, which needs the names of the other files
  if (!system.real_star && is_pair(system))
  {
    main_blocks.push_back(output_of([&] { describe_pair(system); }));
  }
  
  for (spaceengine_star &a_star : system.stars)
  {
    sun &the_sun = a_star.the_sun;
    const string star_name = the_sun.getDesignation();
    // Some of the functions that are used here look at this
    the_sun_clone = the_sun;
    if (a_star.planets == NULL)
    {
      main_blocks.push_back("// " + spaceengine_name(star_name) + " has no planets.\n\n");
      continue;
    }
    for (planet *the_planet = a_star.planets; the_planet != NULL; the_planet = the_planet->next_planet)
    {
      const string text = output_of([&] { describe_world(the_planet, spaceengine_name(star_name), the_sun, false); });
      (get_body_class(the_planet) == bcAsteroid ? asteroids : main_blocks).push_back(text);
      vector<string> dwarf_moons;
      if (do_moons)
      {
	for (planet *moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
	{
	  const string moon_text = output_of([&] { describe_world(moon, world_name(the_planet), the_sun, true); });
	  (is_dwarf_moon(moon) ? dwarf_moons : main_blocks).push_back(moon_text);
	}
      }
      // "Hadeus - b dwarf moons", without the system's name twice
      const string system_name = spaceengine_name(pair_name(system)) + " ";
      string short_name = world_name(the_planet);
      if (short_name.compare(0, system_name.length(), system_name) == 0)
      {
	short_name = short_name.substr(system_name.length());
      }
      write_files(system, short_name + " dwarf moons", dwarf_moons, 0, 1, names);
    }
    for (const string &block : blocks_of(output_of([&] { spaceengine_describe_belts(a_star.planets, star_name); })))
    {
      (block.compare(0, 11, "DwarfPlanet") == 0 ? main_blocks : asteroids).push_back(block);
    }
    for (const string &block : blocks_of(output_of([&] { spaceengine_describe_comets(a_star.planets, star_name); })))
    {
      comets.push_back(block);
    }
  }
  write_files(system, "asteroids", asteroids, 0, 1, names);
  write_files(system, "comets", comets, 0, 1, names);
  
  main_blocks[0] = output_of([&] { describe_header(system, do_gases, names); });
  if (!system.real_star)
  {
    star_entries.push_back(output_of([&] { describe_place(system); }));
  }
  if (spaceengine_pak)
  {
    write_files(system, "", main_blocks, 0, 1, names);
    return;
  }
  file_starts.push_back(file_title(system, "") + " - ");
  
  // Few systems need more than stdout for the rest
  size_t written = 0;
  if (lines_in_stdout == 0 || lines_in_stdout + count_lines(main_blocks) <= MOST_LINES)
  {
    while (written < main_blocks.size() && lines_in_stdout + count_lines(main_blocks[written]) < MOST_LINES)
    {
      cout << main_blocks[written];
      lines_in_stdout += count_lines(main_blocks[written]);
      written++;
    }
    if (written < main_blocks.size())
    {
      cout << "// This goes on in " << file_title(system, "planets 2.sc") << endl;
      lines_in_stdout = MOST_LINES;
    }
  }
  write_files(system, "planets", main_blocks, written, written > 0 ? 2 : 1, names);
  
  if (!names.empty())
  {
    cerr << "Files for " << spaceengine_name(pair_name(system)) << " beside the main one" << (spaceengine_folder.empty() ? "" : ", in " + spaceengine_folder) << ":" << endl;
    for (const string &name : names)
    {
      cerr << "  " << name << endl;
    }
  }
}

void spaceengine_finish()
{
  if (described_systems.empty())
  {
    return;
  }
  int number = 1;
  for (size_t i = 0; i < star_entries.size(); number++)
  {
    string text;
    int lines = 0;
    while (i < star_entries.size() && lines + count_lines(star_entries[i]) <= MOST_LINES)
    {
      text += star_entries[i];
      lines += count_lines(star_entries[i]);
      i++;
    }
    const string name = common_title + " - stars" + (number > 1 ? " " + toString(number) : "") + ".sc";
    write_file(name, text, "stars");
    if (!spaceengine_pak)
    {
      cerr << "Wrote " << in_folder(name) << ". This one goes into SpaceEngine's addons/catalogs/stars folder, and all others into addons/catalogs/planets." << endl;
    }
  }
  if (spaceengine_pak)
  {
    if (!the_pak.close())
    {
      pak_problem();
    }
    for (const string &name : paks)
    {
      cerr << "Wrote " << in_folder(name) << ". It goes into SpaceEngine's addons folder as it is." << endl;
    }
  }
  else
  {
    warn_about_old_files();
  }
  if (star_entries.size() < described_systems.size())
  {
    cerr << (star_entries.empty() ? "There is no stars catalog" : "The stars catalog leaves some stars out") << ", because SpaceEngine needs to have those stars already." << endl;
  }
}
