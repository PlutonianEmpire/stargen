#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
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
#include "rings.h"
#include "spaceengine.h"
#include "stargen.h"
#include "utils.h"

using namespace std;

/*--------------------------------------------------------------------------*/
/* Catalogs for SpaceEngine (-SE and -SEs).                                 */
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
#define SMALLEST_ROUND_BODY	200.0	/* km. SpaceEngine calls smaller moons DwarfMoon and their class Asteroid. */
/* Of the hydrogen and helium that the Sun formed from, by mass: 0.2703 / (0.7154 + 0.2703). Asplund et al. 2009
   (arXiv:0909.0948), table 4. */
#define HELIUM_SHARE		0.2742
/* km for an ocean that covers everything. Our own choice: 71% then gives 8.3 km. */
#define OCEAN_DEPTH		11.7
#define SUN_EFF_TEMP		5772.0	/* Kelvin, IAU 2015 */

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
  text += star_line("RadSol", number_string(sqrt(facts.luminosity) * pow(SUN_EFF_TEMP / facts.temperature, 2.0)));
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

void spaceengine_describe_place(spaceengine_system &system)
{
  use_names_of(system);
  cout << "// Stargen - " << stargen_revision << "; seed=" << system.seed << endl;
  cout << "// This file goes into SpaceEngine's addons/catalogs/stars folder. The one from -SE goes into addons/catalogs/planets." << endl;
  if (system.real_star)
  {
    cout << "// " << spaceengine_name(pair_name(system)) << " is a real star, so SpaceEngine should have it already and this file isn't needed." << endl;
    cout << "// If SpaceEngine doesn't have it, take away the slashes below and fill in its real place." << endl;
    print_commented(place_entry(system));
  }
  else
  {
    cout << "// The place (RA, Dec and Dist) is made up. Change it to put the system somewhere else." << endl;
    cout << place_entry(system);
  }
  cout << endl;
}

/*--------------------------------------------------------------------------*/
/* Both stars of a pair. The second one has their orbit, in a BinaryOrbit   */
/* block, and SpaceEngine works out from their masses how each goes around  */
/* the middle. That block isn't in the manual, but it is in catalogs that   */
/* work in the game. Separation is the semi-major axis of the whole         */
/* orbit. StarGen doesn't know how the orbit is tilted, so it is in the     */
/* same plane as the stars' equators, which the planets' orbits are         */
/* measured from. Where the stars are in their orbit is made up.            */
/*--------------------------------------------------------------------------*/

static void describe_pair_star(spaceengine_system &system, star_facts facts, sun &the_sun)
{
  cout << "Star \"" << spaceengine_name(facts.name) << "\" {" << endl;
  spaceengine_setting("ParentBody", "\"" + spaceengine_name(pair_name(system)) + "\"");
  cout << star_settings(facts, the_sun);
  spaceengine_value("Obliquity", 0);
  spaceengine_value("EqAscendNode", 0);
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
  
  describe_pair_star(system, first_facts, first);
  cout << "}" << endl << endl;
  describe_pair_star(system, second_facts, second);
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
    return the_planet->getRadius() < SMALLEST_ROUND_BODY ? "DwarfMoon" : "Moon";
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

void spaceengine_describe_system(spaceengine_system &system, bool do_gases, bool do_moons)
{
  use_names_of(system);
  cout << "// Stargen - " << stargen_revision << "; seed=" << system.seed << endl;
  cout << "// This file goes into SpaceEngine's addons/catalogs/planets folder." << endl;
  if (system.real_star)
  {
    cout << "// SpaceEngine should have " << spaceengine_name(pair_name(system)) << " already, so no other file is needed. If it doesn't, see StarGen's option -SEs." << endl;
  }
  else
  {
    cout << "// It needs a second file in addons/catalogs/stars, with these lines without the slashes in front of them." << endl;
    cout << "// StarGen writes that file too, with -SEs instead of -SE, the same other options, and -s" << system.seed << "." << endl;
    cout << "// The place (RA, Dec and Dist) is made up, so change it as you like." << endl;
    cout << "//" << endl;
    print_commented(place_entry(system));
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
  if (!system.real_star && is_pair(system))
  {
    describe_pair(system);
  }
  
  for (spaceengine_star &a_star : system.stars)
  {
    sun &the_sun = a_star.the_sun;
    const string star_name = the_sun.getDesignation();
    // Some of the functions that are used here look at this
    the_sun_clone = the_sun;
    if (a_star.planets == NULL)
    {
      cout << "// " << spaceengine_name(star_name) << " has no planets." << endl << endl;
      continue;
    }
    for (planet *the_planet = a_star.planets; the_planet != NULL; the_planet = the_planet->next_planet)
    {
      describe_world(the_planet, spaceengine_name(star_name), the_sun, false);
      if (do_moons)
      {
	for (planet *moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
	{
	  describe_world(moon, world_name(the_planet), the_sun, true);
	}
      }
    }
    spaceengine_describe_belts(a_star.planets, star_name);
    spaceengine_describe_comets(a_star.planets, star_name);
  }
}
