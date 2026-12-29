#include "comets.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include "accrete.h"
#include "belts.h"
#include "const.h"
#include "display.h"
#include "enviro.h"
#include "own_random.h"
#include "spaceengine.h"
#include "planets.h"
#include "stargen.h"
#include "utils.h"

using namespace std;

/*--------------------------------------------------------------------------*/
/* Comets, for the -comets option                                           */
/*                                                                          */
/* WHERE THEY COME FROM                                                     */
/* Short-period comets come from the scattered disc beyond the Kuiper belt. */
/* The innermost planet that can throw comets around keeps them on orbits   */
/* that end near its own, as Jupiter does (Nesvorny et al. 2017,            */
/* arXiv:1706.07447, who define them by a Tisserand parameter of 2 to 3).   */
/* A system without a Kuiper belt outside such a planet has none.           */
/*                                                                          */
/* Halley-type and long-period comets come from the Oort cloud, from all    */
/* directions. Planets fill an Oort cloud if they throw bodies out instead  */
/* of colliding with them, are quick enough, and are light enough to do it  */
/* gently: equations 1, 2, 6 and 7 of Wyatt et al. 2017 (arXiv:1610.00714). */
/* In the Solar System, Uranus and Neptune do that. Heavy planets such as   */
/* Jupiter throw nearly everything out for good. A companion star nearby    */
/* leaves no room for an Oort cloud.                                        */
/*                                                                          */
/* Interstellar comets were thrown out by the planets of other stars, so    */
/* any star can have one passing by.                                        */
/*                                                                          */
/* THEIR ORBITS                                                             */
/* These match the orbits of 1713 real comets (Rocher 2007, VizieR catalog  */
/* B/comets, version of 2024-09-22). Short-period comets: farthest point    */
/* 0.91 to 1.9 times Jupiter's distance with a median of 1.05, median       */
/* inclination 11.5 degrees. Long-period comets: more of them have a large  */
/* perihelion distance than a small one, roughly linearly (Boe et al. 2019, */
/* arXiv:1905.13458), and 40% are on slightly hyperbolic orbits, because    */
/* planets pulled on them (32% in Boe et al.). That pull is in proportion   */
/* to a planet's mass / distance (Wyatt et al. 2017, appendix A).           */
/* Interstellar comets come at about 40 to 50 km/s (Hopkins et al. 2025,    */
/* arXiv:2402.04904), which makes their orbits clearly hyperbolic.          */
/*                                                                          */
/* Distances from the star are those with the same light as in the Solar    */
/* System, because comets are only active where their ice turns to gas.     */
/*                                                                          */
/* THEIR NUCLEI                                                             */
/* The number of comets of each size: Snodgrass et al. 2011                 */
/* (arXiv:1101.4228) for short periods and Boe et al. 2019 for the others.  */
/* Albedos of 0.040 +- 0.011: Knight et al. 2023 (arXiv:2304.09309).        */
/* Densities of 0.48 +- 0.22 g/cc: Groussin et al. 2019 (arXiv:1905.01156). */
/*                                                                          */
/* THE COLORS OF THEIR TAILS                                                */
/* Dust reflects the light of the star, a bit redder than it was (Jewitt    */
/* 2015, arXiv:1510.07069). Gas tails are blue from ionized carbon monoxide */
/* (Strom et al. 2020, arXiv:2007.09155), with the bands of Rousselot et    */
/* al. 2024 (arXiv:2311.05700). Red stars make these bands glow less. Close */
/* to the star the dust also gives off sodium, which glows orange. It is    */
/* seen within 0.8 AU of the Sun (Aravind et al. 2023, arXiv:2311.10493),   */
/* and was strong in comet NEOWISE (Bischoff & Mugrauer 2021,               */
/* arXiv:2105.02193). Few comets are active enough to have a gas tail far   */
/* from the Sun, but some with a lot of carbon monoxide are bright blue     */
/* (Cochran & McKay 2018, arXiv:1801.01199).                                */
/*                                                                          */
/* The head is green from C2, which sunlight destroys before it gets to the */
/* tail (Borsovszky et al. 2021, PNAS 118, e2113315118). Comets with little */
/* C2 are 37% of the short-period ones and 18.5% of the others (Cochran et  */
/* al. 2012, arXiv:1112.4770). Two of the two known interstellar comets had */
/* little C2.                                                               */
/*                                                                          */
/* Spectra become colors with the eye's response in Wyman et al. 2013       */
/* (Journal of Computer Graphics Techniques 2, 2).                          */
/*                                                                          */
/* Our own estimates: how many comets of each kind a page shows, the chance */
/* of an interstellar one, how much dust and gas comets have, the distances */
/* where sodium wins and where gas tails fade, and the lengths of days.     */
/*--------------------------------------------------------------------------*/

#define COMET_ACTIVE_LIMIT	3.0	/* AU from the Sun, where water ice begins to turn to gas quickly */
#define COMET_SHORT_LIMIT	2.5	/* short-period comets are only easy to see closer in */
#define COMET_SHORT_NEAREST	0.4	/* AU; nearly all in B/comets stay farther out */
#define COMET_SUNGRAZER		0.005	/* AU; about the Sun's radius, such as C/2011 W3 (Lovejoy) */
#define COMET_SHORT_SHARE	0.45	/* of the comets that a page shows for a system like ours */
#define COMET_HALLEY_SHARE	0.10
#define COMET_LONG_SHARE	0.45
#define COMET_INTERSTELLAR	0.25	/* chance that one is passing by */
#define COMET_USUAL_BELT	0.02	/* Earth masses; our Kuiper belt */
#define COMET_POOR_CLOUD	0.3	/* what is left of an Oort cloud when only heavy planets filled it */
#define COMET_CLOUD_ROOM	2000.0	/* AU; a companion star that is closer leaves no Oort cloud */
#define COMET_KICK		6.4E-4	/* 1/AU; the usual pull of Jupiter, from the hyperbolic orbits in B/comets */
#define COMET_NEW_SHARE		0.6	/* long-period comets that come for the first time */
#define COMET_LEAST_DIAMETER	1.0	/* km */
#define COMET_MOST_DIAMETER	75.0	/* km; Hale-Bopp */
#define COMET_BREAK		2.8	/* km; Boe et al. 2019 */
#define COMET_SMALL_POWER	0.35	/* 5 times their slope in magnitudes */
#define COMET_LONG_POWER	3.6
#define COMET_SHORT_POWER	1.92	/* Snodgrass et al. 2011 */
#define COMET_DUST_TO_GAS	1.2	/* brightness of the dust tail / gas tail, 1 AU from the Sun */
#define COMET_DUST_SPREAD	0.9	/* natural log */
#define COMET_FAINT_TAIL	0.15	/* of the light of both tails; less can't be seen next to the other one */
#define COMET_BLUE_CHANCE	0.03	/* comets with much carbon monoxide and little dust */
#define COMET_SODIUM_LIMIT	0.4	/* AU */
#define COMET_GREEN_LIMIT	2.5	/* AU */
#define J2000_DATE		2451545.0
#define DAYS_PER_CENTURY	36525.0
#define SUN_COLOR_TEMP		5772.0

bool do_comets = false;
int comets_arg = DEFAULT_COMETS;

static map<planet *, comet_family> comets_of_planets;

static long double star_light(sun &the_sun)
{
  return the_sun.getIsCircumbinary() ? the_sun.getCombinedLuminosity() : the_sun.getLuminosity();
}

static long double star_temperature(sun &the_sun)
{
  return the_sun.getIsCircumbinary() ? the_sun.getCombinedEffTemp() : the_sun.getEffTemp();
}

/*--------------------------------------------------------------------------*/
/* Orbits                                                                   */
/*--------------------------------------------------------------------------*/

static long double farthest_distance(const comet &a_comet)
{
  return a_comet.q * (1.0 + a_comet.e) / (1.0 - a_comet.e);
}

// In years. For a hyperbolic orbit, this is what Celestia needs to know the comet's speed.
static long double orbit_years(const comet &a_comet, sun &the_sun)
{
  return sqrt(pow3(a_comet.q / fabs(1.0 - a_comet.e)) / star_mass(the_sun));
}

static bool comes_back(const comet &a_comet)
{
  return a_comet.e < 1.0;
}

// Compared with the planet that steers the comet
static long double tisserand(const comet &a_comet, long double planet_a)
{
  long double a = a_comet.q / (1.0 - a_comet.e);
  return (planet_a / a) + (2.0 * cos(a_comet.inclination * PI / 180.0) * sqrt((1.0 - (a_comet.e * a_comet.e)) * a / planet_a));
}

// 10 digits are what the Celestia file has, so that its period fits its distances. Never exactly 1,
// because Celestia can't draw parabolic orbits.
static void set_eccentricity(comet &a_comet, long double e)
{
  e = round(e * 1.0E10) / 1.0E10;
  if (fabs(e - 1.0) < 1.0E-7)
  {
    e = e < 1.0 ? 1.0 - 1.0E-7 : 1.0 + 1.0E-7;
  }
  a_comet.e = e;
}

/*--------------------------------------------------------------------------*/
/* Dates. This is the Gregorian calendar, from Meeus, Astronomical          */
/* Algorithms, chapter 7.                                                   */
/*--------------------------------------------------------------------------*/

struct calendar_date
{
  int year;
  int month;
  int day;
};

static calendar_date to_date(long double julian_day)
{
  long z = (long)floor(julian_day + 0.5);
  long century = (long)((z - 1867216.25L) / 36524.25L);
  long a = z + 1 + century - (century / 4);
  long b = a + 1524;
  long c = (long)((b - 122.1L) / 365.25L);
  long d = (long)(365.25L * c);
  long e = (long)((b - d) / 30.6001L);
  calendar_date date;
  date.day = (int)(b - d - (long)(30.6001L * e));
  date.month = (int)(e < 14 ? e - 1 : e - 13);
  date.year = (int)(date.month > 2 ? c - 4716 : c - 4715);
  return date;
}

static string date_string(long double julian_day)
{
  static const char *months[] = {"Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
  calendar_date date = to_date(julian_day);
  stringstream ss;
  ss << date.year << " " << months[date.month - 1] << " " << date.day;
  return ss.str();
}

/*--------------------------------------------------------------------------*/
/* Names                                                                    */
/*                                                                          */
/* The IAU names a comet that has come back, or that takes less than 200    */
/* years, with a number and P ("1P"), and an interstellar one with a number */
/* and I ("2I"). Others get C/, the year, a letter for the half of the      */
/* month and a number ("C/2023 A3"). See                                    */
/* https://docs.minorplanetcenter.net/mpc-ops-docs/designations/            */
/* That date is when a comet was found. Here it is the perihelion date.     */
/*--------------------------------------------------------------------------*/

static string half_month(long double julian_day)
{
  static const string letters = "ABCDEFGHJKLMNOPQRSTUVWXY";	// without I
  calendar_date date = to_date(julian_day);
  stringstream ss;
  ss << "C/" << date.year << " " << letters[((date.month - 1) * 2) + (date.day > 15 ? 1 : 0)];
  return ss.str();
}

static void name_comets(vector<comet> &comets)
{
  int periodic = 0;
  int interstellar = 0;
  map<string, int> found;
  for (size_t i = 0; i < comets.size(); i++)
  {
    stringstream ss;
    if (comets[i].kind == cometInterstellar)
    {
      ss << ++interstellar << "I";
    }
    else if (comets[i].name == "P")
    {
      ss << ++periodic << "P";
    }
    else
    {
      string half = half_month(comets[i].perihelion_date);
      ss << half << ++found[half];
    }
    comets[i].name = ss.str();
  }
}

// With the star in front, like the names of planets, such as "Hadeus 1P"
static string full_name(const comet_family &family, const comet &a_comet, sun &the_sun)
{
  if (family.known || the_sun.getDesignation().empty())
  {
    return a_comet.name;
  }
  return the_sun.getDesignation() + " " + a_comet.name;
}

// Celestia uses / between a star and its planets, so its own comets have a space there
static string celestia_comet_name(string name)
{
  replace(name.begin(), name.end(), '/', ' ');
  return name;
}

static string kind_name(comet_kind kind)
{
  switch (kind)
  {
    case cometShort:
      return "Short-period";
    case cometHalley:
      return "Halley-type";
    case cometLong:
      return "Long-period";
    default:
      return "Interstellar";
  }
}

/*--------------------------------------------------------------------------*/
/* Colors                                                                   */
/*--------------------------------------------------------------------------*/

struct light
{
  long double x;
  long double y;
  long double z;
  light() : x(0), y(0), z(0) {}
};

static long double lobe(long double wavelength, long double middle, long double below, long double above)
{
  long double t = (wavelength - middle) / (wavelength < middle ? below : above);
  return exp(-t * t / 2.0);
}

// Adds light of one wavelength (nm). Wyman et al. 2013, equation 4.
static void add_light(light &total, long double wavelength, long double strength)
{
  total.x += strength * ((1.056 * lobe(wavelength, 599.8, 37.9, 31.0)) + (0.362 * lobe(wavelength, 442.0, 16.0, 26.7)) - (0.065 * lobe(wavelength, 501.1, 20.4, 26.2)));
  total.y += strength * ((0.821 * lobe(wavelength, 568.8, 46.9, 40.5)) + (0.286 * lobe(wavelength, 530.9, 16.3, 31.1)));
  total.z += strength * ((1.217 * lobe(wavelength, 437.0, 11.8, 36.0)) + (0.681 * lobe(wavelength, 459.0, 26.0, 13.8)));
}

static light mix(const light &first, const light &second, long double share_of_second)
{
  light total;
  long double a = (1.0 - share_of_second) / first.y;
  long double b = share_of_second / second.y;
  total.x = (first.x * a) + (second.x * b);
  total.y = 1.0;
  total.z = (first.z * a) + (second.z * b);
  return total;
}

static void screen_rgb(const light &from, long double rgb[3])
{
  rgb[0] = (3.2406 * from.x) - (1.5372 * from.y) - (0.4986 * from.z);
  rgb[1] = (-0.9689 * from.x) + (1.8758 * from.y) + (0.0415 * from.z);
  rgb[2] = (0.0557 * from.x) - (0.2040 * from.y) + (1.0570 * from.z);
}

// Black body light, compared with that at 550 nm
static long double star_spectrum(long double wavelength, long double temperature)
{
  const long double c2 = 1.4387769E7;	// nm K
  return pow(wavelength / 550.0L, -5.0L) * (exp(c2 / (550.0 * temperature)) - 1.0) / (exp(c2 / (wavelength * temperature)) - 1.0);
}

static light star_light_color(long double temperature, long double redder)
{
  light total;
  for (int wavelength = 380; wavelength <= 780; wavelength += 5)
  {
    add_light(total, wavelength, star_spectrum(wavelength, temperature) * (1.0 + (redder * (wavelength - 550.0))));
  }
  return total;
}

// Sunlight counts as white, and the strongest of the three becomes 1
static void linear_rgb(const light &from, long double rgb[3])
{
  long double white[3];
  screen_rgb(from, rgb);
  screen_rgb(star_light_color(SUN_COLOR_TEMP, 0.0), white);
  long double most = 0;
  for (int i = 0; i < 3; i++)
  {
    rgb[i] = max(rgb[i] / white[i], 0.0L);	// a screen can't show the purest colors
    most = max(most, rgb[i]);
  }
  for (int i = 0; i < 3; i++)
  {
    rgb[i] /= most;
  }
}

static long double screen_value(long double linear)
{
  return linear <= 0.0031308 ? 12.92 * linear : (1.055 * pow(linear, 1.0L / 2.4L)) - 0.055;
}

static comet_color to_color(const light &from, string name)
{
  long double rgb[3];
  linear_rgb(from, rgb);
  comet_color color;
  color.name = name;
  color.red = screen_value(rgb[0]);
  color.green = screen_value(rgb[1]);
  color.blue = screen_value(rgb[2]);
  return color;
}

static light dust_light(long double temperature)
{
  // Active comets have B-V = 0.78 and V-R = 0.47, and the Sun 0.64 and 0.35 (Jewitt 2015)
  return star_light_color(temperature, 0.0012);
}

static light sodium_light()
{
  light total;
  add_light(total, 589.3, 1.0);
  return total;
}

static light green_light()
{
  light total;
  add_light(total, 473.7, 0.5);		// Swan bands of C2
  add_light(total, 516.5, 1.0);
  add_light(total, 563.5, 0.5);
  return total;
}

struct co_band
{
  long double wavelength;	// nm
  long double absorbed;		// the light that makes it glow, nm
  long double strength;		// 1E-15 erg/s for each ion 1 AU from the Sun
};

// Rousselot et al. 2024, table 1; those that eyes can see. Wavelengths are from the energy levels of CO+.
static const co_band co_bands[] =
{
  {401.1, 401.1, 17.0}, {426.4, 426.4, 13.6}, {455.7, 455.7, 7.68}, {490.0, 490.0, 0.84},
  {439.6, 401.1, 0.92}, {470.2, 426.4, 5.38}, {506.1, 455.7, 8.41}, {548.7, 490.0, 1.87},
  {453.6, 379.0, 2.96}, {485.6, 401.1, 3.07}, {568.0, 455.7, 2.19}, {622.3, 490.0, 1.81},
  {541.4, 401.1, 1.90}, {588.6, 426.4, 2.25}
};

static const int co_band_count = sizeof(co_bands) / sizeof(co_bands[0]);

static light gas_light(long double temperature)
{
  light total;
  for (int i = 0; i < co_band_count; i++)
  {
    long double glow = star_spectrum(co_bands[i].absorbed, temperature) / star_spectrum(co_bands[i].absorbed, SUN_COLOR_TEMP);
    add_light(total, co_bands[i].wavelength, co_bands[i].strength * glow);
  }
  return total;
}

static string dust_color_name(const light &dust)
{
  long double rgb[3];
  linear_rgb(dust, rgb);
  if (rgb[2] >= 0.9)
  {
    return rgb[0] < 0.8 ? "Bluish white" : "White";
  }
  if (rgb[2] >= 0.6)
  {
    return "Yellowish white";	// the Sun
  }
  if (rgb[2] >= 0.35)
  {
    return "Pale yellow";
  }
  return rgb[2] >= 0.16 ? "Pale orange" : "Orange";
}

// dust_to_gas is the brightness of the dust tail / the gas tail, 1 AU from the Sun
static void set_colors(comet &a_comet, sun &the_sun, long double dust_to_gas, bool carbon_poor, bool blue_comet)
{
  long double temperature = star_temperature(the_sun);
  long double distance = a_comet.q / sqrt(star_light(the_sun));	// with the same light in the Solar System
  light dust = dust_light(temperature);
  light gas = gas_light(temperature);
  
  a_comet.dust = to_color(dust, dust_color_name(dust));
  a_comet.has_sodium = distance < COMET_SODIUM_LIMIT;
  if (a_comet.has_sodium)
  {
    light with_sodium = mix(dust, sodium_light(), 0.7);
    a_comet.dust = to_color(with_sodium, temperature < 4000.0 ? "Orange" : "Yellow-orange");
  }
  a_comet.gas = to_color(gas, "Blue");
  
  long double gas_brightness = (gas.y / gas_light(SUN_COLOR_TEMP).y) * min(pow(distance, -1.5L), 1.0L);
  long double dust_share = dust_to_gas / (dust_to_gas + gas_brightness);
  a_comet.no_dust = blue_comet;
  a_comet.gas_wins = blue_comet || dust_share < 0.5;
  a_comet.other_tail_seen = !blue_comet && min(dust_share, 1.0 - dust_share) >= COMET_FAINT_TAIL;
  
  if (blue_comet)
  {
    a_comet.head = a_comet.gas;
  }
  else if (carbon_poor || distance > COMET_GREEN_LIMIT)
  {
    a_comet.head = to_color(dust, dust_color_name(dust));
  }
  else
  {
    a_comet.head = to_color(mix(dust, green_light(), 0.6), "Green");
  }
}

static const comet_color &main_color(const comet &a_comet)
{
  return a_comet.gas_wins ? a_comet.gas : a_comet.dust;
}

static const comet_color &other_color(const comet &a_comet)
{
  return a_comet.gas_wins ? a_comet.dust : a_comet.gas;
}

static string main_tail(const comet &a_comet)
{
  return main_color(a_comet).name + (a_comet.gas_wins ? " (gas)" : (a_comet.has_sodium ? " (dust, sodium)" : " (dust)"));
}

static string other_tail(const comet &a_comet)
{
  if (a_comet.no_dust)
  {
    return "None";
  }
  return other_color(a_comet).name + (a_comet.gas_wins ? (a_comet.has_sodium ? " (dust, sodium" : " (dust") : " (gas") + (a_comet.other_tail_seen ? ")" : ", too faint to see)");
}

/*--------------------------------------------------------------------------*/
/* Making comets                                                            */
/*--------------------------------------------------------------------------*/

struct comet_sources
{
  planet *steering;		// of the short-period comets, or NULL
  long double cloud_planet_a;	// where Halley-type comets come under control
  long double kick;		// how much the planets change 1/a, in 1/AU
  long double short_share;	// all three are 1 or less in total for a system like ours
  long double halley_share;
  long double long_share;
};

// Whether a planet throws small bodies away before it hits them, within the age of the system.
// Wyatt et al. 2017, equations 1 and 2.
static bool throws_comets(planet *the_planet, sun &the_sun)
{
  long double mass = the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES;
  long double stars = star_mass(the_sun);
  long double billion_years = max(the_sun.getAge() / 1.0E9L, 0.001L);
  long double density = the_planet->getDensity() > 0 ? the_planet->getDensity() : 1.0;
  return mass >= 40.0 * pow(stars / the_planet->getA(), 1.5L) / sqrt(density)
    && mass >= pow(stars * the_planet->getA(), 0.75L) / sqrt(billion_years);
}

// Whether it does that gently enough to leave them in an Oort cloud that lasts. Equations 6 and 7.
static bool fills_cloud(planet *the_planet, sun &the_sun)
{
  long double mass = the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES;
  long double stars = star_mass(the_sun);
  long double billion_years = max(the_sun.getAge() / 1.0E9L, 0.001L);
  return mass <= 1.5 * pow(stars, 5.0L / 7.0L) * pow(the_planet->getA(), 6.0L / 7.0L)
    && mass <= 7.0 * pow(stars * the_planet->getA() / billion_years, 0.75L);
}

static comet_sources find_sources(planet *innermost_planet, sun &the_sun, long double companion_limit)
{
  comet_sources sources;
  sources.steering = NULL;
  sources.cloud_planet_a = sources.kick = 0;
  sources.short_share = sources.halley_share = sources.long_share = 0;
  long double cloud = 0;
  long double nearest = 0.8 * COMET_SHORT_LIMIT * sqrt(star_light(the_sun));
  for (planet *the_planet = innermost_planet; the_planet != NULL; the_planet = the_planet->next_planet)
  {
    if (get_body_class(the_planet) != bcPlanet)
    {
      continue;
    }
    if (the_planet->getA() > nearest / 2.0)	// comets hardly notice a planet that they don't get close to
    {
      long double pull = (the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES / JUPITER_MASS / star_mass(the_sun)) * (5.2 / the_planet->getA());
      sources.kick = max(sources.kick, COMET_KICK * pull);
    }
    if (!throws_comets(the_planet, the_sun))
    {
      continue;
    }
    if (sources.steering == NULL && the_planet->getA() > nearest)
    {
      sources.steering = the_planet;
    }
    cloud = max(cloud, fills_cloud(the_planet, the_sun) ? 1.0L : (long double)COMET_POOR_CLOUD);
  }
  if (companion_limit > 0 && companion_limit < COMET_CLOUD_ROOM)
  {
    cloud = 0;
  }
  if (sources.steering == NULL)
  {
    cloud = 0;	// nothing that far out brings comets in or throws them out
  }
  else
  {
    sources.cloud_planet_a = sources.steering->getA();
    long double belt_mass = kuiper_belt_mass(innermost_planet, sources.cloud_planet_a);
    if (belt_mass > 0)
    {
      sources.short_share = COMET_SHORT_SHARE * min(max(sqrt(belt_mass / COMET_USUAL_BELT), 0.2L), 1.5L);
    }
  }
  sources.halley_share = COMET_HALLEY_SHARE * cloud;
  sources.long_share = COMET_LONG_SHARE * cloud;
  return sources;
}

static own_random comet_random(planet *innermost_planet, sun &the_sun, long tag)
{
  own_random random;
  random.add((unsigned long long)flag_seed);
  random.add((unsigned long long)(1000 + tag));	// belts use small numbers
  random.add((double)star_mass(the_sun));
  random.add((double)innermost_planet->getA());
  random.add((double)innermost_planet->getMass());
  return random;
}

static long double random_diameter(own_random &random, long double large_power)
{
  // The part of all comets above this size
  long double part = 1.0 - random.number(0.0, 1.0);
  long double at_break = pow(COMET_BREAK / COMET_LEAST_DIAMETER, -COMET_SMALL_POWER);
  long double diameter = part > at_break ? COMET_LEAST_DIAMETER * pow(part, -1.0L / COMET_SMALL_POWER) : COMET_BREAK * pow(part / at_break, -1.0L / large_power);
  return min(diameter, (long double)COMET_MOST_DIAMETER);
}

// A distance where the chance grows as 1 + q (q in AU, for the Sun)
static long double random_perihelion(own_random &random, sun &the_sun, long double least, long double limit)
{
  long double scale = sqrt(star_light(the_sun));
  long double nearest = COMET_SUNGRAZER * max(scale, star_mass(the_sun));
  if (the_sun.getIsCircumbinary())
  {
    nearest = max(nearest, the_sun.getMinStableDistance());	// closer in, the two stars throw everything out
  }
  least = max(least, nearest / scale);
  limit = max(limit, 1.5 * least);
  long double q = sqrt(random.number(pow2(1.0 + least), pow2(1.0 + limit))) - 1.0;
  return q * scale;
}

static long double random_inclination(own_random &random)
{
  return acos(random.number(-1.0, 1.0)) * 180.0 / PI;	// from all directions
}

static bool make_short_orbit(comet &a_comet, own_random &random, sun &the_sun, planet *steering)
{
  for (int tries = 0; tries < 200; tries++)
  {
    a_comet.q = random_perihelion(random, the_sun, COMET_SHORT_NEAREST, COMET_SHORT_LIMIT);
    a_comet.inclination = min(random.rayleigh(13.8), 180.0L);
    long double farthest = steering->getA() * (0.9 + (0.24 * random.waiting_time()));
    if (a_comet.q > 0.6 * farthest)	// rounder orbits are those of asteroids
    {
      continue;
    }
    set_eccentricity(a_comet, (farthest - a_comet.q) / (farthest + a_comet.q));
    long double t = tisserand(a_comet, steering->getA());
    if (t > 2.0 && t < 3.0)
    {
      return true;
    }
  }
  return false;
}

static bool make_halley_orbit(comet &a_comet, own_random &random, sun &the_sun, long double planet_a)
{
  for (int tries = 0; tries < 200; tries++)
  {
    a_comet.q = random_perihelion(random, the_sun, 0.0, COMET_SHORT_LIMIT);
    a_comet.inclination = random_inclination(random);
    // Periods of 20 to 200 years are 1.4 to 6.6 times Jupiter's distance
    long double a = planet_a * random.number(1.4, 6.6);
    if (a_comet.q > 0.8 * a)
    {
      continue;
    }
    set_eccentricity(a_comet, 1.0 - (a_comet.q / a));
    if (tisserand(a_comet, planet_a) < 2.0)
    {
      return true;
    }
  }
  return false;
}

static void make_long_orbit(comet &a_comet, own_random &random, sun &the_sun, const comet_sources &sources)
{
  a_comet.q = random_perihelion(random, the_sun, 0.0, COMET_ACTIVE_LIMIT);
  a_comet.inclination = random_inclination(random);
  // Work with 1/a: 0 is a parabola, and less is a hyperbola
  long double size = pow(star_mass(the_sun), 1.0L / 3.0L);	// of the space where the star holds on to comets
  long double shortest = 6.6 * sources.cloud_planet_a;
  long double inverse_a;
  if (random.number(0.0, 1.0) < COMET_NEW_SHARE)
  {
    inverse_a = random.number(2.0E-5, 1.0E-4) / size;		// 10000 to 50000 AU, the Oort cloud itself
  }
  else
  {
    long double low = 2.0E-4 / size;
    inverse_a = low * pow(max(1.0 / (shortest * low), 1.0L), random.number(0.0, 1.0));
  }
  inverse_a = min(inverse_a + random.normal(sources.kick), 1.0 / shortest);
  set_eccentricity(a_comet, max(1.0 - (a_comet.q * inverse_a), 0.0L));
}

static void make_interstellar_orbit(comet &a_comet, own_random &random, sun &the_sun)
{
  a_comet.q = random_perihelion(random, the_sun, 0.0, COMET_ACTIVE_LIMIT);
  a_comet.inclination = random_inclination(random);
  long double speed = 0;
  for (int i = 0; i < 3; i++)
  {
    long double part = random.normal(28.0);
    speed += part * part;
  }
  // The Earth's speed is 29.78 km/s
  set_eccentricity(a_comet, 1.0 + (a_comet.q * max(speed, 25.0L) / (star_mass(the_sun) * pow2(29.78))));
}

static void finish_comet(comet &a_comet, own_random &random, sun &the_sun)
{
  a_comet.ascending_node = random.number(0.0, 360.0);
  a_comet.arg_of_pericenter = random.number(0.0, 360.0);
  long double turn = random.number(0.0, 1.0);
  bool periodic = comes_back(a_comet) && orbit_years(a_comet, the_sun) < 200.0;
  // The first return after the year 2000, or some time from 2000 to 2100
  a_comet.perihelion_date = J2000_DATE + (turn * (periodic ? orbit_years(a_comet, the_sun) * DAYS_PER_CENTURY / 100.0 : DAYS_PER_CENTURY));
  a_comet.name = periodic ? "P" : "C";	// name_comets() does the rest
  a_comet.diameter = random_diameter(random, a_comet.kind == cometShort ? COMET_SHORT_POWER : COMET_LONG_POWER);
  a_comet.density = min(max(0.48 + random.normal(0.22), 0.2L), 1.0L);
  a_comet.albedo = min(max(0.04 + random.normal(0.011), 0.02L), 0.07L);
  a_comet.day = min(max(12.0 * exp(random.normal(0.6)), 5.0L), 80.0L);
  
  long double dust_to_gas = COMET_DUST_TO_GAS * exp(random.normal(COMET_DUST_SPREAD));
  long double carbon = random.number(0.0, 1.0);
  bool carbon_poor = carbon < (a_comet.kind == cometShort ? 0.37 : (a_comet.kind == cometInterstellar ? 0.8 : 0.185));
  bool blue_comet = random.number(0.0, 1.0) < COMET_BLUE_CHANCE && a_comet.kind != cometShort;
  set_colors(a_comet, the_sun, dust_to_gas, carbon_poor, blue_comet);
}

/*--------------------------------------------------------------------------*/
/* Real comets. Orbits: Rocher 2007 (VizieR B/comets, version of            */
/* 2024-09-22), and Seligman et al. 2025 (arXiv:2507.02757) for 3I/ATLAS.   */
/* Sizes and days: tables 1A of Knight et al. 2023, Jewitt et al. 2020      */
/* (arXiv:1912.05422) for 2I/Borisov, and Hui et al. 2026                   */
/* (arXiv:2601.21569) for 3I/ATLAS. Days that nobody has measured are 12    */
/* hours. How dusty they look is our own estimate.                          */
/*--------------------------------------------------------------------------*/

struct known_comet
{
  const char *name;
  comet_kind kind;
  long double q;
  long double e;
  long double inclination;
  long double ascending_node;
  long double arg_of_pericenter;
  long double perihelion_date;
  long double radius;
  long double day;
  long double dust_to_gas;
  bool carbon_poor;
};

static const known_comet known_comets[] =
{
  {"1P/Halley", cometHalley, 0.5871033, 0.9672763, 162.242233, 58.860046, 111.865644, 2446470.958929, 5.5, 68.0, 1.5, false},
  {"C/1995 O1 (Hale-Bopp)", cometLong, 0.9141434, 0.9950674, 89.430016, 282.470779, 130.587525, 2450539.636536, 37.0, 11.35, 5.0, false},
  {"67P/Churyumov-Gerasimenko", cometShort, 1.2106141, 0.6497054, 3.871709, 36.334876, 22.132028, 2459520.562501, 1.649, 12.055, 5.0, false},
  {"C/1996 B2 (Hyakutake)", cometLong, 0.2302279, 0.9997348, 124.923772, 188.045453, 130.172333, 2450204.89454, 2.4, 6.273, 0.4, false},
  {"2P/Encke", cometShort, 0.3395966, 0.8469342, 11.33666, 334.0195, 187.28766, 2460240.027233, 2.4, 11.083, 0.3, false},
  {"C/2020 F3 (NEOWISE)", cometLong, 0.2946498, 0.9991843, 128.937323, 61.010494, 37.278781, 2459034.179114, 2.5, 7.8, 3.0, false},
  {"109P/Swift-Tuttle", cometHalley, 0.9582067, 0.9635239, 113.426942, 139.444361, 153.002577, 2448968.82495, 15.0, 69.4, 1.5, false},
  {"C/2013 A1 (Siding Spring)", cometLong, 1.398719, 1.0003992, 129.042866, 300.976631, 2.421992, 2456955.801177, 1.0, 8.0, 3.0, false},
  {"55P/Tempel-Tuttle", cometHalley, 0.9765853, 0.9055039, 162.486113, 235.258608, 172.49709, 2450872.59664, 1.8, 12.0, 1.5, false},
  {"103P/Hartley 2", cometShort, 1.0640918, 0.6938389, 13.610687, 219.7498, 181.3022, 2460230.014735, 0.58, 16.4, 0.5, false},
  {"2I/Borisov", cometInterstellar, 2.0065645, 3.3567365, 44.052561, 308.148178, 209.124785, 2458826.054278, 0.4, 12.0, 3.0, true},
  {"3I/ATLAS", cometInterstellar, 1.3558541, 6.1329072, 175.11239, 322.14485, 128.01038, 2460978.01085, 1.3, 12.0, 1.5, true}
};

static const int known_comet_count = sizeof(known_comets) / sizeof(known_comets[0]);

static void add_known_comets(comet_family &family, sun &the_sun)
{
  family.known = true;
  int count = 0;
  for (int i = 0; i < known_comet_count; i++)
  {
    const known_comet &known = known_comets[i];
    // The interstellar ones are extra, like those of other stars
    if (known.kind != cometInterstellar && ++count > comets_arg)
    {
      continue;
    }
    comet a_comet;
    a_comet.kind = known.kind;
    a_comet.name = known.name;
    a_comet.q = known.q;
    a_comet.e = known.e;
    a_comet.inclination = known.inclination;
    a_comet.ascending_node = known.ascending_node;
    a_comet.arg_of_pericenter = known.arg_of_pericenter;
    a_comet.perihelion_date = known.perihelion_date;
    a_comet.diameter = 2.0 * known.radius;
    a_comet.density = 0.48;
    a_comet.albedo = 0.04;
    a_comet.day = known.day;
    set_colors(a_comet, the_sun, known.dust_to_gas, known.carbon_poor, false);
    family.comets.push_back(a_comet);
  }
}

static bool is_listed_before(const comet &first, const comet &second)
{
  if (first.kind != second.kind)
  {
    return first.kind < second.kind;
  }
  int first_number = atoi(first.name.c_str());	// 0 for names such as C/2031 A1
  int second_number = atoi(second.name.c_str());
  if (first_number != second_number)
  {
    return first_number < second_number;
  }
  return first.perihelion_date < second.perihelion_date;
}

void clear_comets()
{
  comets_of_planets.clear();
}

void generate_comets(planet *innermost_planet, sun &the_sun, bool made_disk, long double outer_planet_limit)
{
  if (!do_comets || innermost_planet == NULL)
  {
    return;
  }
  comet_family family;
  if (!made_disk && innermost_planet == mercury)
  {
    add_known_comets(family, the_sun);
  }
  else
  {
    long double companion_limit = the_sun.getIsCircumbinary() ? 0.0 : outer_planet_limit;
    comet_sources sources = find_sources(innermost_planet, the_sun, companion_limit);
    long double total = sources.short_share + sources.halley_share + sources.long_share;
    int count = total > 0 ? max((int)round(comets_arg * min(total, 1.0L)), 1) : 0;
    for (int i = 0; i < count; i++)
    {
      // Each comet has random numbers of its own, so a comet is the same for any -comets#
      own_random random = comet_random(innermost_planet, the_sun, i + 1);
      long double choice = random.number(0.0, total);
      comet a_comet;
      bool made = true;
      if (choice < sources.short_share)
      {
	a_comet.kind = cometShort;
	made = make_short_orbit(a_comet, random, the_sun, sources.steering);
      }
      else if (choice < sources.short_share + sources.halley_share)
      {
	a_comet.kind = cometHalley;
	made = make_halley_orbit(a_comet, random, the_sun, sources.cloud_planet_a);
      }
      else
      {
	a_comet.kind = cometLong;
	make_long_orbit(a_comet, random, the_sun, sources);
      }
      if (made)
      {
	finish_comet(a_comet, random, the_sun);
	family.comets.push_back(a_comet);
      }
    }
    own_random random = comet_random(innermost_planet, the_sun, 0);
    if (random.number(0.0, 1.0) < COMET_INTERSTELLAR)
    {
      comet a_comet;
      a_comet.kind = cometInterstellar;
      make_interstellar_orbit(a_comet, random, the_sun);
      finish_comet(a_comet, random, the_sun);
      family.comets.push_back(a_comet);
    }
    name_comets(family.comets);
    if (sources.steering != NULL && sources.short_share > 0)
    {
      family.steering_planet = sources.steering->getDesignation();
    }
  }
  stable_sort(family.comets.begin(), family.comets.end(), is_listed_before);
  comets_of_planets[innermost_planet] = family;
}

const comet_family &get_comets(planet *innermost_planet)
{
  static const comet_family none;
  map<planet *, comet_family>::const_iterator found = comets_of_planets.find(innermost_planet);
  return found == comets_of_planets.end() ? none : found->second;
}

/*--------------------------------------------------------------------------*/
/* Descriptions                                                             */
/*--------------------------------------------------------------------------*/

// A number with this many digits that matter, and no exponent
static string digits(long double number, int count)
{
  int decimals = number == 0 ? 0 : count - 1 - (int)floor(log10(fabs(number)));
  if (decimals < 0)
  {
    long double unit = pow(10.0L, -decimals);
    number = round(number / unit) * unit;
    decimals = 0;
  }
  stringstream ss;
  ss << fixed << setprecision(decimals) << number;
  return ss.str();
}

static string counted(int number, string name)
{
  stringstream ss;
  ss << number << " " << name;
  return ss.str();
}

static string kinds_of_comets(const comet_family &family)
{
  static const char *names[] = {"short-period", "Halley-type", "long-period", "interstellar"};
  int counts[4] = {0, 0, 0, 0};
  for (size_t i = 0; i < family.comets.size(); i++)
  {
    counts[family.comets[i].kind]++;
  }
  string list;
  for (int i = 0; i < 4; i++)
  {
    if (counts[i] > 0)
    {
      list += (list.empty() ? "" : ", ") + counted(counts[i], names[i]);
    }
  }
  return list;
}

static string farthest_string(const comet &a_comet, string unit)
{
  return comes_back(a_comet) ? digits(farthest_distance(a_comet), 3) + unit : "Leaves";
}

static string period_string(const comet &a_comet, sun &the_sun, string unit)
{
  return comes_back(a_comet) ? digits(orbit_years(a_comet, the_sun), 3) + unit : "Never returns";
}

// Enough digits to see on which side of 1 it is
static string eccentricity_string(const comet &a_comet)
{
  stringstream ss;
  ss << fixed << setprecision(fabs(a_comet.e - 1.0) < 0.01 ? 6 : 3) << a_comet.e;
  return ss.str();
}

/*--------------------------------------------------------------------------*/
/* Web pages                                                                */
/*--------------------------------------------------------------------------*/

static string html_color(const comet_color &color)
{
  stringstream ss;
  ss << "#" << hex << setfill('0');
  ss << setw(2) << (int)round(255.0 * color.red) << setw(2) << (int)round(255.0 * color.green) << setw(2) << (int)round(255.0 * color.blue);
  return ss.str();
}

static string color_cell(const comet_color &color, string text)
{
  return "<td align=left><span style='display:inline-block;width:12px;height:12px;border:3px solid #000000;vertical-align:middle;margin-right:6px;background:" + html_color(color) + "'></span>" + text + "</td>";
}

void html_comet_thumbnail(const comet_family &family, string letter, string url_path, string page, fstream &the_file)
{
  if (family.comets.empty())
  {
    return;
  }
  the_file << "\t<td bgcolor='" << BGSPACE << "' align=center><a href='" << page << "#comets" << letter << "' title='Comets: " << kinds_of_comets(family) << "'>";
  the_file << "<img alt='Comets' src='" << url_path << "ref/CometPlanet.gif' width=40 height=40 border=0></a></td>\n";
}

void html_comet_overview(const comet_family &family, string letter, string url_path, fstream &the_file)
{
  if (family.comets.empty())
  {
    return;
  }
  long double nearest = family.comets[0].q;
  long double farthest = nearest;
  for (size_t i = 0; i < family.comets.size(); i++)
  {
    nearest = min(nearest, family.comets[i].q);
    farthest = max(farthest, family.comets[i].q);
  }
  the_file << "<tr align=right>\n\t<td><a href='#comets" << letter << "'>Comets</a></td>\n";
  the_file << "\t<td width=1 style='padding:0'><img alt='Comets' src='" << url_path << "ref/CometPlanet.gif' width=20 height=20 style='display:block'></td>\n";
  the_file << "\t<td colspan=3>" << kinds_of_comets(family) << "</td>\n";
  the_file << "\t<td colspan=3>closest to the star at " << digits(nearest, 3);
  if (family.comets.size() > 1)
  {
    the_file << " to " << digits(farthest, 3);
  }
  the_file << " AU</td></tr>\n";
}

void html_describe_comets(const comet_family &family, sun &the_sun, string url_path, fstream &the_file)
{
  if (family.comets.empty())
  {
    return;
  }
  const string letter = the_sun.getWidePair().letter;
  // The same columns as the tables of planets
  the_file << "<p>\n<a name='comets" << letter << "'></a><table border=3 cellspacing=2 cellpadding=2 align=center ";
  the_file << "bgcolor='" << BGTABLE << "' width='95%' style='table-layout:fixed;min-width:1080px'>\n";
  the_file << "<colgroup span=1 width='17%' align=left valign=middle>\n";
  the_file << "<colgroup span=1 width='83%' align=left valign=middle>\n";
  the_file << "<tr><th colspan=2 bgcolor='" << BGHEADER << "' align=center>\n";
  the_file << "<font size='+2' color='" << TXHEADER << "'>Comets" << (letter.empty() ? "" : " of " + the_sun.getName()) << "</font></th></tr>\n";
  the_file << "<tr><th>Kinds</th><td><img alt='Comets' src='" << url_path << "ref/CometPlanet.gif' align=middle width=20 height=20> " << kinds_of_comets(family) << "</td></tr>\n";
  if (!family.steering_planet.empty())
  {
    the_file << "<tr><th>Steered by</th><td>" << family.steering_planet << " (keeps the short-period comets close to the star)</td></tr>\n";
  }
  
  the_file << "<tr><th>Orbits</th><td><table width='100%' style='table-layout:fixed'>\n";
  the_file << "\t<tr align=right><th align=left width='22%'>Name</th><th align=left width='10%'>Type</th><th width='8%'>Diameter</th><th width='9%'>Closest</th><th width='9%'>Farthest</th><th width='10.5%'>Eccentricity</th><th width='9.5%'>Inclination</th><th width='11%'>Years long</th><th width='11%'>Closest on</th></tr>\n";
  for (size_t i = 0; i < family.comets.size(); i++)
  {
    const comet &a_comet = family.comets[i];
    the_file << "\t<tr align=right><td align=left>" << full_name(family, a_comet, the_sun) << "</td><td align=left>" << kind_name(a_comet.kind) << "</td>";
    the_file << "<td>" << digits(a_comet.diameter, 2) << " Km</td><td>" << digits(a_comet.q, 3) << " AU</td><td>" << farthest_string(a_comet, " AU") << "</td>";
    the_file << "<td>" << eccentricity_string(a_comet) << "</td><td>" << digits(a_comet.inclination, 3) << "&deg;</td>";
    the_file << "<td>" << period_string(a_comet, the_sun, "") << "</td><td>" << date_string(a_comet.perihelion_date) << "</td></tr>\n";
  }
  the_file << "</table></td></tr>\n";
  
  the_file << "<tr><th>Colors when closest</th><td><table width='100%' style='table-layout:fixed'>\n";
  the_file << "\t<tr align=left><th width='22%'>Name</th><th width='26%'>Most likely tail color</th><th width='31%'>Other tail</th><th>Head</th></tr>\n";
  for (size_t i = 0; i < family.comets.size(); i++)
  {
    const comet &a_comet = family.comets[i];
    the_file << "\t<tr align=left><td>" << full_name(family, a_comet, the_sun) << "</td>" << color_cell(main_color(a_comet), main_tail(a_comet));
    the_file << (a_comet.no_dust ? "<td>None</td>" : color_cell(other_color(a_comet), other_tail(a_comet)));
    the_file << color_cell(a_comet.head, a_comet.head.name) << "</tr>\n";
  }
  the_file << "</table></td></tr>\n";
  the_file << "</table>\n\n</p>\n<br>\n\n";
}

/*--------------------------------------------------------------------------*/
/* Text and spreadsheets                                                    */
/*--------------------------------------------------------------------------*/

void text_describe_comets(planet *innermost_planet)
{
  const comet_family &family = get_comets(innermost_planet);
  if (family.comets.empty())
  {
    return;
  }
  sun the_sun = innermost_planet->getTheSun();
  cout << "Comets\t" << kinds_of_comets(family) << endl;
  if (!family.steering_planet.empty())
  {
    cout << "   Steered by:\t\t\t" << family.steering_planet << endl;
  }
  for (size_t i = 0; i < family.comets.size(); i++)
  {
    const comet &a_comet = family.comets[i];
    cout << "   " << full_name(family, a_comet, the_sun) << "\t" << kind_name(a_comet.kind) << endl;
    cout << "      Diameter:\t\t\t" << digits(a_comet.diameter, 2) << " Km" << endl;
    cout << "      Closest to the star:\t" << digits(a_comet.q, 3) << " AU on " << date_string(a_comet.perihelion_date) << endl;
    cout << "      Farthest:\t\t\t" << farthest_string(a_comet, " AU") << endl;
    cout << "      Eccentricity:\t\t" << eccentricity_string(a_comet) << endl;
    cout << "      Inclination:\t\t" << digits(a_comet.inclination, 3) << " degrees" << endl;
    cout << "      Length of year:\t\t" << period_string(a_comet, the_sun, " years") << endl;
    cout << "      Most likely tail color:\t" << main_tail(a_comet) << endl;
    cout << "      Other tail:\t\t" << other_tail(a_comet) << endl;
    cout << "      Head:\t\t\t" << a_comet.head.name << endl;
  }
  cout << endl << endl;
}

void csv_describe_comets(fstream &the_file, planet *innermost_planet)
{
  const comet_family &family = get_comets(innermost_planet);
  if (family.comets.empty())
  {
    return;
  }
  sun the_sun = innermost_planet->getTheSun();
  the_file << "'Comet', 'Type', 'Diameter', 'Perihelion Distance', 'Eccentricity', 'Inclination', 'Ascending Node', 'Argument of Perihelion', 'Perihelion Date (JD)', 'Year Length (years)', 'Most Likely Tail Color', 'Other Tail', 'Head'\n";
  for (size_t i = 0; i < family.comets.size(); i++)
  {
    const comet &a_comet = family.comets[i];
    the_file << "'" << full_name(family, a_comet, the_sun) << "', '" << kind_name(a_comet.kind) << "', " << toString(a_comet.diameter) << ", " << toString(a_comet.q) << ", " << toString(a_comet.e) << ", " << toString(a_comet.inclination) << ", " << toString(a_comet.ascending_node) << ", " << toString(a_comet.arg_of_pericenter) << ", " << toString(a_comet.perihelion_date) << ", ";
    if (comes_back(a_comet))
    {
      the_file << toString(orbit_years(a_comet, the_sun));
    }
    else
    {
      the_file << "'Never returns'";
    }
    the_file << ", '" << main_tail(a_comet) << "', '" << other_tail(a_comet) << "', '" << a_comet.head.name << "'\n";
  }
}

/*--------------------------------------------------------------------------*/
/* Celestia. It draws one tail for each comet, so that gets the most likely */
/* color. Hyperbolic orbits work in Celestia 1.7: EllipticalOrbit takes an  */
/* eccentricity above 1. It only draws them around the Epoch, so that has   */
/* to be the perihelion date.                                               */
/*--------------------------------------------------------------------------*/

static void celestia_describe_comet(const comet_family &family, const comet &a_comet, sun &the_sun, string parent)
{
  const long double mass = (PI / 6.0) * pow3(a_comet.diameter * CM_PER_KM) * a_comet.density / 1000.0;	// kg
  const comet_color &tail = main_color(a_comet);
  stringstream ss;
  ss << setprecision(10);
  // Celestia already has some of our own comets
  ss << (family.known ? "Replace " : "") << "\"" << celestia_comet_name(full_name(family, a_comet, the_sun)) << "\" \"" << parent << "\" {\n";
  ss << "    # " << kind_name(a_comet.kind) << (comes_back(a_comet) ? "" : ", never returns") << "\n";
  ss << "    # Closest to the star: " << date_string(a_comet.perihelion_date) << "\n";
  ss << "    # Most likely tail color: " << main_tail(a_comet) << "\n";
  ss << "    # Other tail: " << other_tail(a_comet) << "\n";
  ss << "    # Head: " << a_comet.head.name << "\n";
  ss << "    Class \"comet\"\n";
  ss << "    Radius<km> " << (a_comet.diameter / 2.0) << "\n";
  ss << "    Mass<kg> " << setprecision(4) << mass << setprecision(10) << "\n";
  ss << "    GeomAlbedo " << digits(a_comet.albedo, 2) << "\n";
  ss << "    Texture \"asteroid.*\"\n";
  ss << "    Mesh \"asteroid.cms\"\n";
  ss << "    Color [ 0.46 0.42 0.38 ]\n";
  ss << "    BlendTexture true\n";
  ss << "    TailColor [ " << digits(tail.red, 3) << " " << digits(tail.green, 3) << " " << digits(tail.blue, 3) << " ]\n";
  if (!family.known)	// real orbits use the ecliptic, as Celestia does without this
  {
    ss << "    OrbitFrame {\n";
    ss << "        MeanEquator {\n";
    ss << "            Center \"" << parent << "\"\n";
    ss << "        }\n";
    ss << "    }\n";
  }
  ss << "    EllipticalOrbit {\n";
  ss << "        Epoch                  " << fixed << setprecision(5) << a_comet.perihelion_date << defaultfloat << setprecision(10) << "\n";
  ss << "        Period<y>              " << orbit_years(a_comet, the_sun) << "\n";
  ss << "        PericenterDistance<AU> " << a_comet.q << "\n";
  ss << "        Eccentricity           " << fixed << a_comet.e << defaultfloat << "\n";
  ss << "        Inclination            " << a_comet.inclination << "\n";
  ss << "        AscendingNode          " << a_comet.ascending_node << "\n";
  ss << "        ArgOfPericenter        " << a_comet.arg_of_pericenter << "\n";
  ss << "        MeanAnomaly            0\n";
  ss << "    }\n";
  ss << "    UniformRotation {\n";
  ss << "        Period<h> " << a_comet.day << "\n";
  ss << "    }\n";
  ss << "}\n\n";
  cout << ss.str();
}

void celestia_describe_comets(planet *innermost_planet, string designation)
{
  const comet_family &family = get_comets(innermost_planet);
  if (family.comets.empty())
  {
    return;
  }
  sun the_sun = innermost_planet->getTheSun();
  cout << "# Comets: " << kinds_of_comets(family) << endl;
  if (!family.steering_planet.empty())
  {
    cout << "#   Steered by:           " << family.steering_planet << endl;
  }
  cout << endl;
  for (size_t i = 0; i < family.comets.size(); i++)
  {
    celestia_describe_comet(family, family.comets[i], the_sun, designation);
  }
}

/*--------------------------------------------------------------------------*/
/* SpaceEngine. It draws both tails, each with its own color. The colors    */
/* are as dark as those of SpaceEngine's own comets, and MaxLength is what  */
/* most of the comets that it exported have.                                */
/*--------------------------------------------------------------------------*/

#define SPACEENGINE_GAS_BRIGHTNESS	0.015
#define SPACEENGINE_DUST_BRIGHTNESS	0.05

static string tail_color(const comet_color &color, long double brightness)
{
  return spaceengine_color(color.red * brightness, color.green * brightness, color.blue * brightness);
}

static void spaceengine_describe_comet(const comet_family &family, const comet &a_comet, sun &the_sun, string star_name)
{
  const long double mass = (PI / 6.0) * pow3(a_comet.diameter * CM_PER_KM) * a_comet.density;	// grams
  cout << "Comet \"" << spaceengine_name(full_name(family, a_comet, the_sun)) << "\" {" << endl;
  cout << "    // " << kind_name(a_comet.kind) << (comes_back(a_comet) ? "" : ", never returns") << endl;
  cout << "    // Closest to the star: " << date_string(a_comet.perihelion_date) << endl;
  cout << "    // Most likely tail color: " << main_tail(a_comet) << endl;
  cout << "    // Other tail: " << other_tail(a_comet) << endl;
  spaceengine_setting("ParentBody", "\"" + spaceengine_name(star_name) + "\"");
  spaceengine_setting("Class", "\"Asteroid\"");
  spaceengine_value("Mass", mass / EARTH_MASS_IN_GRAMS);
  spaceengine_value("Radius", a_comet.diameter / 2.0);
  spaceengine_setting("AlbedoGeom", digits(a_comet.albedo, 2));
  spaceengine_setting("Color", spaceengine_color(0.46, 0.42, 0.38));
  spaceengine_bare_body();
  spaceengine_value("RotationPeriod", a_comet.day);
  cout << "    CometTail {" << endl;
  spaceengine_setting("MaxLength", "0.7", 2);
  spaceengine_setting("GasToDust", a_comet.no_dust ? "1" : (a_comet.gas_wins ? "0.75" : "0.25"), 2);
  spaceengine_setting("GasColor", tail_color(a_comet.gas, SPACEENGINE_GAS_BRIGHTNESS), 2);
  if (!a_comet.no_dust)
  {
    spaceengine_setting("DustColor", tail_color(a_comet.dust, SPACEENGINE_DUST_BRIGHTNESS), 2);
  }
  cout << "    }" << endl;
  cout << "    Orbit {" << endl;
  spaceengine_setting("RefPlane", the_sun.getIsCircumbinary() ? "\"Extrasolar\"" : "\"Equator\"", 2);
  stringstream date;
  date << fixed << setprecision(5) << a_comet.perihelion_date;	// enough for a second
  spaceengine_setting("Epoch", date.str(), 2);
  if (comes_back(a_comet))
  {
    spaceengine_value("Period", orbit_years(a_comet, the_sun), 2);
    spaceengine_value("SemiMajorAxis", a_comet.q / (1.0 - a_comet.e), 2);
  }
  else
  {
    spaceengine_value("PericenterDist", a_comet.q, 2);
    spaceengine_value("GravParam", GAUSS_CONSTANT * sqrt(star_mass(the_sun)), 2);
  }
  spaceengine_value("Eccentricity", a_comet.e, 2);
  spaceengine_value("Inclination", a_comet.inclination, 2);
  spaceengine_value("AscendingNode", a_comet.ascending_node, 2);
  spaceengine_value("ArgOfPericenter", a_comet.arg_of_pericenter, 2);
  spaceengine_setting("MeanAnomaly", "0", 2);
  cout << "    }" << endl;
  cout << "}" << endl << endl;
}

void spaceengine_describe_comets(planet *innermost_planet, string star_name)
{
  const comet_family &family = get_comets(innermost_planet);
  if (family.comets.empty())
  {
    return;
  }
  sun the_sun = innermost_planet->getTheSun();
  cout << "// Comets: " << kinds_of_comets(family) << endl;
  if (!family.steering_planet.empty())
  {
    cout << "//   Steered by:           " << spaceengine_name(family.steering_planet) << endl;
  }
  cout << endl;
  for (size_t i = 0; i < family.comets.size(); i++)
  {
    spaceengine_describe_comet(family, family.comets[i], the_sun, star_name);
  }
}
