#include "stargen.h"
#include "names.h"
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iostream>
#include <sstream>
#include <vector>
#include "accrete.h"
#include "companions.h"
#include "const.h"
#include "display.h"
#include "spaceengine.h"
#include "elements.h"
#include "belts.h"
#include "comets.h"
#include "enviro.h"
#include "planets.h"
#include "rings.h"
#include "tides.h"
#include "utils.h"
#include "workers.h"

using namespace std;

int flags_arg_clone = 0;
int planet_filters = 0;
int moon_filters = 0;

sun the_sun_clone;

int flag_verbose = 0;
/*  These are the global variables used during accretion:  */
planet *innermost_planet;
long double dust_density_coeff = DUST_DENSITY_COEFF;

long flag_seed = 0;

long double min_age = 0;
long double max_age = DEFAULT_MAX_AGE;
long double max_age_backup = DEFAULT_MAX_AGE;
long double age_limit = DEFAULT_MAX_AGE;	// no star is older, whatever its lifetime; -MY raises this

bool is_circumbinary = false;
bool allow_close_rocky = false;	/* rocky worlds can form anywhere that is stable around two stars */
long double compainion_mass_arg = 0;
long double compainion_eccentricity_arg = 0;
long double compainion_distant_arg = 0;
long double compainion_lum_arg = 0;
long double compainion_eff_arg = 0;
string companion_spec_arg = "";
int decimals_arg = 0;

long double temp_arg = 0;
string type_arg = "";

bool has_metallicity_arg = false;
long double metallicity_arg = 0;	// [Fe/H], from -FeH

long double max_distance_arg = 0;

int earthlike = 0;
int total_earthlike = 0;
int habitable = 0;
int habitable_jovians = 0;
int habitable_superterrans =0;
int total_habitable = 0;
int potential_habitable = 0;
// How many of the worlds counted above are moons
int earthlike_moons = 0;
int habitable_moons = 0;
int habitable_superterran_moons = 0;
int potential_habitable_moons = 0;
int total_worlds = 0;
int total_habitable_earthlike = 0;
int total_habitable_conservative = 0;
int total_habitable_optimistic = 0;
int total_potentially_habitable = 0;
int total_potentially_habitable_earthlike = 0;
int total_potentially_habitable_conservative = 0;
int total_potentially_habitable_optimistic = 0;

long double min_breathable_terrestrial_g = 1000.0;
long double min_breathable_g = 1000.0;
long double max_breathable_terrestrial_g = 0.0;
long double max_breathable_g = 0.0;
long double min_breathable_temp = 1000.0;
long double max_breathable_temp = 0.0;
long double min_breathable_p = 100000.0;
long double max_breathable_p = 0.0;
long double min_breathable_terrestrial_l = 1000.0;
long double min_breathable_l = 1000.0;
long double max_breathable_terrestrial_l = 0.0;
long double max_breathable_l = 0.0;
long double max_moon_mass = 0.0;
long double min_breathable_mass = 0;
long double max_breathable_mass = 0;

long double min_potential_terrestrial_g = 1000.0;
long double min_potential_g = 1000.0;
long double max_potential_terrestrial_g = 0.0;
long double max_potential_g = 0.0;
long double min_potential_temp = 1000.0;
long double max_potential_temp = 0.0;
long double min_potential_p = 100000.0;
long double max_potential_p = 0.0;
long double min_potential_terrestrial_l = 1000.0;
long double min_potential_l = 1000.0;
long double max_potential_terrestrial_l = 0.0;
long double max_potential_l = 0.0;
long double min_potential_mass = 0;
long double max_potential_mass = 0;

int type_counts[16] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0}; //seb
int type_count = 0;
int max_type_count = 0;

bool allow_planet_migration = false;

long system_seed = 0;

string stargen_revision = "$Revision: 2.0 $";

static void complete_star(sun &);
static bool has_enough(int, int, int, int);
static bool passes_world_filters(int);

// One star with its planets. A wide pair has two of these, and every other system has one.
struct star_with_planets
{
  sun the_sun;
  planet *planets = NULL;
  bool from_catalog = false;	// all its planets are the known ones, which aren't deleted
  string name;
  string designation;
  string svg_name;
  long double inc = 0;
  long double an = 0;
};

static void forget_details(planet *, bool do_moons);

// Whether a star from the tables isn't real, so that SpaceEngine doesn't have it
static bool is_fictional_star(string table, string designation)
{
  // The Ringworld universe, IC 3094 and Andromeda have made-up stars, and five stars of Star Trek don't exist
  static const char *const names[] = {"Bajor", "Cardassia", "Talos", "BET Rig", "EPS Sep"};
  if (table == "R" || table == "I" || table == "U")
  {
    return true;
  }
  for (const char *name : names)
  {
    if (designation == name)
    {
      return true;
    }
  }
  return false;
}

// Why the systems can't be shared between cores, or empty if they can. A system
// must not depend on the ones before it.
static string one_core_reason(int system_count, int seed_increment, bool reuse_solar_system, bool no_generate, int out_format)
{
  if (out_format == ffSPACEENGINE)
  {
    return "the lines of SpaceEngine files are counted from system to system";
  }
  if (reuse_solar_system)
  {
    return "-a changes the Solar System a little at a time";
  }
  if (no_generate)
  {
    return "-K uses the same known planets again";
  }
  if (flag_verbose & 0x0002)
  {
    return "-v2 lists each new minimum and maximum in turn";
  }
  if (seed_increment == 0)
  {
    return "every system has the same seed and may use the same file";
  }
  if (flag_seed != 0 && -flag_seed % seed_increment == 0 && -flag_seed / seed_increment > 0 && -flag_seed / seed_increment < system_count)
  {
    return "one of the seeds is 0, which means a random seed";
  }
  return "";
}

int stargen(actions action, string flag_char, string path, string url_path_arg, string filename_arg, string sys_name_arg, string prognam, long double mass_arg, long double luminosity_arg, long seed_arg, int count_arg, int incr_arg, catalog &cat_arg, int sys_no_arg, long double ratio_arg, long double ecc_coef_arg, long double inner_planet_factor_arg, int flags_arg, int out_format, int graphic_format)
{
  sun the_sun;
  long double min_mass = 0.4;
  long double inc_mass = 0.05;
  long double max_mass = 2.35;
  long double sys_inc = 0.0; //seb
  long double sys_an  = 0.0; //seb
  int system_count = 1;
  int seed_increment = 1;
  string default_path = SUBDIR;			/* OS specific */
  string default_url_path = "../";
  string url_path = default_url_path;
  string thumbnail_file = "Thumbnails";
  string file_name = "StarGen";
  string subdir = "";
  string csv_file_name = "StarGen.csv";
  // Pages are saved in a few large pieces, because each write takes long on Windows
  vector<char> html_buffer(1024 * 1024);
  vector<char> thumbnails_buffer(1024 * 1024);
  vector<char> csv_buffer(1024 * 1024);
  fstream html_file;
  fstream thumbnails; 
  fstream csv_file;
  html_file.rdbuf()->pubsetbuf(&html_buffer[0], html_buffer.size());
  thumbnails.rdbuf()->pubsetbuf(&thumbnails_buffer[0], thumbnails_buffer.size());
  csv_file.rdbuf()->pubsetbuf(&csv_buffer[0], csv_buffer.size());
  int index = 0;
  bool workers_made_systems = false;
  long double min_age_arg = min_age;
  bool do_catalog = cat_arg.count() > 0 && sys_no_arg == 0;
  int catalog_count = 0;
  bool do_gases = (flags_arg & fDoGases) != 0;
  bool use_solar_system = (flags_arg & fUseSolarsystem) != 0;
  bool reuse_solar_system = (flags_arg & fReuseSolarsystem) != 0;
  bool use_known_planets = (flags_arg & fUseKnownPlanets) != 0;
  bool no_generate = (flags_arg & fNoGenerate) != 0;
  bool do_moons = (flags_arg & fDoMoons) != 0;
  bool only_habitable = (flags_arg & fOnlyHabitable) != 0;
  bool only_multi_habitable= (flags_arg & fOnlyMultiHabitable) != 0;
  bool only_three_habitable= (flags_arg & fOnlyThreeHabitable) != 0;
  bool only_jovian_habitable=(flags_arg & fOnlyJovianHabitable) != 0;
  bool only_earthlike = (flags_arg & fOnlyEarthlike) != 0;
  bool only_potential_habitable = (flags_arg & fOnlyPotentialHabitable) != 0;
  allow_planet_migration = (flags_arg & fDoMigration) != 0;
  is_circumbinary = (flags_arg & fIsCircubinaryStar) != 0;
  allow_close_rocky = (flags_arg & fAllowCloseRocky) != 0;
  stringstream ss;
  
  if (do_catalog)
  {
    catalog_count = cat_arg.count();
  }
  
  if (only_habitable && only_multi_habitable)
  {
    only_habitable = false;
  }
  
  if (only_habitable && only_earthlike)
  {
    only_habitable = false;
  }
  
  if (only_three_habitable)
  {
    only_habitable = false;
    only_earthlike = false;
    only_multi_habitable = false;
  }
  
  if (prognam.empty())
  {
    prognam = "StarGen";
  }
  
  //cout << path << endl;
  if (path.empty())
  {
    path = default_path;
  }
  //cout << path << endl;
  
  if (graphic_format == 0)
  {
    graphic_format = gfGIF;
  }
  
  if (!url_path_arg.empty())
  {
    url_path = url_path_arg;
  }
  
  // Find the last sub-dir in the path
  ss << path.substr(path.find_last_of(DIRSEP) + 1) << DIRSEP;
  subdir = ss.str();
  ss.str("");
  //cout << subdir << endl;
  
  if (path.find_last_of(DIRSEP) != path.size())
  {
    path.append(DIRSEP);
  }
  //cout << path << endl;

  switch (action)
  {
    case aListGases:
    {
      long double total = 0.0;
      int count = gases.count();
      for (int i = 0; i < count; i++)
      {
	if (gases[i].getWeight() >= AN_N && gases[i].getMaxIpp() < INCREDIBLY_LARGE_NUMBER)
	{
	  total += gases[i].getMaxIpp();
	}
	//cout << " " << gases[i].getNum() << ": " << gases[i].getSymbol() << " - " << gases[i].getName() << " " << toString(gases[i].getMinIpp()) << " mb - " << toString(gases[i].getMaxIpp()) << " mb" << endl;
      }
      cout << gases;
      cout << "Total Max ipp: " << toString(total) << endl;
      cout << "Max pressure: " << toString(MAX_HABITABLE_PRESSURE) << " atm" << endl;
      return EXIT_SUCCESS;
    }
    case aListCatalog:
    {
      cout << cat_arg;
      return EXIT_SUCCESS;
    }
    case aListCatalogAsHTML:
    {
      int count = cat_arg.count();
      for (int i = 0; i < count; i++)
      {
	cout << "\t<option value=" << i << ">" << cat_arg[i].getName() << "</option>" << endl;
      }
      return EXIT_SUCCESS;
    }
    case aSizeCheck:
    {
      long double tempE = est_temp(1.0,  1.0,  EARTH_ALBEDO);
      long double tempJ = est_temp(1.0,  5.2034,  GAS_GIANT_ALBEDO);
      long double tempS = est_temp(1.0,  9.5371,  GAS_GIANT_ALBEDO);
      long double tempU = est_temp(1.0, 19.1913,  GAS_GIANT_ALBEDO);
      long double tempN = est_temp(1.0, 30.0690,  GAS_GIANT_ALBEDO);
      
      cout << "Size of float: " << sizeof(float) << endl;
      cout << "Size of doubles: " << sizeof(double) << endl;
      cout << "Size of long doubles: " << sizeof(long double) << endl;
      cout << "Earth Eff Temp: " << toString(tempE) << " K, " << toString(tempE - FREEZING_POINT_OF_WATER) << " C, Earth rel: " << toString(difference(tempE, EARTH_AVERAGE_KELVIN)) << " C" << endl;
      cout << "Jupiter Eff Temp: " << toString(tempJ) << " K" << endl;
      cout << "Saturn Eff Temp: " << toString(tempS) << " K" << endl;
      cout << "Uranus Eff Temp: " << toString(tempU) << " K" << endl;
      cout << "Neptune Eff Temp: " << toString(tempN) << " K" << endl;
      return EXIT_SUCCESS;
    }
    case aListVerbosity:
    {
      cout << "Stargen " << stargen_revision << endl;
      cout << "Verbosity flags are hexidecimal numbers:" << endl;
      cout << "\t0001\tEarthlike count" << endl;
      cout << "\t0002\tTrace Min/Max" << endl;
      cout << "\t0004\tList Habitable" << endl;
      cout << "\t0008\tList Earthlike & Sphinxlike" << endl;
      cout << endl;
      cout << "\t0010\tList Gases" << endl;
      cout << "\t0020\tTrace temp iterations" << endl;
      cout << "\t0040\tGas lifetimes" << endl;
      cout << "\t0080\tList loss of accreted gas mass" << endl;
      cout << endl;
      cout << "\t0100\tInjecting, collision" << endl;
      cout << "\t0200\tChecking..., Failed..." << endl;
      cout << "\t0400\tList binary info" << endl;
      cout << "\t0800\tList accreted atmospheres" << endl;
      cout << endl;
      cout << "\t1000\tMoons (experimental)" << endl;
      cout << "\t2000\tOxygen poisoned (experimental)" << endl;
      cout << "\t4000\tTrace gas percentages" << endl;
      cout << "\t8000\tList Jovians in the ecosphere" << endl;
      cout << endl;
      cout << "\t10000\tList type diversity" << endl;
      cout << "\t20000\tTrace Surface temp interations" << endl;
      cout << "\t40000\tDisplay Roche Limits and Hill Sphere distances" << endl;
      cout << "\t80000\tDisplay mass-radius maps" << endl;
      cout << "\t100000\tTime the steps of a run" << endl;
      return EXIT_SUCCESS;
    }
    case aGenerate:
      break;
  }
  
  flag_seed = seed_arg;
  bool typed_mass = mass_arg != 0;
  if (use_solar_system && mass_arg == 1.0 && luminosity_arg == 0)
  {
    // the Sun itself, which is a little dimmer than the average G2V star
    luminosity_arg = 1.0;
    if (temp_arg == 0 && type_arg.empty())
    {
      temp_arg = 5780;
      type_arg = "G2V";
    }
  }
  if (mass_arg == 0 && luminosity_arg == 0)
  {
    // only a type or a temperature was given, so use a main sequence star of that kind
    if (is_main_sequence(type_arg))
    {
      luminosity_arg = interpolate_main_sequence(msType, main_sequence_type(type_arg), msLuminosity);
      mass_arg = luminosity_to_mass(luminosity_arg, type_arg);
    }
    else if (type_arg.empty() && temp_arg > 0)
    {
      luminosity_arg = interpolate_main_sequence(msTemp, temp_arg, msLuminosity);
      mass_arg = luminosity_to_mass(luminosity_arg);
    }
  }
  else if (temp_arg == 0 && type_arg.empty())
  {
    // only a mass or a luminosity was given
    if (luminosity_arg == 0)
    {
      luminosity_arg = mass_to_luminosity(mass_arg);
    }
    temp_arg = interpolate_main_sequence(msLuminosity, luminosity_arg, msTemp);
  }
  the_sun.setMass(mass_arg);
  the_sun.setLuminosity(luminosity_arg);
  if (the_sun.getMass() == 0 && the_sun.getLuminosity() != 0)
  {
    the_sun.setMass(luminosity_to_mass(the_sun.getLuminosity(), type_arg)); 
  }
  the_sun.setEffTemp(temp_arg);
  the_sun.setSpecType(type_arg);
  
  system_count = count_arg;
  seed_increment = incr_arg;
  
  if (ratio_arg > 0.0)
  {
    dust_density_coeff *= ratio_arg;
  }
  
  if (reuse_solar_system)
  {
    system_count = 1 + (int) (((max_mass - min_mass) / inc_mass) + 0.5);
    
    the_sun.setLuminosity(1.0);
    the_sun.setMass(1.0);
    the_sun.setAge(5E9);
    
    use_solar_system = true;
  }
  else if (do_catalog)
  {
    system_count = catalog_count + ((system_count - 1) * (catalog_count - 1));
    use_solar_system = true;
  }
  
  if (is_circumbinary && !do_catalog && !sys_no_arg && compainion_mass_arg > .001)
  {
    sun two_stars = the_sun;
    complete_star(two_stars);
    two_stars.setIsCircumbinary(true);
    two_stars.setSecondaryMass(compainion_mass_arg);
    two_stars.setSeperation(compainion_distant_arg);
    two_stars.setEccentricity(compainion_eccentricity_arg);
    if (!has_room_for_planets(two_stars))
    {
      cerr << "No planets can form around both stars, because planets can only form beyond " << (double)nearest_forming_planet(two_stars) << " AU and that is too far out." << endl;
      cerr << "Use a smaller -d, or leave out -CB for planets around the first star only." << endl;
      return EXIT_FAILURE;
    }
  }
  else if (!is_circumbinary && !do_catalog && !sys_no_arg && !use_solar_system && compainion_mass_arg > .001 && compainion_distant_arg > 0)
  {
    sun first_star = the_sun;
    complete_star(first_star);
    long double farthest = farthest_stable_orbit(first_star.getMass(), compainion_mass_arg, compainion_distant_arg, compainion_eccentricity_arg);
    long double nearest = nearest_planet(first_star.getMass(), inner_planet_factor_arg);
    if (farthest <= nearest)
    {
      cerr << "No planets can form around either star, because the other star is too close. Orbits around the first star are only stable within " << (double)max(farthest, 0.0L) << " AU, and planets form beyond " << (double)nearest << " AU." << endl;
      cerr << "Use a larger -d or a smaller -f, or add -CB for planets around both stars together." << endl;
      return EXIT_FAILURE;
    }
  }
  
  if (is_worker())
  {
    // The main process has these files open, and puts what the workers send in them
    flag_seed = worker_seed();
    redirect_worker_output(thumbnails, csv_file);
  }
  
  // SpaceEngine files can go straight into its own folder, where a web page has no use
  if (!is_worker() && system_count > 1 && out_format != ffCSVdl && out_format != ffSPACEENGINE)
  {
    if (filename_arg.size() > 0)
    {
      thumbnail_file = filename_arg;
    }
    
    open_html_file("Thumbnails", flag_seed, path, url_path, thumbnail_file, ".html", prognam, thumbnails);
  }
  
  if (!is_worker() && (out_format == ffCSV || out_format == ffCSVdl))
  {
    string csv_url;
    string cleaned_arg = "StarGen";
    
    if (filename_arg.size() > 0)
    {
      char *ptr;
      
      cleaned_arg = filename_arg;
    }
    ss.str("");
    ss << cleaned_arg << ".csv";
    csv_file_name = ss.str();
    
    open_csv_file(path, csv_file_name, csv_file);
  }
  
  if (!is_worker() && cores_arg != 1 && system_count > 1)
  {
    string reason = one_core_reason(system_count, seed_increment, reuse_solar_system, no_generate, out_format);
    int count = 1;
    
    if (reason.empty())
    {
      count = choose_worker_count(system_count);
    }
    else
    {
      cerr << "Using one core, because " << reason << "." << endl;
    }
    if (count > 1)
    {
      if (!flag_seed)
      {
	init();		// picks the seed that all the workers start from
      }
      if (start_workers(count, flag_seed))
      {
	cerr << "Using " << count << " cores." << endl;
	int result = collect_systems(system_count, use_solar_system, thumbnails, csv_file);
	if (result != EXIT_SUCCESS)
	{
	  return result;
	}
	workers_made_systems = true;
      }
      else
      {
	cerr << "Could not start more copies of StarGen, so using one core." << endl;
      }
    }
  }
  
  // A worker only makes the systems that the main process gives it
  for (index = next_system(-1); index < system_count && !workers_made_systems; index = next_system(index))
  {
    if (is_worker())
    {
      // The Solar System and the system after it have the same seed
      flag_seed = worker_seed() + ((long)(use_solar_system && index > 0 ? index - 1 : index) * seed_increment);
    }
    if (is_worker() && index > 0 && !do_catalog && !sys_no_arg)
    {
      // For a custom star, making the first system fills these in for the rest
      complete_star(the_sun);
    }
    
    //cout << "test " << index << endl;
    cout << "";
    string system_name;
    string designation;
    string cp;
    long double outer_limit;
    long double inner_dust_limit = 0;
    int sys_no = 0;
    string star_arg = flag_char + toString(0);
    bool has_known_planets = false;
    planet *seed_planets = NULL;
    bool use_seed_system = false;
    bool in_celestia;
    wide_pair pair;
    companion_star companion;
    
    init();
    
    // a short-lived star lowers this, which must not affect the stars after it
    min_age = min_age_arg;
    
    outer_limit = 0;
    
    if (do_catalog || sys_no_arg)
    {
      if (sys_no_arg)
      {
	//sys_no = sys_no_arg - 1;
	sys_no = sys_no_arg;
      }
      else
      {
	if (index >= catalog_count)
	{
	  sys_no = ((index - 1) % (catalog_count - 1)) + 1;
	}
	else
	{
	  sys_no = index;
	}
      }
      //sys_no += 1;

      star_arg = cat_arg.getStarArg(sys_no);
      sys_inc = cat_arg[sys_no].getInc();
      sys_an = cat_arg[sys_no].getAn();
      
      if (cat_arg[sys_no].getKnownPlanets() != NULL)
      {
	has_known_planets = true;
      }
      else
      {
	has_known_planets = false;
      }
      
      if ((use_known_planets || no_generate) && has_known_planets)
      {
	seed_planets = cat_arg[sys_no].getKnownPlanets();
	use_seed_system = no_generate;
      }
      else
      {
	seed_planets = NULL;
	use_seed_system = false;
      }
    
      in_celestia = cat_arg[sys_no].getInCelestia();
      
      //cout << cat_arg[sys_no].getMass() << " " << cat_arg[sys_no].getLuminosity() << " " << cat_arg[sys_no].getEffTemp() << " " << cat_arg[sys_no].getSpecType() << endl;

      the_sun.setMass(cat_arg[sys_no].getMass());
      the_sun.setLuminosity(cat_arg[sys_no].getLuminosity());
      the_sun.setEffTemp(cat_arg[sys_no].getEffTemp());
      the_sun.setSpecType(cat_arg[sys_no].getSpecType());
      if (cat_arg[sys_no].getIsCircumbinary())
      {
	the_sun.setIsCircumbinary(true);
	the_sun.setSecondaryMass(cat_arg[sys_no].getMass2());
	the_sun.setSecondaryLuminosity(cat_arg[sys_no].getLuminosity2());
	the_sun.setSecondaryEffTemp(cat_arg[sys_no].getEffTemp2());
	the_sun.setSecondarySpecType(cat_arg[sys_no].getSpecType2());
	the_sun.setSeperation(cat_arg[sys_no].getDistance());
	the_sun.setEccentricity(cat_arg[sys_no].getEccentricity());
      }
      else
      {
	the_sun.setIsCircumbinary(false);
      }
      
      if (do_catalog || sys_name_arg.empty())
      {
	system_name = cat_arg[sys_no].getName();
	designation = cat_arg[sys_no].getDesig();
      }
      else
      {
	system_name = sys_name_arg;
	designation = sys_name_arg;
      }
      
      ss.str("");
      ss << designation << "-" << flag_seed;
      file_name = ss.str();
      
      if (cat_arg[sys_no].getMass2() == 0)
      {
	inner_dust_limit = cat_arg[sys_no].getDistance();
      }
      else
      {
	inner_dust_limit = 0;
      }

      if (cat_arg[sys_no].getMass2() > .001 && !cat_arg[sys_no].getIsCircumbinary())
      {
	pair.known = true;
	pair.distance = cat_arg[sys_no].getDistance();
	pair.eccentricity = cat_arg[sys_no].getEccentricity();
	outer_limit = pair.stable_limit = farthest_stable_orbit(the_sun.getMass(), cat_arg[sys_no].getMass2(), pair.distance, pair.eccentricity);
	companion = find_companion(cat_arg, sys_no);
	pair.no_planets = companion.no_planets;
      }
      else
      {
	outer_limit = 0;
      }
    }
    else if (reuse_solar_system)
    {
      /*system_name = "Earth-";
      system_name.append(float_to_string(earth->getMass() * SUN_MASS_IN_EARTH_MASSES));*/
      ss.str("");
      ss << "Earth-" << (earth->getMass() * SUN_MASS_IN_EARTH_MASSES);
      system_name = ss.str();
      file_name = designation = system_name;
      
      outer_limit = 0;
    }
    else
    {
      stringstream ss;
      // A typed mass is used in full, so that masses such as 1.0900001 and 1.0900002 don't share a file
      ss << setprecision(typed_mass ? MEANINGFUL_DIGITS : 6) << the_sun.getMass();
      string mass_name = ss.str();
      ss.str("");
      if (!sys_name_arg.empty())
      {
	system_name = sys_name_arg;
	designation = sys_name_arg;
      }
      else
      {
	ss.str("");
	ss << prognam << " " << flag_seed << "-" << mass_name;
	system_name = ss.str();
	designation = prognam;
      }
      ss.str("");
      ss << designation << "-" << flag_seed << "-" << mass_name;
      file_name = ss.str();
    }
    
    if (compainion_mass_arg > .001)
    {
      long double m2 = compainion_mass_arg;
      long double e = compainion_eccentricity_arg;
      long double a = compainion_distant_arg;
      
      if (is_circumbinary)
      {
	the_sun.setIsCircumbinary(true);
	the_sun.setSecondaryMass(m2);
	the_sun.setSecondaryLuminosity(compainion_lum_arg);
	the_sun.setSecondaryEffTemp(compainion_eff_arg);
	the_sun.setSecondarySpecType(companion_spec_arg);
	the_sun.setEccentricity(e);
	the_sun.setSeperation(a);
	outer_limit = 0;
      }
      else
      {
	outer_limit = farthest_stable_orbit(the_sun.getMass(), m2, a, e);
	pair = wide_pair();
	companion = companion_star();
	if (a > 0)
	{
	  pair.known = true;
	  pair.distance = a;
	  pair.eccentricity = e;
	  pair.stable_limit = outer_limit;
	  companion = custom_companion(m2, compainion_lum_arg, compainion_eff_arg, companion_spec_arg);
	}
      }
    }
    
    string page_name = system_name;
    string companion_name;
    string companion_designation;
    string companion_letter;
    long double companion_limit = 0;
    sun lone_companion;		// the other star, if it gets no planets here
    bool has_lone_companion = false;
    if (companion.found)
    {
      star &other = companion.the_star;
      if (other.getName().empty())
      {
	name_pair(string(system_name), system_name, companion_name);
	name_pair(string(designation), designation, companion_designation);
      }
      else
      {
	companion_name = other.getName();
	companion_designation = other.getDesig();
      }
      pair.companion = companion_name;
      
      companion_limit = farthest_stable_orbit(other.getMass(), the_sun.getMass(), pair.distance, pair.eccentricity);
      if (reuse_solar_system)
      {
	companion.found = false;
	pair.no_planets = "-a only makes the Solar System";
      }
      else if (do_catalog && companion.in_catalog)
      {
	// It gets its planets when its own turn comes
	companion.found = false;
	pair.no_planets = "they are on its own page";
      }
      else if (companion_limit <= nearest_planet(other.getMass(), inner_planet_factor_arg))
      {
	companion.found = false;
	pair.no_planets = "the other star is too close";
      }
      else
      {
	if (page_name == system_name || !other.getName().empty())
	{
	  page_name = system_name + " and " + companion_name;
	}
	pair_letters(system_name, companion_name, pair.letter, companion_letter);
      }
      if (!companion.found && !(do_catalog && companion.in_catalog))
      {
	has_lone_companion = true;
	lone_companion.setMass(other.getMass());
	lone_companion.setLuminosity(other.getLuminosity());
	lone_companion.setEffTemp(other.getEffTemp());
	lone_companion.setSpecType(other.getSpecType());
	lone_companion.setName(companion_name);
	lone_companion.setDesignation(companion_designation);
      }
      // Both stars formed together, so neither can be older than the other can get
      pair.companion_life = 1.0E10 * (other.getMass() / other.getLuminosity());
    }
    the_sun.setWidePair(pair);
    the_sun.setName(system_name);
    if ((do_catalog || sys_no_arg) && (do_catalog || sys_name_arg.empty()))
    {
      the_sun.setDesignation(designation);
    }
    
    if (flag_verbose & 0x0400 && outer_limit > 0.0)
    {
      cerr << system_name << ", Outer Limit: " << toString(outer_limit) << endl;
    }
    if (system_count == 1 && filename_arg.size() > 0)
    {
      file_name = filename_arg;
    }

    file_name = replaceStrChar(file_name, ' ', '-');
    file_name = replaceStrChar(file_name, '\'', '-');

    earthlike = habitable = habitable_jovians = habitable_superterrans = potential_habitable = 0;
    earthlike_moons = habitable_moons = habitable_superterran_moons = potential_habitable_moons = 0;
    
    if (reuse_solar_system)
    {
      seed_planets = mercury;
      use_seed_system = true;
    }
    else if (use_solar_system)
    {
      if  (index == 0)
      {
	seed_planets = mercury;
	use_seed_system = true;
      }
      else
      {
	use_seed_system = false;
	if (!use_known_planets)
	{
	  seed_planets = NULL;
	}
	if (has_known_planets && use_known_planets && no_generate)
	{
	  use_seed_system = true;
	}
      }
    }
    
    for (int i = 0; i < 16; i++)
    {
      type_counts[i] = 0;
    }
    type_count = 0;
    //cout << index << endl;
    // -FeH comes first, then the published metallicity of a real star. Without those, start_disk() makes one.
    the_sun.forgetMetallicity();
    if (seed_planets != mercury)
    {
      if (has_metallicity_arg)
      {
	the_sun.setMetallicity(metallicity_arg);
      }
      else if ((do_catalog || sys_no_arg) && cat_arg[sys_no].hasMetallicity())
      {
	the_sun.setMetallicity(cat_arg[sys_no].getMetallicity());
      }
    }
    
    // Stars that are known to have planets kept their disk
    if (pair.known && seed_planets == NULL && !has_known_planets && !keeps_disk(pair.distance, flag_seed))
    {
      pair.disk_lost = true;
      the_sun.setWidePair(pair);
    }
    
    the_sun_clone = the_sun;
    generate_stellar_system(the_sun, use_seed_system, seed_planets, star_arg, system_name, inner_dust_limit, outer_limit, ecc_coef_arg, inner_planet_factor_arg, do_gases, do_moons);
    
    vector<star_with_planets> stars(1);
    // Planets know the rest about their star, but without any it has to come from here
    stars[0].the_sun = innermost_planet != NULL ? the_sun_clone : the_sun;
    stars[0].planets = innermost_planet;
    stars[0].from_catalog = use_seed_system;
    stars[0].name = system_name;
    stars[0].designation = designation;
    stars[0].svg_name = file_name;
    stars[0].inc = sys_inc;
    stars[0].an = sys_an;
    
    if (companion.found)
    {
      star &other = companion.the_star;
      star_with_planets second;
      planet *known_planets = (use_known_planets || no_generate) ? other.getKnownPlanets() : NULL;
      
      second.from_catalog = no_generate && known_planets != NULL;
      second.name = companion_name;
      second.designation = companion_designation;
      second.svg_name = file_name + "-" + companion_letter;
      second.inc = other.getInc() != 0 ? other.getInc() : sys_inc;
      second.an = other.getAn() != 0 ? other.getAn() : sys_an;
      
      second.the_sun.setMass(other.getMass());
      second.the_sun.setLuminosity(other.getLuminosity());
      second.the_sun.setEffTemp(other.getEffTemp());
      second.the_sun.setSpecType(other.getSpecType());
      second.the_sun.setName(companion_name);
      if (the_sun.hasDesignation())
      {
	second.the_sun.setDesignation(companion_designation);
      }
      // Stars that form together have the same metals, unless they were measured. The Sun's is 0.
      if (has_metallicity_arg)
      {
	second.the_sun.setMetallicity(metallicity_arg);
      }
      else if (other.hasMetallicity())
      {
	second.the_sun.setMetallicity(other.getMetallicity());
      }
      else if (the_sun.hasMetallicity() || seed_planets == mercury)
      {
	second.the_sun.setMetallicity(the_sun.getMetallicity());
      }
      
      wide_pair second_pair = pair;
      second_pair.letter = companion_letter;
      second_pair.companion = system_name;
      second_pair.stable_limit = companion_limit;
      second_pair.companion_life = 0;
      second_pair.age = the_sun.getAge();
      // The first star's planets come out the same as without this
      system_seed = companion_seed(flag_seed);
      second_pair.disk_lost = other.getKnownPlanets() == NULL && !keeps_disk(pair.distance, system_seed);
      second.the_sun.setWidePair(second_pair);
      srand(system_seed);
      the_sun_clone = second.the_sun;
      generate_stellar_system(second.the_sun, second.from_catalog, known_planets, star_arg, companion_name, 0, companion_limit, ecc_coef_arg, inner_planet_factor_arg, do_gases, do_moons);
      if (innermost_planet != NULL)
      {
	second.the_sun = the_sun_clone;
      }
      second.planets = innermost_planet;
      stars.push_back(second);
    }
    
    planet *a_planet;
    int counter;
    int wt_type_count = type_count;
    int norm_type_count = 0;
    
    if (type_counts[0] > 0)
    {
      wt_type_count += 1; // Unknown
    }
    if (type_counts[1] > 0)
    {
      wt_type_count += 3; // Rock
    }
    if (type_counts[2] > 0)
    {
      wt_type_count += 16; // Venusian
    }
    if (type_counts[3] > 0)
    {
      wt_type_count += 20; // Terrestrial
    }
    if (type_counts[4] > 0)
    {
      wt_type_count += 12; // Gas Dwarf
    }
    if (type_counts[5] > 0)
    {
      wt_type_count += 11; // Neptunian
    }
    if (type_counts[6] > 0)
    {
      wt_type_count += 2; // Jovian
    }
    if (type_counts[7] > 0)
    {
      wt_type_count += 15; // Martian
    }
    if (type_counts[8] > 0)
    {
      wt_type_count += 18; // Water
    }
    if (type_counts[9] > 0)
    {
      wt_type_count += 14; // Ice
    }
    if (type_counts[10] > 0)
    {
      wt_type_count += 13; // Asteroids
    }
    if (type_counts[11] > 0)
    {
      wt_type_count += 10; // 1-Face
    }
    
    counter = 0;
    for (star_with_planets &a_star : stars)
    {
      for (a_planet = a_star.planets; a_planet != NULL; a_planet = a_planet->next_planet, counter++);
    }
    
    norm_type_count = wt_type_count - (counter - type_count);
    
    if (max_type_count < norm_type_count)
    {
      max_type_count = norm_type_count;
    }
    
    if (flag_verbose & 0x10000)
    {
      cerr << "System " << flag_seed << " - " << system_name << " (-s" << flag_seed << " -" << star_arg << ") has " << type_count << " types out of " << counter << " planets. [" << norm_type_count << "]" << endl;
    }
    
    total_habitable += habitable;
    total_potentially_habitable += potential_habitable;
    total_earthlike += earthlike;
    if (passes_world_filters(flags_arg) && ((!(only_habitable || only_multi_habitable || only_jovian_habitable || only_earthlike || only_three_habitable || only_potential_habitable)) || (only_habitable && (habitable > 0) && !only_jovian_habitable) || (only_habitable && only_jovian_habitable && habitable > 0 && habitable_jovians > 0) || (only_multi_habitable && (habitable > 1) && !only_jovian_habitable) || (only_multi_habitable && only_jovian_habitable && habitable > 1 && habitable_jovians > 0) || (only_earthlike && (earthlike > 0) && !only_jovian_habitable) || (only_earthlike && only_jovian_habitable && earthlike > 0 && habitable_jovians > 0) || (only_jovian_habitable && (habitable_jovians > 0) && !(only_earthlike || only_multi_habitable || only_habitable || only_three_habitable)) || (only_three_habitable && only_jovian_habitable && habitable > 2 && habitable_jovians > 0) || (only_three_habitable && (habitable > 2)) || (only_potential_habitable && potential_habitable > 0)))
    {
      string system_url, svg_url;
      
      ss.str("");
      ss << url_path << subdir << file_name << ".html";
      system_url = ss.str();
      
      if (out_format == ffHTML)
      {
	start_saving();
	open_html_file(page_name, flag_seed, path, url_path, file_name, ".html", prognam, html_file);
	stop_saving();
      }
      for (star_with_planets &a_star : stars)
      {
	// Some of the functions below look at these
	the_sun_clone = a_star.the_sun;
	innermost_planet = a_star.planets;
	
	ss.str("");
	ss << url_path << subdir << a_star.svg_name << ".svg";
	svg_url = ss.str();
	switch (out_format)
	{
	  case ffSVG:
	    if (innermost_planet == NULL)
	    {
	      cerr << a_star.name << " has no planets, so there is no picture of them." << endl;
	    }
	    create_svg_file(innermost_planet, path, a_star.svg_name, ".svg", prognam, do_moons);
	    break;
	  case ffHTML:
	    if (graphic_format == gfSVG)
	    {
	      create_svg_file(innermost_planet, path, a_star.svg_name, ".svg", prognam, do_moons);
	    }
	    if (system_count > 1)	// otherwise that page isn't open
	    {
	      html_thumbnails(innermost_planet, thumbnails, a_star.name, url_path, system_url, svg_url, file_name, false, true, false, do_moons, graphic_format, do_gases);
	    }
	    html_thumbnails(innermost_planet, html_file, a_star.name, url_path, system_url, svg_url, file_name, true, false, true, do_moons, graphic_format, do_gases);
	    break;
	  case ffTEXT:
	    text_describe_system(innermost_planet, do_gases, flag_seed, do_moons);
	    break;
	  case ffCSV:
	  case ffCSVdl:
	    csv_describe_system(csv_file, innermost_planet, do_gases, flag_seed, do_moons);
	    break;
	  case ffCELESTIA:
	    celestia_describe_system(innermost_planet, a_star.designation, a_star.name, flag_seed, a_star.inc, a_star.an, do_moons);
	    break;
	}
      }
      if (out_format == ffSPACEENGINE)
      {
	spaceengine_system for_spaceengine;
	const bool from_table = the_sun.hasDesignation();
	for_spaceengine.seed = flag_seed;
	// SpaceEngine's Solar System is better than ours, so ours doesn't go into it
	const bool solar_system = seed_planets == mercury || (from_table && designation == "Sol");
	for_spaceengine.real_star = from_table && !solar_system && !is_fictional_star(flag_char, designation);
	if (spaceengine_no_stars)
	{
	  if (!from_table && sys_name_arg.empty())
	  {
	    cerr << "-SEns adds planets to a star that SpaceEngine has, so it needs the name of one, such as \"Tau Ceti\" at the end." << endl;
	    return EXIT_FAILURE;
	  }
	  for_spaceengine.real_star = !(from_table && solar_system);
	}
	if (solar_system)
	{
	  // -a uses the same seed for many systems, but each has its own name
	  for_spaceengine.world_suffix = "$SG" + (reuse_solar_system ? designation : toString(flag_seed));
	}
	for (star_with_planets &a_star : stars)
	{
	  spaceengine_star next;
	  // Planets know the most about their star, such as its age
	  next.the_sun = a_star.planets != NULL ? a_star.planets->getTheSun() : a_star.the_sun;
	  next.planets = a_star.planets;
	  for_spaceengine.stars.push_back(next);
	}
	if (has_lone_companion)
	{
	  spaceengine_star next;
	  next.the_sun = lone_companion;
	  sun &first = for_spaceengine.stars[0].the_sun;
	  next.the_sun.setAge(first.getAge());
	  if (first.hasMetallicity())
	  {
	    next.the_sun.setMetallicity(first.getMetallicity());
	  }
	  for_spaceengine.stars.push_back(next);
	}
	if (!from_table && sys_name_arg.empty() && !reuse_solar_system)
	{
	  for_spaceengine.old_name = prognam;
	  for_spaceengine.new_name = "StarGen";
	}
	else if (!from_table && !sys_name_arg.empty() && system_count > 1 && !for_spaceengine.real_star)
	{
	  for_spaceengine.old_name = sys_name_arg;
	  for_spaceengine.new_name = sys_name_arg + " " + toString(flag_seed);
	}
	else if (solar_system && from_table)
	{
	  for_spaceengine.old_name = designation;
	  for_spaceengine.new_name = "StarGen " + designation;
	}
	string title = filename_arg;
	if (title.empty() && system_count > 1)
	{
	  title = sys_name_arg.empty() ? "StarGen" : sys_name_arg;
	}
	spaceengine_describe_system(for_spaceengine, do_gases, do_moons, title);
      }
      if (out_format == ffHTML)
      {
	// Both stars come first on the page, and then the planets of each
	for (star_with_planets &a_star : stars)
	{
	  the_sun_clone = a_star.the_sun;
	  html_describe_system(a_star.planets, do_gases, do_moons, url_path, html_file);
	}
	start_saving();
	close_html_file(html_file);
	stop_saving();
      }
      if (habitable > 1 && flag_verbose & 0x0001)
      {
	cerr << "System " << flag_seed << " - " << system_name << " (-s" << flag_seed << " -" << star_arg << ") has " << habitable << " planets with breathable atmospheres." << endl;
      }
    }
    
    if (!(use_solar_system && index == 0))
    {
      flag_seed += seed_increment;
    }
    
    if (reuse_solar_system)
    {
      earth->setDustMass(earth->getDustMass() + EM(inc_mass));
    }
    
    for (star_with_planets &a_star : stars)
    {
      if (a_star.from_catalog)
      {
	forget_details(a_star.planets, do_moons);
      }
    }
    free_generations();
    
    if (is_worker())
    {
      send_system();
    }
  }
  
  if (is_worker())
  {
    report_times();
    return EXIT_SUCCESS;
  }
  if (!workers_made_systems)
  {
    report_times();
  }
  
  if (flag_verbose & 0x0001 || flag_verbose & 0x0002)
  {
    cerr << "Earthlike planets: " << total_earthlike << endl;
    cerr << "Breathable atmospheres: " << total_habitable << endl;
    cerr << "Breathable g range: " << toString(min_breathable_g) << " - " << toString(max_breathable_g) << endl;
    cerr << "Terrestrial g range: " << toString(min_breathable_terrestrial_g) << " - " << toString(max_breathable_terrestrial_g) << endl;
    cerr << "Breathable pressure range: " << toString(min_breathable_p) << " - " << toString(max_breathable_p) << endl;
    cerr << "Breathable temp range: " << toString(min_breathable_temp - EARTH_AVERAGE_KELVIN) << " C - " << toString(max_breathable_temp - EARTH_AVERAGE_KELVIN) << " C" << endl;
    cerr << "Breathable illumination range: " << toString(min_breathable_l) << " - " << toString(max_breathable_l) << endl;
    cerr << "Terrestrial illumination range: " << toString(min_breathable_terrestrial_l) << " - " << toString(max_breathable_terrestrial_l) << endl;
    cerr << "Max moon mass: " << toString(max_moon_mass * SUN_MASS_IN_EARTH_MASSES) << " Earth Masses" << endl;
  }
  
  if (out_format == ffSPACEENGINE)
  {
    spaceengine_finish();
  }
  
  if (system_count > 1 && out_format != ffSPACEENGINE)
  {
    if (out_format == ffHTML)
    {
      if (do_gases)
      {
	html_thumbnail_totals(thumbnails);
      }
      close_html_file(thumbnails);
    }
  }
  
  return EXIT_SUCCESS;
}

// Known planets are used again for the next system, so this takes away what was worked out for this one
static void forget_details(planet *planets, bool do_moons)
{
  planet *ptr = NULL;
  planet *node = NULL;
  planet *next = NULL;
  for (ptr = planets; ptr != NULL; ptr = ptr->next_planet)
  {
    ptr->setImf(0);
    ptr->setRmf(0);
    ptr->setCmf(0);
    if (do_moons)
    {
      for (node = ptr->first_moon; node != NULL; node = next)
      {
	next = node->next_planet;
	if (node->getDeletable())
	{
	  delete node;
	}
	else
	{
	  node->setMoonA(0);
	  node->setMoonE(0);
	  node->setImf(0);
	  node->setRmf(0);
	  node->setCmf(0);
	  node->next_planet = node->reconnect_to;
	}
	//cout << "Deleted World" << endl;
      }
      ptr->first_moon = ptr->first_moon_backup;
    }
  }
}

void init()
{
  if (!flag_seed)
  {
    time_t temp_time;
    unsigned seed = (unsigned)(time(&temp_time));
    srand(seed);
    flag_seed = rand();
  }
  srand(flag_seed);
  system_seed = flag_seed;
  clear_belts();
  clear_comets();
}

int system_counter = 0;

// Works out what is still unknown about the star from what is known
static void complete_star(sun &the_sun)
{
  if (the_sun.getLuminosity() == 0)
  {
    the_sun.setLuminosity(mass_to_luminosity(the_sun.getMass(), the_sun.getSpecType()));
  }
  if (the_sun.getMass() == 0)
  {
    the_sun.setMass(luminosity_to_mass(the_sun.getLuminosity(), the_sun.getSpecType()));
  }
  
  if (the_sun.getEffTemp() == 0)
  {
    the_sun.setEffTemp(spec_type_to_eff_temp(the_sun.getSpecType()));
  }
}

void generate_stellar_system(sun &the_sun, bool use_seed_system, planet *seed_system, string star_arg, string system_name, long double inner_dust_limit, long double outer_planet_limit, long double ecc_coef, long double inner_planet_factor, bool do_gases, bool do_moons)
{
  do_gases = (flags_arg_clone & fDoGases) != 0;
  do_moons = (flags_arg_clone & fDoMoons) != 0;
  system_counter++;
  long double outer_dust_limit;
  
  if (!the_sun.getIsCircumbinary())
  {
    outer_dust_limit = stellar_dust_limit(the_sun.getMass());
  }
  else
  {
    outer_dust_limit = stellar_dust_limit(the_sun.getCombinedMass());
  }
  
  complete_star(the_sun);
  max_age = max_age_backup;
  long double max_age_of_star = the_sun.getLife();
  if (max_age_of_star > age_limit)
  {
    max_age_of_star = age_limit;
  }
  const wide_pair pair = the_sun.getWidePair();
  if (pair.companion_life > 0 && max_age_of_star > pair.companion_life)
  {
    max_age_of_star = pair.companion_life;
  }
  if (max_age > max_age_of_star)
  {
    max_age = max_age_of_star;
  }
  if (min_age > max_age_of_star)
  {
    min_age = max_age_of_star;
  }
  if (use_seed_system)
  {
    // No planets are made here, so there is no disk that needs a random metallicity
    innermost_planet = seed_system;
    the_sun.setAge(random_number(min_age, max_age));
  }
  else
  {
    innermost_planet = dist_planetary_masses(the_sun, inner_dust_limit, outer_dust_limit, outer_planet_limit, dust_density_coeff, ecc_coef, inner_planet_factor, seed_system, do_moons);
    the_sun.setAge(random_number(min_age, max_age));
  }
  if (pair.age > 0)
  {
    the_sun.setAge(pair.age);
  }
  //cout << "test" << system_counter << endl;
  generate_planets(the_sun, !use_seed_system, star_arg, system_name, do_gases, do_moons);
  generate_belts(innermost_planet, the_sun, !use_seed_system, outer_planet_limit);
  generate_comets(innermost_planet, the_sun, !use_seed_system, outer_planet_limit);
}

// Checks one filter in the versions that count only planets (-Ep) or only moons (-Em)
static bool has_enough(int filter, int worlds, int moons, int needed)
{
  return (!(planet_filters & filter) || worlds - moons >= needed) && (!(moon_filters & filter) || moons >= needed);
}

// Checks -T, and all the filters that count only planets or only moons. A system
// has to pass every one of them.
static bool passes_world_filters(int flags_arg)
{
  if ((flags_arg & fOnlySuperTerans) && habitable_superterrans == 0)
  {
    return false;
  }
  return has_enough(fOnlyEarthlike, earthlike, earthlike_moons, 1)
    && has_enough(fOnlyHabitable, habitable, habitable_moons, 1)
    && has_enough(fOnlyMultiHabitable, habitable, habitable_moons, 2)
    && has_enough(fOnlyThreeHabitable, habitable, habitable_moons, 3)
    && has_enough(fOnlySuperTerans, habitable_superterrans, habitable_superterran_moons, 1)
    && has_enough(fOnlyPotentialHabitable, potential_habitable, potential_habitable_moons, 1);
}

void generate_planets(sun &the_sun, bool random_tilt, string star_arg, string system_name, bool do_gases, bool do_moons)
{
  do_gases = (flags_arg_clone & fDoGases) != 0;
  do_moons = (flags_arg_clone & fDoMoons) != 0;
  planet *the_planet;
  int planet_no = 0;
  planet *moon;
  int moons = 0;
  
  name_planets(innermost_planet, the_sun);
  for (the_planet = innermost_planet, planet_no = 1; the_planet != NULL; the_planet = the_planet->next_planet, planet_no++)
  {
    string planet_id;
    stringstream ss;
    
    ss.str("");
    ss << system_name <<" (-s" << toString(flag_seed) << " -" << star_arg << ") " << the_planet->getName();
    planet_id = ss.str();
    //cout << planet_id << endl;
    if (!(the_planet->getKnownRadius() > 0))
    {
      the_planet->setImf(0);
      the_planet->setRmf(0);
      the_planet->setCmf(0);
    }
    
    if (!the_sun.getIsCircumbinary())
    {
      generate_planet(the_planet, planet_no, the_sun, random_tilt, planet_id, do_gases, do_moons, false, the_sun.getMass());
    }
    else
    {
      generate_planet(the_planet, planet_no, the_sun, random_tilt, planet_id, do_gases, do_moons, false, the_sun.getCombinedMass());
    }
    
    generate_rings(the_planet, the_sun, planet_no, do_moons);
    name_moons(the_planet);
    
    check_planet(the_planet, planet_id, false);
    
    if (do_moons)
    {
      for (moon = the_planet->first_moon, moons = 1; moon != NULL; moon = moon->next_planet, moons++)
      {
	string moon_id;
	
	ss.str("");
	ss << planet_id << " " << moon->getName();
	moon_id = ss.str();
	
	check_planet(moon, moon_id, true);
      }
    }
  }
}

void generate_planet(planet* the_planet, int planet_no, sun& the_sun, bool random_tilt, string planet_id, bool do_gases, bool do_moons, bool is_moon, long double parent_mass)
{
  do_gases = (flags_arg_clone & fDoGases) != 0;
  do_moons = (flags_arg_clone & fDoMoons) != 0;
  long double tmp;
  long double ecc_coef = 0.077;
  long double lambda;
  long double the_fudged_radius = 0.0;
  
  if (do_moons && !is_moon)
  {
    srandf(system_seed + (1000 * planet_no));
  }
  
  the_planet->setTheSun(the_sun);
  the_planet->setTideMass(parent_mass);
  
  the_planet->setOrbitZone(orb_zone(the_sun.getREcosphere(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES), the_planet->getA()));
  
  the_planet->setHzd(calcHzd(the_planet));
  
  assign_composition(the_planet, the_sun, is_moon);

  if (!is_moon)
  {
    the_planet->setOrbPeriod(period(the_planet->getA(), the_planet->getMass(), parent_mass));
    if (random_tilt || the_planet->getAxialTilt() == 0)
    {
      the_planet->setAxialTilt(inclination(the_planet->getA(), parent_mass));
    }
  }
  else
  {
    the_planet->setOrbPeriod(period(the_planet->getMoonA(), the_planet->getMass(), parent_mass));
    if (random_tilt || the_planet->getAxialTilt() == 0)
    {
      the_planet->setAxialTilt(inclination(the_planet->getMoonA(), parent_mass));
    }
  }
  
  the_planet->setInclination(gaussian(1.0));
  
  the_planet->setAscendingNode(random_number(0.0, 360.0));
  the_planet->setLongitudeOfPericenter(random_number(0.0, 360.0));
  the_planet->setMeanLongitude(random_number(0.0, 360.0));
  
  the_planet->setExosphericTemp(EARTH_EXOSPHERE_TEMP / pow2(the_planet->getA() / the_sun.getREcosphere(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES)));
  the_planet->setRmsVelocity(rms_vel(MOL_NITROGEN, the_planet->getExosphericTemp()));
  the_planet->setCoreRadius(radius_improved(the_planet->getDustMass(), the_planet->getImf(), the_planet->getRmf(), the_planet->getCmf(), false, the_planet->getOrbitZone(), the_planet));
  
  the_planet->setDensity(empirical_density(the_planet->getMass(), the_planet->getA(), the_sun.getREcosphere(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES), true));
  the_planet->setRadius(volume_radius(the_planet->getMass(), the_planet->getDensity()));
  
  the_planet->setSurfAccel(acceleration(the_planet->getMass(), the_planet->getRadius()));
  the_planet->setSurfGrav(gravity(the_planet->getSurfAccel()));
  
  the_planet->setMolecWeight(min_molec_weight(the_planet));
  
  bool force_gas_giant = false;
  if ((the_planet->getGasMass() / the_planet->getMass()) > 0.05 && (the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) > 10.0)
  {
    force_gas_giant = true;
  }
  if (((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) > 1.0 && (the_planet->getGasMass() / the_planet->getMass()) > 0.05 && min_molec_weight(the_planet) <= 4.0) || ((the_planet->getGasMass() / the_planet->getMass()) > 0.2 && the_planet->getA() < 0.8) || force_gas_giant) // it's a gas planet
  {
    if ((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) <= 10.0)
    {
      the_planet->setType(tSubSubGasGiant); // it's a gas dwarf
    }
    else if ((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) <= 50.0)
    {
      the_planet->setType(tSubGasGiant); // it's a neptunian
    }
    else if (((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) / JUPITER_MASS) >= 13.0)
    {
      the_planet->setType(tBrownDwarf); // it's a brown dwarf
    }
    else
    {
      the_planet->setType(tGasGiant); // it's a jovian
    }
  }
  else // If not, it's rocky.
  {
    the_fudged_radius = fudged_radius(the_planet->getMass(), the_planet->getImf(), the_planet->getRmf(), the_planet->getCmf(), the_planet->getGasGiant(), the_planet->getOrbitZone(), the_planet);
    the_planet->setRadius(radius_improved(the_planet->getMass(), the_planet->getImf(), the_planet->getRmf(), the_planet->getCmf(), false, the_planet->getOrbitZone(), the_planet));
    the_planet->setDensity(volume_density(the_planet->getMass(), the_planet->getRadius()));
    
    the_planet->setSurfAccel(acceleration(the_planet->getMass(), the_planet->getRadius()));
    the_planet->setSurfGrav(gravity(the_planet->getSurfAccel()));
    
    if ((the_planet->getGasMass() / the_planet->getMass()) > 0.000001)
    {
      long double h2_mass = the_planet->getGasMass() * 0.85;
      long double he_mass = (the_planet->getGasMass() - h2_mass) * 0.999;
      
      long double h2_loss = 0.0;
      long double he_loss = 0.0;
      
      long double h2_life = gas_life(MOL_HYDROGEN, the_planet);
      long double he_life = gas_life(HELIUM, the_planet);
      
      if (h2_life < the_sun.getAge())
      {
	h2_loss = ((1.0 - (1.0 / exp(the_sun.getAge() / h2_life))) * h2_mass);
	
	the_planet->setGasMass(the_planet->getGasMass() - h2_loss);
	
	the_planet->setSurfAccel(acceleration(the_planet->getMass(), the_planet->getRadius()));
	the_planet->setSurfGrav(gravity(the_planet->getSurfAccel()));
      }
      
      if (he_life < the_sun.getAge())
      {
	he_loss = ((1.0 - (1.0 / exp(the_sun.getAge() / he_life))) * he_mass);
	
	the_planet->setGasMass(the_planet->getGasMass() - he_loss);
	
	the_planet->setSurfAccel(acceleration(the_planet->getMass(), the_planet->getRadius()));
	the_planet->setSurfGrav(gravity(the_planet->getSurfAccel()));
      }
      
      if ((h2_loss + he_loss) > .000001 && flag_verbose & 0x0080)
      {
	cerr << planet_id << "\tLosing gas: H2: " << toString(h2_loss * SUN_MASS_IN_EARTH_MASSES) << " EM, He: " << toString(he_loss * SUN_MASS_IN_EARTH_MASSES) << " EM" << endl;
      }
    }
  }
  
  the_planet->setDay(day_length(the_planet, parent_mass, is_moon));
  the_planet->setOblateness(calcOblateness(the_planet));
  
  the_planet->setEscVelocity(escape_vel(the_planet->getMass(), the_planet->getRadius()));
  
  if (is_gas_planet(the_planet))
  {
    the_planet->setGreenhouseEffect(false);
    the_planet->setVolatileGasInventory(INCREDIBLY_LARGE_NUMBER);
    the_planet->setSurfPressure(INCREDIBLY_LARGE_NUMBER);
    
    the_planet->setBoilPoint(INCREDIBLY_LARGE_NUMBER);
    
    the_planet->setGreenhsRise(0);
    
    the_planet->setHydrosphere(1);
    the_planet->setCloudCover(1);
    the_planet->setIceCover(0);
    the_planet->setSurfGrav(gravity(the_planet->getSurfAccel()));
    if (force_gas_giant)
    {
      the_planet->setMolecWeight(about(0.5, 0.1));
    }
    else
    {
      the_planet->setMolecWeight(min_molec_weight(the_planet));
    }
    
    gas_giant_temperature_albedo(the_planet, parent_mass, is_moon);
    //the_planet->setDay(day_length(the_planet, parent_mass, is_moon));
    //the_planet->setOblateness(calcOblateness(the_planet));
    
    the_planet->setDensity(volume_density(the_planet->getMass(), the_planet->getRadius()));
    
    the_planet->setEstimatedTerrTemp(est_temp(the_sun.getREcosphere(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES), the_planet->getA(), EARTH_ALBEDO));
    
    if (do_gases)
    {
      the_sun = the_planet->getTheSun();
      calculate_gases(the_sun, the_planet, planet_id);
    }
    
    long double temp = the_planet->getEstimatedTerrTemp();
    
    if (is_habitable_jovian(the_planet))
    {
      habitable_jovians++;
      
      if (flag_verbose & 0x8000)
      {
	string planet_type, moon_string;
	planet_type = type_string(the_planet);
	if (the_planet->first_moon != NULL)
	{
	  moon_string = " WITH MOON";
	}
	else
	{
	  moon_string = "";
	}
	cerr << planet_id << "\t" << planet_type << " (" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM " << toString(the_sun.getAge() / 1.0E9) << " By)" << moon_string << " with earth-like temperature (" << toString(temp - FREEZING_POINT_OF_WATER) << " C, " << toString(32.0 + ((temp - FREEZING_POINT_OF_WATER) * 1.8)) << " F, " << (temp - EARTH_AVERAGE_KELVIN) << " C Earth)." << endl;
      }
    }
  }
  else
  {
    the_planet->setEstimatedTemp(est_temp(the_sun.getREcosphere(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES), the_planet->getA(),  EARTH_ALBEDO));
    the_planet->setEstimatedTerrTemp(est_temp(the_sun.getREcosphere(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES), the_planet->getA(),  EARTH_ALBEDO));
    
    the_planet->setSurfGrav(gravity(the_planet->getSurfAccel()));
    the_planet->setMolecWeight(min_molec_weight(the_planet));
    
    set_tidal_heat(the_planet, eff_temp(the_sun.getREcosphere(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES), the_planet->getA(), EARTH_ALBEDO));
    the_planet->setGreenhouseEffect(grnhouse(the_sun.getREcosphere(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES), habitable_zone_position(the_planet)));
    long double fudged_escape_velocity = escape_vel(the_planet->getMass(), the_fudged_radius);
    the_planet->setVolatileGasInventory(vol_inventory(the_planet->getMass(), fudged_escape_velocity, the_planet->getRmsVelocity(), the_sun.getMass(), the_planet->getOrbitZone(), the_planet->getGreenhouseEffect(), the_planet->getGasMass() > 0.0));
    the_planet->setSurfPressure(pressure(the_planet->getVolatileGasInventory(), the_fudged_radius, the_planet->getSurfGrav()));
    
    if (the_planet->getSurfPressure() == 0.0)
    {
      the_planet->setBoilPoint(0.0);
    }
    else
    {
      the_planet->setBoilPoint(boiling_point(the_planet->getSurfPressure()));
    }
    
    iterate_surface_temp(the_planet, do_gases);
    
    if (do_gases)
    {
      the_sun = the_planet->getTheSun();
      calculate_gases(the_sun, the_planet, planet_id);
    }
    
    assign_type(the_sun, the_planet, planet_id, is_moon, do_gases, false);
  }
  
  the_planet->setHzc(calcHzc(the_planet));
  the_planet->setHza(calcHza(the_planet));
  the_planet->setEsi(calcEsi(the_planet));
  the_planet->setSph(calcSph(the_planet));
  
  if (do_moons && !is_moon)
  {
    bool skip_minor_moons = false;
    long double moon_mass = 0.0;
    int n;
    stringstream ss;
    string moon_id;
    long double temp_hill_sphere = 0;
    long double min_rand_distance = 0;
    if (the_planet->first_moon != NULL)
    {
      planet *ptr = NULL;
      planet *prev = NULL;
      planet *next_moon = NULL;
      
      // reset moon distances for predefined moons
      /*for (n = 0, ptr = the_planet->first_moon; ptr != NULL; ptr = next_moon)
      {
	next_moon = ptr->next_planet;
	ptr->setMoonA(0);
	ptr->setMoonE(0);
      }*/
      
      long double hill_sphere = 0.0;
      
      hill_sphere = the_planet->getA() * KM_PER_AU * pow(the_planet->getMass() / (3.0 * the_sun.getMass()), 1.0 / 3.0);
      long double max_distance = max_moon_distance(the_planet, the_sun);
      
      for (n = 0, ptr = the_planet->first_moon; ptr != NULL; ptr = next_moon)
      //for (n = 0; n < the_planet->getMoonCount(); n++)
      {
	next_moon = ptr->next_planet;
	moon_mass += ptr->getMass() * SUN_MASS_IN_EARTH_MASSES;
	
	long double roche_limit = 0.0;
	long double distance = 0.0;
	long double eccentricity = 0.0;
	
	ptr->setA(the_planet->getA());
	ptr->setE(the_planet->getE());
	ptr->setOrbitZone(the_planet->getOrbitZone());
	
	assign_composition(ptr, the_sun, true);
	
	ss.str("");
	ss << planet_id << "-" << toString(n + 1);
	moon_id = ss.str();
	ss.str("");
	
	//generate_planet(ptr, n, the_sun, random_tilt, moon_id, do_gases, do_moons, true, the_planet->getMass());
	ptr->setRadius(radius_improved(ptr->getMass(), ptr->getImf(), ptr->getRmf(), ptr->getCmf(), false, ptr->getOrbitZone(), ptr));
	ptr->setDensity(volume_density(ptr->getMass(), ptr->getRadius()));
	
	roche_limit = 2.44 * the_planet->getRadius() * pow(the_planet->getDensity() / ptr->getDensity(), 1.0 / 3.0);
	
	bool known_orbit = ptr->getKnownMoonA() > 0;
	
	if (known_orbit || ((roche_limit * 1.5) < max_distance && max_distance > (the_planet->getRadius() * 2.5)))
	{
	  bool done = false;
	  bool bad_place;
	  bool to_many_tries = false;
	  planet *the_moon = NULL;
	  long double hill_sphere2 = 0;
	  int tries = 0;
	  if (known_orbit)
	  {
	    distance = ptr->getKnownMoonA() * KM_PER_AU;
	    eccentricity = ptr->getKnownMoonE();
	    done = true;
	  }
	  while (!done)
	  {
	    tries++;
	    if (tries > 20)
	    {
	      to_many_tries = true;
	      break;
	    }
	    bad_place = false;
	    
	    if ((roche_limit * 1.5) > (the_planet->getRadius() * 2.5))
	    {
	      min_rand_distance = roche_limit * 1.5;
	    }
	    else
	    {
	      min_rand_distance = the_planet->getRadius() * 2.5;
	    }
	    
	    distance = random_moon_distance(min_rand_distance, max_distance);
	    eccentricity = random_number(0, 0.01); // I know I should use random_eccentricity here but I want to prevent orbits from crossing each other
	    for (the_moon = the_planet->first_moon; the_moon != NULL; the_moon = the_moon->next_planet)
	    {
	      hill_sphere2 = the_moon->getMoonA() * KM_PER_AU * pow(the_moon->getMass() / (3.0 * the_planet->getMass()), 1.0 / 3.0);
	      temp_hill_sphere = distance * pow(ptr->getMass() / (3.0 * the_planet->getMass()), 1.0 / 3.0);
	      if (((the_moon->getMoonA() * KM_PER_AU) >= (distance - temp_hill_sphere) && (the_moon->getMoonA() * KM_PER_AU) <= (distance + temp_hill_sphere)) || (distance >= ((the_moon->getMoonA() * KM_PER_AU) - hill_sphere2) && distance <= ((the_moon->getMoonA() * KM_PER_AU) + hill_sphere2)))
	      {
		bad_place = true;
		break;
	      }
	    }
	    if (!bad_place)
	    {
	      done = true;
	    }
	  }
	  
	  if (to_many_tries)
	  {
	    bool dont_break = false;
	    if (flag_verbose & 0x1000)
	    {
	      cerr << "  " << planet_id << ": can't fit anymore moons!" << endl;
	    }
	    skip_minor_moons = true;
	    planet *node = NULL;
	    planet *next = NULL;
	    for (node = ptr; node != NULL; node = next)
	    {
	      next = node->next_planet;
	      if (node->getDeletable())
	      {
		delete node;
	      }
	      else
	      {
		node->next_planet = node->reconnect_to;
		n = 0;
		the_planet->first_moon = the_planet->first_moon_backup;
		ptr = the_planet->first_moon;
		dont_break = true;
		continue;
	      }
	    }
	    if (prev != NULL)
	    {
	      prev->next_planet = NULL;
	    }
	    else
	    {
	      the_planet->first_moon = NULL;
	    }
	    /*for (int m = n; m < the_planet->getMoonCount(); m++)
	    {
	      the_planet->deleteMoon(m);
	    }*/
	    if (!dont_break)
	    {
	      break;
	    }
	  }
	  else
	  {
	    ptr->setMoonA(distance / KM_PER_AU);
	    ptr->setMoonE(eccentricity);
	    
	    ptr->setOrbPeriod(period(ptr->getMoonA(), ptr->getMass(), the_planet->getMass()));
	    ptr->setType(tUnknown);
	    generate_planet(ptr, n, the_sun, random_tilt, moon_id, do_gases, do_moons, true, the_planet->getMass());
	    
	    if (flag_verbose & 0x40000)
	    {
	      cerr << "   Roche limit: R = " << toString(the_planet->getRadius()) << ", rM = " << toString(the_planet->getDensity()) << ", rm = " << toString(ptr->getDensity()) << " -> " << toString(roche_limit) << " km" << endl;
	      cerr << "   Hill Sphere: a = " << toString(the_planet->getA() * KM_PER_AU) << ", m = " << toString(the_planet->getMass() * SOLAR_MASS_IN_KILOGRAMS) << ", M = " << toString(the_sun.getMass() * SOLAR_MASS_IN_KILOGRAMS) << " -> " << toString(hill_sphere) << " km" << endl;
	      cerr << moon_id << " Moon orbit: a = " << toString(ptr->getMoonA() * KM_PER_AU) << " km, e = " << toString(ptr->getMoonE()) << endl;
	    }
	    
	    if (flag_verbose & 0x1000)
	    {
	      cerr << "  " << planet_id << ": (" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM) " << n << " " << toString(ptr->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM" << endl;
	    }
	    prev = ptr;
	  }
	}
	else
	{
	  if (flag_verbose & 0x1000)
	  {
	    cerr << "  " << planet_id << " lost moons due to gravity of the sun!" << endl;
	  }
	  skip_minor_moons = true;
	  // delete moons
	  planet *node = NULL;
	  planet *next = NULL;
	  for (node = the_planet->first_moon; node != NULL; node = next)
	  {
	    next = node->next_planet;
	    if (node->getDeletable())
	    {
	      delete node;
	    }
	    else
	    {
	      node->next_planet = node->reconnect_to;
	      n = 0;
	      the_planet->first_moon = the_planet->first_moon_backup;
	      ptr = the_planet->first_moon;
	      continue;
	    }
	  }
	  n = 0;
	  the_planet->first_moon = NULL;
	  /*for (int m = 0; m < the_planet->getMoonCount(); m++)
	   *	    {
	   *	      the_planet->deleteMoon(m);
	   }*/
	  break;
	}
      }
    }
    
    if (skip_minor_moons || the_planet->getOnlyKnownMoons())
    {
      the_planet->setMinorMoons(0);
    }
    else
    {
      the_planet->setMinorMoons(poisson(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES));
    }
    
    if (the_planet->getMinorMoons() > 0 || the_planet->getOnlyKnownMoons())
    {
      long double max_total_moon_mass;
      long double remaining_moon_mass;
      long double new_moon_mass;
      long double new_moon_gas_mass;
      long double min_new_moon_mass = 1.0 / 100000000000.0;
      planet *tmp = NULL;
      planet *ref = NULL;
      int attempts = 0;
      bool done2 = false;
      bool too_many_tries = false;
      bool bad_place2;
      long double hill_sphere3 = 0;
      long double hill_sphere4 = 0;
      long double roche_limit2 = 0;
      int tries2 = 0;
      
      hill_sphere3 = the_planet->getA() * KM_PER_AU * pow(the_planet->getMass() / (3.0 * the_sun.getMass()), 1.0 / 3.0);
      long double max_distance2 = max_moon_distance(the_planet, the_sun);
      if ((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) > 1000.0)
      {
	max_total_moon_mass = the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES * 0.05;
      }
      else if ((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) > 10.0)
      {
	max_total_moon_mass = the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES * (1.5 / 10000.0);
      }
      else if ((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) > 0.5)
      {
	if (the_planet->getRadius() > 15000.0)
	{
	  max_total_moon_mass = the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES * 0.01;
	}
	else
	{
	  max_total_moon_mass = the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES * 0.05;
	}
      }
      else
      {
	max_total_moon_mass = the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES * (1.5 / 10000.0);
      }
      remaining_moon_mass = max_total_moon_mass - moon_mass;
      
      // get the pointer to the last moon in the list
      if (the_planet->first_moon != NULL)
      {
	tmp = the_planet->first_moon;
	while (true)
	{
	  if (tmp->next_planet == NULL)
	  {
	    break;
	  }
	  tmp = tmp->next_planet;
	}
      }
      else
      {
	tmp = NULL;
      }
      
      n++;
      int moon_count = 0;
      while (true)
      {
	done2 = false;
	ss.str("");
	ss << planet_id << "-" << toString(n);
	moon_id = ss.str();
	ss.str("");
	
	if (the_planet->getOnlyKnownMoons() || remaining_moon_mass <= 0.0 || attempts > 5 || moon_count > the_planet->getMinorMoons() || max_distance2 <= the_planet->getRadius())
	{
	  break;
	}
	planet *new_moon = NULL;
	new_moon = new planet();
	new_moon->setPlanetNo(n);
	new_moon->setOrbitZone(the_planet->getOrbitZone());
	new_moon->setA(the_planet->getA());
	new_moon->setE(the_planet->getE());
	new_moon->setHzd(the_planet->getHzd());
	
	double r1 = randf();
	double maxln = exp(1.0);
	double r2 = log(1.0 + (maxln * r1)) / 1.33;
	
	new_moon_mass = r2 * remaining_moon_mass;
	
	if (new_moon_mass < min_new_moon_mass)
	{
	  new_moon_mass = min_new_moon_mass;
	}
	
	if (new_moon_mass > 10.0)
	{
	  new_moon_gas_mass = new_moon_mass * random_number(0.05, 1.0);
	  new_moon->setGasGiant(true);
	}
	else
	{
	  new_moon_gas_mass = 0;
	  new_moon->setGasGiant(false);
	}
	new_moon->setDustMass((new_moon_mass - new_moon_gas_mass) / SUN_MASS_IN_EARTH_MASSES);
	new_moon->setGasMass(new_moon_gas_mass / SUN_MASS_IN_EARTH_MASSES);
	
	assign_composition(new_moon, the_sun, true);
	
	//generate_planet(new_moon, n, the_sun, random_tilt, moon_id, do_gases, do_moons, true, the_planet->getMass());
	new_moon->setRadius(radius_improved(new_moon->getMass(), new_moon->getImf(), new_moon->getRmf(), new_moon->getCmf(), false, new_moon->getOrbitZone(), new_moon));
	new_moon->setDensity(volume_density(new_moon->getMass(), new_moon->getRadius()));
	
	long double distance2;
	long double eccentricity2;
	
	roche_limit2 = 2.44 * the_planet->getRadius() * pow(the_planet->getDensity() / new_moon->getDensity(), 1.0 / 3.0);
	if ((roche_limit2 * 1.5) >= max_distance2)
	{
	  if (flag_verbose & 0x1000)
	  {
	    cerr << "  " << planet_id << ": Can't add anymore moons!" << endl;
	  }
	  delete new_moon;
	  break;
	}
	tries2 = 0;
	while (!done2)
	{
	  tries2++;
	  bad_place2 = false;
	  too_many_tries = false;
	  distance2 = random_moon_distance(roche_limit2 * 1.5, max_distance2);
	  eccentricity2 = random_number(0, 0.01); // I know I should use random_eccentricity here but I want to prevent orbits from crossing each other
	  if (flag_verbose & 0x1000)
	  {
	    cerr << "  " << planet_id << ": Attempting to add moon (" << toString(new_moon->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EU) at " << toString(distance2) << " km with eccentricity of " << toString(eccentricity2) << endl;
	  }
	  
	  for (ref = the_planet->first_moon; ref != NULL; ref = ref->next_planet)
	  {
	    hill_sphere4 = ref->getMoonA() * KM_PER_AU * pow(ref->getMass() / (3.0 * the_planet->getMass()), 1.0 / 3.0);
	    temp_hill_sphere = distance2 * pow(new_moon->getMass() / (3.0 * the_planet->getMass()), 1.0 / 3.0);
	    //cout << toString(distance2) << " " << toString(distance2 - temp_hill_sphere) << " " << toString(distance2 + temp_hill_sphere) << endl;
	    if (((ref->getMoonA() * KM_PER_AU) >= (distance2 - temp_hill_sphere) && (ref->getMoonA() * KM_PER_AU) <= (distance2 + temp_hill_sphere)) || (distance2 >= ((ref->getMoonA() * KM_PER_AU) - hill_sphere4) && distance2 <= ((ref->getMoonA() * KM_PER_AU) + hill_sphere4)))
	    {
	      bad_place2 = true;
	      if (flag_verbose & 0x1000)
	      {
		cerr << "  Failed due to neighboring moon." << endl;
	      }
	      break;
	    }
	  }
	  if (!bad_place2 || tries2 > 20)
	  {
	    done2 = true;
	  }
	  if (tries2 > 20)
	  {
	    too_many_tries = true;
	  }
	}
	new_moon->setMoonA(distance2 / KM_PER_AU);
	new_moon->setMoonE(eccentricity2);
	if (bad_place2 || too_many_tries)
	{
	  delete new_moon;
	  attempts++;
	  if (flag_verbose & 0x1000)
	  {
	    cerr << "  Failed to add moon." << endl;
	  }
	}
	else
	{
	  attempts = 0;
	  generate_planet(new_moon, n, the_sun, random_tilt, moon_id, do_gases, do_moons, true, the_planet->getMass());
	  if (tmp != NULL)
	  {
	    tmp->next_planet = new_moon;
	    tmp = tmp->next_planet;
	  }
	  else
	  {
	    the_planet->first_moon = new_moon;
	    tmp = the_planet->first_moon;
	  }
	  //the_planet->addMoon(new_moon);
	  remaining_moon_mass -= new_moon_mass;
	  moon_mass += new_moon_mass;
	  n++;
	  moon_count++;
	  
	  if (flag_verbose & 0x40000)
	  {
	    cerr << "   Roche limit: R = " << toString(the_planet->getRadius()) << ", rM = " << toString(the_planet->getDensity()) << ", rm = " << toString(new_moon->getDensity()) << " -> " << toString(roche_limit2) << " km" << endl;
	    cerr << "   Hill Sphere: a = " << toString(the_planet->getA() * KM_PER_AU) << ", m = " << toString(the_planet->getMass() * SOLAR_MASS_IN_KILOGRAMS) << ", M = " << toString(the_sun.getMass() * SOLAR_MASS_IN_KILOGRAMS) << " -> " << toString(hill_sphere3) << " km" << endl;
	    cerr << moon_id << " Moon orbit: a = " << toString(new_moon->getMoonA() * KM_PER_AU) << " km, e = " << toString(new_moon->getMoonE()) << endl;
	  }
	  
	  if (flag_verbose & 0x1000)
	  {
	    cerr << "  New Moon for " << planet_id << ": (" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM) " << n << " " << toString(new_moon->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM" << endl;
	  }
	}
      }
      
      if (the_planet->first_moon != NULL)
      {
	// reorder the moons
	the_planet->sortMoons();
	
	// make some modifications to the moons
	int moon_number = 0;
	for (tmp = the_planet->first_moon, moon_number = 1; tmp != NULL; tmp = tmp->next_planet, moon_number++)
	{
	  tmp->setPlanetNo(moon_number);
	  ss.str("");
	  ss << planet_id << "-" << tmp->getPlanetNo();
	  moon_id = ss.str();
	  
	  // change inclinations
	  long double fdist = (tmp->getMoonA() * KM_PER_AU) / max_distance2;
	  long double fmass = pow(moon_mass / (tmp->getMass() * SUN_MASS_IN_EARTH_MASSES), 0.2);
	  tmp->setInclination(fdist * fmass * tmp->getInclination());
	  
	  if (tmp->getGasMass() == 0)
	  {
	    // we don't want moons with too thick an atmosphere
	    if (tmp->getSurfPressure() > 6000)
	    {
	      tmp->setType(tUnknown);
	      tmp->setSurfPressure(calcPhlPressure(tmp) * EARTH_SURF_PRES_IN_MILLIBARS);
	      while (tmp->getSurfPressure() > 6000)
	      {
		tmp->setSurfPressure(tmp->getSurfPressure() - 1.0);
	      }
	      iterate_surface_temp(tmp, do_gases);
	      if (do_gases)
	      {
		tmp->clearGases();
		calculate_gases(the_sun, tmp, moon_id);
	      }
	      assign_type(the_sun, tmp, moon_id, true, do_gases, false);
	    }
	  }
	  
	  tmp->setHzc(calcHzc(tmp));
	  tmp->setHza(calcHza(tmp));
	  tmp->setEsi(calcEsi(tmp));
	  tmp->setSph(calcSph(tmp));
	}
      }
    }
  }
}

void check_planet(planet* the_planet, string planet_id, bool is_moon)
{
  int tIndex = 0;
  
  if (the_planet->getType() == tUnknown)
  {
    tIndex = 0;
  }
  else if (the_planet->getType() == tRock)
  {
    tIndex = 1;
  }
  else if (the_planet->getType() == tVenusian)
  {
    tIndex = 2;
  }
  else if (the_planet->getType() == tTerrestrial)
  {
    tIndex = 3;
  }
  else if (the_planet->getType() == tSubSubGasGiant)
  {
    tIndex = 4;
  }
  else if (the_planet->getType() == tSubGasGiant)
  {
    tIndex = 5;
  }
  else if (the_planet->getType() == tGasGiant)
  {
    tIndex = 6;
  }
  else if (the_planet->getType() == tMartian)
  {
    tIndex = 7;
  }
  else if (the_planet->getType() == tWater)
  {
    tIndex = 8;
  }
  else if (the_planet->getType() == tIce)
  {
    tIndex = 9;
  }
  else if (the_planet->getType() == tAsteroids)
  {
    tIndex = 10;
  }
  else if (the_planet->getType() == t1Face)
  {
    tIndex = 11;
  }
  else if (the_planet->getType() == tBrownDwarf)
  {
    tIndex = 12;
  }
  else if (the_planet->getType() == tIron)
  {
    tIndex = 13;
  }
  else if (the_planet->getType() == tCarbon)
  {
    tIndex = 14;
  }
  else if (the_planet->getType() == tOil)
  {
    tIndex = 15;
  }
  
  if (type_counts[tIndex] == 0)
  {
    ++type_count;
  }
  
  ++type_counts[tIndex];
  
  unsigned int breathe = breathability(the_planet);
  
  //if (breathe == BREATHABLE && the_planet->getA() > habitable_zone_distance(the_planet->getTheSun(), RECENT_VENUS) && the_planet->getA() < habitable_zone_distance(the_planet->getTheSun(), EARLY_MARS))
  total_worlds++;
  if (is_habitable(the_planet))
  {
    bool list_it = false;
    long double illumination = calcLuminosity(the_planet);
    
    habitable++;
    if (is_moon)
    {
      habitable_moons++;
    }
    
    if (is_habitable_earth_like(the_planet))
    {
      total_habitable_earthlike++;
      total_habitable_conservative++;
      total_habitable_optimistic++;
    }
    else if (is_habitable_conservative(the_planet))
    {
      total_habitable_conservative++;
      total_habitable_optimistic++;
    }
    else if (is_habitable_optimistic(the_planet))
    {
      total_habitable_optimistic++;
    }
    
    if (((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) >= 5.0 && (the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) < 10.0) || (convert_km_to_eu(the_planet->getRadius()) >= 1.5 && convert_km_to_eu(the_planet->getRadius()) <= 2.5))
    {
      habitable_superterrans++;
      if (is_moon)
      {
	habitable_superterran_moons++;
      }
    }
    
    if (min_breathable_temp > the_planet->getSurfTemp() || min_breathable_temp == 0.0)
    {
      min_breathable_temp = the_planet->getSurfTemp();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (max_breathable_temp < the_planet->getSurfTemp())
    {
      max_breathable_temp = the_planet->getSurfTemp();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (min_breathable_g > the_planet->getSurfGrav() || min_breathable_g == 0.0)
    {
      min_breathable_g = the_planet->getSurfGrav();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (max_breathable_g < the_planet->getSurfGrav())
    {
      max_breathable_g = the_planet->getSurfGrav();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (min_breathable_l > illumination || min_breathable_l == 0.0)
    {
      min_breathable_l = illumination;
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (max_breathable_l < illumination)
    {
      max_breathable_l = illumination;
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (the_planet->getType() == tTerrestrial)
    {
      if (min_breathable_terrestrial_g > the_planet->getSurfGrav() || min_breathable_terrestrial_g == 0.0)
      {
	min_breathable_terrestrial_g = the_planet->getSurfGrav();
	
	if (flag_verbose & 0x0002)
	{
	  list_it = true;
	}
      }
      
      if (max_breathable_terrestrial_g < the_planet->getSurfGrav())
      {
	max_breathable_terrestrial_g = the_planet->getSurfGrav();
	
	if (flag_verbose & 0x0002)
	{
	  list_it = true;
	}
      }
      
      if (min_breathable_terrestrial_l > illumination || min_breathable_terrestrial_l == 0.0)
      {
	min_breathable_terrestrial_l = illumination;
	
	if (flag_verbose & 0x0002)
	{
	  list_it = true;
	}
      }
      
      if (max_breathable_terrestrial_l < illumination)
      {
	max_breathable_terrestrial_l = illumination;
	
	if (flag_verbose & 0x0002)
	{
	  list_it = true;
	}
      }
    }
    
    // A world without air has no pressure to report. 0 also means that there is no minimum yet.
    if (the_planet->getSurfPressure() > 0.0 && (min_breathable_p > the_planet->getSurfPressure() || min_breathable_p == 0.0))
    {
      min_breathable_p = the_planet->getSurfPressure();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (max_breathable_p < the_planet->getSurfPressure())
    {
      max_breathable_p = the_planet->getSurfPressure();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (min_breathable_mass > the_planet->getMass() || min_breathable_mass == 0.0)
    {
      min_breathable_mass = the_planet->getMass();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (max_breathable_mass < the_planet->getMass())
    {
      max_breathable_mass = the_planet->getMass();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (flag_verbose & 0x0004)
    {
      list_it = true;
    }
    
    if (list_it)
    {
      cerr << type_string(the_planet) << "\tp=" << toString(the_planet->getSurfPressure()) << "\tm=" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << "\tg=" << toString(the_planet->getSurfGrav()) << "\tt=" << toString(the_planet->getSurfTemp() - EARTH_AVERAGE_KELVIN) << "\tl=" << toString(illumination) << "\t" << planet_id << endl;
    }
  }
  else if (is_potentialy_habitable(the_planet))
  {
    potential_habitable++;
    if (is_moon)
    {
      potential_habitable_moons++;
    }
    bool list_it = false;
    long double illumination = calcLuminosity(the_planet);
    
    if (is_potentialy_habitable_earth_like(the_planet))
    {
      total_potentially_habitable_earthlike++;
      total_potentially_habitable_conservative++;
      total_potentially_habitable_optimistic++;
    }
    else if (is_potentialy_habitable_conservative(the_planet))
    {
      total_potentially_habitable_conservative++;
      total_potentially_habitable_optimistic++;
    }
    else if (is_potentialy_habitable_optimistic(the_planet))
    {
      total_potentially_habitable_optimistic++;
    }
    
    if (min_potential_temp > the_planet->getSurfTemp() || min_potential_temp == 0.0)
    {
      min_potential_temp = the_planet->getSurfTemp();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (max_potential_temp < the_planet->getSurfTemp())
    {
      max_potential_temp = the_planet->getSurfTemp();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (min_potential_g > the_planet->getSurfGrav() || min_potential_g == 0.0)
    {
      min_potential_g = the_planet->getSurfGrav();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (max_potential_g < the_planet->getSurfGrav())
    {
      max_potential_g = the_planet->getSurfGrav();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (min_potential_l > illumination || min_potential_l == 0.0)
    {
      min_potential_l = illumination;
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (max_potential_l < illumination)
    {
      max_potential_l = illumination;
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (the_planet->getType() == tTerrestrial || (the_planet->getType() == t1Face && the_planet->getHydrosphere() >= 0.05 && the_planet->getHydrosphere() <= 0.8))
    {
      if (min_breathable_terrestrial_g > the_planet->getSurfGrav() || min_breathable_terrestrial_g == 0.0)
      {
	min_breathable_terrestrial_g = the_planet->getSurfGrav();
	
	if (flag_verbose & 0x0002)
	{
	  list_it = true;
	}
      }
      
      if (max_breathable_terrestrial_g < the_planet->getSurfGrav())
      {
	max_breathable_terrestrial_g = the_planet->getSurfGrav();
	
	if (flag_verbose & 0x0002)
	{
	  list_it = true;
	}
      }
      
      if (min_breathable_terrestrial_l > illumination || min_breathable_terrestrial_l == 0.0)
      {
	min_breathable_terrestrial_l = illumination;
	
	if (flag_verbose & 0x0002)
	{
	  list_it = true;
	}
      }
      
      if (max_breathable_terrestrial_l < illumination)
      {
	max_breathable_terrestrial_l = illumination;
	
	if (flag_verbose & 0x0002)
	{
	  list_it = true;
	}
      }
    }
    
    if (the_planet->getSurfPressure() > 0.0 && (min_potential_p > the_planet->getSurfPressure() || min_potential_p == 0.0))
    {
      min_potential_p = the_planet->getSurfPressure();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (max_potential_p < the_planet->getSurfPressure())
    {
      max_potential_p = the_planet->getSurfPressure();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (min_potential_mass > the_planet->getMass() || min_potential_mass == 0.0)
    {
      min_potential_mass = the_planet->getMass();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (max_potential_mass < the_planet->getMass())
    {
      max_potential_mass = the_planet->getMass();
      
      if (flag_verbose & 0x0002)
      {
	list_it = true;
      }
    }
    
    if (flag_verbose & 0x0004)
    {
      list_it = true;
    }
    
    if (list_it)
    {
      cerr << type_string(the_planet) << "\tp=" << toString(the_planet->getSurfPressure()) << "\tm=" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << "\tg=" << toString(the_planet->getSurfGrav()) << "\tt=" << toString(the_planet->getSurfTemp() - EARTH_AVERAGE_KELVIN) << "\tl=" << toString(illumination) << "\t" << planet_id << endl;
    }
  }
  
  if (is_moon && max_moon_mass < the_planet->getMass())
  {
    max_moon_mass = the_planet->getMass();
    
    if (flag_verbose & 0x0002)
    {
      cerr << type_string(the_planet) << "\tp=" << toString(the_planet->getSurfPressure()) << "\tm=" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << "\tg=" << toString(the_planet->getSurfGrav()) << "\tt=" << toString(the_planet->getSurfTemp() - EARTH_AVERAGE_KELVIN) << "\t" << planet_id << endl;
    }
  }
  
  if ((flag_verbose & 0x0800) && (the_planet->getDustMass() * SUN_MASS_IN_EARTH_MASSES) >= 0.0006 && (the_planet->getGasMass() * SUN_MASS_IN_EARTH_MASSES) >= 0.0006 && the_planet->getType() != tGasGiant && the_planet->getType() != tSubGasGiant && the_planet->getType() != tBrownDwarf)
  {
    int core_size = (int)((50.0 * the_planet->getCoreRadius()) / the_planet->getRadius());
    
    if (core_size <= 49)
    {
      cerr << type_string(the_planet) << "\tp=" << toString(the_planet->getCoreRadius()) << "\tr=" << toString(the_planet->getRadius()) << "\tm=" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << "\t" << planet_id << "\t" << (50 - core_size) << endl;
    }
  }
  
  long double rel_temp = (the_planet->getSurfTemp() - FREEZING_POINT_OF_WATER) - EARTH_AVERAGE_CELSIUS;
  long double seas = the_planet->getHydrosphere() * 100.0;
  long double clouds = the_planet->getCloudCover() * 100.0;
  long double pressure = the_planet->getSurfPressure() / EARTH_SURF_PRES_IN_MILLIBARS;
  long double ice = the_planet->getIceCover() * 100.0;
  long double gravity = the_planet->getSurfGrav();
  //unsigned int breathe = breathability(the_planet);
  breathe = breathability(the_planet);
  
  if (is_earth_like(the_planet))
  {
    earthlike++;
    if (is_moon)
    {
      earthlike_moons++;
    }
    
    if (flag_verbose & 0x0008)
    {
      cerr << type_string(the_planet) <<"\tp=" << toString(the_planet->getSurfPressure()) << "\tm=" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << "\tg=" << toString(the_planet->getSurfGrav()) << "\tt=" << toString(the_planet->getSurfTemp() - EARTH_AVERAGE_KELVIN) <<"\t" << habitable << " " << planet_id << "\tEarth-like" << endl;
    }
  }
  else if (breathe == BREATHABLE && gravity > 1.3 && rel_temp < -2.0 && ice < 10.0 && habitable > 1)
  {
    if (flag_verbose & 0x0008)
    {
      cerr << type_string(the_planet) << "\tp=" << toString(the_planet->getSurfPressure()) << "\tm=" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << "\tg=" << toString(the_planet->getSurfGrav()) << "\tt=" << toString(the_planet->getSurfTemp() - EARTH_AVERAGE_KELVIN) << "\t" << habitable << " " << planet_id << "\tSphinx-like" << endl;
    }
  }
}

void assign_type(sun &the_sun, planet *the_planet, string planet_id, bool is_moon, bool do_gases, bool second_time)
{
  if (the_planet->getSurfPressure() < 1.0)
  {
    if (the_planet->getRadius() < round_threshold(the_planet->getDensity()))
    {
      the_planet->setType(tAsteroids);
    }
    else
    {
      if (the_planet->getImf() > 0.5 || the_planet->getIceCover() >= 0.5)
      {
	the_planet->setType(tIce);
      }
      else if ((the_planet->getImf() + the_planet->getRmf()) < 0.2)
      {
	the_planet->setType(tIron);
      }
      else if (the_planet->getCmf() >= 0.75)
      {
	the_planet->setType(tCarbon);
      }
      else
      {
	the_planet->setType(tRock);
      }
    }
  }
  /*else if (the_planet->getSurfPressure() > 6000.0 && the_planet->getMolecWeight() <= 2.0) // Retains Hydrogen
  {
    the_planet->setType(tSubSubGasGiant);
  }*/
  else
  {
    if ((((int)the_planet->getDay() == (int)(the_planet->getOrbPeriod() * 24.0)) || the_planet->getResonantPeriod()) && !is_moon)
    {
      the_planet->setType(t1Face);
      if (!second_time)
      {
	makeHabitable(the_sun, the_planet, planet_id, is_moon, do_gases);
      }
    }
    else if (the_planet->getImf() >= 0.05 && the_planet->getHydrosphere() == 0.0)
    {
      the_planet->setType(tIce);
      /*the_planet->setIceCover(the_planet->getIceCover() + the_planet->getHydrosphere());
      if (the_planet->getIceCover() > 1.0)
      {
	the_planet->setIceCover(1.0);
      }*/
      the_planet->setHydrosphere(0.0);
      if (!second_time)
      {
	makeHabitable(the_sun, the_planet, planet_id, is_moon, do_gases);
      }
    }
    else if (the_planet->getHydrosphere() >= 0.8) // In Star Trek, any planet that is 80% covered with water, it is considered an ocean planet
    {
      if (the_planet->getCmf() >= 0.75)
      {
	the_planet->setType(tOil);
      }
      else
      {
	the_planet->setType(tWater);
      }
      if (!second_time)
      {
	makeHabitable(the_sun, the_planet, planet_id, is_moon, do_gases);
      }
    }
    else if (the_planet->getIceCover() >= 0.8) // In Star Trek, any planet that is 80% covered with ice, it is considered an ice planet
    {
      the_planet->setType(tIce);
      if (!second_time)
      {
	makeHabitable(the_sun, the_planet, planet_id, is_moon, do_gases);
      }
    }
    else if (the_planet->getHydrosphere() >= 0.05)
    {
      if (the_planet->getCmf() >= 0.75)
      {
	the_planet->setType(tOil);
      }
      else
      {
	the_planet->setType(tTerrestrial);
      }
      if (!second_time)
      {
	makeHabitable(the_sun, the_planet, planet_id, is_moon, do_gases);
      }
    }
    else if (the_planet->getSurfTemp() > the_planet->getBoilPoint())
    {
      the_planet->setType(tVenusian);
      if (!second_time)
      {
	makeHabitable(the_sun, the_planet, planet_id, is_moon, do_gases);
      }
    }
    else if ((the_planet->getGasMass() / the_planet->getMass()) > 0.0001)
    {
      the_planet->setType(tIce); // Accreted gas but no Greenhouseor or liquid water
      the_planet->setIceCover(1.0);
      if (!second_time)
      {
	makeHabitable(the_sun, the_planet, planet_id, is_moon, do_gases);
      }
    }
    else if (the_planet->getSurfPressure() < 250)
    {
      the_planet->setType(tMartian);
      if (!second_time)
      {
	makeHabitable(the_sun, the_planet, planet_id, is_moon, do_gases);
      }
    }
    else if (the_planet->getSurfTemp() < FREEZING_POINT_OF_WATER)
    {
      the_planet->setType(tIce);
      if (!second_time)
      {
	makeHabitable(the_sun, the_planet, planet_id, is_moon, do_gases);
      }
    }
    else
    {
      the_planet->setType(tUnknown);
      if (!second_time)
      {
	makeHabitable(the_sun, the_planet, planet_id, is_moon, do_gases);
      }
      
      if (flag_verbose & 0x0001)
      {
	string one_face_string;
	if (((int)the_planet->getDay() == (int)(the_planet->getOrbPeriod() * 24.0)) || the_planet->getResonantPeriod())
	{
	  one_face_string = "(1-Face)";
	}
	else
	{
	  one_face_string = "";
	}
	cerr << type_string(the_planet) << "\tp=" << toString(the_planet->getSurfPressure()) << "\tm=" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << "\tg=" << toString(the_planet->getSurfGrav()) << "\tt=" << toString(the_planet->getSurfTemp() - EARTH_AVERAGE_KELVIN) << "\t" << planet_id << "\t Unknown " << one_face_string << endl;
      }
    }
  }
}