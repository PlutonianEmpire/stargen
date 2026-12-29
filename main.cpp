#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include "andromeda.h"
#include "belts.h"
#include "comets.h"
#include "cham.h"
#include "const.h"
#include "dole.h"
#include "elements.h"
#include "ic3094.h"
#include "jimb.h"
#include "Planetary_Habitability_Laboratory.h"
#include "planets.h"
#include "radius_tables.h"
#include "rings.h"
#include "ring_universe.h"
#include "solstation.h"
#include "spaceengine.h"
#include "stargen.h"
#include "star_metallicities.h"
#include "star_trek.h"
#include "structs.h"
#include "utils.h"
#include "workers.h"

using namespace std;

void initData();
void usage(string);
static bool check_ages();
static int world_filter(const string &);
static bool read_world_filter(const string &, int &);
static bool read_value(int argc, char **argv, int option, const char *needs, const char *example, string &value);

int main(int argc, char **argv)
{
  actions action = aGenerate;
  string flag_char = "?";
  string path = SUBDIR;
  string url_path_arg = "";
  string filename_arg = "";
  string arg_name = "";
  char arg_name_temp[80] = "";

  bool use_stdout = false;
  string prognam;
  long double mass_arg = 0.0;
  long double luminosity_arg = 0.0;
  long seed_arg = 0;
  int count_arg = 1;
  int increment_arg = 1;
  catalog star_catalog;
  int sys_no_arg = 0;

  long double ratio_arg = 0.0;
  long double ecc_coef_arg = 0.077; //seb: dole value
  long double inner_planet_factor_arg = 0.3; //seb: dole value

  int flags_arg = 0;
  int out_format = ffHTML;
  int graphic_format = gfGIF;
	
  const char *c;
  bool skip = false;
  int index = 0;
  
  string temp_string;

#ifdef macintosh
  _ftype  = 'TEXT';
  _fcreator = 'R*ch';
  argc = ccommand (&argv);
#endif
  
  set_program_arguments(argc, argv);

  initData();

  prognam = argv[0];
  if ((c = strrchr(prognam.c_str(), DIRSEP[0])) != NULL)
  {
    prognam = c + 1;
  }
  
  if (argc <= 1)
  {
    usage(prognam);
    return EXIT_FAILURE;
  }
  
  // need to somehow parse arguments
  bool first_part_of_name = true;
  for (int i = 0; i < argc; i++)
  {
    skip = false;
    temp_string = argv[i];
    if (compare_string_char(temp_string, 0, "-"))
    {
      if (compare_string_char(temp_string, 1, "-"))
      {
	use_stdout = true;
      }
      else if (read_worker_option(argv[i]))
      {
	// StarGen started itself to use another core
      }
      else if (compare_string_char(temp_string, 1, "cores", 5))
      {
	string number = temp_string.substr(6);
	if (number.length() > 4 || number.find_first_not_of("0123456789") != string::npos || (!number.empty() && atoi(number.c_str()) == 0))
	{
	  cout << "Number of cores -cores (" << number << ") must be a whole number above 0, or left out to use as many as suit your computer" << endl;
	  return EXIT_FAILURE;
	}
	cores_arg = atoi(number.c_str());
      }
      else if (compare_string_char(temp_string, 1, "belts", 5))
      {
	string number = temp_string.substr(6);
	if (number.length() > 5 || number.find_first_not_of("0123456789") != string::npos || atoi(number.c_str()) > MOST_BELT_BODIES)
	{
	  cerr << "Number of bodies -belts (" << number << ") must be a whole number from 0 to " << MOST_BELT_BODIES << ", or left out for " << DEFAULT_BELT_BODIES << endl;
	  return EXIT_FAILURE;
	}
	do_belts = true;
	belt_bodies_arg = number.empty() ? DEFAULT_BELT_BODIES : atoi(number.c_str());
      }
      else if (compare_string_char(temp_string, 1, "comets", 6))
      {
	string number = temp_string.substr(7);
	if (number.length() > 4 || number.find_first_not_of("0123456789") != string::npos || (!number.empty() && (atoi(number.c_str()) < 1 || atoi(number.c_str()) > MOST_COMETS)))
	{
	  cerr << "Number of comets -comets (" << number << ") must be a whole number from 1 to " << MOST_COMETS << ", or left out for " << DEFAULT_COMETS << endl;
	  return EXIT_FAILURE;
	}
	do_comets = true;
	comets_arg = number.empty() ? DEFAULT_COMETS : atoi(number.c_str());
      }
      else if (temp_string == "-norings")
      {
	do_rings = false;
      }
      else if (compare_string_char(temp_string, 1, "FeH", 3))
      {
	string number = temp_string.substr(4);
	char *end = NULL;
	metallicity_arg = strtod(number.c_str(), &end);
	if (number.empty() || *end != '\0' || !(metallicity_arg >= LOWEST_METALLICITY && metallicity_arg <= HIGHEST_METALLICITY))
	{
	  cerr << "Metallicity -FeH (" << number << ") must be a number from " << LOWEST_METALLICITY << " to " << HIGHEST_METALLICITY << ", such as -FeH0.3 or -FeH-0.3" << endl;
	  return EXIT_FAILURE;
	}
	has_metallicity_arg = true;
      }
      else if (compare_string_char(temp_string, 1, "PHL", 3))
      {
	star_catalog = phl;
	if (temp_string.length() > 2)
	{
	  sys_no_arg = atoi(temp_string.substr(4, temp_string.length() - 4).c_str());
	}
	else
	{
	  sys_no_arg = 0;
	}
	
	flag_char = star_catalog.getArg();
      }
      else if (is_cham_option(temp_string.substr(1)))
      {
	if (!load_cham_catalog(temp_string.substr(1), star_catalog, sys_no_arg))
	{
	  return EXIT_FAILURE;
	}
	flag_char = star_catalog.getArg();
      }
      else if (temp_string == "-SE")
      {
	out_format = ffSPACEENGINE;
      }
      else if (temp_string == "-SEns")
      {
	out_format = ffSPACEENGINE;
	spaceengine_no_stars = true;
      }
      else if (temp_string == "-SEpak")
      {
	out_format = ffSPACEENGINE;
	spaceengine_pak = true;
      }
      else if (compare_string_char(temp_string, 1, "sn", 2))
      {
	decimals_arg = atoi(temp_string.substr(3, temp_string.length() - 3).c_str());
      }
      else if (compare_string_char(temp_string, 1, "CB", 2))
      {
	flags_arg |= fIsCircubinaryStar;
	if (temp_string == "-CBr")
	{
	  flags_arg |= fAllowCloseRocky;
	}
      }
      else if (compare_string_char(temp_string, 1, "MY", 2))
      {
	max_age_backup = max_age = atof(temp_string.substr(3, temp_string.length() - 3).c_str());
	age_limit = AGE_OF_UNIVERSE;
      }
      else if (compare_string_char(temp_string, 1, "md", 2))
      {
	max_distance_arg = atof(temp_string.substr(3, temp_string.length() - 3).c_str());
      }
      else if (compare_string_char(temp_string, 1, "s"))
      {
	seed_arg = atol(temp_string.substr(2, temp_string.length() - 2).c_str());
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "m"))
      {
	mass_arg = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "y"))
      {
	luminosity_arg = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "Y"))
      {
	min_age = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "n"))
      {
	count_arg = atoi(temp_string.substr(2, temp_string.length() - 2).c_str());
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "i"))
      {
	increment_arg = atoi(temp_string.substr(2, temp_string.length() - 2).c_str());
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "x"))
      {
	flag_char = temp_string.substr(1, 1).c_str();
	flags_arg |= fUseSolarsystem;
	if (mass_arg == 0.0)
	  mass_arg = 1.0;
      }
      else if (compare_string_char(temp_string, 1, "a"))
      {
	flag_char = temp_string.substr(1, 1).c_str();
	flags_arg |= fReuseSolarsystem;
	if (mass_arg == 0.0)
	  mass_arg = 1.0;
      }
      else if (compare_string_char(temp_string, 1, "D") || compare_string_char(temp_string, 1, "W") || compare_string_char(temp_string, 1, "F") || compare_string_char(temp_string, 1, "R") || compare_string_char(temp_string, 1, "I") || compare_string_char(temp_string, 1, "U") || compare_string_char(temp_string, 1, "G"))
      {
	if (compare_string_char(temp_string, 1, "D"))
	{
	  star_catalog = dole;
	}
	else if (compare_string_char(temp_string, 1, "W"))
	{
	  star_catalog = solstation;
	}
	else if (compare_string_char(temp_string, 1, "F"))
	{
	  star_catalog = jimb;
	}
	else if (compare_string_char(temp_string, 1, "R"))
	{
	  initRingUniverse();
	  star_catalog = ring_universe;
	}
	else if (compare_string_char(temp_string, 1, "I"))
	{
	  initIC3094();
	  star_catalog = ic3094;
	}
	else if (compare_string_char(temp_string, 1, "U"))
	{
	  initAndromeda();
	  star_catalog = andromeda;
	}
	else if (compare_string_char(temp_string, 1, "G"))
	{
	  star_catalog = star_trek;
	}
	if (temp_string.length() > 2)
	{
	  sys_no_arg = atoi(temp_string.substr(2, temp_string.length() - 2).c_str());
	}
	else
	{
	  sys_no_arg = 0;
	}
	
	flag_char = star_catalog.getArg();
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "o"))
      {
	if (!read_value(argc, argv, i, "a file name", "-o MySystem", filename_arg))
	{
	  return EXIT_FAILURE;
	}
	skip = true;
      }
      else if (compare_string_char(temp_string, 1, "t"))
      {
	out_format = ffTEXT;
      }
      else if (compare_string_char(temp_string, 1, "e"))
      {
	out_format = ffCSV;
      }
      else if (compare_string_char(temp_string, 1, "C"))
      {
	out_format = ffCSVdl;
      }
      else if (compare_string_char(temp_string, 1, "c"))
      {
	out_format = ffCELESTIA;
      }
      /*else if (compare_string_char(temp_string, 1, "P"))
      {
	out_format = ffMOONGEN;
      }*/
      else if (compare_string_char(temp_string, 1, "V"))
      {
	graphic_format = gfSVG;
      }
      else if (compare_string_char(temp_string, 1, "S"))
      {
	graphic_format = gfSVG;
	out_format = ffSVG;
      }
      else if (compare_string_char(temp_string, 1, "k"))
      {
	flags_arg |= fUseKnownPlanets;
      }
      else if (compare_string_char(temp_string, 1, "K"))
      {
	flags_arg |= fUseKnownPlanets | fNoGenerate;
      }
      else if (compare_string_char(temp_string, 1, "p"))
      {
	if (!read_value(argc, argv, i, "a folder", "-p html", path))
	{
	  return EXIT_FAILURE;
	}
	spaceengine_folder = path;
	skip = true;
      }
      else if (compare_string_char(temp_string, 1, "u"))
      {
	if (!read_value(argc, argv, i, "a web address", "-u http://example.com/", url_path_arg))
	{
	  return EXIT_FAILURE;
	}
	skip = true;
      }
      else if (compare_string_char(temp_string, 1, "g"))
      {
	flags_arg |= fDoGases;
      }
      else if (compare_string_char(temp_string, 1, "v"))
      {
	if (temp_string.length() > 2)
	{
	  sscanf(temp_string.substr(2, temp_string.length() - 2).c_str(), "%x", &flag_verbose);
	  if (flag_verbose & 0x0001)
	  {
	    flags_arg |= fDoGases;
	  }
	  //skip = true;
	}
	else
	{
	  action = aListVerbosity;
	}
      }
      else if (compare_string_char(temp_string, 1, "l"))
      {
	action = aListCatalog;
      }
      else if (compare_string_char(temp_string, 1, "L"))
      {
	action = aListCatalogAsHTML;
      }
      else if (compare_string_char(temp_string, 1, "z"))
      {
	action = aSizeCheck;
      }
      else if (compare_string_char(temp_string, 1, "Z"))
      {
	action = aListGases;
      }
      else if (compare_string_char(temp_string, 1, "M"))
      {
	flags_arg |= fDoMoons;
      }
      else if (compare_string_char(temp_string, 1, "r"))
      {
	flags_arg |= fDoMigration;
      }
      else if (world_filter(temp_string) != 0)
      {
	if (!read_world_filter(temp_string, flags_arg))
	{
	  return EXIT_FAILURE;
	}
      }
      else if (compare_string_char(temp_string, 1, "J"))
      {
	flags_arg |= fDoGases | fOnlyJovianHabitable;
      }
      else if (compare_string_char(temp_string, 1, "A"))
      {
	ratio_arg = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	if (ratio_arg <= 0.0)
	{
	  cout << "Accrete dust density coefficient -A (" << ratio_arg << ") must be > 0.0" << endl;
	  return EXIT_FAILURE;
	}
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "Q"))
      {
	ecc_coef_arg = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	if (ecc_coef_arg <= 0.0)
	{
	  cout << "Accrete eccentricity coeffecient -Q (" << ecc_coef_arg << ") must be > 0.0" << endl;
	  return EXIT_FAILURE;
	}
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "q"))
      {
	inner_planet_factor_arg = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	if (inner_planet_factor_arg <= 0.0)
	{
	  cout << "Accrete inner dust boundary -q (" << inner_planet_factor_arg << ") must be > 0.0" << endl;
	  return EXIT_FAILURE;
	}
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "w"))
      {
	compainion_mass_arg = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	if (compainion_mass_arg <= 0.0)
	{
	  cout << "Mass of compainion object -w (" << compainion_mass_arg << ") must be > 0.0" << endl;
	  return EXIT_FAILURE;
	}
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "f"))
      {
	compainion_eccentricity_arg = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	if (compainion_eccentricity_arg <= 0.0)
	{
	  cout << "Eccentritiy of compainion object's orbit (" << compainion_eccentricity_arg << ") must be > 0.0" << endl;
	  return EXIT_FAILURE;
	}
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "d"))
      {
	compainion_distant_arg = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	if (compainion_distant_arg <= 0.0)
	{
	  cout << "Distance of compainion object -d (" << compainion_distant_arg << ") must be > 0.0" << endl;
	  return EXIT_FAILURE;
	}
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "b"))
      {
	temp_arg = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	if (temp_arg <= 0.0)
	{
	  cout << "Temperature of star -b (" << temp_arg << ") must be > 0.0" << endl;
	  return EXIT_FAILURE;
	}
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "B"))
      {
	type_arg = temp_string.substr(2, temp_string.length() - 2).c_str();
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "j"))
      {
	compainion_lum_arg = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	if (compainion_lum_arg <= 0.0)
	{
	  cout << "Luminosity of companion star j (" << compainion_lum_arg << ") must be > 0.0" << endl;
	  return EXIT_FAILURE;
	}
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "X"))
      {
	compainion_eff_arg = atof(temp_string.substr(2, temp_string.length() - 2).c_str());
	if (compainion_eff_arg <= 0.0)
	{
	  cout << "Temperature of companion star X (" << compainion_lum_arg << ") must be > 0.0" << endl;
	  return EXIT_FAILURE;
	}
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "N"))
      {
	companion_spec_arg = temp_string.substr(2, temp_string.length() - 2).c_str();
	//skip = true;
      }
      else if (compare_string_char(temp_string, 1, "h"))
      {
	usage(prognam);
	return EXIT_FAILURE;
      }
      else
      {
	usage(prognam);
	return EXIT_FAILURE;
      }
    }
    else if (temp_string != prognam)
    {
      if (first_part_of_name)
      {
	first_part_of_name = false;
	arg_name = temp_string;
      }
      else
      {
	arg_name.append(" ");
	arg_name.append(temp_string);
      }
    }
    if (skip)
    {
      i++;
    }
  }
  
  //cout << arg_name << " blada" << endl;
  
  /*for (index = 0; index < argc; index++)
  {
    if ((strlen(argv[index]) + arg_name.length()) < arg_name.size())
    {
      if (arg_name.length())
	arg_name = " ";
      
      arg_name = argv[index];
    }
    if ((strlen(argv[index]) + strlen(arg_name_temp)) < sizeof(arg_name_temp))
    {
      if (strlen(arg_name_temp))
      {
	strcpy(arg_name_temp + strlen(arg_name_temp), " ");
      }
      strcpy(arg_name_temp + strlen(arg_name_temp), argv[index]);
    }
  }
  
  arg_name = arg_name_temp;*/
  
  if (use_stdout)
  {
    if ((flags_arg | planet_filters | moon_filters) & fOnlyAny)
    {
      if (count_arg > 50000)
      {
	cout << "Sorry, you cannot set the Repeat count > 50,000 even if you use a filter, due to system resource issues." << endl;
	return EXIT_FAILURE;
      }
    }
    else
    {
      if (count_arg > 1000)
      {
	cout << "Sorry, you cannot set the Repeat count > 1,000 unless you use a filter, due to system resource issues." << endl;
	return EXIT_FAILURE;
      }
    }
  }
  
  if (action == aGenerate && !check_ages())
  {
    return EXIT_FAILURE;
  }
  
  flags_arg_clone = flags_arg;
  return stargen(action, flag_char, path, url_path_arg, filename_arg, arg_name, prognam, mass_arg, luminosity_arg, seed_arg, count_arg, increment_arg, star_catalog, sys_no_arg, ratio_arg, ecc_coef_arg, inner_planet_factor_arg, flags_arg, out_format, graphic_format);
}

// The flag of a filter that counts worlds, or 0 for any other option
static int world_filter(const string &option)
{
  switch (option.length() > 1 ? option[1] : ' ')
  {
    case 'E':
      return fOnlyEarthlike;
    case 'H':
      return fOnlyHabitable;
    case '2':
      return fOnlyMultiHabitable;
    case '3':
      return fOnlyThreeHabitable;
    case 'T':
      return fOnlySuperTerans;
    case 'P':
      return fOnlyPotentialHabitable;
  }
  return 0;
}

// Reads a filter such as -E, -Ep (count planets only) or -Em (count moons only)
static bool read_world_filter(const string &option, int &flags_arg)
{
  string worlds = option.substr(2);
  if (worlds.empty())
  {
    flags_arg |= world_filter(option);
  }
  else if (worlds == "p")
  {
    planet_filters |= world_filter(option);
  }
  else if (worlds == "m")
  {
    moon_filters |= world_filter(option);
    flags_arg |= fDoMoons;	// there is nothing to find without moons
  }
  else
  {
    string name = option.substr(0, 2);
    cerr << option << " is not an option. Use " << name << " for planets and moons, " << name << "p for planets only or " << name << "m for moons only. No systems were made." << endl;
    return false;
  }
  flags_arg |= fDoGases;
  return true;
}

// Reads the word after -o, -p or -u. Another option there means that the value was
// left out. The message goes to stderr, because stdout may be saved as a file.
static bool read_value(int argc, char **argv, int option, const char *needs, const char *example, string &value)
{
  string name = string(argv[option]).substr(0, 2);
  if (option + 1 >= argc)
  {
    cerr << name << " needs " << needs << " after it, with a space between them, such as " << example << ". No systems were made." << endl;
    return false;
  }
  value = argv[option + 1];
  if (compare_string_char(value, 0, "-"))
  {
    cerr << name << " needs " << needs << " after it, with a space between them, such as " << example << ", but " << value << " came next. No systems were made." << endl;
    if (name != "-u")
    {
      cerr << "(For a name that really starts with a dash, put ./ in front of it.)" << endl;
    }
    return false;
  }
  return true;
}

// Checks -Y and -MY. The messages go to stderr, because stdout may be saved as a
// Celestia or text file.
static bool check_ages()
{
  if (is_worker())
  {
    return true;		// the main process has checked them
  }
  bool has_max_age = age_limit > DEFAULT_MAX_AGE;
  if (has_max_age && min_age > max_age)
  {
    cerr << "The minimum age -Y (" << min_age / 1.0E9 << " billion years) is higher than the maximum age -MY (" << max_age / 1.0E9 << " billion years). No systems were made." << endl;
    return false;
  }
  if (max_age > age_limit)
  {
    cerr << "The maximum age -MY (" << max_age / 1.0E9 << " billion years) is higher than the age of the universe, so " << age_limit / 1.0E9 << " billion years is used." << endl;
  }
  if (min_age > age_limit)
  {
    cerr << "The minimum age -Y (" << min_age / 1.0E9 << " billion years) is higher than the limit of " << age_limit / 1.0E9 << " billion years, so that is used.";
    if (!has_max_age)
    {
      cerr << " For older stars, also set a maximum age with -MY, up to " << AGE_OF_UNIVERSE / 1.0E9 << " billion years (-MY" << AGE_OF_UNIVERSE / 1.0E9 << "e9).";
    }
    cerr << endl;
  }
  return true;
}

void initData()
{
  initRadii();
  initGases();
  initPlanets();
  initDole();
  initSolStation();
  initJimb();
  initStarTrek();
  initPlanetaryHabitabilityLaboratory();
  // The catalogs with real stars
  add_published_metallicities(dole);
  add_published_metallicities(solstation);
  add_published_metallicities(jimb);
  add_published_metallicities(star_trek);
  add_published_metallicities(phl);
}

void usage(string program)
{
  // for their numbers of stars
  initRingUniverse();
  initIC3094();
  initAndromeda();
  
  cout << "Usage: " << program << " [options] [system name]" << endl;
  cout << "  Options:" << endl;
  cout << "Seed values:" << endl;
  cout << "    -s#  Set random number seed [default: from time]" << endl;
  cout << "    -i#  Number to increment each random seed [default: 1]" << endl;
  cout << "    -n#  Specify number of systems [default: 1]" << endl;
  cout << "    -A#  set accretion dust density ratio_arg to # [default: 0.0]" << endl;
  cout << "    -q#  set accretion inner dust border to # [default: 0.3]" << endl;
  cout << "    -Q#  set accretion planetesimal seed eccentricity coefficient to # [default: 0.077]" << endl;    
  cout << "Preset seeds:" << endl;
  cout << "    -k   Use known planets as planitesimal seeds [from internal tables]" << endl;
  cout << "    -K   Generate only known planets [from internal tables]" << endl;
  cout << "    -x   Use the Solar System's masses/orbits" << endl;
  cout << "    -a   Use the Solar System's masses/orbits varying Earth" << endl;
  cout << "Stars:" << endl;
  cout << "  For a custom star:" << endl;
  cout << "    Please note that for a custom star, you need to specify at least one of mass, luminosity, temperature or spectral type. Values you leave out are filled in from the main sequence table. Giants and other stars off the main sequence need a spectral type and a mass and/or a luminosity." << endl;
  cout << "    -m#  Specify stellar mass # [fraction of Sun's mass] (optional if -y is used)" << endl;
  cout << "    -y#  Specify stellar luminosity # [fraction of Sun's luminosity] (optional if -m is used)" << endl;
  cout << "    -Y#  Specify minimum age for star (years) (optional) [default: 0]" << endl;
  cout << "    -MY# Specify maximum age for star (years) (optional) [default: 10 billion]. It can be up to" << endl;
  cout << "         13.8 billion, the age of the universe, and must not be lower than -Y" << endl;
  cout << "         A star is never older than its own lifetime, whatever -Y and -MY are" << endl;
  cout << "    -FeH# Specify metallicity # [Fe/H] (optional) [default: random]. 0 is the same as the Sun," << endl;
  cout << "         0.3 is twice its metals and -0.3 is half. It can be from -3 to 1. For a predefined star," << endl;
  cout << "         it replaces the published metallicity. The Sun itself always keeps its own" << endl;
  cout << "    -b#  The temperature of the star (optional if -B is used)" << endl;
  cout << "    -B   Spectral type of the star (optional if -b is used)" << endl;
  cout << "    -CB  Make this a circumbinary system like Tatoonine in Star Wars (optional)" << endl;
  cout << "    -w#  The mass of a companion star (optional and required if the -CB option is used)" << endl;
  cout << "    -j#  The luminosity of a companion star (optional and required if the -CB option is used)" << endl;
  cout << "    -X#  The temperature of a companion star (optional and required if the -CB option is used)" << endl;
  cout << "    -N   Spectral type of the companion star (optional and required if the -CB option is used)" << endl;
  cout << "    -d#  The distance to a companion star (optional and required if the -CB option is used)" << endl;
  cout << "    -f#  The eccentricity of the orbit of the companion star (optional and required if the -CB option is used)" << endl;
  cout << "         Without -CB, -w and -d make a wide pair, where each star has planets of its own. Only -w and -d are" << endl;
  cout << "         needed then, and what else you leave out is filled in from the main sequence table. -CB instead" << endl;
  cout << "         makes planets that go around both stars together" << endl;
  cout << "         The nearer the stars of a wide pair are, the more often one of them has no planets. At 10 AU" << endl;
  cout << "         only 15% of stars have some, at 50 AU 61%, and from 200 AU on the other star doesn't matter" << endl;
  cout << "         With -CB, planets only form beyond 9 times the distance in -d, as they do around one star. Nearer" << endl;
  cout << "         than that, there can only be a planet with gas that formed farther out and moved in" << endl;
  cout << "    -CBr The same as -CB, but rocky worlds can form anywhere that is stable, for science fiction. It also" << endl;
  cout << "         works with predefined stars that have planets around two stars, such as Delta Trianguli" << endl;
  cout << "  For a predefined star:" << endl;
  cout << "    -D   Use all of Dole's " << dole.count() << " nearby stars" << endl;
  cout << "    -D#  Use Dole's system #" << endl;
  cout << "    -F   Use all " << jimb.count() << " AU systems" << endl;
  cout << "    -F#  Use AU system #" << endl;    
  cout << "    -W   Use all " << solstation.count() << " nearby stars taken from the Web" << endl;
  cout << "    -W#  Use Web system #" << endl;
  cout << "         A star with a known companion, such as Alpha Centauri A, comes with the companion's planets too." << endl;
  cout << "         That goes for the other tables as well" << endl;
  cout << "    -R   Use all " << ring_universe.count() << " fictious stars in the fictious Ring Universe galaxy" << endl;
  cout << "    -R#  Use Ring Universe system #" << endl;
  cout << "    -I   Use all " << ic3094.count() << " fictious stars in IC 3094 that cham generated" << endl;
  cout << "    -I#  Use IC 3094 system #" << endl; 
  cout << "    -U   Use all " << andromeda.count() << " fictious stars in the Andromeda Galaxy that cham generated" << endl;
  cout << "    -U#  Use Andromeda Galaxy system #" << endl;
  cham_usage();
  cout << "    -G   Use the " << star_trek.count() << " predefined stars from Star Trek" << endl;
  cout << "    -G#  Use Star Trek system #" << endl;
  cout << "    -PHL Use the " << phl.count() << " predefined stars listed at the Planetary Habitability Library" << endl;
  cout << "    -PHL#Use potentially habitable system #" << endl;
  cout << "    -l   List stars of selected table and exit" << endl;
  cout << "    -L   List stars of selected table as HTML and exit" << endl;
  cout << "Filters:" << endl;
  cout << "    Please note that these options are only usefull if you are making a large batch of systems and only want to save certain ones." << endl;
  cout << "    -E   Only systems with earthlike planets" << endl;
  cout << "    -H   Only systems with habitable planets" << endl;
  cout << "    -2   Only systems with 2 or more habitable planets" << endl;
  cout << "    -3   Only systems with 3 or more habitable planets" << endl;
  cout << "    -T   Only systems with habitable superterrans (5 to 10 Earth masses, or 1.5 to 2.5 Earth radii)" << endl;
  cout << "    -P   Only systems with planets habitable by the Planetary Habitability Laboratory's criteria" << endl;
  cout << "    -J   Only systems with Jovian planets in habitable region" << endl;
  cout << "    -Ep -Hp -2p -3p -Tp -Pp  The same filters, but only planets count, not moons" << endl;
  cout << "    -Em -Hm -2m -3m -Tm -Pm  The same filters, but only moons count. These turn on -M" << endl;
  cout << "         With several p and m filters, a system has to pass all of them. Without a p or m," << endl;
  cout << "         both planets and moons count (moons are only made with -M)" << endl;
  cout << "    -g   Include atmospheric gases" << endl;
  cout << "    -v   List verbosities [hex values] and exit" << endl;
  cout << "    -v#  Set output verbosity [hex value]" << endl;
  cout << "    -V   Use vector graphics [SVG] images [default: GIF]" << endl;
  cout << "    -z   Do numeric size check and exit" << endl;
  cout << "    -Z   Dump tables used for gases and exit" << endl;
  cout << "File specs:" << endl;
  cout << "    --   use stdout" << endl;
  cout << "    -o   Name for the output file(s) [default: taken from star name]" << endl;
  cout << "    -p   Path for where the output file(s) are saved [default: ./html]" << endl;
  cout << "    -u   Internet URL path for/in the output file(s) [default: none]" << endl;
  cout << "Output formats: (only one is generated)" << endl;
  cout << "(default) HTML to file" << endl;
  cout << "    -c   Celestia .ssc to stdout" << endl;
  cout << "    -SE  SpaceEngine catalogs (.sc), best with -g and -M. The planets go to stdout. The stars, asteroids, comets" << endl;
  cout << "         and dwarf moons go to files of their own, in the current folder or the one after -p" << endl;
  cout << "    -SEns The same without the stars catalog, for planets around a star that SpaceEngine has" << endl;
  cout << "    -SEpak All of them in one .pak, which goes into SpaceEngine's addons folder. Also works with -SEns" << endl;
  cout << "    -C   Excel .csv [dl: no thumbnail html] to file" << endl;
  cout << "    -e   Excel .csv to file" << endl;
  cout << "    -S   Vector graphics (SVG) to file" << endl;
  cout << "    -t   Text to stdout" << endl;
  cout << "    -sn# Number of decimal places for numbers" << endl;
  cout << "Other:" << endl;
  cout << "    -cores  Use as many processor cores as suit your computer, for many systems at once" << endl;
  cout << "    -cores# Use # processor cores [default: 1]. The systems are the same for any number" << endl;
  cout << "    -M   Generate moons (highly experimental and incomplete)" << endl;
  cout << "    -r   Allow planet migration after forming. (highly experimental)" << endl;
  cout << "    -belts  Add asteroid and Kuiper belts. The planets and moons are the same with and without them" << endl;
  cout << "    -belts# The same, with the # largest bodies of each belt in the Celestia or SpaceEngine file [default: " << DEFAULT_BELT_BODIES << "]" << endl;
  cout << "    -comets  Add comets, with the most likely colors of their tails. The planets and moons are the same with and without them" << endl;
  cout << "    -comets# The same, with up to # comets for each star [default: " << DEFAULT_COMETS << "], plus an interstellar one now and then" << endl;
  cout << "    -norings  Leave out planetary rings. The planets and moons are the same with and without them" << endl;
  cout << endl;
  cout << "Examples:" << endl;
  cout << "10000 systems with 1 as the seed for the first system around a custom star with moons and migrated planets and only save ones with an earthlike planet:" << endl;
  cout << program << " -m1.09 -y1.12609 -BG0V -b6215 -M -r -s1 -n10000 -E" << endl;
  cout << "10000 systems with 1 as the seed for the first system around a custom star in a circumbinary system with moons and migrated planets and only save ones with an earthlike planet:" << endl;
  cout << program << " -m1.09 -y1.12609 -BG0V -b6215 -CB -w0.75 -j0.178473 -X4493 -NK3V -d0.11146 -f0.011 -M -r -s1 -n10000 -E" << endl;
  cout << "10000 systems with 1 as the seed for the first system around a predefined star:" << endl;
  cout << program << " -W73 -M -r -s1 -n10000 -E" << endl;
  cout << "10000 systems with 1 as the seed for the first system around both a custom star and its distant companion star with moons and migrated planets and only save ones with an earthlike planet:" << endl;
  cout << program << " -m1.09 -y1.12609 -BG0V -b6215 -w0.75 -NK3V -d1114.6 -f0.011 -M -r -s1 -n10000 -E" << endl;
  cout << endl;
  cout << "        Web systems (-W) taken from" << endl;
  cout << "          http://www.solstation.com/stars.htm, Wikipedia, and various research papers" << endl;
  cout << "        AU systems (-F) taken from" << endl;
  cout << "          stories by C.J. Cherryh" << endl;
  cout << "        Manticore systems (-B) taken from" << endl;
  cout << "          stories by David Weber" << endl;
  cout << endl;
  cout << "        StarGen: " << stargen_revision << endl;
  cout << endl;
}
