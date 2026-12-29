#include "display.h"
#include "albedo.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <boost/iterator/iterator_concepts.hpp>
#include "accrete.h"
#include "belts.h"
#include "comets.h"
#include "celestia_atmosphere.h"
#include "const.h"
#include "elements.h"
#include "enviro.h"
#include "names.h"
#include "rings.h"
#include "stargen.h"
#include "tides.h"
#include "utils.h"

using namespace std;

static string pair_description(const wide_pair &pair);
static sun star_of(planet *innermost_planet);
static string why_no_planets(sun &the_sun);

#define RING_PICTURE_HEIGHT 0.3	// of its width, in ref/Rings-*.png

// The star of these planets. If it has none, it is the star that is being shown.
static sun star_of(planet *innermost_planet)
{
  return innermost_planet != NULL ? innermost_planet->getTheSun() : the_sun_clone;
}

static string why_no_planets(sun &the_sun)
{
  if (the_sun.getWidePair().disk_lost)
  {
    return "No planets formed here, because the companion star is so close that this star lost its disk of gas and dust too early.";
  }
  return "No planets formed here.";
}

// Such as "Companion star: Foo B, 100 AU away, with an orbital eccentricity of 0.5"
static string pair_description(const wide_pair &pair)
{
  stringstream ss;
  ss << "Companion star: ";
  if (!pair.companion.empty())
  {
    ss << pair.companion << ", ";
  }
  ss << toString(pair.distance) << " AU away, with an orbital eccentricity of " << toString(pair.eccentricity);
  if (!pair.no_planets.empty())
  {
    ss << ". No planets are made for it here, because " << pair.no_planets;
  }
  return ss.str();
}

void text_describe_system(planet* innermost_planet, bool do_gases, long int seed, bool do_moons)
{
  do_gases = (flags_arg_clone & fDoGases) != 0;
  planet *the_planet;
  sun the_sun = star_of(innermost_planet);
  int counter;
  
  cout << "Stargen - V" << stargen_revision << "; seed=" << seed << endl;
  cout << "                          SYSTEM  CHARACTERISTICS" << endl;
  if (the_sun.getWidePair().known)
  {
    cout << "Star: " << the_sun.getName() << endl;
    cout << pair_description(the_sun.getWidePair()) << endl;
    cout << "Farthest stable orbit: " << toString(the_sun.getWidePair().stable_limit) << " AU" << endl;
  }
  if (!the_sun.getIsCircumbinary())
  {
    cout << "Stellar mass: " << toString(the_sun.getMass()) << " solar masses" << endl;
    cout << "Stellar luminosity: " << toString(the_sun.getLuminosity()) << endl;
  }
  else
  {
    cout << "Mass of Primary: " << toString(the_sun.getMass()) << " solar masses" << endl;
    cout << "Luminosity of Primary: " << toString(the_sun.getLuminosity()) << endl;
    cout << "Mass of Secondary: " << toString(the_sun.getSecondaryMass()) << " solar masses" << endl;
    cout << "Luminosity of Secondary: " << toString(the_sun.getSecondaryLuminosity()) << endl;
  }
  if (the_sun.hasMetallicity())
  {
    cout << "Metallicity: " << metallicity_string(the_sun) << endl;
  }
  cout << "Age: " << toString(the_sun.getAge() / 1.0E9) << " billion years	(" << toString((the_sun.getLife() - the_sun.getAge()) / 1.0E9) << " billion left on main sequence)" << endl;
  long double min_r_ecosphere = habitable_zone_distance(the_sun, RECENT_VENUS, 1.0);
  long double max_r_ecosphere = habitable_zone_distance(the_sun, EARLY_MARS, 1.0);
  cout << "Habitable zone: " << toString(min_r_ecosphere) << " AU to " << toString(max_r_ecosphere) << " AU (middle at " << toString(AVE(min_r_ecosphere, max_r_ecosphere)) << " AU)" << endl;
  cout << "Earth-like distance: " << toString(habitable_zone_distance(the_sun, EARTH_LIKE, 1.0)) << " AU" << endl;
  cout << endl;
  if (innermost_planet == NULL)
  {
    cout << why_no_planets(the_sun) << endl << endl << endl << endl;
    return;
  }
  int name_width = 0;	// so that the distances line up
  for (the_planet = innermost_planet; the_planet != NULL; the_planet = the_planet->next_planet)
  {
    name_width = max(name_width, (int)the_planet->getDesignation().length() + 2);
  }
  cout << "Planets present at:" << endl;
  for (the_planet = innermost_planet, counter = 1; the_planet != NULL; the_planet = the_planet->next_planet, counter++)
  {
    cout << left << setw(name_width) << the_planet->getDesignation() << right << toString(the_planet->getA()) << " AU\t" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM\t" << (((the_planet->getGreenhouseEffect()) && (the_planet->getSurfPressure() > 0.0)) ? '+' : ((the_planet->getHydrosphere() > .05) && (the_planet->getHydrosphere() < 0.8)) ? '*' : ((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) > .1) ? 'o' : '.') << endl;
  }
  cout << endl << endl << endl;
  for (the_planet = innermost_planet, counter = 1; the_planet != NULL; the_planet = the_planet->next_planet, counter++)
  {
    cout << "Planet " << world_title(the_planet);
    if (is_gas_planet(the_planet))
    {
      cout << "\t*gas giant*";
    }
    cout << endl;
    if ((int)the_planet->getDay() == (int)(the_planet->getOrbPeriod() * 24.0))
    {
      cout << "Planet is tidally locked with one face to star." << endl;
    }
    else if (the_planet->getResonantPeriod())
    {
      cout << "Planet's rotation is in a resonant spin lock with the star." << endl;
    }
    cout << "   Distance from primary star:\t" << toString(the_planet->getA()) << " AU" << endl;
    cout << "   Eccentricity of orbit:\t" << toString(the_planet->getE()) << endl;
    cout << "   Length of year:\t\t" << toString(the_planet->getOrbPeriod()) << " days" << endl;
    cout << "   Length of day:\t\t" << toString(the_planet->getDay()) << " hours" << endl;
    cout << "   Mass:\t\t\t" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << " Earth masses" << endl;
    if (!is_gas_planet(the_planet))
    {
      cout << "   Surface gravity:\t\t" << toString(the_planet->getSurfGrav()) << " Earth gees" << endl;
      cout << "   Surface pressure:\t\t" << toString(the_planet->getSurfPressure() / EARTH_SURF_PRES_IN_MILLIBARS) << " Earth atmospheres";
      if (the_planet->getGreenhouseEffect() && the_planet->getSurfPressure() > 0.0)
      {
	cout << " GREENHOUSE EFFECT";
      }
      cout << endl;
      cout << "   Surface temperature:\t\t" << toString(the_planet->getSurfTemp() - FREEZING_POINT_OF_WATER) << " degrees Celcius" << endl;
      if (has_noticeable_tides(the_planet))
      {
	cout << "   Tidal heating:\t\t" << toString(the_planet->getTidalHeat(), 3) << " watts/m2, " << tidal_heat_effect(the_planet) << endl;
      }
      if (the_planet->getIceShell() > 0.0)
      {
	cout << "   Ocean under the ice:\t\t" << hidden_ocean_description(the_planet) << endl;
      }
      cout << "   Boiling point of water:\t" << toString(the_planet->getBoilPoint() - FREEZING_POINT_OF_WATER) << " degrees Celcius" << endl;
      cout << "   Hydrosphere percentage:\t" << toString(the_planet->getHydrosphere() * 100.0) << "%" << endl;
      cout << "   Cloud cover percentage:\t" << toString(the_planet->getCloudCover() * 100.0) << "%" << endl;
      cout << "   Ice cover percentage:\t" << toString(the_planet->getIceCover() * 100.0) << "%" << endl;
    }
    cout << "   Equatorial radius:\t\t" << toString(the_planet->getRadius()) << " Km" << endl;
    cout << "   Density:\t\t\t" << toString(the_planet->getDensity()) << " grams/cc" << endl;
    cout << "   Escape Velocity:\t\t" << toString(the_planet->getEscVelocity() / CM_PER_KM) << " Km/sec" << endl;
    cout << "   Molecular weight retained:\t" << toString(the_planet->getMolecWeight()) << " and above" << endl;
    cout << "   Surface acceleration:\t" << toString(the_planet->getSurfAccel()) << "cm/sec2" << endl;
    cout << "   Axial tilt:\t\t\t" << toString(the_planet->getAxialTilt()) << " degrees" << endl;
    cout << "   Planetary albedo:\t\t" << toString(the_planet->getAlbedo()) << endl;
    if (has_rings(the_planet))
    {
      cout << "   Rings:\t\t\t" << ring_description(the_planet) << endl;
      cout << "   Inner edge of rings:\t\t" << toString(the_planet->getRingInner()) << " Km" << endl;
      cout << "   Outer edge of rings:\t\t" << toString(the_planet->getRingOuter()) << " Km" << endl;
      cout << "   Optical depth of rings:\t" << ring_opacity(the_planet) << endl;
    }
    cout << endl << endl;
  }
  text_describe_belts(innermost_planet);
  text_describe_comets(innermost_planet);
}

void csv_describe_system(fstream& the_file, planet* innermost_planet, bool do_gases, long int seed, bool do_moons)
{
  do_gases = (flags_arg_clone & fDoGases) != 0;
  planet *the_planet;
  sun the_sun = star_of(innermost_planet);
  int counter;
  stringstream ss;
  planet *moon;
  int moons;
  
  if (!the_sun.getIsCircumbinary())
  {
    the_file << "'Seed', 'Star Name', 'Luminosity', 'Mass', 'Temperature', 'Spectral Type', 'Total Time on Main Sequence', 'Age', 'Earth-like Distance', 'Metallicity'\n";
    the_file << seed << ", '" << the_sun.getName() << "', " << toString(the_sun.getLuminosity()) << ", " << toString(the_sun.getMass()) << ", " << toString(the_sun.getEffTemp()) << ", '" << the_sun.getSpecType() << "', " << toString(the_sun.getLife()) << ", " << toString(the_sun.getAge()) << ", " << toString(the_sun.getREcosphere(1.0)) << ", " << (the_sun.hasMetallicity() ? toString(the_sun.getMetallicity()) : "") << "\n";
  }
  else
  {
    the_file << "'Seed', 'Star Name', 'Luminosity of Primary', 'Mass of Primary', 'Temperature of Primary', 'Spectral Type of Primary', 'Luminosity of Secondary', 'Mass of Secondary', 'Temperature of Secondary', 'Spectral Type of Secondary', 'Seperation', 'Eccentricity', 'Combined Temperature', 'Primary's Total Time on Main Sequence', 'Age', 'Earth-like Distance', 'Metallicity'\n";
    the_file << seed << ", '" << the_sun.getName() << "', " << toString(the_sun.getLuminosity()) << ", " << toString(the_sun.getMass()) << ", " << toString(the_sun.getEffTemp()) << ", '" << the_sun.getSpecType() << "', " << toString(the_sun.getSecondaryLuminosity()) << ", " << toString(the_sun.getSecondaryMass()) << ", " << toString(the_sun.getSecondaryEffTemp()) << ", '" << the_sun.getSecondarySpecType() << "', " << toString(the_sun.getSeperation()) << ", " << toString(the_sun.getEccentricity()) << ", " << toString(the_sun.getCombinedEffTemp()) << ", " << toString(the_sun.getLife()) << ", " << toString(the_sun.getAge()) << ", " << toString(the_sun.getREcosphere(1.0)) << ", " << (the_sun.hasMetallicity() ? toString(the_sun.getMetallicity()) : "") << "\n";
  }
  the_file << "'Name', 'Distance', 'Eccentricity', 'Inclination', 'Longitude of the Ascending Node', 'Longitude of the Pericenter', 'Mean Longitude', 'Axial Tilt', 'Ice Mass Fraction', 'Rock Mass Fraction', 'Carbon Mass Fraction', 'Total Mass', 'Is Gas Giant', 'Dust Mass', 'Gas Mass', 'Radius of Core', 'Total Radius', 'Orbit Zone', 'Density', 'Orbit Period', 'Rotation Period', 'Has Spin Orbit Resonance', 'Escape Velocity', 'Surface Acceleration', 'Surface Gravity', 'RMS Velocity', 'Minimum Molecular Weight', 'Volatile Gas Inventory', 'Surface Pressure', 'Greenhouse Effect', 'Boiling Point', 'Albedo', 'Exospheric Temperature', 'Estimated Temperature', 'Estimated Terran Temperature', 'Surface Temperature', 'Greenhouse Rise', 'High Temperature', 'Low Temperature', 'Maximum Temperature', 'Minimum Temperature', 'Hydrosphere', 'Cloud Cover', 'Ice Cover', 'Atmosphere', 'Type', 'Minor Moons', 'Rings', 'Inner Edge of Rings', 'Outer Edge of Rings', 'Optical Depth of Rings', 'Tidal Heating', 'Ice over Hidden Ocean'\n";
  for (the_planet = innermost_planet, counter = 1; the_planet != NULL; the_planet = the_planet->next_planet, counter++)
  {
    csv_row(the_file, the_planet, do_gases, false, world_title(the_planet), ss);
    if (do_moons)
    {
      for (moon = the_planet->first_moon, moons = 1; moon != NULL; moon = moon->next_planet, moons++)
      {
	csv_row(the_file, moon, do_gases, true, world_title(moon), ss);
      }
    }
  }
  csv_describe_belts(the_file, innermost_planet);
  csv_describe_comets(the_file, innermost_planet);
}

void csv_row(fstream& the_file, planet* the_planet, bool do_gases, bool is_moon, string id, stringstream &ss)
{
  do_gases = (flags_arg_clone & fDoGases) != 0;
  string atmosphere;
  long double ipp;
  int index;
  bool poisonous;
  
  if (do_gases)
  {
    ss.str();
    for (int i = 0; i < the_planet->getNumGases(); i++)
    {
      index = gases.count();
      poisonous = false;
      
      for (int n = 0; n < gases.count(); n++)
      {
	if (gases[n].getNum() == the_planet->getGas(i).getNum())
	{
	  index = n;
	  break;
	}
      }
      
      ipp = inspired_partial_pressure(the_planet, i);
      if (ipp < 0.0)
      {
	ipp = 0.0;
      }
      if (ipp > gases[index].getMaxIpp())
      {
	poisonous = true;
      }
      ss << gases[index].getSymbol() << " " << toString(100.0 * (the_planet->getGas(i).getSurfPressure() / the_planet->getSurfPressure())) << " " << toString(the_planet->getGas(i).getSurfPressure()) << " (" << toString(ipp) << ")";
      if (poisonous)
      {
	ss << " " << unbreathable_string(gases[index].getNum());
      }
      ss << ";";
    }
    atmosphere = ss.str();
    ss.str("");
  }
  
  the_file << "'" << id << "', ";
  if (!is_moon)
  {
    the_file << toString(the_planet->getA()) << ", " << toString(the_planet->getE());
  }
  else
  {
    the_file << toString(the_planet->getMoonA()) << ", " << toString(the_planet->getMoonE());
  }
  the_file << ", " << toString(the_planet->getInclination()) << ", " << toString(the_planet->getAscendingNode()) << ", " << toString(the_planet->getLongitudeOfPericenter()) << ", " << toString(the_planet->getMeanLongitude()) << ", " << toString(the_planet->getAxialTilt()) << ", " << toString(the_planet->getImf()) << ", " << toString(the_planet->getRmf()) << ", " << toString(the_planet->getCmf()) << ", " << toString(the_planet->getMass()) << ", " << the_planet->getGasGiant() << ", " << toString(the_planet->getDustMass()) << ", " << toString(the_planet->getGasMass()) << ", " << toString(the_planet->getCoreRadius()) << ", " << toString(the_planet->getRadius()) << ", " << the_planet->getOrbitZone() << ", " << toString(the_planet->getDensity()) << ", " << toString(the_planet->getOrbPeriod()) << ", " << toString(the_planet->getDay()) << ", " << the_planet->getResonantPeriod() << ", " << toString(the_planet->getEscVelocity()) << ", " << toString(the_planet->getSurfAccel()) << ", " << toString(the_planet->getSurfGrav()) << ", " << toString(the_planet->getRmsVelocity()) << ", " << toString(the_planet->getMolecWeight()) << ", " << toString(the_planet->getVolatileGasInventory()) << ", " << toString(the_planet->getSurfPressure()) << ", " << toString(the_planet->getGreenhouseEffect()) << ", " << toString(the_planet->getBoilPoint()) << ", " << toString(the_planet->getAlbedo()) << ", " << toString(the_planet->getExosphericTemp()) << ", " << toString(the_planet->getEstimatedTemp()) << ", " << toString(the_planet->getEstimatedTerrTemp()) << ", " << toString(the_planet->getSurfTemp()) << ", " << toString(the_planet->getGreenhsRise()) << ", " << toString(the_planet->getHighTemp()) << ", " << toString(the_planet->getLowTemp()) << ", " << toString(the_planet->getMaxTemp()) << ", " << toString(the_planet->getMinTemp()) << ", " << toString(the_planet->getHydrosphere()) << ", " << toString(the_planet->getCloudCover()) << ", " << toString(the_planet->getIceCover()) << ", '" << atmosphere << "', '" << type_string(the_planet) << "', " << the_planet->getMinorMoons() << ", '" << (has_rings(the_planet) ? ring_description(the_planet) : "None") << "', " << toString(the_planet->getRingInner()) << ", " << toString(the_planet->getRingOuter()) << ", '" << (has_rings(the_planet) ? ring_opacity(the_planet) : "0") << "', " << toString(the_planet->getTidalHeat()) << ", " << toString(the_planet->getIceShell()) << "\n";
}

string type_string(planet *the_planet)
{
  stringstream ss;
  planet_type type = the_planet->getType();
  string ptype;
  
  ss.str("");
  if (type == tUnknown)
  {
    ss << "Unknown";
  }
  else if (type == tRock)
  {
    ss << "Rock";
  }
  else if (type == tVenusian)
  {
    ss << "Venusian";
  }
  else if (type == tTerrestrial)
  {
    ss << "Terrestrial";
  }
  else if (type == tSubSubGasGiant)
  {
    ss << cloud_type_string(the_planet) << " Gas Dwarf";
  }
  else if (type == tSubGasGiant)
  {
    ss << cloud_type_string(the_planet) << " Neptunian";
  }
  else if (type == tGasGiant)
  {
    ss << cloud_type_string(the_planet) << " Jovian";
  }
  else if (type == tMartian)
  {
    ss << "Martian";
  }
  else if (type == tWater)
  {
    ss << "Water";
  }
  else if (type == tIce)
  {
    ss << "Ice";
  }
  else if (type == tAsteroids)
  {
    ss << "Asteroids";
  }
  else if (type == t1Face)
  {
    ss << "1Face";
  }
  else if (type == tBrownDwarf)
  {
    ss << "Brown Dwarf";
  }
  else if (type == tIron)
  {
    ss << "Iron";
  }
  else if (type == tCarbon)
  {
    ss << "Carbon";
  }
  else if (type == tOil)
  {
    ss << "Oil";
  }
  
  ptype = ss.str();
  return ptype;
}

string cloud_type_string(planet *the_planet)
{
  long double temp = the_planet->getEstimatedTemp();
  
  if (temp > 2240)
  {
    return "Carbon";
  }
  else if (temp > 1400)
  {
    return "Silicate";
  }
  else if (temp > 900)
  {
    return "Alkali";
  }
  else if (temp > 360)
  {
    return "Cloudless";
  }
  else if (temp > 320)
  {
    return "Sulfur";
  }
  else if (temp > 150)
  {
    return "Water";
  }
  else if (temp > 81)
  {
    return "Ammonia";
  }
  else
  {
    return "Methane";
  }
}

void create_svg_file(planet* innermost_planet, string path, string file_name, string svg_ext, string prognam, bool do_moons)
{
  planet *outermost_planet;
  planet *a_planet;
  fstream output;
  string the_file_spec;
  stringstream ss;
  
  if (innermost_planet == NULL)
  {
    return;
  }
  
  ss.str("");
  ss << path << file_name << svg_ext;
  the_file_spec = ss.str();
  
#ifdef macintosh
  _fcreator ='MSIE';
  _ftype = 'TEXT';
#endif
  output.open(the_file_spec.c_str(), ios::out);
#ifdef macintosh
  _fcreator ='R*ch';
  _ftype = 'TEXT';
#endif
  
  for (outermost_planet = innermost_planet; outermost_planet != NULL; outermost_planet = outermost_planet->next_planet)
  {
    long double max_x = 760.0;
    long double max_y = 120.0;
    long double margin = 20.0;
    long double inner_edge = innermost_planet->getA() * (1.0 - innermost_planet->getE());
    long double outer_edge = outermost_planet->getA() * (1.0 + outermost_planet->getE());
    long double floor = (int)(log10(inner_edge) - 1.0);
    long double min_log = floor;
    long double ceiling = (int)(log10(outer_edge) + 1.0);
    long double max_log = 0.0;
    long double mult = max_x / (max_log - min_log);
    long double offset = -mult * (1.0 + min_log);
    long double em_scale = 5;
    long double x;
    
    for (x = floor; x <= ceiling; x += 1.0)
    {
      float n;
      
      for (n = 1.0; n < 9.9; n++)
      {
	if (inner_edge > pow(10.0, x + log10(n)))
	{
	  min_log = x + log10(n);
	}
	
	if (max_log == 0.0 && outer_edge < pow(10.0, x + log10(n)))
	{
	  max_log = x + log10(n);
	}
      }
    }
    
    mult = max_x / (max_log - min_log);
    offset = -mult * (1.0 + min_log);
    em_scale = 5;
    
    output << "<?xml version='1.0' standalone='no'?>\n";
    output << "<!DOCTYPE svg PUBLIC '-//W3C//DTD SVG 1.1//EN' \n";
    output << "  'http://www.w3.org/Graphics/SVG/1.1/DTD/svg11.dtd'>\n";
    output << "\n";
    output << "<svg width='100%' height='100%' version='1.1'\n";
    output << "     xmlns='http://www.w3.org/2000/svg'\n";
    output << "     viewBox='-" << margin << " -" << margin << " " << (max_x + (margin * 2.0)) << " " << (max_y + (margin * 2.0)) << "' >\n";
    output << "\n";
    output << "<title>" << star_of(innermost_planet).getName() << "</title>\n";
    output << "<desc>Created by: " << prognam << " - " << stargen_revision << "</desc>\n";
    output << "\n";
    output << "<g stroke='black' stroke-width='1'>\n";
    output << "    <line x1='" << ((offset + mult) + (min_log * mult)) << "' y1='" << (max_y - margin) << "' x2='" << ((offset + mult) + (max_log * mult)) << "' y2='" << (max_y - margin) << "' />\n";
  
    for (x = floor; x <= ceiling; x += 1.0)
    {
      float n;
      
      for (n = 1.0; n < 9.9; n++)
      {
	if (min_log <= (x + log10(n)) && max_log >= (x + log10(n)))
	{
	  float value;
	  if (n == 1)
	  {
	    value = 10;
	  }
	  else
	  {
	    value = 5;
	  }
	  output << "    <line x1='" << ((offset + mult) + ((x + log10(n)) * mult)) << "' y1='" << (max_y - margin - value) << "' x2='" << ((offset + mult) + ((x + log10(n)) * mult)) << "' y2='" << (max_y - margin + value) << "' />\n";
	}
      }
    }
    
    output << "</g>\n\n";
    
    sun the_sun = star_of(innermost_planet);
    long double min_r_ecosphere = habitable_zone_distance(the_sun, RECENT_VENUS, 1.0);
    long double max_r_ecosphere = habitable_zone_distance(the_sun, EARLY_MARS, 1.0);
    
    output << "<line x1='" << ((offset + mult) + (log10(star_of(innermost_planet).getREcosphere(1.0)) * mult)) << "' y1='" << ((max_y - margin) - 5) << "' x2='" << ((offset + mult) + (log10(star_of(innermost_planet).getREcosphere(1.0)) * mult)) << "' y2='" << ((max_y - margin) + 5) << "' stroke='blue' stroke-width='1' />\n";
    
    output << "<line x1='" << ((offset + mult) + (log10(min_r_ecosphere) * mult)) << "' y1='" << (max_y - margin) << "' x2='" << ((offset + mult) + (log10(max_r_ecosphere) * mult)) << "' y2='" << (max_y - margin) << "' stroke='#66c' stroke-width='10' stroke-opacity='0.5' />\n";
    
    output << "<g font-family='Arial' font-size='10' \n";
    output << "   font-style='normal' font-weight='normal'\n";
    output << "   fill='black' text-anchor='middle'>\n";
    
    for (x = floor; x <= ceiling; x += 1.0)
    {
      if (min_log <= x && max_log >= x)
      {
	output << "    <text x='" << ((offset + mult) + (x * mult)) << "' y='120'> " << pow(10.0, x) << " AU </text>\n";
      }
    }
    
    output << "\n";
    
    for (a_planet = innermost_planet; a_planet != NULL; a_planet = a_planet->next_planet)
    {
      long double x = (offset + mult) + (log10(a_planet->getA()) * mult);
      long double r = pow((a_planet->getMass() * SUN_MASS_IN_EARTH_MASSES), 1.0 / 3.0) * em_scale;
      long double x1 = (offset + mult) + (log10(a_planet->getA() * (1.0 - a_planet->getE())) * mult);
      long double x2 = (offset + mult) + (log10(a_planet->getA() * (1.0 + a_planet->getE())) * mult);
      
      output << "    <circle cx='" << x << "' cy='30' r='" << r << "' fill='none' stroke='black' stroke-width='1' />\n";
      if (has_rings(a_planet))
      {
	long double inner = r * (a_planet->getRingInner() / a_planet->getEquatrorialRadius());
	long double outer = r * (a_planet->getRingOuter() / a_planet->getEquatrorialRadius());
	output << "    <ellipse cx='" << x << "' cy='30' rx='" << inner << "' ry='" << (inner * 0.3) << "' fill='none' stroke='black' stroke-width='0.5' />\n";
	output << "    <ellipse cx='" << x << "' cy='30' rx='" << outer << "' ry='" << (outer * 0.3) << "' fill='none' stroke='black' stroke-width='0.5' />\n";
      }
      output << "    <line x1='" << x1 << "' y1='" << ((max_y - margin) - 15.0) << "' x2='" << x2 << "' y2='" << ((max_y - margin) - 15.0) << "' stroke='black' stroke-width='8' stroke-opacity='0.3'/>\n";
      output << "    <text x='" << x << "' y='" << (max_y - (margin * 2.0)) << "'>";
      output << (a_planet->getMass() * SUN_MASS_IN_EARTH_MASSES);
      output << "</text>\n\n";
    }
    
    output << "</g>\n";
    output << "</svg>\n";
  }
  
  output.close();
}

void open_csv_file(string path, string the_filename, fstream& output)
{
  string the_file_spec;
  stringstream ss;
  
  ss.str("");
  ss << path << the_filename;
  the_file_spec = ss.str();
  
#ifdef macintosh
  _fcreator ='MSIE';
  _ftype = 'TEXT';
#endif
  output.open(the_file_spec.c_str(), ios::out);
#ifdef macintosh
  _fcreator ='R*ch';
  _ftype = 'TEXT';
#endif
  if (!output)
  {
    exit(EXIT_FAILURE);
  }
}

void refresh_file_stream(fstream& output, string path, string file_name, string ext)
{
  string the_file_spec;
  stringstream ss;
  
  output.close();
  
  ss.str("");
  ss << path << file_name << ext;
  the_file_spec = ss.str();
  
  output.open(the_file_spec.c_str(), fstream::out | fstream::app);
  if (!output)
  {
    exit(EXIT_FAILURE);
  }
}

void open_html_file(string system_name, long seed, string path, string url_path, string file_name, string ext, string prognam, fstream &output)
{
  string the_file_spec;
  bool noname = system_name.empty();
  stringstream ss;
  
  ss.str("");
  ss << path << file_name << ext;
  the_file_spec = ss.str();
  
#ifdef macintosh
  _fcreator ='MSIE';
  _ftype = 'TEXT';
#endif
  output.open(the_file_spec.c_str(), fstream::out);
#ifdef macintosh
  _fcreator ='R*ch';
  _ftype = 'TEXT';
#endif
  if (!output)
  {
    exit(EXIT_FAILURE);
  }
  
  output << "<!DOCTYPE HTML PUBLIC \"-//W3C//DTD HTML 4.01 Transitional//EN\"\n";
  output << "        \"http://www.w3.org/TR/html4/loose.dtd\">\n";
  output << "<html>\n";
  output << "<head>\n";
  output << "<meta http-equiv=content-type content='text/html; charset=utf-8'>\n";
  output << "\t<title>System " << seed << (noname ? "" : " - ") << (noname ? "" : system_name) << "</title>\n";
  output << "\t<meta name='generator' content='" << prognam << " - " << stargen_revision << "'>\n";
  output << "<style type='text/css'>\n";
  output << "<!--\n";
  output << "table {border-color: #ffd;}\n";
  output << "-->\n";
  output << "</style>\n";
  output << "<link rel='icon' type='image/png' href='" << url_path << "ref/favicon.png'>\n";
  output << "</head>\n";
  output << "<body bgcolor='" << BGCOLOR << "' text='" << TXCOLOR << "' link='" << LINKCOLOR << "' vlink='" << TXCOLOR << "' alink='" << ALINKCOLOR << "'>\n\n";
}

void close_html_file(fstream& the_file)
{
  the_file << "<p>\n\n";
  the_file << "<center>\n";
  the_file << "This page was created by omega13a's variant of <a href='" << STARGEN_URL << "'>StarGen</a> (" << stargen_revision << ").\n";
  the_file << "</center>\n";
  the_file << "</p>\n\n";
  the_file << "</body>\n</html>\n";
  the_file.close();
}

void print_description(fstream& the_file, string opening, planet* the_planet, string closing)
{
  bool first = true;
  long double earth_masses = the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES;
  long double earth_radii = convert_km_to_eu(the_planet->getRadius());
  stringstream ss;
  
  the_file << opening;
  
  if (the_planet->getDay() < 10.0)
  {
    lprint(the_file, first, "Short Day");
  }
  else if (the_planet->getDay() > 48.0)
  {
    lprint(the_file, first, "Long Day");
  }
  
  if (the_planet->getMoonA() == 0 && get_body_class(the_planet) == bcDwarfPlanet)
  {
    lprint(the_file, first, "Dwarf planet");
  }
  
  if (has_rings(the_planet))
  {
    lprint(the_file, first, ring_description(the_planet));
  }
  
  if (is_gas_planet(the_planet))
  {
    long double temp = the_planet->getEstimatedTemp() - FREEZING_POINT_OF_WATER;
    
    ss << earth_masses << " Earth Masses";
    lprint(the_file, first, ss.str());
    ss.str("");
    ss << temp << " C";
    lprint(the_file, first, ss.str());
  }
  else
  {
    long double rel_temp = (the_planet->getSurfTemp() - FREEZING_POINT_OF_WATER) - EARTH_AVERAGE_CELSIUS;
    long double seas = 100.0 * the_planet->getHydrosphere();
    long double clouds = 100.0 * the_planet->getCloudCover();
    long double atmosphere = the_planet->getSurfPressure() / EARTH_SURF_PRES_IN_MILLIBARS;
    long double ice = 100.0 * the_planet->getIceCover();
    long double gravity = the_planet->getSurfGrav();
    long double iron = (1.0 - (the_planet->getRmf() + the_planet->getImf())) * 100.0;
    
    if (gravity < 0.8)
    {
      lprint(the_file, first, "Low-G");
    }
    else if (gravity > 1.2)
    {
      lprint(the_file, first, "High-G");
    }
    
    if (rel_temp < -5.0)
    {
      lprint(the_file, first, "Cold");
    }
    else if (rel_temp < -2.0)
    {
      lprint(the_file, first, "Cool");
    }
    else if (rel_temp > 7.5)
    {
      lprint(the_file, first, "Hot");
    }
    else if (rel_temp > 3.0)
    {
      lprint(the_file, first, "Warm");
    }
    
    if (the_planet->getType() != tIron && the_planet->getType() != tAsteroids)
    {
      if (iron > 90.0)
      {
	lprint(the_file, first, "'Cannonball'");
      }
      else if (iron > 60)
      {
	lprint(the_file, first, "Large Iron Core");
      }
      else if (iron < 1)
      {
	lprint(the_file, first, "Coreless");
      }
      else if (iron < 20)
      {
	lprint(the_file, first, "Small Iron Core");
      }
    }
    else if (the_planet->getType() == tAsteroids)
    {
      if (iron > 80)
      {
	lprint(the_file, first, "Metallic");
      }
      else if (iron < 20)
      {
	lprint(the_file, first, "Rocky");
      }
    }
    
    if (the_planet->getType() != tIce)
    {
      if (ice > 10.0)
      {
	lprint(the_file, first, "Icy");
      }
    }
    else
    {
      if (ice < 50.0)
      {
	lprint(the_file, first, "Not-so-Icy");
      }
    }
    
    if (atmosphere < 0.001)
    {
      lprint(the_file, first, "Airless");
    }
    else
    {
      if (the_planet->getType() != tWater)
      {
	if (seas < 25.0)
	{
	  lprint(the_file, first, "Arid");
	}
	else if (seas < 50.0)
	{
	  lprint(the_file, first, "Dry");
	}
	else if (seas > 80.00)
	{
	  lprint(the_file, first, "Wet");
	}
      }
      
      if (clouds < 10.0)
      {
	lprint(the_file, first, "Cloudless");
      }
      else if (clouds < 40.0)
      {
	lprint(the_file, first, "Few clouds");
      }
      else if (clouds > 80.0)
      {
	lprint(the_file, first, "Cloudy");
      }
      
      if (the_planet->getMaxTemp() > the_planet->getBoilPoint() && seas > 0.0)
      {
	lprint(the_file, first, "Boiling ocean");
      }
      
      if (atmosphere < (MIN_O2_IPP / EARTH_SURF_PRES_IN_MILLIBARS))
      {
	lprint(the_file, first, "Unbreathably thin atmosphere");
      }
      else if (atmosphere < 0.5)
      {
	lprint(the_file, first, "Thin atmosphere");
      }
      else if (atmosphere > (MAX_HABITABLE_PRESSURE / EARTH_SURF_PRES_IN_MILLIBARS))
      {
	lprint(the_file, first, "Unbreathably thick atmosphere");
      }
      else if (atmosphere > 2.0)
      {
	lprint(the_file, first, "Thick atmosphere");
      }
      else if (the_planet->getType() != tTerrestrial)
      {
	lprint(the_file, first, "Normal atmosphere");
      }
    }
    
    if (is_earth_like(the_planet))
    {
      lprint(the_file, first, "Earth-like");
    }
    
    if (the_planet->getNumGases() > 0)
    {
      first = true;
      unsigned int temp;
      
      the_file << " (";
      
      for (int i = 0; i < the_planet->getNumGases(); i++)
      {
	int index = gases.count();
	
	for (int n = 0; n < gases.count(); n++)
	{
	  if (gases[n].getNum() == the_planet->getGas(i).getNum())
	  {
	    index = n;
	    break;
	  }
	}
	if ((the_planet->getGas(i).getSurfPressure() / the_planet->getSurfPressure()) > 0.01)
	{
	  lprint(the_file, first, gases[index].getHtmlSymbol());
	}
      }
      
      temp = breathability(the_planet);
      if (temp != NONE)
      {
	the_file << " - " << breathability_phrase[temp] << ")";
      }
      
    }
  }
  the_file << " - ";
  
  sun the_sun = the_planet->getTheSun();
  long double min_r_ecosphere = habitable_zone_distance(the_sun, RECENT_VENUS, the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES);
  long double max_r_ecosphere = habitable_zone_distance(the_sun, EARLY_MARS, the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES);
  
  if (the_planet->getA() < min_r_ecosphere)
  {
    if (is_habitable_extended(the_planet))
    {
      the_file << "Habitable (Extended Definition) ";
    }
    else if (is_potentialy_habitable_extended(the_planet))
    {
      the_file << "Potentially Habitable (Extended Definition) ";
    }
    the_file << "Hot ";
  }
  else if (the_planet->getA() > max_r_ecosphere)
  {
    if (is_habitable_extended(the_planet))
    {
      the_file << "Habitable (Extended Definition) ";
    }
    else if (is_potentialy_habitable_extended(the_planet))
    {
      the_file << "Potentially Habitable (Extended Definition) ";
    }
    the_file << "Cold ";
  }
  else
  {
    if (is_habitable(the_planet))
    {
      if (is_habitable_earth_like(the_planet))
      {
	the_file << "Habitable (Earth-like Definition) ";
      }
      else if (is_habitable_conservative(the_planet))
      {
	the_file << "Habitable (Conservative Definition) ";
      }
      else if (is_habitable_optimistic(the_planet))
      {
	the_file << "Habitable (Optimistic Definition) ";
      }
      else if (is_habitable_extended(the_planet))
      {
	the_file << "Habitable (Extended Definition) ";
      }
    }
    else if (is_potentialy_habitable(the_planet))
    {
      if (is_potentialy_habitable_earth_like(the_planet))
      {
	the_file << "Potentially Habitable (Earth-like Definition) ";
      }
      else if (is_potentialy_habitable_conservative(the_planet))
      {
	the_file << "Potentially Habitable (Conservative Definition) ";
      }
      else if (is_potentialy_habitable_optimistic(the_planet))
      {
	the_file << "Potentially Habitable (Optimistic Definition) ";
      }
      else if (is_potentialy_habitable_extended(the_planet))
      {
	the_file << "Potentially Habitable (Extended Definition) ";
      }
    }
    the_file << "Warm ";
  }
  
  if (earth_masses <= 0.00001 || earth_radii <= 0.03)
  {
    the_file << "Asteroidan";
  }
  else if (earth_masses <= 0.1 || earth_radii <= 0.4)
  {
    the_file << "Mercurian";
  }
  else if (earth_masses <= 0.5 || earth_radii <= 0.8)
  {
    the_file << "Subterran";
  }
  else if (earth_masses <= 5.0 || earth_radii <= 1.5)
  {
    the_file << "Terran";
  }
  else if (earth_masses <= 10.0 || earth_radii <= 2.5)
  {
    the_file << "Superterran";
  }
  else if (earth_masses <= 50.0 || earth_radii <= 6.0)
  {
    the_file << "Neptunian";
  }
  else
  {
    the_file << "Jovian";
  }
  
  the_file << " (" << the_planet->getOrbPeriod() << " day long orbit)";
  
  the_file << closing;
}

// What to call a gas that there is too much of to breathe. Water vapor isn't poisonous, but see MAX_H2O_IPP.
string unbreathable_string(int gas_num)
{
  return gas_num == AN_H2O ? "too humid" : "poisonous";
}

void list_molecules(fstream& the_file, long double weight)
{
  int count = 0;
  int max = 8;
  bool first = true;
  
  mol_print(the_file, first, count, max, weight, "H", ATOMIC_HYDROGEN);
  mol_print(the_file, first, count, max, weight, "H<sub><small>2</small></sub>", MOL_HYDROGEN);
  mol_print(the_file, first, count, max, weight, "He", HELIUM);
  mol_print(the_file, first, count, max, weight, "N", ATOMIC_NITROGEN);
  mol_print(the_file, first, count, max, weight, "O", ATOMIC_OXYGEN);
  mol_print(the_file, first, count, max, weight, "CH<sub><small>4</small></sub>", METHANE);
  mol_print(the_file, first, count, max, weight, "NH<sub><small>3</small></sub>", AMMONIA);
  mol_print(the_file, first, count, max, weight, "H<sub><small>2</small></sub>O", WATER_VAPOR);
  mol_print(the_file, first, count, max, weight, "Ne", NEON);
  mol_print(the_file, first, count, max, weight, "N<sub><small>2</small></sub>", MOL_NITROGEN);
  mol_print(the_file, first, count, max, weight, "CO", CARBON_MONOXIDE);
  mol_print(the_file, first, count, max, weight, "NO", NITRIC_OXIDE);
  mol_print(the_file, first, count, max, weight, "O<sub><small>2</small></sub>", MOL_OXYGEN);
  mol_print(the_file, first, count, max, weight, "H<sub><small>2</small></sub>S", HYDROGEN_SULPHIDE);
  mol_print(the_file, first, count, max, weight, "Ar", ARGON);
  mol_print(the_file, first, count, max, weight, "CO<sub><small>2</small></sub>", CARBON_DIOXIDE);
  mol_print(the_file, first, count, max, weight, "N<sub><small>2</small></sub>O", NITROUS_OXIDE);
  mol_print(the_file, first, count, max, weight, "NO<sub><small>2</small></sub>", NITROGEN_DIOXIDE);
  mol_print(the_file, first, count, max, weight, "O<sub><small>3</small></sub>", OZONE);
  mol_print(the_file, first, count, max, weight, "SO<sub><small>2</small></sub>", SULPH_DIOXIDE);
  mol_print(the_file, first, count, max, weight, "SO<sub><small>3</small></sub>", SULPH_TRIOXIDE);
  mol_print(the_file, first, count, max, weight, "Kr", KRYPTON);
  mol_print(the_file, first, count, max, weight, "Xe", XENON);
}

// Such as "+0.12 [Fe/H], 1.32 times the Sun's". Empty if the star's metallicity isn't known.
string metallicity_string(sun &the_sun)
{
  if (!the_sun.hasMetallicity())
  {
    return "";
  }
  // Rounded first, so that a tiny negative number isn't shown as -0.00
  long double metallicity = round(the_sun.getMetallicity() * 100.0) / 100.0;
  if (metallicity == 0)
  {
    metallicity = 0;
  }
  stringstream ss;
  ss << fixed << setprecision(2) << showpos;
  if (has_metallicity_arg && fabs(the_sun.getMetallicity() - metallicity) > 1.0E-9)
  {
    // -FeH with more decimals, such as -FeH0.125
    ss << (metallicity_arg > 0 ? "+" : "") << toString(metallicity_arg);
  }
  else
  {
    ss << metallicity;
  }
  ss << noshowpos << " [Fe/H], " << pow(10.0, the_sun.getMetallicity()) << " times the Sun's";
  return ss.str();
}

void html_star_details_helper(fstream& the_file, const string &header, long double mass, long double luminosity, long double temperature, long double age, long double life, string spec_type, string metallicity)
{
  the_file << "<tr><td colspan=2 bgcolor='" << BGHEADER << "' align=center>";
  the_file << "<font size='+1' color='" << TXHEADER << "'><b>" << header << "</b></font>";
  the_file << "</td></tr>\n";
  the_file << "<tr><td>Stellar mass</td>\n";
  the_file << "\t<td>" << toString(mass) << " solar masses</td></tr>\n";
  the_file << "<tr><td>Stellar luminosity</td>\n";
  the_file << "\t<td>" << toString(luminosity) << "</td></tr>\n";
  the_file << "<tr><td>Temperature</td>\n";
  the_file << "\t<td>" << toString(temperature) << "</td></tr>\n";
  the_file << "<tr><td>Spectral Type</td>\n";
  the_file << "\t<td>" << spec_type << "</td></tr>\n";
  if (!metallicity.empty())
  {
    the_file << "<tr><td>Metallicity</td>\n";
    the_file << "\t<td>" << metallicity << "</td></tr>\n";
  }
  the_file << "<tr><td>Age</td>\n";
  the_file << "\t<td>" << toString(age / 1.0E9) << " billion years<br>(" << toString((life - age) / 1.0E9) << " billion left on main sequence)<br></td></tr>";
}

// For text between single quotes in a tag, such as the title of a link
static string html_quote(string text)
{
  for (size_t i = text.find('\''); i != string::npos; i = text.find('\'', i))
  {
    text.replace(i, 1, "&#39;");
  }
  return text;
}

void html_thumbnails(planet* innermost_planet, fstream& the_file, string system_name, string url_path, string system_url, string svg_url, string file_name, bool details, bool terrestrials, bool int_link, bool do_moons, int graphic_format, bool do_gases)
{
  planet *the_planet;
  sun the_sun = star_of(innermost_planet);
  const string letter = the_sun.getWidePair().letter;	// tells the planets of two stars on one page apart
  int counter;
  int planet_count = 0;
  bool terrestrials_seen = false;
  bool habitable_jovians_seen = false;
  bool potentialy_habitables_seen = false;
  planet *moon;
  int moons;
  int dwarf_planet_count = 0;
  int asteroid_belt_count = 0;
  int moon_count = 0;
  int dwarf_moon_count = 0;
  int object_count = 0;
  stringstream ss;
  string planet_id;
  const vector<belt> &belts = get_belts(innermost_planet);
  size_t next_belt = 0;
  const string belt_page = int_link ? "" : system_url;
  const comet_family &comets = get_comets(innermost_planet);
  
  if (!the_file)
  {
    cout << "We have a serious error!" << endl;
    exit(EXIT_FAILURE);
  }
  
  for (the_planet = innermost_planet; the_planet != NULL; the_planet = the_planet->next_planet)
  {
    body_class kind = get_body_class(the_planet);
    if (kind == bcAsteroid)
    {
      asteroid_belt_count++;
    }
    else if (kind == bcDwarfPlanet)
    {
      dwarf_planet_count++;
    }
    else
    {
      planet_count++;
    }
    object_count++;
    if (do_moons)
    {
      for (moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
      {
	moon_count++;
	if (is_dwarf_moon(moon))
	{
	  dwarf_moon_count++;
	}
      }
    }
  }
  
  the_file << "<p>\n\n";
  the_file << "<table border=3 cellspacing=2 cellpadding=2 align=center ";
  the_file << "bgcolor='" << BGTABLE << "' width='90%'>\n";
  if (details && !letter.empty())
  {
    the_file << "<colgroup><col width='33%'><col width='67%'></colgroup>\n";	// so that the tables of both stars line up
  }
  the_file << "<tr><th colspan=2 bgcolor='" << BGTABLE << "' align=center>\n";
  the_file << "\t<font size='+2' color='" << TXTABLE << "'>";
  
  if (file_name.empty())
  {
    the_file << system_name;
  }
  else
  {
    the_file << "<a href='" << system_url << "'>" << system_name << "</a>";
  }
  
  the_file << "</font></th></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td colspan=2>\n";
  
  if (graphic_format == gfSVG && innermost_planet != NULL)
  {
    the_file << "<object data='" << svg_url << "' type='image/svg+xml'\n";
    the_file << "        width='100%' height='100%' border=1 style='background-color:white;'>\n";
  }
  
  the_file << "<table border=0 cellspacing=0 cellpadding=3 bgcolor='" << BGSPACE << "' width='100%'>\n";
  
  stringstream belt_counts;
  if (do_belts)
  {
    int kuiper_belt_count = 0;
    for (size_t i = 0; i < belts.size(); i++)
    {
      if (belts[i].kind == beltKuiper)
      {
	kuiper_belt_count++;
      }
    }
    // Small worlds of the asteroid type aren't belts
    belt_counts << asteroid_belt_count << " Asteroids,</b> <b>" << (belts.size() - kuiper_belt_count) << " Asteroid Belts,</b> <b>" << kuiper_belt_count << " Kuiper Belts";
  }
  else
  {
    belt_counts << asteroid_belt_count << " Asteroid Belts";
  }
  the_file << "<tr><td colspan=" << (innermost_planet != NULL ? object_count + belts.size() + (comets.comets.empty() ? 2 : 3) : 3) << " bgcolor='" << BGHEADER << "' align=center>\n";
  the_file << "\t<font size='+1'  color='" << TXHEADER << "'><b>" << planet_count << " Planets,</b> <b>" << dwarf_planet_count << " Dwarf Planets,</b> <b>" << belt_counts.str() << "</b>, <b>" << moon_count << " Moons";
  if (dwarf_moon_count > 0)
  {
    the_file << " (" << dwarf_moon_count << " Dwarf)";
  }
  if (do_comets)
  {
    the_file << ",</b> <b>" << comets.comets.size() << (comets.comets.size() == 1 ? " Comet" : " Comets");
  }
  the_file << "</b></font>\n";
  if (innermost_planet != NULL)
  {
    // The line gets too long with comets, so this moves to the next one as a whole
    the_file << "\t" << (do_comets ? "<span style='white-space:nowrap'>" : "") << "(<font size='-1' color='" << TXHEADER << "'>size proportional to Sqrt(Radius)</font>)" << (do_comets ? "</span>" : "") << "\n";
  }
  the_file << "</td></tr>\n";
  the_file << "<tr valign=middle bgcolor='" << BGSPACE << "'>\n";
  the_file << "<td bgcolor='" << BGSPACE << "'><img alt='Sun' src='" << url_path << "ref/Sun.gif' ";
  the_file << "width=15 height=63 border=0></td>\n";
  
  for (the_planet = innermost_planet, counter = 1; the_planet != NULL; the_planet = the_planet->next_planet, counter++)
  {
    for (; next_belt < belts.size() && belt_middle(belts[next_belt]) < the_planet->getA(); next_belt++)
    {
      html_belt_thumbnail(belts[next_belt], url_path, belt_page, the_file);
    }
    ss.str("");
    int ppixels = ((int)(sqrt(convert_km_to_eu(the_planet->getRadius())) * 30.0)) + 1;
    string ptype = type_string(the_planet);
    string info;
    
    if ((the_planet->getSurfPressure() > 0 || the_planet->getGasGiant()) && the_planet->getNumGases() == 0 && do_gases)
    {
      ss.str("");
      ss << counter;
      planet_id = ss.str();
      calculate_gases(the_sun, the_planet, planet_id);
    }
    
    if (the_planet->getType() == tAsteroids)
    {
      ppixels = (int)(25.0 + ( 5.0 * log ((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) / ASTEROID_MASS_LIMIT)));
    }
    
    if (ppixels < 3)
    {
      ppixels = 3;
    }
    
    ss.str("");
    ss << ptype << ": " << (the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM";
    if (is_gas_planet(the_planet))
    {
      ss << " (c. " << the_planet->getEstimatedTemp() << "&deg;)";
    }
    else if (the_planet->getType() == tUnknown)
    {
      ss << ", " << (the_planet->getGasMass() * SUN_MASS_IN_EARTH_MASSES) << " EM from gas (" << (100.0 * (the_planet->getGasMass() / the_planet->getMass())) << "%)";
    }
    else
    {
      ss << " " << the_planet->getSurfGrav() <<" g, " << (the_planet->getSurfTemp() - FREEZING_POINT_OF_WATER) << "&deg;";
    }
    ss << " Zone = " << the_planet->getOrbitZone();
    if (has_rings(the_planet))
    {
      ss << ", " << ring_description(the_planet);
    }
    info = ss.str();
    
    the_file << "\t<td bgcolor='" << BGSPACE << "' align=center><a href='" << (int_link ? "" : system_url) << "#" << letter << counter << "' title='" << html_quote(world_title(the_planet)) << " - " << info << "'>";
    html_planet_image(the_planet, ppixels, false, ptype, url_path, the_file);
    the_file << "</a>";
    
    if (is_terrestrial(the_planet))
    {
      terrestrials_seen = true;
    }
    
    if (is_habitable_jovian(the_planet))
    {
      habitable_jovians_seen = true;
    }
    
    if (is_potentialy_habitable(the_planet))
    {
      potentialy_habitables_seen = true;
    }
    
    if (do_moons)
    {
      // Dwarf moons are too small to make out, so they are only counted here
      int dwarf_moons = 0;
      for (moon = the_planet->first_moon, moons = 1; do_moons && moon != NULL; moon = moon->next_planet, moons++)
      {
	ss.str("");
	string mtype = type_string(moon);
	int mpixels = ((int)( sqrt(convert_km_to_eu(moon->getRadius())) * 30.)) + 1;
	
	if ((the_planet->getSurfPressure() > 0 || the_planet->getGasGiant()) && the_planet->getNumGases() == 0 && do_gases)
	{
	  ss.str("");
	  ss << counter;
	  planet_id = ss.str();
	  calculate_gases(the_sun, the_planet, planet_id);
	}
	
	ss.str("");
	ss << mtype << ": " << (moon->getMass() * SUN_MASS_IN_EARTH_MASSES) << " EM";
	if (is_gas_planet(moon))
	{
	  ss << " (c. " << moon->getEstimatedTemp() << "&deg;)";
	}
	else if (moon->getType() == tUnknown)
	{
	  ss << ", " << (moon->getGasMass() * SUN_MASS_IN_EARTH_MASSES) << " EM from gas (" << (100.0 * (moon->getGasMass() / moon->getMass())) << "%)";
	}
	else
	{
	  ss << " " << moon->getSurfGrav() <<" g, " << (moon->getSurfTemp() - FREEZING_POINT_OF_WATER) << "&deg;";
	}
	ss << " Zone = " << moon->getOrbitZone();
	info = ss.str();
	
	if (is_dwarf_moon(moon))
	{
	  dwarf_moons++;
	}
	else
	{
	  the_file << "\n\t\t<br><a href='" << (int_link ? "" : system_url) << "#" << letter << counter << "." << moons << "' title='" << html_quote(world_title(moon)) << " - " << info << "'>";
	  the_file << "<img alt='" << mtype << "' src='" << url_path << "ref/" << image_type_string(moon) << "Planet.gif' width=" << mpixels << " height=" << mpixels << " border=0>";
	  the_file << "</a>";
	}
	
	if (is_terrestrial(moon))
	{
	  terrestrials_seen = true;
	}
	
	if (is_habitable_jovian(moon))
	{
	  habitable_jovians_seen = true;
	}
	
	if (is_potentialy_habitable(moon))
	{
	  potentialy_habitables_seen = true;
	}
      }
      if (dwarf_moons > 0)
      {
	the_file << "\n\t\t<div style='margin-top:4px;white-space:nowrap'><a href='" << (int_link ? "" : system_url) << "#" << letter << counter << "' title='" << dwarf_moons << (dwarf_moons == 1 ? " dwarf moon" : " dwarf moons") << ", less than 400 km wide'><font size='-2' color='" << TXSPACE << "'>+" << dwarf_moons << " dwarf</font></a></div>";
      }
    }
    the_file << "</td>\n";
  }
  for (; next_belt < belts.size(); next_belt++)
  {
    html_belt_thumbnail(belts[next_belt], url_path, belt_page, the_file);
  }
  html_comet_thumbnail(comets, letter, url_path, belt_page, the_file);
  if (innermost_planet == NULL)
  {
    the_file << "\t<td bgcolor='" << BGSPACE << "' align=center width='100%'><font color='" << TXSPACE << "'>" << why_no_planets(the_sun) << "</font></td>\n";
  }
  the_file << "<td bgcolor='" << BGSPACE << "' align=right valign=bottom>";
  the_file << "<a href='" << url_path << "ref/Key.html'><font size='-3' color='" << TXSPACE << "'>See<br>Key</font></a></td>\n";
  the_file << "</tr></table>\n";
  
  if (graphic_format == gfSVG && innermost_planet != NULL)
  {
    the_file << "</object>\n";
  }
  
  the_file << "</td></tr>\n";
  
  // Table of data on the star system
  
  if (terrestrials && (terrestrials_seen || habitable_jovians_seen || potentialy_habitables_seen))
  {
    the_file << "<tr><td colspan=2><table width='100%'>";
    
    for (the_planet = innermost_planet, counter = 1; the_planet != NULL; the_planet = the_planet->next_planet, counter++)
    {
      if (is_habitable_jovian(the_planet) || is_terrestrial(the_planet) || is_potentialy_habitable(the_planet))
      {
	the_file << "\n\t<tr><td align=right width='5%' nowrap>";
	the_file << "<a href='" << (int_link ? "" : system_url) << "#" << letter << counter << "'><small>" << the_planet->getDesignation() << "</small></a>";
	the_file << "</td>\n\t\t<td><small>" << type_string(the_planet) << ": </small>";
	
	print_description(the_file, "", the_planet, "");
	
	the_file << "</td></tr>";
      }
      
      if (do_moons)
      {
	for (moon = the_planet->first_moon, moons = 1; moon != NULL; moon = moon->next_planet, moons++)
	{
	  if (is_habitable_jovian(moon) || is_terrestrial(moon) || is_potentialy_habitable(moon))
	  {
	    the_file << "\n\t<tr><td align=right width='5%' nowrap>";
	    the_file << "<a href='" << (int_link ? "" : system_url) << "#" << letter << counter << "." << moons << "'><small>" << moon->getDesignation() << "</small></a>";
	    the_file << "</td>\n\t\t<td><small>" << type_string(moon) << ": </small>";
	    
	    print_description(the_file, "", moon, "");
	    
	    the_file << "</td></tr>";
	  }
	}
      }
    }
    
    the_file << "</table></td></tr>\n";
  }
  
  if (details)
  {
    long double min_r_ecosphere = habitable_zone_distance(the_sun, RECENT_VENUS, 1.0);
    long double max_r_ecosphere = habitable_zone_distance(the_sun, EARLY_MARS, 1.0);
    
    if (!the_sun.getIsCircumbinary())
    {
      html_star_details_helper(the_file, "Stellar Characteristics", the_sun.getMass(), the_sun.getLuminosity(), the_sun.getEffTemp(), the_sun.getAge(), the_sun.getLife(), the_sun.getSpecType(), metallicity_string(the_sun));
    }
    else
    {
      html_star_details_helper(the_file, "Stellar Characteristics of Primary", the_sun.getMass(), the_sun.getLuminosity(), the_sun.getEffTemp(), the_sun.getAge(), the_sun.getLife(), the_sun.getSpecType(), metallicity_string(the_sun));
      html_star_details_helper(the_file, "Stellar Characteristics of Secondary", the_sun.getSecondaryMass(), the_sun.getSecondaryLuminosity(), the_sun.getSecondaryEffTemp(), the_sun.getAge(), the_sun.getSecondaryLife(), the_sun.getSecondarySpecType(), metallicity_string(the_sun));
      the_file << "<tr><td colspan=2 bgcolor='" << BGHEADER << "' align=center>";
      the_file << "<font size='+1' color='" << TXHEADER << "'><b>Orbit Characteristics</b></font>";
      the_file << "</td></tr>\n";
      the_file << "<tr><td>Seperation</td>\n";
      the_file << "\t<td>" << toString(the_sun.getSeperation()) << " AU</td></tr>";
      the_file << "<tr><td>Eccentricity</td>\n";
      the_file << "\t<td>" << toString(the_sun.getEccentricity()) << " AU</td></tr>";
    }
    if (the_sun.getWidePair().known)
    {
      const wide_pair &pair = the_sun.getWidePair();
      the_file << "<tr><td colspan=2 bgcolor='" << BGHEADER << "' align=center>";
      the_file << "<font size='+1' color='" << TXHEADER << "'><b>Companion Star</b></font>";
      the_file << "</td></tr>\n";
      if (!pair.companion.empty())
      {
	the_file << "<tr><td>Name</td>\n";
	the_file << "\t<td>" << pair.companion << "</td></tr>\n";
      }
      the_file << "<tr><td>Average Distance</td>\n";
      the_file << "\t<td>" << toString(pair.distance) << " AU</td></tr>\n";
      the_file << "<tr><td>Closest Distance</td>\n";
      the_file << "\t<td>" << toString(pair.distance * (1.0 - pair.eccentricity)) << " AU</td></tr>\n";
      the_file << "<tr><td>Eccentricity</td>\n";
      the_file << "\t<td>" << toString(pair.eccentricity) << "</td></tr>\n";
      the_file << "<tr><td>Farthest Stable Orbit for Planets</td>\n";
      the_file << "\t<td>" << toString(pair.stable_limit) << " AU</td></tr>\n";
      if (!pair.no_planets.empty())
      {
	the_file << "<tr><td>Planets of the Companion</td>\n";
	the_file << "\t<td>None are made here, because " << pair.no_planets << "</td></tr>\n";
      }
    }
    the_file << "<tr><td colspan=2 bgcolor='" << BGHEADER << "' align=center>";
    the_file << "<font size='+1' color='" << TXHEADER << "'><b>Habitable Zone Characteristics</b></font>";
    the_file << "</td></tr>\n";
    if (the_sun.getIsCircumbinary())
    {
      the_file << "<tr><td>Minimum Stable Orbit</td>\n";
      the_file << "\t<td>" << toString(the_sun.getMinStableDistance()) << " AU</td></tr>\n";
      the_file << "<tr><td>Planets Can Form Beyond</td>\n";
      the_file << "\t<td>" << toString(nearest_forming_planet(the_sun)) << " AU</td></tr>\n";
    }
    the_file << "<tr><td>Range</td>\n";
    the_file << "\t<td>" << toString(min_r_ecosphere) << " AU to " << toString(max_r_ecosphere) << " AU</td></tr>\n";
    the_file << "<tr><td>Middle of Range</td>\n";
    the_file << "\t<td>" << toString(AVE(min_r_ecosphere, max_r_ecosphere)) << " AU</td></tr>\n";
    the_file << "<tr><td>Recent Venus Distance</td>\n";
    the_file << "\t<td>" << toString(min_r_ecosphere) << " AU</td></tr>\n";
    the_file << "<tr><td>Runaway Greenhouse Distance</td>\n";
    the_file << "\t<td>" << toString(habitable_zone_distance(the_sun, RUNAWAY_GREENHOUSE, 1.0)) << " AU</td></tr>\n";
    the_file << "<tr><td>Moist Greenhouse Distance</td>\n";
    the_file << "\t<td>" << toString(habitable_zone_distance(the_sun, MOIST_GREENHOUSE, 1.0)) << " AU</td></tr>\n";
    the_file << "<tr><td>Earth-like Distance</td>\n";
    the_file << "\t<td>" << toString(habitable_zone_distance(the_sun, EARTH_LIKE, 1.0)) << " AU</td></tr>\n";
    the_file << "<tr><td>First CO2 Condensation Limit</td>\n";
    the_file << "\t<td>" << toString(habitable_zone_distance(the_sun, FIRST_CO2_CONDENSATION_LIMIT, 1.0)) << " AU</td></tr>\n";
    the_file << "<tr><td>Maximum Greenhouse Distance</td>\n";
    the_file << "\t<td>" << toString(habitable_zone_distance(the_sun, MAXIMUM_GREENHOUSE, 1.0)) << " AU</td></tr>\n";
    the_file << "<tr><td>Early Mars Distance</td>\n";
    the_file << "\t<td>" << toString(max_r_ecosphere) << " AU</td></tr>\n";
    the_file << "<tr><td>Two AU Cloud Limit</td>\n";
    the_file << "\t<td>" << toString(habitable_zone_distance(the_sun, TWO_AU_CLOUD_LIMIT, 1.0)) << " AU</td></tr>\n";
  }
  
  the_file << "</table>\n<br clear='all'>\n";
  the_file << "</p>\n";
}

/*------------------------------------------------------------------------*/
/* The picture of a planet. Rings are a picture of their own: its upper   */
/* half goes behind the planet, and its lower half in front. If they have */
/* to fit, the planet is drawn smaller, otherwise they reach out of it.   */
/*------------------------------------------------------------------------*/
void html_planet_image(planet* the_planet, int pixels, bool fit_rings, string alt, string url_path, fstream& the_file)
{
  string planet_url = url_path + "ref/" + image_type_string(the_planet) + "Planet.gif";
  if (!has_rings(the_planet))
  {
    the_file << "<img alt='" << alt << "' src='" << planet_url << "' width=" << pixels << " height=" << pixels << " border=0>";
    return;
  }
  
  // Everything is placed around the middle of a box as big as the picture of
  // a planet without rings, so that rings don't move anything else on the page.
  // Where planets are drawn in proportion to the square root of their radius,
  // rings are too.
  long double scale = ring_picture_scale(the_planet, !fit_rings);
  int planet_pixels = pixels;
  if (fit_rings)
  {
    planet_pixels = (int)((pixels / scale) + 0.5);
  }
  // even numbers, so that the halves are whole pixels
  int ring_width = 2 * (int)((planet_pixels * scale / 2.0) + 0.5);
  int ring_height = 2 * (int)((ring_width * RING_PICTURE_HEIGHT / 2.0) + 0.5);
  int middle = pixels / 2;
  int ring_left = middle - (ring_width / 2);
  int planet_corner = middle - (planet_pixels / 2);
  stringstream rings;
  rings << "<img alt='' src='" << url_path << "ref/" << ring_picture(the_planet) << "' width=" << ring_width << " height=" << ring_height << " border=0 style='position:absolute;left:0;top:";
  stringstream half;
  half << "<span style='position:absolute;overflow:hidden;left:" << ring_left << "px;width:" << ring_width << "px;height:" << (ring_height / 2) << "px;top:";
  
  the_file << "<span style='position:relative;display:inline-block;width:" << pixels << "px;height:" << pixels << "px;background:" << BGSPACE << "'>";
  the_file << half.str() << (middle - (ring_height / 2)) << "px'>" << rings.str() << "0'></span>";
  the_file << "<img alt='" << alt << "' src='" << planet_url << "' width=" << planet_pixels << " height=" << planet_pixels << " border=0 style='position:absolute;left:" << planet_corner << "px;top:" << planet_corner << "px;border-radius:50%'>";
  the_file << half.str() << middle << "px'>" << rings.str() << "-" << (ring_height / 2) << "px'></span></span>";
}

void html_thumbnail_totals(fstream& the_file)
{
  the_file << "\n<p>\n\n";
  the_file << "<table border=3 cellspacing=2 cellpadding=2 align=center bgcolor='" << BGTABLE << "'>\n";
  the_file << "<tr><th colspan=2 bgcolor='" << BGHEADER << "' align=center>\n";
  the_file << "\t<font size='+1' color='" << TXHEADER << "'><b>Summary</b></font></th></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tEarthlike worlds\n</td><td align=center>\n\t" << total_earthlike <<"\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tTotal Habitable worlds (Earth-like Definition)\n</td><td align=center>\n\t" << total_habitable_earthlike << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tTotal Habitable worlds (Conservative Definition)\n</td><td align=center>\n\t" << total_habitable_conservative << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tTotal Habitable worlds (Optimistic Definition)\n</td><td align=center>\n\t" << total_habitable_optimistic << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tTotal Habitable worlds (Extended Definition)\n</td><td align=center>\n\t" << total_habitable << "\n</td></tr>\n";
   the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tTotal Potentially Habitable worlds (Earth-like Definition)\n</td><td align=center>\n\t" << total_potentially_habitable_earthlike << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tTotal Potentially Habitable worlds (Conservative Definition)\n</td><td align=center>\n\t" << total_potentially_habitable_conservative << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tTotal Potentially Habitable worlds (Optimistic Definition)\n</td><td align=center>\n\t" << total_potentially_habitable_optimistic << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tTotal Potentially Habitable worlds (Extended Definition)\n</td><td align=center>\n\t" << total_potentially_habitable << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tTotal worlds\n</td><td align=center>\n\t" << total_worlds << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tHabitable mass range\n</td><td align=center>\n\t" << (min_breathable_mass * SUN_MASS_IN_EARTH_MASSES) << " EM -  " << (max_breathable_mass * SUN_MASS_IN_EARTH_MASSES) << " EM\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tPotentially Habitable mass range\n</td><td align=center>\n\t" << (min_potential_mass * SUN_MASS_IN_EARTH_MASSES) << " EM -  " << (max_potential_mass * SUN_MASS_IN_EARTH_MASSES) << " EM\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tHabitable g range\n</td><td align=center>\n\t" << min_breathable_g << " -  " << max_breathable_g << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tPotentially Habitable g range\n</td><td align=center>\n\t" << min_potential_g << " -  " << max_potential_g << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tTerrestrial g range\n</td><td align=center>\n\t" << min_breathable_terrestrial_g << " -  " << max_breathable_terrestrial_g << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tHabitable pressure range\n</td><td align=center>\n\t" << min_breathable_p << " -  " << max_breathable_p << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tPotentially Habitable pressure range\n</td><td align=center>\n\t" << min_potential_p << " -  " << max_potential_p << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tHabitable temp range\n</td><td align=center>\n\t" << (min_breathable_temp - EARTH_AVERAGE_KELVIN) << " C -  " << (max_breathable_temp - EARTH_AVERAGE_KELVIN) << " C\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tPotentially Habitable temp range\n</td><td align=center>\n\t" << (min_potential_temp - EARTH_AVERAGE_KELVIN) << " C -  " << (max_potential_temp - EARTH_AVERAGE_KELVIN) << " C\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tHabitable illumination range\n</td><td align=center>\n\t" << min_breathable_l << " -  " << max_breathable_l << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tPotentially Habitable illumination range\n</td><td align=center>\n\t" << min_potential_l << " -  " << max_potential_l << "\n</td></tr>\n";
  the_file << "<tr bgcolor='" << BGTABLE << "'><td align=right>\n";
  the_file << "\tTerrestrial illumination range\n</td><td align=center>\n\t" << min_breathable_terrestrial_l << " - " << max_breathable_terrestrial_l << "\n</td></tr>\n";
  the_file << "</table>\n\n";
}


void html_decribe_planet(planet* the_planet, int counter, int moons, bool do_gases, string url_path, fstream& the_file)
{
  string planet_id;
  string typeString = type_string(the_planet);
  stringstream ss;
  
  do_gases = (flags_arg_clone & fDoGases) != 0;
  
  ss << the_planet->getTheSun().getWidePair().letter << counter;
  if (moons > 0)
  {
    ss << "." << moons;
  }
  planet_id = ss.str();
  
  string world_heading = (moons == 0) ? "Planet" : "Moon";
  if (world_title(the_planet) != world_heading) // Earth's moon is just called the Moon
  {
    world_heading += " " + world_title(the_planet);
  }
  
  the_file << "<p>\n<a name='" << planet_id << "'></a><table border=3 cellspacing=2 cellpadding=2 align=center ";
  // fixed columns, so that the tables of all planets line up
  the_file << "bgcolor='" << BGTABLE << "' width='" << ((moons == 0) ? 95 : 90) << "%' style='table-layout:fixed;min-width:1080px'>\n";
  the_file << "<colgroup span=1 width='17%' align=left valign=middle>\n";
  the_file << "<colgroup span=1 width='38%' align=left valign=middle>\n";
  the_file << "<colgroup span=1 width='45%' align=left valign=middle>\n";
  the_file << "<tr><th colspan=3 bgcolor='" << BGHEADER << "' align=center>\n";
  the_file << "<font size='+2' color='" << TXHEADER << "'>" << world_heading << " Statistics</font></th></tr>\n";
  
  the_file << "<tr><th>Planet type</th>";
  the_file << "<td colspan=2><img alt='" << typeString << "' src='" << url_path << "ref/" << image_type_string(the_planet) << ".gif' align=middle width=20 height=20>" << typeString;
  
  if ((int)the_planet->getDay() == (int)(the_planet->getOrbPeriod() * 24.0))
  {
    the_file << "<br>Tidally Locked 1 Face\n";
  }
  else if (the_planet->getResonantPeriod())
  {
    the_file << "<br>Resonant Spin Locked (";
    if (moons == 0)
    {
      the_file << printSpinResonanceFactor(the_planet->getE());
    }
    else
    {
      the_file << printSpinResonanceFactor(the_planet->getMoonE());
    }
    the_file << " Resonance)\n";
  }
  
  print_description(the_file, "<br>", the_planet, "");
  
  the_file << "</td></tr>\n";
  
  if (moons == 0)
  {
    the_file << "<tr><th>Distance from primary star</th><td>" << toString(the_planet->getA() * KM_PER_AU) << " KM</td>";
    the_file << "<td>" << toString(the_planet->getA()) << " AU</td></tr>\n";
  }
  else
  {
    the_file << "<tr><th>Distance from primary planet</th><td>" << toString(the_planet->getMoonA() * KM_PER_AU) << " KM</td>";
    the_file << "<td>" << toString(the_planet->getMoonA()) << " AU</td></tr>\n";
  }
  
  the_file << "<tr><th>Eccentricity of orbit</th><td>";
  if (moons == 0)
  {
    the_file << toString(the_planet->getE());
  }
  else
  {
    the_file << toString(the_planet->getMoonE());
  }
  the_file << "<td></td></tr>\n";
  
  the_file << "<tr><th>Inclination</th><td>" << toString(the_planet->getInclination()) << "&deg;</td><td></td></tr>\n";
  the_file << "<tr><th>Longitude of the Ascending Node</th><td>" << toString(the_planet->getAscendingNode()) << "&deg;</td><td></td></tr>\n";
  the_file << "<tr><th>Longitude of the Pericenter</th><td>" << toString(the_planet->getLongitudeOfPericenter()) << "&deg;</td><td></td></tr>\n";
  the_file << "<tr><th>Mean Longitude</th><td>" << toString(the_planet->getMeanLongitude()) << "&deg;</td><td></td></tr>\n";
  
  the_file << "<tr><th>Habitable Zone Distance (HZD)</th><td>" << toString(the_planet->getHzd()) << "</td><td></td></tr>\n";
  
  the_file << "<tr><th>Mass</th><td> " << toString((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES * EARTH_MASS_IN_GRAMS) / 1000.0) << " Kg</td>";
  the_file << "<td>";
  
  if (((the_planet->getDustMass() * SUN_MASS_IN_EARTH_MASSES) > 0.0006 && (the_planet->getGasMass() * SUN_MASS_IN_EARTH_MASSES) > 0.0006 && !is_gas_planet(the_planet)) || (the_planet->getType() == tSubSubGasGiant && (the_planet->getGasMass() * SUN_MASS_IN_EARTH_MASSES) > 0.0006))
  {
    int core_size = (int)((50.0 * the_planet->getCoreRadius()) / the_planet->getRadius());
    
    if (core_size <= 49)
    {
      the_file << "<table border=0 cellspacing=0 cellpadding=0 bgcolor='#000000' background='" << url_path << "ref/Atmosphere.gif' align=right>";
      the_file << "<tr align=right valign=bottom background='" << url_path << "ref/Atmosphere.gif'>";
      the_file << "<td width=50 height=50 align=right valign=bottom bgcolor='#000000' background='" << url_path << "ref/Atmosphere.gif'>";
      the_file << "<img src='" << url_path << "ref/Core.gif' alt='' width=" << core_size << " height=" << core_size << ">";
      the_file << "</td></tr></table>";
      the_file << "\n";
    }
  }
  
  the_file << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << " Earth masses";
  if ((the_planet->getDustMass() * SUN_MASS_IN_EARTH_MASSES) > 0.0006 && (the_planet->getGasMass() * SUN_MASS_IN_EARTH_MASSES) > 0.0006)
  {
    the_file << " (" << toString((the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) / JUPITER_MASS) << " Jupiter masses)";
  }
  the_file << "<br>";
  
  if ((the_planet->getDustMass() * SUN_MASS_IN_EARTH_MASSES) > 0.0006 && (the_planet->getGasMass() * SUN_MASS_IN_EARTH_MASSES) > 0.0006)
  {
    the_file << toString(the_planet->getDustMass() * SUN_MASS_IN_EARTH_MASSES) << " Earth masses dust (" << toString((the_planet->getDustMass() * SUN_MASS_IN_EARTH_MASSES) / JUPITER_MASS) << " Jupiter masses)<br />";
    the_file << toString(the_planet->getGasMass() * SUN_MASS_IN_EARTH_MASSES) << " Earth masses gas (" << toString((the_planet->getGasMass() * SUN_MASS_IN_EARTH_MASSES) / JUPITER_MASS) << " Jupiter masses)<br />";
  }
  
  if (is_gas_planet(the_planet))
  {
    the_file << "Dust mass composition:<br />\n";
  }
  the_file << toString(the_planet->getImf() * 100.0) << "% ice<br>" << toString(the_planet->getRmf() * 100.0) << "% rock (" << toString(the_planet->getCmf() * 100.0) << "% carbon, " << toString((1.0 - the_planet->getCmf()) * 100.0) << "% silicates)<br>" << toString((1.0 - (the_planet->getImf() + the_planet->getRmf())) * 100.0) << "% iron";
  
  the_file << "</td></tr>\n";
  
  the_file << "<tr><th>Habitable Zone Composition (HZC)</th><td>" << toString(the_planet->getHzc()) << "</td><td></td></tr>\n";
  
  if (!is_gas_planet(the_planet))
  {
    long double celsius = (the_planet->getSurfTemp() - FREEZING_POINT_OF_WATER);
    
    the_file << "<tr><th>Surface gravity</th>";
    the_file << "<td>" << toString(the_planet->getSurfAccel()) << " cm/sec<sup>2</sup></td>";
    the_file << "<td>" << toString(the_planet->getSurfGrav()) << " Earth gees</td></tr>\n";
    
    the_file << "<tr><th>Surface pressure</th><td>" << toString(the_planet->getSurfPressure()) << " millibars";
    the_file << "</td><td>" << toString(the_planet->getSurfPressure() / EARTH_SURF_PRES_IN_MILLIBARS) << " Earth atmospheres</td></tr>\n";
    
    the_file << "<tr><th>Surface temperature</th>";
    the_file << "<td>" << toString(celsius) << "&deg; Celcius";
    the_file << "<br>" << toString(32.0 + (celsius * 1.8)) << "&deg; Fahrenheit</td>";
    the_file << "<td rowspan=2 valign=top>" << toString(difference(celsius, EARTH_AVERAGE_CELSIUS)) << "&deg; C Earth temperature";
    the_file << "<br>" << toString(difference(celsius, EARTH_AVERAGE_CELSIUS) * 1.8) << "&deg; F Earth temperature";
    
    the_file << "<br><br>" << toString(the_planet->getGreenhsRise()) << "&deg; C greenhouse effect";
    the_file << "<br>" << toString(the_planet->getGreenhsRise() * 1.8) << "&deg; F greenhouse effect";
    
    if (the_planet->getGreenhouseEffect() && the_planet->getSurfPressure() > 0.0)
    {
      the_file << " (GH)";
    }
    
    the_file << "</td></tr>\n";
    
    the_file << "<tr><th>Normal temperature range</th>";
    the_file << "<td><center><table>\n";
    if (fabs(the_planet->getHighTemp() - the_planet->getMaxTemp()) > 10.0 || fabs(the_planet->getLowTemp() - the_planet->getMinTemp()) > 10.0)
    {
      the_file << "\t<tr><th>Night</th><th></th><th>Day</th></tr>\n";
      the_file << "\t<tr><td>" << toString(the_planet->getLowTemp() - FREEZING_POINT_OF_WATER) << "&deg; C<br>" << toString(32.0 + (1.8 * (the_planet->getLowTemp() - FREEZING_POINT_OF_WATER))) << "&deg; F</td>";
      the_file << "<td></td>\n";
      the_file << "<td>" << toString(the_planet->getHighTemp() - FREEZING_POINT_OF_WATER) << "&deg; C<br>" << toString(32.0 + (1.8 * (the_planet->getHighTemp() - FREEZING_POINT_OF_WATER))) << "&deg; F</td>";
    }
    the_file << "\t<tr><th>Min</th><th></th><th>Max</th></tr>\n";
    the_file << "\t<tr><td>" << toString(the_planet->getMinTemp() - FREEZING_POINT_OF_WATER) << "&deg; C<br>" << toString(32.0 + (1.8 * (the_planet->getMinTemp() - FREEZING_POINT_OF_WATER))) << "&deg; F</td>";
    the_file << "<td> - </td>";
    the_file << "<td>" << toString(the_planet->getMaxTemp() - FREEZING_POINT_OF_WATER) << "&deg; C<br>" << toString(32.0 + (1.8 * (the_planet->getMaxTemp() - FREEZING_POINT_OF_WATER))) << "&deg; F</td>";
    the_file << "</table></center></td></tr>\n";
    
    long double vapor = water_vapor_pressure(the_planet);
    the_file << "<tr><th>Humidity</th>";
    if (vapor > 0.0)
    {
      long double dew = dew_point(vapor) - FREEZING_POINT_OF_WATER;
      stringstream humidity;
      humidity << setprecision(3) << calcRelHumidity(the_planet);
      the_file << "<td>" << humidity.str() << "% on average</td>";
      the_file << "<td>" << toString(dew) << "&deg; C average " << (dew < 0.0 ? "frost" : "dew") << " point";
      the_file << "<br>" << toString(32.0 + (dew * 1.8)) << "&deg; F average " << (dew < 0.0 ? "frost" : "dew") << " point</td></tr>\n";
    }
    else
    {
      the_file << "<td>No water vapor</td><td></td></tr>\n";
    }
    
    the_file << "<tr><th>Standard Primary Habitability (SPH)</th><td>" << toString(the_planet->getSph()) << "</td><td></td></tr>\n";
  }
  else
  {
    the_file << "<tr><th>Estimated Temperature</th><td>" << toString(the_planet->getEstimatedTemp()) << "&deg; K</td><td>" << toString(the_planet->getEstimatedTemp() - EARTH_AVERAGE_KELVIN) << "&deg; C Earth temperature</td></tr>";
  }
  
  the_file << "<tr><th>Average radius</th><td>" << toString(the_planet->getRadius()) << " Km</td><td>" << toString(convert_km_to_eu(the_planet->getRadius())) << " Earth radii";
  if (is_gas_planet(the_planet))
  {
    the_file << "<br />" << toString(the_planet->getRadius() / KM_JUPITER_RADIUS) << " Jupiter radii";
  }
  the_file << "</td></tr>\n";
  if (the_planet->getGasMass())
  {
    the_file << "<tr><th>Radius of Core</th><td>" << toString(the_planet->getCoreRadius()) << " km</td><td>" << toString(convert_km_to_eu(the_planet->getCoreRadius())) << " Earth radii</td></tr>";
  }
  the_file << "<tr><th>Oblateness</th><td>" << toString(the_planet->getOblateness()) << "</td><td><table><tr><th>Equatorial Radius</th><th>Polar Radius</th></tr><tr><td>" << toString(the_planet->getEquatrorialRadius()) << " Km<br />" << toString(convert_km_to_eu(the_planet->getEquatrorialRadius())) << " Earth radii<br />" << toString(the_planet->getEquatrorialRadius() / KM_JUPITER_RADIUS) << " Jupiter radii</td><td>" << toString(the_planet->getPolarRadius()) << " Km<br />" << toString(convert_km_to_eu(the_planet->getPolarRadius())) << " Earth radii<br />" << toString(the_planet->getPolarRadius() / KM_JUPITER_RADIUS) << " Jupiter radii</td></tr></table>";
  the_file << "</td></tr>\n";
  
  the_file << "<tr><th>Density</th>";
  the_file << "<td>" << toString(the_planet->getDensity()) << " grams/cc</td>";
  the_file << "<td>" << toString(the_planet->getDensity() / EARTH_DENSITY) << " Earth densities</td></tr>\n";
  
  the_file << "<tr><th>Escape Velocity</th><td>" << toString(the_planet->getEscVelocity() / CM_PER_KM) << " Km/sec</td>";
  the_file << "<td></td></tr>\n";
  
  the_file << "<tr><th>Molecular weight retained</th><td>" << toString(the_planet->getMolecWeight()) << " and above</td>";
  the_file << "<td>";
  
  list_molecules(the_file, the_planet->getMolecWeight());
  
  if (do_gases && the_planet->getNumGases() > 0)
  {
    the_file << "\n<table border=0 cellspacing=0 cellpadding=0>\n";
    for (int i = 0; i < the_planet->getNumGases(); i++)
    {
      int index = gases.count();
      bool poisonous = false;
      long double ipp;
      
      for (int n = 0; n < gases.count(); n++)
      {
	if (gases[n].getNum() == the_planet->getGas(i).getNum())
	{
	  index = n;
	  break;
	}
      }
      
      ipp = inspired_partial_pressure(the_planet, i);
      if (ipp < 0.0)
      {
	ipp = 0.0;
      }
      if (ipp > gases[index].getMaxIpp())
      {
	poisonous = true;
      }
      long double fraction = the_planet->getGas(i).getSurfPressure() / the_planet->getSurfPressure();
      // gases are sorted from most to least abundant; the check against 0 skips invalid (NaN) amounts
      if ((i < HTML_MIN_GASES_LISTED && fraction > 0.0) || fraction > 0.001 || poisonous)
      {
	the_file << "<tr><th align=left>" << gases[index].getName() << "&nbsp;</th>";
	the_file << "<td align=right>" << (100.0 * (the_planet->getGas(i).getSurfPressure() / the_planet->getSurfPressure())) << "%&nbsp;</td>";
	the_file << "<td align=right>" << the_planet->getGas(i).getSurfPressure() << " mb&nbsp;</td>";
	the_file << "<td align=right>(ipp:" << ipp << ")</td>";
	the_file << "<td align=right>&nbsp;" << (poisonous ? unbreathable_string(gases[index].getNum()) : "") << "</td></tr>\n";
      }
    }
    the_file << "</table>\n";
  }
  the_file << "</td></tr>\n";
  
  the_file << "<tr><th>Habitable Zone Atmosphere (HZA)</th><td>" << toString(the_planet->getHza()) << "</td><td></td></tr>\n";
  
  the_file << "<tr><th>Axial tilt</th><td>" << toString(the_planet->getAxialTilt()) << "&deg;</td>";
  the_file << "<td></td></tr>\n";
  
  if (has_rings(the_planet))
  {
    // The columns of the table are much wider than the picture, so this row has
    // two boxes of its own that look like cells, the first as big as the picture.
    the_file << "<tr><th>Rings</th><td colspan=2 style='border:0;padding:0'><div style='display:flex'>";
    the_file << "<div style='display:flex;flex:none;align-self:center;border:1px inset;margin-right:2px'>";
    html_planet_image(the_planet, 100, true, typeString, url_path, the_file);
    the_file << "</div><div style='flex:1;display:flex;align-items:center;border:1px inset;padding:0 2px'><div>" << ring_description(the_planet);
    if (!ring_parts(the_planet).empty())
    {
      the_file << ": " << ring_parts(the_planet);
    }
    the_file << "<br>From " << toString(the_planet->getRingInner()) << " to " << toString(the_planet->getRingOuter()) << " Km";
    the_file << "<br>From " << toString(the_planet->getRingInner() / the_planet->getEquatrorialRadius()) << " to " << toString(the_planet->getRingOuter() / the_planet->getEquatrorialRadius()) << " planet radii";
    the_file << "<br>Optical depth: " << ring_opacity(the_planet);
    if (rings_are_exaggerated(the_planet))
    {
      the_file << "<br>(the picture makes them easier to see than they really are)";
    }
    the_file << "</div></div></div></td></tr>\n";
  }
  
  if (has_noticeable_tides(the_planet))
  {
    the_file << "<tr><th>Tidal heating</th><td>" << toString(the_planet->getTidalHeat(), 3) << " watts/m<sup>2</sup></td>";
    the_file << "<td>" << tidal_heat_effect(the_planet) << "</td></tr>\n";
  }
  if (the_planet->getIceShell() > 0.0)
  {
    the_file << "<tr><th>Ocean under the ice</th><td>" << hidden_ocean_description(the_planet) << "</td><td></td></tr>\n";
  }
  
  the_file << "<tr><th>Planetary albedo</th><td>" << toString(the_planet->getAlbedo()) << "</td>";
  the_file << "<td></td></tr>\n";
  
  the_file << "<tr><th>Exospheric Temperature</th><td>" << toString(the_planet->getExosphericTemp()) << "&deg; K</td>";
  the_file << "<td>" << toString(the_planet->getExosphericTemp() - EARTH_EXOSPHERE_TEMP) << "&deg; C Earth temperature</td></tr>\n";
  
  the_file << "<tr><th>Length of year</th>";
  the_file << "<td>" << toString(the_planet->getOrbPeriod()) << " Earth days</td>";
  the_file << "<td>" << toString((the_planet->getOrbPeriod() * 24.0) / the_planet->getDay()) << " Local days";
  if (the_planet->getOrbPeriod() > DAYS_IN_A_YEAR)
  {
    the_file << "<br>" << toString(the_planet->getOrbPeriod() / DAYS_IN_A_YEAR) << " Earth years";
  }
  the_file << "</td></tr>\n";
  
  the_file << "<tr><th>Length of day</th><td>" << toString(the_planet->getDay()) << " hours</td>";
  the_file << "<td></td></tr>\n";
  
  if (!is_gas_planet(the_planet))
  {
    the_file << "<tr><th>Boiling point of water</th>";
    the_file << "<td>" << toString(the_planet->getBoilPoint() - FREEZING_POINT_OF_WATER) << "&deg; Celcius";
    the_file << "<br>" << toString(32.0 + ((the_planet->getBoilPoint() - FREEZING_POINT_OF_WATER) * 1.8)) << "&deg; Fahrenheit</td>";
    the_file << "<td></td></tr>\n";
    
    the_file << "<tr><th>Hydrosphere</th><td>" << toString(the_planet->getHydrosphere() * 100.0) << "%</td>";
    the_file << "<td></td></tr>\n";
    
    the_file << "<tr><th>Cloud cover</th><td>" << toString(the_planet->getCloudCover() * 100.0) << "%</td>";
    the_file << "<td></td></tr>\n";
    
    the_file << "<tr><th>Ice cover</th><td>" << toString(the_planet->getIceCover() * 100.0) << "%</td>";
    the_file << "<td></td></tr>\n";
  }
  
  long double esir = calcEsiHelper(convert_km_to_eu(the_planet->getRadius()), 1.0, 0.57);
  long double esid = calcEsiHelper(the_planet->getDensity() / EARTH_DENSITY, 1.0, 1.07);
  long double esiv = calcEsiHelper((the_planet->getEscVelocity() / CM_PER_KM) / 11.186, 1.0, 0.70);
  long double esit = calcEsiHelper(the_planet->getSurfTemp(), EARTH_AVERAGE_KELVIN, 5.58);
  
  the_file << "<tr><th>Earth Similarity Index (ESI)</th><td>" << toString(the_planet->getEsi()) << "</td><td><!--esir: " << toString(esir) << "<br />esid: " << toString(esid) << "<br />esiv: " << toString(esiv) << "<br />esit: " << toString(esit) << "--></td></tr>\n";
  
  the_file << "</table>\n\n</p>\n<br>\n\n";
}

void html_describe_system(planet* innermost_planet, bool do_gases, bool do_moons, string url_path, fstream& the_file)
{
  do_gases = (flags_arg_clone & fDoGases) != 0;
  planet *the_planet;
  int counter;
  const string letter = star_of(innermost_planet).getWidePair().letter;
  planet *moon;
  int moons;
  string typeString;
  const vector<belt> &belts = get_belts(innermost_planet);
  size_t next_belt = 0;
  
  if (innermost_planet == NULL)
  {
    return;	// html_thumbnails() already said that there are none
  }
  
  // Planets and moons each have a column for their icons, as narrow as the icons.
  const string icon_cell = "<td width=1 style='padding:0'>";
  the_file << "\n<table border=3 cellspacing=2 cellpadding=2 align=center bgcolor='" << BGTABLE << "' width='90%'>\n";
  the_file << "<tr><th colspan=8 bgcolor='" << BGHEADER << "' align=center>\n";
  the_file << "<font size='+2' color='" << TXHEADER << "'>Planetary Overview" << (letter.empty() ? "" : " of " + star_of(innermost_planet).getName()) << "</font></th></tr>\n\n";
  the_file << "<tr align=center>\n";
  the_file << "\t<th>Name</th><th colspan=4>Type</th><th>Dist.</th><th>Mass</th><th>Radius</th>\n";
  the_file << "</tr>\n";
  
  for (the_planet = innermost_planet, counter = 1; the_planet != NULL; the_planet = the_planet->next_planet, counter++)
  {
    for (; next_belt < belts.size() && belt_middle(belts[next_belt]) < the_planet->getA(); next_belt++)
    {
      html_belt_overview(belts[next_belt], url_path, the_file);
    }
    typeString = type_string(the_planet);
    
    the_file << "<tr align=right>\n\t<td nowrap><a href='#" << letter << counter << "'>" << the_planet->getDesignation() << "</a></td>\n\t" << icon_cell << "<img alt='" << typeString << "' src='" << url_path << "ref/" << image_type_string(the_planet) << ".gif' width=20 height=20 style='display:block'></td>\n\t<td colspan=3>" << typeString << "</td>\n\t<td>" << toString(the_planet->getA(), 4) << "  AU</td>\n\t<td>" << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES, 4) << " EM</td>\n\t<td>" << toString(convert_km_to_eu(the_planet->getRadius()), 4) << " ER";
    if (is_gas_planet(the_planet))
    {
      the_file << " (" << toString(the_planet->getRadius() / KM_JUPITER_RADIUS, 4) << " JR)";
    }
    the_file << "</td></tr>\n";
    
    if (do_moons)
    {
      for (moon = the_planet->first_moon, moons = 1; moon != NULL; moon = moon->next_planet, moons++)
      {
	typeString = type_string(moon);
	
	the_file << "<tr align=right>\n";
	the_file << "\t<td colspan=2></td>\n";
	the_file << "\t<td align=center width=1 nowrap><a href='#" << letter << counter << "." << moons << "'>" << moon->getDesignation() << "</a></td>\n";
	the_file << "\t" << icon_cell << "<img alt='" << typeString << "' src='" << url_path << "ref/" << image_type_string(moon) << ".gif' width=20 height=20 style='display:block'></td>\n";
	the_file << "\t<td>" << typeString << "</td>\n";
	the_file << "\t<td>" << toString(moon->getMoonA() * KM_PER_AU, 4) << " km</td>\n";
	the_file << "\t<td>" << toString(moon->getMass() * SUN_MASS_IN_EARTH_MASSES, 4) << " EM</td>\n";
	the_file << "\t<td>" << toString(convert_km_to_eu(moon->getRadius()), 4) << " ER";
	if (is_gas_planet(moon))
	{
	  the_file << " (" << toString(moon->getRadius() / KM_JUPITER_RADIUS, 4) << " JR)";
	}
	the_file << "</td>";
	the_file << "</tr>\n";
      }
    }
  }
  for (; next_belt < belts.size(); next_belt++)
  {
    html_belt_overview(belts[next_belt], url_path, the_file);
  }
  html_comet_overview(get_comets(innermost_planet), letter, url_path, the_file);
  the_file << "</table>\n<br clear=all>\n";
  
  // Tables for individual planets
  for (the_planet = innermost_planet, counter = 1; the_planet != NULL; the_planet = the_planet->next_planet, counter++)
  {
    html_decribe_planet(the_planet, counter, 0, do_gases, url_path, the_file);
    if (do_moons)
    {
      for (moon = the_planet->first_moon, moons = 1; moon != NULL; moon = moon->next_planet, moons++)
      {
	html_decribe_planet(moon, counter, moons, do_gases, url_path, the_file);
      }
    }
  }
  for (size_t i = 0; i < belts.size(); i++)
  {
    sun the_sun = star_of(innermost_planet);
    html_describe_belt(belts[i], the_sun, url_path, the_file);
  }
  sun the_sun = star_of(innermost_planet);
  html_describe_comets(get_comets(innermost_planet), the_sun, url_path, the_file);
}

void celestia_describe_system(planet* innermost_planet, string designation, string system_name, long int seed, long double inc, long double an, bool do_moons)
{
  planet *the_planet, *moon;
  sun the_sun = star_of(innermost_planet);
  long double min_r_ecosphere = habitable_zone_distance(the_sun, RECENT_VENUS, 1.0);
  long double max_r_ecosphere = habitable_zone_distance(the_sun, EARLY_MARS, 1.0);
  
  cout << "# Stargen - " << stargen_revision << "; seed=" << seed << endl;
  cout << "#" << endl;
  cout << "# " << designation << ", " << system_name << endl;
  cout << "#" << endl;
  cout << "# This file needs Celestia 1.7." << endl;
  cout << "#" << endl;
  cout << "# Stellar mass: " << toString(the_sun.getMass()) << " solar masses" << endl;
  cout << "# Stellar luminosity: " << toString(the_sun.getLuminosity()) << endl;
  cout << "# Stellar temperature: " << toString(the_sun.getEffTemp()) << " Kelvin" << endl;
  if (the_sun.hasMetallicity())
  {
    cout << "# Metallicity: " << metallicity_string(the_sun) << endl;
  }
  cout << "# Age: " << toString(the_sun.getAge() / 1.0E9) << " billion years (" << toString((the_sun.getLife() - the_sun.getAge()) / 1.0E9) << " billion left on main sequence)" << endl;
  if (the_sun.getWidePair().known)
  {
    cout << "# " << pair_description(the_sun.getWidePair()) << endl;
    cout << "# Farthest stable orbit: " << toString(the_sun.getWidePair().stable_limit) << " AU" << endl;
  }
  cout << "# Habitable ecosphere: " << toString(min_r_ecosphere) << " AU to " << toString(max_r_ecosphere) << " AU" << endl;
  for (the_planet = innermost_planet; the_planet != NULL; the_planet = the_planet->next_planet)
  {
    if (has_rings(the_planet))
    {
      cout << "# Copy the stargen-rings files from StarGen's celestia folder to Celestia's textures/medres folder. Rings are solid discs without them." << endl;
      break;
    }
  }
  if (is_in_star_file(the_sun))
  {
    cout << "# Copy stargen-stars.stc from StarGen's celestia/extras folder to Celestia's extras folder. Celestia doesn't have this star without it." << endl;
  }
  if (innermost_planet == NULL)
  {
    cout << "# " << why_no_planets(the_sun) << endl;
  }
  cout << endl;
  
  designation = celestia_star_name(the_sun, designation);
  for (the_planet = innermost_planet; the_planet != NULL; the_planet = the_planet->next_planet)
  {
    celestia_describe_world(the_planet, designation, system_name, seed, inc, an, the_sun, NULL);
    if (do_moons)
    {
      for (moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
      {
	celestia_describe_world(moon, designation, system_name, seed, inc, an, the_sun, the_planet);
      }
    }
  }
  celestia_describe_belts(innermost_planet, designation);
  celestia_describe_comets(innermost_planet, designation);
}

/*------------------------------------------------------------------------*/
/* Celestia works out a world's temperature from its star's light, its    */
/* albedo and its emissivity: T^4 = Teq^4 / Emissivity. An emissivity     */
/* below 1 therefore stands for greenhouse warming. (Before May 2025 the  */
/* warming was added on instead, as TempDiscrepancy, which Celestia no    */
/* longer reads.)                                                         */
/*                                                                        */
/* getGreenhsRise() isn't used here, because StarGen moves a world's      */
/* Earth-like distance with its mass, and Celestia doesn't.               */
/*------------------------------------------------------------------------*/
void display_emissivity(planet* the_planet, sun& the_sun)
{
  // Gas planets have no surface temperature
  if (is_gas_planet(the_planet) || the_planet->getSurfTemp() <= 0.0 || the_planet->getAlbedo() >= 1.0)
  {
    return;
  }
  
  long double luminosity = the_sun.getIsCircumbinary() ? the_sun.getCombinedLuminosity() : the_sun.getLuminosity();
  long double equilibrium_temp = SUN_EQUILIBRIUM_TEMP_AT_1_AU * pow1_4(luminosity * (1.0 - the_planet->getAlbedo())) / sqrt(the_planet->getA());
  
  if (the_planet->getSurfTemp() - equilibrium_temp > CELESTIA_MIN_WARMING)
  {
    cout << "    Emissivity " << toString(pow(equilibrium_temp / the_planet->getSurfTemp(), 4.0)) << " # Mean surface temperature: " << toString(the_planet->getSurfTemp()) << " K" << endl;
  }
}

// What Celestia calls this world. Its label and orbit get their colors from this, and it can hide each kind.
static string celestia_class(planet *the_planet, bool is_moon)
{
  if (is_moon)
  {
    return "moon";
  }
  switch (get_body_class(the_planet))
  {
    case bcAsteroid:
      return "asteroid";
    case bcDwarfPlanet:
      return "dwarfplanet";
    default:
      return "planet";
  }
}

/*------------------------------------------------------------------------*/
/* Celestia uses BondAlbedo for temperatures and GeomAlbedo for the       */
/* brightness from far away. The last one is only stored so far. It was   */
/* called Reflectivity from March 2021 to June 2026, and is SphAlbedo in  */
/* newer builds. Each build ignores the name that it doesn't know.        */
/*------------------------------------------------------------------------*/
static void display_albedos(planet *the_planet)
{
  world_albedos albedos = get_albedos(the_planet);
  cout << "    BondAlbedo " << toString(albedos.bond) << endl;
  cout << "    GeomAlbedo " << toString(albedos.geometric) << endl;
  cout << "    SphAlbedo " << toString(albedos.spherical) << endl;
  cout << "    Reflectivity " << toString(albedos.spherical) << " # The same, for Celestia builds before June 2026" << endl;
}

// A line of the table of facts, which Celestia skips
static void celestia_comment(string label, string value, string unit = "")
{
  stringstream ss;
  ss << "    #   " << left << setw(35) << (label + ":");
  if (unit.empty())
  {
    ss << value;
  }
  else
  {
    ss << setw(24) << value << " " << unit;
  }
  cout << ss.str() << endl;
}

// A setting inside a block, with the values lined up
static void celestia_value(string name, string value)
{
  stringstream ss;
  ss << "        " << left << setw(18) << name << value;
  cout << ss.str() << endl;
}

static void celestia_frame(string name, string center)
{
  cout << "    " << name << " {" << endl;
  cout << "        MeanEquator {" << endl;
  cout << "            Center \"" << center << "\"" << endl;
  cout << "        }" << endl;
  cout << "    }" << endl;
}

static void display_rings(planet *the_planet)
{
  if (!has_rings(the_planet))
  {
    return;
  }
  cout << "    # " << ring_description(the_planet);
  if (!ring_parts(the_planet).empty())
  {
    cout << ": " << ring_parts(the_planet);
  }
  cout << endl;
  cout << "    # Optical depth: " << ring_opacity(the_planet);
  if (rings_are_exaggerated(the_planet))
  {
    cout << " (the texture makes them easier to see than they really are)";
  }
  cout << endl;
  cout << "    Rings {" << endl;
  cout << "        Inner " << toString(the_planet->getRingInner()) << endl;
  cout << "        Outer " << toString(the_planet->getRingOuter()) << endl;
  cout << "        Texture \"" << ring_texture(the_planet) << "\"" << endl;
  cout << "    }" << endl;
}

void celestia_describe_world(planet *the_planet, string designation, string system_name, long int seed, long double inc, long double an, sun& the_sun, planet *host_planet)
{
  bool is_moon = host_planet != NULL;
  long double local_inc;
  stringstream ss;
  string parent;
  
  // Celestia may come with this world already. Without "Replace", there would be two worlds with the
  // same name, and the moons of this one would go to the other.
  string replace = the_sun.hasDesignation() ? "Replace " : "";
  
  parent = designation;
  if (is_moon)
  {
    parent += "/" + celestia_name(host_planet, the_sun);
  }
  
  cout << replace << "\"" << celestia_name(the_planet, the_sun) << "\" \"" << parent << "\" {" << endl;
  cout << "    Class \"" << celestia_class(the_planet, is_moon) << "\"" << endl;
  cout << "    Radius<km> " << toString(the_planet->getEquatrorialRadius()) << endl;
  switch (the_planet->getType())
  {
    case tSubSubGasGiant:
    case tSubGasGiant:
    case tGasGiant:
      cout << "    Oblateness " << toString(the_planet->getOblateness()) << endl;
      break;
    default:
      break;
  }
  cout << "    Mass<mE> " << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << endl;
  display_albedos(the_planet);
  display_emissivity(the_planet, the_sun);
  
  if (is_gas_planet(the_planet) && the_planet->getType() != tBrownDwarf)
  {
    long double ts = TEMPERATURE_SATURN + 1.0;
    long double tu = TEMPERATURE_URANUS + 1.0;
    long double tn = TEMPERATURE_NEPTUNE + 1.0;
    
    if (the_planet->getEstimatedTemp() < tn) // Neptune est temp = 48.1
    {
      cout << "    Texture \"tgasgiant.*\"" << endl;
      cout << "    Color [ 0.37 0.5 0.87 ]" << endl;
      cout << "    BlendTexture true" << endl;
    }
    else if (the_planet->getEstimatedTemp() < tu) // Uranus est temp = 60.3
    {
      cout << "    Texture \"tgasgiant.*\"" << endl;
      assignTemperatureColors(the_planet, tu, 0.58, 0.69, 0.74, tn, 0.37, 0.5, 0.87);
    }
    else if (the_planet->getEstimatedTemp() < ts)  // Saturn est temp = 85.5
    {
      cout << "    Texture \"tgasgiant.*\"" << endl;
      assignTemperatureColors(the_planet, ts, 0.91, 0.87, 0.76, tu, 0.58, 0.69, 0.74);
    }
    else if (the_planet->getEstimatedTemp() < TEMPERATURE_CLASS_II)
    {
      cout << "    Texture \"exo-class1.*\"" << endl;
      assignTemperatureColors(the_planet, TEMPERATURE_CLASS_II, 1, 1, 1, ts, 0.91, 0.87, 0.76);
    }
    else if (the_planet->getEstimatedTemp() < TEMPERATURE_SULFUR_GIANT)
    {
      cout << "    Texture \"exo-class2.*\"" << endl;
    }
    else if (the_planet->getEstimatedTemp() < TEMPERATURE_CLASS_III)
    {
      cout << "    Texture \"venus.jpg\"" << endl;
    }
    else if (the_planet->getEstimatedTemp() < TEMPERATURE_CLASS_IV)
    {
      cout << "    Texture \"exo-class3.*\"" << endl;
    }
    else if (the_planet->getEstimatedTemp() < TEMPERATURE_CLASS_V)
    {
      cout << "    Texture \"exo-class4.*\"" << endl;
      cout << "    NightTexture \"exo-class4night.*\"" << endl;
    }
    else if (the_planet->getEstimatedTemp() < TEMPERATURE_CARBON_GIANT)
    {
      cout << "    Texture \"exo-class5.*\"" << endl;
      cout << "    NightTexture \"exo-class5night.*\"" << endl;
    }
    else
    {
      cout << "    Texture \"exo-class4night.*\"" << endl;
      cout << "    NightTexture \"exo-class4night.*\"" << endl;
      cout << "    Color [ 0 0 0 ]" << endl;
      cout << "    BlendTexture true" << endl;
    }
  }
  else if (the_planet->getType() == tIce)
  {
    int ranItex = random_number(1.5, 5.5);
    cout << "    Texture \"tice" << ranItex << ".*\"" << endl;
    cout << "    SpecularColor [ 0.1 0.1 0.13 ]" << endl;
    cout << "    SpecularPower 25.0" << endl;
    cout << "    BumpMap \"tice" << ranItex << "-bump.*\"" << endl;
    cout << "    BumpHeight 1.5" << endl;
    cout << "    Color [ 1.0 0.9 0.75 ]" << endl;
  }
  else if (the_planet->getType() == tWater)
  {
    int ranWtex = random_number(1.5, 5.5);
    cout << "    Texture \"twater" << ranWtex << ".*\"" << endl;
    cout << "    SpecularColor [ 0.5 0.5 0.55 ]" << endl;
    cout << "    SpecularPower 25.0" << endl;
    cout << "    Color [ 0.75 0.75 1.0 ]" << endl;
  }
  else if (the_planet->getType() == tCarbon || the_planet->getType() == tIron || the_planet->getType() == tOil || the_planet->getType() == tRock)
  {
    int ranRtex = random_number(1.5, 5.5);
    cout << "    Texture \"trock" << ranRtex << ".*\"" << endl;
    cout << "    BumpMap \"trock" << ranRtex << "-bump.*\"" << endl;
    cout << "    BumpHeight 1.5" << endl;
    
    if (the_planet->getType() != tOil)
    {
      assignDistanceColors(the_planet, 0.52, 0.47, 0.42);
    }
  }
  else if (the_planet->getType() == t1Face)
  {
    int ran1tex = random_number(1.5, 5.5);
    cout << "    Texture \"t1face" << ran1tex << ".*\"" << endl;
    cout << "    SpecularTexture \"t1face" << ran1tex << "-spec.*\"" << endl;
    cout << "    SpecularColor [ 0.1 0.1 0.13 ]" << endl;
    cout << "    SpecularPower 25.0" << endl;
    cout << "    BumpMap \"t1face" << ran1tex << "-bump.*\"" << endl;
    cout << "    BumpHeight 1.5" << endl;
    cout << "    Color [ 0.52 0.47 0.42 ]" << endl;
  }
  else if (the_planet->getType() == tVenusian)
  {
    int ranVtex = random_number(1.5, 5.5);
    cout << "    Texture \"tvenus" << ranVtex << ".*\"" << endl;
    cout << "    BumpMap \"tvenus" << ranVtex << "-bump.*\"" << endl;
    cout << "    BumpHeight 1.5" << endl;
  }
  else if (the_planet->getType() == tMartian)
  {
    int ranMtex = random_number(1.5, 5.5);
    cout << "    Texture \"tmars" << ranMtex << ".*\"" << endl;
    cout << "    BumpMap \"tmars" << ranMtex << "-bump.*\"" << endl;
    cout << "    BumpHeight 1.5" << endl;
    
    assignDistanceColors(the_planet, 1, 0.75, 0.7);
  }
  else if (the_planet->getType() == tTerrestrial)
  {
    int ranEtex = random_number(1.5, 5.5);
    cout << "    Texture \"tearth" << ranEtex << ".*\"" << endl;
    cout << "    SpecularTexture \"tearth" << ranEtex << "-spec.*\"" << endl;
    cout << "    SpecularColor [ 0.8 0.8 0.85 ]" << endl;
    cout << "    SpecularPower 25.0" << endl;
    cout << "    BumpMap \"tearth" << ranEtex << "-bump.*\"" << endl;
    cout << "    BumpHeight 1.5" << endl;
    cout << "    Color [ 0.9 0.9 0.95 ]" << endl;
  }
  else if (the_planet->getType() == tAsteroids)
  {
    int ranAtex = random_number(1.5, 3.5);
    cout << "    Texture \"tasteroid.*\"" << endl;
    if (the_planet->getRadius() < (round_threshold(the_planet->getDensity()) * (2.0 / 3.0)))
    {
      cout << "    Mesh \"asteroid.cms\"" << endl;
    }
    else
    {
      cout << "    BumpMap \"tasteroid-bump.*\"" << endl;
      cout << "    BumpHeight 1.5" << endl;
    }
    if (ranAtex == 1)
    {
      cout << "    Color [ 0.52 0.46 0.43 ]" << endl;
    }
    else if (ranAtex == 2)
    {
      cout << "    Color [ 0.37 0.37 0.37 ]" << endl;
    }
    else
    {
      cout << "    Color [ 0.7 0.7 0.7 ]" << endl;
    }
    cout << "    BlendTexture true" << endl;
  }
  else
  {
    cout << "    Texture \"" << texture_name(the_planet->getType()) << "\"" << endl;
  }
  
  cout << endl;
  
  bool gas_planet = is_gas_planet(the_planet);
  celestia_comment("HZD", toString(the_planet->getHzd()));
  celestia_comment("HZC", toString(the_planet->getHzc()));
  celestia_comment("HZA", toString(the_planet->getHza()));
  celestia_comment("SPH", toString(the_planet->getSph()));
  celestia_comment("ESI", toString(the_planet->getEsi()));
  celestia_comment("Density", toString(the_planet->getDensity()), "grams/cc");
  celestia_comment("Escape Velocity", toString(the_planet->getEscVelocity() / CM_PER_KM), "Km/sec");
  celestia_comment("Surface acceleration", toString(the_planet->getSurfAccel()), "cm/sec2");
  celestia_comment("Surface gravity", toString(the_planet->getSurfGrav()), "Earth gees");
  celestia_comment("Surface temperature", toString(the_planet->getSurfTemp() - FREEZING_POINT_OF_WATER), "degrees Celsius");
  if (!gas_planet)
  {
    celestia_comment("Hydrosphere percentage", toString(the_planet->getHydrosphere() * 100.0));
    celestia_comment("Ice cover percentage", toString(the_planet->getIceCover() * 100.0));
    celestia_comment("Cloud cover percentage", toString(the_planet->getCloudCover() * 100.0));
  }
  if (has_noticeable_tides(the_planet))
  {
    celestia_comment("Tidal heating", toString(the_planet->getTidalHeat(), 3), "watts/m2, " + tidal_heat_effect(the_planet));
  }
  if (the_planet->getIceShell() > 0.0)
  {
    celestia_comment("Ocean under the ice", hidden_ocean_description(the_planet));
  }
  celestia_comment("Estimated temperature", toString(the_planet->getEstimatedTemp() - FREEZING_POINT_OF_WATER), "degrees Celsius");
  celestia_comment("Estimated terrestrial temperature", toString(the_planet->getEstimatedTerrTemp() - FREEZING_POINT_OF_WATER), "degrees Celsius");
  if (the_planet->getGreenhsRise() > 0.1)
  {
    celestia_comment("Greenhouse amount", toString(the_planet->getGreenhsRise()), "degrees Celsius");
  }
  if (!gas_planet)
  {
    celestia_comment("Boiling point of water", toString(the_planet->getBoilPoint() - FREEZING_POINT_OF_WATER), "degrees Celsius");
  }
  celestia_comment("Surface pressure", toString(the_planet->getSurfPressure() / EARTH_SURF_PRES_IN_MILLIBARS), (the_planet->getGreenhouseEffect() && the_planet->getSurfPressure() > 0.0) ? "Earth atmospheres, GREENHOUSE EFFECT" : "Earth atmospheres");
  celestia_comment("Molecular weight retained", toString(the_planet->getMolecWeight()), "and above");
  
  if (the_planet->getNumGases() > 0)
  {
    for (int i = 0; i < the_planet->getNumGases(); i++)
    {
      int index = gases.count();
      bool poisonous = false;
      long double ipp;
      
      for (int n = 0; n < gases.count(); n++)
      {
	if (gases[n].getNum() == the_planet->getGas(i).getNum())
	{
	  index = n;
	  break;
	}
      }
      
      ipp = inspired_partial_pressure(the_planet, i);
      if (ipp < 0.0 )
      {
	ipp = 0.0;
      }
      if (ipp > gases[index].getMaxIpp())
      {
	poisonous = true;
      }
      
      if ((the_planet->getGas(i).getSurfPressure() / the_planet->getSurfPressure()) > CELESTIA_MIN_GAS_FRACTION || poisonous)
      {
	cout << "    #           " << gases[index].getName() << ": " << toString((the_planet->getGas(i).getSurfPressure() / the_planet->getSurfPressure()) * 100.0) << "% " << toString(the_planet->getGas(i).getSurfPressure()) << " mb (ipp: " << toString(ipp) << ")";
	if (poisonous)
	{
	  cout << " " << unbreathable_string(gases[index].getNum());
	}
	cout << endl;
      }
    }
  }
  
  cout << endl;
  
  switch (the_planet->getType())
  {
    case t1Face:
      cout << "    HazeColor [ 1 1 1 ]" << endl;
      cout << "    HazeDensity 0.3" << endl;
      break;
    case tIce:
      cout << "    HazeColor [ 0.2 0.5 1 ]" << endl;
      cout << "    HazeDensity 1" << endl;
      break;
    case tMartian:
      cout << "    HazeColor [ 1 1 1 ]" << endl;
      cout << "    HazeDensity 0.45" << endl;
      break;
    case tTerrestrial:
      cout << "    HazeColor [ 1 1 1 ]" << endl;
      cout << "    HazeDensity 0.3" << endl;
      break;
    case tWater:
      cout << "    HazeColor [ 1 1 1 ]" << endl;
      cout << "    HazeDensity 0.3" << endl;
      break;
    case tOil:
    case tVenusian:
      cout << "    HazeColor [ 0.5 0.35 0.2 ]" << endl;
      cout << "    HazeDensity 0.35" << endl;
      break;
    case tSubSubGasGiant:
    case tSubGasGiant:
      cout << "    HazeColor [ 0.5 0.8 1.0 ]" << endl;
      cout << "    HazeDensity 0.2" << endl;
      break;
    case tGasGiant:
      cout << "    HazeColor [ 0.4 0.45 0.5 ]" << endl;
      cout << "    HazeDensity 0.3" << endl;
      break;
    case tBrownDwarf:
      cout << "    HazeColor [ 0.5 0.45 0.45 ]" << endl;
      cout << "    HazeDensity 0.3" << endl;
      break;
  }
  display_atmosphere(the_planet);
  display_rings(the_planet);
  celestia_frame("OrbitFrame", parent);
  cout << "    EllipticalOrbit {" << endl;
  if (!is_moon)
  {
    celestia_value("Period<y>", toString(the_planet->getOrbPeriod() / DAYS_IN_A_JULIAN_YEAR));
    celestia_value("SemiMajorAxis<AU>", toString(the_planet->getA()));
    celestia_value("Eccentricity", toString(the_planet->getE()));
  }
  else
  {
    celestia_value("Period<d>", toString(the_planet->getOrbPeriod()));
    celestia_value("SemiMajorAxis<km>", toString(the_planet->getMoonA() * KM_PER_AU));
    celestia_value("Eccentricity", toString(the_planet->getMoonE()));
  }
  local_inc = the_planet->getInclination();
  celestia_value("Inclination", toString(local_inc));
  celestia_value("AscendingNode", toString(the_planet->getAscendingNode()));
  celestia_value("LongOfPericenter", toString(the_planet->getLongitudeOfPericenter()));
  celestia_value("MeanLongitude", toString(the_planet->getMeanLongitude()));
  cout << "    }" << endl;
  
  celestia_frame("BodyFrame", parent);
  cout << "    UniformRotation {" << endl;
  if (the_planet->getResonantPeriod())
  {
    if (!is_moon)
    {
      cout << "        # Planet's rotation is in a resonant spin lock with the star" << endl;
      cout << "        # Spin resonance factor = " << (1.0 - the_planet->getE()) << " / " << (1.0 + the_planet->getE()) << " = " << getSpinResonanceFactor(the_planet->getE()) << endl;
    }
    else
    {
      cout << "        # Moon's rotation is in a resonant spin lock with the planet" << endl;
      cout << "        # Spin resonance factor = " << (1.0 - the_planet->getMoonE()) << " / " << (1.0 + the_planet->getMoonE()) << " = " << getSpinResonanceFactor(the_planet->getMoonE()) << endl;
    }
  }
  
  if ((int)the_planet->getDay() == (int)(the_planet->getOrbPeriod() * 24.0) && !the_planet->getResonantPeriod())
  {
    if (!is_moon)
    {
      cout << "        # Planet is tidally locked with one face to star." << endl;
    }
    else
    {
      cout << "        # Moon is tidally locked with one face to planet." << endl;
    }
    celestia_value("Inclination", toString(local_inc));
  }
  else
  {
    celestia_value("Period<h>", toString(the_planet->getDay()));
    celestia_value("Inclination", toString(local_inc + the_planet->getAxialTilt()));
  }
  celestia_value("AscendingNode", toString(the_planet->getAscendingNode()));
  celestia_value("MeridianAngle", toString(the_planet->getMeanLongitude()));
  cout << "    }" << endl;
  cout << "}" << endl;
  cout << endl;
}

/*
void moongen_describe_system(planet* innermost_planet, string designation, string system_name, long int seed)
{
  planet *the_planet, *moon;
  sun the_sun = star_of(innermost_planet);
  long tmp;
  int num_moons = 0;
  int num_planets = 0;
  int counter;
  long double mass = 0;
  long double total_moon_mass = 0;
  
  cout << "#! /bin/sh -x" << endl;
  cout << "# Stargen - " << stargen_revision << "; seed=" << seed << endl;
  cout << "#" << endl;
  cout << "# Script to generate moons for some planets in the system " << designation << " (" << system_name << ")" << endl;
  cout << "#" << endl;
  
  for (the_planet = innermost_planet, counter = 1; the_planet != NULL; the_planet = the_planet->next_planet, counter++)
  {
    mass = the_planet->getMass();
    total_moon_mass = 0;
    for (moon = the_planet->first_moon; moon != NULL; moon = moon->next_planet)
    {
      total_moon_mass += moon->getMass();
    }
    
    tmp = the_planet->getMinorMoons();
    
    num_moons += tmp;
    if (tmp > 0)
    {
      num_planets++;
      cout << "moon_orbits -a " << toString(the_planet->getA()) << " -m " << toString(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES) << " -R " << toString(the_planet->getRadius()) << " -M " << toString(the_sun.getMass()) << " -n p" << counter << " -N " << tmp << " -U " << toString(total_moon_mass * SUN_MASS_IN_EARTH_MASSES) << " -s " << (seed + (counter * 1000)) << " -S " << designation << endl;
    }
  }
}
*/
void lprint(fstream& the_file, bool& first, string text)
{
  if (first)
  {
    first = false;
  }
  else
  {
    the_file << ", ";
  }
  the_file << text;
}

string image_type_string(planet* the_planet)
{
  string typeString;
  stringstream ss;
  if (is_gas_planet(the_planet) && the_planet->getType() != tBrownDwarf)
  {
    ss << cloud_type_string(the_planet) << " Gas";
    typeString = ss.str();
  }
  else
  {
    typeString = type_string(the_planet);
  }
  return remove_spaces(typeString);
}

string printSpinResonanceFactor(long double eccentricity)
{
  long double top = 1.0 - eccentricity;
  long double bottom = 1.0 + eccentricity;
  long double fraction = top / bottom;
  if (fraction <= AVE(1.0/10.0, 1.0/9.0))
  {
    return "10:1";
  }
  else if (fraction <= AVE(1.0/9.0, 1.0/8.0))
  {
    return "9:1";
  }
  else if (fraction <= AVE(1.0/8.0, 1.0/7.0))
  {
    return "8:1";
  }
  else if (fraction <= AVE(1.0/7.0, 1.0/6.0))
  {
    return "7:1";
  }
  else if (fraction <= AVE(1.0/6.0, 1.0/5.0))
  {
    return "6:1";
  }
  else if (fraction <= AVE(1.0/5.0, 2.0/9.0))
  {
    return "5:1";
  }
  else if (fraction <= AVE(2.0/9.0, 1.0/4.0))
  {
    return "9:2";
  }
  else if (fraction <= AVE(1.0/4.0, 2.0/7.0))
  {
    return "4:1";
  }
  else if (fraction <= AVE(2.0/7.0, 3.0/10.0))
  {
    return "7:2";
  }
  else if (fraction <= AVE(3.0/10.0, 1.0/3.0))
  {
    return "10:3";
  }
  else if (fraction <= AVE(1.0/3.0, 3.0/8.0))
  {
    return "3:1";
  }
  else if (fraction <= AVE(3.0/8.0, 2.0/5.0))
  {
    return "8:3";
  }
  else if (fraction <= AVE(2.0/5.0, 3.0/7.0))
  {
    return "5:2";
  }
  else if (fraction <= AVE(3.0/7.0, 4.0/9.0))
  {
    return "7:3";
  }
  else if (fraction <= AVE(4.0/9.0, 1.0/2.0))
  {
    return "9:4";
  }
  else if (fraction <= AVE(1.0/2.0, 5.0/9.0))
  {
    return "2:1";
  }
  else if (fraction <= AVE(5.0/9.0, 4.0/7.0))
  {
    return "9:5";
  }
  else if (fraction <= AVE(4.0/7.0, 3.0/5.0))
  {
    return "7:4";
  }
  else if (fraction <= AVE(3.0/5.0, 5.0/8.0))
  {
    return "5:3";
  }
  else if (fraction <= AVE(5.0/8.0, 2.0/3.0))
  {
    return "8:5";
  }
  else if (fraction <= AVE(2.0/3.0, 7.0/10.0))
  {
    return "3:2";
  }
  else if (fraction <= AVE(7.0/10.0, 5.0/7.0))
  {
    return "10:7";
  }
  else if (fraction <= AVE(5.0/7.0, 3.0/4.0))
  {
    return "7:5";
  }
  else if (fraction <= AVE(3.0/4.0, 7.0/9.0))
  {
    return "4:3";
  }
  else if (fraction <= AVE(7.0/9.0, 4.0/5.0))
  {
    return "9:7";
  }
  else if (fraction <= AVE(4.0/5.0, 5.0/6.0))
  {
    return "5:4";
  }
  else if (fraction <= AVE(5.0/6.0, 6.0/7.0))
  {
    return "6:5";
  }
  else if (fraction <= AVE(6.0/7.0, 7.0/8.0))
  {
    return "7:6";
  }
  else if (fraction <= AVE(7.0/8.0, 8.0/9.0))
  {
    return "8:7";
  }
  else if (fraction <= AVE(8.0/9.0, 9.0/10.0))
  {
    return "9:8";
  }
  else
  {
    return "10:9";
  }
}

void mol_print(fstream& the_file, bool& first, int &count, int max, long double min_weight, string molecule, long double weight)
{
  if (weight >= min_weight)
  {
    count++;
    if (count > max)
    {
      the_file << "...";
    }
    else
    {
      lprint(the_file, first, molecule);
    }
  }
}

string texture_name(planet_type type)
{
  string typeString = "Unknown";
  switch (type)
  {
    case tUnknown:
      typeString = "tunknown.*";
      break;
    case tIron:
    case tCarbon:
    case tOil:
    case tRock:
      typeString = "trock.*";
      break;
    case tVenusian:
      typeString = "tvenus.*";
      break;
    case tTerrestrial:
      typeString = "tearth.*";
      break;
    case tSubSubGasGiant:
      typeString = "tsubsubgasgiant.*";
      break;
    case tSubGasGiant:
      typeString = "tsubgasgiant.*";
      break;
    case tGasGiant:
      typeString = "tgasgiant.*";
      break;
    case tMartian:
      typeString = "tmars.*";
      break;
    case tWater:
      typeString = "twater.*";
      break;
    case tIce:
      typeString = "tice.*";
      break;
    case tAsteroids:
      typeString = "tasteroid.*";
      break;
    case t1Face:
      typeString = "t1face.*";
      break;
    case tBrownDwarf:
      typeString = "browndwarf.*";
      break;
  }
  return typeString;
}

// Four significant digits are plenty, since Celestia's own settings have three to five.
static string atmosphere_number(long double number)
{
  stringstream ss;
  // less than this can't be seen, and Celestia can't read numbers that are too small for a float
  ss << setprecision(4) << (fabs(number) < 1.0E-12 ? 0.0L : number);
  return ss.str();
}

static void display_colors(string name, const long double (&colors)[3])
{
  cout << "        " << name << " [ " << atmosphere_number(colors[0]) << " " << atmosphere_number(colors[1]) << " " << atmosphere_number(colors[2]) << " ]" << endl;
}

/*------------------------------------------------------------------------*/
/* Writes the Atmosphere block for Celestia 1.7. The scale heights are in */
/* km and the coefficients are per km. See celestia_atmosphere.cpp.       */
/*------------------------------------------------------------------------*/
void display_atmosphere(planet* the_planet)
{
  celestia_atmosphere air = get_celestia_atmosphere(the_planet);
  if (!air.exists)
  {
    if (the_planet->getType() == tIce)
    {
      random_number(1.5, 5.5); // the number display_clouds() uses, so that seeds keep their textures
    }
    return;
  }
  
  if (air.from_gases)
  {
    cout << "    # Worked out from this world's gases, with haze like " << air.based_on << "'s" << endl;
  }
  else
  {
    cout << "    # Like the atmosphere of " << air.based_on << endl;
  }
  cout << "    Atmosphere {" << endl;
  cout << "        Height " << atmosphere_number(air.height) << endl;
  display_colors("Rayleigh", air.rayleigh);
  if (air.rayleigh_scale_height > 0.0)
  {
    cout << "        RayleighScaleHeight " << atmosphere_number(air.rayleigh_scale_height) << endl;
  }
  if (air.mie > 0.0)
  {
    cout << "        Mie " << atmosphere_number(air.mie) << endl;
    cout << "        MieHGAnisotropy " << atmosphere_number(air.mie_anisotropy) << endl;
  }
  cout << "        MieScaleHeight " << atmosphere_number(air.mie_scale_height) << endl;
  if (air.absorption[0] > 0.0 || air.absorption[1] > 0.0 || air.absorption[2] > 0.0)
  {
    display_colors("Absorption", air.absorption);
  }
  if (!is_gas_planet(the_planet))
  {
    display_clouds(the_planet, air);
  }
  cout << "    }" << endl;
}

void display_clouds(planet* the_planet, const celestia_atmosphere& air)
{
  int ranCtex = random_number(1.5,5.5);
  if (air.has_opaque_haze)
  {
    // Celestia's cloud map for Titan's haze, which hides any clouds below it. The speed is that of
    // Titan's fastest winds, 120 m/s (Bird et al. 2005, Nature 438, 800).
    cout << "        CloudHeight " << atmosphere_number(air.cloud_height) << endl;
    cout << "        CloudSpeed 200" << endl;
    cout << "        CloudMap \"titan-clouds.*\"" << endl;
    return;
  }
  if (the_planet->getCloudCover() > 0.25)
  {
    cout << "        CloudHeight " << atmosphere_number(air.cloud_height) << endl;
    if (air.cloud_shadow_depth > 0.0)
    {
      cout << "        CloudShadowDepth " << atmosphere_number(air.cloud_shadow_depth) << endl;
    }
    if (the_planet->getDay() > (14.0 * 24.0))
    {
      cout << "        CloudSpeed 300" << endl;
    }
    else if (the_planet->getDay() > (4.0 * 24.0))
    {
      cout << "        CloudSpeed 130" << endl;
    }
    else
    {
      cout << "        CloudSpeed 65" << endl;
    }
  }
  
  if (the_planet->getCloudCover() > 0.75)
  {
    cout << "        CloudMap \"t100-clouds" << ranCtex << ".*\"" << endl;
  }
  else if (the_planet->getCloudCover() > 0.25)
  {
    cout << "        CloudMap \"t50-clouds" << ranCtex << ".*\"" << endl;
  }
}

// Worlds get lighter farther from their star
void distance_color(planet *the_planet, long double rgb[3])
{
  for (int i = 0; i < 3; i++)
  {
    rgb[i] = rgb[i] + ((1.0 - rgb[i]) * (the_planet->getA() / (50.0 * the_sun_clone.getREcosphere(the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES))));
    if (rgb[i] < 0.0)
    {
      rgb[i] = 0.0;
    }
    else if (rgb[i] > 1.0)
    {
      rgb[i] = 1.0;
    }
  }
}

void assignDistanceColors(planet* the_planet, long double r0, long double g0, long double b0)
{
  long double rgb[3] = {r0, g0, b0};
  distance_color(the_planet, rgb);
  cout << "    Color [ " << toString(rgb[0]) << " " << toString(rgb[1]) << " " << toString(rgb[2]) << " ]" << endl;
  cout << "    BlendTexture true" << endl;
}

// The color of a gas planet that is too cold for Celestia's class II texture, between those of Neptune,
// Uranus, Saturn and white. False for warmer ones, which have no color of their own.
bool gas_planet_color(planet *the_planet, long double rgb[3])
{
  static const struct
  {
    long double temperature;
    long double rgb[3];
  } steps[] =
  {
    {TEMPERATURE_NEPTUNE + 1.0, {0.37, 0.5, 0.87}},
    {TEMPERATURE_URANUS + 1.0, {0.58, 0.69, 0.74}},
    {TEMPERATURE_SATURN + 1.0, {0.91, 0.87, 0.76}},
    {TEMPERATURE_CLASS_II, {1, 1, 1}}
  };
  const long double temperature = max(the_planet->getEstimatedTemp(), steps[0].temperature);
  for (int i = 1; i < 4; i++)
  {
    if (temperature < steps[i].temperature)
    {
      const long double share = (temperature - steps[i].temperature) / (steps[i - 1].temperature - steps[i].temperature);
      for (int j = 0; j < 3; j++)
      {
	rgb[j] = steps[i].rgb[j] + ((steps[i - 1].rgb[j] - steps[i].rgb[j]) * share);
      }
      return true;
    }
  }
  return false;
}

void assignTemperatureColors(planet* the_planet, long double t0, long double r0, long double g0, long double b0, long double t1, long double r1, long double g1, long double b1)
{
  long double r, g, b, te;
  
  te = the_planet->getEstimatedTemp();
  // modify color proportional to temperature
  r = r0 + ((r1 - r0) * ((te - t0) / (t1 - t0)));
  g = g0 + ((g1 - g0) * ((te - t0) / (t1 - t0)));
  b = b0 + ((b1 - b0) * ((te - t0) / (t1 - t0)));
  
  cout << "    Color [ " << toString(r) << " " << toString(g) << " " << toString(b) << " ]" << endl;
  cout << "    BlendTexture true" << endl;
}