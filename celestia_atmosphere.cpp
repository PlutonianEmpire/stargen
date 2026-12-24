/*------------------------------------------------------------------------*/
/* Atmosphere settings for the Celestia output.                           */
/*                                                                        */
/* Without a list of gases (see -g), a world gets the atmosphere that     */
/* Celestia ships for the most similar world of the Solar System. With a  */
/* list of gases, it is worked out from the world's own conditions:       */
/*  - Rayleigh scattering, absorption by gases and scale heights are      */
/*    calculated.                                                         */
/*  - Haze and dust (Mie) can't be calculated from a list of gases. They  */
/*    are taken from the most similar world, with the same amount of haze */
/*    per amount of air, but never more haze than that world has.         */
/*                                                                        */
/* Sources:                                                               */
/*  [1] CelestiaContent, data/solarsys.ssc, commit b361bb6 (2026-12-23)   */
/*  [2] Bucholtz 1995, Applied Optics 34, 2765 (scattering by air)        */
/*  [3] Allen, Astrophysical Quantities, p. 92, as tabulated by the NASA  */
/*      PDS Atmospheres Node (refractive indices and depolarization)      */
/*  [4] NIST CCCBDB, release 22 (polarizabilities of molecules)           */
/*  [5] Gould & Bucko 2016, arXiv:1604.02751 (polarizabilities of atoms)  */
/*  [6] Robinson & Catling 2014, Nature Geoscience 7, 12, arXiv:1312.6859 */
/*      (tropopauses are near 0.1 bar)                                    */
/*  [7] Lodders & Fegley 2002, Icarus 155, 393 (carbon in gas giants)     */
/*  [8] CL2_fpp.abs from the TUV model 5.2, NCAR/ACOM (chlorine)          */
/*  [9] Fray & Schmitt 2009, Planetary and Space Science 57, 2053         */
/*      (methane ice)                                                     */
/*  [10] Doose et al. 2016, Icarus 270, 355 (Titan's haze)                */
/*  [11] Tomasko et al. 2008, Planetary and Space Science 56, 669         */
/*      (Titan's haze)                                                    */
/*------------------------------------------------------------------------*/
#include "celestia_atmosphere.h"
#include <cmath>
#include <vector>
#include "const.h"
#include "elements.h"
#include "enviro.h"

using namespace std;

// Thinner atmospheres than this can't be seen. Triton's, the thinnest that
// Celestia shows with nearly real values, has 0.014 millibars.
static const long double MIN_VISIBLE_PRESSURE = 0.001; // millibars

static const long double DEFAULT_CLOUD_HEIGHT = 7.0; // km, the same as Earth

static const long double TROPOPAUSE_PRESSURE = 100.0; // millibars [6]

struct reference_world
{
  const char *name;
  // conditions at the bottom of the atmosphere
  long double pressure;		// millibars
  long double temperature;	// Kelvin
  // Celestia's own settings [1]
  long double height;
  long double rayleigh[3];
  long double rayleigh_scale_height;
  long double mie;
  long double mie_anisotropy;
  long double mie_scale_height;
  long double absorption[3];
  long double cloud_height;
  long double cloud_shadow_depth;
  // the part of the settings above that comes from haze or dust instead of gas, besides Mie
  long double haze_color[3];		// part of rayleigh
  long double haze_absorption[3];	// part of absorption
};

static const reference_world venus = {"Venus", 92000, 737, 200, {0.45296, 1.07549, 2.69291}, 0, 0.5, 0.6, 11.4, {0, 0, 0}, 65, 0, {0, 0, 0}, {0, 0, 0}};
static const reference_world earth = {"Earth", 1013.25, 288.15, 100, {0.004847, 0.01149, 0.02870}, 8.5, 0.01, 0.76, 1.2, {0.00407, 0.00254, 0.00001}, 7, 1, {0, 0, 0}, {0, 0, 0}};
// Celestia picked Mars's Rayleigh colors by hand to look like its dust. The gas alone would give
// 0.00011, 0.00025 and 0.00063, so the rest is dust.
static const reference_world mars = {"Mars", 6.36, 210, 80, {0.005, 0.0038, 0.0025}, 0, 0.0012, 0.673, 8, {0, 0, 0}, 20, 0, {0.00489, 0.00355, 0.00187}, {0, 0, 0}};
// Celestia draws Titan's thick orange haze as a cloud map at 250 km, and its scale height of 36 km is
// for the gas only. The haze above the cloud map thins out more slowly, with a scale height of 45 to
// 65 km [10], so it is 50 here. This gives the blue layer that Titan has above the orange one.
static const reference_world titan = {"Titan", 1467, 93.7, 1000, {0.02180, 0.05159, 0.12872}, 0, 0, 0, 50, {0.00751, 0.00087, 0.00001}, 250, 0, {0, 0, 0}, {0, 0, 0}};
static const long double TITAN_GAS_SCALE_HEIGHT = 20.7; // km, at the surface
// Titan's haze has an optical depth of about 8 in green light [11], and 1 is enough to look opaque.
static const long double MIN_OPAQUE_HAZE = 1.0 / 8.0;
// Worlds with no cloud height here get DEFAULT_CLOUD_HEIGHT.
static const reference_world triton = {"Triton", 0.014, 38, 100, {0.0000052, 0.0000124, 0.0000309}, 16, 0.000003, 0.6, 11, {0, 0, 0}, 0, 0, {0, 0, 0}, {0, 0, 0}};
// A gas planet has no surface, so its atmosphere starts at the top of its main cloud or haze layer.
// StarGen leaves out a gas planet's internal heat, so these are the temperatures it gives these
// planets, and the pressures that give Celestia's amount of Rayleigh scattering at them.
static const reference_world jupiter = {"Jupiter", 440, 110, 170, {0.00107, 0.00254, 0.00639}, 0, 0.001, 0.6, 17.5, {0.00024, 0.00003, 0}, 0, 0, {0, 0, 0}, {0, 0, 0}};
static const reference_world saturn = {"Saturn", 155, 82, 340, {0.00053, 0.00126, 0.00318}, 0, 0.001, 0.6, 34, {0.00027, 0.00003, 0}, 0, 0, {0, 0, 0}, {0, 0, 0}};
static const reference_world uranus = {"Uranus", 850, 64, 240, {0.00346, 0.00822, 0.02067}, 0, 0.0025, 0, 24, {0.0017, 0.0019, 0.0025}, 0, 0, {0, 0, 0}, {0.0017, 0.0019, 0.0025}};
static const reference_world neptune = {"Neptune", 720, 51, 180, {0.00349, 0.00830, 0.02086}, 0, 0.0044, 0, 18, {0.0029, 0.0033, 0.0044}, 0, 0, {0, 0, 0}, {0.0029, 0.0033, 0.0044}};

struct gas_optics
{
  int num;
  long double weight;		// of a molecule; 0 means the atomic weight in the table of gases
  long double refractivity;	// (n - 1) * 1,000,000 at 0 C and 1 atmosphere
  long double king_factor;	// correction for molecules that aren't round: (6 + 3d) / (6 - 7d)
  long double heat_capacity;	// at constant pressure, in units of the gas constant
  long double absorption[3];	// red, green, blue, per km at 0 C and 1 atmosphere of this gas
};

#define AN_CO	-1 // carbon monoxide isn't in StarGen's table of gases

// Refractivities are from [3], or from polarizabilities in [4] (F2, O3, ethanol) and [5] (single
// atoms): 168.8 for each cubic Angstrom, 25.02 for each atomic unit.
static const gas_optics optics[] =
{
  {AN_H,	2.016,	138.4,	1.034,	3.5,	{0, 0, 0}},
  {AN_HE,	0,	35.0,	1.0,	2.5,	{0, 0, 0}},
  {AN_N,	28.013,	297.0,	1.051,	3.5,	{0, 0, 0}},
  // Earth's absorption in [1], which is mostly from ozone, as if it were all from oxygen. This
  // assumes that oxygen makes ozone in the same proportion as it does on Earth.
  {AN_O,	31.998,	272.0,	1.096,	3.5,	{0.0205, 0.0128, 0.00005}},
  {AN_F,	37.997,	195.8,	1.0,	3.5,	{0, 0, 0}},
  {AN_NE,	0,	66.8,	1.0,	2.5,	{0, 0, 0}},
  {AN_CL,	70.906,	773.0,	1.0,	3.5,	{0, 0, 14500}}, // [8], 5.4e-21 cm2 at 0.44 microns
  {AN_AR,	0,	281.0,	1.0,	2.5,	{0, 0, 0}},
  {AN_KR,	0,	420.0,	1.0,	2.5,	{0, 0, 0}},
  {AN_XE,	0,	681.0,	1.0,	2.5,	{0, 0, 0}},
  {AN_NH3,	0,	375.0,	1.0,	4.3,	{0, 0, 0}},
  {AN_H2O,	0,	254.0,	1.0,	4.0,	{0, 0, 0}},
  {AN_CO2,	0,	449.8,	1.168,	4.5,	{0, 0, 0}},
  {AN_CO,	28.010,	334.0,	1.0,	3.5,	{0, 0, 0}},
  {AN_O3,	0,	520.0,	1.0,	4.7,	{3900, 8900, 35}}, // Earth's in [1], for 0.3 parts per million
  // Titan's absorption in [1], for 1.4% methane. Jupiter's and Saturn's give the same.
  {AN_CH4,	0,	441.0,	1.0,	4.3,	{0.127, 0.0147, 0.0002}},
  {AN_CH3CH2OH,	0,	863.0,	1.0,	7.8,	{0, 0, 0}},
  {6,		0,	293.0,	1.0,	2.5,	{0, 0, 0}}, // carbon
  {11,		0,	4078.0,	1.0,	2.5,	{0, 0, 0}}, // sodium
  {12,		0,	1786.0,	1.0,	2.5,	{0, 0, 0}}, // magnesium
  {13,		0,	1439.0,	1.0,	2.5,	{0, 0, 0}}, // aluminum
  {14,		0,	926.0,	1.0,	2.5,	{0, 0, 0}}, // silicon
  {AN_P,	0,	620.0,	1.0,	2.5,	{0, 0, 0}},
  {16,		0,	488.0,	1.0,	2.5,	{0, 0, 0}}, // sulfur
  {19,		0,	7256.0,	1.0,	2.5,	{0, 0, 0}}, // potassium
  {20,		0,	4003.0,	1.0,	2.5,	{0, 0, 0}}, // calcium
  {24,		0,	1962.0,	1.0,	2.5,	{0, 0, 0}}, // chromium
  {25,		0,	1671.0,	1.0,	2.5,	{0, 0, 0}}, // manganese
  {26,		0,	1511.0,	1.0,	2.5,	{0, 0, 0}}, // iron
  {28,		0,	1211.0,	1.0,	2.5,	{0, 0, 0}}, // nickel
};

// the average of (refractivity squared * King factor) for dry air, from the table above
static const long double AIR_SCATTERING = 90203.0;

// for the few gases that aren't in the table above: scatters like air
static const gas_optics other_gas = {0, 0, 295.0, 1.0, 2.5, {0, 0, 0}};

static const gas_optics &get_optics(int num)
{
  for (const gas_optics &entry : optics)
  {
    if (entry.num == num)
    {
      return entry;
    }
  }
  return other_gas;
}

// Everything the calculation needs to know about a mixture of gases.
struct gas_mixture
{
  long double total;
  long double weight;
  long double scattering;	// compared with air
  long double heat_capacity;
  long double absorption[3];
};

// The highest pressure that methane gas can have over methane ice, in millibars [9].
static long double methane_saturation(long double temp)
{
  return 1000.0 * exp(10.51 - (1110.0 / temp) - (4341.0 / pow2(temp)) + (1.035e5 / pow(temp, 3.0L)) - (7.910e5 / pow(temp, 4.0L)));
}

// The pressure is that at the bottom of the visible part of the atmosphere, in millibars.
static gas_mixture mix_gases(planet *the_planet, long double pressure)
{
  gas_mixture mix = {0, 0, 0, 0, {0, 0, 0}};
  bool gas_planet = is_gas_planet(the_planet);
  long double temp = the_planet->getEstimatedTemp();
  
  for (int i = 0; i < the_planet->getNumGases(); i++)
  {
    long double amount = the_planet->getGas(i).getSurfPressure();
    int num = the_planet->getGas(i).getNum();
    int index = 0;
    if (!(amount > 0.0)) // also skips invalid (NaN) amounts
    {
      continue;
    }
    while (index < gases.count() && gases[index].getNum() != num)
    {
      index++;
    }
    if (index == gases.count())
    {
      continue;
    }
    if (gas_planet)
    {
      if (num == 6)
      {
	// Carbon is in methane if it is cool, and in carbon monoxide if it is hot [7].
	num = temp < 1000.0 ? AN_CH4 : AN_CO;
      }
      if (num == AN_CH4)
      {
	// Where it is as cold as on Uranus and Neptune, most of it has frozen into clouds further down.
	amount = min(amount, the_planet->getSurfPressure() * (methane_saturation(temp) / pressure));
      }
      else if (num != AN_CO && gases[index].getBoil() > temp)
      {
	continue; // it has condensed below the visible part of the atmosphere
      }
    }
    
    const gas_optics &entry = get_optics(num);
    long double weight = entry.weight;
    if (weight == 0.0)
    {
      weight = num == AN_CH4 ? 16.043 : gases[index].getWeight();
    }
    mix.total += amount;
    mix.weight += amount * weight;
    mix.scattering += amount * pow2(entry.refractivity) * entry.king_factor / AIR_SCATTERING;
    mix.heat_capacity += amount * entry.heat_capacity;
    for (int c = 0; c < 3; c++)
    {
      mix.absorption[c] += amount * entry.absorption[c];
    }
  }
  
  if (mix.total > 0.0)
  {
    mix.weight /= mix.total;
    mix.scattering /= mix.total;
    mix.heat_capacity /= mix.total;
    for (int c = 0; c < 3; c++)
    {
      mix.absorption[c] /= mix.total;
    }
  }
  return mix;
}

// Finds which of two worlds a value is closer to, on a logarithmic scale.
static bool is_closer_to_first(long double value, long double first, long double second)
{
  return fabs(log(value / first)) < fabs(log(value / second));
}

// Finds the most similar world of the Solar System that has an atmosphere in Celestia.
static const reference_world *find_reference_world(planet *the_planet)
{
  long double pressure = the_planet->getSurfPressure();
  long double mass = the_planet->getMass() * SUN_MASS_IN_EARTH_MASSES;
  
  switch (the_planet->getType())
  {
    case tGasGiant:
      return is_closer_to_first(mass, 95.16, 317.8) ? &saturn : &jupiter;
    case tSubGasGiant:
    case tSubSubGasGiant:
      return is_closer_to_first(mass, 14.54, 17.15) ? &uranus : &neptune;
    default:
      break;
  }
  
  if (!(pressure >= MIN_VISIBLE_PRESSURE))
  {
    return NULL;
  }
  
  switch (the_planet->getType())
  {
    case tTerrestrial:
    case tWater:
      return &earth;
    case tMartian:
      return &mars;
    case tVenusian:
      return &venus;
    case tOil:
      return &titan;
    case tIce:
      // icy worlds can have anything from almost no air to more than Earth has
      if (is_closer_to_first(pressure, triton.pressure, titan.pressure))
      {
	return &triton;
      }
      return is_closer_to_first(the_planet->getSurfTemp(), titan.temperature, earth.temperature) ? &titan : &earth;
    case t1Face:
      if (is_closer_to_first(pressure, mars.pressure, earth.pressure))
      {
	return &mars;
      }
      return is_closer_to_first(pressure, earth.pressure, venus.pressure) ? &earth : &venus;
    default:
      return NULL;
  }
}

// Gives the height of the tropopause, and the density scale height below it, both in km. The
// temperature drops with height as in a rising parcel of gas, until it reaches that of the
// stratosphere. The rate is 0.8 of that of a dry gas, which is typical for worlds with weather [6].
static void calculate_heights(long double pressure, long double temp, long double stratosphere_temp, long double accel, const gas_mixture &mix, long double &tropopause, long double &scale_height)
{
  long double gas_constant = MOLAR_GAS_CONST / mix.weight; // J / (kg K)
  tropopause = 0.0;
  scale_height = gas_constant * temp / accel / 1000.0;
  if (pressure <= TROPOPAUSE_PRESSURE * 1.05)
  {
    return; // too thin for a troposphere
  }
  long double exponent = 0.8 / mix.heat_capacity;
  long double top_temp = max(stratosphere_temp, temp * pow(TROPOPAUSE_PRESSURE / pressure, exponent));
  top_temp = min(top_temp, temp);
  long double bend_pressure = pressure * pow(top_temp / temp, 1.0L / exponent);
  tropopause = gas_constant * (((temp - top_temp) / exponent) + (top_temp * log(bend_pressure / TROPOPAUSE_PRESSURE))) / accel / 1000.0;
  long double density_drop = (pressure / TROPOPAUSE_PRESSURE) * (top_temp / temp);
  if (density_drop > 1.0 && tropopause > 0.0)
  {
    scale_height = tropopause / log(density_drop);
  }
}

celestia_atmosphere get_celestia_atmosphere(planet *the_planet)
{
  celestia_atmosphere air = {};
  const reference_world *match = find_reference_world(the_planet);
  if (match == NULL)
  {
    return air;
  }
  
  air.exists = true;
  air.based_on = match->name;
  air.height = match->height;
  air.rayleigh_scale_height = match->rayleigh_scale_height;
  air.mie = match->mie;
  air.mie_anisotropy = match->mie_anisotropy;
  air.mie_scale_height = match->mie_scale_height;
  air.cloud_height = match->cloud_height > 0.0 ? match->cloud_height : DEFAULT_CLOUD_HEIGHT;
  air.cloud_shadow_depth = match->cloud_shadow_depth;
  air.has_opaque_haze = match == &titan;
  for (int c = 0; c < 3; c++)
  {
    air.rayleigh[c] = match->rayleigh[c];
    air.absorption[c] = match->absorption[c];
  }
  
  bool gas_planet = is_gas_planet(the_planet);
  long double temp = gas_planet ? the_planet->getEstimatedTemp() : the_planet->getSurfTemp();
  long double pressure = gas_planet ? match->pressure : the_planet->getSurfPressure();
  gas_mixture mix = mix_gases(the_planet, pressure);
  long double accel = the_planet->getSurfAccel() / CM_PER_METER;
  if (!(mix.total > 0.0 && temp > 0.0 && accel > 0.0))
  {
    return air;
  }
  
  long double scale_height, tropopause;
  // The estimated temperature is what an airless Earth at that distance would have, plus Earth's
  // greenhouse effect. The top of an atmosphere is colder than the former by the fourth root of 2.
  long double stratosphere_temp = the_planet->getEstimatedTemp() * (EARTH_EFFECTIVE_TEMP / EARTH_AVERAGE_KELVIN) / pow(2.0, 0.25);
  calculate_heights(pressure, temp, gas_planet ? temp : stratosphere_temp, accel, mix, tropopause, scale_height);
  
  long double match_scale_height = max(match->rayleigh_scale_height, match->mie_scale_height);
  long double stretch = scale_height / match_scale_height;
  // densities compared with that of the matched world, and of a gas at 0 C and 1 atmosphere
  long double haze = min(1.0L, (pressure / temp) / (match->pressure / match->temperature));
  long double amagats = (pressure / EARTH_SURF_PRES_IN_MILLIBARS) * (FREEZING_POINT_OF_WATER / temp);
  long double air_density = (pressure / earth.pressure) * (earth.temperature / temp);
  
  air.from_gases = true;
  air.height = 10.0 * scale_height; // as Celestia does for most worlds
  air.rayleigh_scale_height = scale_height;
  air.mie = match->mie * haze;
  air.mie_scale_height = match->mie_scale_height * stretch;
  for (int c = 0; c < 3; c++)
  {
    // Earth's coefficients are those of air [2]
    air.rayleigh[c] = (earth.rayleigh[c] * air_density * mix.scattering) + (match->haze_color[c] * haze);
    air.absorption[c] = (mix.absorption[c] * amagats) + (match->haze_absorption[c] * haze);
  }
  if (match == &venus && tropopause > 0.0)
  {
    air.cloud_height = tropopause; // where the tops of Venus's clouds are
  }
  else if (match == &titan && haze >= MIN_OPAQUE_HAZE)
  {
    // The haze is far above the troposphere, so it depends on the scale height without one. With less
    // haze, the level where it becomes opaque is lower.
    stretch = MOLAR_GAS_CONST * temp / (mix.weight * accel) / 1000.0 / TITAN_GAS_SCALE_HEIGHT;
    air.mie_scale_height = match->mie_scale_height * stretch;
    air.rayleigh_scale_height = air.mie_scale_height;
    air.height = match->height * stretch;
    air.cloud_height = (match->cloud_height * stretch) + (air.mie_scale_height * log(haze));
  }
  else if (match == &mars)
  {
    air.cloud_height *= stretch;
  }
  else
  {
    air.has_opaque_haze = false;
    air.cloud_height = earth.cloud_height * (scale_height / earth.rayleigh_scale_height);
  }
  return air;
}
