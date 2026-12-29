/*------------------------------------------------------------------------*/
/* Atmosphere settings for the Celestia output.                           */
/*                                                                        */
/* Without a list of gases (see -g), a world gets the atmosphere of the   */
/* most similar world of the Solar System. With a list of gases, it gets  */
/* one for its own conditions. Both are worked out in the same way:       */
/*  - Rayleigh scattering, absorption by gases and scale heights are      */
/*    calculated.                                                         */
/*  - Haze and dust can't be calculated from a list of gases. They are    */
/*    from measurements of the most similar world, with the same amount   */
/*    of haze per amount of air, but never more haze than that world has. */
/*                                                                        */
/* Sources:                                                               */
/*  [1] NASA planetary fact sheets, nssdc.gsfc.nasa.gov/planetary         */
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
/*  [12] Karkoschka 1994, Icarus 111, 174 (methane's absorption)          */
/*  [13] Bird & Riordan 1984, SERI/TR-215-2436 (ozone's absorption)       */
/*  [14] Wilquet et al. 2012, Icarus 217, 875 (Venus's upper haze)        */
/*  [15] Ignatiev et al. 2009, J. Geophys. Res. 114,                      */
/*      doi:10.1029/2008JE003320 (Venus's cloud tops)                     */
/*  [16] Kinne 2019, Tellus B 71, 1623639 (Earth's haze)                  */
/*  [17] Chen-Chen et al. 2019, Icarus 319, 43 and 330, 16 (Mars's dust)  */
/*  [18] Schneegans et al. 2024, Computer Graphics Forum 43, e15010       */
/*      (colors of Mars's dust)                                           */
/*  [19] Fulchignoni et al. 2005, Nature 438, 785 (Titan's surface)       */
/*  [20] Niemann et al. 2010, J. Geophys. Res. 115, E12006 (Titan's gases) */
/*  [21] Bird et al. 2005, Nature 438, 800 (Titan's winds)                */
/*  [22] Gao & Ohno 2024, arXiv:2411.12031 (Triton)                       */
/*  [23] Zhang et al. 2013, Icarus 226, 159 (Jupiter's haze)              */
/*  [24] Dahl et al. 2021, arXiv:2012.06740 (Jupiter's cloud tops)        */
/*  [25] Sanz-Requena et al. 2019, arXiv:1905.11301 (Saturn's haze)       */
/*  [26] Irwin et al. 2022, J. Geophys. Res. Planets 127, e07189,         */
/*      arXiv:2201.04516 (haze of Uranus and Neptune)                     */
/*  [27] Joseph, Wiscombe & Weinman 1976, J. Atmos. Sci. 33, 2452         */
/*      (light that haze scatters nearly straight on)                     */
/*  [28] Titos et al. 2021, Atmos. Chem. Phys. 21, 13031 (haze in humid   */
/*      air)                                                              */
/*------------------------------------------------------------------------*/
#include "celestia_atmosphere.h"
#include <cmath>
#include <vector>
#include "const.h"
#include "elements.h"
#include "enviro.h"

using namespace std;

// Red, green and blue are 0.68, 0.55 and 0.44 microns for scattering. For absorption, which can
// change quickly with wavelength, they are the averages from 0.6 to 0.7, 0.5 to 0.6 and 0.4 to 0.5.
// This is the scattering per km by air at 15 C and 1 atmosphere, from the formula in [2].
static const long double AIR_RAYLEIGH[3] = {0.00485, 0.01148, 0.02873};
static const long double AIR_PRESSURE = 1013.25;	// millibars
static const long double AIR_TEMPERATURE = 288.15;	// Kelvin

// Thinner atmospheres than this can't be seen. Triton's has 0.016 millibars.
static const long double MIN_VISIBLE_PRESSURE = 0.001; // millibars

static const long double TROPOPAUSE_PRESSURE = 100.0; // millibars [6]

struct gas_share
{
  int num;
  long double share;
};

struct reference_world
{
  const char *name;
  // Conditions at the bottom of the visible atmosphere: the surface, or the main clouds or haze of a
  // gas planet, but not deeper than 1 bar, because that is where the radius of a gas planet is measured.
  long double pressure;		// millibars
  long double temperature;	// Kelvin
  long double estimated_temp;	// Kelvin, as StarGen estimates it from the distance to the sun
  long double gravity;		// m/s2
  vector<gas_share> air;
  // haze or dust above that level
  long double haze_depth[3];	// vertical optical depth in red, green and blue
  long double haze_albedo[3];	// part of the light it hits that it scatters instead of absorbing
  long double haze_anisotropy;
  long double haze_scale_height;	// km, 0 if it is the same as that of the gas
  long double cloud_height;	// km
  long double cloud_shadow_depth;
};

// Haze: [14] saw it dim light by 0.0013 to 0.0055 per km at 80 km. This is 0.0035, continued down to the
// surface. Clouds: [15]. The anisotropy is calculated for droplets of sulfuric acid of 1 micron.
static const reference_world venus = {"Venus", 92000, 737, 260, 8.87, {{AN_CO2, 0.965}, {AN_N, 0.035}}, {50, 50, 50}, {1, 1, 1}, 0.7, 0, 74, 0};
// Haze: [16], where 82% of it is below 3 km. That gives a scale height of about 2.1 km.
static const reference_world earth = {"Earth", 1013.25, 288.15, 288, 9.81, {{AN_N, 0.7808}, {AN_O, 0.2095}, {AN_AR, 0.0093}, {AN_CO2, 0.0004}}, {0.12, 0.12, 0.12}, {0.94, 0.94, 0.94}, 0.7, 2.1, 7, 1};
// Dust: between storms it has an optical depth of 0.4 to 0.75 [17]. The albedos are from [18]. The height
// of the clouds is a guess.
static const reference_world mars = {"Mars", 6.36, 214, 237, 3.73, {{AN_CO2, 0.951}, {AN_N, 0.0259}, {AN_AR, 0.0194}, {AN_O, 0.0016}}, {0.5, 0.5, 0.5}, {0.96, 0.83, 0.69}, 0.67, 0, 25, 0};
// Celestia has a cloud map for Titan's thick orange haze. Seen from the side, red light stops
// getting through the haze at a height of about 270 km, calculated from the optical depths in [11] and a
// scale height of 50 km. The haze's scale height is 45 to 65 km [10]. Above that is a thin blue layer. The
// air is from [19] and [20].
static const reference_world titan = {"Titan", 1467, 93.65, 93, 1.352, {{AN_N, 0.985}, {AN_CH4, 0.015}}, {0, 0, 0}, {1, 1, 1}, 0, 50, 270, 0};
// Titan's haze has an optical depth of about 8 in green light [11], and 1 is enough to look opaque.
static const long double MIN_OPAQUE_HAZE = 1.0 / 8.0;
// Air and haze: [22]
static const reference_world triton = {"Triton", 0.016, 38, 43, 0.779, {{AN_N, 1}}, {0.002, 0.003, 0.0047}, {0.99, 0.99, 0.99}, 0.6, 11, 7, 0};
// Clouds: [24]. The temperature is between those at 0.1 and 1 bar in [1]. Haze: [23]. The anisotropies of
// the haze on Jupiter and Saturn are guesses.
static const reference_world jupiter = {"Jupiter", 220, 115, 110, 25.92, {{AN_H, 0.895}, {AN_HE, 0.102}, {AN_CH4, 0.003}}, {0.03, 0.03, 0.03}, {1, 1, 1}, 0.6, 0, 7, 0};
// Its haze is thick up to about 0.1 bar. The thin haze above that is from [25].
static const reference_world saturn = {"Saturn", 100, 84, 82, 11.19, {{AN_H, 0.963}, {AN_HE, 0.0325}, {AN_CH4, 0.0045}}, {0.02, 0.02, 0.02}, {1, 1, 1}, 0.6, 0, 7, 0};
// Haze: "Aerosol-3" in [26], and "Aerosol-4" too on Neptune, both measured at 0.8 microns. The other values
// are calculated for particles of their sizes and refractive indices.
static const reference_world uranus = {"Uranus", 1000, 76, 64, 9.01, {{AN_H, 0.825}, {AN_HE, 0.152}, {AN_CH4, 0.023}}, {0.052, 0.10, 0.21}, {0.95, 0.99, 0.98}, 0.28, 0, 7, 0};
static const reference_world neptune = {"Neptune", 1000, 72, 51, 11.27, {{AN_H, 0.80}, {AN_HE, 0.19}, {AN_CH4, 0.015}}, {0.084, 0.106, 0.186}, {0.74, 0.91, 0.88}, 0.4, 0, 7, 0};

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
  // This is the absorption by ozone [13]. Oxygen makes ozone, and this assumes that it makes as much for
  // each amount of oxygen as on Earth, which has 0.3 cm of ozone at 0 C and 1 atmosphere.
  {AN_O,	31.998,	272.0,	1.096,	3.5,	{0.0128, 0.0152, 0.0012}},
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
  {AN_O3,	0,	520.0,	1.0,	4.7,	{7120, 8460, 690}}, // [13]
  {AN_CH4,	0,	441.0,	1.0,	4.3,	{0.091, 0.0164, 0.0028}}, // [12]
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

// Gives the average part of a gas planet's visible atmosphere that is methane. It gets colder with height,
// so more and more methane freezes. Above the coldest level it stays the same.
static long double average_methane(long double amount, long double pressure, long double temp, long double stratosphere_temp)
{
  const int STEPS = 100;
  const long double TEMP_EXPONENT = 0.8 / 3.5; // see density_scale_height(), for hydrogen
  long double sum = 0.0;
  for (int i = 0; i < STEPS; i++)
  {
    // each step has the same amount of gas
    long double part = 1.0 - ((i + 0.5) / STEPS);
    long double level_temp = min(temp, max(stratosphere_temp, temp * pow(part, TEMP_EXPONENT)));
    amount = min(amount, vapor_pressure(AN_CH4, level_temp) / (pressure * part));
    sum += amount;
  }
  return sum / STEPS;
}

// The pressure is that at the bottom of the visible part of the atmosphere, in millibars.
static gas_mixture mix_gases(const vector<gas_share> &air, bool gas_planet, long double pressure, long double temp, long double stratosphere_temp)
{
  gas_mixture mix = {0, 0, 0, 0, {0, 0, 0}};
  
  for (const gas_share &part : air)
  {
    long double amount = part.share;
    int num = part.num;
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
	// where it is as cold as on Uranus and Neptune, most of it has frozen into clouds further down
	amount = average_methane(amount, pressure, temp, stratosphere_temp);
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

// Gives the density scale height below the tropopause, in km. The temperature drops with height as in a
// rising parcel of gas, until it reaches that of the stratosphere. The rate is 0.8 of that of a dry gas,
// which is typical for worlds with weather [6].
static long double density_scale_height(long double pressure, long double temp, long double stratosphere_temp, long double gravity, const gas_mixture &mix)
{
  long double gas_constant = MOLAR_GAS_CONST / mix.weight; // J / (kg K)
  if (pressure > TROPOPAUSE_PRESSURE * 1.05) // else it is too thin for a troposphere
  {
    long double exponent = 0.8 / mix.heat_capacity;
    long double top_temp = max(stratosphere_temp, temp * pow(TROPOPAUSE_PRESSURE / pressure, exponent));
    top_temp = min(top_temp, temp);
    long double bend_pressure = pressure * pow(top_temp / temp, 1.0L / exponent);
    long double tropopause = gas_constant * (((temp - top_temp) / exponent) + (top_temp * log(bend_pressure / TROPOPAUSE_PRESSURE))) / gravity / 1000.0;
    long double density_drop = (pressure / TROPOPAUSE_PRESSURE) * (top_temp / temp);
    if (density_drop > 1.0 && tropopause > 0.0)
    {
      return tropopause / log(density_drop);
    }
  }
  return gas_constant * temp / gravity / 1000.0;
}

// Conditions at the bottom of the visible part of an atmosphere, and what follows from them.
struct conditions
{
  long double pressure;		// millibars
  long double temperature;	// Kelvin
  gas_mixture mix;
  long double surface_scale_height;	// km, of the pressure at the bottom
  long double scale_height;	// km, of the density up to the tropopause
};

static conditions get_conditions(const vector<gas_share> &air, bool gas_planet, long double pressure, long double temp, long double estimated_temp, long double gravity)
{
  // The estimated temperature is what an airless Earth at that distance would have, plus Earth's
  // greenhouse effect. The top of an atmosphere is colder than the former by the fourth root of 2.
  long double stratosphere_temp = estimated_temp * (EARTH_EFFECTIVE_TEMP / EARTH_AVERAGE_KELVIN) / pow(2.0, 0.25);
  conditions result = {pressure, temp, mix_gases(air, gas_planet, pressure, temp, stratosphere_temp), 0, 0};
  if (!(result.mix.total > 0.0 && temp > 0.0 && gravity > 0.0))
  {
    return result;
  }
  result.surface_scale_height = MOLAR_GAS_CONST * temp / (result.mix.weight * gravity) / 1000.0;
  result.scale_height = density_scale_height(pressure, temp, gas_planet ? temp : stratosphere_temp, gravity, result.mix);
  return result;
}

celestia_atmosphere get_celestia_atmosphere(planet *the_planet)
{
  celestia_atmosphere air = {};
  const reference_world *match = find_reference_world(the_planet);
  if (match == NULL)
  {
    return air;
  }
  
  bool gas_planet = is_gas_planet(the_planet);
  conditions original = get_conditions(match->air, gas_planet, match->pressure, match->temperature, match->estimated_temp, match->gravity);
  conditions here = original;
  
  vector<gas_share> own_air;
  for (int i = 0; i < the_planet->getNumGases(); i++)
  {
    own_air.push_back({the_planet->getGas(i).getNum(), the_planet->getGas(i).getSurfPressure() / the_planet->getSurfPressure()});
  }
  if (!own_air.empty())
  {
    long double pressure = the_planet->getSurfPressure();
    long double temp = the_planet->getSurfTemp();
    if (gas_planet)
    {
      // StarGen leaves out the heat from inside a gas planet, so this adds as much as the matched one has.
      pressure = match->pressure;
      temp = pow(pow(the_planet->getEstimatedTemp(), 4.0L) + pow(match->temperature, 4.0L) - pow(match->estimated_temp, 4.0L), 0.25L);
    }
    conditions own = get_conditions(own_air, gas_planet, pressure, temp, the_planet->getEstimatedTemp(), the_planet->getSurfAccel() / CM_PER_METER);
    if (own.scale_height > 0.0)
    {
      here = own;
      air.from_gases = true;
    }
  }
  
  // densities compared with that of the matched world, of a gas at 0 C and 1 atmosphere, and of [2]
  long double haze = min(1.0L, (here.pressure / here.temperature) / (original.pressure / original.temperature));
  long double amagats = (here.pressure / EARTH_SURF_PRES_IN_MILLIBARS) * (FREEZING_POINT_OF_WATER / here.temperature);
  long double air_density = (here.pressure / AIR_PRESSURE) * (AIR_TEMPERATURE / here.temperature);
  long double stretch = here.scale_height / original.scale_height;
  
  air.exists = true;
  air.based_on = match->name;
  air.height = 10.0 * here.scale_height; // the air is 20,000 times thinner there
  air.rayleigh_scale_height = here.scale_height;
  air.mie_scale_height = match->haze_scale_height > 0.0 ? match->haze_scale_height * stretch : here.scale_height;
  // Celestia only follows light that is scattered once, which would make worlds with haze too dark. Large
  // particles scatter most light nearly straight on, so [27] counts the square of the anisotropy as light
  // that isn't scattered at all. The rest is scattered more evenly.
  const long double straight_on = pow2(match->haze_anisotropy);
  air.mie_anisotropy = match->haze_anisotropy / (1.0 + match->haze_anisotropy);
  air.cloud_height = match->cloud_height * stretch;
  air.cloud_shadow_depth = match->cloud_shadow_depth;
  
  // Celestia has one number for Mie scattering, so it is the scattering that all colors have in common.
  // The rest of the haze's scattering goes with the Rayleigh scattering, which has its own scale height.
  const long double original_haze_height = match->haze_scale_height > 0.0 ? match->haze_scale_height : original.scale_height;
  // Haze like Earth's takes up water from humid air and scatters more light, but doesn't absorb more. The
  // formula and the exponent, for haze that takes up a moderate amount, are from [28].
  long double swelling = 1.0;
  if (air.from_gases && match == &earth)
  {
    swelling = pow((1.0 - (calcRelHumidity(the_planet) / 100.0)) / (1.0 - EARTH_HUMIDITY), -0.6L);
  }
  long double haze_scattering[3];
  for (int c = 0; c < 3; c++)
  {
    haze_scattering[c] = swelling * haze * match->haze_depth[c] * match->haze_albedo[c] * (1.0 - straight_on);
  }
  long double common = min(haze_scattering[0], min(haze_scattering[1], haze_scattering[2]));
  air.mie = common / original_haze_height;
  for (int c = 0; c < 3; c++)
  {
    air.rayleigh[c] = (AIR_RAYLEIGH[c] * air_density * here.mix.scattering) + ((haze_scattering[c] - common) / original.scale_height);
    air.absorption[c] = (here.mix.absorption[c] * amagats) + (haze * match->haze_depth[c] * (1.0 - match->haze_albedo[c]) / original.scale_height);
  }
  
  if (match == &titan && haze >= MIN_OPAQUE_HAZE)
  {
    // The haze is far above the troposphere, so it depends on the scale height without one. With less
    // haze, the level where it becomes opaque is lower.
    stretch = here.surface_scale_height / original.surface_scale_height;
    air.has_opaque_haze = true;
    air.mie_scale_height = match->haze_scale_height * stretch;
    air.rayleigh_scale_height = air.mie_scale_height;
    air.height = 10.0 * air.mie_scale_height;
    air.cloud_height = (match->cloud_height * stretch) + (air.mie_scale_height * log(haze));
  }
  return air;
}
