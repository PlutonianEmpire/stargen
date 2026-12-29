#include "utils.h"
#include <boost/algorithm/string/erase.hpp>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include "const.h"
#include "enviro.h"

using namespace boost;
using namespace std;

long seed = 0;
long jseed = 0;
long ifrst = 0;
long nextn = 0;

bool compare_string_char(string& a_string, int place, const char *a_character, int length)
{
  if (a_string.compare(place, length, a_character) == 0)
  {
    return true;
  }
  return false;
}

/*string replaceStrChar(string str, const char *old, const char *the_new)
{
  bool found;
  // set our locator equal to the first appearance of any character in replace
  size_t i = str.find_first_of(replace);
  
  while (found != string::npos)
  { // While our position in the sting is in range.
    str[found] = ch; // Change the character at position.
    found = str.find_first_of(replace, found+1); // Relocate again.
  }
  
  return str; // return our new string.
}*/

// Subtracts, and gives exactly 0 if the numbers only differ by the leftovers of how they are stored
long double difference(long double a, long double b)
{
  long double result = a - b;
  return fabs(result) <= fabs(a) * 1.0E-14 ? 0.0L : result;
}

/*--------------------------------------------------------------------------*/
/* Computers store numbers in binary, where most decimal fractions have no  */
/* exact value: 1.09 is stored as 1.09000000000000007994. The first 15      */
/* digits are always the ones that were typed or calculated, and the rest   */
/* are leftovers of the storage, so StarGen never shows more than 15.       */
/*                                                                          */
/* Sums over many steps can be off by a little more, and PI in const.h has  */
/* 11 digits. So a number that is within 2 parts in 100 billion of a        */
/* rounder one (10 digits) is shown as that: 0.69999999999942 is 0.7.       */
/*--------------------------------------------------------------------------*/

string float_to_string(long double number)
{
  char buffer[64];
  if (number == 0)
  {
    number = 0;		// so that it isn't shown as -0
  }
  snprintf(buffer, sizeof(buffer), "%.*Lg", ROUNDER_DIGITS, number);
  if (!isfinite(number) || fabs(strtold(buffer, NULL) - number) <= fabs(number) * 2.0E-11)
  {
    return buffer;
  }
  snprintf(buffer, sizeof(buffer), "%.*Lg", MEANINGFUL_DIGITS, number);
  return buffer;
}

/*--------------------------------------------------------------------------*/
/* The same with a fixed number of decimal places. The rounding is done on  */
/* the decimal digits, so that 1.005 with 2 decimals gives 1.01. Rounding   */
/* the stored value would give 1.00, because that is 1.00499999999999989.   */
/*--------------------------------------------------------------------------*/

string float_to_string(long double number, int decimals)
{
  char buffer[64];
  if (!isfinite(number))
  {
    return float_to_string(number);
  }
  
  // 1.09 gives the digits 109000000000000 and the exponent 0
  snprintf(buffer, sizeof(buffer), "%.*Le", MEANINGFUL_DIGITS - 1, fabs(number));
  string text = buffer;
  size_t e = text.find('e');
  int exponent = atoi(text.c_str() + e + 1);
  string digits = text.substr(0, 1) + text.substr(2, e - 2);
  
  // Make the digits start at the ones place or higher, and end at the last decimal place that is wanted
  if (exponent < 0)
  {
    digits.insert(0, -exponent, '0');
    exponent = 0;
  }
  size_t whole = exponent + 1;
  size_t wanted = whole + max(decimals, 0);
  bool round_up = digits.length() > wanted && digits[wanted] >= '5';
  digits.resize(wanted, '0');
  if (round_up)
  {
    int i = (int)wanted - 1;
    while (i >= 0 && digits[i] == '9')
    {
      digits[i--] = '0';
    }
    if (i >= 0)
    {
      digits[i]++;
    }
    else
    {
      digits.insert(0, 1, '1');
      whole++;
    }
  }
  
  bool is_zero = digits.find_first_not_of('0') == string::npos;
  if (decimals > 0)
  {
    digits.insert(whole, 1, '.');
  }
  return (number < 0 && !is_zero ? "-" : "") + digits;
}

long double random_number(long double inner, long double outer)
{
  long double range;
  
  range = outer - inner;
  return (((long double)rand()) / (long double)(RAND_MAX)) * range + inner;
}

/*-----------------------------------------------------------------*/
/* This function returns a value within a certain variation of the */
/* exact value given it in 'value'.                                */
/*-----------------------------------------------------------------*/

long double about(long double value, long double variation)
{
  return(value + (value * random_number(-variation,variation)));
}

long double random_eccentricity(long double ecc_coef)
{
  long double e;
  e = 1.0 - pow(random_number(0.0, 1.0), ecc_coef);
  
  if (e > .99) // Note that this coresponds to a random number less than 10E-26. It happens with GNU C for -S254 -W27
  {
    e = 0.99;
  }
  
  return e;
}

// seb (for polar axis inclination, aka obliquity)
// gaussian (normal) random number function
// using Box-Muller transform
// ref: http://en.literateprograms.org/Box-Muller_transform_%28C%29

long double gaussian(long double sigma)
{
  long double x,y,r;
  do
  {
    x = random_number(-1.0, 1.0);
    y = random_number(-1.0, 1.0);
    r = x*x+y*y;
  }
  while (r == 0 || r > 1.0);
  r = sigma * sqrt(-2.0 * log(r) / r);
  return x*r;
}

/* ================================================== 
 *      Generator         Range (x)     Mean         Variance
 *      Poisson(m)        x = 0,...     m            m
 * Returns a Poisson distributed non-negative integer. 
 * NOTE: use m > 0
 * ==================================================
 */
long poisson(long double m)
{
  long double t = 0.0;
  long x = 0;
  
  while (t < m)
  {
    t += exponential(1.0);
    x++;
  }
  
  return x - 1;
}

/* =========================================================
 *      Generator         Range (x)     Mean         Variance
 *      Exponential(m)    x > 0         m            m*m
 * Returns an exponentially distributed positive real number. 
 * NOTE: use m > 0.0
 * =========================================================
 */
long double exponential(long double m)
{
  return (-1.0 * m) * log(1.0 - random_number(0.0,1.0));
}

long double quad_trend(long double a, long double b, long double c, long double x)
{
  return (a * pow2(x)) + (b * x) + c;
}

long double ln_trend(long double a, long double b, long double x)
{
  return a + (b * log(x));
}

long double logistal_trend(long double a, long double b, long double c, long double x)
{
  return c / (1 + (a * exp(-1.0 * b * x)));
}

/*--------------------------------------------------------------------------*/
/* Finds the polynomial that best fits a set of points (least squares).     */
/* 'terms' is the number of coefficients, so 3 gives a quadratic. They go   */
/* in 'coeff' with the constant first. Returns false, and leaves 'coeff'    */
/* alone, if there are too few different x values for that many terms.      */
/*                                                                          */
/* The fit is built from polynomials that are orthogonal over the points,   */
/* each made from the two before it, so no matrix has to be solved. See     */
/* G. E. Forsythe (1957), "Generation and Use of Orthogonal Polynomials for */
/* Data-Fitting with a Digital Computer", J. SIAM 5(2), 74-88.              */
/*--------------------------------------------------------------------------*/
bool polynomialfit(int points, int terms, const double *x, const double *y, double *coeff)
{
  if (terms < 1 || points < terms)
  {
    return false;
  }
  
  // the current and previous orthogonal polynomials, by their values at the points and by their coefficients
  vector<long double> value(points, 1.0), last_value(points, 0.0);
  vector<long double> poly(terms, 0.0), last_poly(terms, 0.0);
  vector<long double> residual(y, y + points);
  vector<long double> fit(terms, 0.0);
  long double last_size = 0.0;
  poly[0] = 1.0;
  
  for (int term = 0; term < terms; term++)
  {
    long double size = 0.0;
    long double x_size = 0.0;
    long double overlap = 0.0;
    for (int i = 0; i < points; i++)
    {
      size += value[i] * value[i];
      x_size += x[i] * value[i] * value[i];
      overlap += residual[i] * value[i];
    }
    // with only 'term' different x values, this polynomial is zero (give or take rounding) at all of them
    if (size == 0.0 || (term > 0 && size <= last_size * 1.0E-30))
    {
      return false;
    }
    
    // take out of the data the part that this polynomial explains
    long double amount = overlap / size;
    for (int i = 0; i < points; i++)
    {
      residual[i] -= amount * value[i];
    }
    for (int j = 0; j <= term; j++)
    {
      fit[j] += amount * poly[j];
    }
    
    // next = (x - shift) * current - scale * previous
    long double shift = x_size / size;
    long double scale = term > 0 ? size / last_size : 0.0;
    for (int i = 0; i < points; i++)
    {
      long double next = ((x[i] - shift) * value[i]) - (scale * last_value[i]);
      last_value[i] = value[i];
      value[i] = next;
    }
    for (int j = terms - 1; j >= 0; j--)
    {
      long double next = (j > 0 ? poly[j - 1] : 0.0) - (shift * poly[j]) - (scale * last_poly[j]);
      last_poly[j] = poly[j];
      poly[j] = next;
    }
    last_size = size;
  }
  
  for (int j = 0; j < terms; j++)
  {
    coeff[j] = fit[j];
  }
  return true;
}

long double soft(long double v, long double max, long double min)
{
  long double dv = v - min;
  long double dm = max - min;
  return (lim(2.0 * dv / dm - 1.0) + 1.0) / 2.0 * dm + min;
}

long double lim(long double x)
{
  return x / pow1_4(1 + x * x * x * x);
}

string remove_spaces(string str)
{
  erase_all(str, " ");
  return str;
}

double randf()
{
  long mplier = 16807;
  long modlus = 2147483647;
  long mobymp = 127773;
  long momdmp = 2836;
  long hvlue, lvlue, testv;
  
  if (ifrst == 0)
  {
    nextn = jseed;
    ifrst = 1;
  }
  
  hvlue = nextn / mobymp;
  lvlue = nextn % mobymp;
  testv = (mplier * lvlue) - (momdmp * hvlue);
  
  if (testv > 0)
  {
    nextn = testv;
  }
  else
  {
    nextn = testv + modlus;
  }
  
  return (double)nextn / (double)modlus;
}

void srandf(long a_seed)
{
  jseed = a_seed;
  ifrst = 0;
}

long double fix_inclination(long double inclination)
{
  // we can't have a negative number
  inclination = abs(inclination);
  // nor we can't an inclination greater than 180 degrees.
  inclination = fmod(inclination, 180.0);
  return inclination;
}

long double linear_trend(long double m, long double b, long double x)
{
  return (m * x) + b;
}

string my_strtoupper(string the_string)
{
  const char *temp = the_string.c_str();
  char temp2;
  stringstream ss;
  string output;
  
  ss.str("");
  for (int i = 0; i < the_string.length(); i++)
  {
    temp2 = toupper(temp[i]);
    ss << temp2;
  }
  output = ss.str();
  ss.str("");
  return output;
}

int star_type_to_num(string spec_type, long double luminosity, int run)
{
  stringstream ss;
  string arr[] = {"blada", "O0", "O1", "O2", "O3", "O4", "O5", "O6", "O7", "O8", "O9", "B0", "B1", "B2", "B3", "B4", "B5", "B6", "B7", "B8", "B9", "A0", "A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8", "A9", "F0", "F1", "F2", "F3", "F4", "F5", "F6", "F7", "F8", "F9", "G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "K0", "K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8", "K9", "M0", "M1", "M2", "M3", "M4", "M5", "M6", "M7", "M8", "M9", "L0", "L1", "L2", "L3", "L4", "L5", "L6", "L7", "L8", "L9", "T0", "T1", "T2", "T3", "T4", "T5", "T6", "T7", "T8", "T9", "Y0", "Y1", "Y2", "Y3", "Y4", "Y5", "Y6", "Y7", "Y8", "Y9"};
  int arrSize = sizeof(arr) / sizeof(string);
  vector<string> star_types(arr, arr + arrSize);
  int num = 0;
  bool found;
  string new_spec_type;
  long double temperature;
  
  for (int i = 0; i < star_types.size(); i++)
  {
    if (spec_type.find(star_types[i]) != string::npos)
    {
      found = true;
      num = i;
      break;
    }
    else
    {
      found = false;
    }
  }
  
  if (!found && run == 1) // if it can't find it, make a spectral type it can try.
  {
    ss.str("");
    ss << getStarType(spec_type) << getSubType(spec_type) << "V";
    return star_type_to_num(ss.str(), luminosity, run + 1.0);
  }
  else if (!found && run == 2) // If it still can't find it, make a spectral type based on the temperature and try again.
  {
    temperature = spec_type_to_eff_temp(spec_type);
    new_spec_type = eff_temp_to_spec_type(temperature, luminosity);
    return star_type_to_num(new_spec_type, luminosity, run + 1.0);
  }
  else if (!found && run >= 3) // if it still can't find it, use the Sun's spectral type.
  {
    return star_type_to_num("G2V", luminosity, run + 1.0);
  }
  else
  {
    return num;
  }
}

void logfix(long double x, long double y, long double w, long double z, long double &a, long double &b)
{
  a = ((y * log(w)) - (z * log(x))) / (log(w) - log(x));
  b = (z - y) / (log(w) - log(x));
}

long double rangeAdjust(long double x, long double y1, long double y2, long double lower, long double upper)
{
  long double range = upper - lower;
  long double upper_fraction = (x - lower) / range;
  long double lower_fraction = 1.0 - upper_fraction;
  long double result = (lower_fraction * y1) + (upper_fraction * y2);
  return result;
}

void e_fix(long double x, long double y, long double w, long double z, long double &a, long double &b)
{
  a = ((exp(x) * z) - (exp(w) * y)) / (exp(x) - exp(w));
  b = (y - z) / (exp(x) - exp(w));
}

long double e_trend(long double a, long double b, long double x)
{
  return a + (b * exp(x));
}

void quadfix(long double x, long double y, long double w, long double z, long double p, long double q, long double &a, long double &b, long double &c)
{
  a = ((q * (w - x)) - (w * y) + (p * (y - z)) + (x * z)) / ((p - w) * (p - x) * (w - x));
  b = ((q * (pow2(x) - pow2(w))) + (pow2(w) * y) - (pow2(x) * z) + (pow2(p) * (z -y))) / ((p - w) * (p -x) * (w - x));
  c = ((q * w * x * (w - x)) + (p * ((p * w * y) - (pow2(w) * y) - (p * x * z) + (pow2(x) * z)))) / ((p - w) * (p - x) * (w - x));
}

long double quintic_trend(long double a, long double b, long double c, long double d, long double e, long double f, long double x)
{
  return (a * pow(x, 5.0)) + (b * pow4(x)) + (c * pow3(x)) + (d * pow2(x)) + (e * x) + f;
}
