#ifndef OWN_RANDOM_H
#define OWN_RANDOM_H

#include <cmath>
#include <cstring>

/*--------------------------------------------------------------------------*/
/* Rings and belts have random numbers of their own, so that adding them    */
/* did not change the planets and moons of any seed. The numbers depend     */
/* only on what is given to add(), so they are also the same for any        */
/* -cores.                                                                  */
/* This is Sebastiano Vigna's splitmix64, which is in the public domain.    */
/*--------------------------------------------------------------------------*/

class own_random
{
private:
  unsigned long long state;
  unsigned long long next()
  {
    unsigned long long z = (state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
public:
  own_random() : state(0) {}
  void add(unsigned long long value)
  {
    state ^= value;
    state = next();
  }
  void add(double value)
  {
    unsigned long long bits = 0;
    memcpy(&bits, &value, sizeof(value));
    add(bits);
  }
  long double number(long double low, long double high)
  {
    return low + ((high - low) * ((next() >> 11) / 9007199254740992.0L));	// 2^53
  }
  // Exponential, with an average of 1
  long double waiting_time()
  {
    return -log(1.0L - number(0.0, 1.0));
  }
  // Normal, with an average of 0 (Box-Muller)
  long double normal(long double sigma)
  {
    long double size = sqrt(2.0L * waiting_time());
    return sigma * size * cos(number(0.0, 2.0 * 3.14159265358979323846L));
  }
  // Rayleigh, with this root mean square
  long double rayleigh(long double rms)
  {
    return rms * sqrt(waiting_time());
  }
};

#endif
