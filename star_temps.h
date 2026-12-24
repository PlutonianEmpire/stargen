#ifndef STAR_TEMPS_H
#define STAR_TEMPS_H

extern long double tempO[3][10];
extern long double tempB[3][10];
extern long double tempA[3][10];
extern long double tempF[3][10];
extern long double tempG[3][10];
extern long double tempK[3][10];
extern long double tempM[3][10];
extern long double tempWN[10];
extern long double tempWC[10];
extern long double tempL[10];
extern long double tempT[10];
extern long double tempH[10];
extern long double tempY[10];
extern long double tempI[10];
extern long double tempE[10];
extern long double tempWD[10];

const long double NO_DATA = 999.0;

struct main_sequence_star
{
  long double type; // place in the spectral sequence: O0 is 0, B0 is 10, G2 is 42, M4.5 is 64.5
  long double temp;
  long double log_luminosity;
  long double mass;
  long double bolometric_correction; // magnitudes to add to the visual magnitude to get the total (bolometric) one
};

extern const main_sequence_star main_sequence[];
extern const int main_sequence_size;

#endif