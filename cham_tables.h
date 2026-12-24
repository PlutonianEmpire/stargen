#ifndef CHAM_TABLES_H
#define CHAM_TABLES_H

// A star from one of the Celestia star files by Cham
struct cham_star
{
  const char *id;		// what is between the brackets of its designation, such as 15 in "M31 (15)"
  const char *name;
  const char *spec_type;
  double abs_mag;		// absolute visual magnitude
};

extern const cham_star m31_stars[];
extern const int total_m31_stars;
extern const cham_star m31a_stars[];
extern const int total_m31a_stars;
extern const cham_star m31b_stars[];
extern const int total_m31b_stars;
extern const cham_star m31c_stars[];
extern const int total_m31c_stars;
extern const cham_star m31d_stars[];
extern const int total_m31d_stars;
extern const cham_star m31e_stars[];
extern const int total_m31e_stars;
extern const cham_star m31f_stars[];
extern const int total_m31f_stars;
extern const cham_star m31g_stars[];
extern const int total_m31g_stars;
extern const cham_star m33_stars[];
extern const int total_m33_stars;
extern const cham_star m81_stars[];
extern const int total_m81_stars;
extern const cham_star m81_core_stars[];
extern const int total_m81_core_stars;
extern const cham_star ngc300_stars[];
extern const int total_ngc300_stars;
extern const cham_star ngc404_stars[];
extern const int total_ngc404_stars;
extern const cham_star ring_universe_inner_stars[];
extern const int total_ring_universe_inner_stars;

#endif
