#ifndef WORKERS_H
#define WORKERS_H
#include <fstream>

using namespace std;

/*--------------------------------------------------------------------------*/
/* Shares a run of many systems between several copies of StarGen, so that  */
/* it can use more than one core.                                           */
/*                                                                          */
/* StarGen keeps its settings, the random numbers and the system it is      */
/* working on in global variables, so threads would disturb each other.     */
/* Each worker is a separate process instead, started with the same options */
/* as the main one. The main process gives each worker a few systems to     */
/* make, and more as it finishes them. A worker writes the files that       */
/* belong to a system alone, and sends everything else (text, thumbnails,   */
/* csv rows and totals) to the main process, which puts it in order.        */
/*--------------------------------------------------------------------------*/

extern int cores_arg;	// from -cores: 1 is no workers, 0 is as many as suit the computer

void set_program_arguments(int, char **);
bool read_worker_option(const char *);	// true for the option that only StarGen itself uses
bool is_worker();
long worker_seed();
int next_system(int index);	// the system to make after this one, or INT_MAX if a worker is done

int choose_worker_count(int system_count);
bool start_workers(int count, long first_seed);
int collect_systems(int system_count, bool solar_system_first, fstream &thumbnails, fstream &csv_file);

void redirect_worker_output(fstream &thumbnails, fstream &csv_file);
void send_system();

// For -v100000
void start_saving();
void stop_saving();
void report_times();

#endif
