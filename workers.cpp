#include "workers.h"
#include <cerrno>
#include <climits>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>
#include "stargen.h"

#if defined(__CYGWIN__) || defined(__unix__) || defined(__APPLE__)
#define CAN_START_WORKERS
#include <fcntl.h>
#include <poll.h>
#include <sys/resource.h>
#include <sys/time.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#ifdef __CYGWIN__
#include <process.h>
#else
#include <spawn.h>
extern char **environ;
#endif
#endif

using namespace std;

#define WORKER_OPTION		"-worker:"
// Fewer systems than this take less time than starting a worker. Cygwin starts
// programs one at a time, and slowly.
#ifdef __CYGWIN__
#define SYSTEMS_PER_WORKER	50
#else
#define SYSTEMS_PER_WORKER	20
#endif
#define MAX_ORDERS		16		// most systems that a worker is given at a time
#define ROOM_TO_GROW		(128 * 1024)	// kB
#define MAX_WORKERS		256
#define MAX_WAITING		(16 * 1024 * 1024)	// bytes to keep from a worker that is ahead of the others

int cores_arg = 1;

extern long double max_moon_mass;

static int program_argc = 0;
static char **program_argv = NULL;

static int worker_number = -1;		// -1 in the main process
static int worker_pipe = -1;		// for what the worker makes
static int worker_orders = -1;		// for the numbers of the systems to make
static long worker_first_seed = 0;
static long long run_started = 0;	// when the main process started, in microseconds
static long long process_started = 0;

#define FLAG_TIMES	0x100000	// for -v

// What a block of data from a worker holds
enum block_type
{
  blockOutput = 'o',
  blockErrors = 'e',
  blockThumbnails = 't',
  blockCsv = 'c',
  blockSystemDone = 's'		// the totals of a system, always its last block
};

#define BLOCK_HEADER_SIZE (1 + sizeof(size_t))

/*--------------------------------------------------------------------------*/
/* The totals and ranges that check_planet() keeps. A worker sends them     */
/* after each system and starts again; the main process adds them up.       */
/*--------------------------------------------------------------------------*/

static int *const totals[] =
{
  &total_earthlike, &total_habitable, &total_habitable_earthlike,
  &total_habitable_conservative, &total_habitable_optimistic,
  &total_potentially_habitable, &total_potentially_habitable_earthlike,
  &total_potentially_habitable_conservative,
  &total_potentially_habitable_optimistic, &total_worlds
};

static long double *const minimums[] =
{
  &min_breathable_terrestrial_g, &min_breathable_g,
  &min_breathable_terrestrial_l, &min_breathable_l, &min_breathable_temp,
  &min_breathable_p, &min_breathable_mass, &min_potential_g,
  &min_potential_l, &min_potential_temp, &min_potential_p,
  &min_potential_mass
};

static long double *const maximums[] =
{
  &max_breathable_terrestrial_g, &max_breathable_g,
  &max_breathable_terrestrial_l, &max_breathable_l, &max_breathable_temp,
  &max_breathable_p, &max_breathable_mass, &max_potential_g,
  &max_potential_l, &max_potential_temp, &max_potential_p,
  &max_potential_mass, &max_moon_mass
};

static const int total_count = sizeof(totals) / sizeof(totals[0]);
static const int minimum_count = sizeof(minimums) / sizeof(minimums[0]);
static const int maximum_count = sizeof(maximums) / sizeof(maximums[0]);

struct system_totals
{
  int total[total_count];
  long double minimum[minimum_count];
  long double maximum[maximum_count];
};

static void reset_totals()
{
  for (int i = 0; i < total_count; i++)
  {
    *totals[i] = 0;
  }
  for (int i = 0; i < minimum_count; i++)
  {
    *minimums[i] = INFINITY;
  }
  for (int i = 0; i < maximum_count; i++)
  {
    *maximums[i] = 0.0;
  }
}

static void add_totals(const system_totals &values)
{
  for (int i = 0; i < total_count; i++)
  {
    *totals[i] += values.total[i];
  }
  // As in check_planet(), a minimum of 0 is replaced by the next value
  for (int i = 0; i < minimum_count; i++)
  {
    if (!isinf(values.minimum[i]) && (*minimums[i] > values.minimum[i] || *minimums[i] == 0.0))
    {
      *minimums[i] = values.minimum[i];
    }
  }
  for (int i = 0; i < maximum_count; i++)
  {
    if (*maximums[i] < values.maximum[i])
    {
      *maximums[i] = values.maximum[i];
    }
  }
}

static long long current_time()
{
#ifdef CAN_START_WORKERS
  timeval now;
  gettimeofday(&now, NULL);
  return (now.tv_sec * 1000000LL) + now.tv_usec;
#else
  return 0;
#endif
}

void set_program_arguments(int argc, char **argv)
{
  program_argc = argc;
  program_argv = argv;
  run_started = process_started = current_time();
}

bool read_worker_option(const char *option)
{
  if (strncmp(option, WORKER_OPTION, strlen(WORKER_OPTION)) != 0)
  {
    return false;
  }
  int number, count, fd, orders;
  long seed;
  long long started;
  if (sscanf(option + strlen(WORKER_OPTION), "%d:%d:%d:%d:%ld:%lld", &number, &count, &fd, &orders, &seed, &started) != 6 || count < 1 || number < 0 || number >= count || fd < 0 || orders < 0)
  {
    return false;
  }
  worker_number = number;
  worker_pipe = fd;
  worker_orders = orders;
  worker_first_seed = seed;
  run_started = started;
  return true;
}

bool is_worker()
{
  return worker_number >= 0;
}

long worker_seed()
{
  return worker_first_seed;
}

#ifdef CAN_START_WORKERS

struct worker
{
  pid_t pid;
  int pipe;			// -1 once the worker has closed it
  string waiting;		// what it sent and has not been used yet
  size_t used;			// how much of waiting has been used
  size_t checked;		// how much of waiting has been searched for finished systems
  int orders;			// pipe for the numbers of the systems to make, or -1
  int unfinished;		// how many systems it still has to make
  size_t waiting_size() const { return waiting.size() - used; }
};

static vector<worker> workers;

/*--------------------------------------------------------------------------*/
/* Worker side                                                              */
/*--------------------------------------------------------------------------*/

static string to_send;
static long long worker_ready = 0;
static long long sending_time = 0;
static int systems_sent = 0;
static size_t open_block = 0;		// where in to_send the last block starts
static char open_block_type = 0;	// 0 if there is none

static void close_block()
{
  if (open_block_type != 0)
  {
    size_t size = to_send.size() - open_block - BLOCK_HEADER_SIZE;
    memcpy(&to_send[open_block + 1], &size, sizeof(size));
    open_block_type = 0;
  }
}

static void add_to_block(char type, const char *data, size_t size)
{
  if (open_block_type != type)
  {
    close_block();
    open_block = to_send.size();
    open_block_type = type;
    to_send.append(1, type);
    to_send.append(sizeof(size_t), '\0');
  }
  to_send.append(data, size);
}

int next_system(int index)
{
  if (!is_worker())
  {
    return index + 1;
  }
  int next;
  size_t received = 0;
  while (received < sizeof(next))
  {
    ssize_t result = read(worker_orders, (char *)&next + received, sizeof(next) - received);
    if (result < 0 && errno == EINTR)
    {
      continue;
    }
    if (result <= 0)
    {
      return INT_MAX;	// there are no more
    }
    received += result;
  }
  return next;
}

static void send_blocks()
{
  long long started = current_time();
  close_block();
  size_t sent = 0;
  while (sent < to_send.size())
  {
    ssize_t result = write(worker_pipe, to_send.data() + sent, to_send.size() - sent);
    if (result < 0)
    {
      if (errno == EINTR)
      {
	continue;
      }
      _exit(EXIT_FAILURE);	// the main process is gone
    }
    sent += result;
  }
  to_send.clear();
  sending_time += current_time() - started;
}

static double seconds(long long microseconds)
{
  return microseconds / 1.0E6;
}

static double processor_seconds()
{
  rusage usage;
  getrusage(RUSAGE_SELF, &usage);
  return usage.ru_utime.tv_sec + usage.ru_stime.tv_sec + ((usage.ru_utime.tv_usec + usage.ru_stime.tv_usec) / 1.0E6);
}

static long long saving_started = 0;
static long long saving_time = 0;
static int pages_saved = 0;

void start_saving()
{
  saving_started = current_time();
}

void stop_saving()
{
  saving_time += current_time() - saving_started;
  pages_saved++;
}

// A worker's cerr goes to the main process, so this writes to stderr itself
void report_times()
{
  if (!(flag_verbose & FLAG_TIMES))
  {
    return;
  }
  if (is_worker())
  {
    fprintf(stderr, "Copy %d: running at %.2f s, ready at %.2f s, done at %.2f s. Made %d systems, used %.2f s of processor time, spent %.2f s opening and saving %d pages and %.2f s sending.\n", worker_number + 1, seconds(process_started - run_started), seconds(worker_ready - run_started), seconds(current_time() - run_started), systems_sent, processor_seconds(), seconds(saving_time), pages_saved / 2, seconds(sending_time));
  }
  else
  {
    fprintf(stderr, "One core: done at %.2f s, used %.2f s of processor time and spent %.2f s opening and saving %d pages.\n", seconds(current_time() - run_started), processor_seconds(), seconds(saving_time), pages_saved / 2);
  }
}

// Collects what is written to a stream, in the order of all the streams together
class block_buffer : public streambuf
{
  private:
    char type;
  protected:
    int overflow(int c)
    {
      if (c != EOF)
      {
	char character = c;
	add_to_block(type, &character, 1);
      }
      return c == EOF ? 0 : c;
    }
    streamsize xsputn(const char *data, streamsize size)
    {
      add_to_block(type, data, size);
      return size;
    }
  public:
    block_buffer(char a_type) : type(a_type) {}
};

void redirect_worker_output(fstream &thumbnails, fstream &csv_file)
{
  // These are never deleted, because cout and cerr are used until the very end.
  cout.rdbuf(new block_buffer(blockOutput));
  cerr.rdbuf(new block_buffer(blockErrors));
  static_cast<ios &>(thumbnails).rdbuf(new block_buffer(blockThumbnails));
  static_cast<ios &>(csv_file).rdbuf(new block_buffer(blockCsv));
  reset_totals();
  worker_ready = current_time();
  // If exit() is called because of an error, its message still has to get out.
  atexit(send_blocks);
}

void send_system()
{
  system_totals values;
  memset(&values, 0, sizeof(values));
  for (int i = 0; i < total_count; i++)
  {
    values.total[i] = *totals[i];
  }
  for (int i = 0; i < minimum_count; i++)
  {
    values.minimum[i] = *minimums[i];
  }
  for (int i = 0; i < maximum_count; i++)
  {
    values.maximum[i] = *maximums[i];
  }
  reset_totals();
  add_to_block(blockSystemDone, (const char *)&values, sizeof(values));
  send_blocks();
  systems_sent++;
}

/*--------------------------------------------------------------------------*/
/* Main process side                                                        */
/*--------------------------------------------------------------------------*/

// Memory that can be used without swapping, in kB, or 0 if unknown
static long double available_memory()
{
  long double free_memory = 0;
  ifstream file("/proc/meminfo");
  string line;
  while (getline(file, line))
  {
    long long value;
    if (sscanf(line.c_str(), "MemAvailable: %lld", &value) == 1)
    {
      return value;
    }
    if (sscanf(line.c_str(), "MemFree: %lld", &value) == 1)
    {
      // Cygwin only has this one, and there it is what Windows calls available
      free_memory = value;
    }
  }
  return free_memory;
}

// Memory that this process uses, in kB. A worker loads the same tables.
static long double used_memory()
{
  ifstream file("/proc/self/status");
  string line;
  while (getline(file, line))
  {
    long long value;
    if (sscanf(line.c_str(), "VmRSS: %lld", &value) == 1)
    {
      return value;
    }
  }
  return 500 * 1024;
}

int choose_worker_count(int system_count)
{
  int count = cores_arg;
  long double available = available_memory();
  long double fitting = MAX_WORKERS;
  
  if (available > 0)
  {
    // Leave a quarter for other programs, and let each worker grow a little
    fitting = floor((available * 0.75) / (used_memory() + ROOM_TO_GROW));
  }
  
  if (count == 0)
  {
    count = sysconf(_SC_NPROCESSORS_ONLN);
    if (count > fitting)
    {
      count = (int)fitting;
    }
    if (count > system_count / SYSTEMS_PER_WORKER)
    {
      count = system_count / SYSTEMS_PER_WORKER;
    }
  }
  else if (count > fitting && count <= system_count)
  {
    cerr << "Warning: there may not be enough free memory for " << count << " cores. Use -cores to let StarGen choose." << endl;
  }
  
  if (count > system_count)
  {
    count = system_count;
  }
  if (count > MAX_WORKERS)
  {
    count = MAX_WORKERS;
  }
  return count < 1 ? 1 : count;
}

static string program_path()
{
  char path[4096];
  ssize_t length = readlink("/proc/self/exe", path, sizeof(path) - 1);
  if (length > 0)
  {
    return string(path, length);
  }
  return program_argv[0];
}

// The first argument stays as it is, because StarGen can take a name from it.
static pid_t start_program(const string &path, char **arguments)
{
#ifdef __CYGWIN__
  // fork() is slow on Windows and can fail, and Cygwin can do without it here.
  return spawnvp(_P_NOWAIT, path.c_str(), (const char *const *)arguments);
#else
  pid_t pid;
  return posix_spawnp(&pid, path.c_str(), NULL, NULL, arguments, environ) == 0 ? pid : -1;
#endif
}

static void stop_workers()
{
  for (size_t i = 0; i < workers.size(); i++)
  {
    if (workers[i].pipe >= 0)
    {
      close(workers[i].pipe);
      workers[i].pipe = -1;
    }
    if (workers[i].orders >= 0)
    {
      close(workers[i].orders);
      workers[i].orders = -1;
    }
    if (workers[i].pid > 0)
    {
      kill(workers[i].pid, SIGTERM);
    }
  }
  for (size_t i = 0; i < workers.size(); i++)
  {
    if (workers[i].pid > 0)
    {
      while (waitpid(workers[i].pid, NULL, 0) < 0 && errno == EINTR);
    }
  }
  workers.clear();
}

bool start_workers(int count, long first_seed)
{
  string path = program_path();
  cout.flush();
  
  for (int i = 0; i < count; i++)
  {
    int ends[2];
    int orders[2];
    char option[100];
    vector<char *> arguments;
    worker a_worker;
    
    if (pipe(ends) != 0)
    {
      stop_workers();
      return false;
    }
    if (pipe(orders) != 0)
    {
      close(ends[0]);
      close(ends[1]);
      stop_workers();
      return false;
    }
    // A worker only gets its own ends of its own pipes. That way each pipe
    // ends when the process at the other end does.
    fcntl(ends[0], F_SETFD, FD_CLOEXEC);
    fcntl(orders[1], F_SETFD, FD_CLOEXEC);
    
    snprintf(option, sizeof(option), WORKER_OPTION "%d:%d:%d:%d:%ld:%lld", i, count, ends[1], orders[0], first_seed, run_started);
    arguments.push_back(program_argv[0]);
    arguments.push_back(option);
    for (int j = 1; j < program_argc; j++)
    {
      arguments.push_back(program_argv[j]);
    }
    arguments.push_back(NULL);
    
    long long asked = current_time();
    a_worker.pid = start_program(path, &arguments[0]);
    if (flag_verbose & FLAG_TIMES)
    {
      cerr << "Copy " << (i + 1) << ": asked for at " << seconds(asked - run_started) << " s, which took " << seconds(current_time() - asked) << " s." << endl;
    }
    a_worker.pipe = ends[0];
    a_worker.used = 0;
    a_worker.checked = 0;
    a_worker.orders = orders[1];
    a_worker.unfinished = 0;
    close(ends[1]);
    close(orders[0]);
    workers.push_back(a_worker);
    if (a_worker.pid <= 0)
    {
      stop_workers();
      return false;
    }
  }
  return true;
}

static vector<int> system_makers;	// which worker makes each system that has been given out
static int systems_to_make = 0;

static void give_system(size_t number)
{
  int index = system_makers.size();
  // If the worker is gone, this must not stop the main process. That is noticed
  // when its systems are needed. Such a small write is never split.
  void (*old_handler)(int) = signal(SIGPIPE, SIG_IGN);
  while (write(workers[number].orders, &index, sizeof(index)) < 0 && errno == EINTR);
  signal(SIGPIPE, old_handler);
  workers[number].unfinished++;
  system_makers.push_back(number);
}

// Gives a worker enough systems to keep it busy. Near the end that is only a
// few, so that all the workers finish at about the same time.
static void give_systems(size_t number)
{
  worker &a_worker = workers[number];
  while (a_worker.orders >= 0)
  {
    int left = systems_to_make - system_makers.size();
    int wanted = min(MAX_ORDERS, max(2, left / (int)(workers.size() * 8)));
    if (left == 0)
    {
      close(a_worker.orders);
      a_worker.orders = -1;
    }
    else if (a_worker.unfinished < wanted)
    {
      give_system(number);
    }
    else
    {
      return;
    }
  }
}

// Notices the systems that a worker has finished
static void check_finished(worker &a_worker)
{
  while (a_worker.waiting.size() - a_worker.checked >= BLOCK_HEADER_SIZE)
  {
    size_t size;
    memcpy(&size, a_worker.waiting.data() + a_worker.checked + 1, sizeof(size));
    if (a_worker.waiting.size() - a_worker.checked - BLOCK_HEADER_SIZE < size)
    {
      return;
    }
    if (a_worker.waiting[a_worker.checked] == blockSystemDone)
    {
      a_worker.unfinished--;
    }
    a_worker.checked += BLOCK_HEADER_SIZE + size;
  }
}

// Waits until one of the workers has sent something and reads it
static void read_from_workers(size_t needed)
{
  static char data[65536];
  vector<pollfd> polls;
  vector<size_t> numbers;
  
  for (size_t i = 0; i < workers.size(); i++)
  {
    if (workers[i].pipe >= 0 && (i == needed || workers[i].waiting_size() < MAX_WAITING))
    {
      pollfd a_poll;
      a_poll.fd = workers[i].pipe;
      a_poll.events = POLLIN;
      a_poll.revents = 0;
      polls.push_back(a_poll);
      numbers.push_back(i);
    }
  }
  if (poll(&polls[0], polls.size(), -1) <= 0)
  {
    return;
  }
  for (size_t i = 0; i < polls.size(); i++)
  {
    if (polls[i].revents != 0)
    {
      worker &a_worker = workers[numbers[i]];
      ssize_t size = read(a_worker.pipe, data, sizeof(data));
      if (size > 0)
      {
	if (a_worker.used > a_worker.waiting.size() / 2)
	{
	  a_worker.waiting.erase(0, a_worker.used);
	  a_worker.checked -= a_worker.used;
	  a_worker.used = 0;
	}
	a_worker.waiting.append(data, size);
	check_finished(a_worker);
	give_systems(numbers[i]);
      }
      else if (size == 0 || errno != EINTR)
      {
	close(a_worker.pipe);
	a_worker.pipe = -1;
      }
    }
  }
}

// Takes the next block that a worker sent, or returns false if it stopped
static bool next_block(size_t number, char &type, string &data)
{
  worker &a_worker = workers[number];
  while (true)
  {
    if (a_worker.waiting_size() >= BLOCK_HEADER_SIZE)
    {
      size_t size;
      memcpy(&size, a_worker.waiting.data() + a_worker.used + 1, sizeof(size));
      if (a_worker.waiting_size() - BLOCK_HEADER_SIZE >= size)
      {
	type = a_worker.waiting[a_worker.used];
	data.assign(a_worker.waiting, a_worker.used + BLOCK_HEADER_SIZE, size);
	a_worker.used += BLOCK_HEADER_SIZE + size;
	return true;
      }
    }
    if (a_worker.pipe < 0)
    {
      return false;
    }
    read_from_workers(number);
  }
}

int collect_systems(int system_count, bool solar_system_first, fstream &thumbnails, fstream &csv_file)
{
  systems_to_make = system_count;
  system_makers.clear();
  give_system(0);
  if (solar_system_first)
  {
    // These two have the same seed and can have the same file name, so one
    // worker makes both, in order.
    give_system(0);
  }
  for (size_t i = 0; i < workers.size(); i++)
  {
    give_systems(i);
  }
  
  for (int index = 0; index < system_count; index++)
  {
    while (index >= (int)system_makers.size())
    {
      bool any_left = false;
      for (size_t i = 0; i < workers.size(); i++)
      {
	any_left = any_left || workers[i].pipe >= 0;
      }
      if (any_left)
      {
	read_from_workers(workers.size());
      }
      else
      {
	give_system(0);		// they all stopped, which is noticed below
      }
    }
    int number = system_makers[index];
    char type = 0;
    string data;
    while (type != blockSystemDone)
    {
      if (!next_block(number, type, data))
      {
	// It stopped because of an error, and one process would stop here too.
	int status = 0;
	while (waitpid(workers[number].pid, &status, 0) < 0 && errno == EINTR);
	workers[number].pid = 0;
	stop_workers();
	if (WIFEXITED(status) && WEXITSTATUS(status) != EXIT_SUCCESS)
	{
	  return WEXITSTATUS(status);
	}
	cerr << "StarGen stopped unexpectedly while making system " << (index + 1) << " of " << system_count;
	if (WIFSIGNALED(status))
	{
	  cerr << " (signal " << WTERMSIG(status) << ")";
	}
	cerr << "." << endl;
	return EXIT_FAILURE;
      }
      switch (type)
      {
	case blockOutput:
	  cout.write(data.data(), data.size());
	  break;
	case blockErrors:
	  cerr.write(data.data(), data.size());
	  break;
	case blockThumbnails:
	  thumbnails.write(data.data(), data.size());
	  break;
	case blockCsv:
	  csv_file.write(data.data(), data.size());
	  break;
	case blockSystemDone:
	{
	  system_totals values;
	  memcpy(&values, data.data(), sizeof(values));
	  add_totals(values);
	  break;
	}
      }
    }
    cout.flush();
  }
  
  for (size_t i = 0; i < workers.size(); i++)
  {
    close(workers[i].pipe);
    while (waitpid(workers[i].pid, NULL, 0) < 0 && errno == EINTR);
  }
  workers.clear();
  if (flag_verbose & FLAG_TIMES)
  {
    cerr << "All systems done at " << seconds(current_time() - run_started) << " s. Putting them in order used " << processor_seconds() << " s of processor time." << endl;
  }
  return EXIT_SUCCESS;
}

#else

// There is no way to start workers here, so everything is done on one core.

int next_system(int index)
{
  return index + 1;
}

void redirect_worker_output(fstream &, fstream &)
{
}

void send_system()
{
}

void start_saving()
{
}

void stop_saving()
{
}

void report_times()
{
}

int choose_worker_count(int)
{
  return 1;
}

bool start_workers(int, long)
{
  return false;
}

int collect_systems(int, bool, fstream &, fstream &)
{
  return EXIT_FAILURE;
}

#endif
