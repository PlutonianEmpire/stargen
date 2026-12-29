#ifndef PAK_H
#define PAK_H

#include <ctime>
#include <fstream>
#include <string>
#include <vector>

using namespace std;

/*--------------------------------------------------------------------------*/
/* Writes a .pak for SpaceEngine, which is a .zip with another name. The    */
/* files in it aren't compressed, so this needs no library.                 */
/*--------------------------------------------------------------------------*/

class pak_writer
{
private:
  struct entry
  {
    string name;
    unsigned long crc;
    unsigned long size;
    unsigned long offset;
  };
  string path;
  ofstream the_file;
  vector<entry> entries;
  unsigned long long length;	// so far, in bytes
  unsigned int dos_date;
  unsigned int dos_time;
  void put(const string &bytes);
  string details(const entry &an_entry);
  string temporary() { return path + ".tmp"; }
public:
  pak_writer() : length(0), dos_date(0), dos_time(0) {}
  bool is_open() { return the_file.is_open(); }
  // The file only gets its real name in close(). These are false when something goes wrong.
  bool open(string new_path);
  bool add(string name, const string &text);
  bool close();
  bool is_full();		// a zip can have 65535 files, and SpaceEngine wants less than 4 GB
};

// Whether the first file in a .pak starts with this
bool pak_starts_with(string path, string text);

#endif
