#include <cstdio>
#include "pak.h"

using namespace std;

/*--------------------------------------------------------------------------*/
/* The layout is that of PKWARE's APPNOTE.TXT, sections 4.3.7, 4.3.12 and   */
/* 4.3.16: each file after its header, then a list of them all, and a       */
/* record that says where the list is.                                      */
/*--------------------------------------------------------------------------*/

#define PAK_HEADER_SIZE	30
#define PAK_MOST_FILES	60000
#define PAK_MOST_BYTES	3000000000ULL

static string number(unsigned long value, int bytes)
{
  string text;
  for (int i = 0; i < bytes; i++)
  {
    text += (char)((value >> (8 * i)) & 0xFF);
  }
  return text;
}

static unsigned long crc_of(const string &text)
{
  static vector<unsigned long> table;
  if (table.empty())
  {
    for (unsigned long i = 0; i < 256; i++)
    {
      unsigned long value = i;
      for (int bit = 0; bit < 8; bit++)
      {
	value = value & 1 ? (value >> 1) ^ 0xEDB88320UL : value >> 1;
      }
      table.push_back(value);
    }
  }
  unsigned long crc = 0xFFFFFFFFUL;
  for (char letter : text)
  {
    crc = table[(crc ^ (unsigned char)letter) & 0xFF] ^ (crc >> 8);
  }
  return crc ^ 0xFFFFFFFFUL;
}

void pak_writer::put(const string &bytes)
{
  the_file.write(bytes.data(), bytes.length());
  length += bytes.length();
}

// What the header of a file and the list have in common
string pak_writer::details(const entry &an_entry)
{
  return number(10, 2) + number(0, 2) + number(0, 2)	// version, flags and method (stored)
    + number(dos_time, 2) + number(dos_date, 2) + number(an_entry.crc, 4)
    + number(an_entry.size, 4) + number(an_entry.size, 4)
    + number(an_entry.name.length(), 2) + number(0, 2);
}

bool pak_writer::open(string new_path)
{
  // SpaceEngine uses the newest of two files with the same name, so the date matters
  const time_t now = time(NULL);
  const tm *const local = localtime(&now);
  dos_date = ((local->tm_year - 80) << 9) | ((local->tm_mon + 1) << 5) | local->tm_mday;
  dos_time = (local->tm_hour << 11) | (local->tm_min << 5) | (local->tm_sec / 2);
  path = new_path;
  length = 0;
  entries.clear();
  the_file.clear();
  the_file.open(temporary().c_str(), ios::binary | ios::trunc);
  return the_file.is_open();
}

bool pak_writer::add(string name, const string &text)
{
  entry next;
  next.name = name;
  next.crc = crc_of(text);
  next.size = text.length();
  next.offset = length;
  put("PK\x03\x04" + details(next) + name);
  put(text);
  entries.push_back(next);
  return the_file.good();
}

bool pak_writer::close()
{
  const unsigned long long start = length;
  for (const entry &an_entry : entries)
  {
    put("PK\x01\x02" + number(20, 2) + details(an_entry) + number(0, 2) + number(0, 2) + number(0, 2) + number(0, 4) + number(an_entry.offset, 4) + an_entry.name);
  }
  put("PK\x05\x06" + number(0, 2) + number(0, 2) + number(entries.size(), 2) + number(entries.size(), 2) + number(length - start, 4) + number(start, 4) + number(0, 2));
  the_file.close();
  if (!the_file)
  {
    remove(temporary().c_str());
    return false;
  }
  remove(path.c_str());	// Windows doesn't rename over another file
  return rename(temporary().c_str(), path.c_str()) == 0;
}

bool pak_writer::is_full()
{
  return entries.size() >= PAK_MOST_FILES || length >= PAK_MOST_BYTES;
}

bool pak_starts_with(string path, string text)
{
  ifstream the_file(path.c_str(), ios::binary);
  string header(PAK_HEADER_SIZE, '\0');
  if (!the_file.read(&header[0], PAK_HEADER_SIZE) || header.compare(0, 4, "PK\x03\x04") != 0)
  {
    return false;
  }
  the_file.ignore((unsigned char)header[26] + (256 * (unsigned char)header[27]));
  string start(text.length(), '\0');
  return the_file.read(&start[0], start.length()) && start == text;
}
