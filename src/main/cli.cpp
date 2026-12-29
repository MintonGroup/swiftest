// Copyright 2026 The Minton Group at Purdue University
// SPDX-License-Identifier: GPL-3.0-or-later
#include "swiftest_arrow_c.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>
#ifdef _WIN32
#include <process.h>
#define NOMINMAX
#include <windows.h>
#else
#include <unistd.h>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif
#endif

extern "C" int swiftest_param_path(const char *key, int nkey, char *path, int npath);

namespace {
namespace fs = std::filesystem;
using namespace std;
using Id = int32_t;
using Offset = int64_t;
using Strings = vector<string>;
constexpr int width = 32; // NAMELEN
string trim(const string &);
void check(int rc) {
  if (rc) {
    char message[1024] = {};
    swiftest_arrow_last_error(message, sizeof message);
    throw runtime_error(trim(string(message, sizeof message)));
  }
}

string trim(const string &s) {
  auto start = s.find_first_not_of(" \t\r");
  return start == string::npos ? "" : s.substr(start, s.find_last_not_of(" \t\r") - start + 1);
}

// One physical line per body. Names may contain commas and doubled quotes.
Strings fields(const string &line) {
  Strings result;
  istringstream input(line);
  do {
    input >> ws;
    string value;
    if (input.peek() == '"') {
      input.get();
      while (true) {
        int c = input.get();
        if (c == EOF)
          throw runtime_error("unterminated quoted field");
        if (c == '"') {
          if (input.peek() != '"')
            break;
          input.get();
        }
        value += char(c);
      }
      input >> ws;
      if (!input.eof() && input.get() != ',')
        throw runtime_error("expected comma after quoted field");
    } else
      getline(input, value, ',');
    result.push_back(trim(value));
  } while (!input.eof());
  return result;
}

double number(const string &s) {
  char *end;
  errno = 0;
  double value = strtod(s.c_str(), &end);
  if (s.empty() || *end || errno == ERANGE || !isfinite(value))
    throw runtime_error("invalid number: " + s);
  return value;
}

// Column buffers live through batch_write, including fixed-width UTF-8 staging.
struct Column {
  const char *name;
  int type;
  const void *data;
  vector<char> chars;
  Column(const char *n, const vector<Id> &v) : name(n), type(SWIFTEST_ARROW_INT32), data(v.data()) {}
  Column(const char *n, const vector<Offset> &v) : name(n), type(SWIFTEST_ARROW_INT64), data(v.data()) {}
  Column(const char *n, const vector<double> &v, bool xyz = false)
      : name(n), type(xyz ? SWIFTEST_ARROW_FIXED_LIST_F64 : SWIFTEST_ARROW_FLOAT64), data(v.data()) {}
  Column(const char *n, const Strings &v)
      : name(n), type(SWIFTEST_ARROW_UTF8), data(nullptr), chars(width * v.size(), ' ') {
    for (size_t i = 0; i < v.size(); ++i)
      copy_n(v[i].data(), min(v[i].size(), size_t(width)), chars.data() + width * i);
  }
};

void write_table(const fs::path &path, Offset count, initializer_list<Column> cols) {
  void *raw = nullptr;
  check(swiftest_arrow_schema_new(int(cols.size()), &raw));
  unique_ptr<void, decltype(&swiftest_arrow_schema_free)> schema(raw, swiftest_arrow_schema_free);
  int i = 0;
  for (auto &c : cols)
    check(swiftest_arrow_schema_set_col(raw, i++, c.name, c.type,
                                        c.type == SWIFTEST_ARROW_FIXED_LIST_F64 ? 3 : 1));
  void *writer = nullptr;
  check(swiftest_arrow_writer_open(path.string().c_str(), raw, SWIFTEST_ARROW_MODE_REPLACE, &writer));
  unique_ptr<void, decltype(&swiftest_arrow_writer_close)> handle(writer, swiftest_arrow_writer_close);
  if (count) {
    check(swiftest_arrow_batch_begin(writer, count));
    i = 0;
    for (auto &c : cols) {
      switch (c.type) {
      case SWIFTEST_ARROW_INT32:
        check(swiftest_arrow_batch_set_int32(writer, i, static_cast<const Id *>(c.data), count));
        break;
      case SWIFTEST_ARROW_INT64:
        check(swiftest_arrow_batch_set_int64(writer, i, static_cast<const Offset *>(c.data), count));
        break;
      case SWIFTEST_ARROW_UTF8:
        check(swiftest_arrow_batch_set_utf8_fixed(writer, i, c.chars.data(), width, count));
        break;
      default:
        check(swiftest_arrow_batch_set_double(writer, i, static_cast<const double *>(c.data), count));
      }
      ++i;
    }
    check(swiftest_arrow_batch_write(writer));
  }
  check(swiftest_arrow_writer_close(handle.release()));
}

struct States {
  vector<Id> ids;
  vector<double> gm, mass, radius, r, v;
  void add(Id id, const vector<double> &values, double gu) {
    ids.push_back(id);
    gm.push_back(values[0]);
    mass.push_back(values[0] / gu);
    radius.push_back(values[1]);
    r.insert(r.end(), values.begin() + 2, values.begin() + 5);
    v.insert(v.end(), values.begin() + 5, values.end());
  }
};

struct Units {
  double mu = 1.988409870698051e30, du = 149597870700., tu = 31557600.;
};
void initialize(const string &source, const fs::path &dest, double epoch, Units units) {
  auto [mu, du, tu] = units;
  if (mu <= 0 || du <= 0 || tu <= 0)
    throw runtime_error("unit scales must be positive");
  double gu = 6.6743e-11 * mu * tu * tu / (du * du * du);
  if (!isfinite(gu) || gu <= 0)
    throw runtime_error("invalid unit scales");
  ifstream in(source);
  if (!in)
    throw runtime_error("cannot open " + source);
  string line;
  Strings header = {"name", "Gmass", "radius", "x", "y", "z", "vx", "vy", "vz"};
  if (!getline(in, line) || fields(line) != header)
    throw runtime_error("expected name,Gmass,radius,x,y,z,vx,vy,vz");
  States all, pl, tp;
  Strings names, types;
  set<string> seen;
  int row = 1;
  while (getline(in, line)) {
    ++row;
    if (trim(line).empty())
      continue;
    try {
      if (line.find('\0') != string::npos)
        throw runtime_error("embedded NUL");
      auto f = fields(line);
      if (f.size() != header.size())
        throw runtime_error("expected nine columns");
      if (f[0].empty() || f[0].size() > width || !seen.insert(f[0]).second)
        throw runtime_error("empty, duplicate or overlong name");
      vector<double> values;
      transform(f.begin() + 1, f.end(), back_inserter(values), number);
      if (values[0] < 0 || values[1] < 0)
        throw runtime_error("negative Gmass or radius");
      Id id = Id(names.size());
      if (!id) {
        if (values[0] == 0 || any_of(values.begin() + 2, values.end(), [](double x) { return x != 0; }))
          throw runtime_error("first body must have positive Gmass and zero position and velocity");
      } else {
        if (values[2] == 0 && values[3] == 0 && values[4] == 0)
          throw runtime_error("body at central origin");
        if (!values[0] && values[1])
          throw runtime_error("test particles require zero radius");
        (values[0] ? pl : tp).add(id, values, gu);
      }
      names.push_back(f[0]);
      types.push_back(!id ? "Central Body" : values[0] ? "Massive Body" : "Test Particle");
      all.add(id, values, gu);
    } catch (const exception &e) {
      throw runtime_error(source + " line " + to_string(row) + ": " + e.what());
    }
  }
  if (in.bad() || names.size() < 2)
    throw runtime_error("expected a central body and at least one orbiting body");
  if (!fs::create_directory(dest))
    throw runtime_error("destination exists: " + dest.string());
  try {
    vector<Id> zero{0}, npl{Id(pl.ids.size())}, ntp{Id(tp.ids.size())};
    vector<Offset> offset{0};
    vector<double> time{epoch}, scalar{0}, xyz(3);
    write_table(dest / "frames.arrows", 1,
                {{"frame_id", offset},
                 {"time", time},
                 {"npl", npl},
                 {"ntp", ntp},
                 {"pl_offset", offset},
                 {"tp_offset", offset},
                 {"cb_id", zero},
                 {"cb_Gmass", all.gm},
                 {"cb_mass", all.mass},
                 {"cb_radius", all.radius},
                 {"cb_rb", xyz, true},
                 {"cb_vb", xyz, true},
                 {"cb_j2rp2", scalar},
                 {"cb_j4rp4", scalar}});
    vector<Id> status(names.size());
    write_table(dest / "pl_states.arrows", pl.ids.size(),
                {{"id", pl.ids},
                 {"status", status},
                 {"Gmass", pl.gm},
                 {"mass", pl.mass},
                 {"radius", pl.radius},
                 {"rh", pl.r, true},
                 {"vh", pl.v, true}});
    write_table(dest / "tp_states.arrows", tp.ids.size(),
                {{"id", tp.ids}, {"status", status}, {"rh", tp.r, true}, {"vh", tp.v, true}});
    write_table(dest / "bodies.arrows", names.size(),
                {{"id", all.ids},
                 {"name", names},
                 {"particle_type", types},
                 {"status", Strings(names.size(), "ACTIVE")},
                 {"origin_type", Strings(names.size(), "Initial conditions")},
                 {"origin_time", vector<double>(names.size(), epoch)},
                 {"origin_rh", all.r, true},
                 {"origin_vh", all.v, true}});
    ofstream meta;
    meta.exceptions(ios::badbit | ios::failbit);
    meta.open(dest / "metadata.json");
    meta << setprecision(17)
         << R"({"format_version":3,"format":"swiftest-arrow-ipc","in_type":"ARROW","in_form":"XV","MU2KG":)"
         << mu << ",\"DU2M\":" << du << ",\"TU2S\":" << tu << ",\"GU\":" << gu << ",\"t0\":" << epoch
         << "}\n";
    meta.close();
  } catch (...) {
    fs::remove_all(dest);
    throw;
  }
}

struct Reader {
  void *handle = nullptr;
  Offset batch = 0, batches = 0, n = 0;
  explicit Reader(const fs::path &path) {
    int32_t cols;
    check(swiftest_arrow_reader_open(path.string().c_str(), &handle, &batches, &cols));
  }
  Reader(const Reader &) = delete;
  ~Reader() { swiftest_arrow_reader_close(handle); }
  bool next() {
    while (batch < batches) {
      check(swiftest_arrow_reader_read_batch(handle, batch++, &n));
      if (n)
        return true;
    }
    return false;
  }
  vector<Id> ids(const char *name) {
    vector<Id> data(n);
    check(swiftest_arrow_reader_get_int32(handle, name, data.data(), n));
    return data;
  }
  vector<Offset> offsets(const char *name) {
    vector<Offset> data(n);
    check(swiftest_arrow_reader_get_int64(handle, name, data.data(), n));
    return data;
  }
  vector<double> numbers(const char *name, int size = 1) {
    int32_t actual;
    if (!swiftest_arrow_reader_has_col(handle, name, nullptr, &actual) || actual != size)
      throw runtime_error(string("missing or invalid column ") + name + " (use XV or XVEL output)");
    vector<double> data(n * size);
    check(swiftest_arrow_reader_get_double(handle, name, data.data(), n * size));
    return data;
  }
  Strings strings(const char *name) {
    vector<char> data(n * width);
    check(swiftest_arrow_reader_get_utf8_fixed(handle, name, data.data(), width, n));
    Strings result;
    for (Offset i = 0; i < n; ++i)
      result.push_back(trim(string(data.data() + width * i, width)));
    return result;
  }
};

struct Body {
  string name, type;
};
using Registry = map<Id, Body>;
void registry(Registry &bodies, const fs::path &file) {
  Reader reader(file);
  while (reader.next()) {
    auto ids = reader.ids("id");
    auto names = reader.strings("name"), types = reader.strings("particle_type");
    for (size_t i = 0; i < ids.size(); ++i)
      bodies[ids[i]] = {names[i], types[i]};
  }
}

string escape(const string &value) {
  string result = "\"";
  for (char c : value) {
    if (c == '"')
      result += '"';
    result += c;
  }
  return result + '"';
}

struct Csv {
  FILE *file = stdout;
  const Registry &bodies;
  set<Id> selected;
  bool all;
  string destination;
  Csv(const string &path, const Registry &registry, const Strings &names)
      : bodies(registry), all(names.empty()) {
    for (auto &name : names) {
      bool found = false;
      for (auto &[id, b] : bodies)
        if (b.name == name) {
          selected.insert(id);
          found = true;
        }
      if (!found)
        throw runtime_error("no body named " + name);
    }
    if (!path.empty() && path != "-") {
      destination = path;
      file = fopen(path.c_str(), "wx");
      if (!file)
        throw runtime_error(path + ": " + strerror(errno));
    }
  }
  ~Csv() {
    if (file != stdout) {
      fclose(file);
      if (uncaught_exceptions())
        std::remove(destination.c_str());
    }
  }
  void row(double time, Id id, const double *r, const double *v) {
    if (!all && !selected.count(id))
      return;
    if (!bodies.count(id))
      throw runtime_error("unregistered id " + to_string(id));
    if (fprintf(file, "%.17g,%d,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", time, id,
                escape(bodies.at(id).name).c_str(), r[0], r[1], r[2], v[0], v[1], v[2]) < 0)
      throw runtime_error("cannot write CSV");
  }
};

// Frame and state batches need not align. Keep just one state batch per stream.
struct Cursor {
  Reader stream;
  Offset start = 0;
  vector<Id> ids;
  vector<double> r, v;
  explicit Cursor(const fs::path &path) : stream(path) {}
  void emit(Csv &csv, double time, Offset offset, Id count) {
    if (count < 0 || offset < start)
      throw runtime_error("invalid state range");
    while (count > 0) {
      while (offset - start >= stream.n) {
        start += stream.n;
        if (!stream.next())
          throw runtime_error("state stream shorter than frame index");
        ids = stream.ids("id");
        r = stream.numbers("rh", 3);
        v = stream.numbers("vh", 3);
      }
      auto i = offset - start;
      csv.row(time, ids[i], &r[3 * i], &v[3 * i]);
      ++offset;
      --count;
    }
  }
};

struct Frames {
  Reader reader;
  size_t i = 0;
  vector<double> times;
  vector<Id> ntp, npl, cb;
  vector<Offset> tp, pl;
  bool shard;
  Frames(const fs::path &path, bool part = false) : reader(path), shard(part) {}
  bool next() {
    if (i < times.size()) {
      ++i;
      return true;
    }
    if (!reader.next())
      return false;
    times = reader.numbers("time");
    ntp = reader.ids("ntp");
    tp = reader.offsets("tp_offset");
    if (!shard) {
      npl = reader.ids("npl");
      pl = reader.offsets("pl_offset");
      cb = reader.ids("cb_id");
    }
    i = 1;
    return true;
  }
};

struct Shard {
  Frames frames;
  Cursor states;
  Shard(const fs::path &dir, const string &suffix)
      : frames(dir / ("tp_frames" + suffix), true), states(dir / ("tp_states" + suffix)) {}
};

void analyze(const fs::path &dir, const string &mode, const Strings &names, const string &output) {
  Registry bodies;
  registry(bodies, dir / "bodies.arrows");
  vector<unique_ptr<Shard>> shards;
  for (auto &entry : fs::directory_iterator(dir)) {
    auto file = entry.path().filename().string();
    if (file.find("tp_frames.part_") == 0 && entry.path().extension() == ".arrows") {
      auto suffix = file.substr(strlen("tp_frames"));
      registry(bodies, dir / ("bodies_tp" + suffix));
      shards.push_back(make_unique<Shard>(dir, suffix));
    }
  }
  Csv csv(output, bodies, names);
  if (mode == "--list") {
    fprintf(csv.file, "id,name,particle_type\n");
    for (auto &[id, b] : bodies)
      fprintf(csv.file, "%d,%s,%s\n", id, escape(b.name).c_str(), escape(b.type).c_str());
  } else {
    Frames frames(dir / "frames.arrows");
    Cursor planets(dir / "pl_states.arrows");
    unique_ptr<Cursor> particles;
    if (shards.empty())
      particles = make_unique<Cursor>(dir / "tp_states.arrows");
    fprintf(csv.file, "time,id,name,x,y,z,vx,vy,vz\n");
    bool more = frames.next();
    if (!more)
      throw runtime_error("no output frames");
    while (more) {
      auto i = frames.i - 1;
      auto time = frames.times[i];
      for (auto &s : shards) {
        auto &f = s->frames;
        if (!f.next() || f.times[f.i - 1] != time)
          throw runtime_error("inconsistent coarray frame times");
      }
      if (mode == "--left" &&
          (frames.i < frames.times.size() || frames.reader.batch < frames.reader.batches)) {
        more = frames.next();
        continue;
      }
      const double zero[3] = {};
      csv.row(time, frames.cb[i], zero, zero);
      planets.emit(csv, time, frames.pl[i], frames.npl[i]);
      if (particles)
        particles->emit(csv, time, frames.tp[i], frames.ntp[i]);
      for (auto &s : shards) {
        auto &f = s->frames;
        s->states.emit(csv, time, f.tp[f.i - 1], f.ntp[f.i - 1]);
      }
      more = frames.next();
    }
  }
  if (fflush(csv.file) || ferror(csv.file))
    throw runtime_error("cannot write CSV");
}

// The place of a classic key in param.yaml, from the table that the solver reads the file with.
string yaml_path(const string &key) {
  char path[96] = {};
  if (swiftest_param_path(key.c_str(), int(key.size()), path, int(sizeof path)))
    throw runtime_error("unknown parameter: " + key +
                        ". swiftest-migrate from the Swiftest Python package converts the settings of extensions");
  return path;
}

// Convert a classic parameter file to the nested YAML that the solver and Python read.
void migrate_param(fs::path source) {
  if (fs::is_directory(source))
    source /= "param.in";
  ifstream in(source);
  if (!in || source.extension() != ".in")
    throw runtime_error("expected a classic .in file: " + source.string());
  string line;
  map<string, string> settings; // By path, which brings the settings of each group together
  while (getline(in, line)) {
    line = trim(line.substr(0, line.find_first_of("!#")));
    if (line.empty())
      continue;
    auto pos = line.find_first_of(" \t");
    if (pos == string::npos)
      throw runtime_error("missing parameter value: " + line);
    string key = line.substr(0, pos), value = trim(line.substr(pos));
    for (char &c : key)
      c = char(tolower(static_cast<unsigned char>(c)));
    if (key.find_first_not_of("abcdefghijklmnopqrstuvwxyz0123456789_") != string::npos)
      throw runtime_error("invalid parameter: " + key);
    ostringstream yaml;
    if (key == "seed") {
      istringstream fields(value);
      int n;
      if (!(fields >> n) || n < 0)
        throw runtime_error("invalid seed count");
      yaml << "[";
      int item;
      for (int i = 0; i < n; ++i) {
        if (!(fields >> item))
          throw runtime_error("invalid seed");
        yaml << (i ? ", " : "") << item;
      }
      fields >> ws;
      if (!fields.eof())
        throw runtime_error("unexpected seed values");
      yaml << "]";
    } else if (key == "chk_qmin_range" || key == "ext_pert_direct") {
      istringstream fields(value);
      yaml << "[";
      string item;
      for (bool more = false; fields >> item; more = true)
        yaml << (more ? ", " : "") << item;
      yaml << "]";
    } else if (value.find_first_of("'\"") != string::npos)
      throw runtime_error("unsupported quoted value: " + value);
    else if (value.find_first_not_of("0123456789+-eE.") == string::npos)
      yaml << value;
    else if (value == "YES" || value == "NO" || value == "T" || value == "F")
      yaml << ((value == "YES" || value == "T") ? "true" : "false");
    else
      yaml << "'" << value << "'";
    if (!settings.emplace(yaml_path(key), yaml.str()).second)
      throw runtime_error("duplicate parameter: " + key);
  }
  if (in.bad() || settings.empty())
    throw runtime_error("cannot read parameters");
  ostringstream yaml;
  string previous;
  for (auto &[path, value] : settings) {
    size_t depth = 0, first = 0;
    for (auto dot = path.find('.'); dot != string::npos; dot = path.find('.', first)) {
      if (previous.compare(0, dot + 1, path, 0, dot + 1))
        yaml << string(2 * depth, ' ') << path.substr(first, dot - first) << ":\n";
      ++depth;
      first = dot + 1;
    }
    yaml << string(2 * depth, ' ') << path.substr(first) << ": " << value << "\n";
    previous = path;
  }
  auto target = source.replace_extension(".yaml").string();
  FILE *out = fopen(target.c_str(), "wx");
  if (!out)
    throw runtime_error(target + ": " + strerror(errno));
  int rc = fputs(yaml.str().c_str(), out);
  if (fclose(out) || rc < 0)
    throw runtime_error("cannot write " + target);
}

fs::path executable(const string &arg) {
#ifdef _WIN32
  wchar_t path[32768];
  if (GetModuleFileNameW(nullptr, path, 32768))
    return path;
#elif defined(__APPLE__)
  char path[4096];
  uint32_t size = sizeof path;
  if (!_NSGetExecutablePath(path, &size))
    return fs::canonical(path);
#elif defined(__linux__)
  return fs::read_symlink("/proc/self/exe");
#endif
  return fs::absolute(arg);
}

// Pass argv directly, preserving whitespace and the worker's exit status.
int launch(const Strings &args) {
  bool caf = args[1] == "--coarray";
  string worker = caf ? "swiftest_caf" : "swiftest-migrate";
#ifdef _WIN32
  worker += ".exe";
#endif
  auto sibling = executable(args[0]).parent_path() / worker;
  if (fs::exists(sibling))
    worker = sibling.string();
  else if (caf)
    throw runtime_error("coarray support is not installed (build with USE_COARRAY=ON)");
  vector<char *> argv{worker.data()};
  for (size_t i = 2; i < args.size(); ++i)
    argv.push_back(const_cast<char *>(args[i].c_str()));
  argv.push_back(nullptr);
#ifdef _WIN32
  auto status = _spawnvp(_P_WAIT, worker.c_str(), argv.data());
  if (status >= 0)
    return int(status);
#else
  execvp(worker.c_str(), argv.data());
#endif
  if (!caf)
    throw runtime_error(
        "cannot launch swiftest-migrate. Install the Swiftest Python package for legacy dataset migration");
  throw runtime_error("cannot launch " + worker + ": " + strerror(errno));
}

int run(const Strings &args) {
  auto mode = args[1];
  if (mode == "--migrate" && args.size() == 4 && args[2] == "--param" && args[3][0] != '-') {
    migrate_param(args[3]);
    return 0;
  }
  if (mode == "--coarray" || mode == "--migrate") {
    if (args.size() < 3)
      throw runtime_error("missing arguments for " + mode);
    return launch(args);
  }
  if (mode != "--init" && mode != "--list" && mode != "--left" && mode != "--follow")
    throw runtime_error("unknown option " + mode + " (see --help)");
  string input, output;
  Strings names;
  double epoch = 0;
  Units units;
  set<string> options;
  size_t i = mode == "--follow" ? 1 : 2;
  auto value = [&]() {
    if (i >= args.size() || args[i].find("--") == 0)
      throw runtime_error("missing value after " + args[i - 1]);
    return args[i++];
  };
  if (mode == "--init")
    input = value();
  while (i < args.size()) {
    auto flag = args[i++];
    if (flag != "--follow" && !options.insert(flag).second)
      throw runtime_error("duplicate " + flag);
    if (flag == "--output" && output.empty())
      output = value();
    else if (flag == "--input" && input.empty())
      input = value();
    else if (flag == "--follow" && mode == flag)
      names.push_back(value());
    else if (flag == "--units" && mode == "--init")
      units = {number(value()), number(value()), number(value())};
    else if (flag == "--t0" && mode == "--init")
      epoch = number(value());
    else
      throw runtime_error("unexpected argument " + flag);
  }
  if (mode == "--init")
    initialize(input, output.empty() ? "init_cond.swiftest" : output, epoch, units);
  else
    analyze(input.empty() ? "data.swiftest" : input, mode, names, output);
  return 0;
}
} // namespace

extern "C" int swiftest_cli(int argc, int stride, const char *data) {
  try {
    Strings args;
    for (int i = 0; i < argc; ++i)
      args.emplace_back(data + size_t(i) * stride);
    return run(args);
  } catch (const std::exception &e) {
    std::cerr << "swiftest: " << e.what() << '\n';
    return 1;
  }
}
