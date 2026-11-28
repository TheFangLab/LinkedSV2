// Shared helpers: errors, logging (LinkedSV 1.4 log format), Python-compatible number formatting, text files.
#pragma once
#include <cstdint>
#include <cstdio>
#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace lsv {

// ---------------------------------------------------------------- errors
// Problems with the user's input (reported without a stack trace; exit code 1).
struct InputError : std::runtime_error {
    explicit InputError(const std::string &m) : std::runtime_error(m) {}
};

// ---------------------------------------------------------------- logging
enum class LogLevel { DEBUG = 10, INFO = 20, WARNING = 30, ERROR = 40 };
void log_setup(LogLevel level, const std::string &logfile = "");
LogLevel parse_log_level(const std::string &s);
void log_msg(LogLevel level, const std::string &msg);
std::string fmt(const char *f, ...) __attribute__((format(printf, 1, 2)));
#define LOG_DEBUG(...) ::lsv::log_msg(::lsv::LogLevel::DEBUG, ::lsv::fmt(__VA_ARGS__))
#define LOG_INFO(...) ::lsv::log_msg(::lsv::LogLevel::INFO, ::lsv::fmt(__VA_ARGS__))
#define LOG_WARN(...) ::lsv::log_msg(::lsv::LogLevel::WARNING, ::lsv::fmt(__VA_ARGS__))
#define LOG_ERROR(...) ::lsv::log_msg(::lsv::LogLevel::ERROR, ::lsv::fmt(__VA_ARGS__))

double rss_mb();        // current resident memory (MB, 1e6 bytes)
double peak_rss_mb();   // peak resident memory (MB, 1024 kB as Python's resource module on Linux)
double now_seconds();   // wall clock (seconds since the epoch)

// Logs "started: <name>" / "finished: <name> (<s>s, peak RSS <m> MB)" and records the wall time (as log.stage).
class Stage {
public:
    Stage(const std::string &name, std::vector<std::pair<std::string, double>> *timings);
    ~Stage();
private:
    std::string name_;
    std::vector<std::pair<std::string, double>> *timings_;
    double t0_;
};

// ---------------------------------------------------------------- Python-compatible formatting
std::string py_float(double x);           // str(float) / repr(float): shortest round-trip representation
std::string py_round(double x, int ndigits);  // str(round(x, ndigits)) for a float x
double py_round_value(double x, int ndigits); // round(x, ndigits) (correctly rounded, as CPython)
std::string py_bool(bool b);              // "True" / "False"
std::string json_string(const std::string &s);  // json.dumps(str): quoted, escaped, non-ASCII as \uXXXX
std::string json_float(double x);         // json.dumps(float): repr, or NaN / Infinity / -Infinity

// ---------------------------------------------------------------- strings and files
std::vector<std::string> split(const std::string &s, char sep);
std::string join(const std::vector<std::string> &v, const std::string &sep);
bool starts_with(const std::string &s, const std::string &p);
bool ends_with(const std::string &s, const std::string &p);
std::string strip(const std::string &s);
std::string basename(const std::string &path);
std::string abspath(const std::string &path);
bool file_exists(const std::string &path);
bool is_dir(const std::string &path);
void make_dirs(const std::string &path);
bool is_writable(const std::string &path);
std::string make_temp_dir(const std::string &parent, const std::string &prefix);
void remove_tree(const std::string &path);

// Line reader for plain or gzip-compressed text files (and gzip data in memory).
class LineReader {
public:
    explicit LineReader(const std::string &path);
    LineReader(const unsigned char *data, size_t size);   // gzip or plain bytes in memory
    ~LineReader();
    LineReader(const LineReader &) = delete;
    LineReader &operator=(const LineReader &) = delete;
    bool next(std::string &line);    // without the trailing newline
private:
    void *gz_ = nullptr;            // gzFile
    std::string mem_;               // decompressed data when reading from memory
    size_t pos_ = 0;
    bool from_mem_ = false;
};

// Text output file with error checking.
class OutFile {
public:
    explicit OutFile(const std::string &path);
    ~OutFile();
    void write(const std::string &s);
    void close();
    FILE *fp() { return fp_; }
private:
    std::string path_;
    FILE *fp_ = nullptr;
};

}  // namespace lsv
