#include "util.h"

#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdarg>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <dirent.h>
#include <mutex>
#include <sys/resource.h>
#include <sys/stat.h>
#include <sys/time.h>
#include <unistd.h>

#include "zlib.h"

namespace lsv {

// ---------------------------------------------------------------- logging
namespace {
std::mutex g_log_mutex;
LogLevel g_level = LogLevel::INFO;
FILE *g_logfile = nullptr;

const char *level_name(LogLevel l) {
    switch (l) {
        case LogLevel::DEBUG: return "DEBUG";
        case LogLevel::INFO: return "INFO";
        case LogLevel::WARNING: return "WARNING";
        default: return "ERROR";
    }
}
}  // namespace

void log_setup(LogLevel level, const std::string &logfile) {
    std::lock_guard<std::mutex> lk(g_log_mutex);
    g_level = level;
    if (g_logfile) { std::fclose(g_logfile); g_logfile = nullptr; }
    if (!logfile.empty()) g_logfile = std::fopen(logfile.c_str(), "a");
}

LogLevel parse_log_level(const std::string &s) {
    if (s == "DEBUG") return LogLevel::DEBUG;
    if (s == "WARNING") return LogLevel::WARNING;
    if (s == "ERROR") return LogLevel::ERROR;
    return LogLevel::INFO;
}

void log_msg(LogLevel level, const std::string &msg) {
    if (static_cast<int>(level) < static_cast<int>(g_level)) return;
    char ts[32];
    std::time_t t = std::time(nullptr);
    std::tm tmv;
    localtime_r(&t, &tmv);
    std::strftime(ts, sizeof ts, "%Y-%m-%d %H:%M:%S", &tmv);
    std::string line = fmt("[%s %.0fMB] %s ", ts, rss_mb(), level_name(level)) + msg + "\n";
    std::lock_guard<std::mutex> lk(g_log_mutex);
    std::fputs(line.c_str(), stderr);
    if (g_logfile) { std::fputs(line.c_str(), g_logfile); std::fflush(g_logfile); }
}

std::string fmt(const char *f, ...) {
    va_list ap;
    va_start(ap, f);
    char buf[1024];
    va_list ap2;
    va_copy(ap2, ap);
    int n = std::vsnprintf(buf, sizeof buf, f, ap);
    va_end(ap);
    std::string out;
    if (n < (int)sizeof buf) {
        out.assign(buf, n > 0 ? n : 0);
    } else {
        out.resize(n + 1);
        std::vsnprintf(&out[0], n + 1, f, ap2);
        out.resize(n);
    }
    va_end(ap2);
    return out;
}

double rss_mb() {
    FILE *f = std::fopen("/proc/self/statm", "r");
    if (!f) return NAN;
    long a = 0, b = 0;
    int n = std::fscanf(f, "%ld %ld", &a, &b);
    std::fclose(f);
    if (n != 2) return NAN;
    return b * (double)sysconf(_SC_PAGESIZE) / 1e6;
}

double peak_rss_mb() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_maxrss / 1024.0;
}

double now_seconds() {
    struct timeval tv;
    gettimeofday(&tv, nullptr);
    return tv.tv_sec + tv.tv_usec * 1e-6;
}

Stage::Stage(const std::string &name, std::vector<std::pair<std::string, double>> *timings)
    : name_(name), timings_(timings), t0_(now_seconds()) {
    LOG_INFO("started: %s", name.c_str());
}

Stage::~Stage() {
    double dt = now_seconds() - t0_;
    if (timings_) timings_->emplace_back(name_, py_round_value(dt, 3));
    LOG_INFO("finished: %s (%.1fs, peak RSS %.0f MB)", name_.c_str(), dt, peak_rss_mb());
}

// ---------------------------------------------------------------- Python-compatible formatting
std::string py_float(double x) {
    if (std::isnan(x)) return "nan";
    if (std::isinf(x)) return x > 0 ? "inf" : "-inf";
    if (x == 0) return std::signbit(x) ? "-0.0" : "0.0";
    // shortest digit string that round-trips (as CPython's repr, dtoa mode 0)
    char buf[40];
    int prec = 1;
    for (; prec <= 17; ++prec) {
        std::snprintf(buf, sizeof buf, "%.*e", prec - 1, x);
        if (std::strtod(buf, nullptr) == x) break;
    }
    // buf = [-]d[.ddd]e[+-]XX
    std::string s(buf);
    bool neg = s[0] == '-';
    if (neg) s.erase(0, 1);
    size_t epos = s.find('e');
    int exp10 = std::atoi(s.c_str() + epos + 1);
    std::string digits;
    for (size_t i = 0; i < epos; ++i)
        if (s[i] != '.') digits += s[i];
    while (digits.size() > 1 && digits.back() == '0') digits.pop_back();
    int decpt = exp10 + 1;   // position of the decimal point relative to the digit string
    std::string out;
    if (decpt <= -4 || decpt > 16) {   // CPython float_repr_style 'short', mode 'r'
        out = digits.substr(0, 1);
        if (digits.size() > 1) out += "." + digits.substr(1);
        char eb[16];
        std::snprintf(eb, sizeof eb, "e%c%02d", exp10 < 0 ? '-' : '+', std::abs(exp10));
        out += eb;
    } else if (decpt <= 0) {
        out = "0." + std::string(-decpt, '0') + digits;
    } else if ((size_t)decpt >= digits.size()) {
        out = digits + std::string(decpt - digits.size(), '0') + ".0";
    } else {
        out = digits.substr(0, decpt) + "." + digits.substr(decpt);
    }
    return neg ? "-" + out : out;
}

double py_round_value(double x, int ndigits) {
    if (!std::isfinite(x)) return x;
    char buf[400];
    std::snprintf(buf, sizeof buf, "%.*f", ndigits, x);   // correctly rounded (round-half-even on the exact value)
    return std::strtod(buf, nullptr);
}

std::string py_round(double x, int ndigits) { return py_float(py_round_value(x, ndigits)); }

std::string py_bool(bool b) { return b ? "True" : "False"; }

std::string json_float(double x) {
    if (std::isnan(x)) return "NaN";
    if (std::isinf(x)) return x > 0 ? "Infinity" : "-Infinity";
    return py_float(x);
}

std::string json_string(const std::string &s) {
    std::string o = "\"";
    char buf[16];
    auto u = [&](unsigned cp) { snprintf(buf, sizeof buf, "\\u%04x", cp); o += buf; };
    for (size_t k = 0; k < s.size();) {
        unsigned char c = (unsigned char)s[k];
        if (c < 0x80) {
            ++k;
            switch (c) {
            case '"': o += "\\\""; break;
            case '\\': o += "\\\\"; break;
            case '\n': o += "\\n"; break;
            case '\r': o += "\\r"; break;
            case '\t': o += "\\t"; break;
            case '\b': o += "\\b"; break;
            case '\f': o += "\\f"; break;
            default:
                if (c < 0x20 || c == 0x7f) u(c); else o += (char)c;   // Python escapes 0x7f with ensure_ascii
            }
            continue;
        }
        // decode one UTF-8 sequence (invalid bytes are written as U+FFFD)
        int n = c >= 0xf0 ? 3 : c >= 0xe0 ? 2 : c >= 0xc0 ? 1 : -1;
        unsigned cp = n == 3 ? c & 0x07 : n == 2 ? c & 0x0f : c & 0x1f;
        bool ok = n > 0 && k + n < s.size();
        for (int j = 1; ok && j <= n; ++j) {
            unsigned char d = (unsigned char)s[k + j];
            if ((d & 0xc0) != 0x80) ok = false; else cp = (cp << 6) | (d & 0x3f);
        }
        if (!ok) { u(0xfffd); ++k; continue; }
        k += n + 1;
        if (cp >= 0x10000) { cp -= 0x10000; u(0xd800 + (cp >> 10)); u(0xdc00 + (cp & 0x3ff)); }
        else u(cp);
    }
    return o + "\"";
}

// ---------------------------------------------------------------- strings and files
std::vector<std::string> split(const std::string &s, char sep) {
    std::vector<std::string> out;
    size_t a = 0;
    for (;;) {
        size_t b = s.find(sep, a);
        if (b == std::string::npos) { out.emplace_back(s.substr(a)); break; }
        out.emplace_back(s.substr(a, b - a));
        a = b + 1;
    }
    return out;
}

std::string join(const std::vector<std::string> &v, const std::string &sep) {
    std::string out;
    for (size_t i = 0; i < v.size(); ++i) {
        if (i) out += sep;
        out += v[i];
    }
    return out;
}

bool starts_with(const std::string &s, const std::string &p) { return s.compare(0, p.size(), p) == 0; }
bool ends_with(const std::string &s, const std::string &p) {
    return s.size() >= p.size() && s.compare(s.size() - p.size(), p.size(), p) == 0;
}

std::string strip(const std::string &s) {
    size_t a = s.find_first_not_of(" \t\r\n\f\v");
    if (a == std::string::npos) return "";
    size_t b = s.find_last_not_of(" \t\r\n\f\v");
    return s.substr(a, b - a + 1);
}

std::string basename(const std::string &path) {
    size_t p = path.find_last_of('/');
    return p == std::string::npos ? path : path.substr(p + 1);
}

std::string abspath(const std::string &path) {
    if (path.empty()) return path;
    std::string p = path;
    if (p[0] != '/') {
        char cwd[PATH_MAX];
        if (!getcwd(cwd, sizeof cwd)) return path;
        p = std::string(cwd) + "/" + p;
    }
    // normalise like os.path.abspath (collapse '.', '..' and repeated '/'; no symlink resolution)
    std::vector<std::string> parts;
    for (const auto &c : split(p, '/')) {
        if (c.empty() || c == ".") continue;
        if (c == "..") { if (!parts.empty()) parts.pop_back(); continue; }
        parts.push_back(c);
    }
    return "/" + join(parts, "/");
}

bool file_exists(const std::string &path) {
    struct stat st;
    return stat(path.c_str(), &st) == 0;
}

bool is_dir(const std::string &path) {
    struct stat st;
    return stat(path.c_str(), &st) == 0 && S_ISDIR(st.st_mode);
}

void make_dirs(const std::string &path) {
    if (path.empty() || is_dir(path)) return;
    size_t p = path.find_last_of('/');
    if (p != std::string::npos && p > 0) make_dirs(path.substr(0, p));
    if (mkdir(path.c_str(), 0777) != 0 && errno != EEXIST)
        throw InputError("cannot create directory " + path + ": " + std::strerror(errno));
}

bool is_writable(const std::string &path) { return access(path.c_str(), W_OK) == 0; }

std::string make_temp_dir(const std::string &parent, const std::string &prefix) {
    std::string tmpl = parent + "/" + prefix + "XXXXXXXX";
    std::vector<char> buf(tmpl.begin(), tmpl.end());
    buf.push_back(0);
    if (!mkdtemp(buf.data())) throw InputError("cannot create a scratch directory in " + parent + ": " + std::strerror(errno));
    return std::string(buf.data());
}

void remove_tree(const std::string &path) {
    struct stat st;
    if (lstat(path.c_str(), &st) != 0) return;
    if (S_ISDIR(st.st_mode)) {
        DIR *d = opendir(path.c_str());
        if (d) {
            while (struct dirent *e = readdir(d)) {
                if (!std::strcmp(e->d_name, ".") || !std::strcmp(e->d_name, "..")) continue;
                remove_tree(path + "/" + e->d_name);
            }
            closedir(d);
        }
        rmdir(path.c_str());
    } else {
        unlink(path.c_str());
    }
}

LineReader::LineReader(const std::string &path) {
    gz_ = gzopen(path.c_str(), "rb");   // reads plain files transparently
    if (!gz_) throw InputError("cannot open " + path);
    gzbuffer((gzFile)gz_, 1 << 18);
}

LineReader::LineReader(const unsigned char *data, size_t size) : from_mem_(true) {
    if (size >= 2 && data[0] == 0x1f && data[1] == 0x8b) {
        z_stream zs;
        std::memset(&zs, 0, sizeof zs);
        if (inflateInit2(&zs, 15 + 32) != Z_OK) throw std::runtime_error("inflateInit2 failed");
        zs.next_in = const_cast<unsigned char *>(data);
        zs.avail_in = (uInt)size;
        std::vector<unsigned char> out(1 << 20);
        int ret;
        do {
            zs.next_out = out.data();
            zs.avail_out = (uInt)out.size();
            ret = inflate(&zs, Z_NO_FLUSH);
            if (ret == Z_STREAM_END && zs.avail_in > 0) {   // concatenated gzip members
                mem_.append((const char *)out.data(), out.size() - zs.avail_out);
                inflateReset(&zs);
                continue;
            }
            if (ret != Z_OK && ret != Z_STREAM_END) { inflateEnd(&zs); throw std::runtime_error("corrupt embedded gzip data"); }
            mem_.append((const char *)out.data(), out.size() - zs.avail_out);
        } while (ret != Z_STREAM_END);
        inflateEnd(&zs);
    } else {
        mem_.assign((const char *)data, size);
    }
}

LineReader::~LineReader() {
    if (gz_) gzclose((gzFile)gz_);
}

bool LineReader::next(std::string &line) {
    line.clear();
    if (from_mem_) {
        if (pos_ >= mem_.size()) return false;
        size_t e = mem_.find('\n', pos_);
        if (e == std::string::npos) { line.assign(mem_, pos_, std::string::npos); pos_ = mem_.size(); }
        else { line.assign(mem_, pos_, e - pos_); pos_ = e + 1; }
        return true;
    }
    char buf[65536];
    bool any = false;
    while (gzgets((gzFile)gz_, buf, sizeof buf)) {
        any = true;
        size_t n = std::strlen(buf);
        if (n && buf[n - 1] == '\n') { line.append(buf, n - 1); return true; }
        line.append(buf, n);
    }
    return any;
}

OutFile::OutFile(const std::string &path) : path_(path) {
    fp_ = std::fopen(path.c_str(), "w");
    if (!fp_) throw InputError("cannot write " + path + ": " + std::strerror(errno));
}

OutFile::~OutFile() {
    if (fp_) std::fclose(fp_);
}

void OutFile::write(const std::string &s) {
    if (std::fwrite(s.data(), 1, s.size(), fp_) != s.size())
        throw std::runtime_error("write error on " + path_ + ": " + std::strerror(errno));
}

void OutFile::close() {
    if (fp_ && std::fclose(fp_) != 0) { fp_ = nullptr; throw std::runtime_error("cannot close " + path_); }
    fp_ = nullptr;
}

}  // namespace lsv
