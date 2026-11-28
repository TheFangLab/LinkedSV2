// Read-only memory-mapped arrays of plain records in scratch files (as numpy.memmap in LinkedSV 1.4): large
// per-read tables stay in the page cache instead of the process heap.
#pragma once
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

namespace lsv {

template <typename T>
class Mapped {
public:
    Mapped() = default;
    Mapped(const Mapped &) = delete;
    Mapped &operator=(const Mapped &) = delete;
    Mapped(Mapped &&o) noexcept { swap(o); }
    Mapped &operator=(Mapped &&o) noexcept { if (this != &o) { reset(); swap(o); } return *this; }
    ~Mapped() { reset(); }

    // map the first n records of `path` (n < 0: the whole file)
    void open(const std::string &path, int64_t n = -1) {
        reset();
        int fd = ::open(path.c_str(), O_RDONLY);
        if (fd < 0) {
            if (n == 0) return;
            throw std::runtime_error("cannot open scratch file " + path + ": " + std::strerror(errno));
        }
        struct stat st;
        fstat(fd, &st);
        int64_t avail = st.st_size / (int64_t)sizeof(T);
        n_ = n < 0 ? avail : n;
        if (n_ > avail) { ::close(fd); throw std::runtime_error("scratch file too short: " + path); }
        if (n_ > 0) {
            void *p = mmap(nullptr, (size_t)n_ * sizeof(T), PROT_READ, MAP_SHARED, fd, 0);
            if (p == MAP_FAILED) { ::close(fd); throw std::runtime_error("cannot map scratch file " + path); }
            p_ = static_cast<const T *>(p);
        }
        ::close(fd);
    }
    // take ownership of records held in memory (small tables, or results re-ordered in memory)
    void assign(std::vector<T> &&v) { reset(); own_ = std::move(v); n_ = (int64_t)own_.size(); p_ = own_.data(); }

    int64_t size() const { return n_; }
    bool empty() const { return n_ == 0; }
    const T &operator[](int64_t i) const { return p_[i]; }
    const T *data() const { return p_; }
    const T *begin() const { return p_; }
    const T *end() const { return p_ + n_; }

    void reset() {
        if (p_ && own_.empty() && n_ > 0) munmap(const_cast<T *>(p_), (size_t)n_ * sizeof(T));
        p_ = nullptr;
        n_ = 0;
        own_.clear();
        own_.shrink_to_fit();
    }

private:
    void swap(Mapped &o) {
        std::swap(p_, o.p_);
        std::swap(n_, o.n_);
        own_.swap(o.own_);
        if (!own_.empty()) p_ = own_.data();
        if (!o.own_.empty()) o.p_ = o.own_.data();
    }
    const T *p_ = nullptr;
    int64_t n_ = 0;
    std::vector<T> own_;
};

// write records to a binary file
template <typename T>
void write_records(const std::string &path, const T *p, int64_t n, const char *mode = "wb") {
    FILE *f = std::fopen(path.c_str(), mode);
    if (!f) throw std::runtime_error("cannot write scratch file " + path);
    if (n > 0 && std::fwrite(p, sizeof(T), (size_t)n, f) != (size_t)n) {
        std::fclose(f);
        throw std::runtime_error("write error on scratch file " + path + " (disk full?)");
    }
    if (std::fclose(f) != 0) throw std::runtime_error("write error on scratch file " + path);
}

template <typename T>
std::vector<T> read_records(const std::string &path, int64_t n) {
    std::vector<T> v;
    if (n <= 0) return v;
    v.resize(n);
    FILE *f = std::fopen(path.c_str(), "rb");
    if (!f || std::fread(v.data(), sizeof(T), (size_t)n, f) != (size_t)n) {
        if (f) std::fclose(f);
        throw std::runtime_error("cannot read scratch file " + path);
    }
    std::fclose(f);
    return v;
}

}  // namespace lsv
