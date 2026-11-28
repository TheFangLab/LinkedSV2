// Data files embedded in the executable (src/embedded_data.S): looked up by their file name in data/.
#pragma once
#include <cstddef>
#include <string>

namespace lsv {

struct EmbeddedFile {
    const char *name;
    const unsigned char *data;
    size_t size;
};

// nullptr if no such file is embedded
const EmbeddedFile *embedded_file(const std::string &name);

}  // namespace lsv
