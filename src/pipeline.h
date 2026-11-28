// LinkedSV pipeline orchestration (port of pipeline.py).
#pragma once
#include <string>

#include "config.h"

namespace lsv {

void run_pipeline(Config &cfg, const std::string &command_line);

}  // namespace lsv
