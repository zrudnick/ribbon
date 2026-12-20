#pragma once

#include "snowdrop.h"

// Command-line parsing: process_options reads the options into the global
// parameters of the run.

#define VERSION "0.1.2"

namespace snowdrop {
  void process_options(int32_t argc, char *argv[],
                       std::vector<std::string>& in_files);
} // namespace snowdrop
