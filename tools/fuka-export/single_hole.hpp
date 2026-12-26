// A single black hole from FUKA 3.0 (codes/FUKA/BH): see single_hole.cpp.
#pragma once
#include <string>

// Whether ID.info describes a single black hole (its first section is `bh`).
bool is_single_hole(const std::string& info);
// Evaluates the hole at the points and writes the values file; the program's exit code.
int export_single_hole(const std::string& info, const std::string& points, const std::string& values, int jobs);
