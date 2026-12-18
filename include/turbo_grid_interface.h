#ifndef TURBO_GRID_INTERFACE_H
#define TURBO_GRID_INTERFACE_H

#include <string>

// Builds the rotor .geo file from the case described in `config_file`, runs
// gmsh on it and writes the full-annulus VTK mesh.
// Returns 0 on success, non-zero on error.
int turbo_grid_interface(const std::string& config_file);

#endif // TURBO_GRID_INTERFACE_H
