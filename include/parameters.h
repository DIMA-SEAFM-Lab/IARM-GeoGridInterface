#ifndef PARAMETERS_H
#define PARAMETERS_H

#include <string>
#include <vector>

class Parameters {
public:
    // File paths
    std::string path_for_run;     // case directory (defaults to the config file directory)
    std::string mesh_file_name;   // base name of the output files (default "Rotor")
    std::string gmsh_executable;  // gmsh binary used to mesh the .geo file (default "gmsh")
    std::string airfoils_path;
    std::string sections_path;

    // Mesh parameters
    double offset_distance;
    double shift_inlet_outlet;
    int N_points_inlet;
    int LETE_2_farField;
    int N_points_far_out;
    int NpointsVertical;
    int NpointsTE;
    int NpointsRadial;

    double dx_airfoil;
    double dx_wake;
    double wake_length;

    double firstLayerThickness_y;
    double firstLayerThickness_TE;
    double firstLayerThickness_LE;
    double firstLayerThickness_wake;
    double firstLayerThickness_farfield;

    double h;
    int Nb;          // number of blades
    int NzoneTotal;

    int full_3D;
    bool full_3D_mesh;
    bool tip_gap;
    int tip_gap_;
    double tip_gap_height;
    double hub_BL;

    double relaxation_of_factor_outline;

    // Constructor: Default values
    Parameters()
        : mesh_file_name("Rotor"), gmsh_executable("gmsh"),
          offset_distance(0.025), shift_inlet_outlet(1),
          N_points_inlet(20), LETE_2_farField(25), N_points_far_out(15),
          NpointsVertical(15), NpointsTE(7), NpointsRadial(7),
          dx_airfoil(0.01), dx_wake(0.005), wake_length(0.025),
          firstLayerThickness_y(0.0005), firstLayerThickness_TE(0.002),
          firstLayerThickness_LE(0.002), firstLayerThickness_wake(0.002),
          firstLayerThickness_farfield(0.005),
          h(0.6), Nb(0), NzoneTotal(3), full_3D(1),
          tip_gap_(0),tip_gap_height(0.0),hub_BL(0.0),relaxation_of_factor_outline(1.0){}

    // Load parameters from a "key = value" file. Returns false on error.
    bool loadFromFile(const std::string& filename);
};

#endif // PARAMETERS_H