#include "parameters.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <filesystem>

// Trim whitespace from both ends of a string
static std::string trim(const std::string& str) {
    size_t first = str.find_first_not_of(" \t\r");
    if (first == std::string::npos) return "";
    size_t last = str.find_last_not_of(" \t\r");
    return str.substr(first, (last - first + 1));
}

// Clean a value: drop trailing ';', inline '%' comments and quotes
static std::string cleanValue(const std::string& raw) {
    std::string val = raw;
    size_t pct = val.find('%');
    if (pct != std::string::npos) val = val.substr(0, pct);
    val = trim(val);
    while (!val.empty() && val.back() == ';') val.pop_back();
    val = trim(val);
    if (val.size() >= 2 && (val.front() == '"' || val.front() == '\'') && val.back() == val.front())
        val = val.substr(1, val.size() - 2);
    return val;
}

bool Parameters::loadFromFile(const std::string& filename) {
    std::ifstream file(filename);
    std::string line;

    if (!file.is_open()) {
        std::cerr << "Error: Unable to open config file: " << filename << std::endl;
        return false;
    }

    int lineNumber = 0;
    try {
        while (std::getline(file, line)) {
            ++lineNumber;
            line = trim(line);

            // Skip empty lines and comments ('%' or '//')
            if (line.empty() || line[0] == '%' || line.substr(0, 2) == "//") continue;

            size_t pos = line.find('=');
            if (pos == std::string::npos) continue;

            std::string key = trim(line.substr(0, pos));
            std::string value = cleanValue(line.substr(pos + 1));

            if (key == "path_for_run") path_for_run = value;
            else if (key == "mesh_file_name") mesh_file_name = value;
            else if (key == "gmsh_executable") gmsh_executable = value;
            else if (key == "offset_distance") offset_distance = std::stod(value);
            else if (key == "shift_inlet_outlet") shift_inlet_outlet = std::stod(value);
            else if (key == "N_points_inlet") N_points_inlet = std::stoi(value);
            else if (key == "LETE_2_farField") LETE_2_farField = std::stoi(value);
            else if (key == "N_points_far_out") N_points_far_out = std::stoi(value);
            else if (key == "NpointsVertical") NpointsVertical = std::stoi(value);
            else if (key == "NpointsTE") NpointsTE = std::stoi(value);
            else if (key == "NpointsRadial") NpointsRadial = std::stoi(value);
            else if (key == "dx_airfoil") dx_airfoil = std::stod(value);
            else if (key == "dx_wake") dx_wake = std::stod(value);
            else if (key == "wake_length") wake_length = std::stod(value);
            else if (key == "firstLayerThickness_y") firstLayerThickness_y = std::stod(value);
            else if (key == "firstLayerThickness_TE") firstLayerThickness_TE = std::stod(value);
            else if (key == "firstLayerThickness_LE") firstLayerThickness_LE = std::stod(value);
            else if (key == "firstLayerThickness_wake") firstLayerThickness_wake = std::stod(value);
            else if (key == "firstLayerThickness_farfield") firstLayerThickness_farfield = std::stod(value);
            else if (key == "h") h = std::stod(value);
            else if (key == "Nb") Nb = std::stoi(value);
            else if (key == "NzoneTotal") NzoneTotal = std::stoi(value);
            else if (key == "full_3D") full_3D = std::stoi(value);
            else if (key == "tip_gap") tip_gap_ = std::stoi(value);
            else if (key == "tip_gap_height") tip_gap_height = std::stod(value);
            else if (key == "hub_BL") hub_BL = std::stod(value);
            else if (key == "relaxation_of_factor_outline") relaxation_of_factor_outline = std::stod(value);
            else std::cerr << "Warning: unknown key '" << key << "' in " << filename
                           << " (line " << lineNumber << "), ignored." << std::endl;
        }
    } catch (const std::exception&) {
        std::cerr << "Error: invalid value in " << filename << " at line " << lineNumber
                  << ": " << line << std::endl;
        return false;
    }
    file.close();

    // The case directory defaults to the directory that contains the config file;
    // a relative path_for_run is taken relative to that directory.
    std::filesystem::path configDir = std::filesystem::absolute(filename).parent_path();
    if (path_for_run.empty())
        path_for_run = configDir.string();
    else if (std::filesystem::path(path_for_run).is_relative())
        path_for_run = (configDir / path_for_run).lexically_normal().string();
    if (path_for_run.back() != '/') path_for_run += '/';
    airfoils_path = path_for_run + "Airfoils/";
    sections_path = airfoils_path + "sections/";

    full_3D_mesh = (full_3D == 1);
    tip_gap = (tip_gap_ == 1);

    // Basic sanity checks
    bool ok = true;
    if (Nb < 2) {
        std::cerr << "Error: Nb (number of blades) must be >= 2." << std::endl;
        ok = false;
    }
    if (NzoneTotal < 3) {
        std::cerr << "Error: NzoneTotal must be >= 3." << std::endl;
        ok = false;
    }
    return ok;
}
