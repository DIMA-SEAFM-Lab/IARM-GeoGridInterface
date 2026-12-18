#include "turbo_grid_interface.h"
#include "generate_mesh_2D.h"
#include "build_volumes.h"
#include "parameters.h"
#include "sections.h"
#include <iomanip>
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <cstdio>
#include <sstream>
#include <set>
#include <algorithm>
#include <iterator>
#include <cmath>
#include <cstring>
#include <cstdlib>   // std::system
#include <filesystem>

#ifndef IARM_VERSION
#define IARM_VERSION "1.0.0"
#endif
#define AUTHOR "Alessio Castorrini, Valerio Barnabei - Sapienza University of Rome"
#define DATE __DATE__

int turbo_grid_interface(const std::string& config_file) {

    std::cout << "=============================================\n";
    std::cout << "   IARM - Rotor Grid Generator Tool          \n";
    std::cout << "=============================================\n";
    std::cout << "  Author  : " << AUTHOR << "\n";
    std::cout << "  Version : " << IARM_VERSION << "\n";
    std::cout << "  Date    : " << DATE << "\n";
    std::cout << "=============================================\n";
    std::cout << "  Welcome to IARM - Rotor Grid Generator!\n";
    std::cout << "  This tool processes geometry and mesh with gmsh API\n";
    std::cout << "  for CFD simulations of fluid machinery.\n";
    std::cout << "=============================================\n";

    // Load parameters
    Parameters params;
    if (!params.loadFromFile(config_file))
        return 1;
    const std::string filepath = params.path_for_run;  // case directory (ends with '/')
    std::cout << "  Config  : " << config_file << "\n";
    std::cout << "  Case dir: " << filepath << "\n";

    // Output file names (written in the current directory)
    const std::string base     = params.mesh_file_name;
    const std::string geoFile  = base + ".geo";        // gmsh script
    const std::string vtkFile  = base + ".vtk";        // single blade passage
    const std::string vtkZFile = base + "_z.vtk";      // passage with corrected z coordinates
    const std::string vtkFull  = base + "_full.vtk";   // full annulus (Nb passages)

    // Thickness of the boundary-layer zone at hub and tip (default 0.1)
    double hub_BL_thickness = params.hub_BL;
    if (hub_BL_thickness <= 0.0) {
        std::cerr << "Warning: hub_BL not set, the hub boundary layer thickness is set to 0.1" << std::endl;
        hub_BL_thickness = 0.1;
    }

    // Read and interpolate the blade sections
    Sections sections;
    try {
        sections = Sections(filepath, params.NzoneTotal, hub_BL_thickness);
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }

    // Print section data for debugging
    std::cout << "Processed Sections Data:\n";
    for (size_t i = 0; i < sections.sectionData.size(); ++i) {
        auto& sec = sections.sectionData[i];
        std::cout << "Section " << i + 1 << ":\n";
        std::cout << "  LE Shift: (" << sec.leadingEdgeShift[0] << ", " << sec.leadingEdgeShift[1] << ")\n";
        std::cout << "  Angle: " << sec.angle << "\n";
        std::cout << "  Scale Factor: " << sec.scaleFactor << "\n";
        std::cout << "  Radial Height: " << sec.radialHeight << "\n";
    }

    // BC Vectors of index
    std::vector<int> surfsIDs_inlet;
    std::vector<int> surfsIDs_outlet;
    std::vector<int> surfsIDs_blade;
    std::vector<int> surfsIDs_hub;
    std::vector<int> surfsIDs_periodic_LE;
    std::vector<int> surfsIDs_periodic_TE;
    std::vector<int> volIDs;

    // SECTION 1 of the ROTOR
    int point_index_start = 0;
    int initial_line_index = 1;
    int initial_surface_ID = 1;

    auto& data_sect = sections.sectionData[0];
    // define a vector with 11 zeros
    std::vector<int> airfoil_N_points(11, 0);
    bool opencascade = true;
    // Open the .geo output file for writing.
    std::ofstream fid(geoFile);
    if (!fid) {
        std::cerr << "Error opening " << geoFile << " for writing." << std::endl;
        return 1;
    }
   // Call generateMesh2D for the first section.
   Mesh2DOutput out0 = generateMesh2D(data_sect,
                            sections.r_hub_O_c, params.Nb,
                            params.offset_distance,
                            point_index_start,initial_line_index,initial_surface_ID,
                            params.h,params.dx_airfoil,params.wake_length,params.dx_wake,
                            params.firstLayerThickness_LE,params.firstLayerThickness_TE,params.firstLayerThickness_y,params.firstLayerThickness_wake,params.firstLayerThickness_farfield,
                            params.NpointsVertical,params.NpointsTE,params.N_points_inlet,params.LETE_2_farField,
                            1,airfoil_N_points,
                            params.shift_inlet_outlet,params.N_points_far_out,
                            false,
                            0.0,
                            params.relaxation_of_factor_outline,
                            opencascade);
    airfoil_N_points = out0.airfoil_N_points_new;


    // Write the generated geo commands to file.
    fid << out0.geoCommands;
    
    // UPDATE BC lists from surfaces_0
    for (const auto &row : out0.surfaces) {
        for (int surf : row) {
            if (surf >= 0)
                surfsIDs_hub.push_back(surf);
        }
    }
    
    // UPDATE LAST INDICES
    point_index_start = 10000;
    initial_line_index = 10000;
    initial_surface_ID = 10000;
    int start_loops = 0;
    
    // -------------------------------
    bool full_3D = params.full_3D_mesh;
    bool tip_gap = params.tip_gap;
    int finalSection = sections.sectionData.size();
    if(tip_gap)
        finalSection = sections.sectionData.size()-1;
    // -------------------------------
    if (full_3D) {
        for (int step = 0; step < finalSection; ++step) {
            // We add a thin layer of BL to the hub
            bool hub_BL=false;
            if(step==0)
                hub_BL = true;
            else
                hub_BL = false;
            
            auto& data_sect_step = sections.sectionData[step];
            Mesh2DOutput out1 = generateMesh2D(data_sect_step,
                                               sections.r_hub_O_c, params.Nb,
                                                params.offset_distance,
                                                point_index_start,initial_line_index,initial_surface_ID,
                                                params.h,params.dx_airfoil,params.wake_length,params.dx_wake,
                                                params.firstLayerThickness_LE,params.firstLayerThickness_TE,params.firstLayerThickness_y,params.firstLayerThickness_wake,params.firstLayerThickness_farfield,
                                                params.NpointsVertical,params.NpointsTE,params.N_points_inlet,params.LETE_2_farField,
                                                10,airfoil_N_points,
                                                params.shift_inlet_outlet,params.N_points_far_out,
                                                hub_BL,hub_BL_thickness,
                                                params.relaxation_of_factor_outline,
                                                opencascade);
            
            // Write the geo commands for this section.
            fid << out1.geoCommands;
            
            // Radial progression factor of the transfinite lines between sections
            double dr_factor = 1.0;

            // Build the volumes between the previous section (out0) and this one (out1)
            std::string volStr;
            int final_line_index;
            std::vector<std::vector<int>> surfsIDs_h;
            std::vector<std::vector<int>> surfsIDs_v;
            std::vector<int> Vols;
            
            build_volumes(out0.h_lines, out0.v_lines, out0.surfaces, out0.points,
                        out1.h_lines, out1.v_lines, out1.surfaces, out1.points,
                        out1.line_index, start_loops, params.NpointsRadial, dr_factor,
                        volStr, final_line_index, surfsIDs_h, surfsIDs_v, Vols);
            
            // Write the volumes geo commands to the output file.
            fid << volStr;
            
            // UPDATE BC lists for inlet and outlet.
            if (surfsIDs_h.size() >= 7) {
                for (int surf : surfsIDs_h[6]) {  // row 6
                    if (surf >= 0)
                        surfsIDs_inlet.push_back(surf);
                }
            }
            
            if (!surfsIDs_h.empty()) {
                for (int surf : surfsIDs_h.back()) {
                    if (surf >= 0)
                        surfsIDs_outlet.push_back(surf);
                }
            }
            
            // UPDATE surfsIDs_blade (from selected entries of surfsIDs_v and surfsIDs_h)
           
            if (surfsIDs_v.size() >= 4 && surfsIDs_h.size() >= 4) {
                surfsIDs_blade.push_back(surfsIDs_v[2][2]); // (3,3)
                for (size_t j = 2; j < surfsIDs_h[2].size() && j < 7; ++j)
                    surfsIDs_blade.push_back(surfsIDs_h[2][j]);
                surfsIDs_blade.push_back(surfsIDs_v[2][3]); // (3,4)
                for (size_t j = 2; j < surfsIDs_h[3].size() && j < 7; ++j)
                    surfsIDs_blade.push_back(surfsIDs_h[3][j]);
            }
            
            // UPDATE periodic lists from surfsIDs_v.
            for (const auto &row : surfsIDs_v) {
                if (!row.empty())
                    surfsIDs_periodic_LE.push_back(row[0]);
            }
            if (surfsIDs_v.size() >= 7) {
                if (surfsIDs_v[0].size() >= 8)
                    surfsIDs_periodic_TE.push_back(surfsIDs_v[0][7]);
                if (surfsIDs_v[1].size() >= 9)
                    surfsIDs_periodic_TE.push_back(surfsIDs_v[1][8]);
                if (surfsIDs_v[2].size() >= 6)
                    surfsIDs_periodic_TE.push_back(surfsIDs_v[2][5]);
                if (surfsIDs_v[3].size() >= 9)
                    surfsIDs_periodic_TE.push_back(surfsIDs_v[3][8]);
                if (surfsIDs_v[4].size() >= 8)
                    surfsIDs_periodic_TE.push_back(surfsIDs_v[4][7]);
                if (surfsIDs_v[5].size() >= 8)
                    surfsIDs_periodic_TE.push_back(surfsIDs_v[5][7]);
                if (surfsIDs_v[6].size() >= 8)
                    surfsIDs_periodic_TE.push_back(surfsIDs_v[6][7]);
            }
            
            // Accumulate volume IDs.
            volIDs.insert(volIDs.end(), Vols.begin(), Vols.end());
            
            // UPDATE LAST INDICES for the next step.
            point_index_start = static_cast<int>((step+2) * 10000);
            initial_line_index = static_cast<int>((step+2) * 10000);
            initial_surface_ID = static_cast<int>((step+2) * 10000);
            start_loops = static_cast<int>((step+2) * 10000);
            
            // Update current geometry matrices for next iteration.
            out0.h_lines = out1.h_lines;
            out0.v_lines = out1.v_lines;
            out0.surfaces = out1.surfaces;
            out0.points = out1.points;
        } // end loop over steps

        if(tip_gap){
            for(int step = 0; step<2; step++){

                bool case_surf=false;
                double tip_gap_height=0.0;
                if (step==1){
                    case_surf=true;
                    tip_gap_height=params.tip_gap_height;
                }

                auto& data_sect_step = sections.sectionData.back();
                Mesh2DOutput out1 = generateMesh2D_tip(data_sect_step,
                                                    sections.r_hub_O_c, params.Nb,
                                                    params.offset_distance,
                                                    point_index_start,initial_line_index,initial_surface_ID,
                                                    params.h,params.dx_airfoil,params.wake_length,params.dx_wake,
                                                    params.firstLayerThickness_LE,params.firstLayerThickness_TE,params.firstLayerThickness_y,params.firstLayerThickness_wake,params.firstLayerThickness_farfield,
                                                    params.NpointsVertical,params.NpointsTE,params.N_points_inlet,params.LETE_2_farField,
                                                    10,airfoil_N_points,
                                                    params.shift_inlet_outlet,params.N_points_far_out,
                                                    case_surf,
                                                    tip_gap_height,
                                                    params.relaxation_of_factor_outline,
                                                    opencascade);
                
                // Write the geo commands for this section.
                fid << out1.geoCommands;
                
                // Radial progression factor of the transfinite lines between sections
                double dr_factor = 1.0;

                // Build the volumes of the tip-gap layers
                std::string volStr;
                int final_line_index;
                std::vector<std::vector<int>> surfsIDs_h;
                std::vector<std::vector<int>> surfsIDs_v;
                std::vector<int> Vols;
                
                build_volumes_tip(out0.h_lines, out0.v_lines, out0.surfaces, out0.points, 
                            out0.tip_lines, out0.tip_surfaces,
                            out1.h_lines, out1.v_lines, out1.surfaces, out1.points,
                            out1.tip_lines, out1.tip_surfaces,
                            out1.line_index, start_loops, params.NpointsRadial, dr_factor,
                            volStr, final_line_index, surfsIDs_h, surfsIDs_v, 
                            case_surf, 
                            Vols);
                
                // Write the volumes geo commands to the output file.
                fid << volStr;
                
                // UPDATE BC lists for inlet and outlet.
                if (surfsIDs_h.size() >= 7) {
                    for (int surf : surfsIDs_h[6]) {  // row 6
                        if (surf >= 0)
                            surfsIDs_inlet.push_back(surf);
                    }
                }
                
                if (!surfsIDs_h.empty()) {
                    for (int surf : surfsIDs_h.back()) {
                        if (surf >= 0)
                            surfsIDs_outlet.push_back(surf);
                    }
                }
                
                if(step==0){
                    if (surfsIDs_v.size() >= 4 && surfsIDs_h.size() >= 4) {
                        surfsIDs_blade.push_back(surfsIDs_v[2][2]); // (3,3)
                        for (size_t j = 2; j < surfsIDs_h[2].size() && j < 7; ++j)
                            surfsIDs_blade.push_back(surfsIDs_h[2][j]);
                        surfsIDs_blade.push_back(surfsIDs_v[2][3]); // (3,4)
                        for (size_t j = 2; j < surfsIDs_h[3].size() && j < 7; ++j)
                            surfsIDs_blade.push_back(surfsIDs_h[3][j]);
                    }
                }
                else{
                    for (int surf : out0.tip_surfaces) {
                        if (surf >= 0)
                            surfsIDs_blade.push_back(surf);
                    }
                }                
                
                // UPDATE periodic lists from surfsIDs_v.
                for (const auto &row : surfsIDs_v) {
                    if (!row.empty())
                        surfsIDs_periodic_LE.push_back(row[0]);
                }
                if (surfsIDs_v.size() >= 7) {
                    if (surfsIDs_v[0].size() >= 8)
                        surfsIDs_periodic_TE.push_back(surfsIDs_v[0][7]);
                    if (surfsIDs_v[1].size() >= 9)
                        surfsIDs_periodic_TE.push_back(surfsIDs_v[1][8]);
                    if (surfsIDs_v[2].size() >= 6)
                        surfsIDs_periodic_TE.push_back(surfsIDs_v[2][5]);
                    if (surfsIDs_v[3].size() >= 9)
                        surfsIDs_periodic_TE.push_back(surfsIDs_v[3][8]);
                    if (surfsIDs_v[4].size() >= 8)
                        surfsIDs_periodic_TE.push_back(surfsIDs_v[4][7]);
                    if (surfsIDs_v[5].size() >= 8)
                        surfsIDs_periodic_TE.push_back(surfsIDs_v[5][7]);
                    if (surfsIDs_v[6].size() >= 8)
                        surfsIDs_periodic_TE.push_back(surfsIDs_v[6][7]);
                }
                
                // Accumulate volume IDs.
                volIDs.insert(volIDs.end(), Vols.begin(), Vols.end());
                
                // UPDATE LAST INDICES for the next step.
                point_index_start = static_cast<int>((finalSection + step + 3) * 10000);
                initial_line_index = static_cast<int>((finalSection + step + 3) * 10000);
                initial_surface_ID = static_cast<int>((finalSection + step + 3) * 10000);
                start_loops = static_cast<int>((finalSection + step + 3) * 10000);
                
                // Update current geometry matrices for next iteration.
                out0.h_lines = out1.h_lines;
                out0.v_lines = out1.v_lines;
                out0.surfaces = out1.surfaces;
                out0.points = out1.points;
                out0.tip_lines = out1.tip_lines;
                out0.tip_surfaces = out1.tip_surfaces;

            }
        }
        
        // -------------------------------
        // BOUNDARY AND VOLUME TAGS (gmsh physical groups)
        // -------------------------------
        
        // After looping, update surfsIDs_case from the last surfaces.
        std::vector<int> surfsIDs_case;
        for (const auto &row : out0.surfaces) {
            for (int surf : row) {
                if (surf >= 0)
                    surfsIDs_case.push_back(surf);
            }
        }
        if(tip_gap)
        {
            for (int surf : out0.tip_surfaces) {
                if (surf >= 0)
                    surfsIDs_case.push_back(surf);
            }
        }

        // Inlet (upper side of the domain)
        int inletID = 1001;
        std::ostringstream bcStr;
        bcStr << "\nPhysical Surface(\"inlet\", " << inletID << ") = {";
        for (size_t i = 0; i < surfsIDs_inlet.size()-1; ++i)
            bcStr << surfsIDs_inlet[i] << ", ";
        bcStr << surfsIDs_inlet.back() << "};\n";
        
        // Outlet
        int outletID = 1002;
        bcStr << "Physical Surface(\"outlet\", " << outletID << ") = {";
        for (size_t i = 0; i < surfsIDs_outlet.size()-1; ++i)
            bcStr << surfsIDs_outlet[i] << ", ";
        bcStr << surfsIDs_outlet.back() << "};\n";
        
        // Blade
        int wallID = 1003;
        bcStr << "Physical Surface(\"blade\", " << wallID << ") = {";
        for (size_t i = 0; i < surfsIDs_blade.size()-1; ++i)
            bcStr << surfsIDs_blade[i] << ", ";
        bcStr << surfsIDs_blade.back() << "};\n";
        
        // Case
        int caseID = 1004;
        bcStr << "Physical Surface(\"case\", " << caseID << ") = {";
        for (size_t i = 0; i < surfsIDs_case.size()-1; ++i)
            bcStr << surfsIDs_case[i] << ", ";
        bcStr << surfsIDs_case.back() << "};\n";
        
        // Hub
        int hubID = 1005;
        bcStr << "Physical Surface(\"hub\", " << hubID << ") = {";
        for (size_t i = 0; i < surfsIDs_hub.size()-1; ++i)
            bcStr << surfsIDs_hub[i] << ", ";
        bcStr << surfsIDs_hub.back() << "};\n";
        
        // Periodic surfaces
        int periodic_LE = 1006;
        int periodic_TE = 1007;
        bcStr << "Physical Surface(\"periodic_LE\", " << periodic_LE << ") = {";
        for (size_t i = 0; i < surfsIDs_periodic_LE.size()-1; ++i)
            bcStr << surfsIDs_periodic_LE[i] << ", ";
        bcStr << surfsIDs_periodic_LE.back() << "};\n";
        bcStr << "Physical Surface(\"periodic_TE\", " << periodic_TE << ") = {";
        for (size_t i = 0; i < surfsIDs_periodic_TE.size()-1; ++i)
            bcStr << surfsIDs_periodic_TE[i] << ", ";
        bcStr << surfsIDs_periodic_TE.back() << "};\n";
        
        // Volume condition
        bcStr << "Physical Volume(\"fluid\", 2001) = {";
        for (size_t i = 0; i < volIDs.size()-1; ++i)
            bcStr << volIDs[i] << ", ";
        bcStr << volIDs.back() << "};\n";
        
        fid << bcStr.str();
    }
    
    // Close the output file.
    fid.close();

    if (full_3D) {
        // -------------------------------
        // 3D MESH WITH GMSH (single blade passage)
        // -------------------------------
        std::cout << "Call gmsh" << std::endl;
        std::remove(vtkFile.c_str());

        // VTK output from gmsh is ASCII by default (required by the parser below)
        std::string command = "\"" + params.gmsh_executable + "\" -3 \"" + geoFile +
                              "\" -o \"" + vtkFile + "\" -format vtk";
        std::cout << command << std::endl;
        int status = std::system(command.c_str());

        if (status == 0) {
            std::cout << "Mesh generated and saved successfully as " << vtkFile << "." << std::endl;
        } else {
            std::cerr << "Error: gmsh failed (exit status " << status << "). Check that `"
                      << params.gmsh_executable << "` is installed and in your PATH, "
                      << "or set gmsh_executable in the config file." << std::endl;
            return 1;
        }

        // -------------------------------
        // MOVE POINTS: map the z coordinate of the flat passage onto the
        // cylindrical surfaces (hub radius r_hub_O_c)
        // -------------------------------
        std::cout << "Move points" << std::endl;

        double teta = 2.0 * M_PI / params.Nb;   // blade pitch angle
        double tetadeg = teta * 180.0 / M_PI;
        std::cout << "tetadeg = " << tetadeg << std::endl;

        std::string filename = vtkFile;
        std::remove(vtkZFile.c_str());
        std::string newFile = vtkZFile;

        std::ifstream fidr(filename.c_str());
        std::ofstream fidw(newFile.c_str());
        fidw << std::setprecision(10);  // coordinates are written with 10 significant digits
        if (!fidr.is_open()) {
            std::cerr << "Error opening " << filename << " for reading.\n";
            return 1;
        }
        if (!fidw.is_open()) {
            std::cerr << "Error opening " << newFile << " for writing.\n";
            return 1;
        }

        std::string line;
        for (int i = 0; i < 4; ++i) {
            if (!std::getline(fidr, line)) {
                std::cerr << "File ended unexpectedly while reading header lines.\n";
                return 1;
            }
            fidw << line << "\n";
        }

        // read the "POINTS <N> double" line
        if (!std::getline(fidr, line)) {
            std::cerr << "File ended unexpectedly while reading points header.\n";
            return 1;
        }
        fidw << line << "\n";

        {
            std::istringstream iss(line);
            std::string token;
            iss >> token; // skip "POINTS"
            int N = 0;
            iss >> N;     // read numeric value

            // read N lines of coordinates
            for (int i = 0; i < N; ++i) {
                if (!std::getline(fidr, line)) {
                    std::cerr << "File ended unexpectedly while reading point data.\n";
                    return 1;
                }
                // map z onto the cylinder of radius r_hub_O_c + dr
                std::istringstream coords(line);
                double x, y, z;
                coords >> x >> y >> z;

                double dr = z / std::cos(teta / 2.0);
                double alpha = std::asin(x / (sections.r_hub_O_c + dr));
                double shift = (sections.r_hub_O_c + (sections.r_hub_O_c + dr) * std::cos(alpha)) - (sections.r_hub_O_c + z);
                double new_z = z + shift;

                fidw << x << " " << y << " " << new_z << "\n";
            }
        }

        // copy rest of the file
        while (true) {
            if (!std::getline(fidr, line)) break;
            fidw << line << "\n";
        }

        fidr.close();
        fidw.close();


        // -------------------------------
        // MAKE ARRAY: copy and rotate the passage Nb times to build the full annulus,
        // merging the nodes on the periodic surfaces

        std::cout << "Make array" << std::endl;

        filename = vtkZFile;
        std::remove(vtkFull.c_str());
        newFile = vtkFull;

        // Open the file for reading
        fidr.open(filename.c_str());
        if(!fidr) {
            std::cerr << "Error opening file for reading.\n";
            return 1;
        }
        std::cout << "OPEN FILE: " << filename << std::endl;

        fidw.open(newFile.c_str());
        if(!fidw) {
            std::cerr << "Error opening file for writing.\n";
            return 1;
        }

        // Read through the first four lines
        {
            char lineBuf[1024];
            for(int i = 0; i < 4; ++i) {
                if(!std::getline(fidr, line)) break;
                std::strncpy(lineBuf, line.c_str(), sizeof(lineBuf));
                lineBuf[sizeof(lineBuf) - 1] = '\0';
                fidw << lineBuf << "\n";
            }
        }

        // Read the number at line 5
        if(!std::getline(fidr, line)) {
            std::cerr << "Unexpected end of file while reading line 5.\n";
            fidr.close();
            fidw.close();
            return 1;
        }


        int Nn = 0;
        {
            // "POINTS <Nn> double"
            std::istringstream iss(line);
            std::string dummy;
            iss >> dummy; // skip "POINTS"
            iss >> Nn;    // number of points
        }
        std::cout << "READING: " << Nn << " coordinates" << std::endl;

        std::vector<std::vector<double>> coords(Nn, std::vector<double>(3, 0.0));

        // read coords
        for(int i = 0; i < Nn; ++i) {
            if(!std::getline(fidr, line)) {
                std::cerr << "EOF while reading coordinates.\n";
                fidr.close();
                fidw.close();
                return 1;
            }
            double x, y, z;
            {
                std::istringstream iss(line);
                iss >> x >> y >> z;
            }
            coords[i][0] = x;
            coords[i][1] = y;
            coords[i][2] = z;
        }

        // Copy and rotate coords about the y axis (one copy per blade passage)
        std::vector<std::vector<double>> coords_tot(Nn * params.Nb, std::vector<double>(3, 0.0));

        for(int i = 0; i < Nn; ++i) {
            coords_tot[i] = coords[i];
        }

        for(int i = 1; i < params.Nb; ++i) {
            std::vector<std::vector<double>> coords_new(coords);

            double c = std::cos(teta * i);
            double s = std::sin(teta * i);
            for(int j = 0; j < Nn; ++j) {
                double vx = coords_new[j][0];
                double vy = coords_new[j][1];
                double vz = coords_new[j][2];
                double rx = c * vx + s * vz;
                double ry = vy; // unchanged
                double rz = -s * vx + c * vz;
                coords_new[j][0] = rx;
                coords_new[j][1] = ry;
                coords_new[j][2] = rz;
            }
            for(int j = 0; j < Nn; ++j) {
                coords_tot[i*Nn + j] = coords_new[j];
            }
        }

        int new_Nn = (int)coords_tot.size();
        if(new_Nn != Nn * params.Nb) {
            std::cerr << "Problem!\n";
            fidr.close();
            fidw.close();
            return 1;
        }

        if(!std::getline(fidr, line)) {
        }

        // Read the number of elements: "CELLS <Ne> <Nentries>"
        if(!std::getline(fidr, line)) {
            std::cerr << "EOF reading number of elements.\n";
            fidr.close();
            fidw.close();
            return 1;
        }
        int Ne=0;
        int Nentries=0;
        {
            std::istringstream iss(line);
            std::string dummy;
            iss >> dummy >> Ne >> Nentries; // e.g. "CELLS  12  48"
        }

        std::cout << "READING: " << Ne << " connectivities" << std::endl;

        // Read the connectivity: quads (4 nodes, boundary) and hexahedra (8 nodes, volume)
        std::vector<std::vector<int>> B_IEN;
        std::vector<std::vector<int>> IEN;

        for(int i = 0; i < Ne; ++i) {
            int A = 0;
            if (!std::getline(fidr, line)) {
                std::cerr << "Unexpected EOF or error reading element code at iteration " << i << ".\n";
                break; // stop reading on error
            }
            std::istringstream iss(line);
            if (!(iss >> A)) {
                std::cerr << "Error parsing element code at iteration " << i << ".\n";
                break; // stop reading on error
            }
            if(A == 4) {
                // read 4 integers
                std::vector<int> temp(5);
                std::istringstream iss_temp(line);
                if (!(iss_temp >> temp[0] >> temp[1] >> temp[2] >> temp[3] >> temp[4])) {
                    std::cerr << "Error parsing B_IEN element at iteration " << i << ".\n";
                    break; // stop reading on error
                }
                B_IEN.push_back({temp[1] , temp[2], temp[3], temp[4]});
            }
            else if(A == 8) {
                // read 8 integers
                std::vector<int> temp(9);
                std::istringstream iss_temp(line);
                if (!(iss_temp >> temp[0] >> temp[1] >> temp[2] >> temp[3] >> temp[4] >> temp[5] >> 
                    temp[6] >> temp[7] >> temp[8])) {
                    std::cerr << "Error parsing IEN element at iteration " << i << ".\n";
                    break; // stop reading on error
                }
                IEN.push_back({temp[1] , temp[2], temp[3], temp[4],temp[5] , temp[6], temp[7], temp[8]});
            }
            else {
                std::cerr << "Something wrong, I do not know this element: " << A << " at iteration " << i << ".\n";
                break; // stop reading on error
            }
        }

        std::cout<<" size of IEN "<<IEN.size() + B_IEN.size()<<std::endl;

        // skip celltypes (redundant)
        {
            // skip 2 lines
            std::getline(fidr, line);
            std::getline(fidr, line);
            // skip Ne lines
            for(int i = 0; i < Ne; ++i) {
                if(!std::getline(fidr, line)) break;
            }
        }

        // Read the number of elements having data ("CELL_DATA <n>")
        int cell_data = 0;
        {
            std::getline(fidr, line);
            if(std::getline(fidr, line)) {
                // e.g. "CELL_DATA <cell_data>"
                std::istringstream iss(line);
                std::string dummy;
                iss >> dummy >> cell_data;
            }
        }
        std::cout << "READING: " << cell_data << " cell data" << std::endl;
        {
            std::getline(fidr, line);
            std::cout<<" Line read check: "<<line<<std::endl;
            std::getline(fidr, line);
            std::cout<<" Line read check: "<<line<<std::endl;
        }

        std::vector<int> MASTER, SLAVE, BC_list, VC_list;
        std::vector<std::vector<int>> NEW_B_IEN, NEW_IEN;

        for(int cell = 0; cell < cell_data; ++cell) {
            int A = 0;
            if (!std::getline(fidr, line)) {
                std::cerr << "Unexpected EOF or error reading element code at iteration " << cell << ".\n";
                break; // stop reading on error
            }
            std::istringstream iss(line);
            if (!(iss >> A)) {
                std::cerr << "Error parsing element code at iteration " << cell << ".\n";
                break; // stop reading on error
            }
            if(A == 1006) {
                MASTER.push_back(cell); 
            }
            else if(A == 1007) {
                SLAVE.push_back(cell);
            }
            else if(A < 1006) {
                if(cell < (int)B_IEN.size()) {
                    NEW_B_IEN.push_back(B_IEN[cell]);
                } else {
                    std::cerr << "Index out of range for B_IEN.\n";
                }
                BC_list.push_back(A);
            }
            else {
                int idx = cell - (int)B_IEN.size();
                if(idx >= 0 && idx < (int)IEN.size()) {
                    NEW_IEN.push_back(IEN[idx]);
                    VC_list.push_back(A);
                } else {
                    std::cerr << "Index out of range for IEN.\n";
                }
            }
        }

        std::cout<<" size of NEW_IEN "<<NEW_IEN.size()<<std::endl;
        std::cout<<" size of NEW_B_IEN "<< NEW_B_IEN.size()<<std::endl;
        std::cout<<" size of MASTER "<<MASTER.size()<<std::endl;
        std::cout<<" size of SLAVE "<<SLAVE.size()<<std::endl;

        // Periodic nodes: master (periodic_LE, 1006) and slave (periodic_TE, 1007) surfaces
        std::set<int, std::less<int>, std::allocator<int>> nodes_master_set, nodes_slave_set;
        for(int i : MASTER) {
            if(i >= 0 && i < (int)B_IEN.size()) {
                for(int j : B_IEN[i]) {
                    nodes_master_set.insert(j);
                }
            }
        }
        for(int i : SLAVE) {
            if(i >= 0 && i < (int)B_IEN.size()) {
                for(int j : B_IEN[i]) {
                    nodes_slave_set.insert(j);
                }
            }
        }
        std::vector<int> nodes_master(nodes_master_set.begin(), nodes_master_set.end());
        std::vector<int> nodes_slave(nodes_slave_set.begin(), nodes_slave_set.end());
        std::sort(nodes_master.begin(), nodes_master.end());
        std::sort(nodes_slave.begin(), nodes_slave.end());


        // For each master node, find the slave node closest to its image rotated by teta

        int N_periodic_nodes = static_cast<int>(nodes_master.size());
        // periodic_map[i] = {master, slave} (0-based node ids)
        std::vector<std::vector<int>> periodic_map(N_periodic_nodes, std::vector<int>(2, 0));

        for(int i = 0; i < N_periodic_nodes; ++i) {
            int imast = nodes_master[i]; 

            double c = std::cos(teta);
            double s = std::sin(teta);

            double vx = coords[imast][0];
            double vy = coords[imast][1];
            double vz = coords[imast][2];

            // rotate around Y axis
            double rx = c * vx + s * vz;
            double ry = vy;   // Y unchanged
            double rz = -s * vx + c * vz;

            // distance from the rotated master node to every slave node
            std::vector<std::pair<int,double>> distVec;
            distVec.reserve(nodes_slave.size());

            for(size_t k = 0; k < nodes_slave.size(); ++k) {
                int slavIndex = nodes_slave[k];
                double dx = coords[slavIndex][0] - rx;
                double dy = coords[slavIndex][1] - ry;
                double dz = coords[slavIndex][2] - rz;
                double dd = std::sqrt(dx*dx + dy*dy + dz*dz);
                distVec.push_back({static_cast<int>(k), dd});
            }

            std::sort(distVec.begin(), distVec.end(),
                    [](const std::pair<int,double> &a, const std::pair<int,double> &b){
                        return a.second < b.second;
                    });

            int bestIndex = distVec[0].first; 
            periodic_map[i][0] = imast;         // revert to 0-based for the master
            periodic_map[i][1] = nodes_slave[bestIndex]; // the chosen slave node (already 0-based)
        }

        //
        // SUBSTITUTE: in each passage, replace the slave nodes with the master nodes of the next passage
        //

        std::vector<std::vector<int>> last_b_ien(NEW_B_IEN);
        std::vector<std::vector<int>> last_ien(NEW_IEN);

        // Add (Nb-1)*Nn to each entry in last_b_ien
        for(size_t r = 0; r < last_b_ien.size(); ++r) {
            for(size_t c = 0; c < last_b_ien[r].size(); ++c) {
                last_b_ien[r][c] += (params.Nb - 1) * Nn;
            }
        }

        // Add (Nb-1)*Nn to each entry in last_ien
        for(size_t r = 0; r < last_ien.size(); ++r) {
            for(size_t c = 0; c < last_ien[r].size(); ++c) {
                last_ien[r][c] += (params.Nb - 1) * Nn;
            }
        }

        for(int i = 0; i < N_periodic_nodes; ++i) {
            int slave  = periodic_map[i][1];
            int master = periodic_map[i][0];

            for(int col = 0; col < 4; ++col) {
                for(size_t row = 0; row < NEW_B_IEN.size(); ++row) {
                    if(NEW_B_IEN[row][col] == slave) {
                        NEW_B_IEN[row][col] = master + Nn; 
                    }
                }
                int shiftedSlave = slave + (params.Nb - 1)*Nn;
                for(size_t row = 0; row < last_b_ien.size(); ++row) {
                    if(last_b_ien[row][col] == shiftedSlave) {
                        last_b_ien[row][col] = master;
                    }
                }
            }

            for(int col = 0; col < 8; ++col) {
                for(size_t row = 0; row < NEW_IEN.size(); ++row) {
                    if(NEW_IEN[row][col] == slave) {
                        NEW_IEN[row][col] = master + Nn;
                    }
                }
                int shiftedSlave = slave + (params.Nb - 1)*Nn;
                for(size_t row = 0; row < last_ien.size(); ++row) {
                    if(last_ien[row][col] == shiftedSlave) {
                        last_ien[row][col] = master;
                    }
                }
            }
        }

        B_IEN = NEW_B_IEN;
        IEN   = NEW_IEN;

        int Ne_BIEN = static_cast<int>(NEW_B_IEN.size());
        int Ne_IEN  = static_cast<int>(NEW_IEN.size());
        std::cout << "Ne_BIEN = " << Ne_BIEN << ", Ne_IEN = " << Ne_IEN << std::endl;
        //
        // MERGE: assemble the connectivity of the Nb passages
        //
        std::vector<std::vector<int>> B_IEN_tot(params.Nb * Ne_BIEN, std::vector<int>(4, 0));
        std::vector<std::vector<int>> IEN_tot(params.Nb * Ne_IEN,  std::vector<int>(8, 0));

        for(int r = 0; r < Ne_BIEN; ++r) {
            for(int c = 0; c < 4; ++c) {
                B_IEN_tot[r][c] = B_IEN[r][c];
            }
        }
        for(int r = 0; r < Ne_IEN; ++r) {
            for(int c = 0; c < 8; ++c) {
                IEN_tot[r][c] = IEN[r][c];
            }
        }

        for(int i = 0; i < params.Nb - 2; ++i) {
            int rowStart = (i+1)*Ne_BIEN; 

            for(int r = 0; r < Ne_BIEN; ++r) {
                for(int c = 0; c < 4; ++c) {
                    B_IEN_tot[rowStart + r][c] = B_IEN[r][c] + (i+1)*Nn;
                }
            }
            // IEN_tot similarly
            int rowStartIEN = (i+1)*Ne_IEN;
            for(int r = 0; r < Ne_IEN; ++r) {
                for(int c = 0; c < 8; ++c) {
                    IEN_tot[rowStartIEN + r][c] = IEN[r][c] + (i+1)*Nn;
                }
            }
        }

        {
            int rowStart = (params.Nb - 1) * Ne_BIEN; 
            for(int r = 0; r < Ne_BIEN; ++r) {
                for(int c = 0; c < 4; ++c) {
                    B_IEN_tot[rowStart + r][c] = last_b_ien[r][c];
                }
            }
        }
        {
            int rowStart = (params.Nb - 1) * Ne_IEN;
            for(int r = 0; r < Ne_IEN; ++r) {
                for(int c = 0; c < 8; ++c) {
                    IEN_tot[rowStart + r][c] = last_ien[r][c];
                }
            }
        }

        std::cout<<" Size of IEN_tot "<<IEN_tot.size()<<std::endl;
        std::cout<<" Size of B_IEN_tot "<<B_IEN_tot.size()<<std::endl;

        //
        // REMOVE: delete the (duplicated) slave nodes and renumber the remaining ones.
        // Node ids are handled 1-based here and converted back to 0-based at the end.

        // node_remove_plus1: 1-based ids of the nodes to remove

        std::vector<int> node_remove_plus1;
        node_remove_plus1.reserve(periodic_map.size() * params.Nb); 

        // fill with (slave+1) for each row of periodic_map
        for(size_t i = 0; i < periodic_map.size(); ++i) {
            int slave1Based = periodic_map[i][1] + 1; 
            node_remove_plus1.push_back(slave1Based);
        }

        for(int i = 1; i < params.Nb; ++i) {
            for(size_t r = 0; r < periodic_map.size(); ++r) {
                int slave = periodic_map[r][1];
                node_remove_plus1.push_back(slave + i*Nn + 1);
            }
        }

        // Step 2: Identify nodes to keep (using one-based indexing)
        int totalNodes = static_cast<int>(coords_tot.size()); // # of rows
        std::vector<int> all_nodes(totalNodes);
        for(int i = 0; i < totalNodes; ++i) {
            // 1-based index for each node
            all_nodes[i] = i + 1;
        }


        std::sort(all_nodes.begin(), all_nodes.end());
        std::sort(node_remove_plus1.begin(), node_remove_plus1.end());

        std::vector<int> nodes_to_keep;
        nodes_to_keep.reserve(all_nodes.size());
        std::set_difference(all_nodes.begin(), all_nodes.end(),
                            node_remove_plus1.begin(), node_remove_plus1.end(),
                            std::back_inserter(nodes_to_keep));

        // Step 3: Create a mapping from old node indices to new indices
        std::vector<int> node_mapping(totalNodes, 0);
        for(size_t i = 0; i < nodes_to_keep.size(); ++i) {
            // nodes_to_keep[i] is a 1-based ID, subtract 1 to get 0-based
            int oldIndex = nodes_to_keep[i] - 1;
            node_mapping[oldIndex] = static_cast<int>(i + 1); 
        }

        // Step 4: Update the 'coords' array
        std::vector<std::vector<double>> coords_new;
        coords_new.reserve(nodes_to_keep.size());
        for(size_t i = 0; i < nodes_to_keep.size(); ++i) {
            int oldIdx = nodes_to_keep[i] - 1; // 0-based
            coords_new.push_back(coords_tot[oldIdx]);
        }
        coords_tot = coords_new;
        new_Nn = static_cast<int>(coords_tot.size());

        // Step 5: Update the 'IEN' array
        // Then map old indices to new indices via node_mapping
        // Then subtract 1 => return to 0-based

        // Helper lambda: renumber a connectivity array with node_mapping
        auto remapIEN = [&](std::vector<std::vector<int>>& IENarr)
        {
            for(size_t r = 0; r < IENarr.size(); ++r) {
                for(size_t c = 0; c < IENarr[r].size(); ++c) {
                    int oldNode = IENarr[r][c];
                    int old1Based = oldNode + 1;
                    int mapped1Based = node_mapping[old1Based - 1]; 
                    // mapped1Based is 1-based
                    if(mapped1Based == 0) {
                        // means it was removed
                        std::cerr << "IEN contains indices of nodes that were removed.\n";
                        // optionally throw or handle error
                    }
                    // subtract 1 => return to 0-based
                    IENarr[r][c] = mapped1Based - 1;
                }
            }
        };

        remapIEN(IEN_tot);

        // Then the same for B_IEN_tot
        remapIEN(B_IEN_tot);

        //
        std::cout << "WRITING: " << new_Nn << " coordinates" << std::endl;

        fidw << "POINTS " << new_Nn << " double\n";

        for(int i = 0; i < new_Nn; ++i) {
            fidw << coords_tot[i][0] << " " << coords_tot[i][1] << " " << coords_tot[i][2] << "\n";
        }

        Ne = static_cast<int>(B_IEN_tot.size() + IEN_tot.size());
        Nentries = static_cast<int>(B_IEN_tot.size()) * 5 + static_cast<int>(IEN_tot.size()) * 9;

        fidw << "\nCELLS  " << Ne << " " << Nentries << "\n";

        std::cout << "WRITING: " << Ne << " connectivities" << std::endl;

        for(size_t i = 0; i < B_IEN_tot.size(); ++i) {
            fidw << "4 " << B_IEN_tot[i][0] << " " << B_IEN_tot[i][1] << " "
                << B_IEN_tot[i][2] << " " << B_IEN_tot[i][3] << "\n";
        }

        for(size_t i = 0; i < IEN_tot.size(); ++i) {
            fidw << "8 " << IEN_tot[i][0] << " " << IEN_tot[i][1] << " " << IEN_tot[i][2] << " " << IEN_tot[i][3] << " "
                << IEN_tot[i][4] << " " << IEN_tot[i][5] << " " << IEN_tot[i][6] << " " << IEN_tot[i][7] << "\n";
        }
        std::cout << "WRITING: " << Ne << " cell types" << std::endl;

        fidw << "\nCELL_TYPES  " << Ne << "\n";
        for(size_t i = 0; i < B_IEN_tot.size(); ++i) {
            fidw << "9\n";
        }

        for(size_t i = 0; i < IEN_tot.size(); ++i) {
            fidw << "12\n";
        }

        int Ne_bc_vc = Ne;
        fidw << "\nCELL_DATA " << Ne_bc_vc << "\n";
        fidw << "SCALARS CellEntityIds int 1\n";
        fidw << "LOOKUP_TABLE default\n";
        for(int i = 0; i < params.Nb; ++i) {
            for(size_t j = 0; j < BC_list.size(); ++j) {
                fidw << BC_list[j] << "\n";
            }
        }

        for(int i = 0; i < params.Nb; ++i) {
            for(size_t j = 0; j < VC_list.size(); ++j) {
                fidw << VC_list[j] << "\n";
            }
        }

        // Close the file
        fidr.close();
        fidw.close();
        std::cout << "Full annulus mesh written to " << vtkFull << std::endl;
    }

    return 0;
}
