// build_volumes.cpp
#include "build_volumes.h"  // This header should declare the function prototype.
#include <vector>
#include <string>
#include <sstream>
#include <cstdio>
#include <cmath>
#include <algorithm>
#include <iostream>

// Function build_volumes
// Inputs:
//    h_lines_0, v_lines_0, surfaces_0, points_0,
//    h_lines_1, v_lines_1, surfaces_1, points_1,
//    start_line_index, start_loops, NpointsRadial, factor
// Outputs (by reference):
//    str (the .geo command string), end_line_index,
//    surfsIDs_h (8x9 matrix), surfsIDs (7x9 matrix), Vols (vector)
void build_volumes_tip(const std::vector<std::vector<int>> &h_lines_0,
                   const std::vector<std::vector<int>> &v_lines_0,
                   const std::vector<std::vector<int>> &surfaces_0,
                   const std::vector<std::vector<int>> &points_0,
                   const std::vector<int> &tip_v_0,
                   const std::vector<int> &tip_surfaces_0,
                   const std::vector<std::vector<int>> &h_lines_1,
                   const std::vector<std::vector<int>> &v_lines_1,
                   const std::vector<std::vector<int>> &surfaces_1,
                   const std::vector<std::vector<int>> &points_1,
                   const std::vector<int> &tip_v_1,
                   const std::vector<int> &tip_surfaces_1,
                   int start_line_index,
                   int start_loops,
                   int NpointsRadial,
                   double factor,
                   std::string &str,
                   int &end_line_index,
                   std::vector<std::vector<int>> &surfsIDs_h,
                   std::vector<std::vector<int>> &surfsIDs,
                   bool case_surf,
                   std::vector<int> &Vols) {
    std::ostringstream oss;
    
    // Determine the starting surface ID from surfaces_1.
    int start_surf_index = -1;
    for (const auto &row : surfaces_1) {
        for (int val : row) {
            start_surf_index = std::max(start_surf_index, val);
        }
    }
    for (const auto &val : tip_surfaces_1) {
            start_surf_index = std::max(start_surf_index, val);
    }
    int surfaceID = start_surf_index;
    
    // Start with an empty string (add a newline).
    oss << "\n";
    int line_index = start_line_index + 1;
    
    // Create matrix r_lines with same dimensions as points_0, initialized to -1.
    size_t nRows = points_0.size();
    size_t nCols = (nRows > 0 ? points_0[0].size() : 0);
    std::vector<std::vector<int>> r_lines(nRows, std::vector<int>(nCols, -1));
    
    // ----- RADIAL LINES -----
    // For each point in points_0, if the point is >= 0, create a line from points_0(i,j) to points_1(i,j)
    for (size_t i = 0; i < nRows; ++i) {
        for (size_t j = 0; j < nCols; ++j) {
            int point1 = points_0[i][j];
            int point2 = points_1[i][j];
            if (point1 >= 0) {
                char buf[128];
                std::sprintf(buf, "Line(%d) = {%d, %d};\n", line_index, point1, point2);
                oss << buf;
                r_lines[i][j] = line_index;
                line_index++;
                std::sprintf(buf, "Transfinite Curve {%d} = %d Using Progression %f;\n", line_index - 1, NpointsRadial, factor);
                oss << buf;
                // (Here you would also call the corresponding Gmsh API command, for example:
                // This call is omitted for brevity.)
            }
        }
    }
    end_line_index = line_index;
    
    // ----- CURVE LOOPS FOR HORIZONTALS -----
    // Prepare surfsIDs_h as an 8x9 matrix initialized to -1.
    surfsIDs_h.assign(8, std::vector<int>(9, -1));
    
    // For each horizontal set (l from 1 to 8, here 0 to 7 in C++)
    for (int l = 0; l < 8; ++l) {
        // Build a temporary list (matrix) cl (each row is 4 integers)
        std::vector<std::vector<int>> cl;
        // Loop k from 0 to 8
        for (int k = 0; k < 9; ++k) {
            if (h_lines_0[l][k] > 0) {
                // We need to access:
                // cl_row = [ h_lines_0(l,k), r_lines(l, k+1), - h_lines_1(l,k), - r_lines(l,k) ]
                if (k + 1 < static_cast<int>(nCols)) {
                    std::vector<int> row = { h_lines_0[l][k],
                                             r_lines[l][k+1],
                                             -h_lines_1[l][k],
                                             -r_lines[l][k] };
                    cl.push_back(row);
                }
            }
        }
        // For each row in cl, assign a new surfaceID and add commands.
        for (size_t i = 0; i < cl.size(); ++i) {
            surfaceID += 2;
            // Save surfaceID in surfsIDs_h at row l, column i
            if (i < surfsIDs_h[l].size())
                surfsIDs_h[l][i] = surfaceID;
            char buf[256];
            std::sprintf(buf, "Curve Loop(%d) = {%d, %d, %d, %d};\n", surfaceID,
                         cl[i][0], cl[i][1], cl[i][2], cl[i][3]);
            oss << buf;
            std::sprintf(buf, "Surface(%d) = {%d};\n", surfaceID, surfaceID);
            oss << buf;
            std::sprintf(buf, "Transfinite Surface {%d};\n", surfaceID);
            oss << buf;
            std::sprintf(buf, "Recombine Surface{%d};\n", surfaceID);
            oss << buf;
        }
    }
    
    // ----- CURVE LOOPS FOR VERTICALS -----
    // Prepare surfsIDs as a 7x9 matrix initialized to -1.
    surfsIDs.assign(7, std::vector<int>(9, -1));
    // For the first vertical set: use row 1 of v_lines_0 (index 0)
    std::vector<std::vector<int>> cl;
    for (int k = 0; k < 8; ++k) {
        // Build row: [ v_lines_0(1,k), r_lines(1,k), -v_lines_1(1,k), -r_lines(2,k) ]
        //
        if (k < static_cast<int>(v_lines_0[0].size()) && k < static_cast<int>(r_lines[0].size()) &&
            k < static_cast<int>(v_lines_1[0].size()) && k < static_cast<int>(r_lines[1].size())) {
            std::vector<int> row = { v_lines_0[0][k],
                                     r_lines[0][k],
                                     -v_lines_1[0][k],
                                     -r_lines[1][k] };
            cl.push_back(row);
        }
    }
    for (size_t i = 0; i < cl.size(); ++i) {
        surfaceID += 2;
        surfsIDs[0][i] = surfaceID;
        char buf[256];
        std::sprintf(buf, "Curve Loop(%d) = {%d, %d, %d, %d};\n", surfaceID,
                     cl[i][0], cl[i][1], cl[i][2], cl[i][3]);
        oss << buf;
        std::sprintf(buf, "Surface(%d) = {%d};\n", surfaceID, surfaceID);
        oss << buf;
        std::sprintf(buf, "Transfinite Surface {%d};\n", surfaceID);
        oss << buf;
        std::sprintf(buf, "Recombine Surface{%d};\n", surfaceID);
        oss << buf;
    }
    
    // Next vertical set: row 1
    cl.clear();
    // First loop: for k = 1:2  (C++: k=0 to 1)
    for (int k = 0; k < 2; ++k) {
        if (k < static_cast<int>(v_lines_0[1].size()) && k < static_cast<int>(r_lines[1].size()) &&
            k < static_cast<int>(v_lines_1[1].size()) && k < static_cast<int>(r_lines[2].size())) {
            std::vector<int> row = { v_lines_0[1][k],
                                     r_lines[1][k],
                                     -v_lines_1[1][k],
                                     -r_lines[2][k] };
            cl.push_back(row);
        }
    }
    // Second loop: for k = 3:9 (C++: k = 2 to 8)
    for (int k = 2; k < 9; ++k) {
        // For r_lines(3,k+1): use row index 2 and column k+1 (so k from 2 to 8 gives columns 3 to 9)
        // and for -r_lines(2,k-1): row index 1 and column k-1.
        if (k + 1 < static_cast<int>(r_lines[2].size()) && k - 1 < static_cast<int>(r_lines[1].size())) {
            std::vector<int> row = { v_lines_0[1][k],
                                     r_lines[2][k+1],
                                     -v_lines_1[1][k],
                                     -r_lines[1][k-1] };
            cl.push_back(row);
        }
    }
    for (size_t i = 0; i < cl.size(); ++i) {
        surfaceID += 2;
        surfsIDs[1][i] = surfaceID;
        char buf[256];
        std::sprintf(buf, "Curve Loop(%d) = {%d, %d, %d, %d};\n", surfaceID,
                     cl[i][0], cl[i][1], cl[i][2], cl[i][3]);
        oss << buf;
        std::sprintf(buf, "Surface(%d) = {%d};\n", surfaceID, surfaceID);
        oss << buf;
        std::sprintf(buf, "Transfinite Surface {%d};\n", surfaceID);
        oss << buf;
        std::sprintf(buf, "Recombine Surface{%d};\n", surfaceID);
        oss << buf;
    }
    
    // Next vertical sets are processed similarly.
    // For brevity, the translation below follows the same pattern:
    //   – For v_lines_0 row 3 (index 2): two loops: k=1:3 and k=4:6.
    cl.clear();
    for (int k = 0; k < 3; ++k) {
        if (k < static_cast<int>(v_lines_0[2].size()) && k < static_cast<int>(r_lines[2].size()) &&
            k < static_cast<int>(v_lines_1[2].size()) && k < static_cast<int>(r_lines[3].size())) {
            std::vector<int> row = { v_lines_0[2][k],
                                     r_lines[2][k],
                                     -v_lines_1[2][k],
                                     -r_lines[3][k] };
            cl.push_back(row);
        }
    }
    for (int k = 3; k < 6; ++k) {
        if (k + 4 < static_cast<int>(r_lines[2].size()) && k + 4 < static_cast<int>(r_lines[3].size())) {
            std::vector<int> row = { v_lines_0[2][k],
                                     r_lines[2][k+4],
                                     -v_lines_1[2][k],
                                     -r_lines[3][k+4] };
            cl.push_back(row);
        }
    }
    for (size_t i = 0; i < cl.size(); ++i) {
        surfaceID += 2;
        surfsIDs[2][i] = surfaceID;
        char buf[256];
        std::sprintf(buf, "Curve Loop(%d) = {%d, %d, %d, %d};\n", surfaceID,
                     cl[i][0], cl[i][1], cl[i][2], cl[i][3]);
        oss << buf;
        std::sprintf(buf, "Surface(%d) = {%d};\n", surfaceID, surfaceID);
        oss << buf;
        std::sprintf(buf, "Transfinite Surface {%d};\n", surfaceID);
        oss << buf;
        std::sprintf(buf, "Recombine Surface{%d};\n", surfaceID);
        oss << buf;
    }
    
    // For v_lines_0 row 4 (index 3):
    cl.clear();
    for (int k = 0; k < 2; ++k) {
        if (k < static_cast<int>(v_lines_0[3].size()) && k < static_cast<int>(r_lines[3].size()) &&
            k < static_cast<int>(v_lines_1[3].size()) && k < static_cast<int>(r_lines[4].size())) {
            std::vector<int> row = { v_lines_0[3][k],
                                     r_lines[3][k],
                                     -v_lines_1[3][k],
                                     -r_lines[4][k] };
            cl.push_back(row);
        }
    }
    for (int k = 2; k < 9; ++k) {
        if (k + 1 < static_cast<int>(r_lines[3].size()) && k - 1 < static_cast<int>(r_lines[4].size())) {
            std::vector<int> row = { v_lines_0[3][k],
                                     r_lines[3][k+1],
                                     -v_lines_1[3][k],
                                     -r_lines[4][k-1] };
            cl.push_back(row);
        }
    }
    for (size_t i = 0; i < cl.size(); ++i) {
        surfaceID += 2;
        surfsIDs[3][i] = surfaceID;
        char buf[256];
        std::sprintf(buf, "Curve Loop(%d) = {%d, %d, %d, %d};\n", surfaceID,
                     cl[i][0], cl[i][1], cl[i][2], cl[i][3]);
        oss << buf;
        std::sprintf(buf, "Surface(%d) = {%d};\n", surfaceID, surfaceID);
        oss << buf;
        std::sprintf(buf, "Transfinite Surface {%d};\n", surfaceID);
        oss << buf;
        std::sprintf(buf, "Recombine Surface{%d};\n", surfaceID);
        oss << buf;
    }
    
    // For v_lines_0 row 5 (index 4):
    cl.clear();
    for (int k = 0; k < 8; ++k) {
        if (k < static_cast<int>(v_lines_0[4].size()) && k < static_cast<int>(r_lines[4].size()) &&
            k < static_cast<int>(v_lines_1[4].size()) && k < static_cast<int>(r_lines[5].size())) {
            std::vector<int> row = { v_lines_0[4][k],
                                     r_lines[4][k],
                                     -v_lines_1[4][k],
                                     -r_lines[5][k] };
            cl.push_back(row);
        }
    }
    for (size_t i = 0; i < cl.size(); ++i) {
        surfaceID += 2;
        surfsIDs[4][i] = surfaceID;
        char buf[256];
        std::sprintf(buf, "Curve Loop(%d) = {%d, %d, %d, %d};\n", surfaceID,
                     cl[i][0], cl[i][1], cl[i][2], cl[i][3]);
        oss << buf;
        std::sprintf(buf, "Surface(%d) = {%d};\n", surfaceID, surfaceID);
        oss << buf;
        std::sprintf(buf, "Transfinite Surface {%d};\n", surfaceID);
        oss << buf;
        std::sprintf(buf, "Recombine Surface{%d};\n", surfaceID);
        oss << buf;
    }
    
    // Far out bottom: using v_lines_0 row 6 (index 5)
    cl.clear();
    for (int k = 0; k < 8; ++k) {
        if (k < static_cast<int>(v_lines_0[5].size()) && k < static_cast<int>(r_lines[0].size()) &&
            k < static_cast<int>(v_lines_1[5].size()) && k < static_cast<int>(r_lines[6].size())) {
            std::vector<int> row = { v_lines_0[5][k],
                                     r_lines[0][k],
                                     -v_lines_1[5][k],
                                     -r_lines[6][k] };
            cl.push_back(row);
        }
    }
    for (size_t i = 0; i < cl.size(); ++i) {
        surfaceID += 2;
        surfsIDs[5][i] = surfaceID;
        char buf[256];
        std::sprintf(buf, "Curve Loop(%d) = {%d, %d, %d, %d};\n", surfaceID,
                     cl[i][0], cl[i][1], cl[i][2], cl[i][3]);
        oss << buf;
        std::sprintf(buf, "Surface(%d) = {%d};\n", surfaceID, surfaceID);
        oss << buf;
        std::sprintf(buf, "Transfinite Surface {%d};\n", surfaceID);
        oss << buf;
        std::sprintf(buf, "Recombine Surface{%d};\n", surfaceID);
        oss << buf;
    }
    
    // Far out up: using v_lines_0 row 7 (index 6)
    cl.clear();
    for (int k = 0; k < 8; ++k) {
        if (k < static_cast<int>(v_lines_0[6].size()) && k < static_cast<int>(r_lines[5].size()) &&
            k < static_cast<int>(v_lines_1[6].size()) && k < static_cast<int>(r_lines[7].size())) {
            std::vector<int> row = { v_lines_0[6][k],
                                     r_lines[5][k],
                                     -v_lines_1[6][k],
                                     -r_lines[7][k] };
            cl.push_back(row);
        }
    }
    for (size_t i = 0; i < cl.size(); ++i) {
        surfaceID += 2;
        surfsIDs[6][i] = surfaceID;
        char buf[256];
        std::sprintf(buf, "Curve Loop(%d) = {%d, %d, %d, %d};\n", surfaceID,
                     cl[i][0], cl[i][1], cl[i][2], cl[i][3]);
        oss << buf;
        std::sprintf(buf, "Surface(%d) = {%d};\n", surfaceID, surfaceID);
        oss << buf;
        std::sprintf(buf, "Transfinite Surface {%d};\n", surfaceID);
        oss << buf;
        std::sprintf(buf, "Recombine Surface{%d};\n", surfaceID);
        oss << buf;
    }

    // TIP REGION /////////////////////////
    std::vector<int> surfTipIDs;
    if(case_surf){
        // CURVE LOOPS FOR TIP REGION 
        // For the tip region, we need to build the curve loops and surfaces.
        cl.clear();
        for (int k = 0; k < 4; ++k) {
            std::vector<int> row = { tip_v_0[k],
                                        r_lines[2][k+3],
                                        -tip_v_1[k],
                                        -r_lines[3][k+3] };
            cl.push_back(row);
        }
        surfTipIDs.resize(cl.size(), -1);
        for (size_t i = 0; i < cl.size(); ++i) {
            surfaceID += 50;
            surfTipIDs[i] = surfaceID;
            char buf[256];
            std::sprintf(buf, "Curve Loop(%d) = {%d, %d, %d, %d};\n", surfaceID,
                        cl[i][0], cl[i][1], cl[i][2], cl[i][3]);
            oss << buf;
            std::sprintf(buf, "Surface(%d) = {%d};\n", surfaceID, surfaceID);
            oss << buf;
            std::sprintf(buf, "Transfinite Surface {%d};\n", surfaceID);
            oss << buf;
            std::sprintf(buf, "Recombine Surface{%d};\n", surfaceID);
            oss << buf;
        }
    }
    
    // ----- VOLUMES -----
    // Build s_loop: a matrix in which each row is 6 integers.
    std::vector<std::vector<int>> s_loop;
    // First layer: loop i from 0 to 6
    for (int i = 0; i < 7; ++i) {
        // Each row: [ surfaces_0(1,i), surfsIDs(1,i), surfsIDs_h(1,i), surfsIDs(1,i+1), surfsIDs_h(2,i), surfaces_1(1,i) ]
            std::vector<int> row = { surfaces_0[0][i], surfsIDs[0][i], surfsIDs_h[0][i],
                                     surfsIDs[0][i+1], surfsIDs_h[1][i], surfaces_1[0][i] };
            s_loop.push_back(row);
    }
    // Second layer: two blocks
    // First block: for i = 0 to 0
    for (int i = 0; i < 1; ++i) {
            std::vector<int> row = { surfaces_0[1][i], surfsIDs[1][i], surfsIDs_h[1][i],
                                     surfsIDs[1][i+1], surfsIDs_h[2][i], surfaces_1[1][i] };
            s_loop.push_back(row);
    }
    // Second block: for i = 2 to 7
    for (int i = 2; i < 8; ++i) {
            std::vector<int> row = { surfaces_0[1][i], surfsIDs[1][i], surfsIDs_h[1][i-1],
                                     surfsIDs[1][i+1], surfsIDs_h[2][i+1], surfaces_1[1][i] };
            s_loop.push_back(row);
    }
    // LE PS row (one row)  
    {
        std::vector<int> row = { surfaces_0[1][1], surfsIDs[1][1], surfsIDs[1][2],
                                 surfsIDs_h[2][2], surfsIDs_h[2][1], surfaces_1[1][1] };
        s_loop.push_back(row);
    }
    
    //
    // CENTRAL LAYER
    //
    for (int i = 0; i < 2; ++i) {
        // s_loop = [s_loop; surfaces_0(3,i), surfsIDs(3,i), surfsIDs_h(3,i), surfsIDs(3,i+1), surfsIDs_h(4,i), surfaces_1(3,i)];
        std::vector<int> row = {
            surfaces_0[2][i],    // surfaces_0(3,i)
            surfsIDs[2][i],      // surfsIDs(3,i)
            surfsIDs_h[2][i],    // surfsIDs_h(3,i)
            surfsIDs[2][i + 1],  // surfsIDs(3,i+1)
            surfsIDs_h[3][i],    // surfsIDs_h(4,i)
            surfaces_1[2][i]     // surfaces_1(3,i)
        };
        s_loop.push_back(row);
    }

    // loop i = 2..3
    for (int i = 2; i < 4; ++i) {
        // s_loop = [s_loop; surfaces_0(3,i), surfsIDs(3,i+1), surfsIDs_h(3,i+5), surfsIDs(3,i+2), surfsIDs_h(4,i+5), surfaces_1(3,i)];
        std::vector<int> row = {
            surfaces_0[2][i],      // surfaces_0(3,i)
            surfsIDs[2][i + 1],    // surfsIDs(3,i+1)
            surfsIDs_h[2][i + 5],  // surfsIDs_h(3,i+5)
            surfsIDs[2][i + 2],    // surfsIDs(3,i+2)
            surfsIDs_h[3][i + 5],  // surfsIDs_h(4,i+5)
            surfaces_1[2][i]       // surfaces_1(3,i)
        };
        s_loop.push_back(row);
    }

    //
    // LE SS
    //
    // s_loop = [s_loop; surfaces_0(4,2), surfsIDs(4,2), surfsIDs_h(4,2), surfsIDs_h(4,3), surfsIDs(4,3), surfaces_1(4,2)];
    {
        std::vector<int> row = {
            surfaces_0[3][1],      // surfaces_0(4,2)
            surfsIDs[3][1],        // surfsIDs(4,2)
            surfsIDs_h[3][1],      // surfsIDs_h(4,2)
            surfsIDs_h[3][2],      // surfsIDs_h(4,3)
            surfsIDs[3][2],        // surfsIDs(4,3)
            surfaces_1[3][1]       // surfaces_1(4,2)
        };
        s_loop.push_back(row);
    }

    //
    // FOURTH LAYER
    //
    for (int i = 0; i < 1; ++i) {
        // s_loop = [s_loop; surfaces_0(4,i), surfsIDs(4,i), surfsIDs_h(4,i), surfsIDs(4,i+1), surfsIDs_h(5,i), surfaces_1(4,i)];
        std::vector<int> row = {
            surfaces_0[3][i],
            surfsIDs[3][i],
            surfsIDs_h[3][i],
            surfsIDs[3][i + 1],
            surfsIDs_h[4][i],
            surfaces_1[3][i]
        };
        s_loop.push_back(row);
    }

    // loop i = 2..7
    for (int i = 2; i < 8; ++i) {
        // s_loop = [s_loop; surfaces_0(4,i), surfsIDs(4,i), surfsIDs_h(4,i+1), surfsIDs(4,i+1), surfsIDs_h(5,i-1), surfaces_1(4,i)];
        std::vector<int> row = {
            surfaces_0[3][i],
            surfsIDs[3][i],
            surfsIDs_h[3][i + 1],
            surfsIDs[3][i + 1],
            surfsIDs_h[4][i - 1],
            surfaces_1[3][i]
        };
        s_loop.push_back(row);
    }

    //
    // LAST LAYER
    //
    for (int i = 0; i < 7; ++i) {
        // s_loop = [s_loop; surfaces_0(5,i), surfsIDs(5,i), surfsIDs_h(5,i), surfsIDs(5,i+1), surfsIDs_h(6,i), surfaces_1(5,i)];
        std::vector<int> row = {
            surfaces_0[4][i],
            surfsIDs[4][i],
            surfsIDs_h[4][i],
            surfsIDs[4][i + 1],
            surfsIDs_h[5][i],
            surfaces_1[4][i]
        };
        s_loop.push_back(row);
    }


    //
    // FAROUT - BOTTOM
    //
    for (int i = 0; i < 7; ++i) {
        // s_loop = [s_loop; surfaces_0(6,i), surfsIDs(6,i), surfsIDs_h(1,i), surfsIDs(6,i+1), surfsIDs_h(7,i), surfaces_1(6,i)];
        std::vector<int> row = {
            surfaces_0[5][i],
            surfsIDs[5][i],
            surfsIDs_h[0][i],
            surfsIDs[5][i + 1],
            surfsIDs_h[6][i],
            surfaces_1[5][i]
        };
        s_loop.push_back(row);
    }

    //
    // FAROUT - UP
    //
    for (int i = 0; i < 7; ++i) {
        // s_loop = [s_loop; surfaces_0(7,i), surfsIDs(7,i), surfsIDs_h(6,i), surfsIDs(7,i+1), surfsIDs_h(8,i), surfaces_1(7,i)];
        std::vector<int> row = {
            surfaces_0[6][i],
            surfsIDs[6][i],
            surfsIDs_h[5][i],
            surfsIDs[6][i + 1],
            surfsIDs_h[7][i],
            surfaces_1[6][i]
        };
        s_loop.push_back(row);
    }


    // TIP REGION
    if(case_surf){
        std::vector<int> row = {
            tip_surfaces_0[0],
            surfsIDs[2][2],
            surfsIDs_h[2][2],
            surfTipIDs[0],
            surfsIDs_h[3][2],
            tip_surfaces_1[0]
        };
        s_loop.push_back(row);

        row = {
            tip_surfaces_0[1],
            surfTipIDs[0],
            surfsIDs_h[2][3],
            surfTipIDs[1],
            surfsIDs_h[3][3],
            tip_surfaces_1[1]
        };
        s_loop.push_back(row);

        row = {
            tip_surfaces_0[2],
            surfTipIDs[1],
            surfsIDs_h[2][4],
            surfTipIDs[2],
            surfsIDs_h[3][4],
            tip_surfaces_1[2]
        };
        s_loop.push_back(row);

        row = {
            tip_surfaces_0[3],
            surfTipIDs[2],
            surfsIDs_h[2][5],
            surfTipIDs[3],
            surfsIDs_h[3][5],
            tip_surfaces_1[3]
        };
        s_loop.push_back(row);

        row = {
            tip_surfaces_0[4],
            surfTipIDs[3],
            surfsIDs_h[2][6],
            surfsIDs[2][3],
            surfsIDs_h[3][6],
            tip_surfaces_1[4]
        };
        s_loop.push_back(row);

    }


    // Now build volumes: for each row in s_loop, create a surface loop and a volume.
    for (size_t loops = 0; loops < s_loop.size(); ++loops) {
        int loopID = static_cast<int>(loops) + start_loops + 1;
        char buf[256];
        std::sprintf(buf, "Surface Loop(%d) = {%d, %d, %d, %d, %d, %d};\n", loopID,
                     s_loop[loops][0], s_loop[loops][1], s_loop[loops][2],
                     s_loop[loops][3], s_loop[loops][4], s_loop[loops][5]);
        oss << buf;
        std::sprintf(buf, "Volume(%d) = {%d}; \n", loopID, loopID);
        oss << buf;
        std::sprintf(buf, "Transfinite Volume {%d}; \n", loopID);
        oss << buf;
        std::sprintf(buf, "Recombine Volume{%d};\n", loopID);
        oss << buf;
        Vols.push_back(loopID);
    }
    
    // Set the output string.
    str = oss.str();
}


// Volumes between two blade sections: same as build_volumes_tip without the tip-gap blocks
void build_volumes(const std::vector<std::vector<int>> &h_lines_0,
                   const std::vector<std::vector<int>> &v_lines_0,
                   const std::vector<std::vector<int>> &surfaces_0,
                   const std::vector<std::vector<int>> &points_0,
                   const std::vector<std::vector<int>> &h_lines_1,
                   const std::vector<std::vector<int>> &v_lines_1,
                   const std::vector<std::vector<int>> &surfaces_1,
                   const std::vector<std::vector<int>> &points_1,
                   int start_line_index,
                   int start_loops,
                   int NpointsRadial,
                   double factor,
                   std::string &str,
                   int &end_line_index,
                   std::vector<std::vector<int>> &surfsIDs_h,
                   std::vector<std::vector<int>> &surfsIDs,
                   std::vector<int> &Vols) {
    const std::vector<int> no_tip;
    build_volumes_tip(h_lines_0, v_lines_0, surfaces_0, points_0, no_tip, no_tip,
                      h_lines_1, v_lines_1, surfaces_1, points_1, no_tip, no_tip,
                      start_line_index, start_loops, NpointsRadial, factor,
                      str, end_line_index, surfsIDs_h, surfsIDs,
                      false, Vols);
}
