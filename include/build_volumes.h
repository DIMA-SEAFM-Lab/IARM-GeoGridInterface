#ifndef BUILD_VOLUMES_H
#define BUILD_VOLUMES_H

#include <vector>
#include <string>

// build_volumes builds the volume definitions (curve loops, surfaces, and volumes)
// from the given horizontal and vertical lines, surfaces and points matrices.
// 
// Input parameters:
//   h_lines_0, v_lines_0, surfaces_0, points_0 : Matrices (2D vectors) from the first mesh section.
//   h_lines_1, v_lines_1, surfaces_1, points_1 : Matrices (2D vectors) from the next mesh section.
//   start_line_index: starting line tag to use.
//   start_loops: starting value for curve loop numbering.
//   NpointsRadial: number of points in the radial direction.
//   factor: progression factor for transfinite curves.
// 
// Output parameters (passed by reference):
//   str            : Output string containing the generated .geo commands.
//   end_line_index : Final line index after volume building.
//   surfsIDs_h     : Matrix (2D vector) holding the surface IDs for horizontal curves.
//   surfsIDs       : Matrix (2D vector) holding the surface IDs for vertical curves.
//   Vols           : Vector containing the volume IDs.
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
                   std::vector<int> &Vols);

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
    std::vector<int> &Vols);

#endif // BUILD_VOLUMES_H
