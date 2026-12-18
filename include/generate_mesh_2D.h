// generateMesh2D.h
#ifndef GENERATEMESH2D_H
#define GENERATEMESH2D_H

#include <string>
#include <vector>
#include "structures.h"

// Structure holding the final mesh-generation outputs.
struct Mesh2DOutput {
    std::string geoCommands;                      // Complete .geo file content (as a string)
    std::vector<std::vector<int>> h_lines;        // 8 rows x 9 columns (horizontal line sets)
    std::vector<std::vector<int>> v_lines;        // 7 rows x 9 columns (vertical line sets)
    std::vector<std::vector<int>> surfaces;       // 7 rows x 8 columns (surface connectivity)
    std::vector<int> tip_lines;        
    std::vector<int> tip_surfaces;
    std::vector<std::vector<int>> points;         // 8 rows x 10 columns (points table)
    int line_index;                               // Final line index value
    std::vector<int> airfoil_N_points_new;        // Newly computed airfoil points numbers
};


// 2D block-structured mesh of the tip section (tip gap layers between blade tip and casing)
Mesh2DOutput generateMesh2D_tip(SectionData &data_sect,
    double r_hub_O_c,
    int Nb,
    double offset_distance,
    int point_index_start,
    int initial_line_index,
    int initial_surface_ID,
    double h,
    double dx_airfoil,
    double wake_length,
    double dx_wake,
    double firstLayerThickness_LE,
    double firstLayerThickness_TE,
    double firstLayerThickness_y,
    double firstLayerThickness_wake,
    double firstLayerThickness_farfield,
    int NpointsVertical,
    int NpointsTE,
    int N_points_inlet,
    int LETE_2_farField,
    int section_counter,
    const std::vector<int>& airfoil_N_points,
    double shift_inlet_outlet,
    int N_points_far_out,
    bool case_surf,
    double tip_gap_height,
    double relaxation_of_factor_outline,
    bool opencascade);

// 2D block-structured mesh of one blade section; returns the .geo commands and the
// line/surface/point tables used to connect consecutive sections into volumes
Mesh2DOutput generateMesh2D(SectionData &data_sect,
                            double r_hub_O_c,
                            int Nb,
                            double offset_distance,
                            int point_index_start,
                            int initial_line_index,
                            int initial_surface_ID,
                            double h,
                            double dx_airfoil,
                            double wake_length,
                            double dx_wake,
                            double firstLayerThickness_LE,
                            double firstLayerThickness_TE,
                            double firstLayerThickness_y,
                            double firstLayerThickness_wake,
                            double firstLayerThickness_farfield,
                            int NpointsVertical,
                            int NpointsTE,
                            int N_points_inlet,
                            int LETE_2_farField,
                            int section_counter,
                            const std::vector<int>& airfoil_N_points,
                            double shift_inlet_outlet,
                            int N_points_far_out,
                            bool hub_BL,
                            double hub_BL_thickness,
                            double relaxation_of_factor_outline,
                            bool opencascade);

// Dependent functions declarations
void offset_lines(const std::vector<double>& x_interp, const std::vector<double>& y_interp,
                  const std::vector<double>& s, const std::vector<double>& s_interp,
                  const std::vector<double>& dx, const std::vector<double>& dy,
                  const std::vector<double>& nx_interp, const std::vector<double>& ny_interp,
                  double offset_distance, int n, bool plotActive,
                  std::vector<double>& s_interp_offset, std::vector<double>& x_offset, std::vector<double>& y_offset);

void calculatePointsInProgression(double a, double L, double dx_desired,
                                  double &r, int &N, double &dx_actual);

 double calculateProgressionFactor(int N, double a, double L);

void external_domain_turbo_structured(double l, double h, double Z, int last_point, int &line_index,
                                        int LE_outline_down_down, int LE_outline_down, int LE_outline_up, int LE_outline_up_up,
                                        int TE_wake_down_down, int TE_wake_down, int TE_wake_up, int TE_wake_up_up,
                                        const std::vector<double>& x_offset, const std::vector<double>& y_offset,
                                        int point_index_start_offsets,
                                        const std::vector<int>& OFFSET_POINTS,
                                        const std::vector<std::vector<double>>& WAKE_POINTS_BACK,
                                        double offset_distance,
                                        double angle,
                                        int &final_point,
                                        std::vector<int>& down_lines, std::vector<int>& up_lines,
                                        std::vector<std::vector<double>>& down_points, std::vector<std::vector<double>>& up_points,
                                        int &inlet_down, int &inlet_down_LE, int &LE, int &inlet_up_LE, int &inlet_up,
                                        std::vector<std::vector<double>>& inlet_mid_points,
                                        int &outlet_down, int &outlet_down_TE, int &TE, int &outlet_up_TE, int &outlet_up,
                                        std::vector<std::vector<double>>& outlet_mid_points,
                                        int &le_2_inlet_down_down, int &le_2_inlet_down, int &le_2_inlet_up, int &le_2_inlet_up_up,
                                        int &te_2_outlet_down_down, int &te_2_outlet_down, int &te_2_outlet_up, int &te_2_outlet_up_up,
                                        std::vector<std::vector<double>>& corners, std::vector<std::vector<double>>& guides,
                                        std::string &str_out);

std::vector<double> spline(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& x_interp);

#endif // GENERATEMESH2D_H
