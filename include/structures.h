#ifndef STRUCTURES_H
#define STRUCTURES_H

#include <vector>

struct AirfoilData {
    std::vector<double> x_interp;
    std::vector<double> y_interp;
    std::vector<double> s;
    std::vector<double> s_interp;
    std::vector<double> dx;
    std::vector<double> dy;
    std::vector<double> ds_interp;
    std::vector<double> nx_interp;
    std::vector<double> ny_interp;
};


struct SectionData {
    std::vector<double> leadingEdgeShift;  // {LE_x_shift, LE_y_shift}
    double angle;
    double scaleFactor;
    double radialHeight;
    AirfoilData airfoilData;
};

#endif // STRUCTURES_H