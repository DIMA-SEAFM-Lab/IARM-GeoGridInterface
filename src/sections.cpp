#include "sections.h"
#include <iostream>
#include <cmath>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <vector>
#include <stdexcept>


// Helper function to create sigmoid spacing
std::vector<double> Sections::createSigmoidSpacing(int NzoneTotal, double start, double end) {
    std::vector<double> x(NzoneTotal);
    std::vector<double> dr_vec(NzoneTotal);
    
    for (int i = 0; i < NzoneTotal; ++i) {
        x[i] = i / double(NzoneTotal - 1);
        double transformation = 0.5 * (1 - std::cos(M_PI * x[i]));
        dr_vec[i] = start + transformation * (end - start);
    }
    
    return dr_vec;
}

// Helper function to read CSV file
std::vector<std::vector<double>> readCSV(const std::string& filename) {
    std::vector<std::vector<double>> data;
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error: Could not open file " << filename << std::endl;
        return data;
    }

    std::string line;
    bool headerSkipped = false;
    while (std::getline(file, line)) {
        // Skip the first header line
        if (!headerSkipped) {
            headerSkipped = true;
            continue;
        }

        std::istringstream ss(line);
        std::vector<double> row;
        std::string cell;
        while (std::getline(ss, cell, ',')) {
            row.push_back(std::stod(cell)); // Convert string to double
        }
        data.push_back(row);
    }

    file.close();
    return data;
}

// Constructor
Sections::Sections(const std::string& filepath, int NzoneTotal, double hub_BL_thickness) {
    filepath_ = filepath;
    std::string filename = filepath_+"Airfoils/sections/sections_summary.csv";
    loadFromCSV(filename);
    processSections();
    //interpolate over defined zones
    augmentSections(NzoneTotal, hub_BL_thickness);
}

// Load section data from CSV
void Sections::loadFromCSV(const std::string& filename) {
    importedSections = readCSV(filename);
    if (importedSections.empty())
        throw std::runtime_error("Error: no blade sections read from " + filename);

    // Compute reference chord based on the first section
    referenceChord = 0.001 * (1.0 / importedSections[0][3]); // Scale Factor column
    //r_hub_O_c = 0.124 / referenceChord;
    r_hub_O_c = 0.001*importedSections[0][2]/referenceChord;
    
    // Shifts for leading edge alignment
    shiftY = importedSections[0][0]; // Leading Edge Rot Axis
    shiftX = importedSections[0][1]; // Leading Edge Edgewise Axis
}

// Function to perform cubic spline interpolation
std::vector<double> spline(std::vector<double>& x, std::vector<double>& y, std::vector<double>& x_interp) {
    size_t n = x.size();
    if (n < 2) {
        throw std::runtime_error("Spline interpolation requires at least two points.");
    }

    std::vector<double> a(y), b(n, 0.0), c(n, 0.0), d(n, 0.0), h(n - 1), alpha(n - 1);
    
    // Step 1: Compute step sizes h
    for (size_t i = 0; i < n - 1; ++i) {
        h[i] = x[i + 1] - x[i];
    }

    // Step 2: Compute the coefficients alpha
    for (size_t i = 1; i < n - 1; ++i) {
        alpha[i] = (3.0 / h[i]) * (a[i + 1] - a[i]) - (3.0 / h[i - 1]) * (a[i] - a[i - 1]);
    }

    // Step 3: Solve tridiagonal system for c
    std::vector<double> l(n, 0.0), mu(n, 0.0), z(n, 0.0);
    l[0] = 1.0;
    for (size_t i = 1; i < n - 1; ++i) {
        l[i] = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1];
        mu[i] = h[i] / l[i];
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
    }
    l[n - 1] = 1.0;

    // Step 4: Compute c, b, d coefficients
    for (int j = n - 2; j >= 0; --j) {
        c[j] = z[j] - mu[j] * c[j + 1];
        b[j] = (a[j + 1] - a[j]) / h[j] - h[j] * (c[j + 1] + 2.0 * c[j]) / 3.0;
        d[j] = (c[j + 1] - c[j]) / (3.0 * h[j]);
    }

    // Step 5: Compute interpolated values
    std::vector<double> y_interp(x_interp.size(), 0.0);
    for (size_t i = 0; i < x_interp.size(); ++i) {
        // Find the interval where x_interp[i] belongs
        size_t j = n - 2;
        for (size_t k = 0; k < n - 1; ++k) {
            if (x_interp[i] >= x[k] && x_interp[i] <= x[k + 1]) {
                j = k;
                break;
            }
        }

        double dx = x_interp[i] - x[j];
        y_interp[i] = a[j] + b[j] * dx + c[j] * dx * dx + d[j] * dx * dx * dx;
    }

    return y_interp;
}


// Helper function to read CSV file with x, y coordinates
std::vector<std::vector<double>> readXYData(const std::string& filename) {
    std::vector<std::vector<double>> data;
    std::ifstream file(filename);

    if (!file.is_open()) {
        throw std::runtime_error("Error: File does not exist or is not readable: " + filename);
    }

    std::string line;
    bool headerSkipped = false;
    while (std::getline(file, line)) {
        // Skip the first header line
        if (!headerSkipped) {
            headerSkipped = true;
            continue;
        }
        std::istringstream ss(line);
        std::vector<double> row;
        std::string cell;
        while (std::getline(ss, cell, ',')) {
            row.push_back(std::stod(cell)); // Convert string to double
        }
        if (row.size() == 2) { // Ensure we have x, y pairs
            data.push_back(row);
        }
    }

    file.close();
    return data;
}

// Function to compute cumulative distance s
std::vector<double> computeCurvilinearAbscissa(const std::vector<double>& x, const std::vector<double>& y) {
    std::vector<double> s(x.size(), 0.0);
    for (size_t i = 1; i < x.size(); ++i) {
        s[i] = s[i - 1] + std::sqrt(std::pow(x[i] - x[i - 1], 2) + std::pow(y[i] - y[i - 1], 2));
    }
    return s;
}

// Function to read airfoil and interpolate
AirfoilData read_airfoil_and_interpolate(const std::string& file_name, int n, bool plotActive) {
    AirfoilData airfoilData;
    std::string full_path = file_name;

    // Read x, y data from file
    std::vector<std::vector<double>> rawData = readXYData(full_path);
    std::vector<double> x, y;
    for (const auto& row : rawData) {
        x.push_back(row[0]);
        y.push_back(row[1]);
    }

    // We need that the points go from TE on suction side to TE on pressure side. Sometimes the order is opposite, we check if the y coordinate at 1/4 of the rows is negative, if it is, then we flip the vectors x and y
    if (y[y.size() / 4] < 0) {
        std::reverse(x.begin(), x.end());
        std::reverse(y.begin(), y.end());
    }

    // Compute curvilinear abscissa s
    airfoilData.s = computeCurvilinearAbscissa(x, y);

    // Generate equally spaced s_interp
    airfoilData.s_interp.resize(n);
    double s_max = airfoilData.s.back();
    for (int i = 0; i < n; ++i) {
        airfoilData.s_interp[i] = (i / double(n - 1)) * s_max;
    }

    // Interpolate x, y coordinates using splines 
    airfoilData.x_interp = spline(airfoilData.s, x, airfoilData.s_interp);
    airfoilData.y_interp = spline(airfoilData.s, y, airfoilData.s_interp);

    // Compute finite differences for dx, dy
    airfoilData.dx.resize(n);
    airfoilData.dy.resize(n);
    airfoilData.ds_interp.resize(n);
    airfoilData.nx_interp.resize(n);
    airfoilData.ny_interp.resize(n);

    for (int i = 1; i < n - 1; ++i) {
        airfoilData.dx[i] = (airfoilData.x_interp[i + 1] - airfoilData.x_interp[i - 1]) / 2.0;
        airfoilData.dy[i] = (airfoilData.y_interp[i + 1] - airfoilData.y_interp[i - 1]) / 2.0;
    }

    // Handle boundaries (forward and backward differences)
    airfoilData.dx[0] = airfoilData.x_interp[1] - airfoilData.x_interp[0];
    airfoilData.dy[0] = airfoilData.y_interp[1] - airfoilData.y_interp[0];
    airfoilData.dx[n - 1] = airfoilData.x_interp[n - 1] - airfoilData.x_interp[n - 2];
    airfoilData.dy[n - 1] = airfoilData.y_interp[n - 1] - airfoilData.y_interp[n - 2];

    // Compute ds_interp and normals
    for (int i = 0; i < n; ++i) {
        airfoilData.ds_interp[i] = std::sqrt(airfoilData.dx[i] * airfoilData.dx[i] + airfoilData.dy[i] * airfoilData.dy[i]);
        if (airfoilData.ds_interp[i] > 1e-10) { // Avoid division by zero
            airfoilData.nx_interp[i] = -airfoilData.dy[i] / airfoilData.ds_interp[i];
            airfoilData.ny_interp[i] = airfoilData.dx[i] / airfoilData.ds_interp[i];
        } else {
            airfoilData.nx_interp[i] = 0.0;
            airfoilData.ny_interp[i] = 0.0;
        }
    }

    return airfoilData;
}


// Process and scale sections
void Sections::processSections() {
    for (size_t i = 0; i < importedSections.size(); ++i) {
        std::vector<double>& section = importedSections[i];

        double scaleFactor = (0.001 * (1.0 / section[3])) / referenceChord;
        // Leading-edge shifts relative to the hub section, mm -> m, scaled by the hub chord
        double LE_x_shift = ((section[1] - shiftX) * 0.001 / referenceChord) - 0.5;
        double LE_y_shift = ((section[0] - shiftY) * 0.001 / referenceChord);
        double R = 0.001 * section[2] / referenceChord;
        double angle = section[4];

        // Read section airfoil data 
        std::string file_name = filepath_ + "Airfoils/sections/section_" + std::to_string(i) + ".csv";
        
        // Read and interpolate airfoil data
        bool plotActive = false; // We are not plotting in C++
        AirfoilData airfoil = read_airfoil_and_interpolate(file_name, n, plotActive);

        // Check trailing edge consistency for x_interp (both sides must end at the same x)
        if (airfoil.x_interp[0] != airfoil.x_interp.back()) {
            std::cout << "CHECK YOUR TRAILING EDGE, x_PS not equal to x_SS: "
                    << std::abs(airfoil.x_interp[0] - airfoil.x_interp.back()) << " "
                    << airfoil.x_interp[0] << " " << airfoil.x_interp.back() << std::endl;
            if (airfoil.x_interp[0] > airfoil.x_interp.back())
                airfoil.x_interp.back() = airfoil.x_interp[0];
            else
                airfoil.x_interp[0] = airfoil.x_interp.back();
        }

        // Close the trailing edge if the two sides are (almost) coincident
        if (std::abs(airfoil.y_interp[0] - airfoil.y_interp.back()) < 1e-5) {
            airfoil.y_interp[0] = airfoil.y_interp.back();
            airfoil.x_interp[0] = airfoil.x_interp.back();
        }

        // Print some results for debugging
        std::cout << "Interpolated Airfoil Data (First 5 Points):\n";
        for (int i = 0; i < 5; ++i) {
            std::cout << "x: " << airfoil.x_interp[i] << ", y: " << airfoil.y_interp[i] << ", nx: " 
                    << airfoil.nx_interp[i] << ", ny: " << airfoil.ny_interp[i] << "\n";
        }


        // Store processed section data
        sectionDataBase.push_back({
            {LE_x_shift, LE_y_shift},  // Leading edge shift
            angle,                     // Angle
            scaleFactor,                // Scale factor
            R - r_hub_O_c,              // Radial height
            airfoil                 // Airfoil data
        });
    }
}


void Sections::augmentSections(int NzoneTotal, double BL_tip) {
    // Initialize section data vectors
    sectionData.resize(NzoneTotal);

    // Create a vector with the new spacing
    std::vector<double> dr_vec = createSigmoidSpacing(NzoneTotal-1, sectionDataBase.front().radialHeight, sectionDataBase.back().radialHeight - BL_tip);
    dr_vec.push_back(sectionDataBase.back().radialHeight);
    std::vector<double> leadingEdgeShift_x_vector;
    std::vector<double> leadingEdgeShift_y_vector;
    std::vector<double> angle_vector;
    std::vector<double> scaleFactor_vector;
    std::vector<double> sectionData_dr;
    for(size_t i = 0; i < sectionDataBase.size(); i++){
        leadingEdgeShift_x_vector.push_back(sectionDataBase[i].leadingEdgeShift[0]);
        leadingEdgeShift_y_vector.push_back(sectionDataBase[i].leadingEdgeShift[1]);
        angle_vector.push_back(sectionDataBase[i].angle);
        scaleFactor_vector.push_back(sectionDataBase[i].scaleFactor);
        sectionData_dr.push_back(sectionDataBase[i].radialHeight);
    }

    // Spline interpolation for each parameter
    for (int i = 0; i < NzoneTotal; ++i) {
        std::vector<double> dr = {dr_vec[i]};

        // Interpolating parameters
        double xc = spline(sectionData_dr, leadingEdgeShift_x_vector, dr)[0];
        double yc = spline(sectionData_dr, leadingEdgeShift_y_vector, dr)[0];
        double angle = spline(sectionData_dr, angle_vector, dr)[0];
        double scaleFactor = spline(sectionData_dr, scaleFactor_vector, dr)[0];

        // Interpolating airfoil data
        AirfoilData airfoilData;
        airfoilData.x_interp.resize(n);
        airfoilData.y_interp.resize(n);
        airfoilData.s.resize(n);
        airfoilData.s_interp.resize(n);
        airfoilData.dx.resize(n);
        airfoilData.dy.resize(n);
        airfoilData.ds_interp.resize(n);
        airfoilData.nx_interp.resize(n);
        airfoilData.ny_interp.resize(n);

        for (int j = 0; j < n; ++j) {
            std::vector<double> airfoilData_x_interp_j;
            std::vector<double> airfoilData_y_interp_j;
            std::vector<double> airfoilData_s_j;
            std::vector<double> airfoilData_s_interp_j;
            std::vector<double> airfoilData_dx_j;
            std::vector<double> airfoilData_dy_j;
            std::vector<double> airfoilData_ds_interp_j;
            std::vector<double> airfoilData_nx_interp_j;
            std::vector<double> airfoilData_ny_interp_j;

            for(size_t i = 0; i < sectionDataBase.size(); i++){
                airfoilData_x_interp_j.push_back(sectionDataBase[i].airfoilData.x_interp[j]);
                airfoilData_y_interp_j.push_back(sectionDataBase[i].airfoilData.y_interp[j]);
                // `s` holds the raw input points (fewer than n): clamp the index
                const std::vector<double>& s_raw = sectionDataBase[i].airfoilData.s;
                airfoilData_s_j.push_back(s_raw[std::min<size_t>(j, s_raw.size() - 1)]);
                airfoilData_s_interp_j.push_back(sectionDataBase[i].airfoilData.s_interp[j]);
                airfoilData_dx_j.push_back(sectionDataBase[i].airfoilData.dx[j]);
                airfoilData_dy_j.push_back(sectionDataBase[i].airfoilData.dy[j]);
                airfoilData_ds_interp_j.push_back(sectionDataBase[i].airfoilData.ds_interp[j]);
                airfoilData_nx_interp_j.push_back(sectionDataBase[i].airfoilData.nx_interp[j]);
                airfoilData_ny_interp_j.push_back(sectionDataBase[i].airfoilData.ny_interp[j]);

            }

            airfoilData.x_interp[j] = spline(sectionData_dr, airfoilData_x_interp_j, dr)[0];
            airfoilData.y_interp[j] = spline(sectionData_dr, airfoilData_y_interp_j, dr)[0];
            airfoilData.s[j] = spline(sectionData_dr, airfoilData_s_j, dr)[0];
            airfoilData.s_interp[j] = spline(sectionData_dr, airfoilData_s_interp_j, dr)[0];
            airfoilData.dx[j] = spline(sectionData_dr, airfoilData_dx_j, dr)[0];
            airfoilData.dy[j] = spline(sectionData_dr, airfoilData_dy_j, dr)[0];
            airfoilData.ds_interp[j] = spline(sectionData_dr, airfoilData_ds_interp_j, dr)[0];
            airfoilData.nx_interp[j] = spline(sectionData_dr, airfoilData_nx_interp_j, dr)[0];
            airfoilData.ny_interp[j] = spline(sectionData_dr, airfoilData_ny_interp_j, dr)[0];

        }

        // Storing processed data
        sectionData[i] = {
            {xc, yc},  // Leading edge shift
            angle,    // Angle
            scaleFactor, // Scale factor
            dr[0],       // Radial height
            airfoilData // Airfoil data
        };
    }
}