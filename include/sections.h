#ifndef SECTIONS_H
#define SECTIONS_H

#include <vector>
#include <string>
#include "structures.h"


AirfoilData read_airfoil_and_interpolate(const std::string& file_name, int n, bool plotActive = false);

std::vector<double> spline(std::vector<double>& x, std::vector<double>& y, std::vector<double>& x_interp);

class Sections {
public:
    Sections() = default;
    // Reads <filepath>/Airfoils/sections/ and interpolates NzoneTotal radial sections
    Sections(const std::string& filename, int NzoneTotal, double hub_BL_thickness);


    // Function to load data from CSV file
    void loadFromCSV(const std::string& filename);

    // Function to process and scale the sections
    void processSections();
    void augmentSections(int NzoneTotal, double BL_tip);

    std::string filepath_;

    int n = 501;

    std::vector<SectionData> sectionDataBase;
    std::vector<SectionData> sectionData;
    double r_hub_O_c;
    double hub_BL_thickness;

private:
    std::vector<std::vector<double>> importedSections;
    double referenceChord;
    double shiftX, shiftY;

    std::vector<double> createSigmoidSpacing(int NzoneTotal, double start, double end);

};

#endif // SECTIONS_H
