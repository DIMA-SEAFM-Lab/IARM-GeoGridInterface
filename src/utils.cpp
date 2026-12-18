#include "utils.h"


std::vector<double> rotateVector(const std::vector<double>& X, double angle) {
    if (X.size() < 2) {
        throw std::invalid_argument("Input vector must have at least 2 components.");
    }
    double c = std::cos(angle);
    double s = std::sin(angle);
    std::vector<double> XR(2);
    XR[0] = c * X[0] - s * X[1];
    XR[1] = s * X[0] + c * X[1];
    return XR;
}
