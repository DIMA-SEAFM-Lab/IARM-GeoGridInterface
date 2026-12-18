#include "generate_mesh_2D.h"
#include "utils.h"
#include <iomanip>
#include <iostream>
#include <sstream>
#include <cstdio>
#include <cmath>
#include <algorithm>
#include <numeric>


// ////////////////////////////////////////////////////////////////////////////
// offset_lines: offset curve of the airfoil at distance offset_distance along the normals
void offset_lines(const std::vector<double>& x_interp, const std::vector<double>& y_interp,
    const std::vector<double>& s, const std::vector<double>& s_interp,
    const std::vector<double>& dx, const std::vector<double>& dy,
    const std::vector<double>& nx_interp, const std::vector<double>& ny_interp,
    double offset_distance, int n, bool /*plotActive*/,
    std::vector<double>& s_interp_offset, std::vector<double>& x_offset, std::vector<double>& y_offset) {
// Force offset_distance to be negative
offset_distance = -std::abs(offset_distance);
// Use s_interp from input
s_interp_offset = s_interp;
// Compute offset coordinates via spline interpolation plus offset in normal direction
// (spline() is defined in sections.cpp)
std::vector<double> tempNx = spline(s_interp, nx_interp, s_interp_offset);
std::vector<double> tempNy = spline(s_interp, ny_interp, s_interp_offset);
x_offset = spline(s_interp, x_interp, s_interp_offset);
y_offset = spline(s_interp, y_interp, s_interp_offset);
for (size_t i = 0; i < x_offset.size(); ++i) {
x_offset[i] += offset_distance * tempNx[i];
y_offset[i] += offset_distance * tempNy[i];
}
// Adjust “tails” of profile:
// Calculate tangents at start and end
double norm_start = std::sqrt(dx[0]*dx[0] + dy[0]*dy[0]);
double norm_end   = std::sqrt(dx.back()*dx.back() + dy.back()*dy.back());
std::vector<double> start_tangent = { dx[0]/norm_start, dy[0]/norm_start };
std::vector<double> end_tangent   = { dx.back()/norm_end, dy.back()/norm_end };
// For points with x > 1, filter them out 
std::vector<double> x_offset_filtered;
std::vector<double> y_offset_filtered;
for (size_t i = 0; i < x_offset.size(); ++i) {
    if (x_offset[i] <= 1.0) {
        x_offset_filtered.push_back(x_offset[i]);
        y_offset_filtered.push_back(y_offset[i]);
    }
}
x_offset = x_offset_filtered;
y_offset = y_offset_filtered;

// Compute adjusted start and end y
double start_y = y_offset.front() + (1 - x_offset.front()) * (start_tangent[1]/start_tangent[0]);
double end_y   = y_offset.back()  + (1 - x_offset.back()) * (end_tangent[1]/end_tangent[0]);
// Append and prepend point at x=1
x_offset.insert(x_offset.begin(), 1);
y_offset.insert(y_offset.begin(), start_y);
x_offset.push_back(1);
y_offset.push_back(end_y);
// Recompute cumulative s_interp_offset from the offset points
s_interp_offset.clear();
s_interp_offset.push_back(0);
for (size_t i = 1; i < x_offset.size(); ++i) {
double ds = std::sqrt(std::pow(x_offset[i]-x_offset[i-1],2) +
                std::pow(y_offset[i]-y_offset[i-1],2));
s_interp_offset.push_back(s_interp_offset.back() + ds);
}
}

// ////////////////////////////////////////////////////////////////////////////
// calculatePointsInProgression: geometric progression (first size a, length L) that gives a last cell close to dx_desired
void calculatePointsInProgression(double a, double L, double dx_desired,
                    double &r, int &N, double &dx_actual) {
// Calculate progression factor r
r = (L - a) / (L - dx_desired);
// Calculate number of points N (non-integer initially)
double N_temp = std::log(dx_desired / a) / std::log(r) + 1;
// Guard against an undefined progression (e.g. dx_desired >= L or a >= L)
if (!std::isfinite(N_temp)) {
std::cerr << "Warning: progression not defined for a=" << a << ", L=" << L
          << ", dx_desired=" << dx_desired << "; using 2 points." << std::endl;
N_temp = 2;
}
N = static_cast<int>(std::round(N_temp));
// Recompute dx_actual using integer N
dx_actual = a * std::pow(r, N - 1);
// Compute total length L_actual for verification
double L_actual = a * (1 - std::pow(r, N)) / (1 - r);
// (Optional: print warnings if tolerances are exceeded)
if (std::abs(dx_actual - dx_desired) > 1e-6 || std::abs(L_actual - L) > 1e-6)
std::cerr << "Warning: Computed dx_actual or L_actual differ from desired values." << std::endl;
// Also print results:
std::printf("Progression factor r: %f\n", r);
std::printf("Number of points N: %d\n", N);
std::printf("Final step dx_actual: %f\n", dx_actual);
std::printf("Total length L_actual: %f\n", L_actual);
}

// ////////////////////////////////////////////////////////////////////////////
// external_domain_turbo_structured: structured blocks between the airfoil offset and the periodic/inlet/outlet boundaries
void external_domain_turbo_structured(double l, double h, double Z, int last_point, int &line_index,
                          int LE_outline_down_down, int LE_outline_down, int LE_outline_up, int LE_outline_up_up,
                          int TE_wake_down_down, int TE_wake_down, int TE_wake_up, int TE_wake_up_up,
                          const std::vector<double>& x_offset, const std::vector<double>& y_offset,
                          int point_index_start_offsets,
                          const std::vector<int>& OFFSET_POINTS,
                          const std::vector<std::vector<double>>& WAKE_POINTS_BACK,
                          double offset_distance, double angle,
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
                          std::string &str_out) {
std::ostringstream oss;
oss << std::setprecision(10);
oss << "// Domain geometry" << std::endl;
double dz = 0.25, dz_in = 0.05;

corners.clear();
guides.clear();

// Initialize N_segments_up_and_down
int N_segments_up_and_down = 7;

// Allocate down_points, down_lines, up_points, up_lines
down_points.resize(N_segments_up_and_down + 1, std::vector<double>(3, 0.0));
down_lines.resize(N_segments_up_and_down, 0);

up_points.resize(N_segments_up_and_down + 1, std::vector<double>(3, 0.0));
up_lines.resize(N_segments_up_and_down, 0);

for (int i = 0; i < N_segments_up_and_down + 1; ++i) {
    down_points[i][0] = last_point + (i + 1);
}
double endDownPoints = down_points.back()[0];
for (int i = 0; i < N_segments_up_and_down + 1; ++i) {
    up_points[i][0] = endDownPoints + (i + 1);
}

// down_points(2,2) = x_offset(OFFSET_POINTS(8)-point_index_start_offsets);
down_points[1][1] = x_offset[OFFSET_POINTS[7] - point_index_start_offsets];
down_points[2][1] = x_offset[OFFSET_POINTS[8] - point_index_start_offsets];
down_points[3][1] = x_offset[OFFSET_POINTS[9] - point_index_start_offsets];
down_points[4][1] = x_offset[OFFSET_POINTS[10] - point_index_start_offsets];
down_points[5][1] = x_offset[OFFSET_POINTS[11] - point_index_start_offsets];
down_points[6][1] = WAKE_POINTS_BACK[3][1];

up_points[1][1] = x_offset[OFFSET_POINTS[4] - point_index_start_offsets];
up_points[2][1] = x_offset[OFFSET_POINTS[3] - point_index_start_offsets];
up_points[3][1] = x_offset[OFFSET_POINTS[2] - point_index_start_offsets];
up_points[4][1] = x_offset[OFFSET_POINTS[1] - point_index_start_offsets];
up_points[5][1] = x_offset[OFFSET_POINTS[0] - point_index_start_offsets];
up_points[6][1] = WAKE_POINTS_BACK[0][1];


for (int i = 0; i < (int)down_points.size(); ++i) {
    down_points[i][2] = -h;
}
for (int i = 0; i < (int)up_points.size(); ++i) {
    up_points[i][2] = h;
}

// down_points(1,2) = -l/2; up_points(1,2) = -l/2; down_points(end,2) = l/2; up_points(end,2) = l/2;
down_points[0][1] = -l / 2.0;
up_points[0][1] = -l / 2.0;
down_points.back()[1] = l / 2.0;
up_points.back()[1] = l / 2.0;

// mid_LE_down_down = up_points(end,1)+1; ...
int mid_LE_down_down = (int)up_points.back()[0] + 1;
int mid_LE_down      = mid_LE_down_down + 1;
int mid_LE_up        = mid_LE_down + 1;
int mid_LE_up_up     = mid_LE_up + 1;

// inlet_mid_points = [...]
inlet_mid_points.resize(4, std::vector<double>(3, 0.0));
inlet_mid_points[0] = { (double)mid_LE_down_down, -l/2.0, -dz };
inlet_mid_points[1] = { (double)mid_LE_down,      -l/2.0, -dz_in };
inlet_mid_points[2] = { (double)mid_LE_up,        -l/2.0,  dz_in };
inlet_mid_points[3] = { (double)mid_LE_up_up,     -l/2.0,  dz };

// mid_TE_down_down = mid_LE_up_up+1; ...
int mid_TE_down_down = mid_LE_up_up + 1;
int mid_TE_down      = mid_TE_down_down + 1;
int mid_TE_up        = mid_TE_down + 1;
int mid_TE_up_up     = mid_TE_up + 1;

// outlet_mid_points = [...]
outlet_mid_points.resize(4, std::vector<double>(3, 0.0));
outlet_mid_points[0] = { (double)mid_TE_down_down, l/2.0, -dz };
outlet_mid_points[1] = { (double)mid_TE_down,      l/2.0, -dz_in };
outlet_mid_points[2] = { (double)mid_TE_up,        l/2.0,  dz_in };
outlet_mid_points[3] = { (double)mid_TE_up_up,     l/2.0,  dz };

final_point = mid_TE_up_up + 1;

// Lines
for (int i = 0; i < N_segments_up_and_down; ++i) {
    line_index = line_index + 1;
    down_lines[i] = line_index;
    oss << "\nLine(" << down_lines[i] << ") = {" 
        << (int)down_points[i][0] << ", " << (int)down_points[i+1][0] << "};\n";
}

for (int i = 0; i < N_segments_up_and_down; ++i) {
    line_index = line_index + 1;
    up_lines[i] = line_index;
    oss << "Line(" << up_lines[i] << ") = {" 
        << (int)up_points[i][0] << ", " << (int)up_points[i+1][0] << "};\n";
}

line_index = line_index + 1;
inlet_down = line_index;
oss << "Line(" << line_index << ") = {" 
    << (int)down_points[0][0] << ", " << mid_LE_down_down << "};\n";

line_index = line_index + 1;
inlet_down_LE = line_index;
oss << "Line(" << line_index << ") = {" 
    << mid_LE_down_down << ", " << mid_LE_down << "};\n";

line_index = line_index + 1;
LE = line_index;
oss << "Line(" << line_index << ") = {" 
    << mid_LE_down << ", " << mid_LE_up << "};\n";

line_index = line_index + 1;
inlet_up_LE = line_index;
oss << "Line(" << line_index << ") = {" 
    << mid_LE_up << ", " << mid_LE_up_up << "};\n";

line_index = line_index + 1;
inlet_up = line_index;
oss << "Line(" << line_index << ") = {" 
    << mid_LE_up_up << ", " << (int)up_points[0][0] << "};\n";

line_index = line_index + 1;
outlet_down = line_index;
oss << "Line(" << line_index << ") = {" 
    << (int)down_points.back()[0] << ", " << mid_TE_down_down << "};\n";

line_index = line_index + 1;
outlet_down_TE = line_index;
oss << "Line(" << line_index << ") = {" 
    << mid_TE_down_down << ", " << mid_TE_down << "};\n";

line_index = line_index + 1;
TE = line_index;
oss << "Line(" << line_index << ") = {" 
    << mid_TE_down << ", " << mid_TE_up << "};\n";

line_index = line_index + 1;
outlet_up_TE = line_index;
oss << "Line(" << line_index << ") = {" 
    << mid_TE_up << ", " << mid_TE_up_up << "};\n";

line_index = line_index + 1;
outlet_up = line_index;
oss << "Line(" << line_index << ") = {" 
    << mid_TE_up_up << ", " << (int)up_points.back()[0] << "};\n";

// Horizontal lines
line_index = line_index + 1;
le_2_inlet_down_down = line_index;
int point1 = LE_outline_down_down;
int point2 = final_point;
double xp = x_offset[LE_outline_down_down - point_index_start_offsets] - 0.01;
double yp = y_offset[LE_outline_down_down - point_index_start_offsets] - 0.01;
corners.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

int point3 = final_point;
xp = inlet_mid_points[0][1] + 0.02;
yp = inlet_mid_points[0][2] - 0.02 * std::tan(angle);
guides.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

int point4 = mid_LE_down_down;
oss << "Spline(" << line_index << ") = {" 
    << point1 << "," << point2 << "," << point3 << "," << point4 << "};\n";

line_index = line_index + 1;
le_2_inlet_down = line_index;
point1 = LE_outline_down;
point2 = final_point;
xp = x_offset[LE_outline_down - point_index_start_offsets] - 0.01;
yp = y_offset[LE_outline_down - point_index_start_offsets];
corners.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point3 = final_point;
xp = inlet_mid_points[1][1] + 0.02;
yp = inlet_mid_points[1][2] - 0.02 * std::tan(angle);
guides.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point4 = mid_LE_down;
oss << "Spline(" << line_index << ") = {" 
    << point1 << "," << point2 << "," << point3 << "," << point4 << "};\n";

line_index = line_index + 1;
le_2_inlet_up = line_index;
point1 = LE_outline_up;
point2 = final_point;
xp = x_offset[LE_outline_up - point_index_start_offsets] - 0.02;
yp = y_offset[LE_outline_up - point_index_start_offsets];
corners.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point3 = final_point;
xp = inlet_mid_points[2][1] + 0.02;
yp = inlet_mid_points[2][2] - 0.02 * std::tan(angle);
guides.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point4 = mid_LE_up;
oss << "Spline(" << line_index << ") = {" 
    << point1 << "," << point2 << "," << point3 << "," << point4 << "};\n";

line_index = line_index + 1;
le_2_inlet_up_up = line_index;
point1 = LE_outline_up_up;
point2 = final_point;
xp = x_offset[LE_outline_up_up - point_index_start_offsets] - 0.03;
yp = y_offset[LE_outline_up_up - point_index_start_offsets] + 0.02;
corners.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point3 = final_point;
xp = inlet_mid_points[3][1] + 0.02;
yp = inlet_mid_points[3][2] - 0.02 * std::tan(angle);
guides.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point4 = mid_LE_up_up;
oss << "Spline(" << line_index << ") = {" 
    << point1 << "," << point2 << "," << point3 << "," << point4 << "};\n";

// TE
line_index = line_index + 1;
te_2_outlet_down_down = line_index;
point1 = TE_wake_down_down;
point2 = final_point;
xp = WAKE_POINTS_BACK[0][1] + 0.06;
yp = WAKE_POINTS_BACK[0][2];
corners.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point3 = final_point;
xp = outlet_mid_points[0][1] - 0.01;
yp = outlet_mid_points[0][2] + 0.02 * std::tan(angle);
guides.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point4 = mid_TE_down_down;
oss << "Spline(" << line_index << ") = {" 
    << point1 << "," << point2 << "," << point3 << "," << point4 << "};\n";

line_index = line_index + 1;
te_2_outlet_down = line_index;
point1 = TE_wake_down;
point2 = final_point;
xp = WAKE_POINTS_BACK[1][1] + 0.06;
yp = WAKE_POINTS_BACK[1][2];
corners.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point3 = final_point;
xp = outlet_mid_points[1][1] - 0.01;
yp = outlet_mid_points[1][2] + 0.02 * std::tan(angle);
guides.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point4 = mid_TE_down;
oss << "Spline(" << line_index << ") = {" 
    << point1 << "," << point2 << "," << point3 << "," << point4 << "};\n";

line_index = line_index + 1;
te_2_outlet_up = line_index;
point1 = TE_wake_up;
point2 = final_point;
xp = WAKE_POINTS_BACK[2][1] + 0.03;
yp = WAKE_POINTS_BACK[2][2];
corners.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point3 = final_point;
xp = outlet_mid_points[2][1] - 0.01;
yp = outlet_mid_points[2][2] + 0.02 * std::tan(angle);
guides.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point4 = mid_TE_up;
oss << "Spline(" << line_index << ") = {" 
    << point1 << "," << point2 << "," << point3 << "," << point4 << "};\n";

line_index = line_index + 1;
te_2_outlet_up_up = line_index;
point1 = TE_wake_up_up;
point2 = final_point;
xp = WAKE_POINTS_BACK[3][1] + 0.1;
yp = WAKE_POINTS_BACK[3][2];
corners.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point3 = final_point;
xp = outlet_mid_points[3][1] - 0.01;
yp = outlet_mid_points[3][2] + 0.02 * std::tan(angle);
guides.push_back({(double)final_point, xp, yp});
final_point = final_point + 1;

point4 = mid_TE_up_up;
oss << "Bezier(" << line_index << ") = {" 
    << point1 << "," << point2 << "," << point3 << "," << point4 << "};\n";

    str_out = oss.str();

}

// ////////////////////////////////////////////////////////////////////////////
// A simple cubic spline interpolation (as defined earlier)
std::vector<double> spline(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& x_interp) {
size_t n = x.size();
if(n < 2) {
throw std::runtime_error("Not enough data points for spline interpolation");
}
std::vector<double> a = y, b(n,0.0), c(n,0.0), d(n,0.0), h(n-1,0.0);
for (size_t i=0; i<n-1; i++){
h[i] = x[i+1]-x[i];
}
std::vector<double> alpha(n,0.0);
for (size_t i=1; i<n-1; i++){
alpha[i] = (3.0/h[i])*(a[i+1]-a[i]) - (3.0/h[i-1])*(a[i]-a[i-1]);
}
std::vector<double> l(n,0.0), mu(n,0.0), z(n,0.0);
l[0]=1.0;
for (size_t i=1; i<n-1; i++){
l[i] = 2*(x[i+1]-x[i-1]) - h[i-1]*mu[i-1];
mu[i] = h[i]/l[i];
z[i] = (alpha[i]-h[i-1]*z[i-1])/l[i];
}
l[n-1]=1.0;
z[n-1]=0.0;
c[n-1]=0.0;
for (int j = n-2; j >= 0; j--){
c[j] = z[j] - mu[j]*c[j+1];
b[j] = (a[j+1]-a[j])/h[j] - h[j]*(c[j+1]+2*c[j])/3.0;
d[j] = (c[j+1]-c[j])/(3.0*h[j]);
}
std::vector<double> y_interp(x_interp.size(),0.0);
for (size_t i=0; i<x_interp.size(); i++){
size_t j = n-2;
for (size_t k=0; k<n-1; k++){
if(x_interp[i]>=x[k] && x_interp[i]<=x[k+1]){
  j = k;
  break;
}
}
double dx = x_interp[i]-x[j];
y_interp[i] = a[j] + b[j]*dx + c[j]*dx*dx + d[j]*dx*dx*dx;
}
return y_interp;
}


double calculateProgressionFactor(int N, double a, double L) {
// Define the function f(r) = a*((1 - r^(N-1))/(1 - r)) - L
auto f = [N, a, L](double r) {
return a * ((1 - std::pow(r, N - 1)) / (1 - r)) - L;
};

// Initial guess for r
double r0 = 1.05; // initial guess
double r1 = 1.06; // a second guess for the secant method
double tol = 1e-6;
int maxIter = 100;

for (int iter = 0; iter < maxIter; ++iter) {
double f0 = f(r0);
double f1 = f(r1);
if (std::abs(f1 - f0) < 1e-12) break; // avoid division by zero
double r_new = r1 - f1 * (r1 - r0) / (f1 - f0);
if (std::abs(r_new - r1) < tol) {
r1 = r_new;
break;
}
r0 = r1;
r1 = r_new;
}

std::printf("Progression factor: %f\n", r1);
return r1;
}
