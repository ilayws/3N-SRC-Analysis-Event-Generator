#include <fstream>
#include <iostream>
#include <cmath>
#include <vector>
#include "QEGenerator_3N.hh"
#include "constants.hh"
#include "TVector3.h"

using namespace std;

eNCrossSection * myCS;
QEGenerator_3N * myGen;
TRandom3 * myRand;

// Parameters
const double k_min = 0.35/GeVfm; // p_min 350MeV/c
const double ktot_max = 5/GeVfm; // arbitrary 
int k_bins = 50; // Default value
int theta_bins = 50; // Number of bins for theta

int main(int argc, char **argv) {
    if (argc > 2) {
        k_bins = std::stoi(argv[1]);
        theta_bins = std::stoi(argv[2]);
    }

    myRand = new TRandom3(0);
    ffModel ffMod = kelly;
    csMethod csMeth = cc1;
    myCS = new eNCrossSection(csMeth, ffMod);
    myGen = new QEGenerator_3N(6.0, myCS, 1, myRand);

    // Create 2D bin array initialized to zero
    vector<vector<double>> heatmap(theta_bins, vector<double>(theta_bins, 0.0));

    double dk = (ktot_max - k_min) / k_bins;
    double dtheta = M_PI / theta_bins;
    int counter = 0;

    // Sample k1, theta12, and theta23 directly
    for (int i = 0; i < k_bins; ++i) {
        double k1 = k_min + i * dk;
        
        for (int j = 0; j < theta_bins; ++j) {
            double theta12 = j * dtheta;
            
            for (int m = 0; m < theta_bins; ++m) {
                double theta23 = m * dtheta;
                counter++;

                // Use geometry: k1 + k2 + k3 = 0 (vector sum)
                // Set up coordinate system: k1 along z-axis, k2 in x-z plane
                // k1 = (0, 0, k1)
                // k2 = (k2*sin(theta12), 0, k2*cos(theta12))
                // k3 = -(k1 + k2) = (-k2*sin(theta12), 0, -(k1 + k2*cos(theta12)))
                
                double c12 = cos(theta12);
                double s12 = sin(theta12);
                double c23 = cos(theta23);
                
                // From the constraint that angle between k2 and k3 is theta23:
                // cos(theta23) = (k2 · k3) / (|k2| |k3|)
                // k2 · k3 = k2*(-k2*sin(theta12))*sin(theta12) + k2*cos(theta12)*(-k1 - k2*cos(theta12))
                // k2 · k3 = -k2²*sin²(theta12) - k2*k1*cos(theta12) - k2²*cos²(theta12)
                // k2 · k3 = -k2² - k2*k1*cos(theta12)
                // |k3|² = k2²*sin²(theta12) + (k1 + k2*cos(theta12))²
                // |k3|² = k2²*sin²(theta12) + k1² + 2*k1*k2*cos(theta12) + k2²*cos²(theta12)
                // |k3|² = k2² + k1² + 2*k1*k2*cos(theta12)
                // |k3| = sqrt(k2² + k1² + 2*k1*k2*cos(theta12))
                
                // Therefore: cos(theta23) = (-k2² - k2*k1*cos(theta12)) / (k2 * sqrt(k2² + k1² + 2*k1*k2*cos(theta12)))
                // cos(theta23) = -(k2 + k1*cos(theta12)) / sqrt(k2² + k1² + 2*k1*k2*cos(theta12))
                
                // Solving for k2:
                // Let A = cos(theta23), B = cos(theta12)
                // A = -(k2 + k1*B) / sqrt(k2² + k1² + 2*k1*k2*B)
                // A * sqrt(k2² + k1² + 2*k1*k2*B) = -(k2 + k1*B)
                // A² * (k2² + k1² + 2*k1*k2*B) = (k2 + k1*B)²
                // A² * k2² + A² * k1² + 2*A²*k1*k2*B = k2² + 2*k1*k2*B + k1²*B²
                // (A² - 1)*k2² + k2*(2*A²*k1*B - 2*k1*B) + (A²*k1² - k1²*B²) = 0
                // (A² - 1)*k2² + 2*k1*B*(A² - 1)*k2 + k1²*(A² - B²) = 0
                
                double A = c23;
                double B = c12;
                double a_coeff = A*A - 1.0;
                double b_coeff = 2.0*k1*B*(A*A - 1.0);
                double c_coeff = k1*k1*(A*A - B*B);
                
                bool found_solution = false;
                double k2, k3;
                cout << "run" << endl;
                // Check if this is a valid quadratic equation
                if (abs(a_coeff) > 1e-10) {
                    // Quadratic formula
                    double discriminant = b_coeff*b_coeff - 4.0*a_coeff*c_coeff;
                    if (discriminant >= 0) {
                        double sqrt_disc = sqrt(discriminant);
                        double k2_1 = (-b_coeff + sqrt_disc) / (2.0*a_coeff);
                        double k2_2 = (-b_coeff - sqrt_disc) / (2.0*a_coeff);
                        
                        // Try both solutions and pick the valid one
                        for (double k2_candidate : {k2_1, k2_2}) {
                            if (k2_candidate >= k_min && k2_candidate <= ktot_max) {
                                // Calculate k3
                                double k3_squared = k2_candidate*k2_candidate + k1*k1 + 2.0*k1*k2_candidate*c12;
                                if (k3_squared > 0) {
                                    double k3_candidate = sqrt(k3_squared);
                                    if (k3_candidate >= k_min && k3_candidate <= ktot_max) {
                                        k2 = k2_candidate;
                                        k3 = k3_candidate;
                                        found_solution = true;
                                        break;
                                    }
                                }
                            }
                        }
                    }
                } else if (abs(b_coeff) > 1e-10) {
                    // Linear equation: b_coeff * k2 + c_coeff = 0
                    double k2_candidate = -c_coeff / b_coeff;
                    if (k2_candidate >= k_min && k2_candidate <= ktot_max) {
                        double k3_squared = k2_candidate*k2_candidate + k1*k1 + 2.0*k1*k2_candidate*c12;
                        if (k3_squared > 0) {
                            double k3_candidate = sqrt(k3_squared);
                            if (k3_candidate >= k_min && k3_candidate <= ktot_max) {
                                k2 = k2_candidate;
                                k3 = k3_candidate;
                                found_solution = true;
                            }
                        }
                    }
                }
                
                if (found_solution) {
                    // Verify the solution
                    double check_c23 = -(k2 + k1*c12) / sqrt(k2*k2 + k1*k1 + 2.0*k1*k2*c12);
                    if (abs(check_c23 - c23) > 0.01) {
                        found_solution = false;
                    }
                }
                
                        
                if (found_solution) {
                    // Calculate theta13 for completeness
                    double c13 = (k2*k2 - k1*k1 - k3*k3) / (2.0 * k1 * k3);
                    if (c13 < -1.0) c13 = -1.0;
                    if (c13 > 1.0) c13 = 1.0;
                    double theta13 = acos(c13);
                    
                    // Skip if angles are unphysical
                    if (theta12 > M_PI && theta23 > M_PI) {
                        found_solution = false;
                    }
                    
                    // Check triangle inequality for momenta
                    if (k1 > k2 + k3 || k2 > k1 + k3 || k3 > k1 + k2) {
                        found_solution = false;
                    }
                    
                    if (found_solution) {
                        
                        if (k1<k2) swap(k1,k2);
                        if (k2<k3) swap(k2,k3);
                        if (k1<k2) swap(k1,k2);

                        // calc new theta12 and theta23
                        theta12 = acos((k3*k3 - k1*k1 - k2*k2) / (2.0 * k1 * k2));
                        theta23 = acos((k1*k1 - k2*k2 - k3*k3) / (2.0 * k2 * k3));

                        double J = 1.0;// / (k2 * k3); 

                        // Loop over all combinations of (k1,k2,k3) and add weights with Jacobian
                        double k[3] = {k1, k2, k3};
                        for (int a = 0; a < 3; ++a) {
                            for (int b = 0; b < 3; ++b) {
                                if (a != b) {
                                    int c = 3 - a - b;
                                    double weight = 1; //myGen->get_rho_ptot_f1f2f3(k[a], k[b], k[c]);
                                    if (weight > 0) {
                                        int bin12 = std::min(int(theta12 / dtheta), theta_bins - 1);
                                        int bin23 = std::min(int(theta23 / dtheta), theta_bins - 1);
                                        heatmap[bin12][bin23] = 0.0;//weight * J * dk * dtheta * dtheta;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    cout << counter << endl;

    // Write binned result
    std::ofstream out("theta_heatmap_binned_2.txt");
    out << "theta12_bin_center theta23_bin_center weight\n";
    for (int i = 0; i < theta_bins; ++i) {
        double theta12_center = (i + 0.5) * dtheta;
        for (int j = 0; j < theta_bins; ++j) {
            double theta23_center = (j + 0.5) * dtheta;
            out << theta12_center << " " << theta23_center << " " << heatmap[i][j] << "\n";
        }
    }
    out.close();

    std::cout << "Binned heatmap written to theta_heatmap_binned_2.txt" << std::endl;
    return 0;
}
