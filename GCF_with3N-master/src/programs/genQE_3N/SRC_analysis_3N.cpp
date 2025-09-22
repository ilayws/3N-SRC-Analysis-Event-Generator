#include <fstream>
#include <iostream>
#include <cmath>
#include <vector>
#include <iomanip>
#include <algorithm>
#include <map>
#include <sys/stat.h>
#include <sys/types.h>
#include "QEGenerator_3N.hh"
#include "constants.hh"
#include "TVector3.h"
#include "TLorentzVector.h"

using namespace std;

// Helper function to create directory if it doesn't exist
bool create_directory(const std::string& path) {
    struct stat info;
    if (stat(path.c_str(), &info) != 0) {
        // Directory doesn't exist, create it
        #ifdef _WIN32
            return mkdir(path.c_str()) == 0;
        #else
            return mkdir(path.c_str(), 0755) == 0;
        #endif
    } else if (info.st_mode & S_IFDIR) {
        // Directory already exists
        return true;
    } else {
        // Path exists but is not a directory
        return false;
    }
}

eNCrossSection * myCS;
QEGenerator_3N * myGen;
TRandom3 * myRand;

/*
Generates many (n_events). 
For each event, calculates vars (e.g that12,theta23,Q^2,xB,etc.)
Saves:
- 2D histogram of theta12-theta23
- Two 2D histograms of xB-Q2, one for each geometry (Star & rocket).
- Many 1D histograms that can be configured in saved_vars list.

Takes in:
int (n_events) : number of (successful, meaning not filtered) events to generate
int (theta_bins) : number of bins for (each axis in) theta12-theta23 histogram
0 or 1 (use_CM) : whether to use CM motion or not (randomly sampled from Gaussian with width sigCM)
*/

// Parameters
int theta_bins = 50; // Number of bins for theta

// Target theta12 and theta23 in degrees - Two target pairs
const double target_theta12_deg_1 = 120.0;
const double target_theta23_deg_1 = 120.0;
const double target_theta12_deg_2 = 180.0;
const double target_theta23_deg_2 = 0.0;
const double tolerance_deg2 = pow(20,2); 

// Histogram settings for xB-Q2 (2D)
const int xB_bins = 500;
const int Q2_bins = 500;
const double xB_min = 0.0;
const double xB_max = 4.0;
const double Q2_min = 2.0;
const double Q2_max = 10.0;

// 1D histogram settings
const int hist1D_bins = 45;
const double pmiss_min = 0.0;
const double pmiss_max = 10.0; // GeV/c

int n_events = 100000;

bool use_CM = false;

int main(int argc, char **argv) {
    if (argc > 3) {
        n_events = std::stoi(argv[1]);
        theta_bins = std::stoi(argv[2]);
        use_CM = (std::stoi(argv[3]) == 1);
    }

    // Create output directories for different file types
    std::string base_output_dir = "analysis_output";
    std::string txt_dir = base_output_dir + "/txt_files";
    std::string png_dir = base_output_dir + "/png_files";
    std::string data_dir = base_output_dir + "/data_files";
    
    if (!create_directory(base_output_dir)) {
        std::cerr << "Error: Could not create output directory: " << base_output_dir << std::endl;
        return 1;
    }
    if (!create_directory(txt_dir)) {
        std::cerr << "Error: Could not create txt directory: " << txt_dir << std::endl;
        return 1;
    }
    if (!create_directory(png_dir)) {
        std::cerr << "Error: Could not create png directory: " << png_dir << std::endl;
        return 1;
    }
    if (!create_directory(data_dir)) {
        std::cerr << "Error: Could not create data directory: " << data_dir << std::endl;
        return 1;
    }
    
    std::cout << "Created output directories:" << std::endl;
    std::cout << "  Text files: " << txt_dir << std::endl;
    std::cout << "  PNG files: " << png_dir << std::endl;
    std::cout << "  Data files: " << data_dir << std::endl;

    // Define ranges for different variable types
    const double theta_min = 0.0;    // degrees
    const double theta_max = 180.0;  // degrees
    const double phi_min = -180.0;   // degrees
    const double phi_max = 180.0;    // degrees

    myRand = new TRandom3(0);
    ffModel ffMod = kelly;
    csMethod csMeth = cc2;
    myCS = new eNCrossSection(csMeth, ffMod);
    const double Ebeam = 6.0; // GeV
    myGen = new QEGenerator_3N(Ebeam, myCS, 1, myRand);

    // 2D histogram for theta12-theta23 correlation
    std::vector<std::vector<double>> hist_theta(theta_bins, std::vector<double>(theta_bins, 0.0));

    // Number of regions for different target configurations
    int n_regions = 7;
    struct TargetRegion {
        double theta12;
        double theta23;
        std::vector<double> Q2_hist;
        std::vector<double> xB_hist;
        std::vector<int> Q2_count;
        std::vector<int> xB_count;
        // 2D xB-Q2 histogram for this region
        std::vector<std::vector<double>> hist_xB_Q2;
        // Histograms for all variables in saved_vars
        std::vector<std::vector<double>> var_histograms;
        std::vector<std::vector<int>> var_counts;
        
        TargetRegion(double t12, double t23, int n_vars)
            : theta12(t12), theta23(t23), Q2_hist(hist1D_bins, 0.0), xB_hist(hist1D_bins, 0.0), 
              Q2_count(hist1D_bins, 0), xB_count(hist1D_bins, 0),
              hist_xB_Q2(Q2_bins, std::vector<double>(xB_bins, 0.0)),
              var_histograms(n_vars, std::vector<double>(hist1D_bins, 0.0)),
              var_counts(n_vars, std::vector<int>(hist1D_bins, 0)) {}
    };

    // Define variable info structure
    struct VariableInfo {
        std::string name;
        std::string unit;
        double min_val;
        double max_val;
        std::vector<double> histogram;
        std::vector<int> event_count;
        
        VariableInfo(const std::string& n, const std::string& u, double min_v, double max_v) 
            : name(n), unit(u), min_val(min_v), max_val(max_v), histogram(hist1D_bins, 0.0), event_count(hist1D_bins, 0) {}
    };
    
    // List of variables to save - keeping only the requested ones
    std::vector<VariableInfo> saved_vars = {
        {"Q2", "GeV^2", Q2_min, Q2_max},
        {"xB", "", xB_min, xB_max},
        
        {"Outgoing e angle with beam dir (z)", "deg", 0, 50},
        {"Outgoing e angle with q dir", "deg", 30, 90},
        {"Outgoing e mom.", "GeV/c", 0, 8},

        {"Incoming lead angle with beam dir (z)", "degrees", theta_min, theta_max},
        {"Incoming lead angle with q dir", "degrees", theta_min, theta_max},
        {"pmiss", "GeV/c", 0.0, 1.5},

        {"Recoil angle with beam dir (z)", "degrees", theta_min, theta_max},
        {"Recoil angle with q dir", "degrees", theta_min, theta_max},
        {"Recoil mom.", "GeV/c", 0.0, 1.5},

        {"Outgoing lead angle with beam dir (z)", "degrees", theta_min, theta_max},
        {"Outgoing lead angle with q dir", "degrees", 0, 50},
        {"Outgoing lead mom.", "GeV/c", 0, 8},

        {"p1 over q", "", 0, 2}
        
    // Jacobi coordinates and related angles
    // {"pa_mag", "GeV/c", 0.3, 1.2},
    // {"pb_mag", "GeV/c", 0.3, 1.0},
    // {"theta_ab", "deg", 0, 180},
        // {"p2", "GeV/c", 0, 8}
    };
    
    std::vector<TargetRegion> target_regions;
    // equidistant points along the star-rocket line
    // for (int i = 0; i < n_regions; ++i) {
    //     double t12 = 120.0 + i * (60.0 / (n_regions - 1));
    //     double t23 = 120.0 - i * (120.0 / (n_regions - 1));
    //     target_regions.emplace_back(t12, t23, saved_vars.size());
    // }

    // TEMP make the regions
    // rocket with lead as head
    target_regions.emplace_back(180.0, 0.0, saved_vars.size());
    target_regions.emplace_back(150.0, 60.0, saved_vars.size());

    // rocket with lead as tail
    target_regions.emplace_back(180.0, 180.0, saved_vars.size());
    target_regions.emplace_back(0.0, 180.0, saved_vars.size());
    target_regions.emplace_back(150.0, 150.0, saved_vars.size());
    target_regions.emplace_back(60.0, 150.0, saved_vars.size());

    // star
    target_regions.emplace_back(120.0, 120.0, saved_vars.size());

    // Create index map for easy access
    std::map<std::string, int> var_index;
    for (int i = 0; i < saved_vars.size(); ++i) {
        var_index[saved_vars[i].name] = i;
    }

    const double dxB = (xB_max - xB_min) / xB_bins;
    const double dQ2 = (Q2_max - Q2_min) / Q2_bins;
    const double dThetaDeg = 180.0 / theta_bins;

    // Calculate bin sizes for all saved variables
    std::vector<double> bin_sizes(saved_vars.size());
    for (int i = 0; i < saved_vars.size(); ++i) {
        bin_sizes[i] = (saved_vars[i].max_val - saved_vars[i].min_val) / hist1D_bins;
    }

    // Helper function to fill histogram
    auto fill_histogram = [&](const std::string& var_name, double value, double weight) {
        auto it = var_index.find(var_name);
        if (it != var_index.end()) {
            int idx = it->second;
            if (value >= saved_vars[idx].min_val && value < saved_vars[idx].max_val) {
                int bin = static_cast<int>((value - saved_vars[idx].min_val) / bin_sizes[idx]);
                bin = std::max(0, std::min(bin, hist1D_bins - 1));
                saved_vars[idx].histogram[bin] += weight;
                saved_vars[idx].event_count[bin]++;
            }
        }
    };

    // Helper function to fill target region histograms
    auto fill_target_histogram = [&](int region_idx, const std::string& var_name, double value, double weight) {
        auto it = var_index.find(var_name);
        if (it != var_index.end()) {
            int var_idx = it->second;
            if (value >= saved_vars[var_idx].min_val && value < saved_vars[var_idx].max_val) {
                int bin = static_cast<int>((value - saved_vars[var_idx].min_val) / bin_sizes[var_idx]);
                bin = std::max(0, std::min(bin, hist1D_bins - 1));
                target_regions[region_idx].var_histograms[var_idx][bin] += weight;
                target_regions[region_idx].var_counts[var_idx][bin]++;
            }
        }
    };

    // Define helper functions as lambdas
    auto is_in_region = [&](int theta12, int theta23, int iregion) -> bool {
        double t12 = target_regions[iregion].theta12;
        double t23 = target_regions[iregion].theta23;
        return (pow(theta12 - t12, 2) + pow(theta23 - t23, 2)) < tolerance_deg2;
    };

    // see division into regions: https://www.desmos.com/calculator/x8p0w0wbjt
    auto is_in_region2 = [&](int t12, int t23, int iregion) -> bool {
        double a = 54.; double b = a/2;
        double c = 160; double d = 7./8. * c;
        switch (iregion) {
            case 0: // head rocket
                return (t23 < .5 * (t12 - b));
            case 1: // between head-rocket , star
                return (t23 > .5 * (t12 - b)) && (t23 < .5 * (t12 + a));
            case 2: // 180,180 (tail rocket)
                return (t23 > -(t12 - c) + c);
            case 3: // 0,180 (tail rocket)
                return (t23 > 2*t12 + b);
            case 4: // between 180,180 and star
                return (t23 > -(t12 - d) + d) && (t23 < -(t12 - c) + c);
            case 5: // between 0,180 and star
                return (t23 < 2*t12 + b) && (t23 > 2*t12 - a);
            case 6: // star
                return (t23 < 2*t12 - a) && (t23 < -(t12 - d) + d) && (t23 > .5 * (t12 + a));
            default:
                return false;
        }
    };

    // generate many events. for each event, calculate theta12, theta23, xB, Q^2. if dist(theta, target_theta)<tolreance, save xB and Q^2 values.
    int event_count = 0;
    int success_count = 0;
    while (success_count < n_events) {
        event_count++;
        double weight;
        int N1_type, N2_type, N3_type;
        TLorentzVector v_k_target, v_Lead_target, v_2_target, v_3_target, v_Am3_target;
        myGen->generate_event(weight, N1_type, N2_type, N3_type, v_k_target, v_Lead_target, v_2_target, v_3_target, v_Am3_target, use_CM);
        if (weight <= 0.0) {continue;}
        TLorentzVector vbeam_target(0.0, 0.0, Ebeam, Ebeam);
        TLorentzVector q = vbeam_target - v_k_target;
        TVector3 p1 = v_Lead_target.Vect() - q.Vect(); 
        TVector3 p1_after = v_Lead_target.Vect();
        TVector3 p2 = v_2_target.Vect();
        TVector3 p3 = v_3_target.Vect();
        TVector3 pb = 0.5 * (p2-p3);
        TVector3 pa = p1 - (1.0/3.0)*(p1+p2+p3);
        double theta_ab = pa.Angle(pb) * 180.0 / M_PI;
        if (p1.Mag() > p2.Mag() + p3.Mag() || p2.Mag() > p1.Mag() + p3.Mag() || p3.Mag() > p1.Mag() + p2.Mag()) {
            continue;
        }
        std::vector<std::pair<TVector3, int>> particles = {{p1, 1}, {p2, 2}, {p3, 3}};
        std::sort(particles.begin(), particles.end(), [](const auto& a, const auto& b) {
            return a.first.Mag() > b.first.Mag();
        });
        // TVector3 p1_sorted = particles[0].first;
        // TVector3 p2_sorted = particles[1].first;
        // TVector3 p3_sorted = particles[2].first;
        
        // TEMP use original ordering
        TVector3 p1_sorted = p1;
        TVector3 p2_sorted = p2;
        TVector3 p3_sorted = p3;

        double theta12 = p1_sorted.Angle(p2_sorted) * 180.0 / M_PI;
        double theta23 = p2_sorted.Angle(p3_sorted) * 180.0 / M_PI;
        double Q2 = -q.Mag2();
        if (Q2 < Q2_min || Q2 >= Q2_max) {continue;}
        TVector3 p_total = p1_sorted + p2_sorted + p3_sorted;
        TVector3 q_3vec = q.Vect();
        TVector3 p_miss = q_3vec - p_total;
        double pmiss = p_miss.Mag();
        double nu = vbeam_target.T() - v_k_target.T();
        double Ep1 = v_Lead_target.T() - q.T(); 
        double xB = (nu > 0) ? (Q2 / (2 * mN * nu)) : -1.0;
        
        // Calculate all variables for this event
        double scattering_angle = v_k_target.Vect().Theta() * 180. / M_PI;
        double outgoing_e_mom = v_k_target.T();
        double p1_mom = p1.Mag();
        double p1_angle = p1.Theta() * 180. / M_PI;
        double outgoing_p1_mom = p1_after.Mag();
        double outgoing_p1_angle = p1_after.Theta() * 180. / M_PI;
        
        // Fill 1D histograms for all events
        fill_histogram("xB", xB, weight);
        fill_histogram("Q2", Q2, weight);

        fill_histogram("Outgoing e angle with beam dir (z)", v_k_target.Vect().Theta() * 180. / M_PI, weight);
        fill_histogram("Outgoing e angle with q dir", v_k_target.Vect().Angle(q_3vec) * 180. / M_PI, weight);
        fill_histogram("Outgoing e mom.", outgoing_e_mom, weight);

        fill_histogram("Incoming lead angle with beam dir (z)", p1.Theta() * 180. / M_PI, weight);
        fill_histogram("Incoming lead angle with q dir", p1.Angle(q_3vec) * 180. / M_PI, weight);
        fill_histogram("pmiss", p1.Mag(), weight);

        fill_histogram("Recoil angle with beam dir (z)", p2.Theta() * 180. / M_PI, weight);
        fill_histogram("Recoil angle with q dir", p2.Angle(q_3vec) * 180. / M_PI, weight);
        fill_histogram("Recoil mom.", p2.Mag(), weight);

        fill_histogram("Outgoing lead angle with beam dir (z)", p1_after.Theta() * 180. / M_PI, weight);
        fill_histogram("Outgoing lead angle with q dir", p1_after.Angle(q_3vec) * 180. / M_PI, weight);
        fill_histogram("Outgoing lead mom.", outgoing_p1_mom, weight);

        fill_histogram("p1 over q", p1_after.Mag() / q_3vec.Mag(), weight);
        
        // For each target region, check proximity and fill histograms
        bool event_success = false;
        for (int iregion = 0; iregion < n_regions; ++iregion) {
            bool in_region = is_in_region2(theta12, theta23, iregion);
            if (in_region) {
                // Q2
                if (Q2 >= Q2_min && Q2 < Q2_max) {
                    int bin = static_cast<int>((Q2 - Q2_min) / ((Q2_max - Q2_min) / hist1D_bins));
                    bin = std::max(0, std::min(bin, hist1D_bins - 1));
                    target_regions[iregion].Q2_hist[bin] += weight;
                    target_regions[iregion].Q2_count[bin]++;
                }
                // xB
                if (xB >= xB_min && xB < xB_max) {
                    int bin = static_cast<int>((xB - xB_min) / ((xB_max - xB_min) / hist1D_bins));
                    bin = std::max(0, std::min(bin, hist1D_bins - 1));
                    target_regions[iregion].xB_hist[bin] += weight;
                    target_regions[iregion].xB_count[bin]++;
                }
                
                // Fill histograms for all variables
                fill_target_histogram(iregion, "xB", xB, weight);
                fill_target_histogram(iregion, "Q2", Q2, weight);

                fill_target_histogram(iregion, "Outgoing e angle with beam dir (z)", v_k_target.Vect().Theta() * 180. / M_PI, weight);
                fill_target_histogram(iregion, "Outgoing e angle with q dir", v_k_target.Vect().Angle(q_3vec) * 180. / M_PI, weight);
                fill_target_histogram(iregion, "Outgoing e mom.", outgoing_e_mom, weight);

                fill_target_histogram(iregion, "Incoming lead angle with beam dir (z)", p1.Theta() * 180. / M_PI, weight);
                fill_target_histogram(iregion, "Incoming lead angle with q dir", p1.Angle(q_3vec) * 180. / M_PI, weight);
                fill_target_histogram(iregion, "pmiss", p1.Mag(), weight);

                fill_target_histogram(iregion, "Recoil angle with beam dir (z)", p2.Theta() * 180. / M_PI, weight);
                fill_target_histogram(iregion, "Recoil angle with q dir", p2.Angle(q_3vec) * 180. / M_PI, weight);
                fill_target_histogram(iregion, "Recoil mom.", p2.Mag(), weight);

                fill_target_histogram(iregion, "Outgoing lead angle with beam dir (z)", p1_after.Theta() * 180. / M_PI, weight);
                fill_target_histogram(iregion, "Outgoing lead angle with q dir", p1_after.Angle(q_3vec) * 180. / M_PI, weight);
                fill_target_histogram(iregion, "Outgoing lead mom.", outgoing_p1_mom, weight);

                fill_target_histogram(iregion, "p1 over q", p1_after.Mag() / q_3vec.Mag(), weight);

                // Fill 2D xB-Q2 histogram for this region
                if (xB >= xB_min && xB < xB_max && Q2 >= Q2_min && Q2 < Q2_max) {
                    int ix = static_cast<int>((xB - xB_min) / dxB);
                    int iq = static_cast<int>((Q2 - Q2_min) / dQ2);
                    ix = std::max(0, std::min(ix, xB_bins - 1));
                    iq = std::max(0, std::min(iq, Q2_bins - 1));
                    target_regions[iregion].hist_xB_Q2[iq][ix] += weight;
                }

                // Only count successful events once per event
                if (!event_success) {
                    success_count++;
                    if (success_count > 0 && success_count % 10000 == 0) {
                        std::cout << "Successful events: " << success_count << " / " << n_events << std::endl;
                    }
                    event_success = true;
                }
            }
        }
        
        if (theta12 >= 0.0 && theta12 <= 180.0 && theta23 >= 0.0 && theta23 <= 180.0) {
            int it1 = static_cast<int>(theta12 / dThetaDeg);
            int it2 = static_cast<int>(theta23 / dThetaDeg);
            if (it1 >= theta_bins) it1 = theta_bins - 1;
            if (it2 >= theta_bins) it2 = theta_bins - 1;
            hist_theta[it2][it1] += weight;
        }
    }
    // Write histograms to files
    
    // Write 2D xB-Q2 histograms for all regions
    for (int iregion = 0; iregion < n_regions; ++iregion) {
        std::string filename = txt_dir + "/hist_xB_Q2_region" + std::to_string(iregion) + ".txt";
        std::ofstream hout(filename);
        hout << std::fixed << std::setprecision(25);
        hout << "# Target region " << iregion << ": theta12=" << target_regions[iregion].theta12 << ", theta23=" << target_regions[iregion].theta23 << "\n";
        hout << "# xB_bins " << xB_bins << " xB_min " << xB_min << " xB_max " << xB_max
             << " Q2_bins " << Q2_bins << " Q2_min " << Q2_min << " Q2_max " << Q2_max << "\n";
        hout << "# Columns: xB_center Q2_center weight\n";
        for (int iq = 0; iq < Q2_bins; ++iq) {
            double Q2_center = Q2_min + (iq + 0.5) * dQ2;
            for (int ix = 0; ix < xB_bins; ++ix) {
                double xB_center = xB_min + (ix + 0.5) * dxB;
                double w = target_regions[iregion].hist_xB_Q2[iq][ix];
                hout << xB_center << " " << Q2_center << " " << w << "\n";
            }
        }
    }

    {
        std::ofstream hout2(txt_dir + "/hist_theta12_theta23.txt");
        hout2 << std::fixed << std::setprecision(25);
        hout2 << "# theta_bins " << theta_bins << " range_deg [0,180]\n";
        hout2 << "# Columns: theta12_center theta23_center weight\n";
        for (int it2 = 0; it2 < theta_bins; ++it2) {
            double th23_center = (it2 + 0.5) * dThetaDeg;
            for (int it1 = 0; it1 < theta_bins; ++it1) {
                double th12_center = (it1 + 0.5) * dThetaDeg;
                double w = hist_theta[it2][it1];
                hout2 << th12_center << " " << th23_center << " " << w << "\n";
            }
        }
    }

    // Write 1D histograms to files systematically
    for (const auto& var : saved_vars) {
        std::string filename = txt_dir + "/hist_" + var.name + "_1D.txt";
        std::ofstream hout(filename);
        hout << std::fixed << std::setprecision(25);
        std::string unit_str = var.unit.empty() ? "" : " " + var.unit;
        hout << "# " << var.name << " 1D histogram, " << hist1D_bins << " bins, range [" 
             << var.min_val << ", " << var.max_val << "]" << unit_str << "\n";
        hout << "# Columns: " << var.name << "_center weight event_count\n";
        double bin_size = (var.max_val - var.min_val) / hist1D_bins;
        for (int i = 0; i < hist1D_bins; ++i) {
            double center = var.min_val + (i + 0.5) * bin_size;
            hout << center << " " << var.histogram[i] << " " << var.event_count[i] << "\n";
        }
    }
    // Write 1D histograms for each target region (Q2 and xB), normalized by nonzero bins in theta12-theta23 heatmap within tolerance radius
    for (int iregion = 0; iregion < n_regions; ++iregion) {
        // Count nonzero bins in theta12-theta23 heatmap within tolerance radius
        int nonzero_theta_bins = 0;
        for (int it2 = 0; it2 < theta_bins; ++it2) {
            double th23_center = (it2 + 0.5) * dThetaDeg;
            for (int it1 = 0; it1 < theta_bins; ++it1) {
                double th12_center = (it1 + 0.5) * dThetaDeg;
                double dist2 = pow(th12_center - target_regions[iregion].theta12, 2) + pow(th23_center - target_regions[iregion].theta23, 2);
                if (dist2 < tolerance_deg2 && hist_theta[it2][it1] > 0.0) {
                    nonzero_theta_bins++;
                }
            }
        }
        cout << "region #" << iregion << " " << nonzero_theta_bins << "\n";
        
        // Write histograms for all variables for this target region
        for (int var_idx = 0; var_idx < saved_vars.size(); ++var_idx) {
            const auto& var = saved_vars[var_idx];
            std::string fname = txt_dir + "/hist_" + var.name + "_region" + std::to_string(iregion) + "_1D.txt";
            std::ofstream hout(fname);
            hout << std::fixed << std::setprecision(25);
            hout << "# " << var.name << " histogram for region " << iregion << " (theta12=" << target_regions[iregion].theta12 << ", theta23=" << target_regions[iregion].theta23 << ")\n";
            hout << "# Columns: " << var.name << "_center weight event_count\n";
            double bin_size = (var.max_val - var.min_val) / hist1D_bins;
            for (int i = 0; i < hist1D_bins; ++i) {
                double center = var.min_val + (i + 0.5) * bin_size;
                // double weight = (nonzero_theta_bins > 0) ? target_regions[iregion].var_histograms[var_idx][i] / nonzero_theta_bins : 0.0; // with normalization
                double weight = target_regions[iregion].var_histograms[var_idx][i]; // without normalization
                hout << center << " " << weight << " " << target_regions[iregion].var_counts[var_idx][i] << "\n";
            }
        }
        
        // Q2 (keeping original for backward compatibility)
        std::string fname_q2 = txt_dir + "/hist_Q2_region" + std::to_string(iregion) + "_1D.txt";
        std::ofstream hq2(fname_q2);
        hq2 << std::fixed << std::setprecision(25);
        hq2 << "# Q2 histogram for region " << iregion << " (theta12=" << target_regions[iregion].theta12 << ", theta23=" << target_regions[iregion].theta23 << ")\n";
        hq2 << "# Columns: Q2_center weight event_count\n";
        double bin_size_q2 = (Q2_max - Q2_min) / hist1D_bins;
        for (int i = 0; i < hist1D_bins; ++i) {
            double center = Q2_min + (i + 0.5) * bin_size_q2;
            // double weight = (nonzero_theta_bins > 0) ? target_regions[iregion].Q2_hist[i] / nonzero_theta_bins : 0.0; // with normalization
            double weight = target_regions[iregion].Q2_hist[i]; // without normalization
            hq2 << center << " " << weight << " " << target_regions[iregion].Q2_count[i] << "\n";
        }
        // xB (keeping original for backward compatibility)
        std::string fname_xb = txt_dir + "/hist_xB_region" + std::to_string(iregion) + "_1D.txt";
        std::ofstream hxb(fname_xb);
        hxb << std::fixed << std::setprecision(25);
        hxb << "# xB histogram for region " << iregion << " (theta12=" << target_regions[iregion].theta12 << ", theta23=" << target_regions[iregion].theta23 << ")\n";
        hxb << "# Columns: xB_center weight event_count\n";
        double bin_size_xb = (xB_max - xB_min) / hist1D_bins;
        for (int i = 0; i < hist1D_bins; ++i) {
            double center = xB_min + (i + 0.5) * bin_size_xb;
            // double weight = (nonzero_theta_bins > 0) ? target_regions[iregion].xB_hist[i] / nonzero_theta_bins : 0.0; // with normalization
            double weight = target_regions[iregion].xB_hist[i]; // without normalization
            hxb << center << " " << weight << " " << target_regions[iregion].xB_count[i] << "\n";
        }
        
        // Write 2D xB-Q2 histogram for this region
        std::string fname_2d = txt_dir + "/hist_xB_Q2_region" + std::to_string(iregion) + ".txt";
        std::ofstream h2d(fname_2d);
        h2d << std::fixed << std::setprecision(25);
        h2d << "# 2D xB-Q2 histogram for region " << iregion << " (theta12=" << target_regions[iregion].theta12 << ", theta23=" << target_regions[iregion].theta23 << ")\n";
        h2d << "# xB_bins " << xB_bins << " xB_min " << xB_min << " xB_max " << xB_max
            << " Q2_bins " << Q2_bins << " Q2_min " << Q2_min << " Q2_max " << Q2_max << "\n";
        h2d << "# Columns: xB_center Q2_center weight\n";
        for (int iq = 0; iq < Q2_bins; ++iq) {
            double Q2_center = Q2_min + (iq + 0.5) * dQ2;
            for (int ix = 0; ix < xB_bins; ++ix) {
                double xB_center = xB_min + (ix + 0.5) * dxB;
                double w = target_regions[iregion].hist_xB_Q2[iq][ix];
                h2d << xB_center << " " << Q2_center << " " << w << "\n";
            }
        }
    }

    std::cout << "2D xB-Q2 histograms for all " << n_regions << " target regions written to hist_xB_Q2_region*.txt\n";
    std::cout << "Angle correlation histogram written to hist_theta12_theta23.txt\n";
    std::cout << "2D xB-Q2 histograms for all " << n_regions << " target regions written to hist_xB_Q2_region*.txt\n";
    
    // List all saved 1D histogram variables for Python
    std::cout << "\n1D histograms saved for variables:\n";
    std::cout << "saved_vars = [";
    for (size_t i = 0; i < saved_vars.size(); ++i) {
        if (i > 0) std::cout << ", ";
        std::cout << "'" << saved_vars[i].name << "'";
    }
    std::cout << "]\n";
    
    return 0;
}
