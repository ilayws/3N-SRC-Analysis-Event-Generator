#include <fstream>
#include <iostream>
#include <cmath>
#include <vector>
#include <iomanip>
#include <algorithm>
#include <map>
#include <sys/stat.h>
#include <sys/types.h>
#include "QEGenerator.hh"
#include "nucleus/gcfNucleus.hh"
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
QEGenerator * myGen;
TRandom3 * myRand;
gcfNucleus * myNucleus;

// Histogram settings for xB-Q2 (2D)
const int xB_bins = 500;
const int Q2_bins = 500;
const double xB_min = 0.0;
const double xB_max = 4.0;
const double Q2_min = 2.0;
const double Q2_max = 10.0;

// 1D histogram settings
const int hist1D_bins = 80;

int n_events = 100000;

int main(int argc, char **argv) {
    if (argc > 1) {
        n_events = std::stoi(argv[1]);
    }

    // Create output directories for different file types
    std::string base_output_dir = "analysis_output_2N";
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
    
    //Deuteron
    myNucleus = new gcfNucleus(1, 1, (char*)"AV18");
    
    const double Ebeam = 6.0; // GeV
    myGen = new QEGenerator(Ebeam, myNucleus, myCS, myRand);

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

    // Create index map for easy access
    std::map<std::string, int> var_index;
    for (int i = 0; i < saved_vars.size(); ++i) {
        var_index[saved_vars[i].name] = i;
    }

    const double dxB = (xB_max - xB_min) / xB_bins;
    const double dQ2 = (Q2_max - Q2_min) / Q2_bins;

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

    // generate many events. for each event, calculate xB, Q^2 and fill histograms.
    int event_count = 0;
    int success_count = 0;
    while (success_count < n_events) {
        event_count++;
        double weight;
        int lead_type, rec_type;
        TLorentzVector v_k_target, v_Lead_target, v_Rec_target, v_Am2_target;
        myGen->generate_event(weight, lead_type, rec_type, v_k_target, v_Lead_target, v_Rec_target, v_Am2_target);
        if (weight <= 0.0) {continue;}
        TLorentzVector vbeam_target(0.0, 0.0, Ebeam, Ebeam);
        TLorentzVector q = vbeam_target - v_k_target;
        TVector3 p1 = v_Lead_target.Vect() - q.Vect(); 
        TVector3 p1_after = v_Lead_target.Vect();
        TVector3 p2 = v_Rec_target.Vect();
        double Q2 = -q.Mag2();
        if (Q2 < Q2_min || Q2 >= Q2_max) {continue;}
        TVector3 p_total = p1 + p2;
        TVector3 q_3vec = q.Vect();
        TVector3 p_miss = p1;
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
        fill_histogram("pmiss", pmiss, weight);

        fill_histogram("Recoil angle with beam dir (z)", p2.Theta() * 180. / M_PI, weight);
        fill_histogram("Recoil angle with q dir", p2.Angle(q_3vec) * 180. / M_PI, weight);
        fill_histogram("Recoil mom.", p2.Mag(), weight);

        fill_histogram("Outgoing lead angle with beam dir (z)", p1_after.Theta() * 180. / M_PI, weight);
        fill_histogram("Outgoing lead angle with q dir", p1_after.Angle(q_3vec) * 180. / M_PI, weight);
        fill_histogram("Outgoing lead mom.", outgoing_p1_mom, weight);

        fill_histogram("p1 over q", p1_after.Mag() / q_3vec.Mag(), weight);
        
        // Count successful events (no region analysis for 2N)
        success_count++;
        if (success_count > 0 && success_count % 10000 == 0) {
            std::cout << "Successful events: " << success_count << " / " << n_events << std::endl;
        }
    }
    // Write histograms to files
    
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

    std::cout << "\\n1D histograms saved for variables:\\n";
    std::cout << "saved_vars = [";
    for (size_t i = 0; i < saved_vars.size(); ++i) {
        if (i > 0) std::cout << ", ";
        std::cout << "'" << saved_vars[i].name << "'";
    }
    std::cout << "]\\n";
    
    return 0;
}