SRC event generator + analyzer.

src/programs/genQE_3N/SRC_analysis_3N.cpp and src/programs/genQE/SRC_analysis_2N.cpp generate many events and save data such as
- 1D histograms of variables (can easily add more variables to save and plot)
- xB-Q2 histogram
- theta12-theta23 histogram (angles between nucleon momenta)

3N Plotting:
1D histograms plotter is in /plot_1D_histograms.py.
directory /src/programs/genQE_3N/ has plot_stacked_ratios.py , xB_Q2_heatmap_plot.py, theta_heatmap_plot_2.py.

2N plotting file is in /src/programs/genQE/plot_SRC_analysis_2N.py

All plots are saved into the corresponding analysis_output folders.
