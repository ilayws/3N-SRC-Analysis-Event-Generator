#!/usr/bin/env python3
"""
Plot 1D histograms for 2N quasi-elastic electron scattering analysis.
This script reads histogram data from SRC_analysis_2N output and creates publication-quality plots.
"""

import numpy as np
import matplotlib.pyplot as plt
import os
import sys
import argparse

def read_hist(filename):
    """Read histogram data from text file."""
    centers, weights, event_counts = [], [], []
    try:
        with open(filename, 'r') as f:
            for line in f:
                if line.startswith("#"): 
                    continue
                parts = line.strip().split()
                if len(parts) >= 3:
                    centers.append(float(parts[0]))
                    weights.append(float(parts[1]))
                    event_counts.append(int(parts[2]))
        return np.array(centers), np.array(weights), np.array(event_counts)
    except FileNotFoundError:
        print(f"Warning: File {filename} not found")
        return None, None, None
    except Exception as e:
        print(f"Error reading {filename}: {e}")
        return None, None, None

def setup_plot_style():
    """Setup matplotlib style for publication-quality plots."""
    plt.style.use('default')
    plt.rcParams['figure.figsize'] = (10, 8)
    plt.rcParams['font.size'] = 12
    plt.rcParams['axes.labelsize'] = 14
    plt.rcParams['axes.titlesize'] = 16
    plt.rcParams['xtick.labelsize'] = 12
    plt.rcParams['ytick.labelsize'] = 12
    plt.rcParams['legend.fontsize'] = 12
    plt.rcParams['lines.linewidth'] = 2
    plt.rcParams['grid.alpha'] = 0.3

def create_individual_plot(centers, weights, event_counts, var_info, output_path, show_events=True):
    """Create an individual plot for a single variable."""
    if show_events:
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 12))
    else:
        fig, ax1 = plt.subplots(1, 1, figsize=(10, 8))
        ax2 = None
    
    # Main histogram plot
    ax1.step(centers, weights, where='mid', linewidth=2, color='blue', alpha=0.8)
    ax1.fill_between(centers, weights, step='mid', alpha=0.3, color='blue')
    
    xlabel = var_info['xlabel']
    if var_info['unit']:
        xlabel += f" {var_info['unit']}"
    
    ax1.set_xlabel(xlabel)
    ax1.set_ylabel('Weight')
    ax1.set_title(f'{var_info["xlabel"]} Distribution (2N Analysis)')
    ax1.grid(True, alpha=0.3)
    
    if var_info['xlim'] is not None:
        ax1.set_xlim(var_info['xlim'])
    
    # Event count plot (only if show_events is True)
    if show_events and ax2 is not None:
        ax2.step(centers, event_counts, where='mid', linewidth=2, color='red', alpha=0.8)
        ax2.fill_between(centers, event_counts, step='mid', alpha=0.3, color='red')
        ax2.set_xlabel(xlabel)
        ax2.set_ylabel('Event Count')
        ax2.set_title(f'{var_info["xlabel"]} Event Distribution (2N Analysis)')
        ax2.grid(True, alpha=0.3)
        
        if var_info['xlim'] is not None:
            ax2.set_xlim(var_info['xlim'])
    
    # Add statistics text
    total_weight = np.sum(weights)
    total_events = np.sum(event_counts)
    mean_val = np.average(centers, weights=weights)
    
    if show_events:
        stats_text = f'Total Weight: {total_weight:.2e}\nTotal Events: {total_events}\nMean: {mean_val:.3f}'
    else:
        stats_text = f'Total Weight: {total_weight:.2e}\nTotal Events: {total_events}\nMean: {mean_val:.3f}'
    
    ax1.text(0.02, 0.98, stats_text, transform=ax1.transAxes, verticalalignment='top',
             bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
    
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved: {output_path}")

def create_overview_plot(all_data, variable_info, output_path):
    """Create a multi-panel overview plot."""
    n_vars = len(all_data)
    
    # Calculate grid size
    n_cols = 3
    n_rows = (n_vars + n_cols - 1) // n_cols
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(5*n_cols, 4*n_rows))
    
    # Flatten axes array for easy indexing
    if n_rows == 1:
        axes = [axes] if n_cols == 1 else axes
    else:
        axes = axes.flatten()
    
    for i, (var_name, (centers, weights, event_counts)) in enumerate(all_data.items()):
        ax = axes[i]
        
        # Plot histogram
        ax.step(centers, weights, where='mid', linewidth=1.5, alpha=0.8)
        ax.fill_between(centers, weights, step='mid', alpha=0.3)
        
        # Set labels and title
        xlabel = variable_info[var_name]['xlabel']
        if variable_info[var_name]['unit']:
            xlabel += f" {variable_info[var_name]['unit']}"
        
        ax.set_xlabel(xlabel, fontsize=10)
        ax.set_ylabel('Weight', fontsize=10)
        ax.set_title(variable_info[var_name]['xlabel'], fontsize=11)
        ax.grid(True, alpha=0.3)
        
        if variable_info[var_name]['xlim'] is not None:
            ax.set_xlim(variable_info[var_name]['xlim'])
        
        # Smaller tick labels
        ax.tick_params(labelsize=9)
    
    # Hide unused subplots
    for i in range(len(all_data), len(axes)):
        axes[i].set_visible(False)
    
    plt.suptitle('2N Quasi-Elastic Electron Scattering Analysis - Overview', fontsize=16, y=0.98)
    plt.tight_layout()
    plt.subplots_adjust(top=0.95)
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Saved overview plot: {output_path}")

def main():
    """Main function to generate all plots."""
    # Parse command line arguments
    parser = argparse.ArgumentParser(description='Plot 2N quasi-elastic electron scattering histograms')
    parser.add_argument('--no-events', action='store_true', 
                       help='Disable event distribution plots (show only physics-weighted distributions)')
    parser.add_argument('--events-only', action='store_true',
                       help='Show both physics-weighted and event distributions (default behavior)')
    args = parser.parse_args()
    
    # Determine whether to show event distributions
    show_events = not args.no_events
    
    # Define all variables that should be plotted
    variables = [
        'Q2',
        'xB',
        'Outgoing e angle with beam dir (z)',
        'Outgoing e angle with q dir',
        'Outgoing e mom.',
        'Incoming lead angle with beam dir (z)',
        'Incoming lead angle with q dir',
        'pmiss',
        'Recoil angle with beam dir (z)',
        'Recoil angle with q dir',
        'Recoil mom.',
        'Outgoing lead angle with beam dir (z)',
        'Outgoing lead angle with q dir',
        'Outgoing lead mom.',
        'p1 over q'
    ]

    # Define labels, units, and plot limits for each variable
    variable_info = {
        'Q2': {'xlabel': 'Q²', 'unit': '(GeV²)', 'xlim': (2.0, 10.0)},
        'xB': {'xlabel': 'xB', 'unit': '', 'xlim': (0, 4.0)},
        'Outgoing e angle with beam dir (z)': {'xlabel': 'Outgoing e⁻ angle with beam dir', 'unit': '(deg)', 'xlim': (0, 50)},
        'Outgoing e angle with q dir': {'xlabel': 'Outgoing e⁻ angle with q', 'unit': '(deg)', 'xlim': (30, 90)},
        'Outgoing e mom.': {'xlabel': 'Outgoing e⁻ momentum', 'unit': '(GeV/c)', 'xlim': (0, 8)},
        'Incoming lead angle with beam dir (z)': {'xlabel': 'Incoming lead nucleon angle with beam', 'unit': '(deg)', 'xlim': (0, 180)},
        'Incoming lead angle with q dir': {'xlabel': 'Incoming lead nucleon angle with q', 'unit': '(deg)', 'xlim': (0, 180)},
        'pmiss': {'xlabel': 'Missing momentum', 'unit': '(GeV/c)', 'xlim': (0.0, 1.5)},
        'Recoil angle with beam dir (z)': {'xlabel': 'Recoil nucleon angle with beam', 'unit': '(deg)', 'xlim': (0, 180)},
        'Recoil angle with q dir': {'xlabel': 'Recoil nucleon angle with q', 'unit': '(deg)', 'xlim': (0, 180)},
        'Recoil mom.': {'xlabel': 'Recoil nucleon momentum', 'unit': '(GeV/c)', 'xlim': (0.0, 1.5)},
        'Outgoing lead angle with beam dir (z)': {'xlabel': 'Outgoing lead nucleon angle with beam', 'unit': '(deg)', 'xlim': (0, 180)},
        'Outgoing lead angle with q dir': {'xlabel': 'Outgoing lead nucleon angle with q', 'unit': '(deg)', 'xlim': (0, 50)},
        'Outgoing lead mom.': {'xlabel': 'Outgoing lead nucleon momentum', 'unit': '(GeV/c)', 'xlim': (0, 8)},
        'p1 over q': {'xlabel': 'p₁/|q|', 'unit': '', 'xlim': (0, 2)}
    }

    # Setup plotting style
    setup_plot_style()

    # Directory paths
    base_dir = "analysis_output_2N"
    hist_dir = os.path.join(base_dir, "txt_files")
    png_dir = os.path.join(base_dir, "png_files")
    individual_dir = os.path.join(png_dir, "individual_plots")
    overview_dir = os.path.join(png_dir, "overview_plots")
    grouped_dir = os.path.join(png_dir, "grouped_plots")
    ratio_dir = os.path.join(png_dir, "ratio_plots")

    # Create output directories to match 3N structure
    os.makedirs(individual_dir, exist_ok=True)
    os.makedirs(overview_dir, exist_ok=True)
    os.makedirs(grouped_dir, exist_ok=True)
    os.makedirs(ratio_dir, exist_ok=True)

    print("2N Histogram Plotting Script")
    print("============================")
    print(f"Reading histograms from: {hist_dir}")
    print(f"Saving individual plots to: {individual_dir}")
    print(f"Saving overview plots to: {overview_dir}")
    print(f"Saving grouped plots to: {grouped_dir}")
    print(f"Saving ratio plots to: {ratio_dir}")
    print(f"Event distribution plots: {'Enabled' if show_events else 'Disabled'}")
    print()

    # Store all data for overview plot
    all_data = {}
    successful_plots = 0

    # Process each variable
    for var in variables:
        print(f"Processing: {var}")
        
        # Read histogram data
        hist_file = os.path.join(hist_dir, f"hist_{var}_1D.txt")
        centers, weights, event_counts = read_hist(hist_file)
        
        if centers is not None and len(centers) > 0:
            # Store data for overview plot
            all_data[var] = (centers, weights, event_counts)
            
            # Create individual plot
            safe_filename = var.replace(' ', '_').replace('.', '').replace('(', '').replace(')', '')
            output_file = os.path.join(individual_dir, f"hist_{safe_filename}_2N.png")
            create_individual_plot(centers, weights, event_counts, variable_info[var], output_file, show_events)
            successful_plots += 1
        else:
            print(f"  Skipped: {var} (no data)")

    print(f"\nSuccessfully processed {successful_plots}/{len(variables)} variables")

    # Create overview plot if we have data
    if all_data:
        overview_file = os.path.join(overview_dir, "2N_analysis_overview.png")
        create_overview_plot(all_data, variable_info, overview_file)

    print(f"\nAll plots saved to: {png_dir}")
    print("Plotting complete!")

if __name__ == "__main__":
    main()