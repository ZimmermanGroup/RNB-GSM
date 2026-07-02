#!/usr/bin/env python3
"""
Example script demonstrating how to use the analyze_graph_node_statistics function.

This script shows how to:
1. Load a graph from a pickle file
2. Analyze node statistics based on carbon count
3. Export statistics to a CSV file (optional)
"""

import pickle
import sys
from pathlib import Path
from GraphFormation import analyze_graph_node_statistics


def load_graph_from_pickle(pickle_path):
    """Load a NetworkX graph from a pickle file."""
    try:
        with open(pickle_path, 'rb') as f:
            graph = pickle.load(f)
        print(f"✓ Successfully loaded graph from: {pickle_path}")
        print(f"  Graph has {len(graph.nodes())} nodes and {len(graph.edges())} edges\n")
        return graph
    except FileNotFoundError:
        print(f"✗ Error: File not found: {pickle_path}")
        sys.exit(1)
    except Exception as e:
        print(f"✗ Error loading graph: {e}")
        sys.exit(1)


def main():
    """Main function to demonstrate node statistics analysis."""
    
    # Example 1: Load a graph and analyze with verbose output
    print("="*80)
    print("EXAMPLE: Analyzing Graph Node Statistics")
    print("="*80 + "\n")
    
    # TODO: Replace with your actual graph pickle file path
    # Example paths:
    # - "/path/to/your/graph.pkl"
    # - "graphs_dir/combined_graph_timestamp.pkl"
    
    graph_path = "YOUR_GRAPH_PATH_HERE.pkl"  # ← CHANGE THIS
    
    if graph_path == "YOUR_GRAPH_PATH_HERE.pkl":
        print("⚠ Please edit this script and set the graph_path variable to your graph file.")
        print("\nExample usage:")
        print("  graph_path = '../graphs/combined_graph_20260120_123456.pkl'")
        return
    
    # Load the graph
    G = load_graph_from_pickle(graph_path)
    
    # Analyze node statistics (with verbose output)
    print("\n" + "="*80)
    print("ANALYSIS 1: Basic Statistics (verbose=True)")
    print("="*80)
    stats = analyze_graph_node_statistics(G, verbose=True)
    
    # Access specific statistics programmatically
    print("\n" + "="*80)
    print("PROGRAMMATIC ACCESS TO STATISTICS")
    print("="*80)
    print(f"Total nodes: {stats['total_nodes']}")
    print(f"Valid molecules: {stats['valid_nodes']}")
    print(f"Number of different carbon counts: {len(stats['carbon_distribution'])}")
    
    # Find molecules with specific carbon count
    carbon_count = 5  # Example: C5 molecules
    if carbon_count in stats['molecules_by_carbon']:
        c5_molecules = stats['molecules_by_carbon'][carbon_count]
        print(f"\nMolecules with {carbon_count} carbons: {len(c5_molecules)}")
        print(f"Examples: {c5_molecules[:3]}")
    
    # Example 2: Get statistics as DataFrame and save to CSV
    print("\n" + "="*80)
    print("ANALYSIS 2: Export to CSV (return_dataframe=True)")
    print("="*80)
    stats, df = analyze_graph_node_statistics(G, verbose=False, return_dataframe=True)
    
    # Save to CSV
    output_csv = Path(graph_path).parent / "node_carbon_statistics.csv"
    df.to_csv(output_csv, index=False)
    print(f"✓ Statistics saved to: {output_csv}\n")
    print("DataFrame preview:")
    print(df.to_string(index=False))
    
    print("\n" + "="*80)
    print("Analysis complete!")
    print("="*80)


if __name__ == "__main__":
    main()
