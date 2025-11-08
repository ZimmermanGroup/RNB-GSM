#!/usr/bin/env python3
"""
Test script to generate degree centrality connections bar graphs from existing graph files.
This creates both individual and comparison graphs.
"""

import sys
import networkx as nx
from pathlib import Path
from GraphAnalysis import create_degree_centrality_connections_bar_graph, create_combined_degree_centrality_comparison

def test_individual_graphs(graph_files, output_dir=None, top_n=5):
    """
    Create individual bar graphs for each graph file.
    
    Args:
        graph_files (list): List of paths to .graphml or .gexf files
        output_dir (str): Directory to save output (default: same as graph file)
        top_n (int): Number of top molecules to display
    """
    all_data = {}
    
    for graph_file in graph_files:
        graph_path = Path(graph_file)
        
        if not graph_path.exists():
            print(f"❌ Error: Graph file not found: {graph_file}")
            continue
        
        print(f"\n{'='*80}")
        print(f"Processing: {graph_path.name}")
        print('='*80)
        
        # Load the graph
        if graph_path.suffix == '.graphml':
            G = nx.read_graphml(str(graph_path))
        elif graph_path.suffix == '.gexf':
            G = nx.read_gexf(str(graph_path))
        else:
            print(f"❌ Error: Unsupported file format. Use .graphml or .gexf")
            continue
        
        print(f"Loaded graph with {len(G.nodes)} nodes and {len(G.edges)} edges")
        
        # Determine output directory
        if output_dir is None:
            out_dir = graph_path.parent
        else:
            out_dir = Path(output_dir)
            out_dir.mkdir(parents=True, exist_ok=True)
        
        # Extract graph name from file
        graph_name = graph_path.stem
        
        # Generate individual bar graph
        molecule_data = create_degree_centrality_connections_bar_graph(G, out_dir, graph_name, top_n=top_n)
        
        if molecule_data:
            all_data[graph_name] = molecule_data
            print(f"✅ Successfully created bar graph for {graph_name}")
    
    return all_data

def test_comparison_graph(graph_files, output_dir, top_n=5):
    """
    Create a comparison bar graph from multiple graph files.
    
    Args:
        graph_files (list): List of paths to .graphml or .gexf files
        output_dir (str): Directory to save output
        top_n (int): Number of top molecules to display per graph
    """
    print(f"\n{'='*80}")
    print("CREATING COMPARISON GRAPH")
    print('='*80)
    
    # First, get data from all graphs
    all_data = test_individual_graphs(graph_files, output_dir, top_n)
    
    if len(all_data) < 2:
        print(f"\n⚠️  Need at least 2 graphs for comparison. Found {len(all_data)}.")
        return
    
    # Create comparison directory
    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)
    
    # Generate comparison graph
    print(f"\n{'='*80}")
    print("GENERATING COMBINED COMPARISON")
    print('='*80)
    result = create_combined_degree_centrality_comparison(all_data, output_path, top_n=top_n)
    
    if result:
        print(f"\n✅ Successfully created comparison graph!")
        print(f"📊 Output saved to: {output_path}")
    else:
        print(f"\n❌ Failed to create comparison graph")

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage:")
        print("  # Single graph:")
        print("  python test_centrality_connections_bar.py <graph_file> [output_dir] [top_n]")
        print()
        print("  # Multiple graphs (creates individual + comparison):")
        print("  python test_centrality_connections_bar.py <graph1> <graph2> [graph3...] --output <dir> [--top N]")
        print()
        print("Examples:")
        print("  # Single extracted graph:")
        print("  python test_centrality_connections_bar.py Results/n-Pentane_extracted_20251102_173946/reaction_network_n-Pentane_extracted.graphml")
        print()
        print("  # Compare two extracted graphs:")
        print("  python test_centrality_connections_bar.py \\")
        print("    Results/n-Pentane_extracted_20251102_173946/reaction_network_n-Pentane_extracted.graphml \\")
        print("    Results/isopentane_extracted_20251102_173946/reaction_network_isopentane_extracted.graphml \\")
        print("    --output comparison_output --top 5")
        sys.exit(1)
    
    # Parse arguments
    args = sys.argv[1:]
    
    # Check for --output and --top flags
    output_dir = None
    top_n = 5
    graph_files = []
    
    i = 0
    while i < len(args):
        if args[i] == '--output' and i + 1 < len(args):
            output_dir = args[i + 1]
            i += 2
        elif args[i] == '--top' and i + 1 < len(args):
            top_n = int(args[i + 1])
            i += 2
        else:
            graph_files.append(args[i])
            i += 1
    
    if not graph_files:
        print("❌ Error: No graph files provided")
        sys.exit(1)
    
    print(f"\n{'='*80}")
    print("DEGREE CENTRALITY CONNECTIONS BAR GRAPH GENERATOR")
    print('='*80)
    print(f"Graph files: {len(graph_files)}")
    print(f"Top N molecules: {top_n}")
    print(f"Output directory: {output_dir if output_dir else 'Same as graph files'}")
    print('='*80)
    
    if len(graph_files) == 1:
        # Single graph mode
        test_individual_graphs(graph_files, output_dir, top_n)
    else:
        # Multiple graphs - create individual + comparison
        if output_dir is None:
            output_dir = Path(graph_files[0]).parent / "comparison"
        test_comparison_graph(graph_files, output_dir, top_n)
