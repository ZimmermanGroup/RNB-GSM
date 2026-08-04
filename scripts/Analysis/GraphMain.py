import networkx as nx
import pickle
import os
import pandas as pd
from rdkit import Chem
from pathlib import Path
from typing import List, Dict, Any, Set, Tuple
from collections import defaultdict
from datetime import datetime
import sys
from math import inf
from rdkit.Chem import Draw, rdDepictor, rdMolDescriptors
from PIL import Image
from io import BytesIO
from GraphFormation import(process_combined_graph, process_individual_graph, process_integrated_graphs,
                           extract_individual_graphs_from_combined,debug_cross_connections,
                           analyze_graph_node_statistics)
from GraphAnalysis import analyze_persistent_centrality, analyze_common_central_elements
# from GraphVizualizer import ExtractedGraphVisualizer, visualize_extracted_graphs
from ExportGraphasPickle import export_graph_to_iteration_pickles
from atmospheric_reactions.run_config import load_config

def main(base_path=None, root_molecules=None, create_individual_graphs=True, 
         create_integrated_graphs=True, perform_persistent_analysis=True,
         extract_from_combined=True, ea_cutoff=None, mass_cutoff=None):
    """Main function to process multiple root molecules."""
    
    # Use provided base path or default to current directory
    if base_path is None:
        base_path = os.getcwd()
    
    base_path = Path(base_path)
    print(f"Using base path: {base_path}")
    
    graphs_dir = base_path / "Results"
    graphs_dir.mkdir(exist_ok=True,parents=True)
    
    logs_dir = base_path / "logs"
    logs_dir.mkdir(exist_ok=True,parents=True)
    
    # Create a timestamped log file
    # timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    timestamp = 1
    log_file = logs_dir / f"pathway_creation_{timestamp}.log"
    
    with open(log_file, 'w') as log:
        original_stdout = sys.stdout
        original_stderr = sys.stderr
        
        try:
            # Redirect output to log file
            sys.stdout = log
            sys.stderr = log
            
            print(f"=== Combined Pathway Creation Log - {timestamp} ===\n")
            
            # ✅ ADD PROCESSING OPTIONS TO LOG
            print(f"Processing options:")
            print(f"  Extract from combined: {extract_from_combined}")
            print(f"  Create individual: {create_individual_graphs}")
            print(f"  Create integrated: {create_integrated_graphs}")
            print(f"  Perform persistent analysis: {perform_persistent_analysis}")
            print()
            
            # ✅ ADD CUTOFF INFO TO LOG
            print(f"Filtering parameters:")
            print(f"  Ea cutoff: {ea_cutoff} kcal/mol" if ea_cutoff is not None else "  Ea cutoff: None (no filtering)")
            print(f"  Mass cutoff: {mass_cutoff} Da" if mass_cutoff is not None else "  Mass cutoff: None (no filtering)")
            print()
            
            # ✅ FIXED: Process combined graph ONCE with cutoffs
            print("=== Creating Combined Graph ===")
            combined_graph = process_combined_graph(base_path, root_molecules, graphs_dir, timestamp, ea_cutoff, mass_cutoff)
            
            # ✅ ADD DEBUG INFO
            print(f"Combined graph created with {len(combined_graph.nodes())} nodes and {len(combined_graph.edges())} edges")

            shared_molecules = debug_cross_connections(combined_graph, root_molecules)

            # Debug source distribution
            iteration_0_nodes = [n for n in combined_graph.nodes() if combined_graph.nodes[n].get('iteration', 0) == 0]
            print(f"Found {len(iteration_0_nodes)} root nodes (iteration 0)")

            source_counts = {}
            for node in iteration_0_nodes:
                source = combined_graph.nodes[node].get('source_name', 'Unknown')
                source_counts[source] = source_counts.get(source, 0) + 1

            print("Root nodes by source:")
            for source, count in source_counts.items():
                print(f"  {source}: {count} nodes")

            # ✅ ADD: Analyze node statistics based on carbon count
            print("\n=== Analyzing Node Statistics ===")
            print("NOTE: Statistics are calculated on the filtered graph (after Ea and mass cutoffs)")
            if ea_cutoff is not None or mass_cutoff is not None:
                print(f"Applied filters: Ea <= {ea_cutoff if ea_cutoff else 'N/A'} kcal/mol, Mass >= {mass_cutoff if mass_cutoff else 'N/A'} Da")
            try:
                stats, df = analyze_graph_node_statistics(combined_graph, verbose=True, return_dataframe=True)
                
                # Add cutoff information as metadata to the DataFrame
                df.attrs['ea_cutoff'] = ea_cutoff if ea_cutoff is not None else 'None'
                df.attrs['mass_cutoff'] = mass_cutoff if mass_cutoff is not None else 'None'
                
                # Save statistics to CSV with header comments
                stats_csv_path = graphs_dir / f"node_carbon_statistics_{timestamp}.csv"
                
                # Write CSV with metadata header
                with open(stats_csv_path, 'w') as f:
                    f.write(f"# Node Statistics - Filtered Graph\n")
                    f.write(f"# Ea cutoff: {ea_cutoff if ea_cutoff is not None else 'None'} kcal/mol\n")
                    f.write(f"# Mass cutoff: {mass_cutoff if mass_cutoff is not None else 'None'} Da\n")
                    f.write(f"# Total nodes in filtered graph: {len(combined_graph.nodes())}\n")
                    f.write(f"# Generated: {timestamp}\n")
                    df.to_csv(f, index=False)
                
                print(f"\n✓ Node statistics saved to: {stats_csv_path}")
                
                # Save detailed molecule lists by carbon count
                molecules_by_carbon_path = graphs_dir / f"molecules_by_carbon_{timestamp}.csv"
                detailed_data = []
                for carbon_count, smiles_list in stats['molecules_by_carbon'].items():
                    for smile in smiles_list:
                        formula = combined_graph.nodes[smile].get('molFormula', 'N/A')
                        iteration = combined_graph.nodes[smile].get('iteration', 'N/A')
                        detailed_data.append({
                            'Carbon_Count': carbon_count,
                            'SMILES': smile,
                            'Molecular_Formula': formula,
                            'Iteration': iteration
                        })
                
                if detailed_data:
                    detailed_df = pd.DataFrame(detailed_data)
                    
                    # Write CSV with metadata header
                    with open(molecules_by_carbon_path, 'w') as f:
                        f.write(f"# Detailed Molecule List by Carbon Count - Filtered Graph\n")
                        f.write(f"# Ea cutoff: {ea_cutoff if ea_cutoff is not None else 'None'} kcal/mol\n")
                        f.write(f"# Mass cutoff: {mass_cutoff if mass_cutoff is not None else 'None'} Da\n")
                        f.write(f"# Total molecules: {len(detailed_data)}\n")
                        f.write(f"# Generated: {timestamp}\n")
                        detailed_df.to_csv(f, index=False)
                    
                    print(f"✓ Detailed molecule list saved to: {molecules_by_carbon_path}")
                
            except Exception as e:
                print(f"⚠ Warning: Could not generate node statistics: {e}")
                import traceback
                traceback.print_exc()

            # ✅ FIXED: Extract individual graphs from combined graph (with explicit check)
            if extract_from_combined:
                print(f"\n=== Extracting Individual Graphs from Combined Graph (extract_from_combined={extract_from_combined}) ===")
                
                try:
                    extracted_graphs = extract_individual_graphs_from_combined(
                        combined_graph, root_molecules, graphs_dir, timestamp, verbose=False, 
                        ea_cutoff=ea_cutoff, mass_cutoff=mass_cutoff
                    )
                    
                    if extracted_graphs:
                        print(f"✅ Successfully extracted {len(extracted_graphs)} individual graphs")
                        
                        # List what was extracted
                        for mol_name, graph in extracted_graphs.items():
                            print(f"  - {mol_name}: {len(graph.nodes())} nodes, {len(graph.edges())} edges")
                        
                        # Add visualization
                        print("\n=== Creating Enhanced Visualizations for Extracted Graphs ===")
                        viz_output_dir = graphs_dir / f"visualizations_{timestamp}"
                        # visualize_extracted_graphs(extracted_graphs, viz_output_dir)
                        
                    else:
                        print("❌ No graphs were extracted!")
                        
                except Exception as e:
                    print(f"❌ Error during extraction: {e}")
                    import traceback
                    traceback.print_exc()
            else:
                print(f"\n⏭️ Skipping extraction (extract_from_combined={extract_from_combined})")
            
            # Process traditional individual graphs if requested (for comparison)
            if create_individual_graphs:
                print("\n=== Processing Traditional Individual Graphs ===")
                for mol_data in root_molecules:
                    process_individual_graph(mol_data, graphs_dir, timestamp, ea_cutoff, mass_cutoff)
            
            # Process integrated graphs if requested
            if create_integrated_graphs:
                print("\n=== Processing Integrated Graphs (With Cross-Connections) ===")
                process_integrated_graphs(base_path, root_molecules, graphs_dir, timestamp)
                    
            # Perform persistent topology analysis if requested
            if perform_persistent_analysis and len(root_molecules) > 1:
                # Determine which graphs to use for analysis
                if extract_from_combined and not create_individual_graphs:
                    print("\n=== Performing Persistent Analysis on Extracted Graphs ===")
                    # For extracted graphs, we need to create temporary directories matching the expected pattern
                    temp_dirs = []
                    for mol_name in extracted_graphs.keys():
                        # Create temporary symlink or copy for analysis
                        extracted_dir = graphs_dir / f"{mol_name}_extracted_{timestamp}"
                        analysis_dir = graphs_dir / f"{mol_name}_{timestamp}"
                        
                        if extracted_dir.exists() and not analysis_dir.exists():
                            # Create symlink for analysis compatibility
                            try:
                                analysis_dir.symlink_to(extracted_dir)
                                temp_dirs.append(analysis_dir)
                                print(f"Created analysis link: {analysis_dir} -> {extracted_dir}")
                            except OSError:
                                # If symlink fails, skip this molecule for persistent analysis
                                print(f"Could not create analysis link for {mol_name}")
                                continue
                    
                    # Run analysis
                    analyze_persistent_centrality(root_molecules, graphs_dir, timestamp)
                    analyze_common_central_elements(root_molecules, graphs_dir, timestamp)
                    
                    # Clean up temporary links
                    for temp_dir in temp_dirs:
                        if temp_dir.is_symlink():
                            temp_dir.unlink()
                            print(f"Cleaned up temporary link: {temp_dir}")
                            
                elif create_individual_graphs:
                    print("\n=== Performing Persistent Analysis on Individual Graphs ===")
                    analyze_persistent_centrality(root_molecules, graphs_dir, timestamp)
                    analyze_common_central_elements(root_molecules, graphs_dir, timestamp)
                else:
                    print("\nSkipping persistent analysis - no individual graphs available")
                
        finally:
            # Restore original output
            sys.stdout = original_stdout
            sys.stderr = original_stderr

    print(f"All processing complete! Results saved to {graphs_dir}")
    print(f"Log file saved to {log_file}")
    
    # ✅ ENHANCED SUMMARY
    print("\n=== Processing Summary ===")
    print(f"✓ Combined graph: reaction_network_combined.graphml")
    
    if extract_from_combined:
        print(f"✓ Extracted individual graphs: {len(root_molecules)} graphs")
        for mol_data in root_molecules:
            mol_name = mol_data["name"]
            extracted_dir = graphs_dir / f"{mol_name}_extracted_{timestamp}"
            if extracted_dir.exists():
                print(f"  ✅ {mol_name}_extracted_{timestamp}/ (EXISTS)")
            else:
                print(f"  ❌ {mol_name}_extracted_{timestamp}/ (MISSING)")
    
    if create_individual_graphs:
        print(f"✓ Traditional individual graphs: {len(root_molecules)} graphs")
        for mol_data in root_molecules:
            mol_name = mol_data["name"]
            print(f"  - {mol_name}_{timestamp}/")
    
    if create_integrated_graphs:
        print(f"✓ Integrated graphs: {len(root_molecules)} graphs")
        for mol_data in root_molecules:
            mol_name = mol_data["name"]
            print(f"  - {mol_name}_integrated_{timestamp}/")
    
    if perform_persistent_analysis:
        print("✓ Persistent topology analysis")
        print("✓ Common central elements analysis")

if __name__ == '__main__':
    # Hardcoded processing options
    create_individual = False
    create_integrated = False
    extract_from_combined = True
    perform_persistent = True
    
    # ✅ ADD CUTOFF PARAMETERS
    ea_cutoff = 30       # Maximum Ea value (kcal/mol) - molecules with Ea <= 30
    mass_cutoff = 0    # mass tuned to get HCHO and above

    # Set to None to disable filtering
    # ea_cutoff = None
    # mass_cutoff = None
    
    # Define root molecules to process. Each entry's *_dir should hold a
    # parent.pickle plus iterationN_products.pickle files exported for that
    # molecule (see ExportGraphasPickle.py) — adjust the names/molecules
    # below for the run you're analyzing. This example analyzes two
    # molecules from the shared workspace_root; a single-molecule config
    # only needs one entry, built from cfg.parent_name.
    cfg = load_config()
    products_dir2 = str(cfg.workspace_root / "n-Pentane" / "OH_products") + "/"
    products_dir3 = str(cfg.workspace_root / "iso-Pentane" / "OH_products") + "/"

    root_molecules = [
        {
            "name": "n-Pentane",
            "root_file": f"{products_dir2}parent.pickle",
            "iteration_files": [
                f"{products_dir2}iteration1_products.pickle",
                f"{products_dir2}iteration2_products.pickle",
                f"{products_dir2}iteration3_products.pickle"
            ]
        },
        {
            "name": "isopentane",
            "root_file": f"{products_dir3}parent.pickle",
            "iteration_files": [
                f"{products_dir3}iteration1_products.pickle",
                f"{products_dir3}iteration2_products.pickle",
                f"{products_dir3}iteration3_products.pickle"
            ]
        }
    ]

    # Run main function with filtering parameters
    main(
        base_path=str(cfg.workspace_root / "CCSD(t)" / "OH-graph") + "/",
        root_molecules=root_molecules,
        create_individual_graphs=create_individual,
        create_integrated_graphs=create_integrated,
        perform_persistent_analysis=perform_persistent,
        extract_from_combined=extract_from_combined,
        ea_cutoff=ea_cutoff,
        mass_cutoff=mass_cutoff
    )