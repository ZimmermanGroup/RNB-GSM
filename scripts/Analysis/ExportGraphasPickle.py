import pickle
import os
from pathlib import Path
from datetime import datetime
from atmospheric_reactions.MoleculeClass import Molecule
from rdkit import Chem

class EnhancedMolecule:
    """Enhanced molecule class representing one specific formation event"""
    def __init__(self, **kwargs):
        # Core attributes
        self.smile = kwargs.get('smile', 'Unknown')
        self.iteration = kwargs.get('iteration', 0)  # When this formation occurs
        self.molFormula = kwargs.get('molFormula', 'Unknown')
        
        # Formation-specific energetics
        self.Ea = kwargs.get('Ea', None)      # Ea for THIS formation
        self.deltaE = kwargs.get('deltaE', None)  # ΔE for THIS formation
        
        # Single parent for THIS formation
        self.parents = kwargs.get('parents', [])  # Should contain exactly one parent or empty for root
        
        # Formation metadata
        self.formation_type = kwargs.get('formation_type', 'unknown')
        self.parent_iteration = kwargs.get('parent_iteration', None)
        
        # RDKit molecule
        try:
            from rdkit import Chem
            self.molecule = Chem.MolFromSmiles(self.smile)
        except:
            self.molecule = None
        
        # Context information (for reference)
        self.all_iterations = kwargs.get('all_iterations', [self.iteration])
        self.all_parents = kwargs.get('all_parents', [])
        self.pathway_count = kwargs.get('pathway_count', 1)
        self.appears_in_multiple_contexts = kwargs.get('appears_in_multiple_contexts', False)
    
    def __repr__(self):
        if self.parents:
            return f"Formation({self.parents[0]} → {self.smile} at iteration {self.iteration})"
        else:
            return f"Root({self.smile} at iteration {self.iteration})"

def export_graph_to_iteration_pickles(nx_graph, output_dir, mol_name):
    """
    Export NetworkX graph nodes as pickle files organized by iteration levels.
    Handles string-formatted lists from GraphML-compatible format.
    """
    print(f"\n📦 Exporting {mol_name} graph to iteration-based pickle files...")
    
    # Create output directory
    output_path = Path(output_dir)
    pickle_dir = output_path / f"{mol_name}_iteration_pickles"
    pickle_dir.mkdir(parents=True, exist_ok=True)
    
    # Group molecules by iteration level
    molecules_by_iteration = {}
    
    for node, node_attrs in nx_graph.nodes(data=True):
        node_iteration = node_attrs.get('iteration', 0)
        
        # ✅ Parse all_parents from string format
        all_parents_str = node_attrs.get('all_parents', '')
        if all_parents_str and all_parents_str != '':
            all_parents = [p.strip() for p in all_parents_str.split(',') if p.strip()]
        else:
            all_parents = []
        
        # ✅ Parse all_iterations from string format  
        all_iterations_str = node_attrs.get('all_iterations', str(node_iteration))
        if all_iterations_str and all_iterations_str != '':
            all_iterations = [int(i.strip()) for i in all_iterations_str.split(',') if i.strip()]
        else:
            all_iterations = [node_iteration]
        
        if not all_parents:
            # Root molecule - appears at its own iteration level
            if node_iteration not in molecules_by_iteration:
                molecules_by_iteration[node_iteration] = []
                
            enhanced_mol = EnhancedMolecule(
                smile=node,
                iteration=node_iteration,
                molFormula=node_attrs.get('molFormula', 'Unknown'),
                Ea=None,
                deltaE=None,
                parents=[],
                formation_type="root",
                all_iterations=all_iterations,  # ✅ Now properly parsed
                all_parents=all_parents,       # ✅ Now properly parsed
                pathway_count=node_attrs.get('pathway_count', 1),
                appears_in_multiple_contexts=node_attrs.get('appears_in_multiple_contexts', False)
            )
            mol=Molecule(molecule=Chem.MolFromSmiles(node),Ea=None,deltaE=None)
            molecules_by_iteration[node_iteration].append(mol)

        else:
            # For each parent, create formation at the appropriate iteration
            for parent_smile in all_parents:
                if nx_graph.has_edge(parent_smile, node):
                    # Get parent's iteration to determine formation iteration
                    if parent_smile in nx_graph.nodes():
                        parent_attrs = nx_graph.nodes[parent_smile]
                        parent_iteration = parent_attrs.get('iteration', 0)
                        
                        # Formation occurs at parent_iteration + 1
                        formation_iteration = parent_iteration + 1
                        
                        if formation_iteration not in molecules_by_iteration:
                            molecules_by_iteration[formation_iteration] = []
                        
                        # Get energetics for this specific formation
                        edge_data = nx_graph.edges[parent_smile, node]
                        ea_value = edge_data.get('Ea', None)
                        deltaE_value = edge_data.get('deltaE', None)
                        
                        # Create molecule object for this specific formation pathway
                        enhanced_mol = EnhancedMolecule(
                            smile=node,
                            iteration=formation_iteration,
                            molFormula=node_attrs.get('molFormula', 'Unknown'),
                            
                            # Specific energetics for this formation
                            Ea=ea_value,
                            deltaE=deltaE_value,
                            
                            # Single parent for this formation pathway
                            parents=[parent_smile],
                            formation_type=f"from_parent_at_iteration_{parent_iteration}",
                            parent_iteration=parent_iteration,
                            
                            # Context info (parsed from strings)
                            all_iterations=all_iterations,
                            all_parents=all_parents,
                            pathway_count=node_attrs.get('pathway_count', 1),
                            appears_in_multiple_contexts=node_attrs.get('appears_in_multiple_contexts', False)
                        )
                        mol=Molecule(molecule=Chem.MolFromSmiles(node),Ea=ea_value,deltaE=deltaE_value)
                        mol.appendParent(Molecule(Chem.MolFromSmiles(parent_smile)))
                        molecules_by_iteration[formation_iteration].append(mol)

                        print(f"      Formation: {parent_smile} (iter {parent_iteration}) → {node} (iter {formation_iteration})")
                
                else:
                    print(f"    ⚠️ Warning: No edge from {parent_smile} to {node}")
    
    # Save pickle files by iteration
    saved_files = {}
    
    for iteration in sorted(molecules_by_iteration.keys()):
        molecules = molecules_by_iteration[iteration]
        
        if iteration == 0:
            filename = f"root.pickle"
        else:
            filename = f"iteration_{iteration}.pickle"
        
        file_path = pickle_dir / filename
        
        # Save molecules as a list to pickle file
        with open(file_path, 'wb') as f:
            pickle.dump(molecules, f)
        
        saved_files[iteration] = str(file_path)
        print(f"  ✅ Iteration {iteration}: {len(molecules)} formation events → {filename}")
        
        # Show sample molecule info
        if molecules:
            sample = molecules[0]
            ea_info = f"Ea: {sample.Ea}" if sample.Ea is not None else "Ea: None"
            if sample.parents:
                parent_info = f"from: {sample.parents[0]}"
            else:
                parent_info = "root molecule"
            print(f"      Sample: {sample.smile} ({ea_info}, {parent_info})")
    
    # Create summary
    create_formation_specific_summary(pickle_dir, mol_name, saved_files, nx_graph)
   
    
    print(f"🎉 All pickle files exported to: {pickle_dir}")
    return saved_files

def create_formation_specific_summary(pickle_dir, mol_name, saved_files, nx_graph):
    """Create a summary emphasizing formation-specific molecule objects"""
    
    summary_file = pickle_dir / f"{mol_name}_export_summary.txt"
    
    with open(summary_file, 'w') as f:
        f.write(f"FORMATION-SPECIFIC PICKLE EXPORT SUMMARY FOR {mol_name.upper()}\n")
        f.write("=" * 65 + "\n\n")
        
        f.write(f"Export Date: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"Source: Graph data only (no original molecule references)\n")
        f.write(f"Original Graph: {len(nx_graph.nodes())} nodes, {len(nx_graph.edges())} edges\n\n")
        
        f.write("CONCEPT: Each molecule object represents ONE specific formation event!\n")
        f.write("Format: parent (iteration X) → child (iteration X+1)\n")
        f.write("The iteration level indicates WHEN the formation occurs.\n\n")
        
        f.write("Generated Pickle Files:\n")
        total_formations = 0
        
        for iteration in sorted(saved_files.keys()):
            file_path = saved_files[iteration]
            filename = Path(file_path).name
            
            # Count formation events in this file
            try:
                with open(file_path, 'rb') as pf:
                    formations = pickle.load(pf)
                    formation_count = len(formations)
                    
                    # Count roots vs formations
                    root_count = sum(1 for f in formations if not f.parents)
                    formation_events = formation_count - root_count
                    
            except:
                formation_count = "Error counting"
                root_count = 0
                formation_events = 0
            
            total_formations += formation_count if isinstance(formation_count, int) else 0
            
            if iteration == 0:
                f.write(f"  {filename}: {formation_count} root molecules\n")
            else:
                f.write(f"  {filename}: {formation_count} formation events\n")
                if isinstance(formation_count, int):
                    f.write(f"    ({root_count} roots appearing, {formation_events} new formations)\n")
        
        f.write(f"\nTotal formation events: {total_formations}\n\n")
        
        # Data structure information
        f.write("FORMATION OBJECT ATTRIBUTES:\n")
        f.write("  FORMATION DATA (event-specific):\n")
        f.write("    .smile - Product molecule SMILES\n")
        f.write("    .iteration - When this formation occurs (parent_iteration + 1)\n")
        f.write("    .Ea - Activation energy for THIS formation event\n")
        f.write("    .deltaE - Energy difference for THIS formation event\n")
        f.write("    .parents - List with ONE parent [parent_smile] or [] for root\n")
        f.write("    .parent_iteration - When the parent was formed\n")
        f.write("    .formation_type - Description of formation event\n")
        f.write("    .molecule - RDKit molecule object (created from SMILES)\n\n")
        f.write("  CONTEXT INFO (for reference):\n")
        f.write("    .molFormula - Unique molecular formula\n")
        f.write("    .all_iterations - All iterations this molecule can appear in\n")
        f.write("    .all_parents - All possible parent molecules (for reference)\n")
        f.write("    .pathway_count - Total number of formation routes\n")
        f.write("    .appears_in_multiple_contexts - Boolean flag\n\n")
        
        # Usage example
        f.write("USAGE EXAMPLES:\n")
        f.write("-" * 20 + "\n")
        f.write("import pickle\n\n")
        f.write("# Load formation events from iteration 1\n")
        if 1 in saved_files:
            iter1_filename = Path(saved_files[1]).name
            f.write(f"with open('{iter1_filename}', 'rb') as f:\n")
            f.write("    formation_events = pickle.load(f)\n\n")
            f.write("# Each object represents one formation event\n")
            f.write("for event in formation_events:\n")
            f.write("    if event.parents:  # Not a root\n")
            f.write("        parent = event.parents[0]\n")
            f.write("        print(f'Formation: {parent} → {event.smile}')\n")
            f.write("        print(f'  When: Parent at iteration {event.parent_iteration} → Product at iteration {event.iteration}')\n")
            f.write("        print(f'  Energetics: Ea = {event.Ea}, ΔE = {event.deltaE}')\n")
            f.write("        print(f'  Type: {event.formation_type}')\n")
            f.write("    else:\n")
            f.write("        print(f'Root molecule: {event.smile} appears at iteration {event.iteration}')\n")
            f.write("    print('---')\n\n")
        
        # Example: Timeline analysis
        f.write("# Analyze formation timeline\n")
        f.write("from collections import defaultdict\n")
        f.write("timeline = defaultdict(list)\n")
        f.write("for event in formation_events:\n")
        f.write("    timeline[event.iteration].append(event)\n\n")
        f.write("# Show what happens at each iteration\n")
        f.write("for iteration in sorted(timeline.keys()):\n")
        f.write("    events = timeline[iteration]\n")
        f.write("    print(f'Iteration {iteration}: {len(events)} events')\n")
        f.write("    for event in events[:3]:  # Show first 3\n")
        f.write("        if event.parents:\n")
        f.write("            print(f'  {event.parents[0]} → {event.smile}')\n")
        f.write("        else:\n")
        f.write("            print(f'  Root: {event.smile}')\n\n")
        
        # Example: Find all formations of a specific molecule
        f.write("# Find all ways to form a specific molecule\n")
        f.write("target_smile = 'CCCCO'  # Example\n")
        f.write("formations_of_target = [event for event in formation_events \n")
        f.write("                       if event.smile == target_smile and event.parents]\n")
        f.write("print(f'Found {len(formations_of_target)} ways to form {target_smile}:')\n")
        f.write("for i, formation in enumerate(formations_of_target):\n")
        f.write("    parent = formation.parents[0]\n")
        f.write("    print(f'  {i+1}. {parent} → {target_smile} (Ea = {formation.Ea})')\n")
    
    print(f"  📋 Formation-specific summary saved to: {summary_file}")

def test_exported_pickle_files(pickle_files, mol_name):
    """Test that the exported pickle files can be loaded correctly"""
    print(f"\n🧪 Testing exported pickle files for {mol_name}...")
    
    total_loaded = 0
    test_results = {}
    energetic_data_count = 0
    rdkit_success_count = 0
    
    for iteration, file_path in pickle_files.items():
        print(f"  Testing iteration {iteration}...")
        
        try:
            with open(file_path, 'rb') as f:
                molecules = pickle.load(f)
            
            if not isinstance(molecules, list):
                molecules = [molecules]  # Handle single molecule case
            
            test_results[iteration] = {
                'status': 'SUCCESS',
                'count': len(molecules),
                'molecules_with_ea': 0,
                'molecules_with_rdkit': 0,
                'sample_attributes': []
            }
            
            if molecules:
                sample_mol = molecules[0]
                
                # Check data quality
                for mol in molecules:
                    if mol.Ea is not None:
                        test_results[iteration]['molecules_with_ea'] += 1
                        energetic_data_count += 1
                    if mol.molecule is not None:
                        test_results[iteration]['molecules_with_rdkit'] += 1
                        rdkit_success_count += 1
                
                # Check attributes
                original_attrs = ['smile', 'Ea', 'deltaE', 'parents', 'molecule']
                enhanced_attrs = ['iteration', 'molFormula', 'optimal_parent', 
                                'all_iterations', 'all_parents', 'pathway_count']
                
                for attr in original_attrs + enhanced_attrs:
                    if hasattr(sample_mol, attr):
                        value = getattr(sample_mol, attr)
                        attr_type = type(value).__name__
                        value_str = str(value)[:30] if value is not None else 'None'
                        test_results[iteration]['sample_attributes'].append((attr, attr_type, value_str))
            
            total_loaded += len(molecules)
            ea_count = test_results[iteration]['molecules_with_ea']
            rdkit_count = test_results[iteration]['molecules_with_rdkit']
            print(f"    ✅ Loaded {len(molecules)} molecules")
            print(f"       Ea data: {ea_count}/{len(molecules)}, RDKit: {rdkit_count}/{len(molecules)}")
            
            # Show sample info
            if molecules:
                sample = molecules[0]
                ea_info = f"Ea: {sample.Ea}" if sample.Ea is not None else "Ea: None"
                rdkit_info = "RDKit: ✅" if sample.molecule is not None else "RDKit: ❌"
                print(f"       Sample: {sample.molFormula} ({ea_info}, {rdkit_info})")
            
        except Exception as e:
            test_results[iteration] = {
                'status': 'ERROR',
                'error': str(e),
                'count': 0
            }
            print(f"    ❌ Error: {e}")
    
    print(f"\n📊 Test Summary for {mol_name}:")
    print(f"  Total molecules loaded: {total_loaded}")
    print(f"  Molecules with energetic data: {energetic_data_count}")
    print(f"  Molecules with RDKit objects: {rdkit_success_count}")
    
    success_count = sum(1 for result in test_results.values() if result['status'] == 'SUCCESS')
    print(f"  Successful files: {success_count}/{len(pickle_files)}")
    
    # Show sample attributes from root molecules
    if 0 in test_results and test_results[0]['status'] == 'SUCCESS':
        print(f"\n  Sample attributes from root molecules:")
        for attr, attr_type, value in test_results[0]['sample_attributes'][:8]:  # Show first 8
            print(f"    {attr} ({attr_type}): {value}")
    
    return test_results

def export_multiple_graphs_to_pickles(graphs_dict, output_base_dir):
    """
    Export multiple graphs to iteration-based pickle files.
    Uses only graph data - no original molecule references needed.
    
    Args:
        graphs_dict: Dictionary of {mol_name: nx_graph}
        output_base_dir: Base directory for all outputs
        
    Returns:
        dict: Dictionary of {mol_name: {iteration: file_path}}
    """
    print(f"\n🔄 Exporting {len(graphs_dict)} graphs to iteration-based pickle files...")
    
    all_pickle_files = {}
    
    for mol_name, nx_graph in graphs_dict.items():
        print(f"\n--- Processing {mol_name} ---")
        
        # Export this graph (no original pathways needed)
        pickle_files = export_graph_to_iteration_pickles(
            nx_graph, output_base_dir, mol_name
        )
        
        all_pickle_files[mol_name] = pickle_files
        
        # Test the export
        test_results = test_exported_pickle_files(pickle_files, mol_name)
    
    # Create master summary
    create_master_export_summary(all_pickle_files, output_base_dir)
    
    return all_pickle_files

def create_master_export_summary(all_pickle_files, output_base_dir):
    """Create a master summary of all pickle exports"""
    
    summary_file = Path(output_base_dir) / "MASTER_PICKLE_EXPORT_SUMMARY.txt"
    
    with open(summary_file, 'w') as f:
        f.write("MASTER PICKLE EXPORT SUMMARY\n")
        f.write("=" * 50 + "\n\n")
        
        f.write(f"Export completed: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"Data source: Graph data only (no original molecule references)\n")
        f.write(f"Exported {len(all_pickle_files)} molecule graphs to pickle files.\n\n")
        
        total_files = 0
        total_molecules = 0
        
        for mol_name, pickle_files in all_pickle_files.items():
            f.write(f"{mol_name.upper()}:\n")
            f.write("-" * len(mol_name) + "\n")
            
            mol_total = 0
            for iteration in sorted(pickle_files.keys()):
                file_path = pickle_files[iteration]
                filename = Path(file_path).name
                
                # Count molecules
                try:
                    with open(file_path, 'rb') as pf:
                        molecules = pickle.load(pf)
                        molecule_count = len(molecules) if isinstance(molecules, list) else 1
                except:
                    molecule_count = 0
                
                mol_total += molecule_count
                total_files += 1
                
                if iteration == 0:
                    f.write(f"  Root: {molecule_count} molecules\n")
                else:
                    f.write(f"  Iteration {iteration}: {molecule_count} molecules\n")
            
            f.write(f"  Subtotal: {mol_total} molecules\n")
            f.write(f"  Directory: {Path(pickle_files[0]).parent}\n\n")
            
            total_molecules += mol_total
        
        f.write(f"OVERALL STATISTICS:\n")
        f.write(f"  Total pickle files: {total_files}\n")
        f.write(f"  Total molecules: {total_molecules}\n")
        f.write(f"  Molecules processed: {len(all_pickle_files)}\n")
        f.write(f"  Iteration levels: 0-3\n\n")
        
        f.write("DATA DERIVATION:\n")
        f.write("  • SMILES, pathway info: From graph nodes\n")
        f.write("  • Ea, deltaE: From graph edges (optimal parent connections)\n")
        f.write("  • RDKit molecules: Created from SMILES strings\n")
        f.write("  • Parent relationships: From graph node attributes\n\n")
        
        f.write("ENHANCED MOLECULE FEATURES:\n")
        f.write("  • Complete molecular data derived from graph\n")
        f.write("  • Energetic data from edge connections\n")
        f.write("  • Pathway analysis information\n")
        f.write("  • Iteration levels (relative to root molecules)\n")
        f.write("  • Multiple pathway tracking\n")
        f.write("  • RDKit compatibility for chemical calculations\n")
    
    print(f"📋 Master export summary saved to: {summary_file}")

# Example usage function
def example_usage():
    """Example of how to use the export functions"""
    
    # Example: Export a single graph
    # pickle_files = export_graph_to_iteration_pickles(
    #     nx_graph=my_graph,
    #     output_dir="./output",
    #     mol_name="pentane"
    # )
    
    # Example: Export multiple graphs
    # all_pickle_files = export_multiple_graphs_to_pickles(
    #     graphs_dict={"pentane": pentane_graph, "hexane": hexane_graph},
    #     output_base_dir="./output"
    # )
    
    # Example: Load and use exported data
    # with open('pentane_iteration_0_root.pickle', 'rb') as f:
    #     root_molecules = pickle.load(f)
    # 
    # for mol in root_molecules:
    #     print(f"SMILES: {mol.smile}")
    #     print(f"Formula: {mol.molFormula}")
    #     print(f"Ea: {mol.Ea} kcal/mol")
    #     if mol.molecule:
    #         from rdkit import Chem
    #         mw = Chem.Descriptors.MolWt(mol.molecule)
    #         print(f"Molecular weight: {mw:.2f}")
    
    pass

if __name__ == "__main__":
    print("ExportGraphasPickle.py - Export NetworkX graphs to iteration-based pickle files")
    print("This module derives all data from graph nodes and edges - no original molecule references needed.")