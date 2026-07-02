#!/usr/bin/env python3
"""
Find connected molecule outputs for all species matching an empirical formula.

This script accepts an empirical formula (e.g. C5H12) and finds all nodes in the
graph whose `molFormula` (node attribute) has that base formula. The node's
`molFormula` may have a disambiguation suffix like `_2` (e.g. `C5H12_2`) which
will be ignored during matching.

For each matching node the script calls the existing `find_connected_molecules`
function (from `findConnectedMolecules.py`) using the node SMILES as the target
and prints/saves the same output for each match.

USAGE:
    1. Edit the CONFIGURATION section below with your graph file path and target formula
    2. Run: python find_by_empirical_formula.py
"""
from pathlib import Path
import sys

# Ensure the analysis scripts directory is importable
SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from findConnectedMolecules import find_connected_molecules
import networkx as nx

# ============================================================================
# CONFIGURATION - EDIT THESE PARAMETERS
# ============================================================================

# Path to your graph file (.graphml or .gexf)
GRAPH_FILE = "/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/iso-n-pentane/Cl-graph/Results/combined_20260129_142631/reaction_network_combined.graphml"

# Empirical formula to search for (without underscore suffix)
# Examples: "C5H12", "C5H10O", "C4H8O2"
EMPIRICAL_FORMULA = "C5H6O3"

# Connection depth to explore (1 = immediate neighbors, 2 = neighbors of neighbors, etc.)
DEPTH = 2

# Output directory for visualizations and summaries (None = no files saved, just print to console)
OUTPUT_DIR = "/Users/paras/Desktop/Atmospheric Project/Repository/Analysis/Collab/Connected_mol/unseen_species"  # or e.g., "./results" or "/path/to/output"

# ============================================================================
# END CONFIGURATION
# ============================================================================


def normalize_empirical(formula: str) -> str:
    """Normalize user input and node formulas for comparison.

    Removes whitespace and converts to a consistent capitalization. Assumes
    formulas are like 'C5H12' or 'C5H12O'. Node molFormula may have a suffix
    like '_2' which is removed before comparison.
    """
    if formula is None:
        return ''
    return ''.join(str(formula).split()).strip()


def find_nodes_by_empirical(graph_path: Path, empirical: str):
    """Return list of node SMILES in graph whose molFormula base matches empirical."""
    if graph_path.suffix == '.graphml':
        G = nx.read_graphml(str(graph_path))
    elif graph_path.suffix == '.gexf':
        G = nx.read_gexf(str(graph_path))
    else:
        raise ValueError('Graph must be .graphml or .gexf')

    matches = []
    for node, attrs in G.nodes(data=True):
        molFormula = attrs.get('molFormula', '')
        if not molFormula:
            continue
        base = molFormula.split('_')[0]
        if normalize_empirical(base) == normalize_empirical(empirical):
            matches.append(node)
    return matches


def main():
    """Main execution function using configuration variables."""
    
    print(f"\n{'='*80}")
    print("FINDING CONNECTED MOLECULES BY EMPIRICAL FORMULA")
    print('='*80)
    
    # Validate configuration
    graph_path = Path(GRAPH_FILE)
    if not graph_path.exists():
        print(f'❌ Error: Graph file not found: {graph_path}')
        print("Please update GRAPH_FILE in the CONFIGURATION section.")
        return

    empirical = normalize_empirical(EMPIRICAL_FORMULA)
    print(f"\n📋 Configuration:")
    print(f"  Graph file: {graph_path.name}")
    print(f"  Empirical formula: {empirical}")
    print(f"  Connection depth: {DEPTH}")
    print(f"  Output directory: {OUTPUT_DIR if OUTPUT_DIR else 'None (console only)'}")
    
    print(f"\n🔍 Searching for nodes with empirical formula: {empirical}")

    # Find matching nodes
    matches = find_nodes_by_empirical(graph_path, empirical)

    if not matches:
        print(f'\n❌ No matching nodes found for formula {empirical}')
        print("\nTip: Check if the formula format matches what's in your graph.")
        print("     Common formats: C5H12, C5H10O, C4H8O2")
        return

    print(f'\n✅ Found {len(matches)} matching node(s).\n')

    # For each node, call find_connected_molecules with target_smile set to the node
    for i, node in enumerate(matches, 1):
        print('\n' + '='*80)
        print(f'[{i}/{len(matches)}] Processing target node: {node[:60]}...')
        print('='*80)
        try:
            result = find_connected_molecules(
                str(graph_path), 
                target_smile=node, 
                depth=DEPTH, 
                output_dir=OUTPUT_DIR
            )
            
            # Save a summary file per node if output directory is specified
            if OUTPUT_DIR and result:
                outdir = Path(OUTPUT_DIR)
                outdir.mkdir(parents=True, exist_ok=True)
                
                # Create safe filename from node SMILES
                safe_name = node[:40].replace('/', '_').replace('\\', '_').replace(':', '_')
                summary_file = outdir / f"connected_summary_{safe_name}.txt"
                
                with open(summary_file, 'w') as fh:
                    fh.write(f"Empirical Formula Search Results\n")
                    fh.write(f"{'='*60}\n\n")
                    fh.write(f"Search Formula: {empirical}\n")
                    fh.write(f"Target Node: {node}\n")
                    fh.write(f"Formula: {result.get('target', {}).get('formula')}\n")
                    fh.write(f"Iteration: {result.get('target', {}).get('iteration')}\n\n")
                    
                    preds = result.get('connections', {}).get('predecessors', [])
                    succs = result.get('connections', {}).get('successors', [])
                    
                    fh.write(f"Predecessors: {len(preds)}\n")
                    fh.write(f"{'-'*60}\n")
                    for pr in preds:
                        fh.write(f"  SMILES: {pr.get('smile')}\n")
                        fh.write(f"  Formula: {pr.get('formula')}\n")
                        fh.write(f"  Iteration: {pr.get('iteration')}\n")
                        fh.write(f"  Ea: {pr.get('Ea')}\n")
                        fh.write(f"  ΔE: {pr.get('deltaE')}\n\n")
                    
                    fh.write(f"\nSuccessors: {len(succs)}\n")
                    fh.write(f"{'-'*60}\n")
                    for su in succs:
                        fh.write(f"  SMILES: {su.get('smile')}\n")
                        fh.write(f"  Formula: {su.get('formula')}\n")
                        fh.write(f"  Iteration: {su.get('iteration')}\n")
                        fh.write(f"  Ea: {su.get('Ea')}\n")
                        fh.write(f"  ΔE: {su.get('deltaE')}\n\n")
                
                print(f'  ✅ Saved summary to {summary_file}')
                
        except Exception as e:
            print(f'  ❌ Error processing node {node}: {e}')
            import traceback
            traceback.print_exc()
    
    print(f"\n{'='*80}")
    print("✅ ANALYSIS COMPLETE!")
    print('='*80)
    if OUTPUT_DIR:
        print(f"📁 Results saved to: {OUTPUT_DIR}")
    print()

if __name__ == '__main__':
    main()
