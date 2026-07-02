# Graph Visualization Module

## Overview

The graph visualization functionality has been separated into its own dedicated module for better code organization and maintainability.

## File Structure

### GraphVisualization.py
**New dedicated visualization module** containing all bar graph generation functions:

- `create_degree_centrality_connections_bar_graph()` - Creates individual bar graphs for single networks
- `generate_transparent_molecule_images()` - Generates transparent SVG images of molecular structures
- `create_combined_degree_centrality_comparison()` - Creates comparison bar graphs across multiple networks

### GraphAnalysis.py
**Main analysis module** (visualization functions removed):
- Contains centrality analysis functions
- Persistent centrality analysis
- Common elements analysis
- No longer contains bar graph generation code (moved to GraphVisualization.py)

### GraphFormation.py
**Graph formation and extraction module** (updated imports):
- Updated to import visualization functions from `GraphVisualization` instead of `GraphAnalysis`
- Calls visualization functions during graph extraction process
- No changes to functionality, only import source

### test_centrality_connections_bar.py
**Standalone testing script** (updated imports):
- Updated to import from `GraphVisualization`
- Can be used to generate graphs from existing graph files
- Supports both individual and comparison graphs

## Usage

### Automatic Generation (Default)

When you run the graph extraction pipeline, bar graphs are automatically generated:

```python
from GraphFormation import extract_individual_graphs_from_combined

# Graphs are automatically generated during extraction
extract_individual_graphs_from_combined(combined_graph, root_molecules, graphs_dir, timestamp)
```

### Manual Generation

You can also generate graphs manually using the new module:

```python
from GraphVisualization import create_degree_centrality_connections_bar_graph, create_combined_degree_centrality_comparison
import networkx as nx
from pathlib import Path

# Load your graph
G = nx.read_graphml("path/to/graph.graphml")

# Create individual bar graph
molecule_data = create_degree_centrality_connections_bar_graph(
    G, 
    Path("output/directory"), 
    "my_graph_name", 
    top_n=5
)

# Create comparison graph (if you have multiple graphs)
graphs_data = {
    'graph1': molecule_data1,
    'graph2': molecule_data2
}
create_combined_degree_centrality_comparison(
    graphs_data, 
    Path("output/directory"), 
    top_n=5
)
```

### Using the Test Script

```bash
# Single graph
python test_centrality_connections_bar.py path/to/graph.graphml

# Multiple graphs (creates comparison)
python test_centrality_connections_bar.py graph1.graphml graph2.graphml --output results/ --top 10
```

## Benefits of Separation

1. **Modularity**: Visualization code is now isolated from analysis logic
2. **Maintainability**: Easier to find and modify visualization-specific code
3. **Reusability**: Visualization functions can be imported and used independently
4. **Clarity**: GraphAnalysis.py is now focused purely on analysis, not plotting
5. **Testing**: Easier to test visualization functions in isolation

## Import Changes

### Before
```python
from GraphAnalysis import create_degree_centrality_connections_bar_graph, create_combined_degree_centrality_comparison
```

### After
```python
from GraphVisualization import create_degree_centrality_connections_bar_graph, create_combined_degree_centrality_comparison
```

## Function Reference

### create_degree_centrality_connections_bar_graph(G, output_dir, graph_name, top_n=5)

Creates a bar graph showing top molecules by degree centrality with their actual number of connections.

**Parameters:**
- `G` (nx.Graph): NetworkX graph with degree_centrality node attributes
- `output_dir` (Path): Directory to save output files
- `graph_name` (str): Name for labeling the graph
- `top_n` (int): Number of top molecules to display (default: 5)

**Returns:**
- `list[dict]`: Molecule data for use in comparison graphs

**Outputs:**
- `degree_centrality_connections_{graph_name}.png` - Bar graph (300 DPI)
- `degree_centrality_connections_{graph_name}.svg` - Vector version
- `degree_centrality_connections_{graph_name}.csv` - Raw data
- `transparent_molecules/rank{N}_{formula}_{graph_name}.svg` - Transparent molecule images

### generate_transparent_molecule_images(molecule_data, output_dir, graph_name)

Generates transparent SVG images for molecular structures.

**Parameters:**
- `molecule_data` (list[dict]): List of molecule dictionaries with 'smile' and 'formula'
- `output_dir` (Path): Output directory
- `graph_name` (str): Graph name for file naming

**Outputs:**
- SVG files in `transparent_molecules/` subdirectory

### create_combined_degree_centrality_comparison(graphs_data, output_dir, top_n=5)

Creates a side-by-side comparison bar graph of multiple networks.

**Parameters:**
- `graphs_data` (dict): Dictionary mapping graph names to molecule data lists
- `output_dir` (Path): Directory to save output files
- `top_n` (int): Number of top molecules per graph (default: 5)

**Returns:**
- `Path`: Path to the generated comparison graph

**Outputs:**
- `degree_centrality_comparison_top{n}.png` - Comparison graph (300 DPI)
- `degree_centrality_comparison_top{n}.svg` - Vector version
- `degree_centrality_comparison_top{n}.csv` - Combined data

## Dependencies

The GraphVisualization module requires:
- `networkx` - Graph data structures
- `matplotlib` - Plotting library
- `pandas` - Data export
- `rdkit` - Molecular structure rendering
- `pathlib` - Path handling

## Notes

- All bar graphs use the formula: `actual_connections = degree_centrality × (total_nodes - 1)`
- X-axis shows ranks (1, 2, 3, 4, 5) without # symbols
- Individual graphs: Y-axis labeled "Total Number of Connections"
- Comparison graphs: Y-axis labeled "Total VOC Connections"
- Transparent molecule images are generated in SVG format for true transparency
- All graphs are saved in both PNG (raster, 300 DPI) and SVG (vector) formats

## Migration Guide

If you have existing scripts that import visualization functions from `GraphAnalysis`, simply update the import:

```python
# Old import
from GraphAnalysis import create_degree_centrality_connections_bar_graph

# New import  
from GraphVisualization import create_degree_centrality_connections_bar_graph
```

All function signatures and behaviors remain unchanged.
