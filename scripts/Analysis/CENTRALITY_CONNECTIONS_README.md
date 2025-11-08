# Degree Centrality Connections Bar Graphs

## Overview

This feature generates bar graphs showing the **top molecules by degree centrality** with their **actual number of connections** in the reaction network. It creates both individual graphs for each extracted network and a combined comparison graph.

## What It Shows

### Individual Bar Graphs
- **X-axis**: Molecular formulas of the top N molecules (ranked by degree centrality)
- **Y-axis**: Total number of connections (calculated as: `degree_centrality × (N-1)`)
- **Data**: Shows in-degree and out-degree breakdown

### Combined Comparison Graph
- **X-axis**: Rank position (#1, #2, #3, etc.)
- **Y-axis**: Total number of connections
- **Grouped bars**: Side-by-side comparison of different extracted networks
- **Color-coded**: Different colors for each network

## Formula

The actual number of connections is calculated from degree centrality as:

```
actual_connections = degree_centrality × (total_nodes - 1)
```

Where:
- `degree_centrality` = normalized centrality value from NetworkX
- `total_nodes` = total number of molecules in the network
- `-1` accounts for the fact that a node cannot connect to itself

For **directed graphs** (reaction networks):
- Total connections = in-degree + out-degree
- In-degree = number of predecessor molecules (reactants)
- Out-degree = number of successor molecules (products)

## Output Files

### Individual Graphs
For each extracted network, three files are created:

1. **PNG**: `degree_centrality_connections_<name>.png` (300 DPI)
2. **SVG**: `degree_centrality_connections_<name>.svg` (vector graphics)
3. **CSV**: `degree_centrality_connections_<name>.csv` (raw data)

CSV contains:
- `smile`: SMILES string
- `formula`: Molecular formula
- `centrality`: Degree centrality value
- `actual_connections`: Calculated total connections
- `in_degree`: Number of incoming edges (predecessors)
- `out_degree`: Number of outgoing edges (successors)
- `iteration`: Iteration number
- `graph_name`: Source graph name

### Comparison Graph
In the `comparison_<timestamp>` directory:

1. **PNG**: `degree_centrality_comparison_top5.png`
2. **SVG**: `degree_centrality_comparison_top5.svg`
3. **CSV**: `degree_centrality_comparison_top5.csv`

Comparison CSV contains all data from both networks with a `graph` column to identify the source.

## Usage

### 1. Automatic Generation (Main Pipeline)

The bar graphs are **automatically generated** when running the graph extraction pipeline:

```python
from GraphMain import main

main(
    base_path="/path/to/data",
    root_molecules=[
        {"name": "n-Pentane", ...},
        {"name": "isopentane", ...}
    ],
    extract_from_combined=True
)
```

**Output locations:**
- Individual graphs: `Results/<molecule>_extracted_<timestamp>/`
- Comparison graph: `Results/comparison_<timestamp>/`

### 2. Standalone Testing (Existing Graphs)

Use the test script to generate graphs from existing `.graphml` or `.gexf` files:

```bash
cd /Users/paras/Desktop/Atmospheric\ Project/Repository/Atmospheric-Reactions/scripts/Analysis

# Single graph
python test_centrality_connections_bar.py path/to/graph.graphml

# Multiple graphs with comparison
python test_centrality_connections_bar.py \
  Results/n-Pentane_extracted_20251102_173946/reaction_network_n-Pentane_extracted.graphml \
  Results/isopentane_extracted_20251102_173946/reaction_network_isopentane_extracted.graphml \
  --output comparison_output --top 5
```

**Arguments:**
- Graph files: One or more `.graphml` or `.gexf` files
- `--output <dir>`: Output directory (default: same as graph file)
- `--top <N>`: Number of top molecules to display (default: 5)

### 3. Programmatic Usage

```python
import networkx as nx
from pathlib import Path
from GraphAnalysis import (
    create_degree_centrality_connections_bar_graph,
    create_combined_degree_centrality_comparison
)

# Load graphs
G1 = nx.read_graphml("pentane_graph.graphml")
G2 = nx.read_graphml("isopentane_graph.graphml")

output_dir = Path("output")

# Create individual graphs
data1 = create_degree_centrality_connections_bar_graph(G1, output_dir, "n-Pentane", top_n=5)
data2 = create_degree_centrality_connections_bar_graph(G2, output_dir, "isopentane", top_n=5)

# Create comparison graph
comparison_data = {
    "n-Pentane": data1,
    "isopentane": data2
}
create_combined_degree_centrality_comparison(comparison_data, output_dir, top_n=5)
```

## Example Output

### Console Output

```
Creating degree centrality connections bar graph for n-Pentane_extracted (top 5)...
  C4H6O2: 45.2 total connections (in: 23, out: 22), centrality=0.0912
  C4H4O3_2: 38.7 total connections (in: 20, out: 18), centrality=0.0781
  C5H10O2: 32.1 total connections (in: 18, out: 14), centrality=0.0648
  C3H6O2: 28.5 total connections (in: 15, out: 13), centrality=0.0575
  C4H8O2: 24.8 total connections (in: 13, out: 11), centrality=0.0500

Saved bar graph to Results/n-Pentane_extracted_20251102_173946/degree_centrality_connections_n-Pentane_extracted.png
```

### Comparison Summary

```
=== Comparison Summary ===

n-Pentane:
  #1: C4H6O2 - 45.2 connections
  #2: C4H4O3_2 - 38.7 connections
  #3: C5H10O2 - 32.1 connections
  #4: C3H6O2 - 28.5 connections
  #5: C4H8O2 - 24.8 connections

isopentane:
  #1: C4H8O2 - 52.1 connections
  #2: C5H10O2 - 41.3 connections
  #3: C4H6O2 - 35.8 connections
  #4: C3H6O2_2 - 29.4 connections
  #5: C4H4O3 - 23.7 connections
```

## Interpretation

### High Connection Count
Molecules with many connections are:
- **Central hubs** in the reaction network
- **Highly reactive** species with multiple formation/consumption routes
- **Key intermediates** that connect different reaction pathways
- **Kinetically accessible** through many low-barrier routes

### Low Connection Count
Molecules with fewer connections may be:
- **Terminal products** (many incoming, few outgoing)
- **Starting materials** (few incoming, many outgoing)
- **Specialized intermediates** in specific pathways
- **High-barrier species** with limited accessibility

### Comparison Insights

Comparing networks reveals:
- **Common central molecules**: Appear in top ranks for both networks
- **Unique hubs**: Molecules central to one network but not the other
- **Reaction diversity**: Different connection patterns indicate different reaction mechanisms
- **Network complexity**: Higher connection counts suggest more complex reaction networks

## Graph Requirements

The input graph must have:
- **Node attribute**: `degree_centrality` (calculated during graph formation)
- **Node attribute**: `molFormula` (molecular formula for labeling)
- **Node attribute**: `iteration` (optional, for additional info)
- **Directed edges**: For calculating in-degree and out-degree

## Technical Details

### Functions

**`create_degree_centrality_connections_bar_graph(G, output_dir, graph_name, top_n=5)`**
- Creates individual bar graph for one network
- Returns molecule data for comparison
- Saves PNG, SVG, and CSV files

**`create_combined_degree_centrality_comparison(graphs_data, output_dir, top_n=5)`**
- Creates side-by-side comparison of multiple networks
- Takes dictionary: `{graph_name: molecule_data_list}`
- Generates grouped bar chart with color-coding

### Dependencies

```python
import matplotlib.pyplot as plt
import matplotlib
import networkx as nx
import pandas as pd
```

## Customization

### Change Number of Molecules

In `GraphFormation.py`:
```python
# Change from top_n=5 to top_n=10
molecule_data = create_degree_centrality_connections_bar_graph(
    graph, mol_dir, f"{mol_name}_extracted", top_n=10
)
```

### Modify Appearance

Edit function in `GraphAnalysis.py`:
```python
# Change colors
bars = ax.bar(..., color='steelblue', alpha=0.8)

# Change figure size
fig, ax = plt.subplots(figsize=(14, 10))

# Change DPI
plt.savefig(output_file, dpi=600, bbox_inches='tight')
```

## Troubleshooting

**No degree_centrality data found**
- Ensure centrality was calculated during graph formation
- Check: `'degree_centrality' in G.nodes[some_node]`
- Re-run graph extraction to recalculate metrics

**Module not found: matplotlib**
- Install: `conda install matplotlib` or `pip install matplotlib`
- Use correct conda environment

**Comparison graph not created**
- Need at least 2 extracted graphs
- Ensure `extract_from_combined=True` in main pipeline
- Check that both graphs have valid molecule_data

**Bars show zero connections**
- Graph may be disconnected
- Check `len(G.edges())` > 0
- Verify graph is directed: `G.is_directed()`

## Related Functions

- `save_centrality_visualizations()`: Creates molecular structure images
- `analyze_cross_metric_centrality()`: Compares different centrality metrics
- `analyze_persistent_centrality()`: Tracks centrality across iterations
- `create_combined_degree_centrality_comparison()`: Multi-network comparison

## File Locations

**Source code:**
- `GraphAnalysis.py`: Core functions (lines ~290-500)
- `GraphFormation.py`: Integration into pipeline
- `test_centrality_connections_bar.py`: Standalone test script

**Example outputs:**
```
Results/
├── n-Pentane_extracted_20251102_173946/
│   ├── degree_centrality_connections_n-Pentane_extracted.png
│   ├── degree_centrality_connections_n-Pentane_extracted.svg
│   └── degree_centrality_connections_n-Pentane_extracted.csv
├── isopentane_extracted_20251102_173946/
│   ├── degree_centrality_connections_isopentane_extracted.png
│   ├── degree_centrality_connections_isopentane_extracted.svg
│   └── degree_centrality_connections_isopentane_extracted.csv
└── comparison_20251102_173946/
    ├── degree_centrality_comparison_top5.png
    ├── degree_centrality_comparison_top5.svg
    └── degree_centrality_comparison_top5.csv
```
