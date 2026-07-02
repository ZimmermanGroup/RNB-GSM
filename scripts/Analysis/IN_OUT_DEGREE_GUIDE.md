# In-Degree and Out-Degree Analysis

## Overview

In addition to degree centrality analysis, the visualization module now includes **in-degree** and **out-degree** analysis for directed reaction networks.

## What They Measure

### In-Degree
- **Definition**: Number of incoming edges (reactions that produce this molecule)
- **Interpretation**: How many different pathways lead to this molecule
- **High in-degree means**: This molecule is a product of many different reactions
- **Useful for**: Identifying molecules that are common products or intermediate products

### Out-Degree  
- **Definition**: Number of outgoing edges (reactions where this molecule is a reactant)
- **Interpretation**: How many different products this molecule can create
- **High out-degree means**: This molecule is very reactive and forms many products
- **Useful for**: Identifying highly reactive molecules or branching points in the network

### Degree Centrality (for comparison)
- **Definition**: Normalized total connections (in + out) / (total nodes - 1)
- **Interpretation**: Overall connectivity in the network
- **High centrality means**: Important hub molecule in the network

## Automatic Generation

When you run the graph extraction pipeline, **all three analyses** are now automatically generated:

```python
from GraphMain import main

main(
    base_path="/path/to/analysis",
    root_molecules=[...],
    extract_from_combined=True
)
# ✅ Automatically creates:
#    - Degree centrality graphs
#    - In-degree graphs  
#    - Out-degree graphs
#    - Comparison graphs for each (if multiple molecules)
```

## Output Files

For each extracted graph, you'll get:

### Individual Graphs
```
Results/
└── isopentane_extracted_20251109/
    ├── degree_centrality_connections_isopentane_extracted.png
    ├── degree_centrality_connections_isopentane_extracted.svg
    ├── degree_centrality_connections_isopentane_extracted.csv
    ├── in_degree_isopentane_extracted.png               ← NEW
    ├── in_degree_isopentane_extracted.svg               ← NEW
    ├── in_degree_isopentane_extracted.csv               ← NEW
    ├── out_degree_isopentane_extracted.png              ← NEW
    ├── out_degree_isopentane_extracted.svg              ← NEW
    ├── out_degree_isopentane_extracted.csv              ← NEW
    └── transparent_molecules/
        ├── rank1_C5H12_isopentane_extracted.svg
        ├── rank1_C5H12_isopentane_extracted_in_degree.svg   ← NEW
        ├── rank1_C5H12_isopentane_extracted_out_degree.svg  ← NEW
        └── ...
```

### Comparison Graphs (if multiple molecules)
```
Results/
└── comparison_20251109/
    ├── degree_centrality_comparison_top5.png
    ├── degree_centrality_comparison_top5.svg
    ├── degree_centrality_comparison_top5.csv
    ├── in_degree_comparison_top5.png           ← NEW
    ├── in_degree_comparison_top5.svg           ← NEW
    ├── in_degree_comparison_top5.csv           ← NEW
    ├── out_degree_comparison_top5.png          ← NEW
    ├── out_degree_comparison_top5.svg          ← NEW
    └── out_degree_comparison_top5.csv          ← NEW
```

## Manual Usage

### Generate All Three Analyses

```python
from Graph_analysis_Viz import (
    create_degree_centrality_connections_bar_graph,
    create_in_degree_bar_graph,
    create_out_degree_bar_graph
)
import networkx as nx
from pathlib import Path

G = nx.read_graphml("your_graph.graphml")
output_dir = Path("output/")

# Degree centrality
create_degree_centrality_connections_bar_graph(G, output_dir, "my_graph", top_n=5)

# In-degree
create_in_degree_bar_graph(G, output_dir, "my_graph", top_n=5)

# Out-degree
create_out_degree_bar_graph(G, output_dir, "my_graph", top_n=5)
```

### Generate Comparison Graphs

```python
from Graph_analysis_Viz import (
    create_combined_degree_centrality_comparison,
    create_in_degree_comparison,
    create_out_degree_comparison
)

# Assume you have data from multiple graphs
graphs_data = {
    'isopentane': {
        'degree_centrality': degree_data_iso,
        'in_degree': in_degree_data_iso,
        'out_degree': out_degree_data_iso
    },
    'n-Pentane': {
        'degree_centrality': degree_data_npent,
        'in_degree': in_degree_data_npent,
        'out_degree': out_degree_data_npent
    }
}

# Create comparisons
comparison_dir = Path("comparison/")

create_combined_degree_centrality_comparison(
    {k: v['degree_centrality'] for k, v in graphs_data.items()},
    comparison_dir, top_n=5
)

create_in_degree_comparison(
    {k: v['in_degree'] for k, v in graphs_data.items()},
    comparison_dir, top_n=5
)

create_out_degree_comparison(
    {k: v['out_degree'] for k, v in graphs_data.items()},
    comparison_dir, top_n=5
)
```

## Using the Test Script

The test script now supports all three analyses. Edit the configuration:

```python
# In test_centrality_connections_bar.py

# Enable/disable specific analyses
ANALYZE_DEGREE_CENTRALITY = True
ANALYZE_IN_DEGREE = True
ANALYZE_OUT_DEGREE = True

# Set your graph file(s)
SINGLE_GRAPH_FILE = "Results/my_graph.graphml"

# Run the script
# python test_centrality_connections_bar.py
```

You can selectively enable/disable analyses:

```python
# Only in-degree and out-degree (skip degree centrality)
ANALYZE_DEGREE_CENTRALITY = False
ANALYZE_IN_DEGREE = True
ANALYZE_OUT_DEGREE = True
```

## Graph Styling

Each analysis type has a distinct color scheme:

- **Degree Centrality**: Steel Blue (same as before)
- **In-Degree**: Coral (warm orange-red)
- **Out-Degree**: Medium Sea Green (cool green)

This makes it easy to distinguish the different analyses at a glance.

## CSV Data Format

### In-Degree CSV
```csv
smile,formula,in_degree,out_degree,total_degree,iteration,graph_name
CCCC(C)C,C5H12,25,8,33,0,isopentane_extracted
CC(C)CCO,C5H12O,18,12,30,1,isopentane_extracted
```

### Out-Degree CSV
```csv
smile,formula,in_degree,out_degree,total_degree,iteration,graph_name
CCCC(C)C,C5H12,25,35,60,0,isopentane_extracted
CC(C)CC=O,C5H10O,15,28,43,1,isopentane_extracted
```

## Interpretation Guide

### High In-Degree Molecules
- **Convergent products**: Many pathways lead here
- **Stable intermediates**: Formed from multiple precursors
- **Common end products**: Multiple routes to formation
- **Example**: If formaldehyde has high in-degree, it's produced by many different oxidation pathways

### High Out-Degree Molecules
- **Highly reactive**: Forms many products
- **Branching points**: Network diverges from here
- **Radical precursors**: Often initiate multiple reaction chains
- **Example**: If a peroxy radical has high out-degree, it participates in many different reactions

### High Degree Centrality (but balanced in/out)
- **Central intermediates**: Important in both directions
- **Network hubs**: Connect many parts of the network
- **Key species**: Removing them would fragment the network
- **Example**: If an aldehyde has high centrality with balanced in/out, it's both produced and consumed frequently

### High In-Degree, Low Out-Degree
- **Terminal products**: Pathways converge but don't proceed further
- **Stable end products**: Not very reactive
- **Sinks**: Remove molecules from the reactive pool
- **Example**: CO2 or H2O in complete oxidation

### Low In-Degree, High Out-Degree
- **Reactive precursors**: Start many reactions but aren't produced much
- **Root molecules**: Often your initial reactants
- **Initiators**: Begin reaction cascades
- **Example**: Your starting VOC (isopentane, n-pentane, etc.)

## Function Reference

### create_in_degree_bar_graph(G, output_dir, graph_name, top_n=5)
Creates bar graph of top molecules by in-degree.

**Returns**: List of dictionaries with molecule data

**Output files**:
- `in_degree_{graph_name}.png` - Bar graph (300 DPI)
- `in_degree_{graph_name}.svg` - Vector version
- `in_degree_{graph_name}.csv` - Raw data
- `transparent_molecules/rank{N}_{formula}_{graph_name}_in_degree.svg` - Molecule images

### create_out_degree_bar_graph(G, output_dir, graph_name, top_n=5)
Creates bar graph of top molecules by out-degree.

**Returns**: List of dictionaries with molecule data

**Output files**:
- `out_degree_{graph_name}.png` - Bar graph (300 DPI)
- `out_degree_{graph_name}.svg` - Vector version
- `out_degree_{graph_name}.csv` - Raw data
- `transparent_molecules/rank{N}_{formula}_{graph_name}_out_degree.svg` - Molecule images

### create_in_degree_comparison(graphs_data, output_dir, top_n=5)
Creates side-by-side comparison of in-degree across multiple networks.

**Output files**:
- `in_degree_comparison_top{n}.png`
- `in_degree_comparison_top{n}.svg`
- `in_degree_comparison_top{n}.csv`

### create_out_degree_comparison(graphs_data, output_dir, top_n=5)
Creates side-by-side comparison of out-degree across multiple networks.

**Output files**:
- `out_degree_comparison_top{n}.png`
- `out_degree_comparison_top{n}.svg`
- `out_degree_comparison_top{n}.csv`

## Tips for Analysis

1. **Compare all three metrics** - They tell different parts of the story
2. **Look for imbalances** - High in but low out (or vice versa) reveals network structure
3. **Check iteration numbers** - Combine degree analysis with iteration to see reaction progression
4. **Use CSV data** - Export to Excel/Python for custom analysis and correlations
5. **Molecular structures** - SVG images help identify chemical patterns in high-degree molecules

## Example Analysis Workflow

1. **Run automatic generation** via GraphMain.py
2. **Check degree centrality** - Find the most connected molecules
3. **Check in-degree** - Which molecules are common products?
4. **Check out-degree** - Which molecules are highly reactive?
5. **Compare metrics** - Do the same molecules rank high in all three?
6. **Look at structures** - What chemical features correlate with high degrees?
7. **Export CSV** - Perform statistical analysis or machine learning

## Troubleshooting

### "No in-degree data found"
The graph needs to be a directed graph (DiGraph). Check that your graph was created properly with directed edges.

### Different molecules in different rankings
This is expected! A molecule can have high in-degree but low out-degree (stable product) or vice versa (reactive intermediate).

### Missing comparison graphs
Comparison graphs are only created if you have 2+ networks. Make sure you're extracting multiple individual graphs.

## Next Steps

- Analyze correlation between in-degree and molecular mass
- Identify structural features of high out-degree molecules
- Track how degrees change across iterations
- Compare degree distributions between different VOCs
- Use degrees to guide targeted mechanistic studies
