# Graph Visualization Guide

## Overview

After forming your reaction network graphs, you have multiple options to visualize the analysis. This guide covers all available visualization methods.

---

## Method 1: Automatic Visualization (Recommended - Already Built-in)

### When graphs are created, visualizations are automatically generated!

When you run the graph formation pipeline (via `GraphMain.py`), visualizations are **automatically created** for each extracted graph.

#### What Gets Generated Automatically:

1. **Centrality Visualizations** (PNG images):
   - Degree centrality ranking
   - Betweenness centrality ranking
   - Closeness centrality ranking
   - Eigenvector centrality ranking
   - PageRank ranking
   - Location: `{molecule}_extracted_{timestamp}/central_molecules_{molecule}_extracted/`

2. **Degree Centrality Bar Graphs** (NEW):
   - Individual bar graphs showing top 5 molecules by degree centrality
   - Comparison bar graphs (if multiple molecules)
   - Transparent SVG molecule images
   - Location: `{molecule}_extracted_{timestamp}/`

3. **Laplacian Matrix** (CSV):
   - Graph Laplacian matrix for spectral analysis
   - Location: `{molecule}_extracted_{timestamp}/`

4. **Cross-Metric Analysis** (CSV):
   - Molecules appearing in multiple centrality metrics
   - Location: `{molecule}_extracted_{timestamp}/cross_metric_{molecule}_extracted/`

#### Usage Example:

```python
from GraphMain import main

# Just run the main function - visualizations are automatic!
main(
    base_path="/path/to/your/analysis",
    root_molecules=[
        {'name': 'isopentane', 'pickle_path': 'path/to/pickle1.pickle'},
        {'name': 'n-Pentane', 'pickle_path': 'path/to/pickle2.pickle'}
    ],
    extract_from_combined=True,  # This triggers visualization
    ea_cutoff=50.0,
    mass_cutoff=200.0
)
```

#### Output Structure:
```
Results/
├── combined_{timestamp}/
│   ├── reaction_network_combined.graphml
│   ├── degree_centrality_comparison_top5.png  ← Comparison graph
│   └── degree_centrality_comparison_top5.svg
├── isopentane_extracted_{timestamp}/
│   ├── reaction_network_isopentane_extracted.graphml
│   ├── degree_centrality_connections_isopentane_extracted.png  ← Individual graph
│   ├── degree_centrality_connections_isopentane_extracted.svg
│   ├── degree_centrality_connections_isopentane_extracted.csv
│   ├── transparent_molecules/
│   │   ├── rank1_C5H12_isopentane_extracted.svg
│   │   ├── rank2_C5H10O_isopentane_extracted.svg
│   │   └── ...
│   └── central_molecules_isopentane_extracted/
│       ├── degree_centrality.png
│       ├── betweenness_centrality.png
│       └── ...
└── n-Pentane_extracted_{timestamp}/
    └── (same structure)
```

---

## Method 2: Manual Visualization After Graph Formation

If you already have graph files and want to generate visualizations manually:

### Option A: Using Python Script

```python
from GraphVisualization import (
    create_degree_centrality_connections_bar_graph, 
    create_combined_degree_centrality_comparison
)
from GraphAnalysis import save_centrality_visualizations
import networkx as nx
from pathlib import Path

# Load your graph
graph_file = "Results/isopentane_extracted_20251109/reaction_network_isopentane_extracted.graphml"
G = nx.read_graphml(graph_file)

output_dir = Path("Results/isopentane_extracted_20251109")

# 1. Generate degree centrality bar graphs
print("Creating degree centrality bar graph...")
molecule_data = create_degree_centrality_connections_bar_graph(
    G, 
    output_dir, 
    "isopentane_extracted", 
    top_n=5  # Top 5 molecules
)

# 2. Generate all centrality visualizations
print("Creating centrality visualizations...")
centrality_dir = save_centrality_visualizations(
    G, 
    output_dir, 
    "isopentane_extracted"
)

print(f"✅ Visualizations saved to {output_dir}")
```

### Option B: Using Command-Line Test Script

```bash
cd /path/to/Atmospheric-Reactions/scripts/Analysis

# Single graph
python test_centrality_connections_bar.py \
    Results/isopentane_extracted_20251109/reaction_network_isopentane_extracted.graphml

# Multiple graphs (creates comparison)
python test_centrality_connections_bar.py \
    Results/isopentane_extracted_20251109/reaction_network_isopentane_extracted.graphml \
    Results/n-Pentane_extracted_20251109/reaction_network_n-Pentane_extracted.graphml \
    --output Results/manual_visualization/ \
    --top 10
```

---

## Method 3: Regenerate Specific Visualizations

If you want to regenerate only certain types of visualizations:

### Degree Centrality Bar Graphs Only:

```python
from GraphVisualization import create_degree_centrality_connections_bar_graph
import networkx as nx
from pathlib import Path

G = nx.read_graphml("your_graph.graphml")
output_dir = Path("output/directory")

molecule_data = create_degree_centrality_connections_bar_graph(
    G, output_dir, "graph_name", top_n=5
)
```

### All Centrality Rankings Only:

```python
from GraphAnalysis import save_centrality_visualizations
import networkx as nx
from pathlib import Path

G = nx.read_graphml("your_graph.graphml")
output_dir = Path("output/directory")

centrality_dir = save_centrality_visualizations(
    G, output_dir, "graph_name"
)
```

### Transparent Molecule Images Only:

```python
from GraphVisualization import generate_transparent_molecule_images
import networkx as nx
from pathlib import Path

# You need molecule data first
molecule_data = [
    {'smile': 'CCCC(C)C', 'formula': 'C5H12'},
    {'smile': 'CCCCC', 'formula': 'C5H12'},
    # ... more molecules
]

output_dir = Path("output/directory")
generate_transparent_molecule_images(molecule_data, output_dir, "graph_name")
```

---

## Method 4: Comparison Graphs from Multiple Networks

If you have multiple graphs and want to create comparison visualizations:

```python
from GraphVisualization import create_combined_degree_centrality_comparison
import networkx as nx
from pathlib import Path

# Load multiple graphs
graphs = {
    'isopentane': nx.read_graphml("isopentane_graph.graphml"),
    'n-Pentane': nx.read_graphml("n-pentane_graph.graphml"),
    'hexane': nx.read_graphml("hexane_graph.graphml")
}

# Get top molecules from each
from GraphVisualization import create_degree_centrality_connections_bar_graph

graphs_data = {}
for name, graph in graphs.items():
    temp_dir = Path(f"temp_{name}")
    temp_dir.mkdir(exist_ok=True)
    
    molecule_data = create_degree_centrality_connections_bar_graph(
        graph, temp_dir, name, top_n=5
    )
    graphs_data[name] = molecule_data

# Create comparison graph
output_dir = Path("comparison_output")
output_dir.mkdir(exist_ok=True)

create_combined_degree_centrality_comparison(
    graphs_data, 
    output_dir, 
    top_n=5
)

print(f"✅ Comparison graph saved to {output_dir}")
```

---

## Method 5: Interactive Visualization (Advanced)

For interactive network visualization in Gephi or Cytoscape:

### For Gephi:
1. Open Gephi
2. File → Open → Select `.gexf` file from Results directory
3. Use built-in layouts (Force Atlas 2, Yifan Hu)
4. Color nodes by centrality metrics (already stored as node attributes)

### For Cytoscape:
1. Open Cytoscape
2. File → Import → Network from File → Select `.graphml` file
3. Apply layouts (Prefuse Force Directed, Edge-weighted Spring)
4. Visualize centrality using Style panel

---

## Available Visualization Types

### 1. **Degree Centrality Bar Graphs** ⭐ NEW
- **Individual**: Shows top N molecules by degree centrality with actual connection counts
- **Comparison**: Side-by-side comparison across multiple networks
- **Format**: PNG (300 DPI) + SVG (vector)
- **Includes**: Transparent molecule structure images (SVG)

### 2. **Centrality Rankings**
- Degree centrality
- Betweenness centrality
- Closeness centrality
- Eigenvector centrality
- PageRank
- **Format**: PNG images with top molecules and their structures

### 3. **Cross-Metric Analysis**
- Molecules appearing in multiple centrality metrics
- **Format**: CSV + summary text

### 4. **Persistent Centrality Analysis**
- Molecules that are central across multiple networks
- Frequency and rank-weighted scoring
- **Format**: CSV + summary text

### 5. **Common Elements Analysis**
- Common molecules appearing across different networks
- Set intersection analysis
- **Format**: CSV

---

## Customization Options

### Change Number of Top Molecules:

```python
# Default is 5, change to 10
molecule_data = create_degree_centrality_connections_bar_graph(
    G, output_dir, "graph_name", top_n=10  # Show top 10
)
```

### Change Output Directory:

```python
from pathlib import Path

# Save to custom location
custom_output = Path("/path/to/custom/output")
custom_output.mkdir(exist_ok=True, parents=True)

create_degree_centrality_connections_bar_graph(
    G, custom_output, "graph_name", top_n=5
)
```

### Modify Graph Styling:

Edit `GraphVisualization.py` to customize:
- Colors: Change `color='steelblue'` to your preferred color
- Font sizes: Modify `fontsize=14` parameters
- Bar width: Adjust `bar_width` calculations
- Figure size: Change `figsize=(12, 8)` tuple

---

## Quick Reference Commands

### View existing visualizations:
```bash
# List all PNG visualizations
find Results -name "*.png" -type f

# List all SVG molecular structures
find Results -name "*.svg" -type f

# List all CSV data files
find Results -name "*centrality*.csv" -type f
```

### Open visualizations:
```bash
# macOS
open Results/isopentane_extracted_*/degree_centrality_connections_*.png

# Linux
xdg-open Results/isopentane_extracted_*/degree_centrality_connections_*.png
```

---

## Troubleshooting

### "No degree_centrality data found"
**Solution**: Run centrality calculations first:
```python
import networkx as nx
G = nx.read_graphml("your_graph.graphml")

# Calculate centrality if not present
degree_cent = nx.degree_centrality(G)
nx.set_node_attributes(G, degree_cent, 'degree_centrality')

# Save updated graph
nx.write_graphml(G, "your_graph.graphml")
```

### "Module not found: GraphVisualization"
**Solution**: Make sure you're in the correct directory:
```bash
cd /path/to/Atmospheric-Reactions/scripts/Analysis
python your_script.py
```

### "Molecule images have no structures"
**Solution**: Check that SMILES strings are valid in graph nodes:
```python
for node in G.nodes():
    smile = node  # Node ID should be SMILES
    mol = Chem.MolFromSmiles(smile)
    if mol is None:
        print(f"Invalid SMILES: {smile}")
```

---

## Best Practices

1. **Always run the full pipeline first** - Automatic visualization is the easiest
2. **Save graph files** - Keep `.graphml` and `.gexf` files for later re-visualization
3. **Use comparison graphs** - Great for comparing different reactants or conditions
4. **Export data to CSV** - Use CSV files for custom analysis in Excel/Python
5. **Keep SVG files** - Vector graphics scale infinitely without quality loss

---

## Next Steps

After visualizing your analysis, you might want to:

1. **Analyze the CSV data** in Excel or pandas for statistical analysis
2. **Import into Gephi** for interactive network exploration
3. **Create custom plots** using the CSV data and matplotlib
4. **Integrate molecules** based on high centrality scores
5. **Track persistent molecules** across different reaction conditions

For more information, see:
- `CENTRALITY_CONNECTIONS_README.md` - Details on bar graph calculations
- `GRAPH_VISUALIZATION_README.md` - GraphVisualization module documentation
- `HIERARCHICAL_GRAPH_GUIDE.md` - Network structure details
