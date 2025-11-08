# Hierarchical Graph Visualization Guide

## Overview
Added a new hierarchical graph visualization to `findConnectedMolecules.py` that displays the target molecule at the center with predecessors above and successors below, organized by iteration levels.

## New Function: `create_hierarchical_graph()`

### What It Does
Creates a top-to-bottom hierarchical visualization where:
- **Target molecule** is at the center (highlighted in yellow)
- **Predecessors** (reactants) are positioned **ABOVE** the target
- **Successors** (products) are positioned **BELOW** the target
- Molecules are organized by **iteration level** (horizontal groups)
- Each iteration level is shown at the same rank
- Edges show reaction pathways with Ea (activation energy) labels

## Visual Layout

```
┌─────────────────────────────────────┐
│     ITERATION 0 (Predecessors)      │  ← Root molecules
│  [Mol A]    [Mol B]    [Mol C]      │
└────────┬──────────┬──────────┬──────┘
         │          │          │
         ↓          ↓          ↓
┌────────────────────────────────────┐
│     ITERATION 1 (Predecessors)     │
│      [Mol D]    [Mol E]            │
└────────┬──────────┬─────────────────┘
         │          │
         ↓          ↓
    ┌──────────────────┐
    │   TARGET (CENTER) │  ← Your query molecule
    │    [Mol TARGET]   │     (highlighted)
    └────────┬──────────┘
             │
             ↓
┌────────────────────────────────────┐
│     ITERATION 2 (Successors)       │
│      [Mol F]    [Mol G]            │
└────────┬──────────┬─────────────────┘
         │          │
         ↓          ↓
┌─────────────────────────────────────┐
│     ITERATION 3 (Successors)        │
│  [Mol H]    [Mol I]    [Mol J]     │
└─────────────────────────────────────┘
```

## Features

### Color Coding
- **Target molecule**: Yellow (`#fff9c4`) with bold orange border
- **Other molecules**: Green gradient based on iteration level
  - Lighter green = earlier iterations
  - Darker green = later iterations
- **Edges**: 
  - Blue for predecessor → target
  - Green for target → successor

### Node Information
Each node displays:
- Molecular formula
- Iteration level
- Activation energy (Ea) if available
- Energy change (ΔE) if available

### Edge Labels
Edges show:
- Reaction type (optimal_pathway, alternative_pathway)
- Activation energy (Ea)

## Output Files

The function generates three files in the output directory:

1. **`hierarchical_graph.png`** - PNG image of the graph
2. **`hierarchical_graph.dot`** - DOT source file (Graphviz format)
3. **`hierarchical_graph_svg.svg`** - SVG version (scalable, better quality)

## How to Use

### Automatic
The hierarchical graph is automatically generated when you call `find_connected_molecules()` with an `output_dir`:

```python
find_connected_molecules(
    graph_file="path/to/graph.graphml",
    target_smile="[H]C(=O)C(=O)C([H])([H])[H]",
    depth=1,
    output_dir="./output"
)
```

### Manual Rendering from DOT file
If automatic rendering fails, you can manually render the DOT file:

```bash
# Generate PNG
dot -Tpng hierarchical_graph.dot -o hierarchical_graph.png

# Generate SVG (scalable)
dot -Tsvg hierarchical_graph.dot -o hierarchical_graph.svg

# Generate PDF
dot -Tpdf hierarchical_graph.dot -o hierarchical_graph.pdf
```

## Requirements

### Python Package
```bash
pip install graphviz
```

### System Requirement
Install Graphviz system package:

**macOS:**
```bash
brew install graphviz
```

**Linux (Ubuntu/Debian):**
```bash
sudo apt-get install graphviz
```

**Linux (CentOS/RHEL):**
```bash
sudo yum install graphviz
```

## Customization

### Change Layout Direction
In the function, modify:
```python
dot.attr(rankdir='TB')  # TB = Top to Bottom
```

Options:
- `'TB'` - Top to Bottom (current - predecessors above, successors below)
- `'BT'` - Bottom to Top (predecessors below, successors above)
- `'LR'` - Left to Right (predecessors left, successors right)
- `'RL'` - Right to Left (predecessors right, successors left)

### Adjust Spacing
```python
dot.attr('graph', ranksep='1.0', nodesep='0.5')
```
- `ranksep` - Vertical spacing between iteration levels
- `nodesep` - Horizontal spacing between molecules

### Change Colors
Modify the `get_node_color()` function:
```python
colors = ['#e8f5e9', '#c8e6c9', '#a5d6a7', '#81c784', '#66bb6a', '#4caf50']
```

## Example Output Structure

```
output_dir/
├── C4H6O3/
│   ├── hierarchical_graph.png        ← Hierarchical visualization
│   ├── hierarchical_graph.dot        ← DOT source
│   ├── hierarchical_graph_svg.svg    ← SVG version
│   ├── predecessors.csv              ← Predecessor data
│   ├── successors.csv                ← Successor data
│   ├── predecessors.png              ← Grid of predecessor structures
│   ├── successors.png                ← Grid of successor structures
│   ├── target.png                    ← Target molecule structure
│   └── rNetgraph/
│       ├── C4H6O3.png                ← Thermodynamic network
│       └── assets/
│           ├── compounds.csv
│           └── reactions.csv
```

## Advantages Over RNet Visualization

| Feature | Hierarchical Graph | RNet Graph |
|---------|-------------------|------------|
| **Target Focus** | Target clearly centered | All nodes equal |
| **Iteration Clarity** | Vertical organization | Not emphasized |
| **Simplicity** | Clean, minimal | Complex, detailed |
| **Readability** | High for small networks | Better for large networks |
| **Thermodynamics** | Basic labels | Color-coded energies |
| **Best For** | Understanding local connectivity | Understanding full network |

## Tips

1. **For large networks**: Use `depth=1` to keep the visualization manageable
2. **For detailed analysis**: Use both hierarchical and RNet graphs
3. **For presentations**: Use the SVG version for better quality
4. **For troubleshooting**: Check the `.dot` file if rendering fails

## Troubleshooting

### "graphviz not found"
```bash
# Install Python package
pip install graphviz

# Install system package
brew install graphviz  # macOS
```

### "dot command not found"
The system Graphviz package is not installed. See Requirements section.

### Graph looks cluttered
- Reduce `depth` to 1
- Increase `ranksep` and `nodesep` values
- Filter molecules by importance before visualization

### Nodes overlap
- Increase `nodesep` value
- Use `splines='polyline'` instead of `'ortho'`
- Try different layout engine: `dot.engine = 'neato'`

## Future Enhancements

Possible improvements:
- [ ] Support for depth > 1 (multi-level hierarchies)
- [ ] Interactive HTML version with hover info
- [ ] Molecule structure thumbnails in nodes
- [ ] Collapsible iteration groups
- [ ] Filter by Ea threshold
- [ ] Export to Cytoscape format
