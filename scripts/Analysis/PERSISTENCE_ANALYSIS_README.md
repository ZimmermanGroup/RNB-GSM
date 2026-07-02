# Persistence Analysis Feature

## Overview

The persistence analysis feature tracks which molecules appear across multiple reaction networks and analyzes how their importance rankings change between different networks. This implementation follows the approach from `GraphAnalysis.py` but integrates seamlessly with the visualization system.

## What It Does

The `create_persistence_analysis()` function analyzes molecular persistence across networks by:

1. **Tracking Molecule Appearances**: Identifies which molecules appear in the top N rankings across different networks
2. **Rank Consistency Analysis**: Shows how molecule rankings change between networks  
3. **Persistence Scoring**: Calculates a comprehensive persistence score: `frequency × (1 + 1/avg_rank)`
   - Prioritizes molecules that appear frequently AND rank highly
   - Similar to the scoring system in `GraphAnalysis.py`
4. **Statistical Metrics**: Computes rank variance and stability scores

## Key Metrics

### Persistence Score
- **Formula**: `frequency × (1 + 1/avg_rank)`
- **Purpose**: Identifies molecules that are both frequently appearing and highly ranked
- **Range**: 0 to 2 (theoretical max when frequency=1, avg_rank=1)

### Frequency
- **Definition**: Number of networks where molecule appears / Total networks
- **Range**: 0 to 1 (or 0% to 100%)

### Rank Stability
- **Formula**: `1 / (1 + rank_variance)`
- **Purpose**: Measures consistency of ranking across networks
- **Range**: 0 to 1 (1 = perfect stability, same rank everywhere)

### Rank Variance
- **Definition**: Statistical variance of ranks across networks
- **Lower values**: More consistent ranking
- **Higher values**: Rank varies significantly between networks

## Visualization Outputs

### Left Panel: Molecule Persistence Bar Chart
- Shows the top 15 most persistent molecules (by persistence score)
- Displays how many networks each molecule appears in
- Molecules ordered by persistence score (frequency × inverse avg rank)
- Includes formula labels and "X/Total" count annotations
- Purple color scheme for easy distinction

### Right Panel: Rank Consistency Heatmap
- Shows rank positions for molecules appearing in 2+ networks
- Color-coded heatmap:
  - **Green**: Better/lower rank (more important)
  - **Red**: Worse/higher rank (less important)
- Rank numbers displayed in each cell
- Network names simplified to "n-pentane" and "iso-pentane"
- Empty if no molecules appear in multiple networks

## Output Files

For each metric (degree_centrality, in_degree, out_degree, betweenness_centrality):

### 1. Visualization Files
- **`{metric}_persistence_analysis.png`** - High-resolution (300 DPI) visualization
- **`{metric}_persistence_analysis.svg`** - Vector format for publications

### 2. Data File
**`{metric}_persistence_data.csv`** with columns:
- `Rank`: Overall persistence rank (1 = highest persistence score)
- `SMILES`: Molecular structure representation
- `Molecular Formula`: Chemical formula
- `Persistence Score`: Calculated score (frequency × (1 + 1/avg_rank))
- `Frequency`: Fraction of networks containing this molecule
- `Avg Rank`: Average rank position across all appearances
- `Rank Variance`: Statistical variance in rank positions
- `Rank Stability`: Consistency score (0-1, higher = more stable)
- `Appearances`: Number of networks where molecule appears
- `Total Graphs`: Total number of networks analyzed
- `Graphs`: Comma-separated list of network names
- `Rank_in_{network_name}`: Individual rank in each network
- `Value_in_{network_name}`: Actual metric value in each network

## Console Output

The function prints detailed statistics:

```
Persistence Statistics for {metric}:
  Total unique molecules in top N: X
  Molecules in all networks: X
  Molecules in multiple networks: X
  Network-specific molecules: X

Top 10 persistent molecules by {metric}:
  #1: {formula} - Score: X.XX (Freq: XX%, Avg Rank: X.X)
  ...
```

## Usage

The persistence analysis is automatically generated when running the test script with multiple graphs:

```bash
python test_centrality_connections_bar.py
```

Make sure you have configured multiple graphs in the `GRAPH_FILES` list:

```python
GRAPH_FILES = [
    "path/to/network1.graphml",
    "path/to/network2.graphml",
]
```

The analysis runs after each comparison visualization for all enabled metrics.

## Interpretation Guide

### High Persistence Score (> 1.5)
- Molecule appears in most/all networks
- Ranks highly (top positions)
- **Interpretation**: Universal key intermediate

### High Frequency + Low Avg Rank
- Appears in many networks
- Consistently in top positions
- **Interpretation**: Stable, important intermediate

### High Frequency + High Variance
- Appears in many networks
- Rank varies significantly
- **Interpretation**: Importance depends on conditions

### Low Frequency + Low Avg Rank
- Appears in few networks
- But ranks highly when present
- **Interpretation**: Network-specific key molecule

### Rank Consistency Heatmap Colors
- **Green cells (low ranks)**: Molecule is important in that network
- **Red cells (high ranks)**: Molecule is less important
- **Consistent colors across row**: Stable importance across conditions
- **Mixed colors**: Network-specific or condition-dependent importance

## Example Use Cases

1. **Comparing n-pentane vs iso-pentane networks**
   - Identify common intermediates vs. isomer-specific pathways
   - CH2O often appears in all networks (formaldehyde is universal product)

2. **OH-initiated vs Cl-initiated reactions**
   - Find molecules important in both oxidation pathways
   - Discover radical-specific intermediates

3. **Multiple atmospheric conditions**
   - Track which intermediates persist across different conditions
   - Identify robust vs. condition-sensitive pathways

4. **SOA formation analysis**
   - Identify consistent low-volatility products
   - Find common precursors across different parent hydrocarbons

## Technical Details

- **Minimum networks**: Requires at least 2 networks for analysis
- **Top N molecules**: Analyzes top N from each network (default: 10, configurable via function parameter)
- **Missing ranks**: Shown as "N/A" in CSV when molecule not in top N
- **Heatmap missing values**: Uses `top_n + 1` to show as "worst" rank visually
- **Molecular formulas**: Generated from SMILES using RDKit
- **Network name simplification**: Automatically simplifies for cleaner visualizations
- **Font styling**: Bold fonts (14pt for labels, 12pt for tick labels, 10pt for annotations)
- **Consistency with GraphAnalysis.py**: Uses same persistence score formula and similar output structure

## Integration with GraphAnalysis.py

This implementation is inspired by and compatible with the `analyze_persistent_centrality()` function in `GraphAnalysis.py`:

**Similarities:**
- Same persistence score formula: `frequency × (1 + 1/avg_rank)`
- Tracks molecules across multiple networks
- CSV output with detailed metrics
- Focuses on top N molecules per metric

**Differences:**
- Integrated into visualization pipeline (called after each comparison)
- Creates visual heatmap of rank consistency
- Works with already-computed molecule data (no re-analysis of graphs)
- Outputs both PNG and SVG formats
- Simplified for 2-network comparisons (typical use case)

## Notes

- All text elements use bold fonts for better readability
- Consistent with other visualization styling in the project
- Color scheme chosen to complement molecular structure visualizations
- Heatmap automatically handles missing data gracefully
- Statistics printed to console for quick assessment
- CSV format compatible with spreadsheet software and pandas
