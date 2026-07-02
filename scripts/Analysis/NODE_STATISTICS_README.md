# Node Statistics Analysis

## Overview

The `analyze_graph_node_statistics()` function provides detailed statistics about the molecules (nodes) in your reaction network graph, specifically focusing on the distribution of molecules based on their carbon atom count.

## Location

**File:** `scripts/Analysis/GraphFormation.py`

**Function:** `analyze_graph_node_statistics(G, verbose=True, return_dataframe=False)`

## Features

The function analyzes your graph and provides:

1. **Total node count** - Total number of molecules in the graph
2. **Carbon distribution** - How many molecules contain each carbon count (C1, C2, C3, etc.)
3. **Formation pathways** - Total number of incoming edges (pathways) for each carbon count
4. **Average pathways per molecule** - How many formation routes exist on average for molecules of each size
5. **Percentage breakdown** - What percentage of molecules have each carbon count
6. **Sample molecules** - Example SMILES strings for each carbon count
7. **Invalid SMILES detection** - Identifies any problematic SMILES strings

## Usage

### 1. Automatic Integration (Recommended)

The function is **automatically called** when you run `GraphMain.py`. It will:
- Analyze the **combined graph** after creation
- Analyze **each extracted individual graph** (if extraction is enabled)
- Print statistics to the console and log file
- Save two CSV files for each graph:
  - `node_carbon_statistics_<graph_name>.csv` - Summary statistics
  - `molecules_by_carbon_<graph_name>.csv` - Detailed molecule list

**Output files location:** 
- Combined graph: `Results/node_carbon_statistics_<timestamp>.csv`
- Extracted graphs: `Results/<molecule_name>_<timestamp>/node_carbon_statistics_<molecule_name>.csv`

### 2. Manual Usage in Your Scripts

```python
from GraphFormation import analyze_graph_node_statistics
import pickle

# Load your graph
with open('your_graph.pkl', 'rb') as f:
    G = pickle.load(f)

# Get statistics with verbose output
stats = analyze_graph_node_statistics(G, verbose=True)

# Access the statistics
print(f"Total molecules: {stats['total_nodes']}")
print(f"Molecules with 5 carbons: {stats['carbon_distribution'][5]}")

# Get all C5 molecules
c5_molecules = stats['molecules_by_carbon'][5]
```

### 3. Get Statistics as DataFrame

```python
# Get both statistics and a pandas DataFrame
stats, df = analyze_graph_node_statistics(G, verbose=True, return_dataframe=True)

# Save to CSV
df.to_csv('carbon_statistics.csv', index=False)

# Use DataFrame for further analysis
print(df)
```

## Function Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `G` | `nx.DiGraph` | Required | NetworkX graph with molecule nodes |
| `verbose` | `bool` | `True` | Print detailed statistics to console |
| `return_dataframe` | `bool` | `False` | Return pandas DataFrame with statistics |

## Return Values

### Basic Return (return_dataframe=False)

Returns a dictionary with:
```python
{
    'total_nodes': int,              # Total number of nodes
    'valid_nodes': int,              # Nodes with valid SMILES
    'total_pathways': int,           # Total incoming edges across all nodes
    'carbon_distribution': {         # Carbon count → molecule count
        1: 10,   # 10 molecules with 1 carbon
        2: 25,   # 25 molecules with 2 carbons
        ...
    },
    'pathways_by_carbon': {          # Carbon count → total incoming pathways
        1: 15,   # 15 formation pathways for C1 molecules
        2: 50,   # 50 formation pathways for C2 molecules
        ...
    },
    'molecules_by_carbon': {         # Carbon count → list of SMILES
        1: ['C', 'CO', ...],
        2: ['CC', 'CCO', ...],
        ...
    },
    'invalid_smiles': []             # List of invalid SMILES strings
}
```

### DataFrame Return (return_dataframe=True)

Returns a tuple: `(stats_dict, pandas.DataFrame)`

DataFrame columns:
- `Carbon_Count`: Number of carbon atoms
- `Number_of_Molecules`: Count of molecules with that carbon count
- `Percentage`: Percentage of total molecules
- `Total_Formation_Pathways`: Sum of all incoming edges to molecules of this carbon count
- `Avg_Pathways_per_Molecule`: Average number of formation routes per molecule

## Output Format

### Console Output (verbose=True)

```
================================================================================
GRAPH NODE STATISTICS
================================================================================

Total Nodes: 1247
Valid Molecules: 1245
Total Formation Pathways: 3542

--------------------------------------------------------------------------------
CARBON DISTRIBUTION WITH FORMATION PATHWAYS
--------------------------------------------------------------------------------
Carbon   Molecules    Percentage   Formation       Avg Pathways    
Count    Count                     Pathways        per Molecule    
--------------------------------------------------------------------------------
1        15             1.20%      18              1.20
2        45             3.61%      95              2.11
3        120            9.64%      340             2.83
4        280           22.49%      890             3.18
5        350           28.11%      1200            3.43
6        250           20.08%      720             2.88
7        185           14.86%      279             1.51
--------------------------------------------------------------------------------
Total    1245          100.00%      3542
================================================================================

SAMPLE MOLECULES BY CARBON COUNT:
--------------------------------------------------------------------------------

C1 (15 molecules) - Examples:
  - C (Formula: CH4)
  - CO (Formula: CH4O)
  - C[O] (Formula: CH3O)
  ... and 12 more

C2 (45 molecules) - Examples:
  - CC (Formula: C2H6)
  - CCO (Formula: C2H6O)
  - CC[O] (Formula: C2H5O)
  ... and 42 more

...
================================================================================
```

### CSV Output 1: Summary Statistics

**File:** `node_carbon_statistics_<timestamp>.csv`

```csv
Carbon_Count,Number_of_Molecules,Percentage,Total_Formation_Pathways,Avg_Pathways_per_Molecule
1,15,1.20,18,1.20
2,45,3.61,95,2.11
3,120,9.64,340,2.83
4,280,22.49,890,3.18
5,350,28.11,1200,3.43
```

### CSV Output 2: Detailed Molecule List

**File:** `molecules_by_carbon_<timestamp>.csv`

```csv
Carbon_Count,SMILES,Molecular_Formula,Iteration
1,C,CH4,0
1,CO,CH4O,1
1,C[O],CH3O,2
2,CC,C2H6,0
2,CCO,C2H6O,1
```

## Example Script

A standalone example script is available: `scripts/Analysis/example_node_statistics.py`

```bash
# Edit the script to set your graph path
python example_node_statistics.py
```

## Integration with GraphMain.py

When you run `GraphMain.py`, the node statistics are automatically generated:

```python
python GraphMain.py
```

The function is called after the combined graph is created, ensuring you get statistics for the complete reaction network.

**Log location:** `logs/pathway_creation_<timestamp>.log`
**Results location:** `Results/` directory

## Statistics for Extracted Graphs

When `extract_from_combined=True` in `GraphMain.py`, node statistics are **automatically generated for each extracted individual graph** in addition to the combined graph.

### Output Structure

```
Results/
├── node_carbon_statistics_<timestamp>.csv          # Combined graph stats
├── molecules_by_carbon_<timestamp>.csv             # Combined graph details
├── iso-Pentane_<timestamp>/
│   ├── node_carbon_statistics_iso-Pentane.csv     # iso-Pentane specific stats
│   └── molecules_by_carbon_iso-Pentane.csv        # iso-Pentane details
├── n-Pentane_<timestamp>/
│   ├── node_carbon_statistics_n-Pentane.csv       # n-Pentane specific stats
│   └── molecules_by_carbon_n-Pentane.csv          # n-Pentane details
└── ...
```

### Comparison Analysis

With statistics for each extracted graph, you can:

1. **Compare carbon distributions** between different root molecules:
   ```python
   import pandas as pd
   
   iso_stats = pd.read_csv('Results/iso-Pentane_<timestamp>/node_carbon_statistics_iso-Pentane.csv')
   n_stats = pd.read_csv('Results/n-Pentane_<timestamp>/node_carbon_statistics_n-Pentane.csv')
   
   # Merge and compare
   comparison = iso_stats.merge(n_stats, on='Carbon_Count', suffixes=('_iso', '_n'))
   print(comparison)
   ```

2. **Identify unique carbon distributions** in each pathway:
   ```python
   # Which carbon counts are more common in iso-Pentane vs n-Pentane?
   comparison['Difference'] = comparison['Number_of_Molecules_iso'] - comparison['Number_of_Molecules_n']
   print(comparison.sort_values('Difference', ascending=False))
   ```

3. **Track molecule growth** through iterations in specific pathways:
   ```python
   iso_details = pd.read_csv('Results/iso-Pentane_<timestamp>/molecules_by_carbon_iso-Pentane.csv')
   
   # Group by iteration and carbon count
   growth = iso_details.groupby(['Iteration', 'Carbon_Count']).size().reset_index(name='Count')
   print(growth)
   ```

## Use Cases

### 1. Reaction Network Overview
Quickly understand the size distribution of molecules in your network:
```python
stats = analyze_graph_node_statistics(G, verbose=True)
```

### 2. Filter Molecules by Size
Extract all molecules with a specific carbon count:
```python
stats = analyze_graph_node_statistics(G, verbose=False)
c5_molecules = stats['molecules_by_carbon'][5]
```

### 3. Comparative Analysis
Compare carbon distributions across different reaction conditions:
```python
# Graph 1: Cl radical
stats1, df1 = analyze_graph_node_statistics(G_cl, verbose=False, return_dataframe=True)

# Graph 2: OH radical
stats2, df2 = analyze_graph_node_statistics(G_oh, verbose=False, return_dataframe=True)

# Merge and compare
merged = pd.merge(df1, df2, on='Carbon_Count', suffixes=('_Cl', '_OH'))
merged.to_csv('comparison.csv')
```

### 4. Quality Control
Identify invalid SMILES that may need attention:
```python
stats = analyze_graph_node_statistics(G, verbose=True)
if stats['invalid_smiles']:
    print(f"Found {len(stats['invalid_smiles'])} invalid SMILES:")
    for smile in stats['invalid_smiles']:
        print(f"  - {smile}")
```

### 5. Analyze Formation Pathway Complexity
Understand which molecule sizes have the most formation routes:
```python
stats = analyze_graph_node_statistics(G, verbose=False)

# Find carbon counts with highest pathway density
for carbon_count, pathways in stats['pathways_by_carbon'].items():
    mol_count = stats['carbon_distribution'][carbon_count]
    avg_pathways = pathways / mol_count
    print(f"C{carbon_count}: {pathways} total pathways, {avg_pathways:.2f} avg per molecule")

# Example output:
# C1: 18 total pathways, 1.20 avg per molecule
# C2: 95 total pathways, 2.11 avg per molecule
# C3: 340 total pathways, 2.83 avg per molecule
# C5: 1200 total pathways, 3.43 avg per molecule  ← Most complex formation
```

### 6. Identify Reaction Network Bottlenecks
Find which carbon counts are most/least accessible:
```python
stats, df = analyze_graph_node_statistics(G, return_dataframe=True)

# Sort by average pathways per molecule
df_sorted = df.sort_values('Avg_Pathways_per_Molecule', ascending=False)
print("Most accessible (many formation routes):")
print(df_sorted.head(3))

print("\nLeast accessible (few formation routes):")
print(df_sorted.tail(3))
```

## Requirements

- **RDKit**: For parsing SMILES and counting carbon atoms
- **NetworkX**: Graph structure
- **Pandas**: For DataFrame output (optional)

All dependencies are already included in your environment if you can run the existing analysis scripts.

## Troubleshooting

### Issue: Function not found
**Solution:** Make sure you're importing from the correct module:
```python
from GraphFormation import analyze_graph_node_statistics
```

### Issue: Invalid SMILES detected
**Cause:** Some nodes may have corrupted or invalid SMILES strings.
**Solution:** Check the `invalid_smiles` list in the returned statistics and investigate those molecules.

### Issue: Empty graph
**Cause:** Graph has no nodes.
**Solution:** Verify your graph was created correctly before analysis.

## Notes

- The function counts **total carbon atoms** in each molecule (including all C atoms regardless of bonding)
- **Radicals** are properly handled by RDKit's SMILES parser
- The analysis is **non-destructive** - it only reads the graph, doesn't modify it
- For large graphs (>10,000 nodes), the function may take a few seconds to complete

## Related Functions

- `makeNetworkxGraph()` - Creates the graph that this function analyzes
- `process_combined_graph()` - Processes multiple graphs and calls this function
- `debug_cross_connections()` - Analyzes connections between different root molecules

## Questions or Issues?

This function is designed to be self-contained and robust. If you encounter any issues or need additional statistics, the function can be easily extended.
