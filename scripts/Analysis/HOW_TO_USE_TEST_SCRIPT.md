# Using test_centrality_connections_bar.py

## Quick Start

This script has been modified to work **without command-line arguments**. Simply edit the paths in the file and run it!

## How to Use

### Step 1: Open the file
```bash
cd scripts/Analysis
# Open in your editor
nano test_centrality_connections_bar.py
# or
vim test_centrality_connections_bar.py
# or use VS Code, etc.
```

### Step 2: Edit the CONFIGURATION section

Look for this section near the top of the file:

```python
# ============================================================================
# CONFIGURATION - EDIT THESE PATHS
# ============================================================================
```

### Step 3: Choose your mode

#### **Option A: Single Graph Mode**

Uncomment and edit `SINGLE_GRAPH_FILE`:

```python
SINGLE_GRAPH_FILE = "Results/isopentane_extracted_20251030_184906/reaction_network_isopentane_extracted.graphml"
# GRAPH_FILES = []  # Leave this commented or empty
```

#### **Option B: Multiple Graphs Mode (with Comparison)**

Uncomment and edit `GRAPH_FILES`:

```python
# SINGLE_GRAPH_FILE = None  # Keep this as None or commented
GRAPH_FILES = [
    "Results/isopentane_extracted_20251030_184906/reaction_network_isopentane_extracted.graphml",
    "Results/n-Pentane_extracted_20251030_184906/reaction_network_n-Pentane_extracted.graphml",
]
```

### Step 4: (Optional) Customize other settings

```python
# Where to save outputs (None = same as graph files)
OUTPUT_DIR = "Results/my_custom_output"

# Number of top molecules to show
TOP_N = 10  # Change from default 5 to 10
```

### Step 5: Run the script

```bash
python test_centrality_connections_bar.py
```

That's it! No command-line arguments needed.

---

## Full Examples

### Example 1: Single Graph

```python
# In test_centrality_connections_bar.py:

SINGLE_GRAPH_FILE = "Results/isopentane_extracted_20251030_184906/reaction_network_isopentane_extracted.graphml"
GRAPH_FILES = []
OUTPUT_DIR = None  # Saves to same directory as graph
TOP_N = 5
```

Then run:
```bash
python test_centrality_connections_bar.py
```

**Output:**
- `Results/isopentane_extracted_20251030_184906/degree_centrality_connections_isopentane_extracted.png`
- `Results/isopentane_extracted_20251030_184906/degree_centrality_connections_isopentane_extracted.svg`
- `Results/isopentane_extracted_20251030_184906/degree_centrality_connections_isopentane_extracted.csv`
- `Results/isopentane_extracted_20251030_184906/transparent_molecules/*.svg`

### Example 2: Multiple Graphs with Comparison

```python
# In test_centrality_connections_bar.py:

SINGLE_GRAPH_FILE = None
GRAPH_FILES = [
    "Results/isopentane_extracted_20251030_184906/reaction_network_isopentane_extracted.graphml",
    "Results/n-Pentane_extracted_20251030_184906/reaction_network_n-Pentane_extracted.graphml",
]
OUTPUT_DIR = "Results/pentane_comparison"
TOP_N = 5
```

Then run:
```bash
python test_centrality_connections_bar.py
```

**Output:**
- Individual graphs for each network in their respective directories
- Comparison graph in `Results/pentane_comparison/`:
  - `degree_centrality_comparison_top5.png`
  - `degree_centrality_comparison_top5.svg`
  - `degree_centrality_comparison_top5.csv`

### Example 3: Custom Output Directory and Top 10

```python
# In test_centrality_connections_bar.py:

SINGLE_GRAPH_FILE = "Results/combined_20251030_184906/reaction_network_combined.graphml"
GRAPH_FILES = []
OUTPUT_DIR = "Results/custom_analysis"
TOP_N = 10  # Show top 10 instead of 5
```

---

## What the Script Does

1. **Loads your graph file(s)** - Supports `.graphml` and `.gexf` formats
2. **Calculates actual connections** - Uses formula: `connections = degree_centrality × (N-1)`
3. **Creates bar graphs** - Shows top N molecules ranked by degree centrality
4. **Generates molecule images** - Transparent SVG images of molecular structures
5. **Exports data** - CSV files with all the raw data
6. **Creates comparison** - If multiple graphs, creates side-by-side comparison

---

## Configuration Variables

| Variable | Type | Description | Default |
|----------|------|-------------|---------|
| `SINGLE_GRAPH_FILE` | str or None | Path to a single graph file | `None` |
| `GRAPH_FILES` | list | List of paths to multiple graph files | `[]` |
| `OUTPUT_DIR` | str or None | Directory to save outputs | `None` (same as input) |
| `TOP_N` | int | Number of top molecules to display | `5` |

---

## Troubleshooting

### "ERROR: No graph files configured!"

**Solution:** You need to set either `SINGLE_GRAPH_FILE` or `GRAPH_FILES` (but not both).

```python
# Pick ONE of these:

# Option 1:
SINGLE_GRAPH_FILE = "path/to/your/graph.graphml"

# Option 2:
GRAPH_FILES = ["path/to/graph1.graphml", "path/to/graph2.graphml"]
```

### "Error: Graph file not found"

**Solution:** Check that your paths are correct. Use paths relative to where you run the script from:

```python
# If you run from scripts/Analysis/, use:
SINGLE_GRAPH_FILE = "../../Results/my_graph.graphml"

# Or use absolute paths:
SINGLE_GRAPH_FILE = "/Users/paras/Desktop/Atmospheric Project/Repository/Results/my_graph.graphml"
```

### "Import GraphVisualization could not be resolved"

**Solution:** Make sure you're running the script from the `scripts/Analysis/` directory:

```bash
cd /path/to/Atmospheric-Reactions/scripts/Analysis
python test_centrality_connections_bar.py
```

---

## Tips

1. **Use relative paths** from `scripts/Analysis/` directory for easier portability
2. **Keep output organized** by using descriptive `OUTPUT_DIR` names
3. **Try different TOP_N values** (5, 10, 20) to see more or fewer molecules
4. **Keep your graph files** - You can regenerate visualizations anytime
5. **Check the CSV files** for the raw data if you want to do custom analysis

---

## Comparison with Old Method

### Old Way (Command-Line):
```bash
python test_centrality_connections_bar.py \
    Results/graph1.graphml \
    Results/graph2.graphml \
    --output comparison/ \
    --top 10
```

### New Way (Edit File):
```python
# Edit file:
GRAPH_FILES = ["Results/graph1.graphml", "Results/graph2.graphml"]
OUTPUT_DIR = "comparison/"
TOP_N = 10

# Run:
python test_centrality_connections_bar.py
```

**Advantages of new method:**
- ✅ No complex command-line syntax
- ✅ Easy to re-run with same settings
- ✅ Settings are documented in the file
- ✅ Can easily switch between configurations
- ✅ No need to remember argument flags
