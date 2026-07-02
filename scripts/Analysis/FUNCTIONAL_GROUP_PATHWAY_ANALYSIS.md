# Functional Group Analysis with Pathway Statistics

## Overview
The functional group analysis now includes **formation pathway statistics** for each functional group. This enhancement allows you to understand not just which functional groups are present, but also how many pathways lead to their formation.

## New Features Added

### 1. Pathway Counting by Functional Group
For each functional group (Carbonyl, Hydroxyl, Carboxylic), the analysis now tracks:
- **Total Formation Pathways**: Sum of all incoming edges (pathways) for molecules containing that functional group
- **Average Pathways per Molecule**: Average number of formation pathways for molecules with that functional group

### 2. Dedicated Output Folder
All functional group analysis results are now stored in a dedicated folder:
```
Unique-Species-Analysis/
└── Functional-Group-Analysis/
    ├── functional_group_summary.csv
    ├── functional_group_detailed.csv
    ├── functional_group_pathway_statistics.csv
    └── functional_group_analysis.png
```

### 3. Enhanced Output Files

#### A. `functional_group_summary.csv`
Network-level statistics including:
- Total non-radical species count
- Functional group counts and percentages
- **NEW**: Total pathways by functional group
- **NEW**: Average pathways per molecule for each functional group

**Columns:**
- `Precursor`, `Radical`, `Network`
- `Total_Non_Radical_Species`
- `Total_Carbonyl_Groups`, `Molecules_With_Carbonyl`, `Percent_With_Carbonyl`
- **`Carbonyl_Total_Pathways`** ⭐ NEW
- **`Carbonyl_Avg_Pathways`** ⭐ NEW
- `Total_Hydroxyl_Groups`, `Molecules_With_Hydroxyl`, `Percent_With_Hydroxyl`
- **`Hydroxyl_Total_Pathways`** ⭐ NEW
- **`Hydroxyl_Avg_Pathways`** ⭐ NEW
- `Total_Carboxylic_Groups`, `Molecules_With_Carboxylic`, `Percent_With_Carboxylic`
- **`Carboxylic_Total_Pathways`** ⭐ NEW
- **`Carboxylic_Avg_Pathways`** ⭐ NEW

#### B. `functional_group_detailed.csv`
Molecule-level data including:
- SMILES, Formula, Network information
- Functional group presence and counts
- **NEW**: `Formation_Pathways` - number of pathways leading to each molecule

**Columns:**
- `Precursor`, `Radical`, `Network`
- `SMILES`, `Formula`
- **`Formation_Pathways`** ⭐ NEW
- `Carbonyl_Count`, `Hydroxyl_Count`, `Carboxylic_Count`
- `Has_Carbonyl`, `Has_Hydroxyl`, `Has_Carboxylic`

#### C. `functional_group_pathway_statistics.csv` ⭐ NEW FILE
Summary of pathway statistics organized by functional group.

**Columns:**
- `Precursor`, `Radical`, `Network`
- `Functional_Group` (Carbonyl/Hydroxyl/Carboxylic)
- `Molecule_Count` - number of molecules with this functional group
- `Total_Pathways` - sum of all formation pathways
- `Avg_Pathways_per_Molecule` - average pathways per molecule

**Example data:**
```csv
Precursor,Radical,Network,Functional_Group,Molecule_Count,Total_Pathways,Avg_Pathways_per_Molecule
n-Pentane,Cl,n-Pentane_Cl,Carbonyl,25,150,6.00
n-Pentane,Cl,n-Pentane_Cl,Hydroxyl,30,90,3.00
n-Pentane,Cl,n-Pentane_Cl,Carboxylic,10,80,8.00
```

### 4. Enhanced Visualization (6-Panel Layout)

The visualization now includes **6 panels** instead of 4:

**Row 1:**
1. **% of Molecules with Each Functional Group** (unchanged)
2. **Total Number of Functional Groups** (unchanged)

**Row 2:**
3. **Number of Molecules with Functional Groups** (unchanged)
4. **Average Formation Pathways per Molecule** ⭐ NEW
   - Shows how many pathways on average lead to molecules with each functional group
   - Higher values = more alternative routes to form these molecules

**Row 3:**
5. **Total Formation Pathways by Functional Group** ⭐ NEW
   - Shows the sum of all pathways for molecules containing each functional group
   - Indicates overall network accessibility
   
6. **Summary Table with Pathway Data** ⭐ ENHANCED
   - Now includes average pathway columns for each functional group
   - Compact view of all key metrics

## Interpreting the Results

### What Does "Avg_Pathways_per_Molecule" Tell You?

**High values (e.g., 5-10):**
- The functional group is formed through multiple competing pathways
- High redundancy in the reaction network
- Robust formation mechanism (multiple routes available)

**Low values (e.g., 1-2):**
- Limited pathways to form this functional group
- More selective formation
- Potential bottleneck in the network

### Comparison Across Networks

You can now answer questions like:
- Which precursor-radical combination produces carbonyl groups through more pathways?
- Are hydroxyl groups more robustly formed in Cl or OH radical systems?
- Does n-Pentane or iso-Pentane lead to more diverse pathways for carboxylic acid formation?

## Example Analysis Workflow

1. **Run the analysis:**
   ```bash
   python find_unique_species.py
   ```

2. **Check pathway statistics:**
   ```bash
   cd Unique-Species-Analysis/Functional-Group-Analysis/
   cat functional_group_pathway_statistics.csv
   ```

3. **Compare networks:**
   - Open `functional_group_summary.csv` in Excel/LibreOffice
   - Sort by `Carbonyl_Avg_Pathways` to see which network has most robust carbonyl formation
   - Compare `Total_Pathways` columns across precursors

4. **Visualize:**
   - Open `functional_group_analysis.png`
   - Panel 4 shows which functional groups have higher pathway redundancy
   - Panel 5 shows overall pathway abundance

## Technical Notes

### How Pathways Are Counted
- Uses NetworkX's `in_degree()` method to count incoming edges for each node
- Each edge represents a unique formation pathway (reaction)
- In `nx.DiGraph()`, multiple reactions between the same pair of nodes are treated as one edge
- If you need to count individual reaction instances, consider using `nx.MultiDiGraph()`

### Performance
- Pathway calculations add minimal overhead (O(N) where N = number of molecules)
- No significant increase in runtime compared to previous version

## Related Documentation
- `IN_OUT_DEGREE_GUIDE.md` - Understanding degree centrality and pathway counting
- `GRAPH_VISUALIZATION_README.md` - Graph visualization options
- `CENTRALITY_CONNECTIONS_README.md` - Network centrality analysis

---

**Questions or Issues?**
If you need help interpreting the pathway statistics or want additional metrics, please create an issue or contact the development team.
