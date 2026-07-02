# Quick Reference: Functional Group Analysis Output Structure

## Folder Organization

```
Analysis/iso-n-pentane/Unique-Species-Analysis/
│
├── unique_*.csv                          # Species unique to each network
├── common_to_all_networks.csv           # Species in all networks
├── summary_unique_species.csv           # Summary counts
├── visualization_*.png                   # Molecular structure visualizations
├── summary_visualization.png            # Overview visualization
│
└── Functional-Group-Analysis/           ⭐ NEW FOLDER
    ├── functional_group_summary.csv
    ├── functional_group_detailed.csv
    ├── functional_group_pathway_statistics.csv
    └── functional_group_analysis.png
```

## File Purposes

### Main Analysis Files (Root Level)
- `unique_n_Pentane_Cl.csv` - Species only in n-Pentane + Cl network
- `unique_iso-Pentane_Cl.csv` - Species only in iso-Pentane + Cl network
- `unique_n_Pentane_OH.csv` - Species only in n-Pentane + OH network
- `unique_iso-Pentane_OH.csv` - Species only in iso-Pentane + OH network
- `unique_to_Cl_radical_only.csv` - Species in both Cl networks but not OH
- `unique_to_nPentane_only.csv` - Species in both n-Pentane networks but not iso
- `unique_to_isoPentane_only.csv` - Species in both iso-Pentane networks but not n
- `common_to_all_networks.csv` - Species present in all 4 networks

### Functional Group Analysis (Subfolder)

#### 1. `functional_group_summary.csv`
**Purpose:** Network-level overview with pathway statistics  
**Use for:** Comparing functional group distributions across networks  
**Key columns:**
- Molecule counts and percentages
- Total pathways by functional group
- Average pathways per molecule

#### 2. `functional_group_detailed.csv`
**Purpose:** Individual molecule information  
**Use for:** Finding specific molecules with desired functional groups  
**Key columns:**
- SMILES, Formula
- Formation pathway count
- Functional group presence and counts

#### 3. `functional_group_pathway_statistics.csv`
**Purpose:** Focused pathway analysis by functional group  
**Use for:** Quick comparison of pathway metrics  
**Format:** One row per functional group per network (12 rows total: 4 networks × 3 groups)

#### 4. `functional_group_analysis.png`
**Purpose:** Visual summary of all statistics  
**Panels:**
1. % molecules with each group (bar chart)
2. Total functional group counts (bar chart)
3. Number of molecules (bar chart)
4. Average pathways per molecule (bar chart) ⭐ NEW
5. Total pathways (bar chart) ⭐ NEW
6. Summary table with all metrics ⭐ ENHANCED

## Quick Analysis Questions & Where to Look

| Question | File to Check | Column/Panel |
|----------|---------------|--------------|
| Which network produces most carbonyl species? | `functional_group_summary.csv` | `Molecules_With_Carbonyl` |
| How many pathways form hydroxyl groups in iso-Pentane+Cl? | `functional_group_pathway_statistics.csv` | Filter: Network=iso-Pentane_Cl, FG=Hydroxyl → `Total_Pathways` |
| Which functional group has most robust formation? | `functional_group_summary.csv` | Compare `*_Avg_Pathways` columns |
| What are the carboxylic acid molecules in n-Pentane+OH? | `functional_group_detailed.csv` | Filter: Network=n-Pentane_OH, Has_Carboxylic=Yes |
| Overall comparison across all networks? | `functional_group_analysis.png` | Panel 6 (summary table) |
| Which molecules have multiple pathways? | `functional_group_detailed.csv` | Sort by `Formation_Pathways` descending |

## CSV Column Reference

### functional_group_summary.csv
```
Precursor                   - n-Pentane or iso-Pentane
Radical                     - Cl or OH
Network                     - Full network name
Total_Non_Radical_Species   - Count of stable (non-radical) species
Total_Carbonyl_Groups       - Total C=O groups found
Molecules_With_Carbonyl     - Number of molecules with C=O
Percent_With_Carbonyl       - Percentage (e.g., "45.2%")
Carbonyl_Total_Pathways     - Sum of pathways for C=O molecules ⭐
Carbonyl_Avg_Pathways       - Average pathways per C=O molecule ⭐
Total_Hydroxyl_Groups       - Total OH groups found
Molecules_With_Hydroxyl     - Number of molecules with OH
Percent_With_Hydroxyl       - Percentage
Hydroxyl_Total_Pathways     - Sum of pathways for OH molecules ⭐
Hydroxyl_Avg_Pathways       - Average pathways per OH molecule ⭐
Total_Carboxylic_Groups     - Total COOH groups found
Molecules_With_Carboxylic   - Number of molecules with COOH
Percent_With_Carboxylic     - Percentage
Carboxylic_Total_Pathways   - Sum of pathways for COOH molecules ⭐
Carboxylic_Avg_Pathways     - Average pathways per COOH molecule ⭐
```

### functional_group_detailed.csv
```
Precursor          - n-Pentane or iso-Pentane
Radical            - Cl or OH
Network            - Full network name
SMILES             - Molecular structure
Formula            - Molecular formula
Formation_Pathways - Number of pathways forming this molecule ⭐
Carbonyl_Count     - Number of C=O groups in this molecule
Hydroxyl_Count     - Number of OH groups in this molecule
Carboxylic_Count   - Number of COOH groups in this molecule
Has_Carbonyl       - Yes/No
Has_Hydroxyl       - Yes/No
Has_Carboxylic     - Yes/No
```

### functional_group_pathway_statistics.csv
```
Precursor                  - n-Pentane or iso-Pentane
Radical                    - Cl or OH
Network                    - Full network name
Functional_Group           - Carbonyl, Hydroxyl, or Carboxylic
Molecule_Count             - Number of molecules with this group
Total_Pathways             - Sum of all formation pathways
Avg_Pathways_per_Molecule  - Average pathways per molecule
```

## Tips

1. **Excel/LibreOffice users:** Use AutoFilter on CSV files for easy filtering and sorting
2. **Python users:** Load CSVs with pandas for advanced analysis:
   ```python
   import pandas as pd
   df = pd.read_csv('Functional-Group-Analysis/functional_group_pathway_statistics.csv')
   ```
3. **Comparing networks:** Sort by `Avg_Pathways_per_Molecule` to identify most/least robust formations
4. **Finding bottlenecks:** Look for functional groups with low average pathways (< 2)
5. **High-interest molecules:** Filter `detailed` file for `Formation_Pathways > 5` to find highly connected species

## Updates in This Version

✅ Added pathway counting per functional group  
✅ Created dedicated subfolder for functional group outputs  
✅ Added `functional_group_pathway_statistics.csv`  
✅ Enhanced visualization with 6 panels (was 4)  
✅ Added `Formation_Pathways` column to detailed CSV  
✅ Added pathway metrics to summary CSV  

---
*For detailed explanation of pathway statistics, see `FUNCTIONAL_GROUP_PATHWAY_ANALYSIS.md`*
