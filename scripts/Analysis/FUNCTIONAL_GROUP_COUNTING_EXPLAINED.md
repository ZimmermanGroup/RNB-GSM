# Understanding Functional Group Counting

## The Key Question
**"How do the unique species for each functional group divide with respect to the total number of non-radical species in the graph?"**

---

## The Counting Logic

### 1. Starting Point: Total Non-Radical Species
```
Total_Non_Radical_Species = len(species)
```
This is **ALL stable (non-radical) molecules** in the network, regardless of whether they have functional groups or not.

**Example:** If your network has 100 non-radical species total, this would be 100.

---

### 2. Molecules Are NOT Mutually Exclusive

Here's the critical insight: **A single molecule can have multiple functional groups!**

```
Molecule: CC(=O)C(O)C(=O)O
         ↓
Contains: - Carbonyl (C=O) ✓
          - Hydroxyl (OH) ✓
          - Carboxylic (COOH) ✓
```

This ONE molecule gets counted in:
- `Molecules_With_Carbonyl` (+1)
- `Molecules_With_Hydroxyl` (+1)
- `Molecules_With_Carboxylic` (+1)

### Therefore:
```
Molecules_With_Carbonyl + Molecules_With_Hydroxyl + Molecules_With_Carboxylic
≥ Total_Non_Radical_Species
```

The sum can **EXCEED** the total because of overlap!

---

## Visual Example

### Network with 100 Total Non-Radical Species:

```
┌─────────────────────────────────────────────────────────────────┐
│  TOTAL NON-RADICAL SPECIES: 100                                 │
└─────────────────────────────────────────────────────────────────┘

Category Distribution:
┌────────────────────────┐
│ No functional groups   │  20 molecules (20%)
│ (alkanes, etc.)        │
└────────────────────────┘

┌────────────────────────┐
│ Carbonyl only          │  15 molecules (15%)
│ (aldehydes, ketones)   │
└────────────────────────┘

┌────────────────────────┐
│ Hydroxyl only          │  25 molecules (25%)
│ (alcohols)             │
└────────────────────────┘

┌────────────────────────┐
│ Carboxylic only        │  5 molecules (5%)
│ (acids)                │
└────────────────────────┘

┌────────────────────────┐
│ Carbonyl + Hydroxyl    │  20 molecules (20%)
│ (hydroxy-ketones)      │
└────────────────────────┘

┌────────────────────────┐
│ Carbonyl + Carboxylic  │  10 molecules (10%)
│ (keto-acids)           │
└────────────────────────┘

┌────────────────────────┐
│ Hydroxyl + Carboxylic  │  3 molecules (3%)
│ (hydroxy-acids)        │
└────────────────────────┘

┌────────────────────────┐
│ All three              │  2 molecules (2%)
└────────────────────────┘

TOTALS CHECK:
20 + 15 + 25 + 5 + 20 + 10 + 3 + 2 = 100 ✓ (equals Total_Non_Radical_Species)

BUT THE REPORTED COUNTS:
Molecules_With_Carbonyl   = 15 + 20 + 10 + 2 = 47 (47%)
Molecules_With_Hydroxyl   = 25 + 20 + 3 + 2  = 50 (50%)
Molecules_With_Carboxylic = 5 + 10 + 3 + 2   = 20 (20%)
                                        Sum = 117 > 100 ❗
```

---

## Why The Percentages Don't Add to 100%

In the output CSV, you see:
```csv
Total_Non_Radical_Species: 100
Percent_With_Carbonyl: 47.0%
Percent_With_Hydroxyl: 50.0%
Percent_With_Carboxylic: 20.0%
```

**Sum of percentages: 47% + 50% + 20% = 117%**

This is **EXPECTED** because:
1. Each percentage is calculated independently: `(Molecules_With_FG / Total) × 100%`
2. Molecules with multiple groups contribute to multiple percentages
3. The percentages represent **"What fraction of ALL molecules have this group?"**

---

## The Venn Diagram Perspective

```
           Total Non-Radical Species (100)
    ┌──────────────────────────────────────────┐
    │                                          │
    │   ┌────────────────┐                    │
    │   │   Carbonyl     │                    │  20 molecules
    │   │   (47 total)   │                    │  have NO
    │   │        ┌───────┼────────┐           │  functional
    │   │        │       │        │           │  groups
    │   └────────┼───────┘        │           │
    │            │   ┌────────────┼─────┐     │
    │            │   │ Hydroxyl   │     │     │
    │            │   │ (50 total) │     │     │
    │            └───┼────────────┘     │     │
    │                │  Carboxylic      │     │
    │                │  (20 total)      │     │
    │                └──────────────────┘     │
    │                                          │
    └──────────────────────────────────────────┘

Overlapping regions represent molecules with multiple groups!
```

---

## What The Code Actually Counts

### For Each Molecule:
```python
for smiles, formula in species.items():
    fg = identify_functional_groups(smiles)
    
    # This molecule contributes to EACH functional group it contains
    if fg['carbonyl'] > 0:
        fg_counts['molecules_with_carbonyl'] += 1  # +1 to carbonyl count
    if fg['hydroxyl'] > 0:
        fg_counts['molecules_with_hydroxyl'] += 1  # +1 to hydroxyl count
    if fg['carboxylic'] > 0:
        fg_counts['molecules_with_carboxylic'] += 1  # +1 to carboxylic count
```

### The Counts Track:
- **`Total_Non_Radical_Species`**: ALL molecules (unique count, each counted once)
- **`Molecules_With_Carbonyl`**: Molecules containing ≥1 carbonyl group
- **`Molecules_With_Hydroxyl`**: Molecules containing ≥1 hydroxyl group
- **`Molecules_With_Carboxylic`**: Molecules containing ≥1 carboxylic group

### NOT tracked (but could be):
- Molecules with ONLY carbonyl (no other groups)
- Molecules with ONLY hydroxyl (no other groups)
- Molecules with ONLY carboxylic (no other groups)
- Molecules with NO functional groups at all

---

## Real-World Example Interpretation

### Sample Output:
```csv
Precursor,Radical,Total_Non_Radical_Species,Molecules_With_Carbonyl,Percent_With_Carbonyl,Molecules_With_Hydroxyl,Percent_With_Hydroxyl,Molecules_With_Carboxylic,Percent_With_Carboxylic
n-Pentane,Cl,76,22,28.9%,35,46.1%,8,10.5%
```

**Reading this data:**

1. **Total universe**: 76 stable molecules formed in n-Pentane + Cl network

2. **Carbonyl presence**: 22 molecules (28.9%) contain carbonyl groups
   - Could be ketones, aldehydes, or part of keto-acids
   - 54 molecules (71.1%) do NOT have carbonyl

3. **Hydroxyl presence**: 35 molecules (46.1%) contain hydroxyl groups
   - Could be alcohols, or part of hydroxy-ketones/acids
   - 41 molecules (53.9%) do NOT have hydroxyl

4. **Carboxylic presence**: 8 molecules (10.5%) contain carboxylic groups
   - Could be pure acids or multi-functional compounds
   - 68 molecules (89.5%) do NOT have carboxylic acid groups

5. **Overlap**: 22 + 35 + 8 = 65, but total is only 76
   - This means some molecules counted in multiple categories
   - At minimum: 65 - 76 + 76 = 65 molecules have at least one functional group
   - Could be up to 65 molecules if all are unique (no overlap)
   - At most: 76 - (min molecules with no groups) have functional groups

---

## How to Calculate Exclusive Counts

If you want to know "molecules with ONLY carbonyl (no other groups)", you would need:

```python
exclusive_carbonyl = 0
exclusive_hydroxyl = 0
exclusive_carboxylic = 0
no_functional_groups = 0
multiple_groups = 0

for smiles, formula in species.items():
    fg = identify_functional_groups(smiles)
    
    has_carbonyl = fg['carbonyl'] > 0
    has_hydroxyl = fg['hydroxyl'] > 0
    has_carboxylic = fg['carboxylic'] > 0
    
    group_count = sum([has_carbonyl, has_hydroxyl, has_carboxylic])
    
    if group_count == 0:
        no_functional_groups += 1
    elif group_count == 1:
        if has_carbonyl:
            exclusive_carbonyl += 1
        elif has_hydroxyl:
            exclusive_hydroxyl += 1
        elif has_carboxylic:
            exclusive_carboxylic += 1
    else:  # group_count > 1
        multiple_groups += 1

# NOW these would add to total:
# no_functional_groups + exclusive_carbonyl + exclusive_hydroxyl + 
# exclusive_carboxylic + multiple_groups = Total_Non_Radical_Species ✓
```

**This is NOT currently implemented**, but could be added if needed!

---

## Summary Table

| Metric | What It Counts | Can Overlap? | Adds to Total? |
|--------|----------------|--------------|----------------|
| `Total_Non_Radical_Species` | All stable molecules | N/A | N/A |
| `Molecules_With_Carbonyl` | Molecules with ≥1 C=O | **YES** | **NO** |
| `Molecules_With_Hydroxyl` | Molecules with ≥1 OH | **YES** | **NO** |
| `Molecules_With_Carboxylic` | Molecules with ≥1 COOH | **YES** | **NO** |
| `Percent_With_*` | (Count / Total) × 100% | **YES** | **NO** |

**Key Point:** The functional group counts are **NOT mutually exclusive** - they measure presence/absence independently.

---

## Mathematical Relations

### What MUST be true:
```
0 ≤ Molecules_With_Carbonyl ≤ Total_Non_Radical_Species
0 ≤ Molecules_With_Hydroxyl ≤ Total_Non_Radical_Species
0 ≤ Molecules_With_Carboxylic ≤ Total_Non_Radical_Species
```

### What is NOT necessarily true:
```
Molecules_With_Carbonyl + Molecules_With_Hydroxyl + Molecules_With_Carboxylic 
≠ Total_Non_Radical_Species

(The sum can be larger OR smaller than the total!)
```

### Extreme cases:

**Case 1: No overlap (all mutually exclusive)**
```
Molecules_With_Carbonyl + Molecules_With_Hydroxyl + Molecules_With_Carboxylic 
≤ Total_Non_Radical_Species
```

**Case 2: Maximum overlap (all molecules have all three groups)**
```
Molecules_With_Carbonyl = Molecules_With_Hydroxyl = Molecules_With_Carboxylic 
= Total_Non_Radical_Species

Sum = 3 × Total_Non_Radical_Species
```

---

## Practical Implications

### For Analysis:

1. **Don't expect percentages to sum to 100%** - they measure independent properties

2. **To find molecules with NO functional groups:**
   ```
   Count them from detailed CSV: 
   Filter where Has_Carbonyl=No AND Has_Hydroxyl=No AND Has_Carboxylic=No
   ```

3. **To find molecules with ONLY one type:**
   ```
   Filter detailed CSV with complex conditions, e.g.:
   Has_Carbonyl=Yes AND Has_Hydroxyl=No AND Has_Carboxylic=No
   ```

4. **To find multi-functional molecules:**
   ```
   Filter where (Carbonyl_Count + Hydroxyl_Count + Carboxylic_Count) ≥ 2
   ```

### For Interpretation:

- **High percentage** (e.g., 60%) = This functional group is abundant in the network
- **Low percentage** (e.g., 5%) = This functional group is rare
- **Percentages > 50% for multiple groups** = Significant overlap, many multi-functional species
- **All percentages < 30%** = Diverse network with many different molecule types

---

## Want Exclusive Counts?

If you need to know **"molecules with ONLY X functional group"**, let me know and I can enhance the script to add:

1. Exclusive carbonyl count (carbonyl only, no other FGs)
2. Exclusive hydroxyl count (hydroxyl only, no other FGs)
3. Exclusive carboxylic count (carboxylic only, no other FGs)
4. Multi-functional count (has 2+ functional groups)
5. No functional groups count (no FGs detected)

These WOULD sum to `Total_Non_Radical_Species` = 100%! 

Let me know if you'd like this enhancement! 🎯
