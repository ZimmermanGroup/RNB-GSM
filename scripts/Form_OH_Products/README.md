# SAPRC MechGen Branching Ratio Extractor

## Overview
This script automatically extracts H abstraction branching ratios from the SAPRC MechGen website for volatile organic compounds (VOCs).

## Files
- `mechGen.py` - Main client class for interacting with MechGen
- `extract_branching_ratios.py` - Script to extract branching ratios for multiple VOCs
- `branching_ratios.csv` - Output file with all extracted data

---

## 📋 Step-by-Step Execution Guide

### Step 1: Navigate to the Script Directory
```bash
cd "/Users/paras/Desktop/Atmospheric Project/Repository/Atmospheric-Reactions/scripts/MechGen_Access"
```

### Step 2: Install Required Python Packages
The script needs these packages to work:
```bash
pip install beautifulsoup4 requests pandas lxml html5lib
```

**What these packages do:**
- `beautifulsoup4` - Parses HTML from websites
- `requests` - Makes HTTP requests to the MechGen website
- `pandas` - Handles data in tables and saves to CSV
- `lxml`, `html5lib` - Help parse HTML tables

### Step 3: Add Your VOC SMILES Strings
Open `extract_branching_ratios.py` in a text editor and find the `voc_list`:

```python
voc_list = [
    ('CCO', 'Ethanol'),              # Example 1
    ('CC(C)O', 'Isopropanol'),       # Example 2
    # Add your compounds below:
    ('YOUR_SMILES_HERE', 'Compound Name'),
    ('C(C)CCC', 'Your Next Compound'),
]
```

**Format:** `('SMILES_STRING', 'Descriptive_Name')`

### Step 4: Run the Script
```bash
python extract_branching_ratios.py
```

Or if using the pixi environment:
```bash
"/Users/paras/Desktop/Atmospheric Project/Repository/Atmospheric-Reactions/.pixi/envs/default/bin/python" extract_branching_ratios.py
```

### Step 5: Wait for Completion
The script will:
- ✓ Login to MechGen
- ✓ Process each compound (shows progress in terminal)
- ✓ Extract branching ratios
- ✓ Save results to `branching_ratios.csv`

**Example output you'll see:**
```
======================================================================
Processing: Isopropanol (CC(C)O)
======================================================================
Submitting SMILES: CC(C)O
Creating reactant...
✓ Reactant created
Getting OH reaction data...
✓ Found 3 OH reaction pathways

✓ Found 3 H abstraction pathways:
  1. CC(C)O → CH3-CH(CH2.)-OH
     Branching ratio: 15.2%
  2. CC(C)O → CH3-C[.](CH3)-OH
     Branching ratio: 82.8%
  3. CC(C)O → CH3-CH[O.]-CH3
     Branching ratio: 2.1%
```

### Step 6: View Results
Open `branching_ratios.csv` to see your results:

```csv
reactant_smiles,product_smiles,branching_ratio
CC(C)O,CH3-CH(CH2.)-OH,15.2
CC(C)O,CH3-C[.](CH3)-OH,82.8
CC(C)O,CH3-CH[O.]-CH3,2.1
```

You can open this in Excel, Google Sheets, or any CSV viewer.

---

## 🔧 Technical Details: How This Works

### Overview of Web Scraping Process
This script uses **web scraping** to automatically interact with the MechGen website, just like you would manually but much faster.

### Main Python Concepts Used

#### 1. **`requests` Library - Making HTTP Requests**
```python
import requests

session = requests.Session()
response = session.get(url)      # Gets a webpage
response = session.post(url, data={...})  # Submits a form
```

**What it does:** 
- `Session()` - Maintains login state (cookies) across multiple requests
- `get()` - Retrieves a webpage (like clicking a link)
- `post()` - Submits form data (like filling out username/password and clicking "Submit")

#### 2. **`BeautifulSoup` Library - Parsing HTML**
```python
from bs4 import BeautifulSoup

soup = BeautifulSoup(html_text, 'html.parser')
link = soup.find('a', href=re.compile(r'/react_OH'))  # Find a specific link
```

**What it does:**
- Parses HTML into a searchable structure
- Finds specific elements (links, forms, tables) in the webpage

#### 3. **`re` (Regular Expressions) - Extracting Data**
```python
import re

pattern = r'<A HREF="[^"]+">([^<]+)</a>\s*\+\s*H2O\s*<b>\s*\((\d+\.?\d*)%\)</b>'
matches = re.findall(pattern, html_text)
```

**What it does:**
- Searches for text patterns in HTML
- Extracts product SMILES and percentages from patterns like:
  ```html
  <A HREF="...">CH3-C[.](CH3)-OH</a> + H2O   <b>  (82.8%)</b>
  ```

#### 4. **`pandas` Library - Data Management**
```python
import pandas as pd

df = pd.DataFrame(all_data)
df.to_csv('branching_ratios.csv', index=False)
```

**What it does:**
- Organizes data into tables
- Saves to CSV format for easy use

### Step-by-Step Workflow

#### **Step 1: Login to MechGen**
```python
# Get homepage
homepage = session.get(base_url)

# Submit login form
# Credentials are read from environment variables, never hardcoded.
# Set them first: export MECHGEN_USER=... ; export MECHGEN_PASS=...
login_data = {
    'user_name': os.environ['MECHGEN_USER'],
    'userpass': os.environ['MECHGEN_PASS']
}
response = session.post(f"{base_url}/login", data=login_data)
```

**What happens:**
1. Script accesses the homepage
2. Sends username/password to `/login` endpoint
3. Server returns a session cookie
4. `Session()` automatically includes this cookie in future requests (keeps you logged in)

#### **Step 2: Submit SMILES String**
```python
build_url = f"{base_url}{session_path}/build"
build_data = {'id': 'CC(C)O'}  # SMILES goes in 'id' field
response = session.post(build_url, data=build_data)
```

**What happens:**
1. Posts SMILES to the `/build` endpoint
2. MechGen creates a reactant molecule
3. Returns a page with molecule properties and reaction options

#### **Step 3: Click "React with OH" Button**
```python
# Find the OH reaction link in the HTML
soup = BeautifulSoup(response.text, 'html.parser')
oh_link = soup.find('a', href=re.compile(r'/react_OH'))

# Click it (make GET request to that URL)
oh_url = base_url + oh_link['href']
oh_response = session.get(oh_url)
```

**What happens:**
1. BeautifulSoup finds the "React with OH" link
2. Script navigates to that URL
3. MechGen calculates H abstraction reactions

#### **Step 4: Extract Branching Ratios**
```python
# Use regex to find product SMILES and percentages
pattern = r'<A HREF="[^"]+">([^<]+)</a>\s*\+\s*H2O\s*<b>\s*\((\d+\.?\d*)%\)</b>'
matches = re.findall(pattern, html_text)

for product, branching in matches:
    pathway = {
        'reactant_smiles': 'CC(C)O',
        'product_smiles': product.strip(),
        'branching_ratio': float(branching)
    }
```

**What happens:**
1. Regex searches HTML for patterns containing product names and percentages
2. Extracts data from HTML like:
   ```html
   <A HREF="...">CH3-C[.](CH3)-OH</a> + H2O   <b>  (82.8%)</b>
   ```
3. Stores as structured data

#### **Step 5: Save to CSV**
```python
df = pd.DataFrame(all_data)
df.to_csv('branching_ratios.csv', index=False)
```

**What happens:**
1. Converts list of dictionaries to DataFrame (table)
2. Saves to CSV file

---

## 📊 Output Format

The CSV file contains three columns:

| Column | Description | Example |
|--------|-------------|---------|
| `reactant_smiles` | Input SMILES string | `CC(C)O` |
| `product_smiles` | Radical product SMILES | `CH3-C[.](CH3)-OH` |
| `branching_ratio` | H abstraction percentage | `82.8` |

**Example:**
```csv
reactant_smiles,product_smiles,branching_ratio
CC(C)O,CH3-CH(CH2.)-OH,15.2
CC(C)O,CH3-C[.](CH3)-OH,82.8
CC(C)O,CH3-CH[O.]-CH3,2.1
```

---

## 💡 Tips & Troubleshooting

### Common Issues

**1. "ModuleNotFoundError: No module named 'bs4'"**
- **Solution:** Install required packages:
  ```bash
  pip install beautifulsoup4 requests pandas lxml html5lib
  ```

**2. "Login failed"**
- **Solution:** Check username and password in `extract_branching_ratios.py`

**3. "No pathways found" for a compound**
- **Reason:** The compound may not react with OH radicals, or SMILES is invalid
- **Solution:** Verify SMILES string is correct

**4. Script runs but CSV is empty**
- **Reason:** HTML format may have changed on the website
- **Solution:** Check the saved HTML files for debugging

### Performance Tips
- Script waits 1 second between compounds to avoid overloading the server
- For large lists, run overnight or in batches

---

## 🔬 Understanding the Science

### What are Branching Ratios?
When a VOC reacts with OH radicals, hydrogen can be abstracted from different positions. The **branching ratio** tells you the probability of abstraction at each site.

**Example for Isopropanol:**
```
       CH₃
        |
    H₃C-CH-OH  + OH → Products
```

Three possible H abstraction sites:
1. From -CH₃ groups → 15.2% probability
2. From -CH- group → 82.8% probability (most favorable!)
3. From -OH group → 2.1% probability

### Why This Matters for Atmospheric Chemistry
- Higher branching ratios indicate more reactive sites
- Helps predict atmospheric degradation pathways
- Essential for modeling VOC oxidation mechanisms
