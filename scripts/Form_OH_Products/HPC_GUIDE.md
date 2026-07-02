# Running on HPC Cluster

## Quick Answer
**Yes**, the script will work on HPC, but with some modifications needed for the cluster environment.

---

## 🖥️ HPC-Specific Setup

### 1. Check Internet Access

Most HPC clusters restrict internet on compute nodes:

```bash
# Test from login node
ping mechgen.ees250027.projects.jetstream-cloud.org

# If this works, you can run the script on the login node
# If not, you may need to request internet access or use a gateway node
```

**Recommendation:** Run on the **login node** (not as a job) because:
- Script is **I/O bound**, not compute intensive
- Needs internet access to MechGen website
- Won't consume significant resources

### 2. Install Python Packages

Without root access, use one of these methods:

#### Option A: User Installation (Simplest)
```bash
pip install --user beautifulsoup4 requests pandas lxml html5lib
```

#### Option B: Virtual Environment (Recommended)
```bash
# Create virtual environment
python3 -m venv ~/mechgen_env

# Activate it
source ~/mechgen_env/bin/activate

# Install packages
pip install beautifulsoup4 requests pandas lxml html5lib

# Later, to deactivate
deactivate
```

#### Option C: Conda (If available)
```bash
# Load conda module (if available)
module load anaconda3  # or similar

# Create environment
conda create -n mechgen python=3.9
conda activate mechgen

# Install packages
conda install beautifulsoup4 requests pandas lxml html5lib
```

### 3. Transfer Files to Cluster

```bash
# From your local machine
scp extract_branching_ratios.py username@cluster.edu:~/MechGen_Access/
scp mechGen.py username@cluster.edu:~/MechGen_Access/

# Or use rsync for entire directory
rsync -avz MechGen_Access/ username@cluster.edu:~/MechGen_Access/
```

### 4. Run the Script

```bash
# SSH to cluster
ssh username@cluster.edu

# Navigate to directory
cd ~/MechGen_Access

# Activate virtual environment (if using one)
source ~/mechgen_env/bin/activate

# Run script on login node (not as a job)
python extract_branching_ratios.py
```

---

## ⚡ Performance Optimization for HPC

### Parallel Processing

For processing many VOCs faster, use the parallel version:

```bash
python extract_branching_ratios_parallel.py
```

**How it works:**
- Creates 4-5 parallel MechGen sessions
- Each session processes different VOCs simultaneously
- Can be 4-5x faster for large lists

**Caution:** 
- ⚠️ Don't use too many processes (max 5) to avoid overwhelming the server
- Be respectful to the MechGen website

### Batch Processing

For very large VOC lists (100+ compounds), split into batches:

```python
# In extract_branching_ratios.py, modify the voc_list:

# Batch 1
voc_list = voc_list[0:100]

# Run, then change to Batch 2
voc_list = voc_list[100:200]

# etc.
```

---

## 🔒 Security Considerations

### Don't Hardcode Credentials

The scripts read your MechGen credentials from environment variables, so they
are never written into the code:

```python
import os
USERNAME = os.environ['MECHGEN_USER']
PASSWORD = os.environ['MECHGEN_PASS']
```

Set them in your shell before running (replace with your own credentials):
```bash
export MECHGEN_USER='your_username'
export MECHGEN_PASS='your_password'

# Or add to ~/.bashrc for persistence
echo "export MECHGEN_USER='your_username'" >> ~/.bashrc
echo "export MECHGEN_PASS='your_password'" >> ~/.bashrc
source ~/.bashrc
```

---

## 🐛 Common HPC Issues

### Issue 1: "No module named 'bs4'"
**Solution:** Packages not installed or virtual environment not activated
```bash
source ~/mechgen_env/bin/activate
pip install beautifulsoup4
```

### Issue 2: "Connection timed out"
**Cause:** No internet access on compute nodes  
**Solution:** Run on login node, not as SLURM/PBS job

### Issue 3: "Permission denied"
**Cause:** Installing to system directories  
**Solution:** Use `pip install --user` or virtual environment

### Issue 4: Script runs very slowly
**Cause:** High network latency  
**Solution:** 
```python
# In mechGen.py, increase timeout:
response = self.session.get(url, timeout=60)  # Increase from default
```

---

## 📊 Performance Comparison

| Environment | Speed (per VOC) | Best Use Case |
|-------------|-----------------|---------------|
| Local machine | ~2-3 seconds | Small lists (<20 VOCs) |
| HPC login node | ~3-5 seconds | Any size list |
| HPC parallel (4 processes) | ~1 second | Large lists (>50 VOCs) |

**Note:** Actual speed depends on network latency and MechGen server load.

---

## ✅ Best Practices for HPC

1. **Test with small list first** (3-5 compounds) to verify everything works
2. **Use login node**, not compute nodes (they often lack internet)
3. **Use virtual environment** to avoid version conflicts
4. **Start with serial script**, only use parallel if processing many VOCs
5. **Save intermediate results** in case of disconnection
6. **Use screen/tmux** for long runs:
   ```bash
   # Start screen session
   screen -S mechgen
   
   # Run script
   python extract_branching_ratios.py
   
   # Detach: Ctrl+A, then D
   # Reattach later: screen -r mechgen
   ```

---

## 🚀 Example HPC Workflow

```bash
# 1. SSH to cluster
ssh username@cluster.edu

# 2. Create and activate virtual environment
python3 -m venv ~/mechgen_env
source ~/mechgen_env/bin/activate

# 3. Install packages
pip install beautifulsoup4 requests pandas lxml html5lib

# 4. Navigate to directory
cd ~/MechGen_Access

# 5. Test with small list
# (Edit extract_branching_ratios.py to include just 3 VOCs)
python extract_branching_ratios.py

# 6. If successful, process full list
# (Edit to include all VOCs)
python extract_branching_ratios.py

# 7. Download results
# From local machine:
scp username@cluster.edu:~/MechGen_Access/branching_ratios.csv .
```

---

## 💡 Summary

| Aspect | Works on HPC? | Notes |
|--------|---------------|-------|
| Python compatibility | ✅ Yes | Use Python 3.6+ |
| Package installation | ✅ Yes | Use `--user` or venv |
| Internet access | ⚠️ Maybe | Login nodes usually OK, compute nodes often blocked |
| File I/O | ✅ Yes | Same as any system |
| Parallelization | ✅ Yes | Use parallel version for speed |
| As SLURM job | ❌ No | Compute nodes often lack internet |
| On login node | ✅ Yes | **Recommended approach** |

**Bottom line:** Run it on the **login node** with a **virtual environment**, and it will work just like on your local machine!
