import os
import requests
from bs4 import BeautifulSoup
import pandas as pd
import time
from typing import Dict, List, Optional

class MechGenClient:
    """
    Client for interacting with SAPRC MechGen website.
    
    This class handles:
    1. Authentication (login with username/password)
    2. Submitting SMILES queries
    3. Extracting H abstraction energy data
    """
    
    def __init__(self, username: str, password: str):
        """
        Initialize the MechGen client and authenticate.
        
        Args:
            username: Your MechGen username
            password: Your MechGen password
        """
        # Session maintains cookies and connection between requests
        self.session = requests.Session()
        self.base_url = "http://mechgen.ees250027.projects.jetstream-cloud.org:8000"
        self.username = username
        self.password = password
        
        # Set headers to mimic a real browser (some sites check this)
        self.session.headers.update({
            'User-Agent': 'Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36'
        })
        
        # Authenticate on initialization
        self.login()
    
    def login(self) -> bool:
        """
        Authenticate with MechGen website.
        
        Steps:
        1. GET the login page to find the form structure and any CSRF tokens
        2. POST credentials to the login endpoint
        3. Verify successful login
        
        Returns:
            bool: True if login successful, False otherwise
        """
        try:
            # Step 1: Get the homepage (which contains the login form)
            print("Accessing homepage...")
            homepage = self.session.get(self.base_url)
            
            if homepage.status_code != 200:
                print(f"✗ Could not access homepage: status {homepage.status_code}")
                return False
            
            # Step 2: Prepare login data
            # CONFIRMED field names from inspecting the website:
            # - Username field: 'user_name'
            # - Password field: 'userpass'
            login_data = {
                'user_name': self.username,
                'userpass': self.password,
            }
            
            # Step 3: POST the login form
            print("Submitting login credentials...")
            response = self.session.post(
                f"{self.base_url}/login",
                data=login_data,
                allow_redirects=True  # Follow redirects after login
            )
            
            # Step 4: Verify login success
            # The response contains the session interface, not a redirect
            if response.status_code == 200:
                # Look for signs of successful login
                if 'logged in as' in response.text.lower() and 'reactor for' in response.text.lower():
                    print("✓ Login successful!")
                    
                    # Extract session ID from the response
                    soup = BeautifulSoup(response.text, 'html.parser')
                    # Look for links or forms that contain the session ID
                    forms = soup.find_all('form')
                    if forms:
                        action = forms[0].get('action', '')
                        if action and '/MGc_' in action:
                            # Extract session path like /MGc_167310228/
                            self.session_path = action.rsplit('/', 1)[0]
                            print(f"  Session ID: {self.session_path}")
                        else:
                            self.session_path = None
                    
                    return True
                else:
                    print("⚠ Login may have failed - unexpected response")
                    print(f"Response snippet: {response.text[:200]}")
                    return False
            else:
                print(f"✗ Login failed with status code: {response.status_code}")
                return False
                
        except Exception as e:
            print(f"✗ Login error: {e}")
            return False
    
    def submit_smiles(self, smiles_string: str, compound_name: Optional[str] = None) -> Dict:
        """
        Submit a SMILES string to MechGen and get OH reaction data.
        
        Args:
            smiles_string: SMILES notation of the VOC
            compound_name: Optional name for the compound
        
        Returns:
            dict: Parsed results including reactions, rate constants, and energies
        """
        try:
            print(f"\nSubmitting SMILES: {smiles_string}")
            
            # Check if we have a session path
            if not hasattr(self, 'session_path') or not self.session_path:
                print("✗ No active session - please login first")
                return {'error': 'No active session'}
            
            # Step 1: Submit the SMILES to create the reactant
            build_url = f"{self.base_url}{self.session_path}/build"
            build_data = {'id': smiles_string}
            
            print(f"Creating reactant...")
            response = self.session.post(build_url, data=build_data)
            
            if response.status_code != 200:
                print(f"✗ Failed to create reactant: status {response.status_code}")
                return {'error': f'Status code {response.status_code}'}
            
            print("✓ Reactant created")
            
            # Parse the response to get object ID and initial data
            soup = BeautifulSoup(response.text, 'html.parser')
            results = self.parse_reactant_page(soup, response.url)
            
            # Step 2: Get OH reaction data
            import re
            oh_link = soup.find('a', href=re.compile(r'/react_OH'))
            if oh_link:
                oh_url = self.base_url + oh_link['href']
                print(f"Getting OH reaction data...")
                
                oh_response = self.session.get(oh_url)
                if oh_response.status_code == 200:
                    # Pass the raw HTML text, not BeautifulSoup object
                    oh_data = self.parse_oh_reactions(oh_response.text)
                    results['oh_reactions'] = oh_data
                    print(f"✓ Found {len(oh_data.get('pathways', []))} OH reaction pathways")
            
            return results
                
        except Exception as e:
            print(f"✗ Submission error: {e}")
            import traceback
            traceback.print_exc()
            return {'error': str(e)}
    
    def parse_reactant_page(self, soup: BeautifulSoup, url: str) -> Dict:
        """Parse the initial reactant creation page."""
        results = {
            'url': url,
            'compound_name': None,
            'smiles': None,
            'molecular_weight': None,
            'heat_of_formation_assigned': None,
            'heat_of_formation_estimated': None,
            'vapor_pressure': None,
            'voc_type': None,
            'groups': []
        }
        
        # Extract compound info from the page text
        text = soup.get_text()
        
        # SMILES
        import re
        smiles_match = re.search(r'Smiles string:\s*([^\s]+)', text)
        if smiles_match:
            results['smiles'] = smiles_match.group(1)
        
        # Molecular weight
        mw_match = re.search(r'Molecular weight.*?is\s+([\d.]+)', text)
        if mw_match:
            results['molecular_weight'] = float(mw_match.group(1))
        
        # Heat of formation
        hf_assigned = re.search(r'Assigned heat of formation is\s+([-\d.]+)', text)
        if hf_assigned:
            results['heat_of_formation_assigned'] = float(hf_assigned.group(1))
        
        hf_estimated = re.search(r'Estimated heat of formation is\s+([-\d.]+)', text)
        if hf_estimated:
            results['heat_of_formation_estimated'] = float(hf_estimated.group(1))
        
        # VOC Type
        voc_match = re.search(r'VOC Type\s*=\s*([^\n<]+)', text)
        if voc_match:
            results['voc_type'] = voc_match.group(1).strip()
        
        # Parse groups table
        groups_table = soup.find('table', border='2')
        if groups_table:
            rows = groups_table.find_all('tr')[1:]  # Skip header
            for row in rows:
                cols = row.find_all('td')
                if len(cols) >= 4:
                    group_data = {
                        'number': cols[0].get_text(strip=True),
                        'group': cols[1].get_text(strip=True),
                        'bonded_to': cols[2].get_text(strip=True),
                        'heat_of_formation': cols[3].get_text(strip=True)
                    }
                    results['groups'].append(group_data)
        
        return results
    
    def parse_oh_reactions(self, html_text: str) -> Dict:
        """Parse OH reaction data from the reaction page HTML.
        
        Args:
            html_text: Raw HTML string from the reaction page
            
        Returns:
            dict: OH reaction data with pathways and rate constants
        """
        oh_data = {
            'pathways': [],
            'rate_constant': None,
            'rate_constant_formula': None,
            'reference': None
        }
        
        # Extract rate constant
        import re
        rate_match = re.search(r'Assigned rate constant\s*=\s*([^\n]+)', html_text)
        if rate_match:
            oh_data['rate_constant'] = rate_match.group(1).strip()
        
        # Find reaction pathways with branching ratios
        # Pattern: Look for product SMILES in <A> tags followed by percentage
        # Format: <A HREF="...">PRODUCT</a> + H2O   <b>  (XX.X%)</b>
        pattern = r'<A HREF="[^"]+">([^<]+)</a>\s*\+\s*H2O\s*<b>\s*\((\d+\.?\d*)%\)</b>'
        matches = re.findall(pattern, html_text, re.IGNORECASE)
        
        # Get reactant name from the page
        reactant_match = re.search(r'Smiles string:\s*([^\s<]+)', html_text)
        if reactant_match:
            reactant_smiles = reactant_match.group(1).strip()
        else:
            reactant_smiles = "Unknown"
        
        # Process all matches
        for product, branching in matches:
            pathway = {
                'reactant': reactant_smiles,
                'product': product.strip(),
                'branching_ratio': float(branching)
            }
            oh_data['pathways'].append(pathway)
        
        return oh_data
    
    def parse_results(self, html_content: str, page_url: str) -> Dict:
        """
        Extract H abstraction energy and other relevant data from results page.
        
        Args:
            html_content: HTML content of the results page
            page_url: URL of the results page
        
        Returns:
            dict: Extracted data including H abstraction energies
        """
        soup = BeautifulSoup(html_content, 'html.parser')
        
        results = {
            'url': page_url,
            'h_abstraction_energies': [],
            'reactions': [],
            'species': [],
            'rate_constants': [],
            'raw_data': {}
        }
        
        # Strategy for extracting data:
        # 1. Look for tables (most common way to display results)
        tables = soup.find_all('table')
        print(f"Found {len(tables)} table(s) on results page")
        
        for idx, table in enumerate(tables):
            print(f"\nParsing table {idx + 1}...")
            # Convert HTML table to pandas DataFrame for easier manipulation
            try:
                df = pd.read_html(str(table))[0]
                print(f"Table shape: {df.shape}")
                print(f"Columns: {df.columns.tolist()}")
                
                # Look for H abstraction related columns
                # Common column names might include:
                # 'H Abstraction Energy', 'Energy (kcal/mol)', 'Site', 'Position'
                for col in df.columns:
                    if 'abstraction' in str(col).lower() or 'energy' in str(col).lower():
                        results['h_abstraction_energies'].append({
                            'table_index': idx,
                            'column': col,
                            'data': df[col].tolist()
                        })
                
                results['raw_data'][f'table_{idx}'] = df.to_dict()
                
            except Exception as e:
                print(f"Could not parse table {idx}: {e}")
        
        # 2. Look for specific div or span elements with data
        # Example: <div class="result-item">H Abstraction: 85.3 kcal/mol</div>
        result_divs = soup.find_all('div', class_=['result', 'output', 'data'])
        for div in result_divs:
            text = div.get_text(strip=True)
            if 'abstraction' in text.lower():
                results['reactions'].append(text)
        
        # 3. Look for download buttons or links to detailed results
        download_links = soup.find_all('a', href=True)
        for link in download_links:
            if 'download' in link.get('href', '').lower() or 'export' in link.text.lower():
                results['download_url'] = self.base_url + link['href']
        
        return results
    
    def download_results(self, download_url: str, filename: str = 'mechgen_results.csv'):
        """
        Download results file if available.
        
        Args:
            download_url: URL to download from
            filename: Local filename to save as
        """
        try:
            response = self.session.get(download_url)
            if response.status_code == 200:
                with open(filename, 'wb') as f:
                    f.write(response.content)
                print(f"✓ Results saved to {filename}")
                return True
            else:
                print(f"✗ Download failed: {response.status_code}")
                return False
        except Exception as e:
            print(f"✗ Download error: {e}")
            return False
    
    def inspect_page(self, url: str = None):
        """
        Helper method to inspect a page's HTML structure for debugging.
        
        Args:
            url: URL to inspect (default: base_url)
        """
        if url is None:
            url = self.base_url
        
        response = self.session.get(url)
        soup = BeautifulSoup(response.text, 'html.parser')
        
        print(f"\n=== Inspecting {url} ===")
        print(f"Status: {response.status_code}")
        print(f"\nForms found: {len(soup.find_all('form'))}")
        
        for idx, form in enumerate(soup.find_all('form')):
            print(f"\nForm {idx + 1}:")
            print(f"  Action: {form.get('action')}")
            print(f"  Method: {form.get('method')}")
            print(f"  Input fields:")
            for inp in form.find_all('input'):
                print(f"    - {inp.get('name')}: type={inp.get('type')}, value={inp.get('value')}")
            for textarea in form.find_all('textarea'):
                print(f"    - {textarea.get('name')}: [textarea]")
            for select in form.find_all('select'):
                print(f"    - {select.get('name')}: [select]")
        
        print(f"\nButtons found: {len(soup.find_all('button'))}")
        for btn in soup.find_all('button'):
            print(f"  - {btn.get_text(strip=True)}: type={btn.get('type')}, name={btn.get('name')}")
        
        return soup


# ============================================================================
# USAGE EXAMPLES
# ============================================================================

def main():
    """
    Example usage of the MechGen client.
    """
    
    # Step 1: Initialize with your credentials
    # Credentials are read from environment variables so they are never
    # committed to the repository. Set them before running:
    #   export MECHGEN_USER='your_username'
    #   export MECHGEN_PASS='your_password'
    client = MechGenClient(
        username=os.environ['MECHGEN_USER'],
        password=os.environ['MECHGEN_PASS']
    )
    
    # Step 2: Inspect the website structure (useful for debugging)
    print("\n" + "="*60)
    print("INSPECTING WEBSITE STRUCTURE")
    print("="*60)
    # Uncomment to inspect pages:
    # client.inspect_page()  # Inspect home/login page
    # client.inspect_page(f"{client.base_url}/mechgen")  # Inspect submission page
    
    # Step 3: Submit SMILES queries
    print("\n" + "="*60)
    print("SUBMITTING QUERIES")
    print("="*60)
    
    # Example VOC SMILES strings
    test_compounds = [
        ('CCO', 'Ethanol'),
        ('CC(C)O', 'Isopropanol'),
        # Add your VOCs here
    ]
    
    all_results = []
    
    for smiles, name in test_compounds:
        results = client.submit_smiles(smiles, name)
        all_results.append({
            'compound': name,
            'smiles': smiles,
            'results': results
        })
        
        # Print summary
        print(f"\nResults for {name} ({smiles}):")
        if 'h_abstraction_energies' in results and results['h_abstraction_energies']:
            print("  H Abstraction Energies found:")
            for energy_data in results['h_abstraction_energies']:
                print(f"    {energy_data}")
        else:
            print("  No H abstraction energies found - may need to adjust parsing logic")
        
        # Be respectful to the server - don't spam requests
        time.sleep(2)
    
    # Step 4: Save results to CSV
    print("\n" + "="*60)
    print("SAVING RESULTS")
    print("="*60)
    
    # Convert to DataFrame for easy analysis
    df_results = pd.DataFrame(all_results)
    df_results.to_csv('mechgen_output.csv', index=False)
    print("✓ Results saved to mechgen_output.csv")
    
    return all_results


if __name__ == "__main__":
    # Run the main function
    results = main()