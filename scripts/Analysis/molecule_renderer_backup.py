"""
molecule_renderer.py

Standardized molecule rendering utilities for the Atmospheric Reactions Project.
This module provides publication-quality molecular structure images using RDKit.

Standard Configuration (Publication Quality):
- Size: 800×800 pixels
- Bond width: 2.5
- Font size: 35
- Hydrogen display: hetero (only heteroatoms)
- Outputs: Two SVG files (transparent and white background)

Author: Atmospheric Reactions Project
Date: December 2025
"""

from pathlib import Path
from typing import Optional, Union, Tuple
from rdkit import Chem
from rdkit.Chem import Draw
import re


def generate_molecule_image(
    smile: str,
    output_path: Union[str, Path]
) -> Optional[Tuple[str, str]]:
    """
    Generate publication-quality molecular structure SVG images from a SMILES string.
    
    Creates TWO SVG files:
    1. Transparent background (filename_transparent.svg)
    2. White background (filename_white.svg)
    
    Uses standardized settings optimized for publication quality:
    - Image size: 800×800 pixels
    - Bond width: 2.5
    - Font size: 35
    - Shows only heteroatom hydrogens
    
    Args:
        smile (str): SMILES string of the molecule
        output_path (Union[str, Path]): Base output path (without _transparent/_white suffix)
                                       Extension should be .svg
    
    Returns:
        Optional[Tuple[str, str]]: Tuple of (transparent_path, white_path) or None if rendering fails
    
    Example:
        >>> generate_molecule_image("CCO", "ethanol.svg")
        # Creates: ethanol_transparent.svg and ethanol_white.svg
    """
    try:
        # Parse SMILES
        mol = Chem.MolFromSmiles(smile)
        if mol is None:
            print(f"⚠️  Could not parse SMILES: {smile[:50]}...")
            return None
        
        # Prepare output paths
        output_path = Path(output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        
        # Remove .svg extension if present to add suffixes
        base_name = output_path.stem
        output_dir = output_path.parent
        
        transparent_path = output_dir / f"{base_name}_transparent.svg"
        white_path = output_dir / f"{base_name}_white.svg"
        
        # Generate SVG with transparent background
        drawer_trans = Draw.rdMolDraw2D.MolDraw2DSVG(800, 800)
        
        # Configure drawing options
        drawer_trans.drawOptions().addAtomIndices = False
        drawer_trans.drawOptions().addBondIndices = False
        drawer_trans.drawOptions().bondLineWidth = 2.5
        drawer_trans.drawOptions().minFontSize = 35
        drawer_trans.drawOptions().maxFontSize = 35
        drawer_trans.drawOptions().annotationFontScale = 0.8
        
        # Draw molecule
        drawer_trans.DrawMolecule(mol)
        drawer_trans.FinishDrawing()
        
        # Get SVG string and make transparent
        svg_transparent = drawer_trans.GetDrawingText()
        svg_transparent = _make_svg_transparent(svg_transparent)
        
        # Save transparent SVG
        with open(transparent_path, 'w') as f:
            f.write(svg_transparent)
        
        # Generate SVG with white background
        drawer_white = Draw.rdMolDraw2D.MolDraw2DSVG(800, 800)
        
        # Configure drawing options (same as transparent)
        drawer_white.drawOptions().addAtomIndices = False
        drawer_white.drawOptions().addBondIndices = False
        drawer_white.drawOptions().bondLineWidth = 2.5
        drawer_white.drawOptions().minFontSize = 35
        drawer_white.drawOptions().maxFontSize = 35
        drawer_white.drawOptions().annotationFontScale = 0.8
        
        # Draw molecule
        drawer_white.DrawMolecule(mol)
        drawer_white.FinishDrawing()
        
        # Get SVG string and ensure white background
        svg_white = drawer_white.GetDrawingText()
        svg_white = _ensure_white_background(svg_white)
        
        # Save white SVG
        with open(white_path, 'w') as f:
            f.write(svg_white)
        
        print(f"✓ Generated transparent: {transparent_path}")
        print(f"✓ Generated white: {white_path}")
        
        return (str(transparent_path), str(white_path))
    
    except Exception as e:
        print(f"⚠️  Error generating molecule images: {e}")
        import traceback
        traceback.print_exc()
        return None


def batch_generate_molecules(svg_data: str) -> str:
    """
    Post-process SVG data to ensure transparent background.
    
    Removes white background rectangles and fill attributes that create
    opaque backgrounds in SVG images.
    
    Args:
        svg_data (str): Original SVG data string
    
    Returns:
        str: SVG data with transparent background
    """
    # Remove all rect elements with white or similar fills
    svg_data = re.sub(r'<rect[^>]*fill\s*=\s*["\'](?:white|#fff(?:fff)?|rgb\(255,\s*255,\s*255\))["\'][^>]*>\s*</rect>', '', svg_data, flags=re.IGNORECASE)
    svg_data = re.sub(r'<rect[^>]*fill\s*=\s*["\'](?:white|#fff(?:fff)?|rgb\(255,\s*255,\s*255\))["\'][^>]*/>', '', svg_data, flags=re.IGNORECASE)
    
    # Remove rect at origin (usually background)
    svg_data = re.sub(r'<rect\s+x=["\']0["\']\s+y=["\']0["\'][^>]*/>', '', svg_data, flags=re.IGNORECASE)
    svg_data = re.sub(r'<rect\s+x=["\']0["\']\s+y=["\']0["\'][^>]*>\s*</rect>', '', svg_data, flags=re.IGNORECASE)
    
    # Remove any rect with 'background' in id or class
    svg_data = re.sub(r'<rect[^>]*(?:id|class)\s*=\s*["\'][^"\']*background[^"\']*["\'][^>]*/>', '', svg_data, flags=re.IGNORECASE)
    svg_data = re.sub(r'<rect[^>]*(?:id|class)\s*=\s*["\'][^"\']*background[^"\']*["\'][^>]*>\s*</rect>', '', svg_data, flags=re.IGNORECASE)
    
    # Remove fill from svg root element
    svg_data = re.sub(r'(<svg[^>]*)\s+fill\s*=\s*["\'][^"\']*["\']', r'\1', svg_data, flags=re.IGNORECASE)
    
    # Remove style with white background from svg root
    svg_data = re.sub(r'(<svg[^>]*)\s+style\s*=\s*["\'][^"\']*background(?:-color)?\s*:\s*(?:white|#fff)[^"\']*["\']', r'\1', svg_data, flags=re.IGNORECASE)
    
    # Ensure transparent background style
    if 'style=' not in svg_data[:300]:
        svg_data = svg_data.replace('<svg', '<svg style="background:transparent"', 1)
    elif 'background' not in svg_data[:300]:
        # Add to existing style
        svg_data = re.sub(r'(<svg[^>]*style=["\'])([^"\']*)', r'\1background:transparent;\2', svg_data, count=1)
    
    return svg_data


def _ensure_white_background(svg_data: str) -> str:
    """
    Post-process SVG data to ensure white background.
    
    Adds or ensures a white background rectangle in SVG.
    
    Args:
        svg_data (str): Original SVG data string
    
    Returns:
        str: SVG data with white background
    """
    # Check if there's already a white background rect
    has_white_bg = re.search(r'<rect[^>]*fill\s*=\s*["\'](?:white|#fff(?:fff)?)["\']', svg_data, flags=re.IGNORECASE)
    
    if not has_white_bg:
        # Add white background rect after opening svg tag
        # Find the svg dimensions
        width_match = re.search(r'width=["\'](\d+)', svg_data)
        height_match = re.search(r'height=["\'](\d+)', svg_data)
        
        width = width_match.group(1) if width_match else '800'
        height = height_match.group(1) if height_match else '800'
        
        # Create white background rect
        white_rect = f'<rect width="{width}" height="{height}" fill="white"/>'
        
        # Insert after opening svg tag
        svg_data = re.sub(r'(<svg[^>]*>)', rf'\1{white_rect}', svg_data, count=1)
    
    # Ensure style has white background
    if 'style=' not in svg_data[:300]:
        svg_data = svg_data.replace('<svg', '<svg style="background:white"', 1)
    elif 'background' not in svg_data[:300]:
        svg_data = re.sub(r'(<svg[^>]*style=["\'])([^"\']*)', r'\1background:white;\2', svg_data, count=1)
    
    return svg_data


if __name__ == "__main__":
    """
    Test the molecule renderer with sample molecules.
    """
    print("=" * 70)
    print("Molecule Renderer - RDKit SVG Generator")
    print("Generates two SVG files per molecule:")
    print("  1. Transparent background")
    print("  2. White background")
    print("=" * 70)
    
    # Test molecules
    test_smiles = {
        "Ethanol": "CCO",
        "Acetic Acid": "CC(=O)O",
        "Benzene": "c1ccccc1",
        "iso-Pentane": "CC(C)CC",
        "n-Pentane": "CCCCC"
    }
    
    # Create test output directory
    test_dir = Path("test_molecule_renders")
    test_dir.mkdir(exist_ok=True)
    
    print(f"\n📁 Test output directory: {test_dir}\n")
    
    # Generate individual test images
    print("Generating molecule images:")
    print("-" * 70)
    for name, smile in test_smiles.items():
        output_path = test_dir / f"{name.lower().replace(' ', '_')}.svg"
        result = generate_molecule_image(smile, output_path)
        if result:
            print(f"  ✓ {name}: Generated both versions")
    
    # Test batch generation
    print("\nBatch generation test:")
    print("-" * 70)
    batch_dir = test_dir / "batch_test"
    smiles_batch = list(test_smiles.values())
    batch_generate_molecules(smiles_batch, batch_dir, prefix="molecule")
    
    print("\n" + "=" * 70)
    print(f"✓ All tests completed! Check output in: {test_dir.absolute()}")
    print("\n📂 Output structure:")
    print(f"  {test_dir}/")
    print("    <name>_transparent.svg  : Transparent background")
    print("    <name>_white.svg        : White background")
    print(f"  {test_dir}/batch_test/")
    print("    molecule_###_transparent.svg")
    print("    molecule_###_white.svg")
    print("=" * 70)
