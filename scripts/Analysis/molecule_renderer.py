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
        drawer_trans = Draw.rdMolDraw2D.MolDraw2DSVG(500, 300)
        
        # Configure drawing options
        drawer_trans.drawOptions().addAtomIndices = False
        drawer_trans.drawOptions().addBondIndices = False
        drawer_trans.drawOptions().bondLineWidth = 8
        # drawer_trans.drawOptions().fixedBondLength = 80
        drawer_trans.drawOptions().minFontSize = 65
        drawer_trans.drawOptions().maxFontSize = 65
        drawer_trans.drawOptions().annotationFontScale = 0.7
        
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
        drawer_white.drawOptions().bondLineWidth = 8
        # drawer_white.drawOptions().fixedBondLength = 80
        drawer_white.drawOptions().minFontSize = 65
        drawer_white.drawOptions().maxFontSize = 65
        drawer_white.drawOptions().annotationFontScale = 0.7
        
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


def generate_molecule_image_indigo(
    smile: str,
    output_path: Union[str, Path],
    img_size: int = 500
) -> Optional[str]:
    """
    Generate molecule image using Indigo renderer with compact settings.
    
    This function uses Indigo for rendering with settings optimized for
    compact display (200×200 pixels). Suitable for thumbnails and quick previews.
    
    Configuration:
    - Size: 200×200 pixels (configurable)
    - Output format: PNG
    - Background: White
    - Margins: 10px
    - Label mode: hetero (only heteroatoms)
    - Coloring: enabled
    
    Args:
        smile (str): SMILES string of the molecule
        output_path (Union[str, Path]): Output path for PNG file
        img_size (int): Image size in pixels (default: 200)
    
    Returns:
        Optional[str]: Path to generated PNG file, or None if rendering fails
    
    Example:
        >>> generate_molecule_image_indigo("CCO", "ethanol.png")
        # Creates: ethanol.png (200×200)
    """
    try:
        from indigo import Indigo
        from indigo.renderer import IndigoRenderer
        
        # Initialize Indigo
        indigo = Indigo()
        renderer = IndigoRenderer(indigo)
        
        # Configure Indigo rendering options
        indigo.setOption('render-output-format', 'png')
        indigo.setOption('render-background-color', '1.0, 1.0, 1.0')
        indigo.setOption('render-image-size', img_size, img_size)
        indigo.setOption('render-margins', 10, 10)
        indigo.setOption('render-stereo-style', 'none')
        indigo.setOption('render-label-mode', 'hetero')
        indigo.setOption('render-coloring', True)

        indigo.setOption("render-font-size", "35")
        # indigo.setOption("render-margins", "15, 15")
        # indigo.setOption("render-coloring", "true")
        # indigo.setOption("render-image-width", 800)
        # indigo.setOption("render-image-height", 800)
        indigo.setOption("render-relative-thickness", "1.1")
        # indigo.setOption("render-bond-length", "60")
        # indigo.setOption("render-bond-width", "10")
        # indigo.setOption("render-label-mode", "hetero")  # Show only heteroatoms
        # indigo.setOption("render-implicit-hydrogens-visible", "false")
        
        # Parse SMILES and generate image
        output_path = Path(output_path)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        
        mol0=Chem.MolFromSmiles(smile)
        smile0 = Chem.MolToSmiles(mol0)
        mol = indigo.loadMolecule(smile0)
        mol.layout()
        renderer.renderToFile(mol, str(output_path))
        
        print(f"✓ Generated Indigo PNG: {output_path}")
        return str(output_path)
    
    except ImportError:
        print(f"⚠️  Indigo not available. Please install: pip install epam.indigo")
        return None
    except Exception as e:
        print(f"⚠️  Error generating Indigo image: {e}")
        import traceback
        traceback.print_exc()
        return None


def batch_generate_molecules(
    smiles_list: list,
    output_dir: Union[str, Path],
    prefix: str = "mol"
) -> list:
    """
    Generate molecule images for a batch of SMILES strings.
    
    Args:
        smiles_list (list): List of SMILES strings
        output_dir (Union[str, Path]): Directory to save images
        prefix (str): Prefix for output filenames. Default: "mol"
    
    Returns:
        list: List of tuples (transparent_path, white_path) for successfully generated molecules
    
    Example:
        >>> smiles = ["CCO", "CC(=O)O", "c1ccccc1"]
        >>> batch_generate_molecules(smiles, "output/molecules")
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    generated_files = []
    
    for i, smile in enumerate(smiles_list):
        output_path = output_dir / f"{prefix}_{i+1:03d}.svg"
        result = generate_molecule_image(smile, output_path)
        if result:
            generated_files.append(result)
            print(f"✓ Generated: {prefix}_{i+1:03d}")
        else:
            print(f"✗ Failed: SMILES #{i+1}")
    
    print(f"\n✓ Successfully generated {len(generated_files)}/{len(smiles_list)} molecule pairs")
    return generated_files


def _make_svg_transparent(svg_data: str) -> str:
    """
    Post-process SVG data to ensure transparent background.
    
    Removes white background rectangles and fill attributes that create
    opaque backgrounds in SVG images.
    
    Args:
        svg_data (str): Original SVG data string
    
    Returns:
        str: Modified SVG data with transparent background
    """
    # Remove ALL rect elements that could be backgrounds (more aggressive)
    # RDKit often creates a rect with stroke='none' and fill='#FFFFFF' at the start
    svg_data = re.sub(r'<rect[^>]*fill=[\'"](?:#FFFFFF|white)[\'"][^>]*/>', '', svg_data, flags=re.IGNORECASE)
    svg_data = re.sub(r'<rect[^>]*style=[\'"][^"\']*fill\s*:\s*(?:#FFFFFF|white)[^"\']*[\'"][^>]*/>', '', svg_data, flags=re.IGNORECASE)
    
    # NEW: Remove rect with style attribute containing fill:#FFFFFF (the actual problem!)
    svg_data = re.sub(r'<rect[^>]*style=[\'"][^"\']*fill:#FFFFFF[^"\']*[\'"][^>]*>.*?</rect>', '', svg_data, flags=re.IGNORECASE | re.DOTALL)
    svg_data = re.sub(r'<rect[^>]*style=[\'"][^"\']*fill:#FFFFFF[^"\']*[\'"][^>]*/>', '', svg_data, flags=re.IGNORECASE)
    
    # Remove rect at origin with full canvas size (these are always backgrounds)
    svg_data = re.sub(r'<rect\s+[^>]*x=[\'"]0(?:\.0)?[\'"][^>]*y=[\'"]0(?:\.0)?[\'"][^>]*width=[\'"](?:800|500)(?:\.0)?[\'"][^>]*height=[\'"](?:800|300)(?:\.0)?[\'"][^>]*>', '', svg_data)
    svg_data = re.sub(r'<rect\s+[^>]*width=[\'"](?:800|500)(?:\.0)?[\'"][^>]*height=[\'"](?:800|300)(?:\.0)?[\'"][^>]*x=[\'"]0(?:\.0)?[\'"][^>]*y=[\'"]0(?:\.0)?[\'"][^>]*>', '', svg_data)
    
    # Remove any rect with stroke='none' or stroke:none at the beginning (typical RDKit background pattern)
    svg_data = re.sub(r'<rect\s+[^>]*stroke=[\'"]none[\'"][^>]*/>', '', svg_data)
    svg_data = re.sub(r'<rect\s+[^>]*style=[\'"][^"\']*stroke\s*:\s*none[^"\']*[\'"][^>]*>.*?</rect>', '', svg_data, flags=re.DOTALL)
    svg_data = re.sub(r'<rect\s+[^>]*style=[\'"][^"\']*stroke\s*:\s*none[^"\']*[\'"][^>]*/>', '', svg_data)
    
    # Remove any background-related id or class rects
    svg_data = re.sub(r'<rect[^>]*id=[\'"]background[\'"][^>]*/>', '', svg_data, flags=re.IGNORECASE)
    svg_data = re.sub(r'<rect[^>]*class=[\'"]background[\'"][^>]*/>', '', svg_data, flags=re.IGNORECASE)
    
    # Strip any fill attribute from the svg element itself
    svg_data = re.sub(r'(<svg[^>]*)\s+fill=[\'"][^"\']*[\'"]', r'\1', svg_data)
    
    # Strip any background-color style from svg element
    svg_data = re.sub(r'(<svg[^>]*style=[\'"][^"\']*?)background-color\s*:\s*[^;"\']+(;?)', r'\1\2', svg_data)
    
    # Ensure svg element has explicit transparent background
    # First remove any existing style attribute
    svg_match = re.search(r'<svg([^>]*)>', svg_data)
    if svg_match:
        svg_attrs = svg_match.group(1)
        # If there's already a style attribute, append to it
        if 'style=' in svg_attrs:
            svg_data = re.sub(
                r'(<svg[^>]*style=[\'"])([^"\']*?)(["\'])',
                r'\1\2;background:none;background-color:transparent\3',
                svg_data,
                count=1
            )
        else:
            # Add new style attribute
            svg_data = re.sub(
                r'<svg',
                '<svg style="background:none;background-color:transparent"',
                svg_data,
                count=1
            )
    
    return svg_data


def _ensure_white_background(svg_data: str) -> str:
    """
    Post-process SVG data to ensure white background.
    
    Adds a white background rectangle if not present.
    
    Args:
        svg_data (str): Original SVG data string
    
    Returns:
        str: Modified SVG data with white background
    """
    # Check if there's already a white background rect
    has_white_bg = bool(re.search(r'<rect[^>]*fill=[\'"](?:white|#FFFFFF)[\'"]', svg_data))
    
    if not has_white_bg:
        # Add white background rectangle at the beginning
        white_rect = '<rect width="800" height="800" fill="white"/>'
        svg_data = re.sub(
            r'(<svg[^>]*>)',
            r'\1\n' + white_rect,
            svg_data,
            count=1
        )
    
    # Add white background style to svg element
    svg_data = re.sub(
        r'<svg',
        '<svg style="background:white"',
        svg_data,
        count=1
    )
    
    return svg_data


if __name__ == "__main__":
    """
    Test the molecule renderer with sample molecules.
    """
    print("=" * 70)
    print("Molecule Renderer - RDKit (Two SVG Outputs)")
    print("=" * 70)
    
    # Test molecules
    test_smiles = {
        "Ethanol": "CCO",
        "Acetic Acid": "CC(=O)O",
        "Benzene": "c1ccccc1",
        "iso-Pentane": "CC(C)CC",
        "n-Pentane": "CCCCC",
        "mymol": "[H]OC([H])([H])C([H])([H])C([H])([H])[C]([H])C([H])([H])[H]",
        "mymol2": "[H]OC([H])([H])C([H])([H])C([H])([H])C([H])=O"
    }
    
    # Create test output directory
    test_dir = Path("test_molecule_renders")
    test_dir.mkdir(exist_ok=True)
    
    print(f"\n📁 Test output directory: {test_dir}\n")
    
    # Test 1: Generate individual molecules
    print("Test 1: Individual molecule rendering")
    print("-" * 70)
    for name, smile in test_smiles.items():
        output_path = test_dir / f"{name.lower().replace(' ', '_')}.png"
        result = generate_molecule_image(smile, output_path)
        if result:
            transparent_path, white_path = result
            print(f"✓ {name}:")
            print(f"  - Transparent: {transparent_path}")
            print(f"  - White:       {white_path}")
        else:
            print(f"✗ Failed to generate image for {name}")
    
    # Test 2: Batch generation
    print("\nTest 2: Batch generation")
    print("-" * 70)
    batch_dir = test_dir / "batch"
    smiles_batch = list(test_smiles.values())
    batch_results = batch_generate_molecules(smiles_batch, batch_dir, prefix="molecule")
    
    print("\n" + "=" * 70)
    print(f"✓ All tests completed! Check output in: {test_dir.absolute()}")
    print("\n📂 Output structure:")
    print(f"  {test_dir}/")
    print("    *_transparent.svg : SVG with transparent background")
    print("    *_white.svg       : SVG with white background")
    print(f"  {batch_dir}/")
    print("    molecule_###_transparent.svg")
    print("    molecule_###_white.svg")
    print("=" * 70)
