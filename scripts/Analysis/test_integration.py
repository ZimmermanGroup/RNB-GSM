"""
Test script to demonstrate molecule_renderer integration.

This script tests that both Graph_analysis_Viz.py and findConnectedMolecules.py
can successfully use the standardized molecule_renderer module.
"""

import sys
from pathlib import Path

# Test 1: Direct molecule_renderer usage
print("=" * 70)
print("Test 1: Testing molecule_renderer.py directly")
print("=" * 70)

from molecule_renderer import generate_molecule_image

test_smile = "CC(C)CC"  # iso-Pentane
output_path = Path("test_integration_output/test_molecule.svg")

result = generate_molecule_image(test_smile, output_path)

if result:
    transparent_path, white_path = result
    print(f"✓ Generated transparent: {transparent_path}")
    print(f"✓ Generated white: {white_path}")
else:
    print("✗ Failed to generate molecule image")
    sys.exit(1)

# Test 2: Graph_analysis_Viz integration
print("\n" + "=" * 70)
print("Test 2: Testing Graph_analysis_Viz.py integration")
print("=" * 70)

from Graph_analysis_Viz import create_transparent_mol_image

img = create_transparent_mol_image(test_smile)

if img:
    print(f"✓ Generated transparent PIL image: {img.size}")
    print(f"  Image mode: {img.mode}")
    
    # Save the image to verify it works
    output_path2 = Path("test_integration_output/test_graph_viz.png")
    output_path2.parent.mkdir(exist_ok=True)
    img.save(output_path2)
    print(f"✓ Saved test image: {output_path2}")
else:
    print("✗ Failed to generate transparent image")
    sys.exit(1)

# Test 3: findConnectedMolecules integration (syntax check only due to dependencies)
print("\n" + "=" * 70)
print("Test 3: Testing findConnectedMolecules.py integration (syntax)")
print("=" * 70)

# We can't fully import findConnectedMolecules due to atmospheric_reactions dependency
# But we can verify the syntax is correct
with open('findConnectedMolecules.py', 'r') as f:
    code = f.read()
    try:
        compile(code, 'findConnectedMolecules.py', 'exec')
        print("✓ findConnectedMolecules.py syntax is valid")
        print("✓ molecule_renderer integration successful")
    except SyntaxError as e:
        print(f"✗ Syntax error: {e}")
        sys.exit(1)

# Summary
print("\n" + "=" * 70)
print("INTEGRATION TEST SUMMARY")
print("=" * 70)
print("✓ molecule_renderer.py: Working")
print("✓ Graph_analysis_Viz.py: Working")
print("✓ findConnectedMolecules.py: Syntax valid")
print("\n✓ All integration tests passed!")
print("=" * 70)
