"""Render a molecule-image reaction network with Visualizer.Products.

This is a separate visualization route from the centrality/degree charts in
analyze_built_graphs.py: instead of reading the .graphml, it reads the
per-iteration pickles that the builder's ExportGraphasPickle step writes to
`Results/<molecule>_iteration_pickles/`, and draws the network with RDKit
molecule images at each node.

Run it after GraphMain.py, from inside scripts/Analysis:

    pixi run python GraphVizualize.py

It reads config.toml's [network_builder] table to find the pickles.
"""

import pickle

from atmospheric_reactions.run_config import (
    load_config,
    load_network_builder_config,
)

from Visualizer import Products


def load_iteration_pickles(product_path, max_iterations):
    """Load root.pickle plus iteration_N.pickle from an export directory."""
    root_file = product_path / "root.pickle"
    if not root_file.exists():
        return None, []
    with open(root_file, "rb") as f:
        root = pickle.load(f)

    iterations = []
    for i in range(1, max_iterations + 1):
        iter_file = product_path / f"iteration_{i}.pickle"
        if not iter_file.exists():
            break
        with open(iter_file, "rb") as f:
            iterations.append(pickle.load(f))

    return root, iterations


def main():
    cfg = load_config()
    nb = load_network_builder_config(cfg)

    graphs_dir = nb.base_path / "Results"

    for mol_data in nb.root_molecules:
        mol_name = mol_data["name"]
        product_path = graphs_dir / f"{mol_name}_iteration_pickles"

        if not product_path.exists():
            print(f"No exported pickles at {product_path}, skipping {mol_name}.")
            continue

        root, iterations = load_iteration_pickles(product_path, nb.max_iterations)
        if not root:
            print(f"No root.pickle in {product_path}, skipping {mol_name}. "
                  "(The builder only exports a root for molecules whose own "
                  "starting species ended up in their extracted subgraph.)")
            continue

        print(f"\n{mol_name}: root {len(root)} products, "
              + ", ".join(f"iteration {i + 1} {len(p)} products"
                          for i, p in enumerate(iterations)))

        products = Products(
            root[0],
            product1st=iterations[0] if len(iterations) > 0 else None,
            product2nd=iterations[1] if len(iterations) > 1 else None,
            product3rd=iterations[2] if len(iterations) > 2 else None,
        )
        products.printUniqueGraph(str(product_path), f"{mol_name} Reaction Network")
        print(f"Wrote network image to {product_path}")


if __name__ == "__main__":
    main()
