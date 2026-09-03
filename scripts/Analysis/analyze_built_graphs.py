"""Run the centrality / Laplacian / degree analyses over graphs already built.

scripts/Network_Builder/ writes the reaction network as .graphml; this script
reads those files back and produces the analysis artifacts that the builder
used to generate inline. Splitting the two means the builder depends on
nothing in this directory, and the analysis can be re-run (with different
top_n values, on an older run_label, on one molecule) without rebuilding the
network.

Run it after GraphMain.py, from inside scripts/Analysis:

    pixi run python analyze_built_graphs.py

It reads config.toml's [network_builder] table to find the Results/ tree.
"""

import networkx as nx

from atmospheric_reactions.run_config import (
    load_config,
    load_network_builder_config,
)

from GraphAnalysis import (
    analyze_common_central_elements,
    analyze_cross_metric_centrality,
    analyze_persistent_centrality,
    save_centrality_visualizations,
    save_laplacian_matrix,
)
from Graph_analysis_Viz import (
    create_betweenness_centrality_bar_graph,
    create_combined_degree_centrality_comparison,
    create_degree_centrality_connections_bar_graph,
    create_in_degree_bar_graph,
    create_in_degree_comparison,
    create_out_degree_bar_graph,
    create_out_degree_comparison,
)

TOP_N = 5


def analyze_graph(graph, graph_dir, graph_name):
    """The three per-graph analyses the builder used to run inline."""
    print(f"\n--- {graph_name}: {len(graph.nodes())} nodes, "
          f"{len(graph.edges())} edges ---")

    save_laplacian_matrix(graph, graph_dir, graph_name)
    save_centrality_visualizations(graph, graph_dir, graph_name)
    analyze_cross_metric_centrality(graph, graph_dir, graph_name)


def analyze_extracted_graph_degrees(graph, graph_dir, graph_name):
    """Per-molecule degree/betweenness bar graphs.

    Returns the data each one computed, so the caller can build the
    cross-molecule comparison charts from it.
    """
    return {
        "degree_centrality": create_degree_centrality_connections_bar_graph(
            graph, graph_dir, graph_name, top_n=TOP_N
        ),
        "in_degree": create_in_degree_bar_graph(
            graph, graph_dir, graph_name, top_n=TOP_N
        ),
        "out_degree": create_out_degree_bar_graph(
            graph, graph_dir, graph_name, top_n=TOP_N
        ),
        "betweenness_centrality": create_betweenness_centrality_bar_graph(
            graph, graph_dir, graph_name, top_n=TOP_N
        ),
    }


def create_comparisons(per_molecule_data, comparison_dir):
    """Cross-molecule comparison charts, from the per-molecule bar-graph data."""
    by_metric = {"degree_centrality": {}, "in_degree": {}, "out_degree": {}}
    for mol_name, data in per_molecule_data.items():
        for metric in by_metric:
            if data.get(metric):
                by_metric[metric][mol_name] = data[metric]

    if not any(by_metric.values()):
        return

    comparison_dir.mkdir(exist_ok=True, parents=True)

    if by_metric["degree_centrality"]:
        print("\nCreating combined degree centrality comparison graph...")
        create_combined_degree_centrality_comparison(
            by_metric["degree_centrality"], comparison_dir, top_n=TOP_N
        )
    if by_metric["in_degree"]:
        print("\nCreating combined in-degree comparison graph...")
        create_in_degree_comparison(
            by_metric["in_degree"], comparison_dir, top_n=TOP_N
        )
    if by_metric["out_degree"]:
        print("\nCreating combined out-degree comparison graph...")
        create_out_degree_comparison(
            by_metric["out_degree"], comparison_dir, top_n=TOP_N
        )


def run_persistence_analysis(root_molecules, graphs_dir, label):
    """Persistence analyses across molecules.

    Both functions look for a `central_molecules_*` directory inside
    `<molecule>_<label>/`. When the run used extract_from_combined (the
    default), the analyses above wrote it into `<molecule>_extracted_<label>/`
    instead, while `<molecule>_<label>/` holds only the builder's statistics
    CSVs. Link the centrality directory into the expected place for the
    duration of the run rather than moving anyone's outputs.
    """
    temp_links = []
    for mol_data in root_molecules:
        mol_name = mol_data["name"]
        expected_dir = graphs_dir / f"{mol_name}_{label}"

        if list(expected_dir.glob("central_molecules_*")):
            continue  # already where the analysis expects it

        source = next(
            (c for d in (graphs_dir / f"{mol_name}_extracted_{label}",
                         graphs_dir / f"{mol_name}_integrated_{label}")
             if d.exists()
             for c in d.glob("central_molecules_*")),
            None,
        )
        if source is None:
            print(f"No centrality data to link for {mol_name}; "
                  "persistence analysis will skip it.")
            continue

        expected_dir.mkdir(parents=True, exist_ok=True)
        link = expected_dir / source.name
        try:
            link.symlink_to(source)
            temp_links.append(link)
        except OSError as e:
            print(f"Could not link {link} -> {source}: {e}")

    try:
        analyze_persistent_centrality(root_molecules, graphs_dir, label)
        analyze_common_central_elements(root_molecules, graphs_dir, label)
    finally:
        for link in temp_links:
            if link.is_symlink():
                link.unlink()


def main():
    cfg = load_config()
    nb = load_network_builder_config(cfg)

    graphs_dir = nb.base_path / "Results"
    label = nb.run_label

    if not graphs_dir.exists():
        raise FileNotFoundError(
            f"No Results directory at {graphs_dir}. Run "
            "scripts/Network_Builder/GraphMain.py first."
        )

    print(f"Analyzing graphs under {graphs_dir} (run_label={label})")

    # The combined graph, if this run built one.
    combined = graphs_dir / f"combined_{label}" / "reaction_network_combined.graphml"
    if combined.exists():
        analyze_graph(nx.read_graphml(combined), combined.parent, "combined")
    else:
        print(f"No combined graph at {combined}, skipping.")

    # Per-molecule graphs. Each run writes only the kinds it was configured
    # for, so look for all three shapes and analyze whichever exist.
    per_molecule_data = {}
    for mol_data in nb.root_molecules:
        mol_name = mol_data["name"]
        candidates = [
            (graphs_dir / f"{mol_name}_extracted_{label}"
             / f"reaction_network_{mol_name}_extracted.graphml",
             f"{mol_name}_extracted", True),
            (graphs_dir / f"{mol_name}_{label}"
             / f"reaction_network_{mol_name}.graphml",
             mol_name, False),
            (graphs_dir / f"{mol_name}_integrated_{label}"
             / f"integrated_network_{mol_name}.graphml",
             f"{mol_name}_integrated", False),
        ]
        for graph_file, graph_name, is_extracted in candidates:
            if not graph_file.exists():
                continue
            graph = nx.read_graphml(graph_file)
            analyze_graph(graph, graph_file.parent, graph_name)
            if is_extracted:
                per_molecule_data[mol_name] = analyze_extracted_graph_degrees(
                    graph, graph_file.parent, graph_name
                )

    if len(per_molecule_data) > 1:
        create_comparisons(per_molecule_data, graphs_dir / f"comparison_{label}")

    if len(nb.root_molecules) > 1:
        run_persistence_analysis(nb.root_molecules, graphs_dir, label)

    print(f"\nAnalysis complete. Artifacts written under {graphs_dir}")


if __name__ == "__main__":
    main()
