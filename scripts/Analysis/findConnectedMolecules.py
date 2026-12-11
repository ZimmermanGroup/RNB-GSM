"""Trace how a species is formed and consumed in a built reaction network.

Given a network written by ``scripts/Network_Builder/GraphMain.py`` (``.graphml``
or ``.gexf``) and a target species, this collects the reactions leading to the
target (upstream) and the reactions it feeds (downstream), out to a chosen
depth, and writes them as plain text:

    <outdir>/<species label>/
        report.md           readable summary: one line per reaction, by step
        pathway_edges.csv   one row per reaction (reactant, product, Ea, ...)
        species.csv         one row per species involved
        routes.csv          complete routes from a starting molecule to the target
        pathway.png/.pdf    optional drawing (--draw; needs Graphviz ``dot``)

The text files are the primary output. They need nothing beyond the Python
environment and open in any editor or spreadsheet.

Examples (run from this directory)::

    # acetic acid, two reaction steps in each direction
    pixi run python findConnectedMolecules.py network.graphml --smiles "CC(=O)O" --depth 2

    # every C5H6O3 isomer in the network
    pixi run python findConnectedMolecules.py network.graphml --formula C5H6O3

    # the three species with the highest betweenness centrality
    pixi run python findConnectedMolecules.py network.graphml --top 3 --metric betweenness_centrality

    # only the reactions leading to the target, or only those coming from it
    pixi run python findConnectedMolecules.py network.graphml --smiles "CC(=O)O" --direction forming
    pixi run python findConnectedMolecules.py network.graphml --smiles "CCCC(C)=O" --direction consuming

    # mark which reactions also occur in a second network (e.g. Cl vs OH)
    pixi run python findConnectedMolecules.py cl.graphml --smiles "CC(=O)O" --compare oh.graphml

Conventions
-----------
* A node is one unique species, keyed by its SMILES; an edge runs reactant ->
  product. ``Ea`` is in kcal/mol, as stored by the builder. The graph also
  stores a reaction energy (``deltaE``), which is deliberately not reported:
  it is not at the same level of theory as the barriers.
* "Generation" is the builder's ``iteration`` attribute: 0 for a starting
  molecule, N for a species first reached in generation N.
* Each species has one ``optimal`` incoming reaction (its lowest-barrier
  parent); any other parents are ``alternative`` reactions.
"""

from __future__ import annotations

import argparse
import csv
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path

import networkx as nx
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

CENTRALITY_METRICS = {
    "degree_centrality": nx.degree_centrality,
    "in_degree_centrality": nx.in_degree_centrality,
    "out_degree_centrality": nx.out_degree_centrality,
    "betweenness_centrality": nx.betweenness_centrality,
    "pagerank": nx.pagerank,
}

EDGE_COLUMNS = [
    "direction", "step", "reactant", "reactant_label", "reactant_generation",
    "product", "product_label", "product_generation",
    "Ea_kcal_mol", "pathway_type",
    "reactant_graph_smiles", "product_graph_smiles",
]
ROUTE_COLUMNS = [
    "rank", "steps", "highest_Ea_kcal_mol", "all_optimal", "starting_molecule",
    "route", "Ea_per_step_kcal_mol",
]
DIRECTIONS = ("forming", "consuming", "both")
SPECIES_COLUMNS = [
    "smiles", "label", "generation", "is_radical", "role", "graph_smiles",
]


# --------------------------------------------------------------------------
# Small helpers
# --------------------------------------------------------------------------

def load_graph(graph_file: str | Path) -> nx.DiGraph:
    """Read a network written by the builder (.graphml or .gexf)."""
    path = Path(graph_file)
    if path.suffix == ".graphml":
        return nx.read_graphml(path)
    if path.suffix == ".gexf":
        return nx.read_gexf(path)
    raise ValueError(f"Graph file must be .graphml or .gexf, got: {path.name}")


def canonical_smiles(smiles: str) -> str | None:
    """Canonical SMILES with implicit hydrogens, or None if RDKit can't parse it.

    The builder keys nodes by SMILES with every hydrogen written out
    (``[H]OC(=O)C([H])([H])[H]``). Canonicalising both sides lets a user type
    ``CC(=O)O`` and still find that node, and gives a readable form for output.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return Chem.MolToSmiles(Chem.RemoveHs(mol))


def is_radical(smiles: str) -> bool:
    mol = Chem.MolFromSmiles(smiles)
    return mol is not None and any(a.GetNumRadicalElectrons() for a in mol.GetAtoms())


def _number(value):
    """A stored number (e.g. Ea) as a float, or None when the builder stored 'N/A'."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _generation(G: nx.DiGraph, node: str):
    value = G.nodes[node].get("iteration")
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def _label(G: nx.DiGraph, node: str) -> str:
    """The builder's species label: molecular formula, with ``_N`` for isomers."""
    return str(G.nodes[node].get("molFormula", "?"))


def _base_formula(label: str) -> str:
    return label.split("_")[0]


def _readable(node: str) -> str:
    return canonical_smiles(node) or node


# --------------------------------------------------------------------------
# Choosing the target species
# --------------------------------------------------------------------------

def find_by_smiles(G: nx.DiGraph, smiles: str) -> str:
    """Return the node for ``smiles``, matching on chemical identity."""
    if smiles in G:
        return smiles
    wanted = canonical_smiles(smiles)
    if wanted is None:
        raise ValueError(f"RDKit could not parse the SMILES {smiles!r}")
    for node in G.nodes:
        if canonical_smiles(node) == wanted:
            return node
    raise KeyError(f"No species matching {smiles!r} (canonical {wanted}) in the network")


def find_by_formula(G: nx.DiGraph, formula: str) -> list[str]:
    """Nodes matching a formula.

    ``C5H6O3`` returns every isomer; a builder label with its suffix
    (``C5H6O3_2``) returns just that species.
    """
    formula = "".join(formula.split())
    exact = "_" in formula
    matches = [
        node for node in G.nodes
        if (_label(G, node) if exact else _base_formula(_label(G, node))) == formula
    ]
    if not matches:
        raise KeyError(f"No species with formula {formula!r} in the network")
    return sorted(matches, key=lambda n: (_generation(G, n) or 0, _label(G, n)))


def find_top_ranked(G: nx.DiGraph, metric: str, top: int) -> list[str]:
    """The ``top`` highest-ranked species by a centrality metric.

    Uses the value stored on the nodes when the graph carries one, and
    computes it with networkx otherwise.
    """
    stored = nx.get_node_attributes(G, metric)
    if len(stored) == G.number_of_nodes():
        scores = {n: _number(v) or 0.0 for n, v in stored.items()}
    elif metric in CENTRALITY_METRICS:
        scores = CENTRALITY_METRICS[metric](G)
    else:
        raise KeyError(
            f"Metric {metric!r} is not stored in the graph and is not one of "
            f"{sorted(CENTRALITY_METRICS)}"
        )
    ranked = sorted(scores, key=lambda n: (-scores[n], n))
    return ranked[:top]


# --------------------------------------------------------------------------
# Collecting the reactions around a target
# --------------------------------------------------------------------------

@dataclass
class Pathways:
    """The reactions found around one target species."""
    target: str
    depth: int
    direction: str = "both"
    edges: list[dict] = field(default_factory=list)   # rows of pathway_edges.csv
    roles: dict[str, str] = field(default_factory=dict)  # node -> role

    @property
    def upstream(self) -> list[dict]:
        return [e for e in self.edges if e["direction"] != "downstream"]

    @property
    def downstream(self) -> list[dict]:
        return [e for e in self.edges if e["direction"] == "downstream"]


def collect_pathways(G: nx.DiGraph, target: str, depth: int = 1,
                     direction: str = "both") -> Pathways:
    """Collect reactions within ``depth`` steps of ``target``.

    ``direction`` is ``"forming"`` (reactions leading to the target),
    ``"consuming"`` (reactions coming from it) or ``"both"``.

    Every reaction (edge) is reported once, at the smallest number of steps at
    which it is reached. For depth >= 2, each generation-1 species found
    upstream also gets its reaction from the starting molecule, so a pathway
    is always shown from its origin.
    """
    if direction not in DIRECTIONS:
        raise ValueError(f"direction must be one of {DIRECTIONS}, got {direction!r}")
    found = Pathways(target=target, depth=depth, direction=direction)
    found.roles[target] = "target"
    seen: set[tuple[str, str]] = set()

    def add(reactant: str, product: str, direction: str, step: int) -> bool:
        if (reactant, product) in seen:
            return False
        seen.add((reactant, product))
        attrs = G.edges[reactant, product]
        found.edges.append({
            "direction": direction,
            "step": step,
            "reactant": _readable(reactant),
            "reactant_label": _label(G, reactant),
            "reactant_generation": _generation(G, reactant),
            "product": _readable(product),
            "product_label": _label(G, product),
            "product_generation": _generation(G, product),
            "Ea_kcal_mol": _number(attrs.get("Ea")),
            "pathway_type": str(attrs.get("reaction_type", "?")).replace("_pathway", ""),
            "reactant_graph_smiles": reactant,
            "product_graph_smiles": product,
        })
        return True

    def walk(start: str, upstream: bool, direction: str, role: str):
        frontier = {start}
        for step in range(1, depth + 1):
            reached = set()
            for node in sorted(frontier):
                neighbours = G.predecessors(node) if upstream else G.successors(node)
                for other in sorted(neighbours):
                    edge = (other, node) if upstream else (node, other)
                    if add(*edge, direction, step):
                        found.roles.setdefault(other, role)
                        reached.add(other)
            frontier = reached

    if direction in ("forming", "both"):
        walk(target, upstream=True, direction="upstream", role="precursor")
    if direction in ("consuming", "both"):
        walk(target, upstream=False, direction="downstream", role="product")

    if depth >= 2:
        first_generation = sorted(
            n for n, role in found.roles.items()
            if role == "precursor" and _generation(G, n) == 1
        )
        for node in first_generation:
            for root in sorted(G.predecessors(node)):
                if _generation(G, root) == 0 and add(root, node, "upstream", depth + 1):
                    found.roles.setdefault(root, "starting molecule")

    for node, role in found.roles.items():
        if role != "target" and _generation(G, node) == 0:
            found.roles[node] = "starting molecule"
    return found


def find_routes(G: nx.DiGraph, target: str, max_steps: int = 4,
                limit: int = 100_000) -> tuple[list[dict], bool]:
    """Every distinct route from a starting molecule to ``target``.

    A route is a chain of reactions from a generation-0 species to the target
    that visits no species twice, up to ``max_steps`` reactions long. Routes
    are ranked by their highest barrier (the bottleneck step), then by length,
    so rank 1 is the kinetically easiest way to reach the target in this
    network. Returns ``(routes, truncated)``; ``truncated`` is True if the
    search stopped at ``limit`` routes.
    """
    roots = sorted(n for n in G.nodes if _generation(G, n) == 0 and n != target)
    routes, truncated = [], False
    for root in roots:
        for path in nx.all_simple_paths(G, root, target, cutoff=max_steps):
            steps = list(zip(path, path[1:]))
            barriers = [_number(G.edges[e].get("Ea")) for e in steps]
            known = [b for b in barriers if b is not None]
            routes.append({
                "steps": len(steps),
                "highest_Ea_kcal_mol": max(known) if known else None,
                "all_optimal": all(
                    G.edges[e].get("reaction_type") == "optimal_pathway" for e in steps),
                "starting_molecule": _readable(root),
                "route": " -> ".join(_readable(n) for n in path),
                "Ea_per_step_kcal_mol": " | ".join(_fmt(b) for b in barriers),
            })
            if len(routes) >= limit:
                truncated = True
                break
        if truncated:
            break
    routes.sort(key=lambda r: (
        r["highest_Ea_kcal_mol"] if r["highest_Ea_kcal_mol"] is not None else float("inf"),
        r["steps"], r["route"]))
    for rank, route in enumerate(routes, 1):
        route["rank"] = rank
    return routes, truncated


def mark_shared(found: Pathways, other: nx.DiGraph, column: str = "in_comparison_graph"):
    """Flag each reaction that also occurs (same reactant -> product) in ``other``."""
    other_edges = {
        (canonical_smiles(u) or u, canonical_smiles(v) or v) for u, v in other.edges
    }
    for edge in found.edges:
        edge[column] = (edge["reactant"], edge["product"]) in other_edges


# --------------------------------------------------------------------------
# Text output
# --------------------------------------------------------------------------

def _fmt(value, digits: int = 1) -> str:
    return "n/a" if value is None else f"{value:.{digits}f}"


def _write_csv(path: Path, columns: list[str], rows: list[dict]):
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def species_rows(G: nx.DiGraph, found: Pathways) -> list[dict]:
    rows = [
        {
            "smiles": _readable(node),
            "label": _label(G, node),
            "generation": _generation(G, node),
            "is_radical": is_radical(node),
            "role": role,
            "graph_smiles": node,
        }
        for node, role in found.roles.items()
    ]
    order = {"target": 0, "starting molecule": 1}
    return sorted(rows, key=lambda r: (order.get(r["role"], 2), r["generation"] or 0, r["label"]))


_SHOWING = {
    "forming": "reactions leading to the target",
    "consuming": "reactions coming from the target",
    "both": "reactions leading to the target and reactions coming from it",
}


def _reaction_line(edge: dict, compared: bool) -> str:
    line = (
        f"- `{edge['reactant']}` ({edge['reactant_label']}, gen {edge['reactant_generation']})"
        f" -> `{edge['product']}` ({edge['product_label']}, gen {edge['product_generation']})"
        f" | Ea {_fmt(edge['Ea_kcal_mol'])} kcal/mol"
        f" | {edge['pathway_type']}"
    )
    if compared:
        line += " | " + ("also in comparison network" if edge["in_comparison_graph"]
                         else "not in comparison network")
    return line


def write_report(path: Path, G: nx.DiGraph, found: Pathways, graph_file: str,
                 compare_file: str | None = None, routes: list[dict] | None = None,
                 max_route_steps: int = 4, routes_shown: int = 10,
                 routes_truncated: bool = False):
    """Write the human-readable summary."""
    target = found.target
    compared = compare_file is not None
    out = [
        f"# {_label(G, target)}: `{_readable(target)}`",
        "",
        f"- Network: `{graph_file}` ({G.number_of_nodes()} species, {G.number_of_edges()} reactions)",
    ]
    if compared:
        shared = sum(e["in_comparison_graph"] for e in found.edges)
        out.append(f"- Comparison network: `{compare_file}` "
                   f"({shared} of {len(found.edges)} reactions below also occur there)")
    out += [
        f"- Generation first reached: {_generation(G, target)}",
        f"- Radical: {'yes' if is_radical(target) else 'no'}",
        f"- Reactions forming it directly: {G.in_degree(target)}; consuming it directly: {G.out_degree(target)}",
        f"- Showing: {_SHOWING[found.direction]}",
        f"- Search depth: {found.depth} reaction step(s)"
        + (", plus the link from the starting molecule to each generation-1 precursor"
           if found.depth >= 2 else ""),
        f"- Found: {len(found.upstream)} reactions leading to it and "
        f"{len(found.downstream)} coming from it, among {len(found.roles)} species",
        "",
        "Each line reads reactant -> product, with the builder's label and generation in",
        "brackets. `optimal` marks a product's lowest-barrier formation route; `alternative`",
        "marks its other routes. Ea is the activation energy.",
        "",
    ]

    if routes is not None:
        out += [f"## Complete routes from a starting molecule ({len(routes)})", ""]
        if not routes:
            out += [f"None within {max_route_steps} reaction steps.", ""]
        else:
            out += [
                f"Every distinct chain of reactions from a starting molecule to the target, up to",
                f"{max_route_steps} steps long, easiest first (ranked by the highest barrier along the route).",
                f"The bracket gives Ea for each step in order. `routes.csv` has the full list.",
                "",
            ]
            if routes_truncated:
                out += ["The search stopped at its route limit, so this list is incomplete.", ""]
            for r in routes[:routes_shown]:
                out.append(
                    f"{r['rank']}. highest Ea {_fmt(r['highest_Ea_kcal_mol'])} kcal/mol, "
                    f"{r['steps']} step(s){', all optimal' if r['all_optimal'] else ''}: "
                    f"`{r['route']}` [{r['Ea_per_step_kcal_mol']}]")
            if len(routes) > routes_shown:
                out.append(f"\n... and {len(routes) - routes_shown} more in `routes.csv`.")
            out.append("")

    sections = [
        ("upstream", "forming", "Reactions leading to it", "step {n} back from the target"),
        ("downstream", "consuming", "Reactions coming from it", "step {n} forward from the target"),
    ]
    for direction, wanted, title, step_title in sections:
        if found.direction not in (wanted, "both"):
            continue
        edges = [e for e in found.edges if e["direction"] == direction]
        out += [f"## {title}", ""]
        if not edges:
            out += ["None in this network.", ""]
            continue
        for step in sorted({e["step"] for e in edges}):
            here = sorted(
                (e for e in edges if e["step"] == step),
                key=lambda e: (e["product_label"], e["pathway_type"] != "optimal",
                               e["Ea_kcal_mol"] if e["Ea_kcal_mol"] is not None else 1e9),
            )
            heading = step_title.format(n=step)
            if direction == "upstream" and step > found.depth:
                heading = "from the starting molecule"
            out += [f"### {heading[0].upper()}{heading[1:]} ({len(here)})", ""]
            out += [_reaction_line(e, compared) for e in here]
            out.append("")
    path.write_text("\n".join(out))


# --------------------------------------------------------------------------
# Optional drawing
# --------------------------------------------------------------------------

def draw_pathways(G: nx.DiGraph, found: Pathways, outdir: Path, images: bool = True):
    """Draw the collected reactions left-to-right with Graphviz.

    Always writes ``pathway.dot``. If the ``dot`` program is installed it also
    renders ``pathway.png`` and ``pathway.pdf``; otherwise it says how to.
    Solid edges are optimal routes, dashed are alternatives. With a comparison
    network, green edges occur in both networks and blue only in this one.
    """
    import graphviz

    dot = graphviz.Digraph("pathway")
    dot.attr(rankdir="LR", nodesep="0.3", ranksep="1.0", bgcolor="white")
    dot.attr("node", shape="box", style="rounded,filled", fillcolor="white",
             color="#888888", fontname="Helvetica", fontsize="11")
    dot.attr("edge", fontname="Helvetica", fontsize="10", color="#444444")

    image_dir = outdir / "molecule_images"
    if images:
        from rdkit.Chem import Draw
        image_dir.mkdir(exist_ok=True)

    ids = {node: f"n{i}" for i, node in enumerate(found.roles)}
    for node, role in found.roles.items():
        fill = {"target": "#fff3b0", "starting molecule": "#d7ecd9"}.get(role, "white")
        caption = f"{_label(G, node)}  (gen {_generation(G, node)})"
        mol = Chem.MolFromSmiles(_readable(node)) if images else None
        if mol is not None:
            image = (image_dir / f"{ids[node]}.png").resolve()
            Draw.MolToFile(mol, str(image), size=(160, 120))
            label = (f'<<TABLE BORDER="0" CELLBORDER="0" CELLSPACING="0">'
                     f'<TR><TD><IMG SRC="{image}"/></TD></TR>'
                     f'<TR><TD>{caption}</TD></TR></TABLE>>')
        else:
            label = f"{_readable(node)}\n{caption}"
        dot.node(ids[node], label=label, fillcolor=fill,
                 penwidth="2.5" if role == "target" else "1")

    for edge in found.edges:
        color = "#444444"
        if "in_comparison_graph" in edge:
            color = "#2e9d4e" if edge["in_comparison_graph"] else "#2a6fdb"
        dot.edge(
            ids[edge["reactant_graph_smiles"]], ids[edge["product_graph_smiles"]],
            label=f" {_fmt(edge['Ea_kcal_mol'])} ",
            color=color, fontcolor=color,
            style="solid" if edge["pathway_type"] == "optimal" else "dashed",
            penwidth="1.8" if edge["pathway_type"] == "optimal" else "1.0",
        )

    source = outdir / "pathway.dot"
    source.write_text(dot.source)
    if shutil.which("dot") is None:
        print(f"  Graphviz 'dot' not found; wrote {source} only. "
              f"Install Graphviz and run: dot -Tpdf {source} -o pathway.pdf")
        return
    for fmt in ("png", "pdf"):
        dot.render(outfile=str(outdir / f"pathway.{fmt}"), format=fmt, cleanup=True)
    source.write_text(dot.source)  # render(cleanup=True) removes it; keep the source


# --------------------------------------------------------------------------
# Entry points
# --------------------------------------------------------------------------

def find_connected_molecules(graph_file: str, target_smile: str, depth: int = 1,
                             output_dir: str | None = None, compare_file: str | None = None,
                             direction: str = "both", max_route_steps: int = 4,
                             draw: bool = False, images: bool = True,
                             graph: nx.DiGraph | None = None) -> Pathways:
    """Collect the reactions around one species and (optionally) write them out.

    Returns the ``Pathways`` found. With ``output_dir``, writes ``report.md``,
    ``pathway_edges.csv`` and ``species.csv`` into ``<output_dir>/<label>/``,
    plus ``routes.csv`` unless ``direction`` is ``"consuming"``.
    """
    G = graph if graph is not None else load_graph(graph_file)
    target = find_by_smiles(G, target_smile)
    found = collect_pathways(G, target, depth=depth, direction=direction)
    if compare_file:
        mark_shared(found, load_graph(compare_file))
    routes, truncated = (None, False)
    if direction != "consuming":
        routes, truncated = find_routes(G, target, max_steps=max_route_steps)

    summary = []
    if direction != "consuming":
        summary.append(f"{len(found.upstream)} reactions leading to it, "
                       f"{len(routes)} complete route{'' if len(routes) == 1 else 's'}")
    if direction != "forming":
        summary.append(f"{len(found.downstream)} reactions coming from it")
    print(f"{_label(G, target)}  {_readable(target)}: " + "; ".join(summary))
    if output_dir:
        outdir = Path(output_dir) / _label(G, target)
        outdir.mkdir(parents=True, exist_ok=True)
        columns = EDGE_COLUMNS + (["in_comparison_graph"] if compare_file else [])
        _write_csv(outdir / "pathway_edges.csv", columns, found.edges)
        _write_csv(outdir / "species.csv", SPECIES_COLUMNS, species_rows(G, found))
        if routes is not None:
            _write_csv(outdir / "routes.csv", ROUTE_COLUMNS, routes)
        write_report(outdir / "report.md", G, found, str(graph_file), compare_file,
                     routes=routes, max_route_steps=max_route_steps,
                     routes_truncated=truncated)
        if draw:
            draw_pathways(G, found, outdir, images=images)
        print(f"  wrote {outdir}")
    return found


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Trace how a species is formed and consumed in a built reaction network.",
        epilog="See the module docstring (top of this file) for examples and conventions.",
    )
    parser.add_argument("graph", help="network file written by the builder (.graphml or .gexf)")
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--smiles", help="target species as SMILES, e.g. 'CC(=O)O'")
    target.add_argument("--formula", help="molecular formula; every isomer gets its own "
                                          "results (C5H6O3), or one builder label (C5H6O3_2)")
    target.add_argument("--top", type=int, metavar="N",
                        help="the N highest-ranked species by --metric")
    parser.add_argument("--metric", default="betweenness_centrality",
                        help="centrality metric for --top (default: %(default)s)")
    parser.add_argument("--depth", type=int, default=1,
                        help="reaction steps to follow in each direction (default: 1)")
    parser.add_argument("--outdir", default="connected_molecules",
                        help="where to write results (default: ./%(default)s)")
    parser.add_argument("--compare", metavar="GRAPH",
                        help="second network; marks reactions that occur in both")
    parser.add_argument("--direction", choices=DIRECTIONS, default="both",
                        help="'forming': reactions leading to the target; 'consuming': "
                             "reactions coming from it (default: %(default)s)")
    parser.add_argument("--max-route-steps", type=int, default=4, metavar="N",
                        help="longest complete route from a starting molecule to list "
                             "(default: %(default)s reactions)")
    parser.add_argument("--draw", action="store_true",
                        help="also draw the pathways (needs Graphviz 'dot')")
    parser.add_argument("--no-images", action="store_true",
                        help="with --draw, label nodes with SMILES instead of structures")
    args = parser.parse_args(argv)

    G = load_graph(args.graph)
    print(f"Loaded {args.graph}: {G.number_of_nodes()} species, {G.number_of_edges()} reactions")
    try:
        if args.smiles:
            targets = [find_by_smiles(G, args.smiles)]
        elif args.formula:
            targets = find_by_formula(G, args.formula)
        else:
            targets = find_top_ranked(G, args.metric, args.top)
    except (KeyError, ValueError) as err:
        sys.exit(f"Error: {err.args[0]}")

    for node in targets:
        find_connected_molecules(
            args.graph, node, depth=args.depth, output_dir=args.outdir,
            compare_file=args.compare, direction=args.direction,
            max_route_steps=args.max_route_steps,
            draw=args.draw, images=not args.no_images, graph=G,
        )


if __name__ == "__main__":
    main()
