"""Compare two reaction-network graphs species by species and reaction by reaction.

Use this to check that a rebuilt network matches a reference one, e.g. a graph
regenerated with ``GraphMain.py`` against the one analysed in the paper::

    pixi run python compare_graphs.py rebuilt.graphml reference.graphml

Two builds of the same data are never byte-identical: each file records its
creation time, and species are added in an order that can vary between runs.
So the comparison is on content:

* species are matched by chemical identity (canonical SMILES);
* each species' generation and lowest-barrier parent must agree;
* each reaction's Ea and deltaE must agree within ``--tol`` (kcal/mol) and its
  optimal/alternative type must agree.

The isomer suffix on formula labels (``C5H10O_2``) depends on the order in
which species were encountered, so label differences are listed but do not
count as a mismatch. Exits 0 if the networks match, 1 if they differ.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import networkx as nx
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def _load(path: str) -> nx.DiGraph:
    p = Path(path)
    if p.suffix == ".graphml":
        return nx.read_graphml(p)
    if p.suffix == ".gexf":
        return nx.read_gexf(p)
    raise ValueError(f"Graph file must be .graphml or .gexf, got: {p.name}")


def _canonical(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(Chem.RemoveHs(mol)) if mol is not None else smiles


def _number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _close(a, b, tol: float) -> bool:
    a, b = _number(a), _number(b)
    if a is None or b is None:
        return a is None and b is None
    return abs(a - b) <= tol


def _keyed(G: nx.DiGraph):
    """Re-key a graph by canonical SMILES: (species attrs, reaction attrs)."""
    key = {n: _canonical(n) for n in G.nodes}
    species = {key[n]: d for n, d in G.nodes(data=True)}
    reactions = {(key[u], key[v]): d for u, v, d in G.edges(data=True)}
    return species, reactions


def compare(a: nx.DiGraph, b: nx.DiGraph, tol: float = 0.01) -> tuple[list[str], list[str]]:
    """Return (mismatches, notes) between graphs ``a`` and ``b``."""
    species_a, reactions_a = _keyed(a)
    species_b, reactions_b = _keyed(b)
    problems, notes = [], []

    for s in sorted(species_a.keys() - species_b.keys()):
        problems.append(f"species only in A: {s}")
    for s in sorted(species_b.keys() - species_a.keys()):
        problems.append(f"species only in B: {s}")
    for s in sorted(species_a.keys() & species_b.keys()):
        da, db = species_a[s], species_b[s]
        if str(da.get("iteration")) != str(db.get("iteration")):
            problems.append(f"generation differs for {s}: {da.get('iteration')} vs {db.get('iteration')}")
        pa, pb = (_canonical(str(d.get("optimal_parent", "N/A"))) for d in (da, db))
        if pa != pb:
            problems.append(f"optimal parent differs for {s}: {pa} vs {pb}")
        if da.get("molFormula") != db.get("molFormula"):
            notes.append(f"label differs for {s}: {da.get('molFormula')} vs {db.get('molFormula')}")

    for r in sorted(reactions_a.keys() - reactions_b.keys()):
        problems.append(f"reaction only in A: {r[0]} -> {r[1]}")
    for r in sorted(reactions_b.keys() - reactions_a.keys()):
        problems.append(f"reaction only in B: {r[0]} -> {r[1]}")
    for r in sorted(reactions_a.keys() & reactions_b.keys()):
        da, db = reactions_a[r], reactions_b[r]
        for attr in ("Ea", "deltaE"):
            if not _close(da.get(attr), db.get(attr), tol):
                problems.append(f"{attr} differs for {r[0]} -> {r[1]}: {da.get(attr)} vs {db.get(attr)}")
        if da.get("reaction_type") != db.get("reaction_type"):
            problems.append(f"type differs for {r[0]} -> {r[1]}: "
                            f"{da.get('reaction_type')} vs {db.get('reaction_type')}")
    return problems, notes


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("graph_a", help="first network (.graphml or .gexf)")
    parser.add_argument("graph_b", help="second network (.graphml or .gexf)")
    parser.add_argument("--tol", type=float, default=0.01,
                        help="allowed difference in Ea / deltaE, kcal/mol (default: %(default)s)")
    parser.add_argument("--max-lines", type=int, default=50,
                        help="differences to print before truncating (default: %(default)s)")
    args = parser.parse_args(argv)

    a, b = _load(args.graph_a), _load(args.graph_b)
    print(f"A: {args.graph_a}: {a.number_of_nodes()} species, {a.number_of_edges()} reactions")
    print(f"B: {args.graph_b}: {b.number_of_nodes()} species, {b.number_of_edges()} reactions")
    problems, notes = compare(a, b, tol=args.tol)

    for title, lines in (("Mismatches", problems), ("Label differences (not counted)", notes)):
        if lines:
            print(f"\n{title}: {len(lines)}")
            for line in lines[:args.max_lines]:
                print(f"  {line}")
            if len(lines) > args.max_lines:
                print(f"  ... and {len(lines) - args.max_lines} more")
    print("\nRESULT:", "networks match" if not problems else f"networks differ ({len(problems)} mismatches)")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
