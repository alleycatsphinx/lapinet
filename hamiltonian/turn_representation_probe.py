#!/usr/bin/env python3
"""Audit the reduced 480-row turn representation and one cycle witness.

This is deliberately independent of the C++ search kernel.  It reconstructs
the vertex-major Q6 edge numbering, parses the shipped exact crossing/radial
tables, constructs all 480 unordered odd-vertex turns, and verifies the two
useful views of the same row universe:

* 32 odd-vertex domains, each containing the 15 edges of a local K6;
* 240 even-endpoint pairs, each having two odd-intermediary rows.

It also reports the sparsity relevant to a possible 32 x uint16 domain solver
and maps the active canonical edge word to its 32 selected turn rows.
"""

from __future__ import annotations

import argparse
import json
import re
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

from q6_exact_phi import verify_edge_word


DEFAULT_WORD = (
    "0102010301050121412101213012024020321302040503013202321303141013"
)


def parse_tables(header: Path) -> tuple[list[tuple[int, int]], list[int]]:
    text = header.read_text()
    crossing_body = text.split("Q6_CROSSINGS = {{", 1)[1].split("}};", 1)[0]
    crossings = [
        tuple(map(int, hit))
        for hit in re.findall(r"\{(\d+),(\d+)\}", crossing_body)
    ]
    radial_body = text.split("Q6_RADIAL_EDGES = {", 1)[1].split("};", 1)[0]
    radial = [int(value) for value in re.findall(r"\d+", radial_body)]
    return crossings, radial


def build_edges() -> tuple[list[tuple[int, int, int]], dict[tuple[int, int], int]]:
    edges: list[tuple[int, int, int]] = []
    edge_id: dict[tuple[int, int], int] = {}
    for vertex in range(64):
        for axis in range(6):
            neighbor = vertex ^ (1 << axis)
            if vertex < neighbor:
                identifier = len(edges)
                edges.append((vertex, neighbor, axis))
                edge_id[vertex, neighbor] = identifier
                edge_id[neighbor, vertex] = identifier
    return edges, edge_id


def build_rows(edge_id: dict[tuple[int, int], int]) -> tuple[list[dict], list[int]]:
    even_vertices = [vertex for vertex in range(64) if vertex.bit_count() % 2 == 0]
    left_index = {vertex: index for index, vertex in enumerate(even_vertices)}
    rows: list[dict] = []
    for odd in range(64):
        if odd.bit_count() % 2 == 0:
            continue
        for axis0, axis1 in combinations(range(6), 2):
            endpoint0 = odd ^ (1 << axis0)
            endpoint1 = odd ^ (1 << axis1)
            rows.append(
                {
                    "odd": odd,
                    "axes": (axis0, axis1),
                    "even_vertices": (endpoint0, endpoint1),
                    "left": (left_index[endpoint0], left_index[endpoint1]),
                    "edges": (edge_id[endpoint0, odd], edge_id[endpoint1, odd]),
                }
            )
    return rows, even_vertices


def summary(rows: list[dict], crossings: list[tuple[int, int]]) -> dict:
    crossing_set = {tuple(sorted(pair)) for pair in crossings}
    same_odd: list[set[int]] = []
    geometric: list[set[int]] = []
    combined: list[set[int]] = []

    for row in rows:
        same = {index for index, other in enumerate(rows) if other["odd"] == row["odd"]}
        geo = {
            index
            for index, other in enumerate(rows)
            if any(
                tuple(sorted((edge0, edge1))) in crossing_set
                for edge0 in row["edges"]
                for edge1 in other["edges"]
            )
        }
        same_odd.append(same)
        geometric.append(geo)
        combined.append(same | geo)

    def distribution(sets: list[set[int]]) -> dict:
        values = [len(items) for items in sets]
        return {
            "min": min(values),
            "mean": sum(values) / len(values),
            "max": max(values),
            "histogram": dict(sorted(Counter(values).items())),
        }

    touched_domains = []
    bits_per_touched_domain = []
    for conflicts in geometric:
        by_odd = Counter(rows[index]["odd"] for index in conflicts)
        touched_domains.append(len(by_odd))
        bits_per_touched_domain.extend(by_odd.values())

    endpoint_rows: dict[tuple[int, int], list[int]] = defaultdict(list)
    for index, row in enumerate(rows):
        endpoint_rows[tuple(sorted(row["even_vertices"]))].append(index)

    left_incidence = Counter()
    for row in rows:
        for endpoint in row["left"]:
            left_incidence[endpoint] += 1

    word_spans = [len({index // 64 for index in conflicts}) for conflicts in combined]

    return {
        "turn_rows": len(rows),
        "odd_domains": {
            "count": len({row["odd"] for row in rows}),
            "rows_per_domain": dict(Counter(Counter(row["odd"] for row in rows).values())),
            "interpretation": "the 15 unordered pairs among six even neighbours form one local K6",
        },
        "even_endpoint_pairs": {
            "count": len(endpoint_rows),
            "multiplicity_histogram": dict(Counter(map(len, endpoint_rows.values()))),
            "square_mate_pairs": sum(len(ids) == 2 for ids in endpoint_rows.values()),
            "interpretation": "each Hamming-distance-two even pair has two odd intermediaries",
        },
        "row_conflicts": {
            "same_odd": distribution(same_odd),
            "exact_phi_geometry": distribution(geometric),
            "combined": distribution(combined),
            "rows_with_no_direct_phi_conflict": sum(not items for items in geometric),
            "phi_domains_touched": {
                "min": min(touched_domains),
                "mean": sum(touched_domains) / len(touched_domains),
                "max": max(touched_domains),
                "mean_bits_per_touched_domain": (
                    sum(bits_per_touched_domain) / len(bits_per_touched_domain)
                ),
            },
            "current_flat_u64_words_touched": {
                "min": min(word_spans),
                "mean": sum(word_spans) / len(word_spans),
                "max": max(word_spans),
            },
        },
        "even_vertex_candidate_rows": dict(Counter(left_incidence.values())),
    }


def witness(
    word: str,
    rows: list[dict],
    edge_id: dict[tuple[int, int], int],
    radial_edges: list[int],
) -> dict:
    audit = verify_edge_word(word)
    if not audit["ok"]:
        raise ValueError(f"word failed exact verification: {audit}")

    row_lookup = {
        (row["odd"], tuple(row["axes"])): index for index, row in enumerate(rows)
    }
    radial_set = set(radial_edges)
    selected = []
    pair_histogram: Counter[str] = Counter()
    current = 0
    radial_count = 0

    for turn_index in range(32):
        axis0 = int(word[2 * turn_index])
        odd = current ^ (1 << axis0)
        axis1 = int(word[2 * turn_index + 1])
        nxt = odd ^ (1 << axis1)
        axes = tuple(sorted((axis0, axis1)))
        row_id = row_lookup[odd, axes]
        physical = (edge_id[current, odd], edge_id[odd, nxt])
        contribution = sum(edge in radial_set for edge in physical)
        radial_count += contribution
        pair_histogram[f"{axes[0]}{axes[1]}"] += 1
        selected.append(
            {
                "turn": turn_index,
                "row": row_id,
                "odd_vertex": odd,
                "axes": axes,
                "even_vertices": (current, nxt),
                "physical_edges": physical,
                "radial": contribution,
            }
        )
        current = nxt

    return {
        "edge_word": word,
        "exact_verification": {
            "ok": audit["ok"],
            "hamiltonian_ok": audit["hamiltonian_ok"],
            "phi_ok": audit["phi_ok"],
            "static_conflict_pair_count": audit["static_conflict_pair_count"],
        },
        "selected_turn_rows": len(selected),
        "root_axes": selected[0]["axes"],
        "root_symmetry_branch": "N_01" if selected[0]["axes"] == (0, 1) else "other",
        "axis_pair_histogram": dict(sorted(pair_histogram.items())),
        "radial_edges": radial_count,
        "sector_u": radial_count - 4,
        "turns": selected,
    }


def main() -> None:
    default_header = Path(__file__).resolve().parent / "q6_edge_tables.hpp"
    parser = argparse.ArgumentParser()
    parser.add_argument("--header", type=Path, default=default_header)
    parser.add_argument("--word", default=DEFAULT_WORD)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()

    crossings, radial_edges = parse_tables(args.header)
    edges, edge_id = build_edges()
    rows, even_vertices = build_rows(edge_id)
    if len(edges) != 192 or len(crossings) != 120 or len(radial_edges) != 12:
        raise AssertionError((len(edges), len(crossings), len(radial_edges)))
    if len(rows) != 480 or len(even_vertices) != 32:
        raise AssertionError((len(rows), len(even_vertices)))

    report = {
        "tables": {
            "physical_q6_edges": len(edges),
            "strict_phi_crossing_pairs": len(crossings),
            "radial_edges": len(radial_edges),
        },
        "representation": summary(rows, crossings),
        "canonical_witness": witness(args.word, rows, edge_id, radial_edges),
    }
    rendered = json.dumps(report, indent=2)
    if args.output:
        args.output.write_text(rendered + "\n")
    print(rendered)


if __name__ == "__main__":
    main()
