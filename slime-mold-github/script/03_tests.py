"""Compare host and community splits with explicit permutation restrictions."""

import ast
import csv
from itertools import permutations, product
from pathlib import Path

from cid import edges, exact, prune, setup, tips


def read_tree(text):
    # R exports topology only: integer labels, parentheses and commas.
    tree = ast.literal_eval(text.strip().rstrip(";"))
    if sorted(tips(tree)) != list(range(1, 14)):
        raise ValueError("Expected one occurrence of each ID from 1 to 13")
    return tree


def collapse(tree, target):
    """Remove one specified internal edge, leaving its children unresolved."""
    if type(tree) == int:
        return tree
    children = []
    for child in tree:
        if set(tips(child)) == target:
            children.extend(child)
        else:
            children.append(collapse(child, target))
    return tuple(children)


def blocked(h, c, blocks):
    """Unlisted tips stay fixed. Each listed block permutes independently."""
    calc = setup(h, c)
    obs = calc(edges(h))
    less = tied = total = 0
    for orders in product(*(permutations(b) for b in blocks)):
        mapping = {
            i: j for block, order in zip(blocks, orders) for i, j in zip(block, order)
        }
        score = calc(edges(h, mapping))
        total += 1
        less += int(score < obs - 1e-10)
        tied += int(abs(score - obs) <= 1e-10)
    return obs, less, tied, total, (less + tied) / total


def main():
    host = read_tree(Path("data/host.nwk").read_text())
    with open("data/samples.csv", encoding="utf-8-sig") as f:
        rows = sorted(csv.DictReader(f), key=lambda x: int(x["ID"]))
    A, B = list(range(1, 7)), list(range(7, 14))
    if sorted(sorted(tips(branch)) for branch in host) != [A, B]:
        raise ValueError("The host root must separate the two projects")
    sites = {}
    for row in rows[6:]:
        site = row["location"].strip()
        if not site:
            raise ValueError("Missing project B location")
        sites.setdefault(site, []).append(int(row["ID"]))
    with open("report/trees.csv") as f:
        trees = list(csv.DictReader(f))
    cache = {}
    with open("report/tests.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["scenario", "n", "CID", "less", "ties", "assignments", "p_lower"])

        def run(label, h, c, blocks=None):
            # Store equivalent unrooted comparisons once across trim/method settings.
            key = (tuple(edges(h)), tuple(edges(c)), tuple(sorted(tips(h))))
            if blocks is not None:
                result = blocked(h, c, blocks)
            else:
                if key not in cache:
                    cache[key] = exact(h, c)
                result = cache[key]
            out.writerow([label, len(tips(h)), *result])
            f.flush()

        for row in trees:
            drop = [int(x) for x in row["excluded"].split("_") if x]
            h = prune(host, drop)
            c = ast.literal_eval(row["tree"].rstrip(";"))
            label = "_".join(row[k] for k in ("trim", "mode", "method"))
            if drop:
                label += "_recluster_without_" + row["excluded"]
            if label == "20_counts_ward.D2":
                baseline = c
            run(label, h, c)

        # Pruning leaves the original clustering intact. Compare with refitting above.
        for ids in [(i,) for i in A + B] + [(9, 12), (7, 9)]:
            run(
                "prune_" + "_".join(map(str, ids)),
                prune(host, ids),
                prune(baseline, ids),
            )
        weak = collapse(host, {7, 8, 13})
        run("collapse_outer", weak, baseline)
        run("collapse_both", collapse(weak, {7, 8}), baseline)
        for name, blocks in [
            ("A_only", [A]),
            ("B_only", [B]),
            ("B_by_site", list(sites.values())),
            ("A_and_B_by_site", [A, *sites.values()]),
        ]:
            run(name, host, baseline, blocks)


if __name__ == "__main__":
    main()
