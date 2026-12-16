"""Optional exact unrestricted test. This null allows labels to cross projects."""

import ast
import csv
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
from math import factorial
from pathlib import Path

from cid import compressed, edges, setup, tips


def initialise(host, community):
    # Construct the score matrix once per worker. Do not pickle it per task.
    global score, observed, groups, names
    score = setup(host, community)
    observed = score(edges(host))
    names = sorted(tips(host))
    groups = [(sorted(tips(g)), compressed(g)) for g in host]


def remap(group, labels):
    """Transport the unique subtree configurations onto a new label set."""
    ids, states = group
    masks = {
        x: sum(1 << j for i, j in zip(ids, labels) if x & (1 << i))
        for row in states
        for x in row
    }
    return [(tuple(masks[x] for x in row), count) for row, count in states.items()]


def count(task):
    labels, weight = task
    left = remap(groups[0], labels)
    right = remap(groups[1], sorted(set(names) - set(labels)))
    less = ties = total = 0
    for (a, na), (b, nb) in product(left, right):
        # Drop the complementary copy of the root split (last mask in b).
        diff = score(list(a + b[:-1])) - observed
        n = na * nb * weight
        total += n
        if diff < -1e-10:
            less += n
        elif abs(diff) <= 1e-10:
            ties += n
    return less, ties, total


def partitions(host, community):
    # Swapping community sisters preserves the distance. If a pair straddles
    # projects, evaluate one orientation and count its mirror as well.
    ids = sorted(tips(host))
    full = sum(1 << i for i in ids)
    sisters = [
        x
        for edge in edges(community)
        for x in (edge, full ^ edge)
        if x.bit_count() == 2
    ]
    for subset in combinations(ids, len(tips(host[0]))):
        mask = sum(1 << i for i in subset)
        weight = 1
        for pair in sisters:
            shared = mask & pair
            if shared.bit_count() == 1:
                if shared != pair & -pair:
                    weight = 0
                    break
                weight *= 2
        if weight:
            yield subset, weight


if __name__ == "__main__":
    host = ast.literal_eval(Path("data/host.nwk").read_text().strip().rstrip(";"))
    with open("report/trees.csv") as f:
        row = next(
            r
            for r in csv.DictReader(f)
            if r["trim"] == "20"
            and r["mode"] == "counts"
            and r["method"] == "ward.D2"
            and not r["excluded"]
        )
    community = ast.literal_eval(row["tree"].rstrip(";"))
    with ProcessPoolExecutor(
        max_workers=4, initializer=initialise, initargs=(host, community)
    ) as pool:
        counts = pool.map(count, partitions(host, community))
        less, ties, total = map(sum, zip(*counts))
    if total != factorial(len(tips(host))):
        raise ValueError("Incomplete unrestricted enumeration")
    with open("report/global.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["less", "ties", "assignments", "p_lower"])
        out.writerow([less, ties, total, (less + ties) / total])
