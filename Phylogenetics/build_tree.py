#!/usr/bin/env python3
"""
Build a phylogenetic tree from an aligned FASTA file, the simple way.
This is a teaching re-implementation of the two core ideas inside tools
like FastTree:
  1. Turn a multiple sequence alignment into a matrix of pairwise
     evolutionary distances.
  2. Turn that distance matrix into a tree (here: neighbor-joining),
     written out in Newick format.
Usage:
    python3 build_tree.py aligned.fasta > tree.nwk
-------------------------------------------------------------------
JUDGEMENT CALLS (read this!)
-------------------------------------------------------------------
* Gaps: when comparing a pair of sequences, any column where EITHER
  sequence has a gap ("-") is simply skipped. This is called
  "pairwise deletion". A gap means "we don't know what to compare
  here", so it contributes neither a match nor a mismatch.
  (The alternative, "complete deletion", throws away a column if ANY
  sequence in the whole alignment has a gap there — stricter, but you
  can lose most of your data.)
* Ambiguous bases (N, R, Y, ...): also skipped, same reasoning.
  Only columns where both sequences have a plain A, C, G or T count.
* Distance: we first compute the p-distance = fraction of compared
  columns that differ. Raw p-distance underestimates evolutionary
  change because two substitutions at the same site look like one
  (or zero). The Jukes-Cantor formula corrects for this:
      d = -3/4 * ln(1 - 4/3 * p)
  It assumes all substitutions are equally likely — the simplest
  possible model. (FastTree's -gtr option uses a fancier model where
  each substitution type has its own rate.)
* Tree building: neighbor-joining (Saitou & Nei 1987). At each step,
  join the pair of nodes that are close to each other but far from
  everything else, replace them with a single new node, and repeat.
  It's greedy and fast, and produces an unrooted tree. Newick format
  wants a root, so we arbitrarily write the last three remaining
  nodes as a trifurcation at the "root" — standard practice for
  unrooted trees.
"""
import math
import sys
VALID = set("ACGT")
# ----------------------------------------------------------------
# Step 0: read the alignment
# ----------------------------------------------------------------
def read_fasta(path):
    """Return a list of (name, sequence) tuples."""
    records = []
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    return records
# ----------------------------------------------------------------
# Step 1: pairwise distances
# ----------------------------------------------------------------
def pairwise_distance(seq_a, seq_b):
    """Jukes-Cantor distance between two aligned sequences."""
    compared = 0   # columns where both have a real base
    differing = 0  # ... of which, the bases differ
    for a, b in zip(seq_a, seq_b):
        if a in VALID and b in VALID:   # skip gaps & ambiguity codes
            compared += 1
            if a != b:
                differing += 1
    if compared == 0:
        sys.exit("error: a pair of sequences shares no comparable columns")
    p = differing / compared
    if p >= 0.75:
        # JC formula blows up; sequences are as different as random.
        sys.exit(f"error: sequences too divergent for Jukes-Cantor (p={p:.3f})")
    return -0.75 * math.log(1.0 - (4.0 / 3.0) * p)
def distance_matrix(records):
    """Full symmetric matrix of pairwise distances."""
    n = len(records)
    d = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d[i][j] = d[j][i] = pairwise_distance(records[i][1], records[j][1])
    return d
# ----------------------------------------------------------------
# Step 2: neighbor-joining
# ----------------------------------------------------------------
def neighbor_joining(names, d):
    """
    Build an unrooted tree by neighbor-joining.
    `nodes` holds a Newick string for every live node; when two nodes
    are joined they are replaced by "(left:len,right:len)". The final
    string is therefore the whole tree.
    """
    nodes = list(names)
    d = [row[:] for row in d]  # work on a copy
    n = len(nodes)
    while n > 3:
        # Total distance from each node to all others.
        total = [sum(row) for row in d]
        # Q-criterion: find the pair to join. Subtracting the totals
        # favours pairs that are close together AND far from the rest,
        # which is what makes NJ work on non-clock-like trees.
        best, best_q = None, math.inf
        for i in range(n):
            for j in range(i + 1, n):
                q = (n - 2) * d[i][j] - total[i] - total[j]
                if q < best_q:
                    best_q, best = q, (i, j)
        i, j = best
        # Branch lengths from i and j to their new parent node.
        li = 0.5 * d[i][j] + (total[i] - total[j]) / (2 * (n - 2))
        lj = d[i][j] - li
        li, lj = max(li, 0.0), max(lj, 0.0)  # no negative branches
        new_node = f"({nodes[i]}:{li:.5f},{nodes[j]}:{lj:.5f})"
        # Distance from every other node k to the new node.
        new_dists = [0.5 * (d[i][k] + d[j][k] - d[i][j])
                     for k in range(n) if k != i and k != j]
        # Remove i and j (higher index first), append the new node.
        keep = [k for k in range(n) if k != i and k != j]
        nodes = [nodes[k] for k in keep] + [new_node]
        d = [[d[a][b] for b in keep] for a in keep]
        for row, dist in zip(d, new_dists):
            row.append(dist)
        d.append(new_dists + [0.0])
        n -= 1
    # Three nodes left: join them at an (arbitrary) root trifurcation.
    l0 = max(0.0, 0.5 * (d[0][1] + d[0][2] - d[1][2]))
    l1 = max(0.0, 0.5 * (d[0][1] + d[1][2] - d[0][2]))
    l2 = max(0.0, 0.5 * (d[0][2] + d[1][2] - d[0][1]))
    return (f"({nodes[0]}:{l0:.5f},{nodes[1]}:{l1:.5f},"
            f"{nodes[2]}:{l2:.5f});")
# ----------------------------------------------------------------
def main():
    if len(sys.argv) != 2:
        sys.exit("usage: build_tree.py aligned.fasta > tree.nwk")
    records = read_fasta(sys.argv[1])
    if len(records) < 3:
        sys.exit("error: need at least 3 sequences to build a tree")
    names = [name for name, _ in records]
    d = distance_matrix(records)
    # Print the matrix to stderr so you can inspect it without
    # polluting the Newick output on stdout.
    print("Distance matrix (Jukes-Cantor):", file=sys.stderr)
    width = max(len(n) for n in names)
    print(" " * width, *[f"{n[:9]:>10}" for n in names], file=sys.stderr)
    for name, row in zip(names, d):
        print(f"{name:<{width}}", *[f"{x:10.4f}" for x in row],
              file=sys.stderr)
    print(neighbor_joining(names, d))
if __name__ == "__main__":
    main()