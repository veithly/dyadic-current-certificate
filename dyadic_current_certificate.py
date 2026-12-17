"""Exact path-load certificates for two dyadic trees joined at their leaves."""

from fractions import Fraction


def _width(depth):
    if type(depth) is not int or depth < 0:
        raise ValueError("depth must be a nonnegative integer")
    return 1 << depth


def _leaf(width, p):
    if type(p) is not int or not 0 <= p < width:
        raise ValueError("leaf position outside the tree")
    return width + p


def link_certificate(depth, links, weights=None):
    """Return (total path flow, sum of squared edge loads), exactly.

    A leaf link is a (left_position, right_position) pair. A weight is an
    integer or Fraction. Signed weights are allowed. A nonzero mass M gives
    a root-to-root resistance upper bound budget/M**2.
    """
    width = _width(depth)
    links = tuple(links)
    weights = (1,) * len(links) if weights is None else tuple(weights)
    if len(weights) != len(links):
        raise ValueError("one weight is required per link")
    loads = [{}, {}]
    for (p, q), w in zip(links, weights):
        if type(w) not in (int, Fraction):
            raise TypeError("weights must be exact integers or Fractions")
        for seen, leaf in zip(loads, (p, q)):
            j = _leaf(width, leaf)
            while j > 1:
                seen[j] = seen.get(j, 0) + w
                j //= 2
    return sum(weights), sum(w*w for ls in loads for w in ls.values())


def symmetric_flow(depth, leaves):
    """Return (exact resistance, positions, unit path weights).

    Both trees carry the same leaf positions and each link preserves the
    position. A trie branches only where the selected paths diverge. Mirror
    symmetry wires the shared leaves to the common midpoint; the resistance
    is twice the single-trie resistance to that midpoint.
    """
    width = _width(depth)
    leaves = tuple(sorted(leaves))
    if not leaves or len(set(leaves)) != len(leaves):
        raise ValueError("a nonempty set of distinct leaves is required")
    for p in leaves:
        _leaf(width, p)

    def solve(a, b, d):
        if b - a == 1:
            return Fraction(d), (a,)
        diverge = (leaves[a] ^ leaves[b-1]).bit_length()
        bit = 1 << (diverge - 1)
        lo, hi = a, b
        while lo < hi:
            m = (lo+hi)//2
            if leaves[m] & bit:
                hi = m
            else:
                lo = m+1
        l, lt = solve(a, lo, diverge-1)
        r, rt = solve(lo, b, diverge-1)
        l, r = 1+l, 1+r
        return d-diverge+l*r/(l+r), (r/(l+r), lt, rt)

    resistance, trie = solve(0, len(leaves), depth)
    weights = [Fraction(0)]*len(leaves)

    def fill(node, total):
        if len(node) == 1:
            weights[node[0]] = total
        else:
            share, left, right = node
            fill(left, total*share)
            fill(right, total*(1-share))

    fill(trie, Fraction(1))
    return 2*resistance, leaves, tuple(weights)
