"""Exact minimum vertex cover for batches of small graphs (N <= 40).

Reads the single ``<id>.in`` file in ``/input`` and writes one answer per
graph to ``/output/<id>.out``.  Each connected component is solved by the
cheapest exact method that fits it: Koenig matching for bipartite
components, a Tomita-style maximum-clique search on the complement for
dense components, and a clique-cover-bounded branch and bound for the
maximum independent set otherwise.  Adjacency is kept in integer
bitmasks throughout, so duplicate or reversed edges cost nothing.
"""

import os
import sys


def greedy_independent_set(adj, mask):
    """Size of a greedy minimum-degree independent set inside ``mask``."""
    size = 0
    while mask:
        # Pick the vertex of minimum degree within the remaining mask.
        best_v = -1
        best_deg = 100
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            deg = (adj[v] & mask).bit_count()
            if deg < best_deg:
                best_deg = deg
                best_v = v
                if deg == 0:
                    break
            m ^= lsb
        size += 1
        mask &= ~((1 << best_v) | adj[best_v])
    return size


def bipartite_cover(adj, comp, verts):
    """Minimum vertex cover of a bipartite component, or None.

    Returns the size of a maximum matching (Koenig's theorem) when the
    component is bipartite, and None when an odd cycle is found.
    """
    color = {}
    start = verts[0]
    color[start] = 0
    stack = [start]
    while stack:
        v = stack.pop()
        cv = color[v] ^ 1
        nbrs = adj[v] & comp
        while nbrs:
            lsb = nbrs & -nbrs
            u = lsb.bit_length() - 1
            cu = color.get(u, -1)
            if cu < 0:
                color[u] = cv
                stack.append(u)
            elif cu != cv:
                return None
            nbrs ^= lsb

    # Kuhn's augmenting-path algorithm from the colour-0 side.
    match_to = {}  # right vertex -> left vertex matched to it

    def augment(v, seen):
        nbrs = adj[v] & comp
        while nbrs:
            lsb = nbrs & -nbrs
            u = lsb.bit_length() - 1
            nbrs ^= lsb
            if u in seen:
                continue
            seen.add(u)
            w = match_to.get(u, -1)
            if w < 0 or augment(w, seen):
                match_to[u] = v
                return True
        return False

    matching = 0
    for v in verts:
        if color[v] == 0 and augment(v, set()):
            matching += 1
    return matching


def dense_cover(adj, comp, k):
    """Cover size via maximum clique in the complement graph.

    Tomita branch and bound: candidates are greedily coloured (same
    colour = pairwise non-adjacent in the complement), and a branch is
    pruned when its size plus the colour bound cannot beat the best
    clique found so far.
    """
    cadj = {}
    m = comp
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        cadj[v] = comp & ~adj[v] & ~lsb
        m ^= lsb

    best = greedy_independent_set(adj, comp)

    def expand(rsize, p):
        nonlocal best
        # Greedy colouring of the complement, vertices in colour order.
        verts = []
        colors = []
        rest = p
        color = 0
        while rest:
            color += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts.append(v)
                colors.append(color)
                rest ^= lsb
                avail &= ~lsb
                avail &= ~cadj[v]
        for i in range(len(verts) - 1, -1, -1):
            if rsize + colors[i] <= best:
                return
            v = verts[i]
            new_p = p & cadj[v]
            if new_p:
                expand(rsize + 1, new_p)
            elif rsize + 1 > best:
                best = rsize + 1
            p &= ~(1 << v)

    expand(0, comp)
    return k - best


def clique_cover_bound(adj, mask):
    """Upper bound on the independence number: greedy clique partition."""
    count = 0
    m = mask
    while m:
        count += 1
        lsb = m & -m
        v = lsb.bit_length() - 1
        m ^= lsb
        cand = m & adj[v]
        while cand:
            lsb = cand & -cand
            u = lsb.bit_length() - 1
            m ^= lsb
            cand &= adj[u]
    return count


def sparse_cover(adj, comp, k):
    """Cover size via branch and bound on the maximum independent set."""
    best = greedy_independent_set(adj, comp)
    stack = [(comp, 0)]
    while stack:
        mask, taken = stack.pop()
        # Reduction: a vertex of degree <= 1 can always be taken.
        while mask:
            pick = -1
            m = mask
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                if (adj[v] & mask).bit_count() <= 1:
                    pick = v
                    break
                m ^= lsb
            if pick < 0:
                break
            taken += 1
            mask &= ~((1 << pick) | adj[pick])
        if not mask:
            if taken > best:
                best = taken
            continue
        if taken + mask.bit_count() <= best:
            continue
        if taken + clique_cover_bound(adj, mask) <= best:
            continue
        # Branch on a maximum-degree vertex, include-branch first.
        branch_v = -1
        branch_deg = -1
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            deg = (adj[v] & mask).bit_count()
            if deg > branch_deg:
                branch_deg = deg
                branch_v = v
            m ^= lsb
        stack.append((mask & ~(1 << branch_v), taken))
        stack.append((mask & ~((1 << branch_v) | adj[branch_v]), taken + 1))
    return k - best


def solve_graph(n, adj):
    """Minimum vertex cover size, summed over connected components."""
    total = 0
    remaining = (1 << n) - 1
    while remaining:
        # Grow one component by frontier expansion.
        seed = remaining & -remaining
        comp = 0
        frontier = seed
        while frontier:
            comp |= frontier
            nbrs = 0
            f = frontier
            while f:
                lsb = f & -f
                nbrs |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = nbrs & remaining & ~comp
        remaining &= ~comp

        k = comp.bit_count()
        if k == 1:
            continue
        verts = []
        degree_sum = 0
        m = comp
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            verts.append(v)
            degree_sum += adj[v].bit_count()
            m ^= lsb

        cover = bipartite_cover(adj, comp, verts)
        if cover is not None:
            total += cover
        elif degree_sum >= 11 * k:
            total += dense_cover(adj, comp, k)
        else:
            total += sparse_cover(adj, comp, k)
    return total


def solve(data):
    """Parse the integer stream and return one answer per graph."""
    if not data:
        return []
    t = data[0]
    idx = 1
    answers = []
    for _ in range(t):
        n = data[idx]
        m = data[idx + 1]
        idx += 2
        pairs = data[idx:idx + 2 * m]
        idx += 2 * m
        # Vertices may be 0- or 1-based; a label equal to n (with no 0
        # present) means 1-based.  Anything else is already 0-based, and
        # the ambiguous middle range is isomorphic either way.
        offset = 1 if (n in pairs and 0 not in pairs) else 0
        adj = [0] * n
        for i in range(0, 2 * m, 2):
            u = pairs[i] - offset
            v = pairs[i + 1] - offset
            if u != v and 0 <= u < n and 0 <= v < n:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        answers.append(solve_graph(n, adj))
    return answers


def main():
    in_path = None
    if os.path.isdir("/input"):
        names = sorted(name for name in os.listdir("/input")
                       if name.endswith(".in"))
        if names:
            in_path = os.path.join("/input", names[0])
    if in_path is None:
        # Local-testing fallback only; the grader uses /input + /output.
        raw = sys.stdin.buffer.read()
        answers = solve(list(map(int, raw.split())))
        sys.stdout.write("".join(f"{a}\n" for a in answers))
        return
    with open(in_path, "rb") as fh:
        raw = fh.read()
    answers = solve(list(map(int, raw.split())))
    os.makedirs("/output", exist_ok=True)
    out_name = os.path.basename(in_path)[:-3] + ".out"
    with open(os.path.join("/output", out_name), "w") as fh:
        fh.write("".join(f"{a}\n" for a in answers))


if __name__ == "__main__":
    main()
