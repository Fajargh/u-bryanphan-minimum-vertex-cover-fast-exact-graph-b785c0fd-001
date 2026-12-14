"""Exact minimum vertex cover size for a batch of small graphs.

Reads the only file in the input directory (MAKEFUN_INPUT_DIR or /input)
and writes one integer per graph to the matching file in the output
directory (MAKEFUN_OUTPUT_DIR or /output).

Method, per connected component (isolated vertices never count):
  * bipartite components are solved exactly by Koenig's theorem
    (minimum vertex cover = maximum matching, Kuhn's algorithm);
  * other components go through a maximum independent set: leaves are
    taken outright (a vertex of degree at most one is in some maximum
    independent set), and the remaining core is solved as a maximum
    clique of the complement graph by Tomita-style branch and bound
    over bitmasks, with a greedy bitset colouring bound and greedy
    independent sets as the starting incumbent.
The cover size is |component| - alpha(component).
"""

import os


def matching_size(adj, left):
    """Maximum bipartite matching; `left` holds one colour class."""
    match_r = {}

    def augment(u, seen):
        nbrs = adj[u]
        while nbrs:
            b = nbrs & -nbrs
            nbrs ^= b
            v = b.bit_length() - 1
            if v in seen:
                continue
            seen.add(v)
            w = match_r.get(v, -1)
            if w < 0 or augment(w, seen):
                match_r[v] = u
                return True
        return False

    size = 0
    # Fewest neighbours first tends to find augmenting paths sooner.
    for u in sorted(left, key=lambda x: adj[x].bit_count()):
        if augment(u, set()):
            size += 1
    return size


def bipartite_cover(adj, comp):
    """Cover size if the component is bipartite, else -1."""
    colour = {}
    left = []
    start = (comp & -comp).bit_length() - 1
    colour[start] = 0
    left.append(start)
    frontier = 1 << start
    seen = frontier
    c = 0
    while frontier:
        nxt = 0
        f = frontier
        while f:
            b = f & -f
            f ^= b
            nxt |= adj[b.bit_length() - 1]
        if nxt & frontier:
            return -1  # edge inside one layer: odd cycle
        nxt &= comp & ~seen
        c ^= 1
        f = nxt
        while f:
            b = f & -f
            f ^= b
            v = b.bit_length() - 1
            colour[v] = c
            if c == 0:
                left.append(v)
        seen |= nxt
        frontier = nxt
    # Match from the smaller side.
    if len(left) * 2 > comp.bit_count():
        left = [v for v in colour if colour[v] == 1]
    return matching_size(adj, left)


def alpha(adj, comp):
    """Size of a maximum independent set of the component mask."""
    base = 0
    p = comp
    while p:
        q = p
        leaf = -1
        while q:
            b = q & -q
            q ^= b
            v = b.bit_length() - 1
            if (adj[v] & p).bit_count() <= 1:
                leaf = v
                break
        if leaf < 0:
            break
        base += 1
        p &= ~(adj[leaf] | (1 << leaf))
    if not p:
        return base

    # Relabel the core 0..k-1, lowest degree first (highest degree in
    # the complement), which makes the colouring bound tighter.
    pairs = []
    q = p
    while q:
        b = q & -q
        q ^= b
        v = b.bit_length() - 1
        pairs.append(((adj[v] & p).bit_count(), v))
    k = len(pairs)
    pairs.sort()
    if pairs[0][0] == k - 1:
        return base + 1  # the core is a clique
    verts = [v for _, v in pairs]
    index = [-1] * 40
    for i, v in enumerate(verts):
        index[v] = i
    ladj = [0] * k
    for i, v in enumerate(verts):
        nbrs = adj[v] & p
        mask = 0
        while nbrs:
            b = nbrs & -nbrs
            nbrs ^= b
            mask |= 1 << index[b.bit_length() - 1]
        ladj[i] = mask
    full = (1 << k) - 1
    cadj = [full ^ ladj[i] ^ (1 << i) for i in range(k)]

    # Greedy independent sets for a starting incumbent: repeatedly take
    # a minimum-degree vertex, and a single pass in degree order.
    best = 0
    rest = full
    cnt = 0
    while rest:
        pick = -1
        pick_d = k + 1
        q = rest
        while q:
            b = q & -q
            q ^= b
            v = b.bit_length() - 1
            d = (ladj[v] & rest).bit_count()
            if d < pick_d:
                pick_d = d
                pick = v
        cnt += 1
        rest &= ~(ladj[pick] | (1 << pick))
    if cnt > best:
        best = cnt
    taken_neighbours = 0
    cnt = 0
    for v in range(k):
        if not (taken_neighbours >> v) & 1:
            cnt += 1
            taken_neighbours |= ladj[v] | (1 << v)
    if cnt > best:
        best = cnt
    if best == k:
        return base + best

    def expand(depth, cand):
        nonlocal best
        if depth + cand.bit_count() <= best:
            return
        # Bitset colouring of the complement: each colour class (a
        # clique of the original graph) is built by taking a vertex
        # and keeping only its non-neighbours in the complement, so
        # the whole colouring is a few mask operations per vertex.
        # A clique of the complement meets each class at most once,
        # so the colour numbers bound the clique still reachable.
        order = []
        colours = []
        rest = cand
        colour = 0
        while rest:
            colour += 1
            avail = rest
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                colours.append(colour)
                rest ^= b
                avail &= ~cadj[v]
                avail ^= b
        if depth + colour <= best:
            return
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = order[i]
            new_cand = cand & cadj[v]
            if new_cand:
                expand(depth + 1, new_cand)
            elif depth + 1 > best:
                best = depth + 1
            cand ^= 1 << v

    expand(0, full)
    return base + best


def cover_size(n, adj):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    total = 0
    rest = active
    while rest:
        # Grow one connected component by repeated neighbourhood union.
        comp = rest & -rest
        frontier = comp
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                f ^= b
                nxt |= adj[b.bit_length() - 1]
            nxt &= rest & ~comp
            comp |= nxt
            frontier = nxt
        rest &= ~comp
        size = comp.bit_count()
        if size == 2:
            total += 1
            continue
        bip = bipartite_cover(adj, comp)
        if bip >= 0:
            total += bip
        else:
            total += size - alpha(adj, comp)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    pos = 0
    t = nums[pos]
    pos += 1
    answers = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(cover_size(n, adj)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
