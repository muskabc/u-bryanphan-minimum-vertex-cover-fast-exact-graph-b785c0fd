import os

# Minimum vertex cover, exact, for graphs with at most 40 vertices.
# Strategy per connected component:
#   * max degree <= 2  -> paths / cycles, closed form
#   * bipartite        -> Koenig: size of a maximum matching
#   * denser graphs    -> maximum clique in the complement (Tomita-style
#                         colour-bounded branch and bound on bitmasks);
#                         cover = n - alpha
#   * sparser graphs   -> branch and bound on the cover itself with
#                         leaf reductions and a maximal-matching bound


def _matching_cover(adj, verts):
    # Bipartite test (colouring) + maximum matching (Kuhn) in one pass.
    # Returns matching size if bipartite, else -1.
    colour = {}
    left = []
    for s in verts:
        if s in colour:
            continue
        colour[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            if colour[v] == 0:
                left.append(v)
            cv = colour[v] ^ 1
            nb = adj[v]
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                nb ^= b
                c = colour.get(u)
                if c is None:
                    colour[u] = cv
                    stack.append(u)
                elif c != cv:
                    return -1
    match_r = {}

    def augment(v, seen):
        nb = adj[v]
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            if u in seen:
                continue
            seen.add(u)
            w = match_r.get(u)
            if w is None or augment(w, seen):
                match_r[u] = v
                return True
        return False

    size = 0
    # Highest-degree left vertices first: fewer augmenting searches.
    left.sort(key=lambda v: -adj[v].bit_count())
    for v in left:
        if augment(v, set()):
            size += 1
    return size


def _greedy_cover(adj, mask):
    taken = 0
    m = mask
    while m:
        # pick max-degree vertex in m
        best_v = -1
        best_d = 0
        mm = m
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            d = (adj[v] & m).bit_count()
            if d > best_d:
                best_d = d
                best_v = v
        if best_d == 0:
            break
        taken += 1
        m &= ~(1 << best_v)
    return taken


def _cover_branch(adj, mask):
    # Exact cover size of the subgraph induced by mask (sparse case).
    best = [_greedy_cover(adj, mask)]
    seen = {}

    def dfs(m, taken):
        # Reductions: drop isolated vertices; a leaf forces its neighbour.
        while True:
            if not m:
                if taken < best[0]:
                    best[0] = taken
                return
            forced = 0
            mm = m
            changed = False
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                nb = adj[v] & m
                if not nb:
                    m &= ~b
                    changed = True
                elif nb & (nb - 1) == 0:
                    u = nb.bit_length() - 1
                    if (adj[u] & m) & ((adj[u] & m) - 1):
                        forced |= nb
                    else:
                        # Disjoint single edge: take one end only.
                        forced |= b if v < u else nb
            if forced:
                taken += forced.bit_count()
                if taken >= best[0]:
                    return
                m &= ~forced
                changed = True
            if not changed:
                break
        if taken >= best[0]:
            return
        prev = seen.get(m)
        if prev is not None and prev <= taken:
            return
        seen[m] = taken
        # Lower bound: greedy maximal matching; also find branch vertex.
        lb = 0
        used = 0
        branch_v = -1
        branch_d = -1
        mm = m
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            nb = adj[v] & m
            d = nb.bit_count()
            if d > branch_d:
                branch_d = d
                branch_v = v
            if not (used & b):
                rest = nb & ~used
                if rest:
                    lb += 1
                    used |= b | (rest & -rest)
        if taken + lb >= best[0]:
            return
        v = branch_v
        bit = 1 << v
        # Include v, then exclude v (which forces all its neighbours in).
        dfs(m & ~bit, taken + 1)
        nb = adj[v] & m
        if taken + branch_d < best[0]:
            dfs(m & ~bit & ~nb, taken + branch_d)

    dfs(mask, 0)
    return best[0]


def _clique_complement(adj, verts):
    # Maximum independent set size via max clique in the complement graph.
    # Relabel component vertices 0..n-1 for dense bitmasks.
    n = len(verts)
    pos = {v: i for i, v in enumerate(verts)}
    full = (1 << n) - 1
    cadj = [0] * n
    for i, v in enumerate(verts):
        nb = adj[v]
        m = 0
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            m |= 1 << pos[u]
        cadj[i] = full & ~m & ~(1 << i)

    # Lower bound on alpha: greedy independent sets from a few orders.
    best = [0]
    orders = [
        sorted(range(n), key=lambda i: cadj[i].bit_count()),
        list(range(n)),
        sorted(range(n), key=lambda i: -cadj[i].bit_count()),
    ]
    for order in orders:
        cand = full
        cnt = 0
        for v in order:
            if cand >> v & 1:
                cnt += 1
                cand &= cadj[v]
                if not cand:
                    break
        if cnt > best[0]:
            best[0] = cnt

    def colour_sort(p):
        order = []
        colours = []
        colour = 0
        uncoloured = p
        while uncoloured:
            colour += 1
            avail = uncoloured
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                colours.append(colour)
                uncoloured &= ~b
                avail &= ~b & ~cadj[v]
        return order, colours

    def expand(depth, p):
        order, colours = colour_sort(p)
        for i in range(len(order) - 1, -1, -1):
            if depth + colours[i] <= best[0]:
                return
            v = order[i]
            new_p = p & cadj[v]
            if new_p:
                expand(depth + 1, new_p)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            p &= ~(1 << v)

    expand(0, full)
    return n - best[0]


def _component_cover(adj, verts):
    n = len(verts)
    if n == 1:
        return 0
    mask = 0
    degsum = 0
    maxd = 0
    for v in verts:
        mask |= 1 << v
        d = adj[v].bit_count()
        degsum += d
        if d > maxd:
            maxd = d
    edges = degsum // 2
    if edges == n * (n - 1) // 2:
        return n - 1
    if maxd <= 2:
        # Path or cycle.
        if edges == n:  # cycle
            return (n + 1) // 2
        return n // 2  # path
    m = _matching_cover(adj, verts)
    if m >= 0:
        return m
    if degsum >= 3 * n:  # average degree >= 3: complement clique wins
        return _clique_complement(adj, verts)
    return _cover_branch(adj, mask)


def solve_graph(n, adj):
    seen = 0
    total = 0
    for s in range(n):
        if seen >> s & 1 or not adj[s]:
            seen |= 1 << s
            continue
        # collect component
        comp = []
        stack = [s]
        seen |= 1 << s
        while stack:
            v = stack.pop()
            comp.append(v)
            nb = adj[v] & ~seen
            while nb:
                b = nb & -nb
                seen |= b
                stack.append(b.bit_length() - 1)
                nb ^= b
        total += _component_cover(adj, comp)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    if not nums:
        answers = []
    else:
        it = iter(nums)
        t = next(it)
        answers = []
        for _ in range(t):
            n = next(it)
            m = next(it)
            adj = [0] * n
            for _ in range(m):
                u = next(it)
                v = next(it)
                adj[u] |= 1 << v
                adj[v] |= 1 << u
            answers.append(str(solve_graph(n, adj)))
    out_name = name[:-3] + ".out"
    try:
        os.makedirs(out_dir, exist_ok=True)
    except OSError:
        pass
    out_path = os.path.join(out_dir, out_name)
    with open(out_path, "wb") as fh:
        fh.write(("\n".join(answers) + "\n").encode() if answers else b"")
    try:
        os.chmod(out_path, 0o644)
    except OSError:
        pass


if __name__ == "__main__":
    main()
