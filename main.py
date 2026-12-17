import os

# Minimum vertex cover, exact, for graphs with at most 40 vertices.
# Strategy per connected component:
#   * max degree <= 2  -> paths / cycles, closed form
#   * bipartite        -> Koenig: size of a maximum matching
#   * denser graphs    -> maximum clique in the complement (Tomita-style
#                         colour-bounded branch and bound on bitmasks);
#                         cover = n - alpha
#   * sparser graphs   -> branch and bound on the cover itself with
#                         leaf reductions, a maximal-matching bound,
#                         splitting of fragmented remainders into
#                         independent pieces, and an exact-result cache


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
    # search(remaining, cap) returns the exact optimum when it is below
    # cap, and otherwise some value at least cap -- all a pruning caller
    # needs. Only proven-exact results enter the cache, so a pruned probe
    # can never poison a later lookup. When branching fragments the
    # remaining graph, the pieces are solved independently and added:
    # independent subproblems should cost a sum, not a product.
    exact_cache = {}

    def reachable_from(seed_bit, allowed):
        region = seed_bit
        wave = seed_bit
        while wave:
            spread = 0
            scan = wave
            while scan:
                bit = scan & -scan
                scan ^= bit
                spread |= adj[bit.bit_length() - 1]
            wave = spread & allowed & ~region
            region |= wave
        return region

    def search(remaining, cap):
        if cap <= 0:
            return 0
        paid = 0
        # Reductions: drop isolated vertices; a leaf forces its neighbour
        # (a lone edge forces just one of its two ends).
        while True:
            if not remaining:
                return paid
            forced = 0
            scan = remaining
            shrank = False
            while scan:
                bit = scan & -scan
                scan ^= bit
                nbrs = adj[bit.bit_length() - 1] & remaining
                if not nbrs:
                    remaining &= ~bit
                    shrank = True
                elif nbrs & (nbrs - 1) == 0:
                    if adj[nbrs.bit_length() - 1] & remaining == bit:
                        forced |= bit if bit < nbrs else nbrs
                    else:
                        forced |= nbrs
            if forced:
                paid += forced.bit_count()
                remaining &= ~forced
                shrank = True
                if paid >= cap:
                    return paid
            if not shrank:
                break
        if not remaining:
            return paid
        room = cap - paid
        cached = exact_cache.get(remaining)
        if cached is not None:
            return paid + cached
        piece = reachable_from(remaining & -remaining, remaining)
        if piece != remaining:
            first = search(piece, room)
            if first >= room:
                return paid + first
            joined = first + search(remaining & ~piece, room - first)
            if joined < room:
                exact_cache[remaining] = joined
            return paid + joined
        # One scan: greedy maximal matching (lower bound) + pivot choice.
        matched = 0
        claimed = 0
        pivot_bit = 0
        pivot_nbrs = 0
        pivot_deg = -1
        scan = remaining
        while scan:
            bit = scan & -scan
            scan ^= bit
            nbrs = adj[bit.bit_length() - 1] & remaining
            deg = nbrs.bit_count()
            if deg > pivot_deg:
                pivot_deg = deg
                pivot_bit = bit
                pivot_nbrs = nbrs
            if not claimed & bit:
                free_nbrs = nbrs & ~claimed
                if free_nbrs:
                    matched += 1
                    claimed |= bit | (free_nbrs & -free_nbrs)
        if matched >= room:
            return paid + matched
        # Branch: pivot in, or pivot out with every neighbour in. The
        # second branch only has to beat whatever the first one found.
        best = 1 + search(remaining & ~pivot_bit, room - 1)
        if pivot_deg < best and pivot_deg < room:
            alt_cap = (best if best < room else room) - pivot_deg
            alt = pivot_deg + search(remaining & ~pivot_bit & ~pivot_nbrs, alt_cap)
            if alt < best:
                best = alt
        if best < room:
            exact_cache[remaining] = best
        return paid + best

    return search(mask, _greedy_cover(adj, mask) + 1)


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
