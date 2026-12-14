import os
import sys


def solve_graph(n, adj):
    # adj: list of neighbour bitmasks (no self bits). Returns MVC size.
    alive = 0
    for i in range(n):
        if adj[i]:
            alive |= 1 << i
    if not alive:
        return 0
    total = 0
    rest = alive
    while rest:
        # one connected component via bitmask BFS
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest ^= comp
        total += solve_component(comp, adj)
    return total


def solve_component(comp, adj):
    # Bipartite? Colour by BFS layers; if yes, MVC = max matching (Koenig).
    seen = comp & -comp
    layer = seen
    left = 0
    parity = 0
    while layer:
        if parity == 0:
            left |= layer
        nxt = 0
        f = layer
        while f:
            b = f & -f
            nb = adj[b.bit_length() - 1] & comp
            if nb & layer:
                return comp.bit_count() - max_independent(comp, adj)
            nxt |= nb
            f ^= b
        layer = nxt & ~seen
        seen |= layer
        parity ^= 1
    return max_matching(left, comp ^ left, adj)


def max_matching(left, right, adj):
    # Small components (the graded size, n <= 40): greedy-seeded Kuhn on
    # bitmasks is fastest. Large components: Hopcroft-Karp over adjacency
    # lists extracted once -- Kuhn re-scans wide bitmasks and can revisit
    # left vertices exponentially often there (n=600 random bipartite did
    # not finish in 40 s, HK takes ~3 ms); HK is O(E sqrt V) but its
    # overhead loses ~2x at n=40, hence the dispatch.
    if left.bit_count() <= 48:
        match_r = {}
        matched_l = 0
        f = left
        while f:
            b = f & -f
            v = b.bit_length() - 1
            nb = adj[v] & right
            while nb:
                bb = nb & -nb
                u = bb.bit_length() - 1
                if u not in match_r:
                    match_r[u] = v
                    matched_l |= b
                    break
                nb ^= bb
            f ^= b

        def try_k(v, vis):
            nb = adj[v] & right & ~vis
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                vis |= b
                if u not in match_r or try_k(match_r[u], vis):
                    match_r[u] = v
                    return True
                nb ^= b
            return False

        size = len(match_r)
        f = left & ~matched_l
        while f:
            b = f & -f
            if try_k(b.bit_length() - 1, 0):
                size += 1
            f ^= b
        return size
    neighbours = {}
    f = left
    while f:
        b = f & -f
        v = b.bit_length() - 1
        nb = adj[v] & right
        lst = []
        while nb:
            bb = nb & -nb
            lst.append(bb.bit_length() - 1)
            nb ^= bb
        neighbours[v] = lst
        f ^= b
    pair_l = {v: -1 for v in neighbours}
    pair_r = {}
    dist = {}
    inf = float("inf")

    dist_nil = [inf]
    ptr = {}

    def bfs():
        queue = []
        for v in neighbours:
            if pair_l[v] == -1:
                dist[v] = 0
                queue.append(v)
            else:
                dist[v] = inf
            ptr[v] = 0
        dist_nil[0] = inf
        head = 0
        while head < len(queue):
            v = queue[head]
            head += 1
            if dist[v] < dist_nil[0]:
                for u in neighbours[v]:
                    w = pair_r.get(u, -1)
                    if w == -1:
                        dist_nil[0] = dist[v] + 1
                    elif dist[w] == inf:
                        dist[w] = dist[v] + 1
                        queue.append(w)
        return dist_nil[0] != inf

    sys.setrecursionlimit(max(sys.getrecursionlimit(), 100000))

    def dfs(v):
        lst = neighbours[v]
        while ptr[v] < len(lst):
            u = lst[ptr[v]]
            ptr[v] += 1
            w = pair_r.get(u, -1)
            if (w == -1 and dist_nil[0] == dist[v] + 1) or (
                w != -1 and dist[w] == dist[v] + 1 and dfs(w)
            ):
                pair_l[v] = u
                pair_r[u] = v
                return True
        dist[v] = inf
        return False

    size = 0
    # Greedy seed first so most phases start near-maximal.
    for v, lst in neighbours.items():
        for u in lst:
            if u not in pair_r:
                pair_l[v] = u
                pair_r[u] = v
                size += 1
                break
    while bfs():
        for v in neighbours:
            if pair_l[v] == -1 and dfs(v):
                size += 1
    return size


def greedy_mis(mask, adj):
    size = 0
    m = mask
    while m:
        best_v = -1
        best_d = 99
        f = m
        while f:
            b = f & -f
            v = b.bit_length() - 1
            d = (adj[v] & m).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d == 0:
                    break
            f ^= b
        size += 1
        m &= ~(adj[best_v] | (1 << best_v))
    return size


def clique_cover_bound(mask, adj, limit):
    # Greedy partition into cliques by repeated maximal-clique extraction:
    # alpha(mask) <= number of cliques. Early-exits once past limit.
    classes = 0
    un = mask
    while un:
        classes += 1
        if classes > limit:
            return classes
        cand = un
        clique = 0
        while cand:
            b = cand & -cand
            clique |= b
            cand &= adj[b.bit_length() - 1]
        un &= ~clique
    return classes


def max_independent(mask, adj):
    best = greedy_mis(mask, adj)
    if best >= clique_cover_bound(mask, adj, best):
        return best
    # Branch and bound. Stack entries: (mask, current_size)
    stack = [(mask, 0)]
    while stack:
        m, cur = stack.pop()
        bv = -1
        # Reductions in one scan that also picks the branch vertex:
        # degree <= 1 -> take the vertex; degree 2 in a triangle -> take it.
        while True:
            if not m:
                if cur > best:
                    best = cur
                break
            leaf = -1
            leaf_nb = 0
            deg2 = None
            bv = -1
            bd = -1
            f = m
            while f:
                b = f & -f
                v = b.bit_length() - 1
                nb = adj[v] & m
                d = nb.bit_count()
                if d <= 1:
                    leaf = v
                    leaf_nb = nb
                    break
                if d == 2 and deg2 is None:
                    deg2 = (v, nb)
                if d > bd:
                    bd = d
                    bv = v
                f ^= b
            if leaf >= 0:
                cur += 1
                m &= ~((1 << leaf) | leaf_nb)
                continue
            if deg2 is not None:
                v, nb = deg2
                a = (nb & -nb).bit_length() - 1
                b2 = (nb ^ (1 << a)).bit_length() - 1
                if adj[a] >> b2 & 1:
                    cur += 1
                    m &= ~(nb | (1 << v))
                    continue
            break
        if not m:
            continue
        gap = best - cur
        pc = m.bit_count()
        if pc <= gap:
            continue
        if pc - gap <= 14 and clique_cover_bound(m, adj, gap) <= gap:
            continue
        bit = 1 << bv
        # Exclude branch pushed first so include runs first.
        stack.append((m ^ bit, cur))
        stack.append((m & ~(adj[bv] | bit), cur + 1))
    return best


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    pos = 1
    out = []
    for _ in range(t):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    files = [x for x in names if x.endswith(".in")]
    if files:
        name = files[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve_batch(data)
        try:
            os.makedirs("/output", exist_ok=True)
        except OSError:
            pass
        with open("/output/" + name[:-3] + ".out", "wb") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve_batch(data))


if __name__ == "__main__":
    main()
