import os

# Exact minimum vertex cover = N - maximum independent set.
# Hybrid bitmask branch-and-bound, dispatched per connected component:
#  - sparse components: MIS search with leaf/isolated reductions and a
#    greedy clique-cover upper bound;
#  - denser components: maximum clique on the complement graph with a
#    greedy-colouring bound, degree ordering and a greedy clique start.
# All adjacency is Python int bitmasks; duplicate/reversed edges collapse
# into the same bits, isolated vertices never enter a component, and every
# prune uses a proven bound so the answer is always the exact optimum.


def mis_sparse(n, adj):
    """Maximum independent set size, sparse graph (leaf + clique cover)."""
    full = (1 << n) - 1
    best = 0
    for mode in range(3):  # greedy lower bounds: min-degree, max-degree, min
        cand = full
        c = 0
        while cand:
            bv = -1
            bd = 99
            m = cand
            while m:
                l = m & -m
                v = l.bit_length() - 1
                m ^= l
                d = (adj[v] & cand).bit_count()
                if mode == 1:
                    d = -d
                if d < bd:
                    bd = d
                    bv = v
            c += 1
            cand &= ~((1 << bv) | adj[bv])
        if c > best:
            best = c

    def rec(cand, cur):
        nonlocal best
        while True:
            if not cand:
                if cur > best:
                    best = cur
                return
            m = cand
            leaf = -1
            bv = -1
            bd = -1
            while m:
                l = m & -m
                v = l.bit_length() - 1
                m ^= l
                d = (adj[v] & cand).bit_count()
                if d <= 1:
                    leaf = v
                    break
                if d > bd:
                    bd = d
                    bv = v
            if leaf < 0:
                break
            cur += 1
            cand &= ~((1 << leaf) | adj[leaf])
        # Greedy clique-cover bound: an independent set takes at most one
        # vertex from each clique of the cover.
        q = cand
        cover = 0
        limit = best - cur
        while q:
            cover += 1
            if cover > limit:
                break
            m = q
            bv2 = -1
            bd2 = -1
            while m:
                l = m & -m
                v = l.bit_length() - 1
                m ^= l
                d = (adj[v] & q).bit_count()
                if d > bd2:
                    bd2 = d
                    bv2 = v
            clique_cand = q & adj[bv2]
            q &= ~(1 << bv2)
            while clique_cand:
                l = clique_cand & -clique_cand
                v = l.bit_length() - 1
                q &= ~l
                clique_cand &= adj[v]
        if cur + cover <= best:
            return
        rec(cand & ~((1 << bv) | adj[bv]), cur + 1)  # bv in the set
        rec(cand & ~(1 << bv), cur)                  # bv out

    rec(full, 0)
    return best


def mis_dense(n, adj):
    """Maximum independent set size = max clique of the complement."""
    full = (1 << n) - 1
    cadj = [full & ~adj[v] & ~(1 << v) for v in range(n)]
    order = sorted(range(n), key=lambda v: -cadj[v].bit_count())
    pos = [0] * n
    for i, v in enumerate(order):
        pos[v] = i
    ca = [0] * n
    for i, v in enumerate(order):
        m = cadj[v]
        r = 0
        while m:
            l = m & -m
            r |= 1 << pos[l.bit_length() - 1]
            m ^= l
        ca[i] = r
    best = 0
    for s in range(min(n, 8)):  # greedy clique lower bounds
        cand = full
        c = 0
        v = s
        while True:
            c += 1
            cand &= ca[v]
            if not cand:
                break
            bv = -1
            bd = -1
            m = cand
            while m:
                l = m & -m
                u = l.bit_length() - 1
                m ^= l
                d = (ca[u] & cand).bit_count()
                if d > bd:
                    bd = d
                    bv = u
            v = bv
        if c > best:
            best = c

    def expand(p, cur):
        nonlocal best
        verts = []
        colors = []
        color = 0
        q = p
        while q:  # greedy colouring of the complement candidates
            color += 1
            avail = q
            while avail:
                l = avail & -avail
                v = l.bit_length() - 1
                verts.append(v)
                colors.append(color)
                q &= ~l
                avail &= ~l
                avail &= ~ca[v]
        for i in range(len(verts) - 1, -1, -1):
            if cur + colors[i] <= best:
                return
            v = verts[i]
            np_ = p & ca[v]
            if np_:
                expand(np_, cur + 1)
            elif cur + 1 > best:
                best = cur + 1
            p &= ~(1 << v)

    expand(full, 0)
    return best


def cover_size(n, adj):
    remaining = 0
    for v in range(n):
        if adj[v]:
            remaining |= 1 << v
    total = 0
    while remaining:
        # flood one connected component
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            m = frontier
            while m:
                l = m & -m
                nxt |= adj[l.bit_length() - 1]
                m ^= l
            frontier = nxt & remaining & ~comp
            comp |= frontier
        remaining &= ~comp
        verts = []
        m = comp
        while m:
            l = m & -m
            verts.append(l.bit_length() - 1)
            m ^= l
        k = len(verts)
        if k == 1:
            continue
        pos = {v: i for i, v in enumerate(verts)}
        sub = [0] * k
        deg_sum = 0
        for i, v in enumerate(verts):
            r = 0
            m = adj[v] & comp
            while m:
                l = m & -m
                r |= 1 << pos[l.bit_length() - 1]
                m ^= l
            sub[i] = r
            deg_sum += r.bit_count()
        if deg_sum < 7 * k / 2:  # average degree below 3.5: sparse path
            total += k - mis_sparse(k, sub)
        else:
            total += k - mis_dense(k, sub)
    return total


def main():
    name = ''
    for f in os.listdir('/input'):
        if f.endswith('.in'):
            name = f
            break
    with open('/input/' + name, 'rb') as fh:
        data = list(map(int, fh.read().split()))
    out = []
    i = 1
    for _ in range(data[0] if data else 0):
        n, m = data[i], data[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u, v = data[i], data[i + 1]
            i += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(cover_size(n, adj)))
    os.makedirs('/output', exist_ok=True)
    with open('/output/' + name[:-3] + '.out', 'w') as fh:
        fh.write('\n'.join(out) + ('\n' if out else ''))


main()
