import os
import sys


def _bipartite_alpha(adj, mask):
    """Alpha of a bipartite induced subgraph via Koenig, else None."""
    color0 = 0
    color1 = 0
    rest = mask
    while rest:
        seed = rest & -rest
        color0 |= seed
        frontier = seed
        cur = 0
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            nxt &= mask
            if cur == 0:
                if nxt & color0:
                    return None
                nxt &= ~color1
                color1 |= nxt
            else:
                if nxt & color1:
                    return None
                nxt &= ~color0
                color0 |= nxt
            frontier = nxt
            cur ^= 1
        rest = mask & ~color0 & ~color1
    # Maximum matching (Kuhn) from the color0 side.
    match_r = [-1] * len(adj)

    def augment(u, seen):
        nb = adj[u] & mask
        while nb:
            b = nb & -nb
            y = b.bit_length() - 1
            nb ^= b
            if seen[y]:
                continue
            seen[y] = 1
            if match_r[y] < 0 or augment(match_r[y], seen):
                match_r[y] = u
                return True
        return False

    matching = 0
    rest = color0
    while rest:
        b = rest & -rest
        rest ^= b
        if augment(b.bit_length() - 1, bytearray(len(adj))):
            matching += 1
    return mask.bit_count() - matching


def _mis_branch(adj, mask):
    """Exact alpha by branching on a max-degree vertex, with leaf
    reductions and memoisation.  Best on sparse graphs."""
    memo = {}

    def solve(mask):
        if not mask:
            return 0
        hit = memo.get(mask)
        if hit is not None:
            return hit
        orig = mask
        taken = 0
        while True:
            rest = mask
            progressed = False
            best_v = -1
            best_deg = -1
            while rest:
                b = rest & -rest
                v = b.bit_length() - 1
                rest ^= b
                nb = adj[v] & mask
                if not nb or not nb & (nb - 1):
                    # Isolated vertex or leaf: some maximum independent
                    # set contains it (dropping its neighbour, if any).
                    taken += 1
                    mask &= ~(b | nb)
                    progressed = True
                    rest &= mask
                else:
                    deg = nb.bit_count()
                    if deg > best_deg:
                        best_deg = deg
                        best_v = v
            if not progressed:
                break
            if not mask:
                memo[orig] = taken
                return taken
        bit = 1 << best_v
        include = 1 + solve(mask & ~(adj[best_v] | bit))
        exclude = solve(mask ^ bit)
        ans = taken + (include if include >= exclude else exclude)
        memo[orig] = ans
        return ans

    return solve(mask)


def _bbmc(adj, mask):
    """Exact alpha as a maximum clique in the complement graph:
    bit-parallel greedy colouring bound (BBMC), seeded with a greedy
    independent set.  Best on denser graphs."""
    comp = [mask ^ adj[v] ^ (1 << v) if mask >> v & 1 else 0
            for v in range(len(adj))]
    # Greedy independent sets (minimum degree first, both scan orders)
    # as the incumbent bound.
    best = 0
    for reverse in (False, True):
        rest = mask
        cnt = 0
        while rest:
            best_v = -1
            best_deg = 99
            r = rest
            while r:
                if reverse:
                    v = r.bit_length() - 1
                    b = 1 << v
                else:
                    b = r & -r
                    v = b.bit_length() - 1
                r ^= b
                deg = (adj[v] & rest).bit_count()
                if deg < best_deg:
                    best_deg = deg
                    best_v = v
            cnt += 1
            rest &= ~(adj[best_v] | (1 << best_v))
        if cnt > best:
            best = cnt

    def expand(p, depth, best):
        order = []
        bounds = []
        append_o = order.append
        append_b = bounds.append
        color = 0
        uncolored = p
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                append_o(v)
                append_b(color)
                uncolored ^= b
                avail ^= b
                avail &= ~comp[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + bounds[i] <= best:
                return best
            v = order[i]
            new_p = p & comp[v]
            if new_p:
                best = expand(new_p, depth + 1, best)
            elif depth + 1 > best:
                best = depth + 1
            p ^= 1 << v
        return best

    return expand(mask, 0, best)


def alpha(adj):
    """Exact maximum independent set size."""
    n = len(adj)
    stack = [(1 << n) - 1]
    total = 0
    while stack:
        mask = stack.pop()
        # Split into connected components; push back all but the first.
        seed = mask & -mask
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & mask & ~comp
            comp |= frontier
        if comp != mask:
            stack.append(mask ^ comp)
        # Peel isolated vertices and leaves into the independent set.
        while True:
            rest = comp
            progressed = False
            while rest:
                b = rest & -rest
                v = b.bit_length() - 1
                rest ^= b
                nb = adj[v] & comp
                if not nb or not nb & (nb - 1):
                    total += 1
                    comp &= ~(b | nb)
                    progressed = True
                    rest &= comp
            if not progressed or not comp:
                break
        if not comp:
            continue
        # Peeling may have disconnected the core; re-split if so.
        seed = comp & -comp
        part = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & comp & ~part
            part |= frontier
        if part != comp:
            stack.append(comp)
            continue
        size = comp.bit_count()
        deg_sum = 0
        rest = comp
        while rest:
            b = rest & -rest
            deg_sum += (adj[b.bit_length() - 1] & comp).bit_count()
            rest ^= b
        avg_deg = deg_sum / size
        if avg_deg <= 6.5:
            bip = _bipartite_alpha(adj, comp)
            if bip is not None:
                total += bip
                continue
        if avg_deg <= 3.5:
            total += _mis_branch(adj, comp)
        else:
            total += _bbmc(adj, comp)
    return total


def solve_batch(data):
    nums = iter(map(int, data.split()))
    try:
        t = next(nums)
    except StopIteration:
        return []
    out = []
    for _ in range(t):
        n = next(nums)
        m = next(nums)
        adj = [0] * n
        for _ in range(m):
            u = next(nums)
            v = next(nums)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(n - alpha(adj)))
    return out


def main():
    try:
        names = [x for x in os.listdir("/input") if x.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        answers = solve_batch(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as f:
            f.write("\n".join(answers) + "\n")
    else:
        answers = solve_batch(sys.stdin.buffer.read())
        sys.stdout.write("\n".join(answers) + ("\n" if answers else ""))


if __name__ == "__main__":
    main()
