from os import listdir

# Byte tables indexed by domain mask: popcount, bits above the minimum
# (for a cell that must be greater), bits below the maximum (smaller).
POP = b'\x00\x01\x01\x02\x01\x02\x02\x03\x01\x02\x02\x03\x02\x03\x03\x04\x01\x02\x02\x03\x02\x03\x03\x04\x02\x03\x03\x04\x03\x04\x04\x05\x01\x02\x02\x03\x02\x03\x03\x04\x02\x03\x03\x04\x03\x04\x04\x05\x02\x03\x03\x04\x03\x04\x04\x05\x03\x04\x04\x05\x04\x05\x05\x06\x01\x02\x02\x03\x02\x03\x03\x04\x02\x03\x03\x04\x03\x04\x04\x05\x02\x03\x03\x04\x03\x04\x04\x05\x03\x04\x04\x05\x04\x05\x05\x06\x02\x03\x03\x04\x03\x04\x04\x05\x03\x04\x04\x05\x04\x05\x05\x06\x03\x04\x04\x05\x04\x05\x05\x06\x04\x05\x05\x06\x05\x06\x06\x07\x01\x02\x02\x03\x02\x03\x03\x04\x02\x03\x03\x04\x03\x04\x04\x05\x02\x03\x03\x04\x03\x04\x04\x05\x03\x04\x04\x05\x04\x05\x05\x06\x02\x03\x03\x04\x03\x04\x04\x05\x03\x04\x04\x05\x04\x05\x05\x06\x03\x04\x04\x05\x04\x05\x05\x06\x04\x05\x05\x06\x05\x06\x06\x07\x02\x03\x03\x04\x03\x04\x04\x05\x03\x04\x04\x05\x04\x05\x05\x06\x03\x04\x04\x05\x04\x05\x05\x06\x04\x05\x05\x06\x05\x06\x06\x07\x03\x04\x04\x05\x04\x05\x05\x06\x04\x05\x05\x06\x05\x06\x06\x07\x04\x05\x05\x06\x05\x06\x06\x07\x05\x06\x06\x07\x06\x07\x07\x08'
GTKEEP = bytes(255 & ~(((d & -d) << 1) - 1) if d else 0 for d in range(256))
LTKEEP = bytes((1 << (d.bit_length() - 1)) - 1 if d else 0 for d in range(256))

GEO = {}


def geo(n):
    g = GEO.get(n)
    if g is None:
        rows = [tuple(range(r * n, r * n + n)) for r in range(n)]
        cols = [tuple(range(c, n * n, n)) for c in range(n)]
        peers = [rows[r][:c] + rows[r][c + 1:] + cols[c][:r] + cols[c][r + 1:]
                 for r in range(n) for c in range(n)]
        ub = [(1 << r) | (1 << (n + c)) for r in range(n) for c in range(n)]
        g = GEO[n] = (peers, rows + cols, ub)
    return g


def solve(n, givens, a, pos, k):
    """givens: N*N ints; inequalities are k quadruples in a starting at pos,
    'r1 c1 r2 c2' meaning cell1 < cell2. Returns singleton domain masks."""
    m = n * n
    full = (1 << n) - 1
    peers, units, ub = geo(n)
    gt = [[] for _ in range(m)]   # gt[i]: cells that must be > i
    lt = [[] for _ in range(m)]   # lt[i]: cells that must be < i
    deg = [0] * m
    queue = []
    qapp = queue.append
    for _ in range(k):
        x = a[pos] * n + a[pos + 1]
        y = a[pos + 2] * n + a[pos + 3]
        pos += 4
        gt[x].append(y)
        lt[y].append(x)
        deg[x] += 1
        deg[y] += 1
        qapp(x)
        qapp(y)
    dom = [full] * m
    for i, g in enumerate(givens):
        if g:
            dom[i] = 1 << (g - 1)
            qapp(i)
    queue.reverse()

    def search(dom, queue, sing_done, dirty):
        qapp = queue.append
        while True:
            for i in queue:
                d = dom[i]
                if d & (d - 1) == 0 and not sing_done[i]:
                    sing_done[i] = 1
                    nd = ~d
                    for p in peers[i]:
                        pd = dom[p]
                        if pd & d:
                            npd = pd & nd
                            if not npd:
                                return None
                            dom[p] = npd
                            qapp(p)
                            dirty |= ub[p]
                gti = gt[i]
                if gti:
                    keep = GTKEEP[d] & full
                    for j in gti:
                        jd = dom[j]
                        njd = jd & keep
                        if njd != jd:
                            if not njd:
                                return None
                            dom[j] = njd
                            qapp(j)
                            dirty |= ub[j]
                lti = lt[i]
                if lti:
                    keep = LTKEEP[d]
                    for j in lti:
                        jd = dom[j]
                        njd = jd & keep
                        if njd != jd:
                            if not njd:
                                return None
                            dom[j] = njd
                            qapp(j)
                            dirty |= ub[j]
            queue.clear()
            if not dirty:
                break
            scan = dirty
            dirty = 0
            while scan:
                b = scan & -scan
                scan ^= b
                unit = units[b.bit_length() - 1]
                once = 0
                twice = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                if once != full:
                    return None
                hs = once & ~twice
                while hs:
                    bit = hs & -hs
                    hs ^= bit
                    for i in unit:
                        if dom[i] & bit:
                            if dom[i] != bit:
                                dom[i] = bit
                                qapp(i)
                                dirty |= ub[i]
                            break
            if not queue and not dirty:
                break
        # Branch on a minimum-domain cell; among 2-cells pick the one with
        # the most inequality neighbours.
        counts = bytes(dom).translate(POP)
        best = -1
        best_deg = -1
        start = 0
        while True:
            idx = counts.find(2, start)
            if idx < 0:
                break
            if deg[idx] > best_deg:
                best = idx
                best_deg = deg[idx]
            start = idx + 1
        if best < 0:
            for cnt in range(3, n + 1):
                best = counts.find(cnt)
                if best >= 0:
                    break
        if best < 0:
            return dom
        d = dom[best]
        if POP[d] == 2:
            b0 = d & -d
            b1 = d ^ b0
            c0 = c1 = 0
            for p in peers[best]:
                pd = dom[p]
                w = 2 if POP[pd] == 2 else 1
                if pd & b0:
                    c0 += w
                if pd & b1:
                    c1 += w
            for p in gt[best] + lt[best]:
                pd = dom[p]
                if pd & b0:
                    c0 += 1
                if pd & b1:
                    c1 += 1
            bits = (b1, b0) if c1 < c0 else (b0, b1)
        else:
            bits = []
            while d:
                bit = d & -d
                d ^= bit
                bits.append(bit)
            cnt = {bit: 0 for bit in bits}
            for p in peers[best]:
                pd = dom[p]
                for bit in bits:
                    if pd & bit:
                        cnt[bit] += 1
            bits.sort(key=lambda bit: cnt[bit])
        for bit in bits:
            nd = dom[:]
            nd[best] = bit
            res = search(nd, [best], bytearray(sing_done), ub[best])
            if res is not None:
                return res
        return None

    return search(dom, queue, bytearray(m), (1 << (2 * n)) - 1)



def main():
    try:
        name = listdir('/input')[0]
        with open('/input/' + name, 'rb') as f:
            data = f.read()
        out_path = '/output/' + (name[:-3] if name.endswith('.in') else name) + '.out'
    except Exception:
        import sys
        data = sys.stdin.buffer.read()
        out_path = None
    a = list(map(int, data.split()))
    pos = 1
    lines = []
    append = lines.append
    for _ in range(a[0]):
        n = a[pos]
        k = a[pos + 1]
        pos += 2
        m = n * n
        dom = solve(n, a[pos:pos + m], a, pos + m, k)
        pos += m + 4 * k
        for r in range(n):
            base = r * n
            append(' '.join(str(dom[base + c].bit_length()) for c in range(n)))
    text = '\n'.join(lines) + '\n'
    if out_path is None:
        import sys
        sys.stdout.write(text)
    else:
        with open(out_path, 'w') as f:
            f.write(text)


main()
