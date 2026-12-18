import os
import sys

# '#' -> 1 (wall), everything else ('.', 'S', 'E') -> 0 (open)
_TABLE = bytes(1 if i == 35 else 0 for i in range(256))


def _astar(st0, W, S, E, sr, sc, er, ec, h0, cap, flimit):
    """Bucket A* (Dial): f = g + h only ever takes values h0, h0+2, h0+4, ...
    because a step changes g by +1 and h by +-1, so two stacks (current f
    bucket and next f+2 bucket) are a complete priority queue.  LIFO inside
    a bucket dives depth-first toward E.  State codes: 0 unseen, 1 wall,
    2 closed, 3+(k&1) in current bucket, 4-(k&1) in next bucket, where
    k = (f - h0) // 2.  A cell first pushed into the next bucket may later
    be improved into the current bucket (its stale next-bucket entry is
    skipped via the closed mark); pushes into a bucket no better than the
    one it already sits in are suppressed, which is sound because h is
    fixed per cell, so bucket order is g order.
    Returns the distance, -1 for no path, -2 if f grew past flimit with
    many expansions (winding path: bidirectional BFS is better), or -3 if
    the expansion cap was hit (probably no path / enclosed E)."""
    st = bytearray(st0)
    cur = [S]
    nxt = []
    st[S] = 3
    k = 0
    exp = 0
    ec1 = ec + 1
    up_thr = (er + 2) * W    # p >= up_thr  <=>  row > er  (up is toward)
    down_thr = (er + 1) * W  # p < down_thr <=>  row < er  (down is toward)
    while cur or nxt:
        if not cur:
            cur, nxt = nxt, cur
            k += 1
            if exp > 6000 and h0 + 2 * k > flimit:
                return -2
        cpop = cur.pop
        capp = cur.append
        napp = nxt.append
        incur = 3 + (k & 1)
        innext = 4 - (k & 1)
        while cur:
            p = cpop()
            if st[p] == 2:
                continue
            st[p] = 2
            if p == E:
                return h0 + 2 * k
            exp += 1
            if exp > cap:
                return -3
            c = p % W
            q = p - 1
            v = st[q]
            if c > ec1:
                if v == 0 or v == innext:
                    st[q] = incur
                    capp(q)
            elif v == 0:
                st[q] = innext
                napp(q)
            q = p + 1
            v = st[q]
            if c < ec1:
                if v == 0 or v == innext:
                    st[q] = incur
                    capp(q)
            elif v == 0:
                st[q] = innext
                napp(q)
            q = p - W
            v = st[q]
            if p >= up_thr:
                if v == 0 or v == innext:
                    st[q] = incur
                    capp(q)
            elif v == 0:
                st[q] = innext
                napp(q)
            q = p + W
            v = st[q]
            if p < down_thr:
                if v == 0 or v == innext:
                    st[q] = incur
                    capp(q)
            elif v == 0:
                st[q] = innext
                napp(q)
    return -1


def _bibfs_alt(st0, W, S, E):
    """Bidirectional BFS, strictly alternating levels.  The first meeting
    neighbour found while expanding a level is at a known total distance:
    the frontier cell itself is not visited by the other side, so the
    meeting cell's other-side distance is exactly the other side's current
    level.  List state (0 open, 1 wall, 2 from S, 3 from E) indexes faster
    than bytearray in this loop."""
    st = list(st0)
    st[S] = 2
    st[E] = 3
    fa = [S]
    fb = [E]
    da = db = 0
    while fa and fb:
        da += 1
        nf = []
        ap = nf.append
        for p in fa:
            q = p - 1
            v = st[q]
            if v == 0:
                st[q] = 2
                ap(q)
            elif v == 3:
                return da + db
            q = p + 1
            v = st[q]
            if v == 0:
                st[q] = 2
                ap(q)
            elif v == 3:
                return da + db
            q = p - W
            v = st[q]
            if v == 0:
                st[q] = 2
                ap(q)
            elif v == 3:
                return da + db
            q = p + W
            v = st[q]
            if v == 0:
                st[q] = 2
                ap(q)
            elif v == 3:
                return da + db
        fa = nf
        if not fa:
            break
        db += 1
        nf = []
        ap = nf.append
        for p in fb:
            q = p - 1
            v = st[q]
            if v == 0:
                st[q] = 3
                ap(q)
            elif v == 2:
                return da + db
            q = p + 1
            v = st[q]
            if v == 0:
                st[q] = 3
                ap(q)
            elif v == 2:
                return da + db
            q = p - W
            v = st[q]
            if v == 0:
                st[q] = 3
                ap(q)
            elif v == 2:
                return da + db
            q = p + W
            v = st[q]
            if v == 0:
                st[q] = 3
                ap(q)
            elif v == 2:
                return da + db
        fb = nf
    return -1


def _bibfs_small(st0, W, S, E):
    """Bidirectional BFS expanding the smaller frontier.  Distance is
    encoded in the state list itself (from S: d+2, from E: -(d+1), wall 1,
    open 0), so a meeting neighbour's exact total is known; the minimum
    over the whole level expansion is optimal (any shorter path would
    have produced a meeting candidate no larger in this same level).
    Wins when one component is small or dies early (enclosed E, wall line
    splitting the grid, perfect mazes with lopsided frontiers)."""
    st = list(st0)
    st[S] = 2
    st[E] = -1
    fa = [S]
    fb = [E]
    da = db = 0
    while fa and fb:
        if len(fa) <= len(fb):
            da += 1
            code = da + 2
            nf = []
            ap = nf.append
            best = 0
            for p in fa:
                q = p - 1
                v = st[q]
                if v == 0:
                    st[q] = code
                    ap(q)
                elif v < 0:
                    t = da - v - 1
                    if not best or t < best:
                        best = t
                q = p + 1
                v = st[q]
                if v == 0:
                    st[q] = code
                    ap(q)
                elif v < 0:
                    t = da - v - 1
                    if not best or t < best:
                        best = t
                q = p - W
                v = st[q]
                if v == 0:
                    st[q] = code
                    ap(q)
                elif v < 0:
                    t = da - v - 1
                    if not best or t < best:
                        best = t
                q = p + W
                v = st[q]
                if v == 0:
                    st[q] = code
                    ap(q)
                elif v < 0:
                    t = da - v - 1
                    if not best or t < best:
                        best = t
            if best:
                return best
            fa = nf
        else:
            db += 1
            code = -db - 1
            nf = []
            ap = nf.append
            best = 0
            for p in fb:
                q = p - 1
                v = st[q]
                if v == 0:
                    st[q] = code
                    ap(q)
                elif v > 1:
                    t = db + v - 2
                    if not best or t < best:
                        best = t
                q = p + 1
                v = st[q]
                if v == 0:
                    st[q] = code
                    ap(q)
                elif v > 1:
                    t = db + v - 2
                    if not best or t < best:
                        best = t
                q = p - W
                v = st[q]
                if v == 0:
                    st[q] = code
                    ap(q)
                elif v > 1:
                    t = db + v - 2
                    if not best or t < best:
                        best = t
                q = p + W
                v = st[q]
                if v == 0:
                    st[q] = code
                    ap(q)
                elif v > 1:
                    t = db + v - 2
                    if not best or t < best:
                        best = t
            if best:
                return best
            fb = nf
    return -1


def _lattice(data, R, C):
    """True for corridor-lattice mazes (perfect / looped): one of the four
    row/column parity classes is (nearly) all walls -- the pillars where
    wall lines cross -- while scattered random walls put about the overall
    density in every class.  Sampled over up to 32 rows."""
    counts = [0, 0, 0, 0]
    totals = [0, 0, 0, 0]
    rstep = R // 32
    if rstep < 1:
        rstep = 1
    for r in range(0, R, rstep):
        row = data[r * C:(r + 1) * C]
        base = (r & 1) * 2
        seg = row[0::2]
        counts[base] += seg.count(b"#")
        totals[base] += len(seg)
        seg = row[1::2]
        counts[base + 1] += seg.count(b"#")
        totals[base + 1] += len(seg)
    for i in range(4):
        if totals[i] and counts[i] > 0.60 * totals[i]:
            return True
    return False


def _solve(chunk):
    nl = chunk.find(b"\n")
    if nl < 0:
        R = 1
        C = len(chunk)
        data = chunk
    else:
        C = nl
        R = (len(chunk) + 1) // (C + 1)
        data = chunk.replace(b"\n", b"")
    s = data.find(83)
    e = data.find(69)
    sr, sc = divmod(s, C)
    er, ec = divmod(e, C)
    h0 = abs(sr - er) + abs(sc - ec)
    if h0 == 1:
        return 1
    if data.find(b"#") < 0:
        return h0
    if R == 1 or C == 1:
        lo, hi = (s, e) if s < e else (e, s)
        return -1 if data.find(b"#", lo, hi) >= 0 else h0
    # Padded grid: a wall border (stride W = C+2) makes neighbour checks
    # branch-free and wrap-proof; the border cells are never open.
    W = C + 2
    tr = data.translate(_TABLE)
    st = bytearray(b"\x01") * ((R + 2) * W)
    o = W + 1
    i = 0
    for _ in range(R):
        st[o:o + C] = tr[i:i + C]
        o += W
        i += C
    S = (sr + 1) * W + sc + 1
    E = (er + 1) * W + ec + 1
    cells = R * C
    # Wall density from a strided sample (bytes.count over the whole grid
    # is oddly slow; the odd, non-multiple-of-5 stride avoids aliasing
    # with period-2 / period-5 wall patterns).
    step = cells // 4096
    if step < 1:
        step = 1
    else:
        if step % 2 == 0:
            step += 1
        if step % 5 == 0:
            step += 2
    sample = data[::step]
    density = sample.count(b"#") / len(sample)
    if density > 0.42:
        if density >= 0.48:
            return _bibfs_small(st, W, S, E)
        return _bibfs_alt(st, W, S, E)
    if density > 0.315 and not _lattice(data, R, C):
        # Scattered walls this dense: A* expansions explode toward the
        # whole grid; bidirectional BFS is cheaper.  (Looped corridor
        # mazes at the same density still favour A*, hence the check.)
        return _bibfs_alt(st, W, S, E)
    if density < 0.05:
        cap = cells // 10
        if cap < 8000:
            cap = 8000
        elif cap > 40000:
            cap = 40000
    else:
        cap = cells // 4
        if cap < 12000:
            cap = 12000
        elif cap > 70000:
            cap = 70000
    if (R > 3 * C or C > 3 * R) and cap > 28000:
        # Elongated grids: A* either dives straight through (expansions
        # ~h0) or gets trapped exploring most of the grid; cap it early.
        cap = 28000
    flimit = h0 + (h0 // 2 if h0 > 1600 else 800)
    ans = _astar(st, W, S, E, sr, sc, er, ec, h0, cap, flimit)
    if ans == -2:
        return _bibfs_alt(st, W, S, E)
    if ans == -3:
        if density > 0.28:
            return _bibfs_alt(st, W, S, E)
        return _bibfs_small(st, W, S, E)
    return ans


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    try:
        with os.scandir(in_dir) as it:
            for entry in it:
                if entry.is_file():
                    name = entry.name
                    break
    except OSError:
        name = None
    if name is None:
        data = sys.stdin.buffer.read()
        out_path = None
    else:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        base = name[:-3] if name.endswith(".in") else name
        out_path = os.path.join(out_dir, base + ".out")
    if data.endswith(b"\n"):
        data = data[:-1]
    answers = [_solve(chunk) for chunk in data.split(b"\n\n")]
    out = ("\n".join(map(str, answers)) + "\n").encode()
    if out_path is None:
        sys.stdout.buffer.write(out)
    else:
        os.makedirs(out_dir, exist_ok=True)
        with open(out_path, "wb") as fh:
            fh.write(out)
        if os.path.getsize(out_path) != len(out):
            with open(out_path, "wb") as fh:
                fh.write(out)


if __name__ == "__main__":
    main()
