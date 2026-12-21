import os
import sys

_TABLE = bytes(49 if i == 35 else 48 for i in range(256))
_MASKS = {}


def _masks(h, w):
    key = (h, w)
    got = _MASKS.get(key)
    if got is not None:
        return got
    n = h * w
    all_bits = (1 << n) - 1
    if w == 1:
        repeat = all_bits
        first = last = first2 = last2 = all_bits
    else:
        repeat = all_bits // ((1 << w) - 1)
        first = repeat
        last = repeat << (w - 1)
        first2 = repeat | (repeat << 1)
        last2 = (repeat << (w - 2)) | last
    got = (all_bits, all_bits ^ first, all_bits ^ last,
           all_bits ^ first2, all_bits ^ last2)
    _MASKS[key] = got
    return got


def _solve_sparse(h, w, cells, s, e):
    pw = w + 4
    board = bytearray(b"#" * (pw * 2))
    for r in range(h):
        board += b"##"
        board += cells[r * w:(r + 1) * w]
        board += b"##"
    board += b"#" * (pw * 2)

    sr, sc = divmod(s, w)
    er, ec = divmod(e, w)
    start = (sr + 2) * pw + sc + 2
    target = (er + 2) * pw + ec + 2
    board[start] = 1
    board[target] = 2
    ff = [start]
    fb = [target]
    df = 0
    db = 0
    offs = (pw + 2, pw - 2, 2 * pw + 1, 2 * pw - 1,
            -pw - 2, -pw + 2, -2 * pw - 1, -2 * pw + 1)

    while ff and fb:
        if len(ff) <= len(fb):
            df += 1
            nxt = []
            append = nxt.append
            for p in ff:
                for o in offs:
                    q = p + o
                    v = board[q]
                    if v == 46 or v == 69:
                        board[q] = 1
                        append(q)
                    elif v == 2:
                        return df + db
            ff = nxt
        else:
            db += 1
            nxt = []
            append = nxt.append
            for p in fb:
                for o in offs:
                    q = p + o
                    v = board[q]
                    if v == 46 or v == 83:
                        board[q] = 2
                        append(q)
                    elif v == 1:
                        return df + db
            fb = nxt
    return -1


def _solve_board(h, w, cells):
    s = cells.index(83)
    e = cells.index(69)
    sr, sc = divmod(s, w)
    er, ec = divmod(e, w)
    dr = sr - er
    if dr < 0:
        dr = -dr
    dc = sc - ec
    if dc < 0:
        dc = -dc
    if (dr == 1 and dc == 2) or (dr == 2 and dc == 1):
        return 1

    n = h * w
    obstacles = cells.count(35)
    if obstacles == 0 and h >= 8 and w >= 8 and not (dr == 1 and dc == 1):
        a, b = (dr, dc) if dr < dc else (dc, dr)
        if a == 0 and b == 1:
            return 3
        if a == 2 and b == 2:
            return 4
        m = (b + 1) // 2
        m2 = (a + b + 2) // 3
        if m2 > m:
            m = m2
        return m + ((m - a - b) & 1)
    if obstacles and n >= 4000:
        for r, c in ((sr, sc), (er, ec)):
            for ddr, dcc in ((1, 2), (2, 1), (-1, 2), (-2, 1),
                             (1, -2), (2, -1), (-1, -2), (-2, -1)):
                nr = r + ddr
                nc = c + dcc
                if 0 <= nr < h and 0 <= nc < w and cells[nr * w + nc] != 35:
                    break
            else:
                return -1
        if sr != er:
            lo, hi = (sr, er) if sr < er else (er, sr)
            wall = b"#" * w
            pos = cells.find(wall)
            while pos != -1:
                r = pos // w
                if pos % w == 0 and lo < r and hi > r + 1 and \
                        cells[pos + w:pos + 2 * w] == wall:
                    return -1
                pos = cells.find(wall, pos + 1)
    if obstacles * 20 >= n * 13 or (
        obstacles * 2 >= n and h >= 20 and w >= 20 and n < 4000
    ):
        return _solve_sparse(h, w, cells, s, e)

    all_bits, not_first, not_last, not_first2, not_last2 = _masks(h, w)
    if 35 in cells:
        open_bits = all_bits ^ int(cells.translate(_TABLE), 2)
    else:
        open_bits = all_bits

    n = h * w
    ff = 1 << (n - 1 - s)
    fb = 1 << (n - 1 - e)
    vf = ff
    vb = fb
    unvisited = open_bits ^ ff ^ fb
    df = 0
    db = 0
    w2 = w + w
    wp2 = w + 2
    wm2 = w - 2
    w2p1 = w2 + 1
    w2m1 = w2 - 1

    while ff and fb:
        a = ff & not_last2
        b = ff & not_first2
        c = ff & not_last
        d = ff & not_first
        neigh = (
            (a << wp2) | (a >> wm2) | (b << wm2) | (b >> wp2)
            | (c << w2p1) | (c >> w2m1) | (d << w2m1) | (d >> w2p1)
        ) & open_bits
        df += 1
        if neigh & fb:
            return df + db
        if neigh & vb:
            return df + db - 1
        ff = neigh & unvisited
        unvisited ^= ff
        vf |= ff
        if not ff:
            break

        a = fb & not_last2
        b = fb & not_first2
        c = fb & not_last
        d = fb & not_first
        neigh = (
            (a << wp2) | (a >> wm2) | (b << wm2) | (b >> wp2)
            | (c << w2p1) | (c >> w2m1) | (d << w2m1) | (d >> w2p1)
        ) & open_bits
        db += 1
        if neigh & ff:
            return df + db
        if neigh & vf:
            return df + db - 1
        fb = neigh & unvisited
        unvisited ^= fb
        vb |= fb
        if (
            df == 32 and n >= 4000 and obstacles * 3 >= n
            and ff.bit_count() + fb.bit_count() <= 24
        ):
            return _solve_sparse(h, w, cells, s, e)

    return -1


def solve(data):
    if not data:
        return b""
    nl = data.find(10)
    t = int(data[:nl])
    pos = nl + 1
    out = []
    append = out.append
    for _ in range(t):
        while data[pos] == 10:
            pos += 1
        nl = data.find(10, pos)
        line = data[pos:nl].split()
        h = int(line[0])
        w = int(line[1])
        pos = nl + 1
        end = pos + h * (w + 1)
        cells = data[pos:end].replace(b"\n", b"")
        pos = end
        append(str(_solve_board(h, w, cells)))
    return ("\n".join(out) + "\n").encode()


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = os.listdir(input_dir)
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            with open(os.path.join(input_dir, name), "rb") as f:
                data = f.read()
            os.makedirs(output_dir, exist_ok=True)
            with open(os.path.join(output_dir, name[:-3] + ".out"), "wb") as f:
                f.write(solve(data))
            return
    sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
