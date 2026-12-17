import os


def solve_stream(raw: bytes) -> bytes:
    """Solve all R x C Lights Out boards in raw using Chebyshev-Bezout light-chasing over GF(2)."""
    if raw.startswith(b"\xef\xbb\xbf"):
        raw = raw[3:]
    tokens = raw.split()
    n_tok = len(tokens)
    if n_tok == 0:
        return b""

    _int = int
    _map = map
    _list = list
    _bin = bin
    _tuple = tuple
    _range = range

    # Path characteristic polynomials Q_c(s) = det(s*I + S_c) and
    # shifted Fibonacci polynomials F_r(s) = P_r(s + 1) over GF(2)[s].
    Q = [1, 2]
    q_app = Q.append
    for _ in _range(39):
        q_app((Q[-1] << 1) ^ Q[-2])

    F = [1, 3]
    f_app = F.append
    for _ in _range(39):
        f_app((F[-1] << 1) ^ F[-1] ^ F[-2])

    cache = {}
    cache_get = cache.get
    small_cache = {}
    small_get = small_cache.get
    twos = (2,) * 41

    idx = 0
    out = []
    app = out.append

    while idx < n_tok:
        R = _int(tokens[idx])
        C = _int(tokens[idx + 1])
        idx += 2
        if R > len(twos):
            twos = (2,) * R
        rows = _list(_map(_int, tokens[idx : idx + R], twos))
        idx += R

        hi = 1 << C
        mask = hi - 1

        # Lazily cache toggle-transition and binary-format tables for narrow widths (C <= 8).
        sm = None
        if C <= 8:
            sm = small_get(C)
            if sm is None:
                if C <= 5 or (C <= 7 and R >= 16) or R >= 24:
                    tc = _tuple((i ^ (i << 1) ^ (i >> 1)) & mask for i in _range(hi))
                    ft = _tuple(_bin(i | hi)[3:] for i in _range(hi))
                    sm = (tc, ft)
                    small_cache[C] = sm
                else:
                    small_cache[C] = False if C < 8 else True
            elif sm is False:
                tc = _tuple((i ^ (i << 1) ^ (i >> 1)) & mask for i in _range(hi))
                ft = _tuple(_bin(i | hi)[3:] for i in _range(hi))
                sm = (tc, ft)
                small_cache[C] = sm
            elif sm is True:
                small_cache[C] = False
                sm = None

        # Pass 1: chase board down with zero top row to obtain bottom residual p_R.
        p0 = 0
        p1 = 0
        if sm is not None:
            tc, ft = sm
            for br in rows:
                p0, p1 = p1, br ^ tc[p1] ^ p0
        else:
            for br in rows:
                p0, p1 = p1, br ^ p1 ^ ((p1 << 1) & mask) ^ (p1 >> 1) ^ p0

        if p1 == 0:
            u = 0
        else:
            key = (R, C)
            entry = cache_get(key)
            if entry is None:
                while len(Q) <= C:
                    q_app((Q[-1] << 1) ^ Q[-2])
                while len(F) <= R:
                    f_app((F[-1] << 1) ^ F[-1] ^ F[-2])

                # Extended Euclidean algorithm in GF(2)[s]: H(s)*F_R(s) == g(s) (mod Q_C(s)).
                r0 = Q[C]
                r1 = F[R]
                dr0 = C + 1
                dr1 = r1.bit_length()
                while dr1 >= dr0:
                    r1 ^= r0 << (dr1 - dr0)
                    dr1 = r1.bit_length()

                t0 = 0
                t1 = 1
                while dr1:
                    while dr0 >= dr1:
                        s = dr0 - dr1
                        r0 ^= r1 << s
                        t0 ^= t1 << s
                        dr0 = r0.bit_length()
                    r0, r1 = r1, r0
                    dr0, dr1 = dr1, dr0
                    t0, t1 = t1, t0

                d = dr0 - 1
                if d == 0:
                    entry = (0, t0, 0, 0)
                else:
                    # Reflection-free convolution polynomial G*(x) = x^d * g(x + x^-1) mod x^(C-d).
                    rm = (1 << (C - d)) - 1
                    gs = 0
                    term = 1 << d
                    gg = r0
                    while gg > 1:
                        if gg & 1:
                            gs ^= term
                        gg >>= 1
                        term = (term << 1) ^ (term >> 1)
                    gs ^= term
                    entry = (d, t0, gs & rm, rm)
                cache[key] = entry

            d, h, gs, rm = entry

            # Evaluate w = H(S_C) * p_R where S_C(v) = ((v << 1) & mask) ^ (v >> 1).
            w = 0
            v = p1
            while h > 1:
                if h & 1:
                    w ^= v
                h >>= 1
                v = ((v << 1) & mask) ^ (v >> 1)
            w ^= v

            if d == 0:
                u = w
            elif gs == 1:
                u = (w & rm) << d
            else:
                # Solve G*(x) * u_tilde(x) == w(x) (mod x^(C-d)) with u_0..u_{d-1} = 0.
                rem = w & rm
                ut = 0
                while rem:
                    lsb = rem & -rem
                    ut |= lsb
                    rem = (rem ^ (gs << (lsb.bit_length() - 1))) & rm
                u = ut << d

        # Pass 2: chase board with solved top row u and format each row.
        x0 = 0
        x1 = u
        rows.pop()
        if sm is not None:
            app(ft[x1])
            for br in rows:
                x0, x1 = x1, br ^ tc[x1] ^ x0
                app(ft[x1])
        else:
            app(_bin(x1 | hi)[3:])
            for br in rows:
                x0, x1 = x1, br ^ x1 ^ ((x1 << 1) & mask) ^ (x1 >> 1) ^ x0
                app(_bin(x1 | hi)[3:])

    app("")
    return "\n".join(out).encode("ascii")


def main() -> None:
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    in_name = None
    for name in os.listdir(in_dir):
        if name.endswith(".in"):
            in_name = name
            break
    if in_name is None:
        return

    o_bin = getattr(os, "O_BINARY", 0)
    in_path = f"{in_dir}/{in_name}"
    fd = os.open(in_path, os.O_RDONLY | o_bin)
    try:
        chunks = []
        while True:
            chunk = os.read(fd, 1 << 20)
            if not chunk:
                break
            chunks.append(chunk)
        raw = chunks[0] if len(chunks) == 1 else b"".join(chunks)
    finally:
        os.close(fd)

    data = solve_stream(raw)
    out_path = f"{out_dir}/{in_name[:-3]}.out"
    flags = os.O_WRONLY | os.O_CREAT | os.O_TRUNC | o_bin
    try:
        wfd = os.open(out_path, flags, 0o666)
    except FileNotFoundError:
        os.makedirs(out_dir, exist_ok=True)
        wfd = os.open(out_path, flags, 0o666)
    try:
        mv = memoryview(data)
        written = 0
        total = len(data)
        while written < total:
            written += os.write(wfd, mv[written:])
    finally:
        os.close(wfd)


if __name__ == "__main__":
    main()
