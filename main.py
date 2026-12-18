import os
from math import gcd, isqrt, log2, prod


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 4759123141:
        bases = (2, 7, 61)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


PM1_E1 = None
PM1_R5 = None
PM1_R20 = None
PRIMES = []


def brent_run(state, n, r_cap):
    """Run Brent phases while r <= r_cap. state=[y,c,r]; return factor or None."""
    y, c, r = state
    while r <= r_cap:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        g = 1
        q = 1
        ys = y
        while k < r and g == 1:
            ys = y
            lim = r - k
            if lim > 128:
                lim = 128
            done = 0
            while done < lim:
                qq = 1
                step = lim - done
                if step > 16:
                    step = 16
                for _ in range(step):
                    y = (y * y + c) % n
                    qq *= y - x
                q = q * qq % n
                done += step
            g = gcd(q, n)
            k += lim
        if g > 1:
            if g != n:
                state[0], state[1], state[2] = y, c, r
                return g
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(ys - x, n)
            if g != n:
                state[0], state[1], state[2] = y, c, r
                return g
            # Both factors collided in one batch: restart with a new curve.
            c += 1
            y = ((n >> 32) ^ n) % 100000 + 2
            r = 1
            continue
        r <<= 1
    state[0], state[1], state[2] = y, c, r
    return None


def brent(n):
    state = [((n >> 32) ^ n) % 100000 + 2, ((n >> 16) ^ n) % 997 + 1, 1]
    return brent_run(state, n, 1 << 62)


def split_hard(m):
    """Factor a composite m (no prime factor <= 5000, not a square/cube).

    Interleaves capped Brent phases with Pollard p-1 stages of growing
    bound: Brent progress is resumed, never repeated, and each p-1 stage
    is only paid for numbers Brent has already shown to be hard.
    """
    # Fermat: catches close factor pairs (and near-squares) almost free.
    a = isqrt(m)
    if a * a < m:
        a += 1
    for _ in range(32):
        b2 = a * a - m
        b = isqrt(b2)
        if b * b == b2 and a > b:
            return a - b
        a += 1
    if m.bit_length() < 40:
        return brent(m)
    state = [((m >> 32) ^ m) % 100000 + 2, ((m >> 16) ^ m) % 997 + 1, 1]
    d = brent_run(state, m, 512)
    if d:
        return d
    # Pollard p-1, bound 1000.
    acc = pow(2, PM1_E1, m)
    g = gcd(acc - 1, m)
    if 1 < g < m:
        return g
    d = brent_run(state, m, 4096 if m.bit_length() < 58 else 2048)
    if d:
        return d
    if g != m:
        # Extend p-1 to bound 5000.
        acc = pow(acc, PM1_R5, m)
        g = gcd(acc - 1, m)
        if 1 < g < m:
            return g
    d = qs_factor(m, PRIMES)
    if d:
        return d
    d = brent_run(state, m, 16384)
    if d:
        return d
    if g != m and PM1_R20 is not None:
        # Extend p-1 to bound 20000.
        acc = pow(acc, PM1_R20, m)
        g = gcd(acc - 1, m)
        if 1 < g < m:
            return g
    return brent_run(state, m, 1 << 62)


_QS_TABLES = {}


def _tonelli(n, p):
    if p == 2:
        return n & 1
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q = p - 1
    ss = 0
    while q % 2 == 0:
        q //= 2
        ss += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = ss
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1
        t2 = t * t % p
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = b * b % p
        t = t * c % p
        r = r * b % p
    return r


def qs_factor(n, primes):
    """Single-polynomial quadratic sieve; return a factor or None.

    The sieve itself runs in C through bytearray slice translation;
    relations are smooth values of x^2 - n over a factor base of primes
    for which n is a quadratic residue.
    """
    bits = n.bit_length()
    if bits >= 58:
        bound, half = 1700, 80000
    elif bits >= 52:
        bound, half = 1300, 60000
    elif bits >= 46:
        bound, half = 1100, 45000
    else:
        bound, half = 900, 35000
    fb = []
    for p in primes:
        if p > bound:
            break
        if p == 2 or pow(n, (p - 1) // 2, p) == 1:
            fb.append(p)
    sq = isqrt(n)
    size = 2 * half + 1
    sieve = bytearray(size)
    for p in fb:
        r = _tonelli(n % p, p)
        add = int(round(4 * log2(p)))
        table = _QS_TABLES.get(add)
        if table is None:
            table = bytes(min(255, i + add) for i in range(256))
            _QS_TABLES[add] = table
        roots = (r,) if r == 0 or 2 * r == p else (r, p - r)
        for root in roots:
            start = (root - sq + half) % p
            sieve[start::p] = sieve[start::p].translate(table)
    thresh = int(4 * log2(2 * sq * half + 1) - 4 * log2(bound))
    if thresh < 0:
        thresh = 0
    mask = bytes(sieve).translate(bytes(1 if i > thresh else 0 for i in range(256)))
    # Chunk primorials let one C gcd skip 16 factor-base primes at a time
    # when extracting relations.
    chunks = []
    for ci in range(0, len(fb), 16):
        part = fb[ci : ci + 16]
        chunks.append((ci, part, prod(part)))
    relations = []
    need = len(fb) + 30
    pos = mask.find(1)
    while pos >= 0:
        x = sq + pos - half
        q = x * x - n
        if q == 0:
            continue
        sign = 0
        if q < 0:
            sign = 1
            q = -q
        exps = {}
        qq = q
        for ci, part, chunk_prod in chunks:
            if qq == 1:
                break
            if gcd(qq, chunk_prod) > 1:
                for off, p in enumerate(part):
                    if qq % p == 0:
                        e = 0
                        while qq % p == 0:
                            qq //= p
                            e += 1
                        exps[ci + off] = e
        if qq == 1:
            relations.append((x, exps, sign))
            if len(relations) >= need:
                break
        pos = mask.find(1, pos + 1)
    if len(relations) <= len(fb) + 1:
        return None
    pivots = {}
    for ri, (x, exps, sign) in enumerate(relations):
        row = 0
        for idx, e in exps.items():
            if e & 1:
                row |= 1 << idx
        if sign:
            row |= 1 << len(fb)
        combo = 1 << ri
        while row:
            piv = row.bit_length() - 1
            hit = pivots.get(piv)
            if hit is None:
                pivots[piv] = (row, combo)
                break
            row ^= hit[0]
            combo ^= hit[1]
        else:
            # Dependency among relations: X^2 == Y^2 (mod n).
            xx = 1
            exp_tot = {}
            cc = combo
            ri2 = 0
            while cc:
                if cc & 1:
                    rx, rexps, _rsign = relations[ri2]
                    xx = xx * rx % n
                    for idx, e in rexps.items():
                        exp_tot[idx] = exp_tot.get(idx, 0) + e
                cc >>= 1
                ri2 += 1
            yy = 1
            for idx, e in exp_tot.items():
                yy = yy * pow(fb[idx], e // 2, n) % n
            g = gcd(xx - yy, n)
            if 1 < g < n:
                return g
            g = gcd(xx + yy, n)
            if 1 < g < n:
                return g
    return None



def factor_rest(m, out):
    stack = [m]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        s = isqrt(m)
        if s * s == m:
            stack.append(s)
            stack.append(s)
            continue
        if is_prime(m):
            out.append(m)
            continue
        c = round(m ** (1.0 / 3.0))
        if c > 1:
            for cc in (c - 1, c, c + 1):
                if cc > 1 and cc * cc * cc == m:
                    stack.append(cc)
                    stack.append(cc)
                    stack.append(cc)
                    break
            else:
                d = split_hard(m)
                stack.append(d)
                stack.append(m // d)
        else:
            d = split_hard(m)
            stack.append(d)
            stack.append(m // d)


def primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit + 1) if sieve[i]]


def solve(xs):
    global PM1_E1, PM1_R5, PM1_R20, PRIMES
    primes = primes_upto(20000)
    PRIMES = primes
    primorial = prod([p for p in primes if p <= 5000])
    # lcm(1..1000), then ratios extending the bound to 5000 and 20000.
    e1 = []
    r5 = []
    r20 = []
    for p in primes:
        pe = p
        while pe * p <= 1000:
            pe *= p
        if p <= 1000:
            e1.append(pe)
        pe5 = p
        while pe5 * p <= 5000:
            pe5 *= p
        if pe5 > pe:
            r5.append(pe5 // pe)
        pe20 = p
        while pe20 * p <= 20000:
            pe20 *= p
        if pe20 > pe5:
            r20.append(pe20 // pe5)
    PM1_E1 = prod(e1)
    PM1_R5 = prod(r5)
    PM1_R20 = prod(r20)
    # One batch gcd: G holds every prime <= 5000 dividing at least one input.
    batch = gcd(prod(xs), primorial) if xs else 1
    cache = {}
    lines = []
    for x0 in xs:
        hit = cache.get(x0)
        if hit is not None:
            lines.append(hit)
            continue
        x = x0
        out = []
        g = gcd(x, batch)
        if g > 1:
            # Factor g (all its prime factors are <= 5000), then divide
            # each such prime out of x with full multiplicity.
            gg = g
            for p in primes:
                if p * p > gg:
                    break
                if gg % p == 0:
                    while gg % p == 0:
                        gg //= p
                    while x % p == 0:
                        x //= p
                        out.append(p)
            if gg > 1:
                p = gg
                while x % p == 0:
                    x //= p
                    out.append(p)
        if x > 1:
            factor_rest(x, out)
        out.sort()
        line = " ".join(map(str, out))
        cache[x0] = line
        lines.append(line)
    return lines


def main():
    os.environ.setdefault("MAKEFUN_INPUT_DIR", "/input")
    os.environ.setdefault("MAKEFUN_OUTPUT_DIR", "/output")
    in_dir = os.environ["MAKEFUN_INPUT_DIR"]
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    xs = nums[1 : 1 + nums[0]] if nums else []
    lines = solve(xs)
    out_name = os.path.basename(name)[:-3] + ".out"
    with open(os.path.join(os.environ["MAKEFUN_OUTPUT_DIR"], out_name), "w") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")


if __name__ == "__main__":
    main()
