"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Pipeline (all numbers are processed together, duplicates once):
  1. Strip prime factors below 1000 with a single gcd against the primorial
     (one C-level gcd instead of 168 Python trial divisions); the gcd itself
     is then factored to learn which small primes divide the number.
  2. Perfect squares (math.isqrt) and cubes (float cube root, verified
     exactly) are reduced to their roots, so prime squares/cubes never reach
     Pollard's rho.
  3. Deterministic Miller-Rabin: first-prime bases below their published
     strong-pseudoprime bounds, Sinclair's seven bases below 2^64 above them.
  4. Remaining composites are split by Pollard's rho with Brent's cycle
     search, several numbers packed into one modulus N = product of the
     group (CRT packing): one big-int step advances every member at once,
     members drop out of N as their factor is found.  The inner loops are
     unrolled and the batch-gcd accumulator is reduced mod N only every
     four steps.  A polynomial that closes a cycle without a factor is
     detected by backtracking the batch and retried with another constant.
"""

from math import gcd, isqrt
from os import environ, listdir

_SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149,
    151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229,
    233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
    317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409,
    419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499,
    503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
    607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691,
    701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809,
    811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907,
    911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)
# Product of the primes below 1000.
_PRIMORIAL = 0xbe0f0c31d0243c3e18b15e7eb8fd4a97f3ae4a5a61753efe596658ed204dbc89152cce4f6d45ff31e75e47af0d9ee0769cc2359ed51b3d07670fa3841bfb1ab25c81a32286bc76a00d1099cda6579441ac501c02fc26f0af5f8cc3be08a0bf94463ca1907448cce8674a9e295c0ae0e69e87c82733ac3152cbb92ef1bcbd031323b19855bf71377f659746fb77fab5061f6f26bf8cac3eb81bfac313af73f48414820594f2bbfa1772ed42696


def _is_prime(m):
    """Deterministic Miller-Rabin for m < 2^62 with no prime factor < 1000
    and m >= 10^6 (smaller leftovers are prime by the factor bound)."""
    if m < 3215031751:
        bases = (2, 3, 5, 7) if m >= 25326001 else (2, 3, 5)
    elif m < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif m < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif m < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        # Sinclair's set, deterministic below 2^64.
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = m - 1
    r = (d & -d).bit_length() - 1
    d >>= r
    for a in bases:
        if a >= m:
            a %= m
            if a == 0:
                continue
        x = pow(a, d, m)
        if x == 1 or x == m - 1:
            continue
        for _ in range(r - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


def _backtrack(n, x, ys, steps, c):
    """Replay one batch for a single n whose full value divided the batch
    product: return a proper factor if the batch contains one, else None
    (the cycle closed mod n without revealing a factor)."""
    x %= n
    y = ys % n
    for _ in range(steps):
        y = (y * y + c) % n
        d = gcd(x - y, n)
        if 1 < d < n:
            return d
        if d == n:
            return None
    return None


def _split_group(values, c):
    """Pollard-Brent on several composites at once, packed modulo their
    product.  Returns {value: proper factor or None}."""
    remaining = list(values)
    found = {}
    modulus = 1
    for n in remaining:
        modulus *= n
    y = 2
    q = 1
    r = 1
    while remaining:
        x = y
        # Advance phase: r steps, no comparisons.
        i = r
        while i >= 4:
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            y = (y * y + c) % modulus
            i -= 4
        while i:
            y = (y * y + c) % modulus
            i -= 1
        # Compare phase: r steps against the anchor x, batch gcd every 128.
        k = 0
        while k < r and remaining:
            ys = y
            m = r - k
            if m > 128:
                m = 128
            i = 0
            while i + 4 <= m:
                y = (y * y + c) % modulus
                q *= x - y
                y = (y * y + c) % modulus
                q *= x - y
                y = (y * y + c) % modulus
                q *= x - y
                y = (y * y + c) % modulus
                q *= x - y
                q %= modulus
                i += 4
            while i < m:
                y = (y * y + c) % modulus
                q *= x - y
                i += 1
            if i & 3:
                q %= modulus
            k += m
            g = gcd(q, modulus)
            if g > 1:
                still = []
                for n in remaining:
                    gn = gcd(g, n)
                    if gn == 1:
                        still.append(n)
                    elif gn == n:
                        found[n] = _backtrack(n, x, ys, m, c)
                    else:
                        found[n] = gn
                remaining = still
                q = 1
                if remaining:
                    modulus = 1
                    for n in remaining:
                        modulus *= n
                    y %= modulus
                    x %= modulus
        r <<= 1
        if r > 1 << 20:
            for n in remaining:
                found[n] = None
            break
    return found


def _split(values):
    """Split every composite in `values` (unique, no factor < 1000).
    Returns {value: proper factor}."""
    splits = {}
    pending = sorted(values, reverse=True)
    # Group similar sizes so the packed modulus stays near 248 bits and no
    # member waits long for a much harder group-mate.
    groups = []
    group = []
    bits = 0
    for v in pending:
        group.append(v)
        bits += v.bit_length()
        if bits >= 248 or len(group) >= 6:
            groups.append(group)
            group = []
            bits = 0
    if group:
        groups.append(group)
    failures = []
    for group in groups:
        for v, d in _split_group(group, 3).items():
            if d is None:
                failures.append(v)
            else:
                splits[v] = d
    # A polynomial that failed (cycle closed mod n) is retried alone with
    # other constants.  Correct Miller-Rabin means a value here is truly
    # composite, so some constant splits it; the final fallback only guards
    # against an unbounded loop.
    for v in failures:
        for c in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            d = _split_group([v], c)[v]
            if d is not None:
                splits[v] = d
                break
        else:
            splits[v] = v  # unreachable in practice; treated as prime below
    return splits


def _sigma_all(xs):
    """sigma(x) for each x in xs (unique values, 2 <= x < 2^62)."""
    all_factors = []
    # Work items: (value, exponent multiplier, owner index).  Every value
    # pushed has no prime factor below 1000.
    stack = []
    for owner, x in enumerate(xs):
        factors = {}
        all_factors.append(factors)
        m = x
        g = gcd(m, _PRIMORIAL)
        if g > 1:
            # Factor g (squarefree, primes < 1000) to learn the small
            # primes dividing m, then count each exponent in m.
            for p in _SMALL_PRIMES:
                if g == 1:
                    break
                if p * p > g:
                    p = g
                    g = 1
                elif g % p:
                    continue
                else:
                    g //= p
                if p == 2:
                    e = (m & -m).bit_length() - 1
                    m >>= e
                else:
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                factors[p] = e
        if m > 1:
            stack.append((m, 1, owner))
    while stack:
        composites = []
        while stack:
            v, mult, owner = stack.pop()
            if v == 1:
                continue
            root = isqrt(v)
            if root * root == v:
                stack.append((root, mult * 2, owner))
                continue
            if v < 1000000:
                # No factor below 1000, so v is prime.
                factors = all_factors[owner]
                factors[v] = factors.get(v, 0) + mult
                continue
            # Perfect cube?  Float root is within 1 of the true root at
            # this size; the adjustment loops make the check exact, and a
            # miss would only cost speed (Pollard still factors it).
            root = round(v ** (1.0 / 3.0))
            cube = root * root * root
            while cube > v:
                root -= 1
                cube = root * root * root
            while cube < v:
                nxt = root + 1
                nxt_cube = nxt * nxt * nxt
                if nxt_cube > v:
                    break
                root = nxt
                cube = nxt_cube
            if cube == v:
                stack.append((root, mult * 3, owner))
                continue
            if _is_prime(v):
                factors = all_factors[owner]
                factors[v] = factors.get(v, 0) + mult
                continue
            composites.append((v, mult, owner))
        if not composites:
            break
        splits = _split({v for v, _, _ in composites})
        for v, mult, owner in composites:
            d = splits[v]
            if d == v:
                factors = all_factors[owner]
                factors[v] = factors.get(v, 0) + mult
            else:
                stack.append((d, mult, owner))
                stack.append((v // d, mult, owner))
    answers = []
    for factors in all_factors:
        ans = 1
        for p, e in factors.items():
            ans *= p + 1 if e == 1 else (pow(p, e + 1) - 1) // (p - 1)
        answers.append(ans)
    return answers


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = [f for f in listdir(in_dir) if f.endswith(".in")][0]
    with open(in_dir + "/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    xs = nums[1:1 + nums[0]]
    unique = list(dict.fromkeys(xs))
    sigma = dict(zip(unique, _sigma_all(unique)))
    out = "\n".join(map(str, (sigma[x] for x in xs))) + "\n"
    with open(out_dir + "/" + name[:-3] + ".out", "wb") as fh:
        fh.write(out.encode())


if __name__ == "__main__":
    main()
