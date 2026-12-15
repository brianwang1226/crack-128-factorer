import os
from math import gcd, isqrt

# Primes below 1000, grouped so a single gcd against their product finds
# whether a number has a small factor at all (one C call instead of a
# 168-step Python trial-division loop), and group gcds then pinpoint
# which small primes divide it.
_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
    139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211,
    223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
    293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379,
    383, 389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461,
    463, 467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563,
    569, 571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643,
    647, 653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739,
    743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
    839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937,
    941, 947, 953, 967, 971, 977, 983, 991, 997,
)
_GROUPS = []
for _i in range(0, len(_PRIMES), 21):
    _chunk = _PRIMES[_i:_i + 21]
    _prod = 1
    for _p in _chunk:
        _prod *= _p
    _GROUPS.append((_prod, _chunk))
_PRIMORIAL = 1
for _prod, _chunk in _GROUPS:
    _PRIMORIAL *= _prod

_cache = {}


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64.

    Small ranges use the proven smallest base sets for those ranges;
    the full range uses the known seven bases that decide every
    number below 2^64, so strong pseudoprimes and Carmichael numbers
    in the tests are still called composite.
    """
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 2047:
        bases = (2,)
    elif n < 1373653:
        bases = (2, 3)
    elif n < 9080191:
        bases = (31, 73)
    elif n < 25326001:
        bases = (2, 3, 5)
    elif n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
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


def _rho(n):
    """One nontrivial factor of composite n, by Pollard's rho with
    Brent's cycle search and a gcd every 128 steps.

    A walk that runs far past the expected collision length for a
    factor near sqrt(n) is abandoned for the next polynomial, which
    trims the unlucky tail without changing the expected work.
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    limit = int(n ** 0.25) * 4 + 1024
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1 and r <= limit:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if r - k > 128 else r - k
                main = lim & ~7
                for _ in range(0, main, 8):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim - main):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The batch caught both factors at once; replay it slowly.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1
        if c == n - 2:
            c += 1


def factors(n):
    """Prime factors of n in non-decreasing order, as a tuple."""
    hit = _cache.get(n)
    if hit is not None:
        return hit
    if n < 2:
        return ()
    m = n
    out = []
    g = gcd(m, _PRIMORIAL)
    if g > 1:
        for prod, chunk in _GROUPS:
            if gcd(g, prod) == 1:
                continue
            for p in chunk:
                if g % p == 0:
                    while m % p == 0:
                        out.append(p)
                        m //= p
            if m == 1:
                break
    if m > 1:
        if m < 1018081:
            # No factor below 1000, and a composite here would need
            # two factors above 1000, whose product is at least
            # 1009 * 1009.  So what is left is prime; skip the test.
            out.append(m)
            out.sort()
            result = tuple(out)
            _cache[n] = result
            return result
        # A square (say of a prime near 2^31) would cost rho a full
        # search; isqrt settles it at once.  The same for a cube.
        root = isqrt(m)
        if root * root == m:
            out.extend(factors(root))
            out.extend(factors(root))
        elif is_prime(m):
            out.append(m)
        else:
            root = round(m ** (1.0 / 3.0))
            while (root + 1) ** 3 <= m:
                root += 1
            while root ** 3 > m:
                root -= 1
            if root ** 3 == m:
                part = factors(root)
                out.extend(part)
                out.extend(part)
                out.extend(part)
            else:
                d = _rho(m)
                out.extend(factors(d))
                out.extend(factors(m // d))
    out.sort()
    result = tuple(out)
    _cache[n] = result
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        out_name = name[:-3] + ".out"
    else:
        # Local sample runs only; grading always mounts /input and closes
        # standard input, so this path is never taken there.
        import sys

        data = sys.stdin.buffer.read()
        out_name = None
    nums = list(map(int, data.split()))
    if not nums:
        return
    lines = [
        " ".join(map(str, factors(x))) for x in nums[1:1 + nums[0]]
    ]
    text = "\n".join(lines) + "\n"
    if out_name is None:
        import sys

        sys.stdout.write(text)
    else:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
