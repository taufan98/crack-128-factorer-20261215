"""Fastest pure-Python prime factorer for batches of up to 128 integers.

Reads /input/<id>.in (line 1: N, then N integers X, 2 <= X <= 2^62 - 1)
and writes /output/<id>.out with the prime factors of each X in
non-decreasing order, space separated, one line per X.  With no /input
directory it falls back to stdin/stdout so the public sample can be piped.

Method, in order of increasing cost:
  1. One gcd against the primorial of the primes below 1000 strips every
     small factor (with multiplicity) from a number at C speed.
  2. Perfect squares are split with isqrt (prime squares never reach rho).
  3. Deterministic Miller-Rabin: tiered first-prime bases below their
     proven strong-pseudoprime thresholds, and the seven bases
     {2, 325, 9375, 28178, 450775, 9780504, 1795265022} that decide every
     integer below 2^64 above them.  A leftover below 10^6 coprime to the
     primorial is prime outright.
  4. Remaining composites are factored six at a time by a single
     Pollard-Brent rho sequence run modulo the product of the six numbers
     (CRT packing): one Python-level iteration advances all six sequences,
     a batch gcd against the product reveals whichever factor collides
     first, and that number is removed while the Brent state (snapshot,
     position, block size) carries on for the rest.
  5. A group still unsplit after the r = 2048 block is enriched for large
     smallest factors, so each large member gets one Pollard p-1 attempt
     (exponent lcm(1..3000) in three checkpointed chunks, evaluated with
     the C built-in pow) before rho resumes.
"""

from math import gcd, isqrt, prod
from os import listdir
from sys import stdin, stdout


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i:limit + 1:i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(2, limit + 1) if sieve[i]]


_SMALL_PRIMES = _primes_upto(1000)
_PRIMORIAL = prod(_SMALL_PRIMES)

# (exclusive bound, bases): below the bound these first-prime bases are
# proven sufficient (the bound is the smallest strong pseudoprime to them).
_MR_TIERS = (
    (2047, (2,)),
    (1373653, (2, 3)),
    (25326001, (2, 3, 5)),
    (3215031751, (2, 3, 5, 7)),
    (2152302898747, (2, 3, 5, 7, 11)),
    (3474749660383, (2, 3, 5, 7, 11, 13)),
    (341550071728321, (2, 3, 5, 7, 11, 13, 17)),
)
_MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic for n < 2^64; n is odd and coprime to primes < 1000."""
    for bound, bases in _MR_TIERS:
        if n < bound:
            break
    else:
        bases = _MR_BASES_64
    d = n - 1
    s = ((d & -d).bit_length()) - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


_PMINUS_CHUNKS = None


def _pminus_one(n):
    """One Pollard p-1 attempt, smoothness bound 3000, checkpointed.

    Returns a proper factor of n, or None.  The exponent lcm(1..3000) is
    applied in three chunks (bounds 200, 1000, 3000) with a gcd after each,
    so smooth factors are caught at the cheapest checkpoint that reveals
    them and the two factors are rarely revealed at the same one.
    """
    global _PMINUS_CHUNKS
    if _PMINUS_CHUNKS is None:
        primes = _primes_upto(3000)
        chunks = []
        previous = 1
        for bound in (200, 1000, 3000):
            exponent = 1
            for p in primes:
                if p > bound:
                    break
                power = p
                while power * p <= bound:
                    power *= p
                exponent *= power
            chunks.append(exponent // previous)
            previous = exponent
        _PMINUS_CHUNKS = chunks
    a = 2
    for chunk in _PMINUS_CHUNKS:
        a = pow(a, chunk, n)
        g = gcd(a - 1, n)
        if g > 1:
            return g if g < n else None
    return None


def _packed_rho(group, c=1, y=2, pause=True):
    """Split each composite in group with one CRT-packed Brent sequence.

    Returns (splits, failures): splits maps value -> proper factor;
    failures lists values whose batch collided modulo both factors at
    once (retry those individually with a different polynomial).
    """
    group = list(group)
    modulus = prod(group)
    splits = {}
    failures = []
    r = 1
    while group:
        if pause and r == 2048:
            # Unsplit this far in, the smallest factor is probably large:
            # a p-1 attempt is cheaper than the rho tail it can replace.
            pause = False
            resolved = []
            for v in group:
                if v >= 1 << 50:
                    d = _pminus_one(v)
                    if d is not None:
                        resolved.append((v, d))
            for v, d in resolved:
                group.remove(v)
                splits[v] = d
            if not group:
                break
            modulus = prod(group)
            y %= modulus
        x = y
        if r >= 4:
            for _ in range(r // 4):
                y = (y * y + c) % modulus
                y = (y * y + c) % modulus
                y = (y * y + c) % modulus
                y = (y * y + c) % modulus
        else:
            for _ in range(r):
                y = (y * y + c) % modulus
        k = 0
        while k < r and group:
            ys = y
            batch = 64 if r - k > 64 else r - k
            q = 1
            for _ in range(batch // 2):
                y = (y * y + c) % modulus
                d = x - y
                y = (y * y + c) % modulus
                q = q * d * (x - y) % modulus
            if batch & 1:
                y = (y * y + c) % modulus
                q = q * (x - y) % modulus
            g = gcd(q, modulus)
            k += batch
            if g > 1:
                resolved = []
                for v in group:
                    d = gcd(g, v)
                    if d == 1:
                        continue
                    if d < v:
                        resolved.append((v, d))
                        continue
                    # The batch product holds every prime factor of v:
                    # replay it step by step modulo v to separate them.
                    yy = ys % v
                    xv = x % v
                    found = None
                    for _ in range(batch):
                        yy = (yy * yy + c) % v
                        dd = gcd(xv - yy, v)
                        if dd > 1:
                            if dd < v:
                                found = dd
                            break
                    if found is not None:
                        resolved.append((v, found))
                    else:
                        failures.append(v)
                        resolved.append((v, None))
                for v, d in resolved:
                    group.remove(v)
                    if d is not None:
                        splits[v] = d
                if group:
                    modulus = prod(group)
                    x %= modulus
                    y %= modulus
        r *= 2
        if r > 1 << 20:
            failures.extend(group)
            break
    return splits, failures


def _factor_all(values):
    """Prime factors (unsorted) for each value in values."""
    factors = [[] for _ in values]
    # Composite leftovers awaiting a split: value -> [(owner, multiplicity)].
    work = {}

    def classify(v, owners):
        stack = [(v, owners)]
        while stack:
            v, owners = stack.pop()
            if v == 1:
                continue
            root = isqrt(v)
            if root * root == v:
                stack.append((root, [(o, m * 2) for o, m in owners]))
            elif v < 1000000 or _is_prime(v):
                # v is coprime to every prime below 1000, so below 10^6 it
                # cannot be composite.
                for o, m in owners:
                    factors[o].extend([v] * m)
            else:
                work.setdefault(v, []).extend(owners)

    for i, x in enumerate(values):
        if x < 2:
            continue
        g = gcd(x, _PRIMORIAL)
        if g > 1:
            gg = g
            for p in _SMALL_PRIMES:
                if p * p > gg:
                    break
                if gg % p == 0:
                    while x % p == 0:
                        factors[i].append(p)
                        x //= p
                    gg //= p
                    if gg == 1:
                        break
            if gg > 1:
                # gg is prime: every prime below its square root was tested.
                while x % gg == 0:
                    factors[i].append(gg)
                    x //= gg
        if x > 1:
            classify(x, [(i, 1)])

    while work:
        group = sorted(work, reverse=True)[:6]
        owners_map = {v: work.pop(v) for v in group}
        splits, failures = _packed_rho(group)
        for v, d in splits.items():
            classify(d, owners_map[v])
            classify(v // d, owners_map[v])
        for v in failures:
            # Retry alone with fresh polynomials until one separates v.
            c = 2
            while True:
                splits, failures = _packed_rho([v], c=c, y=c + 1, pause=False)
                if v in splits:
                    d = splits[v]
                    classify(d, owners_map[v])
                    classify(v // d, owners_map[v])
                    break
                c += 1
    return factors


def main():
    try:
        names = [name for name in listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as handle:
            data = handle.read()
    else:
        name = None
        data = stdin.buffer.read()
    numbers = list(map(int, data.split()))
    if not numbers:
        return
    values = numbers[1:1 + numbers[0]]
    # Factor each distinct value once; duplicates share the answer.
    unique = list(dict.fromkeys(values))
    factored = _factor_all(unique)
    answers = {
        value: " ".join(map(str, sorted(factored[i])))
        for i, value in enumerate(unique)
    }
    text = "\n".join(answers[value] for value in values) + "\n"
    if name is not None:
        with open("/output/" + name[:-3] + ".out", "w") as handle:
            handle.write(text)
    else:
        stdout.write(text)


if __name__ == "__main__":
    main()
