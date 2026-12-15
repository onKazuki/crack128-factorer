from math import gcd, isqrt, prod
from os import chmod, listdir


def sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * len(flags[i * i :: i])
    return [i for i in range(limit + 1) if flags[i]]


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    if n % 3 == 0:
        return n == 3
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
        if a % n == 0:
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


def backtrack(n, anchor, start, step_c, steps):
    y = start
    for _ in range(steps):
        y = (y * y + step_c) % n
        d = gcd(anchor - y, n)
        if d > 1:
            return d
    return 1


def packed_brent(moduli, attempt=0):
    """Split each modulus; returns {index: factor} for those split.

    One Brent walk runs modulo the product of the group (CRT packing), so a
    single Python loop advances every modulus at once.  When a factor is
    found the packed state is reduced modulo the survivors' product and
    the same walks continue at the smaller size.
    """
    solved = {}
    active = list(range(len(moduli)))
    modulus = prod(moduli)
    step_c = 1 + attempt
    y = 2 + attempt
    phase = 1
    while active and phase <= 1 << 22:
        anchor = y
        # Brent advance: cheap steps with no gcd product to maintain.
        for _ in range(phase // 4):
            y = (y * y + step_c) % modulus
            y = (y * y + step_c) % modulus
            y = (y * y + step_c) % modulus
            y = (y * y + step_c) % modulus
        for _ in range(phase % 4):
            y = (y * y + step_c) % modulus
        done = 0
        while done < phase and active:
            start = y
            batch = min(64, phase - done)
            q = 1
            for _ in range(batch):
                y = (y * y + step_c) % modulus
                q = q * (anchor - y) % modulus
            done += batch
            if gcd(q, modulus) == 1:
                continue
            finished = []
            for i in active:
                n = moduli[i]
                d = gcd(q, n)
                if d == 1:
                    continue
                if d == n:
                    d = backtrack(n, anchor % n, start % n, step_c, batch)
                if 1 < d < n:
                    solved[i] = d
                finished.append(i)
            if finished:
                done_set = set(finished)
                active = [i for i in active if i not in done_set]
                if active:
                    # Reducing the packed state modulo the survivors'
                    # product keeps every survivor's walk unchanged.
                    modulus = prod(moduli[i] for i in active)
                    y %= modulus
                    anchor %= modulus
        phase *= 2
    return solved


_P1_EXPONENTS = {}


def p_minus_one(moduli, primes):
    """Staged Pollard p-1, CRT-packed; returns {index: factor}."""

    def exponent(bound):
        if bound in _P1_EXPONENTS:
            return _P1_EXPONENTS[bound]
        powers = []
        for p in primes:
            if p > bound:
                break
            q = p
            while q * p <= bound:
                q *= p
            powers.append(q)
        value = prod(powers)
        _P1_EXPONENTS[bound] = value
        return value

    solved = {}
    modulus = prod(moduli)
    value = 2
    low = exponent(600)
    high = exponent(3500)
    for step in (low, high // low):
        value = pow(value, step, modulus)
        for i, n in enumerate(moduli):
            if i not in solved:
                d = gcd(value - 1, n)
                if 1 < d < n:
                    solved[i] = d
        if len(solved) == len(moduli):
            break
    return solved


def factor_all(numbers):
    unique = list(dict.fromkeys(numbers))
    partial = {x: [] for x in unique}
    pending = {}
    prime_cache = {}
    # Primorial gate: wider when the batch is large enough to amortize it.
    bound = 5000 if len(unique) >= 32 else 1000
    primes = sieve(bound)
    gate = prod(primes)
    if len(unique) >= 16:
        # Batch gcd: keep only gate primes that divide some input.
        gate = gcd(gate, prod(unique))

    def classify(cofactor, roots):
        if cofactor == 1:
            return
        root = isqrt(cofactor)
        if root * root == cofactor:
            classify(root, roots)
            classify(root, roots)
            return
        if cofactor > 1000000000:
            guess = round(cofactor ** 0.3333333333333333)
            for cand in (guess - 1, guess, guess + 1):
                if cand > 1 and cand * cand * cand == cofactor:
                    classify(cand, roots)
                    classify(cand, roots)
                    classify(cand, roots)
                    return
        # Every cofactor here is coprime to the gate primorial, so below
        # bound**2 it cannot be composite.
        if cofactor < bound * bound:
            prime = True
        else:
            prime = prime_cache.get(cofactor)
            if prime is None:
                prime = is_prime(cofactor)
                prime_cache[cofactor] = prime
        if prime:
            for x in roots:
                partial[x].append(cofactor)
        else:
            pending.setdefault(cofactor, []).extend(roots)
    for x in unique:
        rest = x
        shared = gcd(rest, gate)
        if shared > 1:
            for p in primes:
                if p * p > shared:
                    break
                if shared % p == 0:
                    while rest % p == 0:
                        partial[x].append(p)
                        rest //= p
                    while shared % p == 0:
                        shared //= p
            if shared > 1:
                while rest % shared == 0:
                    partial[x].append(shared)
                    rest //= shared
        classify(rest, [x])

    p1_done = False
    attempts = {}
    while pending:
        items = sorted(pending.items(), key=lambda item: -item[0])
        if not p1_done and len(items) <= 20:
            p1_done = True
            hard = [(c, roots) for c, roots in items if c >= 1 << 48]
            if hard:
                big_primes = primes if bound >= 3500 else sieve(3500)
                for start in range(0, len(hard), 4):
                    group = hard[start : start + 4]
                    found = p_minus_one([c for c, _ in group], big_primes)
                    for i, d in found.items():
                        c, roots = group[i]
                        del pending[c]
                        classify(d, roots)
                        classify(c // d, roots)
                continue
        group = items[:7]
        moduli = [c for c, _ in group]
        found = packed_brent(moduli)
        for i, (c, roots) in enumerate(group):
            del pending[c]
            d = found.get(i)
            if d is None:
                # Rare failed walk: retry this modulus alone, new polynomial.
                attempt = attempts.get(c, 1) + 1
                attempts[c] = attempt
                retry = packed_brent([c], attempt=attempt)
                d = retry.get(0)
                if d is None:
                    pending[c] = roots
                    continue
            classify(d, roots)
            classify(c // d, roots)

    answers = {x: sorted(partial[x]) for x in unique}
    return [answers[x] for x in numbers]


def main():
    name = listdir("/input")[0]
    stem = name[:-3] if name.endswith(".in") else name
    with open("/input/" + name, "rb") as handle:
        tokens = handle.read().split()
    count = int(tokens[0])
    numbers = list(map(int, tokens[1 : 1 + count]))
    lines = [" ".join(map(str, factors)) for factors in factor_all(numbers)]
    out_path = "/output/" + stem + ".out"
    with open(out_path, "w") as handle:
        handle.write("\n".join(lines) + "\n")
    chmod(out_path, 0o644)


main()
