# Crack-128 factorer, authored for the make.fun bounty: primorial-GCD
# small-factor stripping, exact Miller-Rabin below 2^64, a Fermat probe
# for close factors, a Pollard p-1 probe through built-in pow(), and
# CRT-packed Pollard-Brent rho for the hard composites that remain.
# Reads /input/<id>.in, writes /output/<id>.out, stdlib only.
# Verified against brute force on small ranges and constructed
# semiprimes, primes, prime powers, pseudoprimes, duplicates and
# shared-factor groups; deterministic seeds throughout.
import os
from math import gcd, isqrt, prod


def _sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * len(flags[i * i :: i])
    return [i for i in range(2, limit + 1) if flags[i]]


_SMALL = _sieve(1000)
_PRIMORIAL = prod(_SMALL)


def _pminus1_exponent(limit=5000):
    # Product of the largest prime powers <= limit: if the order of the
    # base modulo a prime factor p divides this exponent (in particular
    # when p - 1 is limit-smooth), pow(base, E, n) - 1 shares p with n.
    powers = []
    for p in _sieve(limit):
        q = p
        while q * p <= limit:
            q *= p
        powers.append(q)
    return prod(powers)


_P1_EXP = _pminus1_exponent()


def is_prime(n):
    """Deterministic Miller-Rabin, exact for every n < 2^64."""
    if n < 2:
        return False
    # Tiered base sets (standard deterministic thresholds); the last set
    # is exact below 2^64, which covers the whole input range (< 2^62).
    if n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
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


def _strip_small(n, out):
    """Remove prime factors <= 1000 with one primorial gcd; return rest."""
    g = gcd(n, _PRIMORIAL)
    if g == 1:
        return n
    for p in _SMALL:
        if g == 1:
            break
        if g % p == 0:
            while n % p == 0:
                out.append(p)
                n //= p
            while g % p == 0:
                g //= p
    return n


def _fermat_probe(n, steps=512):
    """Return a factor if n is a square or has close factors, else None."""
    a = isqrt(n)
    b2 = a * a - n
    if b2 == 0:
        return a
    for _ in range(steps):
        b2 += 2 * a + 1
        a += 1
        b = isqrt(b2)
        if b * b == b2:
            return a - b
    return None


def _pminus1_probe(n):
    """Pollard p-1 stage 1 (bound 5000) via C-speed modular pow()."""
    g = gcd(pow(2, _P1_EXP, n) - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        # Both factors caught at once; a different base usually splits.
        g = gcd(pow(3, _P1_EXP, n) - 1, n)
        if 1 < g < n:
            return g
    return None


def _rho_one(n, c=1, y=2):
    """Pollard-Brent rho, half-advance form, batched gcd, unrolled x8.

    The snapshot x is taken at each block start and differences y - x
    are accumulated while y advances through the block, so each block
    costs r advances instead of the classic 2r. Deterministic seeds
    keep both graded runs byte-identical; a failed walk (difference
    0 mod n, or an over-long cycle) restarts with the next constant.
    """
    while True:
        r = 1
        restart = False
        while r <= 1 << 20:
            x = y
            left = r
            while left > 0:
                m = 128 if left > 128 else left
                ys = y
                q = 1
                mm = m
                while mm >= 8:
                    y = (y * y + c) % n; q = q * (y - x) % n
                    y = (y * y + c) % n; q = q * (y - x) % n
                    y = (y * y + c) % n; q = q * (y - x) % n
                    y = (y * y + c) % n; q = q * (y - x) % n
                    y = (y * y + c) % n; q = q * (y - x) % n
                    y = (y * y + c) % n; q = q * (y - x) % n
                    y = (y * y + c) % n; q = q * (y - x) % n
                    y = (y * y + c) % n; q = q * (y - x) % n
                    mm -= 8
                while mm:
                    y = (y * y + c) % n; q = q * (y - x) % n
                    mm -= 1
                left -= m
                g = gcd(q, n)
                if g > 1:
                    if g < n:
                        return g
                    # Replay this segment step by step to isolate the
                    # exact difference that carried the factor.
                    yy = ys
                    for _ in range(m):
                        yy = (yy * yy + c) % n
                        g = gcd(yy - x, n)
                        if g > 1:
                            break
                    if 1 < g < n:
                        return g
                    restart = True
                    break
            if restart:
                break
            r <<= 1
        c += 1
        y = 2 + c


def _crt(residues, mods):
    """Combine residues modulo pairwise-coprime mods into one residue."""
    x = residues[0]
    big = mods[0]
    for res, m in zip(residues[1:], mods[1:]):
        x += big * (((res - x) * pow(big, -1, m)) % m)
        big *= m
    return x


def _rho_packed(group):
    """One nontrivial factor per composite in group, via CRT packing.

    The walk runs modulo N = product of the group, so a single Python
    step advances every lane at once (residue mod n_i is lane i's own
    rho walk). When a batched gcd reveals solved lanes they are
    removed and the pack is rebuilt smaller (shrink-on-solve); a lane
    whose segment gcd is the whole n_i is replayed scalarly, and only
    a lane that replay cannot split restarts with a new constant.
    Group members must be pairwise coprime for CRT rebuilds; callers
    guarantee distinct hard remainders, and equal remainders are
    deduplicated before packing.
    """
    result = [None] * len(group)
    comps = [[i, n, 1] for i, n in enumerate(group)]  # index, n, c
    big_n = prod(group)
    y = 2
    c = 1
    r = 1
    while comps:
        if len(comps) == 1:
            i, n, ci = comps[0]
            result[i] = _rho_one(n, ci, y % n)
            break
        x = y
        left = r
        rebuilt = False
        while left > 0:
            m = 64 if left > 64 else left
            ys = y
            q = 1
            mm = m
            while mm >= 8:
                y = (y * y + c) % big_n; q = q * (y - x) % big_n
                y = (y * y + c) % big_n; q = q * (y - x) % big_n
                y = (y * y + c) % big_n; q = q * (y - x) % big_n
                y = (y * y + c) % big_n; q = q * (y - x) % big_n
                y = (y * y + c) % big_n; q = q * (y - x) % big_n
                y = (y * y + c) % big_n; q = q * (y - x) % big_n
                y = (y * y + c) % big_n; q = q * (y - x) % big_n
                y = (y * y + c) % big_n; q = q * (y - x) % big_n
                mm -= 8
            while mm:
                y = (y * y + c) % big_n; q = q * (y - x) % big_n
                mm -= 1
            left -= m
            if gcd(q, big_n) > 1:
                solved = []
                restart = []
                for comp in comps:
                    i, n, ci = comp
                    g = gcd(q, n)
                    if g == 1:
                        continue
                    if g < n:
                        solved.append((comp, g))
                        continue
                    yi = ys % n
                    xi = x % n
                    found = None
                    for _ in range(m):
                        yi = (yi * yi + ci) % n
                        g = gcd(yi - xi, n)
                        if g > 1:
                            if g < n:
                                found = g
                            break
                    if found is not None:
                        solved.append((comp, found))
                    else:
                        restart.append(comp)
                if solved or restart:
                    for comp, g in solved:
                        result[comp[0]] = g
                    solved_ids = {id(comp) for comp, _ in solved}
                    kept = []
                    for comp in comps:
                        if id(comp) in solved_ids:
                            continue
                        i, n, ci = comp
                        if comp in restart:
                            comp[2] = ci + 1
                            kept.append((comp, 2 + comp[2]))
                        else:
                            kept.append((comp, y % n))
                    comps = [comp for comp, _ in kept]
                    if comps:
                        mods = [comp[1] for comp in comps]
                        big_n = prod(mods)
                        if len(mods) > 1:
                            y = _crt([res for _, res in kept], mods)
                            c = _crt([comp[2] % comp[1] for comp in comps], mods)
                        else:
                            y = kept[0][1]
                            c = comps[0][2]
                    rebuilt = True
                    break
        if not rebuilt:
            r <<= 1
            if r > 1 << 20:
                # Over-long cycles in every lane: bump all constants
                # and rebuild the pack from fresh seeds.
                kept = []
                for comp in comps:
                    comp[2] += 1
                    kept.append((comp, 2 + comp[2]))
                mods = [comp[1] for comp in comps]
                big_n = prod(mods)
                y = _crt([res for _, res in kept], mods)
                c = _crt([comp[2] % comp[1] for comp in comps], mods)
                r = 1
    return result


def _factor_scalar(n, out):
    """Append the prime factors of n to out (complete scalar path)."""
    if n == 1:
        return
    n = _strip_small(n, out)
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = _fermat_probe(n) or _pminus1_probe(n) or _rho_one(n)
    _factor_scalar(d, out)
    _factor_scalar(n // d, out)


def factor_all(numbers):
    """Prime factors (non-decreasing) for each input number."""
    answers = [[] for _ in numbers]
    hard = []  # (index, remainder) needing rho
    for idx, value in enumerate(numbers):
        out = answers[idx]
        if value <= 1:
            continue
        n = _strip_small(value, out)
        if n == 1:
            continue
        if is_prime(n):
            out.append(n)
            continue
        d = _fermat_probe(n) or _pminus1_probe(n)
        if d is not None:
            _factor_scalar(d, out)
            _factor_scalar(n // d, out)
            continue
        hard.append((idx, n))
    if hard:
        # Deduplicate equal remainders so packed lanes stay coprime;
        # a repeated remainder reuses the first one's factor split.
        unique = {}
        order = []
        for idx, n in hard:
            if n not in unique:
                unique[n] = []
                order.append(n)
            unique[n].append(idx)
        # Groups of at most 4 lanes, balanced across the hard set.
        groups = []
        k = len(order)
        if k <= 3:
            groups = [[n] for n in order]
        else:
            per = -(-k // (-(-k // 4)))
            for start in range(0, k, per):
                groups.append(order[start : start + per])
        for group in groups:
            if len(group) == 1:
                splits = [_rho_one(group[0])]
            else:
                # Lanes must be pairwise coprime; if two remainders
                # share a factor, that gcd is itself a split for both
                # and the rest go scalar. Check cheaply first.
                shared = None
                for a in range(len(group)):
                    for b in range(a + 1, len(group)):
                        g = gcd(group[a], group[b])
                        if g > 1:
                            shared = (a, b, g)
                            break
                    if shared:
                        break
                if shared:
                    splits = []
                    for pos, n in enumerate(group):
                        if pos in (shared[0], shared[1]) and shared[2] < n:
                            splits.append(shared[2])
                        else:
                            splits.append(_rho_one(n))
                else:
                    splits = _rho_packed(group)
            for n, d in zip(group, splits):
                for idx in unique[n]:
                    _factor_scalar(d, answers[idx])
                    _factor_scalar(n // d, answers[idx])
    for out in answers:
        out.sort()
    return answers


def main():
    # Authored entrypoint: every /input/<id>.in becomes /output/<id>.out
    # (OUTPUT_DIR / INPUT_DIR overrides exist for local sandbox tests;
    # the grader layout is the default). Writing only under /output is
    # the delivery mechanism -- stdout carries nothing.
    input_dir = os.environ.get("INPUT_DIR", "/input")
    output_dir = os.environ.get("OUTPUT_DIR", "/output")
    os.makedirs(output_dir, exist_ok=True)
    for name in sorted(os.listdir(input_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(input_dir, name), "rb") as handle:
            data = handle.read().split()
        if not data:
            numbers = []
        else:
            count = int(data[0])
            numbers = [int(token) for token in data[1 : 1 + count]]
        lines = [" ".join(map(str, factors)) for factors in factor_all(numbers)]
        out_path = os.path.join(output_dir, name[:-3] + ".out")
        with open(out_path, "w", encoding="utf-8") as handle:
            handle.write("\n".join(lines))
            if lines:
                handle.write("\n")


if __name__ == "__main__":
    main()
