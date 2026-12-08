"""Exhaustive integer certificate for a finite interval of the Erdos-Straus problem."""
import argparse
import json
from functools import lru_cache
from math import isqrt
import numpy as np


@lru_cache(maxsize=4096)
def divisors(n):
    small = [d for d in range(1, isqrt(n) + 1) if n % d == 0]
    return small + [n // d for d in reversed(small) if d*d != n]


def valid(n, triple):
    x, y, z = triple
    return min(triple) > 0 and 4*x*y*z == n*(x*y + x*z + y*z)


def direct(n):
    """Use (ky-N)(kz-N)=N^2 after choosing x, with D a divisor of x^2."""
    for x in range(n // 4 + 1, n // 4 + 129):
        k, N = 4*x - n, n*x
        # Small divisors of x^2 and their complements, without factoring x.
        for a in range(1, 257):
            if x*x % a:
                continue
            for d in (a, x*x//a, n*a, n*(x*x//a)):
                quotient, remainder = divmod(N*N, d)
                if remainder == 0 and (N+d) % k == 0 and (N+quotient) % k == 0:
                    return x, (N+d)//k, (N+quotient)//k
    from sympy import divisors as all_divisors, factorint
    if isqrt(n)**2 == n:
        factor = isqrt(n)
    else:
        factor = min(factorint(n))
    if 1 < factor < n and n % factor == 0:
        triple = small(factor) or direct(factor)
        return tuple(d*(n//factor) for d in triple)
    for x in range(n//4 + 1, n//4 + 1025):
        k, N = 4*x-n, n*x
        for d0 in all_divisors(x*x):
            for d in (d0, n*d0):
                z, rem = divmod(N*N, d)
                if not rem and (N+d) % k == 0 and (N+z) % k == 0:
                    return x, (N+d)//k, (N+z)//k
    raise ValueError(f"no witness found for {n}")


def small(n):
    if n % 2 == 0:
        return n//2, n, n
    if n % 3 == 0:
        return n//3, 2*n, 2*n
    if n % 3 == 2:
        t = (n+1)//3
        return t, n, t*n
    if n % 4 == 3:
        t = (n+1)//4
        return t, 2*n*t, 2*n*t
    if n % 8 == 5:
        t = (n+3)//8
        return 2*t, t*n, 2*t*n
    return None


def rules(q):
    """On n=1 mod 24, each stored formula works for one residue mod q."""
    table = {0: ("scale", direct(q))}
    reps = {r: 1+24*((r-1)*pow(24, -1, q) % q) for r in range(1, q)}
    m = q if q % 4 == 3 else 3*q
    for b in divisors((m+1)//4):
        for c in divisors((m+1)//(4*b)):
            r = (-b*pow(c, -1, q)) % q
            if (b+reps[r]*c) % m == 0:
                table.setdefault(r, ("linear", b, c, (m+1)//(4*b*c)))
    for t in (1, 2, 3, 6):
        for a in divisors(t*q):
            b = t*q//a
            for e in divisors(a+b):
                if (e+1) % (4*t) == 0:
                    table.setdefault(-e % q, ("sum", a, b, e))
                    if e % q:
                        table.setdefault(-pow(e, -1, q) % q, ("prod", a, b, e))
            for f in divisors(4*a*t*q+1):
                if (f+1) % (4*t) == 0:
                    table.setdefault(-f % q, ("shift", a, b, f))
        for f in divisors(t*q):
            if f % 4 != 3:
                continue
            h = t*q//f
            for b in divisors(h):
                c = h//b
                for r, n in reps.items():
                    if r in table or (n+f) % (4*h):
                        continue
                    v = (n+f)//(4*h)
                    if (n*b+c) % f == 0:
                        table[r] = ("vary_d", b, c, f)
                    elif (n*v+b) % f == 0:
                        table[r] = ("vary_b", b, c, f)
                    elif (v+b) % f == 0:
                        table[r] = ("vary_c", b, c, f)
    return table


def witness(n, q, rule):
    kind, *v = rule
    if kind == "scale":
        return tuple(n//q * d for d in v[0])
    a, b, e = v
    if kind == "linear":
        b, c, d = v
        a = (b+n*c)//(4*b*c*d-1)
        return n*b*c*d, n*a*c*d, a*b*d
    if kind == "vary_c":
        b, d, f = v
        a = (n+f)//(4*b*d)
        c = (a+b)//f
        return n*b*c*d, n*a*c*d, a*b*d
    if kind == "sum":
        c, d = (a+b)//e, (n+e)//(4*a*b)
        return n*b*c*d, n*a*c*d, a*b*d
    if kind == "prod":
        c, d = (a+b)//e, (n*e+1)//(4*a*b)
    elif kind in ("vary_d", "vary_b"):
        b, c, f = v
        d = (n+f)//(4*b*c)
        if kind == "vary_b":
            b, c, d = d, b, c
        a = (n*b+c)//f
    elif kind == "shift":
        b, d, f = a, b, e
        c = (n+f)//(4*b*d)
        a = c*((4*b*b*d+1)//f) - b
    else:
        raise ValueError(rule)
    return b*c*d, a*c*d, n*a*b*d


def prepare():
    primes = [q for q in range(5, 1501) if all(q % k for k in range(2, isqrt(q)+1))]
    tables = []
    for q in primes:
        rules_q = rules(q)
        keep = np.ones(q, dtype=bool)
        for r, rule in rules_q.items():
            # Smoke-test the proposed formula. replay.py proves the identity.
            u = 1 + 24*((r-1)*pow(24, -1, q) % q)
            for j in range(1, 9):
                n = u + 24*q*j
                if not valid(n, witness(n, q, rule)):
                    raise ArithmeticError((q, r, rule, n))
            keep[r] = False
        tables.append((q, keep))
    return tables


def check(lo, hi):
    if not 10**9 <= lo < hi <= 2**62:
        raise ValueError("require 10^9 <= lo < hi <= 2^62")
    tables = prepare()
    gap, residues = 24, np.array([1], dtype=np.int64)
    for q, keep in tables[:6]:
        lifted = (residues[:, None] + gap*np.arange(q)).ravel()
        residues = lifted[keep[lifted % q]]
        gap *= q
    residues.sort()
    tables = sorted(tables[6:], key=lambda row: row[1].mean())
    first, last = lo//gap, hi//gap
    batch = max(1, 500000//len(residues))
    exceptions = []
    for start in range(first, last+1, batch):
        offsets = gap*np.arange(start, min(start+batch, last+1), dtype=np.int64)
        ns = (offsets[:, None] + residues).ravel()
        ns = ns[(ns > lo) & (ns <= hi)]
        for q, keep in tables:
            if not ns.size:
                break
            ns = ns[keep[ns % q]]
        for value in ns:
            n = int(value)
            xyz = direct(n)
            if not valid(n, xyz):
                raise ArithmeticError((n, xyz))
            exceptions.append((n, *xyz))
    return exceptions


def export(lo, hi, path):
    """Describe denominator polynomials by forward differences at the first input."""
    def row(period, residue, factory):
        base = lo+1 + (residue-lo-1) % period
        samples = [factory(base + j*period) for j in range(5)]
        polys = []
        for values in zip(*samples):
            coeff = []
            while values:
                coeff.append(values[0])
                values = [b-a for a, b in zip(values, values[1:])]
            while len(coeff) > 1 and coeff[-1] == 0:
                coeff.pop()
            polys.append(coeff)
        return [period, residue, *polys]

    rows = [row(24, r, small) for r in range(24) if r != 1]
    for q, _ in prepare():
        for r, rule in sorted(rules(q).items()):
            residue = 1 + 24*((r-1)*pow(24, -1, q) % q)
            rows.append(row(24*q, residue, lambda n: witness(n, q, rule)))
    with open(path, "w", encoding="ascii") as out:
        json.dump([lo, hi, rows], out, separators=(",", ":"))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--start", type=int, default=10**18)
    p.add_argument("--length", type=int, default=10**12)
    p.add_argument("--exceptions", help="save individual witnesses as plain text")
    p.add_argument("--export", help="write polynomial certificate and exit")
    args = p.parse_args()
    if args.export:
        export(args.start, args.start+args.length, args.export)
        raise SystemExit(0)
    rows = check(args.start, args.start+args.length)
    if args.exceptions:
        with open(args.exceptions, "w", encoding="ascii", newline="\n") as out:
            for row in rows:
                print(*row, file=out)
    print(f"All {args.length:,} integers in ({args.start}, {args.start+args.length}] covered; {len(rows)} individual witnesses.")
