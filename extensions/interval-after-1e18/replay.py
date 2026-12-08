"""Check the interval claim without importing the search or factoring library."""
import argparse
import gzip
import json
from math import comb, gcd, isqrt
from pathlib import Path

def require(condition, error):
    if not condition:
        raise ValueError(error)


def exact(n, x, y, z):
    return min(x, y, z) > 0 and 4*x*y*z == n*(x*y+x*z+y*z)


def checked_classes(lo, rows):
    covered = {}
    for step, r, *polys in rows:
        require(step > 0 and 0 <= r < step and len(polys) == 3, "bad row")
        start = lo+1 + (r-lo-1) % step
        for coeff in polys:
            require(1 <= len(coeff) <= 5 and all(type(c) is int and c >= 0 for c in coeff)
                    and coeff[0] > 0, "denominator positivity")
        degree = max(len(c)-1 for c in polys)
        # For degree <= d, cross multiplication has degree <= max(3d, 1+2d).
        for j in range(max(3*degree, 1+2*degree)+1):
            values = [sum(c*comb(j,k) for k,c in enumerate(poly)) for poly in polys]
            require(exact(start+j*step, *values), f"false identity for {r} mod {step}")
        covered.setdefault(step, set()).add(r)
    return covered


def replay(certificate, witnesses):
    data = Path(certificate).read_bytes()
    if data.startswith(b"\x1f\x8b"):
        data = gzip.decompress(data)
    lo, hi, rows = json.loads(data)
    require((lo, hi) == (10**18, 10**18+10**12), "incorrect endpoints")
    covered = checked_classes(lo, rows)
    singletons = {}
    for line in Path(witnesses).read_text("ascii").splitlines():
        n, x, y, z = map(int, line.split())
        require(lo < n <= hi and n not in singletons and exact(n,x,y,z), f"bad witness {n}")
        singletons[n] = True
    require(covered.pop(24) == set(range(24))-{1}, "incomplete base classes")
    # Use j=(n-1)/24 globally. Traverse one small-wheel residue at a time,
    # independently of the interval batches and residue tables used by the search.
    masks = {}
    for step, residues in covered.items():
        q, rem = divmod(step, 24)
        require(rem == 0 and 5 <= q <= 1500 and gcd(q,24) == 1 and
                all(q % k for k in range(2,isqrt(q)+1)), "invalid modulus")
        mask = bytearray([1])*q
        for r in residues:
            require(r % 24 == 1, "unexpected residue")
            mask[(r-1)//24] = False
        masks[q] = mask
    wheel, live = 1, [0]
    for q in (5,7,11,13,17,19):
        mask = masks.pop(q)
        live = [j for r in live for j in range(r, wheel*q, wheel) if mask[j%q]]
        wheel *= q
    first, last = (lo-1)//24+1, (hi-1)//24
    # Bit t represents j = start + t*wheel. For each q the admissible
    # bits repeat every q positions. Precompute one long repeated pattern,
    # then rotate its phase for the starting residue of each progression.
    max_length = (last-first)//wheel+1
    filters = []
    for q, mask in sorted(masks.items(), key=lambda it: sum(it[1])/it[0]):
        pattern = sum(1 << t for t in range(q) if mask[(wheel*t)%q])
        copies = (max_length+2*q-2)//q
        repeats = ((1 << (q*copies))-1)//((1 << q)-1)
        filters.append((q, pow(wheel,-1,q), pattern*repeats))
    count = len(singletons)
    for r in live:
        start = first+(r-first)%wheel
        length = (last-start)//wheel+1
        live_bits = (1 << length)-1
        for q, inverse, pattern in filters:
            live_bits &= pattern >> ((start*inverse)%q)
            if not live_bits:
                break
        while live_bits:
            bit = live_bits & -live_bits
            n = 24*(start+(bit.bit_length()-1)*wheel)+1
            require(singletons.pop(n, False), f"uncovered integer {n}")
            live_bits ^= bit
    require(not singletons, "extraneous witnesses")
    print(f"PASS: {hi-lo:,} consecutive integers; {len(rows)} polynomial identities; {count} individual triples.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("certificate")
    parser.add_argument("witnesses")
    args = parser.parse_args()
    replay(args.certificate, args.witnesses)
