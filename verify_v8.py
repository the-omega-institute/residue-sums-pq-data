"""Exact v8 checks, standard library, one process, no floating point characters.

Run after residue_sum_census.py. All ranges are inclusive. No subprocesses.
The large structural check counts elements of each pair of local orders and
divides by phi(|H|); it does not implement the theorem's Sylow counting method.
"""
import csv
import gzip
import hashlib
import json
import math
import resource
import sys
import time
from collections import Counter
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
I = ((1, 0), (0, 1), (-1, 0), (0, -1))


def primes(n):
    s = bytearray(b'\1') * (n + 1)
    s[:2] = b'\0\0'
    for p in range(2, math.isqrt(n) + 1):
        if s[p]:
            s[p*p::p] = b'\0' * ((n-p*p)//p+1)
    return [p for p in range(3, n+1, 2) if s[p]]


def divisors(n):
    return [d for d in range(1, n+1) if n % d == 0]


@lru_cache(None)
def phi(n):
    r, d = n, 2
    while d*d <= n:
        if n % d == 0:
            r -= r//d
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        r -= r//n
    return r


def valuation(n, p):
    a = 0
    while n % p == 0:
        n //= p
        a += 1
    return a


def logs(p):
    ds = [d for d in divisors(p-1) if d < p-1]
    g = next(g for g in range(2, p) if all(pow(g, d, p) != 1 for d in ds))
    values = [-1]*p
    x = 1
    for j in range(p-1):
        values[x] = j
        x = x*g % p
    return values


def orbit(a, m):
    result, x = [], 1
    while True:
        result.append(x)
        x = x*a % m
        if x == 1:
            return result


def structural_counts(m, n):
    """The claimed formula, compared to an independent element-order count."""
    if m*n % 6 or 6 % math.gcd(m, n):
        return 0, 0
    u, v = valuation(m, 3), valuation(n, 3)
    M = 1 if min(u, v) == 0 else 4 if u == v == 1 else 3
    return (3 if valuation(m, 2) == valuation(n, 2) == 1 else 2)*M, 2*M


def check_structure(bound=5000):
    ps = primes(bound)
    orders = {p: [(d, phi(d), valuation(d, 2)) for d in divisors(p-1)] for p in ps}
    counts, distribution = Counter(), Counter()
    max_product = 0
    for i, p in enumerate(ps):
        for q in ps[i+1:]:
            m, n = p-1, q-1
            pred = structural_counts(m, n)
            total = mixed = 0
            if m*n % 6 == 0:
                k = m*n//6
                # Count elements directly by their two local orders. This also
                # checks predicted nonexistence; do not prefilter using gcd.
                for r, fr, a in orders[p]:
                    for s, fs, b in orders[q]:
                        if math.lcm(r, s) == k:
                            total += fr*fs
                            if a != b:
                                mixed += fr*fs
                assert total % phi(k) == mixed % phi(k) == 0
                total //= phi(k)
                mixed //= phi(k)
            assert (total, mixed) == pred, (p, q, total, mixed, pred)
            counts['prime_pairs'] += 1
            if total:
                counts['admissible_pairs'] += 1
                counts['cyclic_subgroups'] += total
                counts['mixed_subgroups'] += mixed
                distribution[mixed] += 1
            max_product = max(max_product, p*q)
    return dict(prime_bound=bound, maximum_modulus=max_product,
                counts=dict(counts), mixed_count_distribution=dict(distribution))


def check_local_sextic(bound=101):
    ps = primes(bound)
    counts = Counter()
    witnesses = {}
    for p in ps:
        for q in ps:
            if p == q:
                continue
            m, n = p-1, q-1
            # Direct enumeration of exponent pairs; no residue logs or gcd
            # criterion is used to decide actual kernel cyclicity.
            for e in range(6):
                if e*m % 6:
                    continue
                for f in range(6):
                    if f*n % 6 or math.gcd(e, f, 6) != 1:
                        continue
                    odd = (e*(m//2)+f*(n//2)) % 6 == 3
                    if not odd:
                        continue
                    size = maximum = 0
                    for x in range(m):
                        for y in range(n):
                            if (e*x+f*y) % 6 == 0:
                                size += 1
                                maximum = max(maximum, math.lcm(m//math.gcd(x,m), n//math.gcd(y,n)))
                    assert size == m*n//6
                    actual = maximum == size
                    u, v = valuation(m, 3), valuation(n, 3)
                    pred = 6 % math.gcd(m, n) == 0
                    if u and v and u != v:
                        pred = pred and ((6//math.gcd(e if u < v else f, 6)) % 3 == 0)
                    assert actual == pred, (p, q, e, f)
                    counts['odd_sextic_characters'] += 1
                    counts['cyclic_kernels' if actual else 'noncyclic_kernels'] += 1
                    if e == 3 and f in (2, 4):
                        assert p % 4 == 3 and q % 3 == 1
                        assert actual == (math.gcd(m//2, n//3) == 1)
                        counts['separated_type'] += 1
                    if 6 % math.gcd(m,n) == 0 and not actual:
                        witnesses.setdefault('gcd_condition_alone_insufficient', dict(p=p,q=q,e=e,f=f,kernel_size=size,maximum_order=maximum))
    return dict(prime_bound=bound, counts=dict(counts), witnesses=witnesses)


def check_13q(bound=20000):
    lp = {pow(2, j, 13): j % 4 for j in range(12)}
    counts, classes = Counter(), Counter()
    for q in primes(bound):
        if q == 13:
            continue
        sums, sizes = [0]*4, [0]*4
        # Literal positive residues: no lifting formula is used to compute.
        for x in range(1, 13*q):
            if x % 13 and x % q:
                j = lp[x % 13]
                sums[j] += x
                sizes[j] += 1
        assert sizes == [3*(q-1)]*4
        F2 = [2*s-13*q*sizes[0] for s in sums]
        local_sums = [13, 13, 26, 26]
        shift = lp[q % 13]
        assert F2 == [2*q*(local_sums[j]-local_sums[(j-shift)%4]) for j in range(4)]
        counts['all_prime_lifts'] += 1
        if q > 3 and q % 3 == 2:
            counts['theorem_primes'] += 1
            classes[q % 13] += 1
            balanced = q % 13 in (1, 3, 7, 8, 9, 11)
            assert F2[0] == (0 if balanced else -26*q)
            assert all(v == 0 for v in F2) == (q % 13 in (1,3,9))
            counts['balanced' if balanced else 'unbalanced'] += 1
            if balanced and any(F2):
                assert F2 == [0, -26*q, 0, 26*q]
                assert (sums[0]-sums[2], sums[1]-sums[3]) == (0,-26*q)
                counts['balanced_not_coset_balanced'] += 1
            # Construct a generator and check both local orders plus gcd(a-1,N).
            lq = logs(q)
            b = lq.index(1)
            a = 3+13*((b-3)*pow(13,-1,q) % q)
            assert math.gcd(a-1,13*q) == 1
            H = orbit(a,13*q)
            assert len(H) == sizes[0] and sum(H) == sums[0]
            counts['constructed_generators'] += 1
        elif q == 3:
            assert F2 == [0]*4
            counts['exceptional_q3'] += 1
    return dict(prime_bound=bound, counts=dict(counts), mod13_class_counts=dict(classes))


@lru_cache(None)
def cyclotomic(n):
    """Exact monic cyclotomic polynomial via x^n-1 = product Phi_d."""
    p = [-1]+[0]*(n-1)+[1]
    for d in divisors(n):
        if d == n:
            continue
        b = cyclotomic(d)
        quotient = [0]*(len(p)-len(b)+1)
        for j in range(len(p)-len(b), -1, -1):
            c = p[j+len(b)-1]
            quotient[j] = c
            for k, v in enumerate(b):
                p[j+k] -= c*v
        assert not any(p)
        p = quotient
    return tuple(p)


def canonical(poly):
    b = cyclotomic(len(poly))
    p = list(poly)
    for j in range(len(p)-len(b), -1, -1):
        c = p[j+len(b)-1]
        if c:
            for k,v in enumerate(b):
                p[j+k] -= c*v
    return tuple(p[:len(b)-1])


def shifted(poly, r):
    L = len(poly)
    return [poly[(j-r)%L] for j in range(L)]


def check_arbitrary_triangles(bound=31):
    counts, local_orders = Counter(), set()
    ps = primes(bound)
    log = {p: logs(p) for p in ps}
    for p in ps:
        for q in ps:
            if p == q:
                continue
            P,Q = p-1,q-1
            L = math.lcm(P,Q)
            for e in range(1,P):
                alpha = [0]+[e*log[p][x]*(L//P) % L for x in range(1,p)]
                for f in range(1,Q):
                    beta = [0]+[f*log[q][y]*(L//Q) % L for y in range(1,q)]
                    T,R,B,D = ([0]*L for _ in range(4))
                    for n in range(1,p):
                        for y in range(1,q):
                            j = (alpha[n]+beta[y]) % L
                            if p*y < n*q:
                                T[j] += 1
                                if 2*n < p:
                                    B[j] += 1
                            else:
                                R[j] += 1
                            if y < n*pow(p,-1,q) % q:
                                D[j] += 1
                    assert canonical([x+y for x,y in zip(T,R)]) == (0,)*phi(L)
                    assert canonical(D) == canonical(shifted(T,alpha[(-q)%p]))
                    odd = (alpha[p-1]+beta[q-1]) % L != 0
                    assert canonical(T) == (canonical([2*x for x in B]) if odd else (0,)*phi(L))
                    counts['character_pairs'] += 1
                    counts['odd' if odd else 'even'] += 1
                    counts['p_greater_q' if p > q else 'p_less_q'] += 1
                    local_orders.add((P//math.gcd(e,P),Q//math.gcd(f,Q)))
    return dict(prime_bound=bound,counts=dict(counts),local_order_pairs=sorted(local_orders))


def check_examples_and_census():
    examples = {}
    for m,a,expected in [(689,3,[53742]*4),(767,42,[66729,65962,66729,67496]),
                          (85,14,[680,765,680,595])]:
        H = orbit(a,m)
        cosets = [{pow(2,j,m)*h % m for h in H} for j in range(4)]
        sums = list(map(sum,cosets))
        assert sums == expected
        assert len(set.union(*cosets)) == 4*len(H)
        examples[f'{m}:{a}'] = dict(order=len(H),coset_sums=sums)
    # Enumerate all subgroups, including locally trivial ones, at modulus 91.
    groups = {tuple(sorted(orbit(a,91))) for a in range(1,91) if math.gcd(a,91)==1}
    mixed = [H for H in groups if len(H)==12 and 90 not in H]
    assert len(mixed)==8 and sum(2*sum(H)==91*12 for H in mixed)==5
    examples['91'] = [dict(generator=min(a for a in H if len(orbit(a,91))==12),sum=sum(H)) for H in sorted(mixed)]
    with gzip.open(HERE/'data/subgroups.csv.gz','rt') as f:
        rows = list(csv.DictReader(f))
    # Compare all original fields with the archived census; extra fields are
    # checked by new direct coset computations, not inherited from the archive.
    reference = json.loads((HERE/'archive-reference.json').read_text())
    digest = hashlib.sha256()
    for row in rows:
        original = {k:row[k] for k in reference['fields']}
        digest.update((json.dumps(original,sort_keys=True,separators=(',',':'))+'\n').encode())
    assert len(rows)==reference['rows']==75090
    assert digest.hexdigest()==reference['canonical_rows_sha256']
    primitive = [r for r in rows if r['index']=='4' and r['annihilator']=='C4' and '1' not in r['local_type'].split(',')]
    assert all(int(r['sum']) % int(r['m']) == 0 for r in primitive)
    eligible = [r for r in rows if r['index']=='4' and r['category']=='mixed_balanced']
    assert len(eligible)==244
    assert sum(r['all_cosets_centered']=='1' for r in eligible)==143
    assert sum(r['all_cosets_centered']=='0' for r in eligible)==101
    return dict(examples=examples,archived_rows_matched=len(rows),primitive_cyclic_divisibility_cases=len(primitive))


def main():
    start = time.monotonic()
    result = dict(scope='Exact finite checks supporting separate mathematical proofs; no Lean run.')
    tasks = [('examples_and_census',check_examples_and_census),
             ('arbitrary_triangles',check_arbitrary_triangles),
             ('local_sextic',check_local_sextic),
             ('structure',check_structure),('quartic_13q',check_13q)]
    for name, fn in tasks:
        print('Starting '+name,flush=True)
        t = time.monotonic()
        result[name] = fn()
        result[name]['elapsed_seconds'] = round(time.monotonic()-t,3)
        print('Passed '+name,flush=True)
    result['peak_RSS_MiB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1048576 if sys.platform=='darwin' else 1024)
    assert result['peak_RSS_MiB'] < 1900
    result['elapsed_seconds'] = round(time.monotonic()-start,3)
    result['source_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (HERE/'verification-results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('arbitrary_triangles','examples_and_census')},indent=2))


if __name__ == '__main__':
    main()
