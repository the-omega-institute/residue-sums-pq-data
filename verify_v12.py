"""Exact checks for the v12 verification additions; Python >=3.9, standard library only.

Run: python3 -B verify_v12.py
All ranges are inclusive. Integer pairs represent Gaussian or sixth-root
integers. No floating-point character arithmetic or number-field class-group
calculation is used. Class-number norms use the separately cited classical
formula; they are not independent computations of ideal class groups.
"""
import hashlib
import json
import math
import platform
import time
from collections import Counter
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
I = [(1, 0), (0, 1), (-1, 0), (0, -1)]
Z = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]


def primes(bound):
    return [p for p in range(3, bound + 1, 2)
            if all(p % d for d in range(3, math.isqrt(p) + 1, 2))]


@lru_cache(None)
def logs(p):
    factors = [d for d in range(2, p) if (p-1) % d == 0
               and all(d % j for j in range(2, math.isqrt(d)+1))]
    g = next(g for g in range(2, p)
             if all(pow(g, (p-1)//d, p) != 1 for d in factors))
    out = {pow(g, j, p): j for j in range(p-1)}
    assert len(out) == p-1
    return g, out


def orbit(a, n):
    out, x = [], 1
    while True:
        out.append(x)
        x = x*a % n
        if x == 1:
            return out


def local_sums(p, d):
    g, log = logs(p)
    return g, [sum(x for x in log if log[x] % d == j) for j in range(d)]


def lifted_sums(r, q, d):
    """Literal enumeration of positive unit representatives, no lift formula."""
    log = logs(r)[1]
    out = [0]*d
    for n in range(1, r*q):
        if n % r and n % q:
            out[log[n % r] % d] += n
    return out


def check_general_lift(bound=43):
    c = Counter()
    for r in primes(bound):
        for d in range(1, r):
            if (r-1) % d:
                continue
            _, sums = local_sums(r, d)
            t = (r-1)//d
            for q in primes(bound):
                if q == r:
                    continue
                actual = lifted_sums(r, q, d)
                shift = logs(r)[1][q % r] % d
                for j in range(d):
                    assert 2*actual[j]-r*q*t*(q-1) == 2*q*(sums[j]-sums[(j-shift) % d])
                    c['cosets'] += 1
                c['subgroup_prime_pairs'] += 1
    return dict(prime_bound=bound, counts=dict(c))


def check_A(r_bound=500, q_bound=200):
    c, rows = Counter(), []
    for r in primes(r_bound):
        if r <= 5 or r % 8 != 5:
            continue
        t = (r-1)//4
        g, sums = local_sums(r, 4)
        assert all(s % r == 0 for s in sums)
        u, v = 2*sums[0]//r-t, 2*sums[1]//r-t
        assert u % 2 == v % 2 == 1 and u and v
        assert sums == [sums[0], sums[1], r*t-sums[0], r*t-sums[1]]
        # Direct first moment with normalized local character.
        log = logs(r)[1]
        moment = [sum(x*I[log[x] % 4][k] for x in log) for k in range(2)]
        assert moment == [r*u, r*v]
        rows.append(dict(r=r, generator=g, u=u, v=v, local_sums=sums,
                         balanced_density='1/2' if abs(u)==abs(v) else '1/4'))
        for q in primes(q_bound):
            if q == r:
                continue
            actual = lifted_sums(r, q, 4)
            shift = log[q % r] % 4
            dev2 = [2*s-r*q*t*(q-1) for s in actual]
            assert dev2 == [2*q*(sums[j]-sums[(j-shift) % 4]) for j in range(4)]
            assert dev2[0] == r*q*[0, u+v, 2*u, u-v][shift]
            assert (not any(dev2)) == (shift == 0)
            c['all_lifts'] += 1
            if math.gcd(t,q-1) == 1:
                b = logs(q)[0]
                a = pow(g,4,r)+r*((b-pow(g,4,r))*pow(r,-1,q) % q)
                H = orbit(a,r*q)
                assert len(H) == t*(q-1) and sum(H) == actual[0]
                assert math.gcd(a-1,r*q) == 1 and r*q-1 not in H
                balanced = shift == 0 or (u == v and shift == 3) or (u == -v and shift == 1)
                assert (dev2[0] == 0) == balanced
                c['eligible_lifts'] += 1
                c['eligible_balanced'] += balanced
                c['eligible_all_cosets_centered'] += not any(dev2)
        # Finite CRT residue count underlying the fixed-r density proof.
        factors = [p for p in primes(t) if t % p == 0]
        rad = math.prod(factors)
        admissible = [a for a in range(rad) if math.gcd(a,rad)==1
                      and all(a % p != 1 for p in factors)]
        # For every admissible residue modulo rad(t), CRT allows all r-1
        # nonzero residues modulo r, exactly t in each quartic class.
        assert math.gcd(rad,r) == 1 and admissible
        assert Counter(j % 4 for j in log.values()) == {j:t for j in range(4)}
        c['local_conductors'] += 1
        c['density_admissible_residue_classes'] += len(admissible)*(r-1)
    return dict(r_bound=r_bound,q_bound=q_bound,counts=dict(c),local_data=rows)


def check_B(bound=10000):
    c, examples = Counter(), {}
    ps = primes(bound//3)
    for i,p in enumerate(ps):
        for q in ps[i+1:]:
            n = p*q
            if n > bound:
                break
            lp,lq = logs(p)[1], logs(q)[1]
            for e in (1,2,3):
                if e*(p-1) % 4:
                    continue
                for f in (1,2,3):
                    if f*(q-1) % 4 or math.gcd(e,f,4) != 1:
                        continue
                    if (e*(p-1)//2+f*(q-1)//2) % 4 != 2:
                        continue
                    sums, sizes, ordermax = [0]*4, [0]*4, 0
                    for a in range(1,n):
                        if a % p and a % q:
                            ep,eq = lp[a % p],lq[a % q]
                            j = (e*ep+f*eq) % 4
                            sums[j] += a
                            sizes[j] += 1
                            if j == 0:
                                ordermax = max(ordermax,math.lcm((p-1)//math.gcd(ep,p-1),
                                                                (q-1)//math.gcd(eq,q-1)))
                    k = (p-1)*(q-1)//4
                    assert sizes == [k]*4 and k % 2 == 0
                    dev = [s-n*k//2 for s in sums]
                    assert all(d % n == 0 for d in dev)
                    x,y = dev[0]//n,dev[1]//n
                    assert dev == [n*x,n*y,-n*x,-n*y]
                    A = [sums[0]-sums[2],sums[1]-sums[3]]
                    assert A == [2*n*x,2*n*y] and (x or y)
                    hminus_formula = 2*(x*x+y*y)
                    if math.isqrt(hminus_formula//2)**2 != hminus_formula//2:
                        assert all(dev)
                        c['norm_obstruction'] += 1
                    if x == 0:
                        assert sum(d==0 for d in dev) == 2 and hminus_formula==2*y*y
                        c['centered_kernel_character_cases'] += 1
                    c['primitive_odd_characters'] += 1
                    c['cyclic_character_cases' if ordermax==k else 'noncyclic_character_cases'] += 1
                    if p == 5 and q % 4 == 1 and e == 1 and f == 2:
                        if x == 0:
                            assert q % 20 in (1,17)
                        if q % 20 in (9,13):
                            end = q//5 if q % 20 == 9 else 2*q//5
                            assert end % 2 == 1 and x != 0
                        c['p5_parity_cases'] += 1
                    if (p,q,e,f) in [(5,17,1,2),(5,37,1,2)]:
                        examples[str(n)] = dict(local_exponents=[e,f],x=x,y=y,
                            coset_sums=sums,relative_class_number_from_formula=hminus_formula)
    assert examples['85']['x']==0 and examples['85']['y']==1
    assert examples['185']['x']==-2 and examples['185']['y']==1
    assert c['primitive_odd_characters']==2346
    assert c['noncyclic_character_cases']==398
    assert c['noncyclic_character_cases'] % 2 == 0
    assert c['cyclic_character_cases'] % 2 == 0
    assert c['centered_kernel_character_cases'] % 2 == 0
    # Each index-four kernel has exactly two faithful characters, conjugate
    # to one another; cyclicity and centering are invariant under conjugation.
    c['distinct_kernels'] = c['primitive_odd_characters'] // 2
    c['distinct_centered_kernels'] = c['centered_kernel_character_cases'] // 2
    c['distinct_cyclic_kernels'] = c['cyclic_character_cases'] // 2
    c['distinct_noncyclic_kernels'] = c['noncyclic_character_cases'] // 2
    return dict(modulus_bound=bound,counts=dict(c),examples=examples,
        class_group_calculation_performed=False)


def check_C(bound=5000):
    c, classes = Counter(), Counter()
    log = {pow(2,j,19):j for j in range(18)}
    local = [sum(x for x in log if log[x] % 6 == j) for j in range(6)]
    assert local == [19,19,19,38,38,38]
    assert [sum(local[j]*Z[j][k] for j in range(6)) for k in range(2)] == [0,-38]
    assert sum(local[j]*(-1)**j for j in range(6)) == -19
    for q in primes(bound):
        if q <= 3 or q % 3 != 2:
            continue
        n = 19*q
        # Independent literal representative enumeration in the specified
        # chi(2)=zeta normalization (logs(19) also selects 2).
        sums = lifted_sums(19,q,6)
        shift = log[q % 19] % 6
        dev = [s-n*3*(q-1)//2 for s in sums]
        assert dev == [q*(local[j]-local[(j-shift)%6]) for j in range(6)]
        assert dev[0] == (0 if shift in (0,4,5) else -n)
        assert (not any(dev)) == (shift==0)
        b = logs(q)[0]
        a = 7+19*((b-7)*pow(19,-1,q) % q)
        H = orbit(a,n)
        assert len(H)==3*(q-1) and sum(H)==sums[0]
        assert math.gcd(a-1,n)==1 and n-1 not in H
        A = [sum(sums[j]*Z[j][k] for j in range(6)) for k in range(2)]
        A3 = sum(sums[j]*(-1)**j for j in range(6))
        assert 6*dev[0] == 2*A[0]+A[1]+A3
        if shift == 5:
            assert A == [38*q,-38*q] and A3 == -38*q
            assert dev == [n*x for x in (0,0,-1,0,0,1)]
            c['nonzero_cancellation'] += 1
        if q % 57 == 29:
            assert shift==5
            c['q_29_mod_57'] += 1
        c['theorem_primes'] += 1
        classes[shift] += 1
    H = orbit(11,551)
    assert len(H)==84 and sum(H)==23142
    return dict(prime_bound=bound,counts=dict(c),sextic_class_counts=dict(classes),
                example_551=dict(generator=11,order=len(H),sum=sum(H)))


def main():
    started = time.monotonic()
    out = dict(python=platform.python_version(),arithmetic='Exact integers and integer pairs',
               source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    for name,fn in [('general_lift',check_general_lift),('A',check_A),('B',check_B),('C',check_C)]:
        print('Checking '+name,flush=True)
        out[name] = fn()
        print('Passed '+name+': '+str(out[name].get('counts')),flush=True)
    out['elapsed_seconds'] = round(time.monotonic()-started,3)
    (HERE/'v12-results.json').write_text(json.dumps(out,indent=2)+'\n')
    print('All v12 checks passed.',flush=True)


if __name__ == '__main__':
    main()
