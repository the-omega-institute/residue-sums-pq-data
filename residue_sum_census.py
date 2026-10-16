"""Reproduce the exact census and check the residue-sum formulas, single-process.

Re-enumerates all even cyclic subgroups up to the requested bound, including those
excluded by gcd(a-1,pq)=1. Character values use integer coordinates in Z[i]
or twice-real/sqrt(3) coordinates for sixth roots; no floating point.
"""
import argparse
import csv
import io
import gzip
import hashlib
import json
import math
import time
import resource
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
OUT = DATA
I = ((1, 0), (0, 1), (-1, 0), (0, -1))
R6 = (2, 1, -1, -2, -1, 1)
J6 = (0, 1, 1, 0, -1, -1)

def mul(a, b):
    return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])

def primes_to(n):
    s = bytearray(b'\1')*(n+1)
    s[:2] = b'\0\0'
    for p in range(2, math.isqrt(n)+1):
        if s[p]:
            s[p*p::p] = b'\0'*((n-p*p)//p+1)
    return [p for p in range(3,n+1,2) if s[p]]

def phi(n):
    return sum(math.gcd(j,n)==1 for j in range(1,n+1))

def odd(n):
    return n // (n & -n)

def v2(n):
    return (n & -n).bit_length()-1

def logs(p):
    for g in range(2,p):
        a=[-1]*p
        x=1
        for j in range(p-1):
            if a[x]>=0: break
            a[x]=j
            x=x*g%p
        else:
            assert x==1
            return g,a
    raise AssertionError(p)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bound','--limit',type=int,default=10000)
    parser.add_argument('--output',type=Path,default=DATA)
    args=parser.parse_args()
    if args.bound < 15: parser.error('bound must be at least 15')
    OUT=args.output
    OUT.mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    rows=[]
    primes=primes_to(args.bound//3)
    pairs=sorted(((p,q) for i,p in enumerate(primes) for q in primes[i+1:] if p*q<=args.bound),key=lambda pq:pq[0]*pq[1])
    logcache={p:logs(p) for p in primes}
    counts=Counter(); checks=Counter(); idxbase=defaultdict(Counter); idxgroup=defaultdict(Counter)
    examples=[]; linkage=defaultdict(dict); special={}
    quarticgroups=defaultdict(Counter); quarticbases=defaultdict(Counter)
    quartic_cosets=defaultdict(Counter)
    refined_cosets=defaultdict(Counter)
    special_pairs={(15,2),(33,5),(35,4),(35,13),(39,29),(85,2),(85,42),(85,14),(185,39),(377,10),(689,56),(91,2),(91,11)}
    for pi,(p,q) in enumerate(pairs):
        m=p*q; P=p-1; Q=q-1
        gp,lp=logcache[p]; gq,lq=logcache[q]
        units=[n for n in range(1,m) if n%p and n%q]
        op={x:P//math.gcd(P,lp[x]) for x in range(1,p)}
        oq={x:Q//math.gcd(Q,lq[x]) for x in range(1,q)}
        moments={}
        def moment(d,e,f):
            key=(d,e,f)
            if key not in moments:
                hist=[0]*d; halfhist=[0]*d
                for n in units:
                    j=(e*lp[n%p]+f*lq[n%q])%d; hist[j]+=n
                    if 2*n<m: halfhist[j]+=1
                if d==4:
                    moments[key]=(hist[0]-hist[2],hist[1]-hist[3])
                elif d==6:
                    moments[key]=(sum(R6[j]*hist[j] for j in range(d)),sum(J6[j]*hist[j] for j in range(d)))
                elif d==2: moments[key]=hist[0]-hist[1]
                # Check the newly displayed relation to half-interval balance.
                j2=(e*lp[2]+f*lq[2])%d
                if d==2:
                    half=halfhist[0]-halfhist[1]
                    assert m*half==((1 if j2==0 else -1)-2)*moments[key]
                elif d==4:
                    half=(halfhist[0]-halfhist[2],halfhist[1]-halfhist[3])
                    factor=(I[j2][0]-2,-I[j2][1])
                    assert (m*half[0],m*half[1])==mul(factor,moments[key])
                else:
                    half=(sum(R6[j]*halfhist[j] for j in range(d)),
                          sum(J6[j]*halfhist[j] for j in range(d)))
                    ar,ai=moments[key]; br,bi=R6[j2]-4,-J6[j2]
                    assert (2*m*half[0],2*m*half[1])==(ar*br-3*ai*bi,ar*bi+ai*br)
                checks['half_interval_moment_relation']+=1
            return moments[key]
        # Check every quartic character, including noncyclic kernels and both
        # prime orientations, against the CRT and kernel structure formulas.
        quartics=[]
        for e in range(4):
            for f in range(4):
                if P*e%4 or Q*f%4 or math.gcd(e,f,4)!=1: continue
                quartics.append((e,f))
                isodd=(e*(P//2)+f*(Q//2))%4==2
                A=moment(4,e,f)
                if not isodd: assert A==(0,0); checks['even_quartic_moment']+=1
                kern=[n for n in units if (e*lp[n%p]+f*lq[n%q])%4==0]
                cyclic=max(math.lcm(op[n%p],oq[n%q]) for n in kern)==len(kern)
                if e and f:
                    assert sum(kern) % m == 0
                    checks['primitive_quartic_divisibility_all_kernels']+=1
                    if isodd: assert A != (0,0)
                    cp=[(0,0) if x==0 else I[e*lp[x]%4] for x in range(p)]
                    cq=[(0,0) if y==0 else I[f*lq[y]%4] for y in range(q)]
                    pref=[(0,0)]
                    for y in range(q): pref.append((pref[-1][0]+cq[y][0],pref[-1][1]+cq[y][1]))
                    inv=pow(p,-1,q); D=(0,0)
                    for x in range(1,p):
                        z=mul(cp[x],pref[x*inv%q]); D=(D[0]+z[0],D[1]+z[1])
                    target=mul(cq[p%q],D)
                    assert A==(m*target[0],m*target[1]); checks['CRT_primitive_quartic']+=1
                    if isodd:
                        B=(0,0)
                        for n in range(1,(p-1)//2+1):
                            z=mul(cp[n],pref[(n*q-1)//p+1])
                            B=(B[0]+z[0],B[1]+z[1])
                        z=mul(mul(cq[p%q],cp[(-q)%p]),B)
                        assert A==(2*m*z[0],2*m*z[1])
                        assert 2*sum(kern)-m*len(kern)==2*m*z[0]
                        checks['primitive_quartic_integer_deviation']+=1
                    if e%2 and f%2:
                        assert cyclic==(math.gcd(P//4,Q//4)==1)
                        assert isodd==({p%8,q%8}=={1,5})
                        checks['44_structure']+=1
                    else:
                        # Orient the quartic prime first.
                        r,s,er,lr,ls=(p,q,e,lp,lq) if e%2 else (q,p,f,lq,lp)
                        assert cyclic==(math.gcd((r-1)//2,s-1)==2)
                        assert isodd==((r%8==1 and s%4==3) or (r%8==5 and s%4==1))
                        eps=[0]+[1 if ls[y]%2==0 else -1 for y in range(1,s)]
                        E=[0]
                        for y in range(s): E.append(E[-1]+eps[y])
                        invr=pow(r,-1,s)
                        full=sum(I[er*lr[x]%4][0]*E[x*invr%s] for x in range(1,r))
                        if isodd:
                            assert full==2*sum(I[er*lr[x]%4][0]*E[x*invr%s] for x in range(1,(r-1)//2+1))
                            checks['42_half_sum']+=1
                        tri=(0,0); rev=(0,0)
                        for n in range(1,r):
                            c=I[er*lr[n]%4]; t=E[(n*s-1)//r+1]
                            tri=(tri[0]+c[0]*t,tri[1]+c[1]*t)
                        c=I[er*lr[(-s)%r]%4]
                        orientedD=(0,0)
                        for x in range(1,r):
                            cpx=I[er*lr[x]%4]; t=E[x*invr%s]
                            orientedD=(orientedD[0]+cpx[0]*t,orientedD[1]+cpx[1]*t)
                        assert orientedD==mul(c,tri)
                        pr=[(0,0)]
                        for n in range(r):
                            cpn=(0,0) if n==0 else I[er*lr[n]%4]
                            pr.append((pr[-1][0]+cpn[0],pr[-1][1]+cpn[1]))
                        for y in range(1,s):
                            t=pr[(y*r-1)//s+1]
                            rev=(rev[0]+eps[y]*t[0],rev[1]+eps[y]*t[1])
                        assert rev==(-tri[0],-tri[1]); checks['42_triangular_reciprocity']+=1
                        if r==5 and isodd and cyclic:
                            short=sum(eps[1:(s//5 if s%5 in (1,4) else 2*s//5)+1])
                            assert (short==0)==(full==0); checks['p5_short_sum']+=1
                        if r==13 and isodd and cyclic:
                            # Normalize quartic character by chi(2)=i.
                            rho=lambda x: I[((pow(lr[2],-1,4))*lr[x])%4][0]
                            normfull=sum(rho(x)*E[x*invr%s] for x in range(1,r))
                            assert normfull==2*(E[invr%s]+E[3*invr%s]-E[4*invr%s])
                            checks['p13_reduction']+=1
                        checks['42_structure']+=1
                else:
                    r,s,er,lr=(p,q,e,lp) if e else (q,p,f,lq)
                    Ar=(sum(x*I[er*lr[x]%4][0] for x in range(1,r)),sum(x*I[er*lr[x]%4][1] for x in range(1,r)))
                    z=I[er*lr[s%r]%4]; z=(1-z[0],-z[1]); z=mul(z,Ar)
                    assert A==(s*z[0],s*z[1]); checks['imprimitive_quartic']+=1
        # Every quadratic character: even moments, induced formulas, signs.
        for e,f in ((1,0),(0,1),(1,1)):
            A=moment(2,e,f)
            isodd=(e*(P//2)+f*(Q//2))%2==1
            if not isodd: assert A==0; checks['even_quadratic_moment']+=1
            if not e or not f:
                r,s,lr=(p,q,lp) if e else (q,p,lq)
                Ar=sum(x*(1 if lr[x]%2==0 else -1) for x in range(1,r))
                leg=1 if lr[s%r]%2==0 else -1
                assert A==s*(1-leg)*Ar; checks['imprimitive_quadratic']+=1
                if isodd: assert Ar<0; checks['negative_prime_quadratic']+=1
            elif isodd: assert A<0; checks['negative_primitive_quadratic']+=1
        # A cyclic subgroup is visited once: the first encountered generator
        # is its least positive generator, and all generators are then marked.
        cache=set()
        for a in units:
            u,v=op[a%p],oq[a%q]; k=math.lcm(u,v)
            if k%2 or a in cache: continue
            cycle=[]; x=1
            for j in range(1,k+1):
                x=x*a%m; cycle.append(x)
                if math.gcd(j,k)==1: cache.add(x)
            assert x==1 and len(set(cycle))==k
            gen=[x for j,x in enumerate(cycle,1) if math.gcd(j,k)==1]
            assert a==min(gen)
            S=sum(cycle); half=pow(a,k//2,m); d=P*Q//k; twice=2*S-m*k
            assert d%math.gcd(P,Q)==0
            signs=(half%p==p-1,half%q==q-1)
            assert signs==(v2(u)>=v2(v) and v2(u)>0,v2(v)>=v2(u) and v2(v)>0)
            direct=signs==(True,True)
            if direct: assert twice==0
            weight=len(gen); assert weight==phi(k)
            cat='direct_balanced' if direct else 'mixed_balanced' if twice==0 else 'mixed_unbalanced'
            counts['all_even_subgroups']+=1; counts['all_even_bases']+=weight
            counts['orbit_multiplications']+=k
            qualifies=a%p!=1 and a%q!=1
            if qualifies:
                assert S % m == 0
                checks['eligible_geometric_divisibility']+=1
                key=f'{m}:{a}'
                expected={'p':p,'q':q,'m':m,'generator':a,'order_p':u,'order_q':v,'k':k,'half_power':half,'half_mod_p':half%p,'half_mod_q':half%q,'sum':S,'twice_sum_minus_mk':twice,'balanced':int(twice==0),'generator_count':weight}
                row={'subgroup_id':key,**expected,'index':d,'category':cat,'annihilator':'','local_type':'','coset_sums':'','all_cosets_centered':''}
                rows.append(row)
                counts['eligible_subgroups']+=1; counts[cat]+=weight; counts[cat+'_subgroups']+=1
                idxbase[d][cat]+=weight; idxgroup[d][cat]+=1
                if not direct:
                    linkage[(m,u,v,half)].setdefault(twice==0,{'a':a,'S':S,'k':k,'d':d})
            checks['subgroup_pairing_sign_index']+=1
            if d==2:
                chars=[(e,f) for e,f in ((1,0),(0,1),(1,1)) if (e*lp[a%p]+f*lq[a%q])%2==0]
                assert len(chars)==1
                e,f=chars[0]; A=moment(2,e,f)
                assert twice==A
                if not direct:
                    balanced=((1 if lp[q%p]%2==0 else -1)==1) if (e,f)==(1,0) else ((1 if lq[p%q]%2==0 else -1)==1) if (e,f)==(0,1) else False
                    assert (twice==0)==balanced
                checks['index2']+=1
            elif d==4:
                chars=[(e,f) for e,f in quartics if (e*lp[a%p]+f*lq[a%q])%4==0]
                if chars:
                    assert len(chars)==2
                    for e,f in chars: assert twice==moment(4,e,f)[0]
                    checks['index4_cyclic']+=1
                    e,f=chars[0]
                    g=next(n for n in units if (e*lp[n%p]+f*lq[n%q])%4==1)
                    cosets=[{pow(g,j,m)*h % m for h in cycle} for j in range(4)]
                    assert len(set.union(*cosets))==P*Q
                    sums=[sum(C) for C in cosets]
                    all_centered=all(2*s==m*k for s in sums)
                    if not direct:
                        ar,ai=moment(4,e,f)
                        assert [2*s-m*k for s in sums]==[ar,ai,-ar,-ai]
                        assert all_centered==(ar==ai==0)
                        checks['index4_coset_pattern']+=1
                    elif direct: assert all_centered
                    if qualifies:
                        row['coset_sums']=';'.join(map(str,sums))
                        row['all_cosets_centered']=int(all_centered)
                    if qualifies and not direct and twice==0:
                        typ=','.join(map(str,sorted((4//math.gcd(e,4),4//math.gcd(f,4)))))
                        refined_cosets[typ]['all' if all_centered else 'not_all']+=1
                    checks['index4_direct_coset_summation']+=1
                    local_type=f'{4//math.gcd(e,4)},{4//math.gcd(f,4)}'
                    if qualifies:
                        row['annihilator']='C4'; row['local_type']=local_type
                        quartic_cosets[local_type]['all_cosets_centered' if moment(4,e,f)==(0,0) else 'some_coset_unbalanced']+=1
                        quarticgroups[local_type][cat]+=1; quarticbases[local_type][cat]+=weight
                else:
                    assert all(lp[n%p]%2==lq[n%q]%2==0 for n in cycle)
                    assert math.gcd(P//2,Q//2)==1 and twice<0
                    assert 2*twice==sum(moment(2,e,f) for e,f in ((1,0),(0,1),(1,1)))
                    checks['index4_biquadratic']+=1
                    remaining=set(units); cosets=[]
                    while remaining:
                        g=min(remaining)
                        C={g*h % m for h in cycle}
                        cosets.append(C); remaining-=C
                    assert len(cosets)==4
                    sums=list(map(sum,cosets))
                    assert not all(2*s==m*k for s in sums)
                    checks['index4_direct_coset_summation']+=1
                    if qualifies:
                        row['coset_sums']=';'.join(map(str,sums))
                        row['all_cosets_centered']=0
                        row['annihilator']='C2xC2'; row['local_type']='quadratic'
                        quarticgroups['C2xC2'][cat]+=1; quarticbases['C2xC2'][cat]+=weight
            elif d==6:
                chars=[(e,f) for e in range(6) for f in range(6) if P*e%6==Q*f%6==0 and math.gcd(e,f,6)==1 and (e*lp[a%p]+f*lq[a%q])%6==0]
                assert len(chars)==2
                if not direct:
                    for e,f in chars:
                        re2,im=moment(6,e,f); Aq=moment(2,e%2,f%2)
                        assert 3*twice==re2+Aq
                        if Aq and twice==0:
                            examples.append({'m':m,'a':a,'k':k,'S':S,'psi_exponents':[e,f],'primitive_roots':[gp,gq],'twice_real_Apsi':re2,'Apsi3':Aq,'original_hypotheses':qualifies})
                    checks['index6_mixed']+=1
                else:
                    for e,f in chars: assert moment(6,e,f)==(0,0)
                    checks['index6_direct']+=1
            for b in gen:
                if (m,b) in special_pairs:
                    vals=[]; x=1
                    for _ in range(k): x=x*b%m; vals.append(x)
                    special[f'{m}:{b}']={'p':p,'q':q,'a':b,'orders':[u,v],'k':k,'index':d,'half':half,'sum':S,'target':m*k//2,'cycle':vals}
        if pi%250==0: print(f'{pi+1}/{len(pairs)} moduli, {counts["all_even_subgroups"]} subgroups',flush=True)
        cover=sum((p-2)*(q-2)-(odd(p-1)-1)*(odd(q-1)-1) for p,q in pairs)
    assert cover==sum(counts[c] for c in ('direct_balanced','mixed_balanced','mixed_unbalanced'))
    allcover=sum((p-1)*(q-1)-odd(p-1)*odd(q-1) for p,q in pairs)
    assert allcover==counts['all_even_bases']
    both=[{'m':key[0],'orders':key[1:3],'half':key[3],'unbalanced':val[False],'balanced':val[True]} for key,val in linkage.items() if len(val)==2]
    both.sort(key=lambda r:(r['m'],r['orders'],r['half']))
    result={'scope':'all distinct odd-prime products pq<=bound, all unit bases of even order; eligible census regenerated','prime_products':len(pairs),'counts':dict(counts),'checks':dict(checks),'CRT_original_base_coverage':cover,'CRT_all_unit_even_base_coverage':allcover,'index_base_counts':dict(idxbase),'index_subgroup_counts':dict(idxgroup),'linkage_classes_with_both_outcomes':len(both),'smallest_linkage_comparison':both[0] if both else None,'smallest_nonzero_index6_cancellation':examples[0] if examples else None,'explicit_examples':special,'bound':args.bound,'quartic_subgroup_counts':dict(quarticgroups),'quartic_base_counts':dict(quarticbases),'quartic_coset_counts':dict(quartic_cosets),'elapsed_seconds':round(time.monotonic()-start,2)}
    # An independent count enumerates local orders rather than residue cycles.
    def divisors(n): return [d for d in range(1,n+1) if n%d==0]
    expected_groups=sum(phi(math.gcd(u,v)) for p,q in pairs
                        for u in divisors(p-1) if u>1
                        for v in divisors(q-1) if v>1 and math.lcm(u,v)%2==0)
    assert expected_groups==len(rows)
    classes=Counter((r['m'],r['order_p'],r['order_q']) for r in rows)
    assert all(n==phi(math.gcd(u,v)) for (_,u,v),n in classes.items())
    result['refined_mixed_balanced_cosets']=dict(refined_cosets)
    if args.bound==10000:
        assert dict(refined_cosets['1,4'])=={'all':143,'not_all':64}
        assert dict(refined_cosets['2,4'])=={'not_all':28}
        assert dict(refined_cosets['4,4'])=={'not_all':9}
    all_expected_groups=sum(phi(math.gcd(u,v)) for p,q in pairs
                            for u in divisors(p-1) for v in divisors(q-1)
                            if math.lcm(u,v)%2==0)
    assert all_expected_groups==counts['all_even_subgroups']
    result['independent_all_even_subgroup_coverage']=all_expected_groups
    result['independent_subgroup_coverage']=expected_groups
    result['local_order_classes_checked']=len(classes)
    categories=('direct_balanced','mixed_balanced','mixed_unbalanced')
    for typ in quarticgroups:
        for cat in categories:
            assert sum(r['category']==cat and r['local_type']==('quadratic' if typ=='C2xC2' else typ)
                       for r in rows if r['index']==4)==quarticgroups[typ][cat]
    assert sum(sum(v.values()) for v in quarticgroups.values())==sum(idxgroup[4].values())
    if args.bound==10000:
        assert len(pairs)==1932 and len(rows)==75090 and cover==6183506
        assert [counts[c] for c in categories]==[1311354,817158,4054994]
        assert [counts[c+'_subgroups'] for c in categories]==[21031,11988,42071]
        expected_bases={2:[309080,442802,996532],4:[253655,81414,694016],
                        6:[143181,60058,601826],8:[77460,19818,239760]}
        for d,values in expected_bases.items():assert [idxbase[d][c] for c in categories]==values
    result['elapsed_seconds']=round(time.monotonic()-start,2)
    rows.sort(key=lambda r:(r['m'],r['generator']))
    textbuffer=io.StringIO(newline='')
    writer=csv.DictWriter(textbuffer,fieldnames=list(rows[0]))
    writer.writeheader();writer.writerows(rows)
    # A zero timestamp and no original filename make the gzip bytes reproducible.
    (OUT/'subgroups.csv.gz').write_bytes(gzip.compress(textbuffer.getvalue().encode(),mtime=0))
    for name,source in [('index-subgroups.csv',idxgroup),('index-bases.csv',idxbase),
                        ('quartic-subgroups.csv',quarticgroups),('quartic-bases.csv',quarticbases)]:
        with (OUT/name).open('w',newline='') as f:
            writer=csv.writer(f);writer.writerow(['index' if name.startswith('index') else 'local_type',*categories,'total'])
            for key in sorted(source):
                values=[source[key][c] for c in categories];writer.writerow([key,*values,sum(values)])
    (OUT/'examples.json').write_text(json.dumps(special,indent=2)+'\n')
    result.pop('explicit_examples')
    result['peak_RSS_MiB']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/(1048576 if sys.platform=='darwin' else 1024)
    assert result['peak_RSS_MiB']<1900
    result['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (OUT/'checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'bound':args.bound,'prime_products':len(pairs),'eligible_subgroups':len(rows),
                      'base_counts':{c:counts[c] for c in categories},'quartic_subgroup_counts':quarticgroups,
                      'elapsed_seconds':result['elapsed_seconds']},indent=2),flush=True)

if __name__=='__main__': main()
