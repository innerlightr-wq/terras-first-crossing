#!/usr/bin/env python3
"""Replay the 7-rise endpoint computations and run independent controls.
Python 3.9+, g++ with __uint128_t, and OpenMP. No third-party packages.
"""
import itertools
import math
import os
from pathlib import Path
import subprocess
import tempfile

if not __debug__:
    raise RuntimeError("Do not disable assertions")
here=Path(__file__).resolve().parent
R=2358909599867980429759


def trace(n):
    """Return S7, first 6 cumulative odd counts, 6 descents and last endpoint."""
    assert n>=1 and n%2
    a,b=[],[]
    S=0
    for j in range(7):
        while n%2:
            S+=1
            n=(3*n+1)//2
        e=0
        while n%2==0:
            n//=2
            e+=1
        if j<6:
            a.append(S)
            b.append(e)
    return S,tuple(a),tuple(b),n


def check_residue(H,K,T,record):
    z,a,b,L,m=record
    assert len(a)==len(b)==6 and 0<z<=2**H and z%2==0
    assert 0<a[0]<a[1]<a[2]<a[3]<a[4]<a[5]<K and min(b)>=1
    assert L==-( (H*1000-T-1000*(sum(b)+1))//585 )<=K
    assert m==sum(b)+L
    # Compute inverse in the order of individual even positions, without
    # a table of powers of 2/3 or accumulation in a machine word.
    acc=0
    evens=0
    for A,B in zip(a,b):
        for _ in range(B):
            acc+=(1<<(A+evens))*pow(3**A,-1,2**m)
            evens+=1
    assert (-acc)%2**m==z


def experiment(exe,H,K,T,patterns,entries,expect):
    out=subprocess.run([str(exe),str(H),str(K),str(T)],check=True,
                text=True,capture_output=True,
                env={**os.environ,'OMP_NUM_THREADS':os.getenv('OMP_NUM_THREADS','4')})
    lines=out.stdout.splitlines()
    E=(H*1000+585*K-7000-T)//1000
    assert math.comb(6+E,6)==patterns
    assert patterns*math.comb(K-4,3)==entries
    assert f'descent patterns={patterns}\n' in out.stderr
    assert f'entries each side {entries},' in out.stderr
    records=set()
    for line in lines:
        fields=line.split()
        z=int(fields[0],16)
        a=tuple(map(int,fields[1:7]))
        b=tuple(map(int,fields[7:13]))
        L,m=map(int,fields[13:])
        row=(z,a,b,L,m)
        check_residue(H,K,T,row)
        records.add(row)
    assert len(records)==len(lines)==expect
    genuine=[]
    for n in sorted({z-1 for z,*_ in records}):
        S,a,b,y=trace(n)
        if S<=K and (y+1)**1000>=2**T:
            genuine.append(n)
    print(f'H={H} K={K} T={T}/1000 patterns={patterns} list_entries_each={entries}'
          f' modular_records={expect} actual_high_endpoints={len(genuine)}')
    return records,genuine


def small_controls(out,H,K,T):
    rec,genuine=out
    # Complete direct enumeration of every odd seed below 2^H, without
    # modular reconstruction or assuming the high-start height recurrence.
    direct=[]
    for n in range(1,2**H,2):
        S,a,b,y=trace(n)
        if S<=K and (y+1)**1000>=2**T:
            direct.append(n)
    # All actual high endpoints in these two controls have a sufficient
    # start amplitude for the strict height bound to hold numerically.
    assert direct==genuine,(direct,genuine)
    # Exhaustively check every six-element subset rather than splitting
    # it into two triples, with Python arbitrary-precision congruences.
    E=(H*1000+585*K-7000-T)//1000
    all_hits=set()
    for b in itertools.product(range(1,E+2),repeat=6):
        if sum(b)>6+E:
            continue
        L=(T-H*1000+1000*(1+sum(b))+584)//585
        m=L+sum(b)
        weights=[(1<<j)*pow(3**j,-1,2**m) for j in range(K)]
        coeff=[(2**b[j]-1)*2**sum(b[:j]) for j in range(6)]
        for a in itertools.combinations(range(1,K),6):
            z=-sum(c*weights[t] for c,t in zip(coeff,a))%2**m
            if 0<z<=2**H:
                all_hits.add((z,a,b,L,m))
    assert all_hits==rec
    print(f'  direct scan and six-index enumeration agree ({2**(H-1)} seeds)')


def main():
    with tempfile.TemporaryDirectory(prefix='endpoint7-') as work:
        exe=Path(work)/'endpoint7'
        subprocess.run([os.getenv('CXX','g++'),'-std=c++17','-Wall','-O3',
                        '-fopenmp','-o',str(exe),str(here/'endpoint7.cpp')],check=True)
        for params in [(14,21,18000,7,4760,31),(14,23,20000,1,969,5)]:
            small_controls(experiment(exe,*params),*params[:3])
        experiment(exe,120,143,196000,1,437989,36)
        _,genuine=experiment(exe,144,169,234000,7,5145910,224)
        # A known true high endpoint found in a preliminary search,
        # independently checked by forward iteration in every replay.
        planted=11284775176484079497909994705101348621254655
        S,_,_,end=trace(planted)
        assert 0<planted<2**144 and S==169 and end+1>=2**234
        assert planted in genuine and len(genuine)==28
        print('  high-limb positive control recovered')
        rec,genuine=experiment(exe,77,109,126300,1716,321681360,26)
        assert len(genuine)==3
        ns=sorted({row[0]-1 for row in rec})
        assert len(ns)==26
        drops=[]
        for n in ns:
            y=n
            for i in range(499):
                if y<=R:
                    break
                y=(3*y+1)//2 if y%2 else y//2
            assert y<=R
            drops.append(i)
            print(f'  n={n} below_or_at_R_by={i} state={y} high={int(n in genuine)}')
        assert max(drops)==498
        experiment(exe,130,179,224025,84,73749900,0)
        print('PASS. Assumes external seven-rise caps and the supplied crossing reduction.')


if __name__=='__main__':
    main()

