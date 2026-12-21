#!/usr/bin/env python3
"""Sorted-interval seven-block audit. --quick omits both production cases.
Requires g++, libgmp development headers. No external source files are imported.
"""
import argparse, itertools, json, math, pathlib, subprocess, tempfile, time
if not __debug__:raise RuntimeError('Assertions must be enabled')
R=2358909599867980429759
EXPECTED77={1501323735300822106111,2251985602951233159167,3377978404426849738751,3878949339164573695999,5066967606640274608127,14161308665403899805439,20490019358156984197119,20986250691315293487103,31409924400099820945407,46105208852449872616425,47114886600149731418111,48416316479244174475263,60293594831897860505599,61839537481760725976859,90440392247846790758399,91216589694186089807871,95076778174561056980991,103074541080023859724287,105233983522527929888767,107667548612297604198015,114268063157283033186303,120587189663795721011199,142615167261841585471487,147854550577439832014847,148419271291171530342399,149194495628619415220223}
def trace(n):
    total=0
    for j in range(7):
        while n%2:n=(3*n+1)//2;total+=1
        while n%2==0:n//=2
    return total,n

def validate(text,h,k,t,expected):
    rows=[tuple(map(int,line.split())) for line in text.splitlines()]
    assert len(rows)==len(set(rows))==expected
    for row in rows:
        z,*v=row;a=v[:6];b=v[6:12];L,m=v[12:]
        assert 0<z<=2**h and z%2==0 and a==sorted(set(a)) and a[0]>0 and a[-1]<k
        assert min(b)>0 and m==L+sum(b)
        assert L==(t-1000*h+1000*(sum(b)+1)+584)//585
        mod=2**m;acc=0;B=0
        for aa,bb in zip(a,b):
            acc+=((2**bb-1)*2**(aa+B)*pow(3**aa,-1,mod));B+=bb
        assert (z+acc)%mod==0
    seeds={row[0]-1 for row in rows}
    high={n for n in seeds if (lambda q:q[0]<=k and (q[1]+1)**1000>=2**t)(trace(n))}
    return rows,seeds,high

def small_exhaustive(h,k,t):
    e=(1000*h+585*k-7000-t)//1000;rows=set()
    for b in itertools.product(range(1,e+2),repeat=6):
        if sum(b)>6+e:continue
        L=(t-1000*h+1000*(sum(b)+1)+584)//585;m=L+sum(b);mod=2**m
        for a in itertools.combinations(range(1,k),6):
            acc=B=0
            for aa,bb in zip(a,b):
                acc+=(2**bb-1)*2**(aa+B)*pow(3**aa,-1,mod);B+=bb
            z=-acc%mod
            if 0<z<=2**h:rows.add((z,*a,*b,L,m))
    return rows

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--quick',action='store_true');ap.add_argument('--existing',type=pathlib.Path,help='validate previously generated independent-*.txt files instead of regenerating');args=ap.parse_args()
    here=pathlib.Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(prefix='seven-sorted-') as wd:
        exe=pathlib.Path(wd)/'check'
        if not args.existing:subprocess.run(['g++','-O3','-std=c++17',str(here/'independent_seven.cpp'),'-lgmpxx','-lgmp','-o',str(exe)],check=True)
        cases=[(14,21,18000,31,'small'),(144,169,234000,224,'144')]
        if not args.quick:cases +=[(77,109,126300,26,'77'),(130,179,224025,0,'130')]
        for h,k,t,count,name in cases:
            ts=time.monotonic()
            if args.existing:txt=(args.existing/f'independent-{name}.txt').read_text()
            else:txt=subprocess.run([str(exe),str(h),str(k),str(t)],check=True,capture_output=True,text=True).stdout
            rows,seeds,high=validate(txt,h,k,t,count)
            if h==14:
                complete=small_exhaustive(h,k,t);assert set(rows)==complete
                direct={n for n in range(1,2**h,2) if (lambda q:q[0]<=k and (q[1]+1)**1000>=2**t)(trace(n))};assert direct==high
                try:assert set(rows[:-1])==complete
                except AssertionError:pass
                else:raise AssertionError('Missing-record negative control failed')
            elif h==144:assert len(high)==28 and 11284775176484079497909994705101348621254655 in high
            elif h==77:
                assert seeds==EXPECTED77 and len(high)==3
                drops=[]
                for n in seeds:
                    x=n;s=0
                    while x>R:x=(3*x+1)//2 if x%2 else x//2;s+=1;assert s<=498
                    drops.append(s)
                assert max(drops)==498
            print(json.dumps({'h':h,'k':k,'t_milli':t,'modular_records':len(rows),'distinct_seeds':len(seeds),'actual_high':len(high),'seconds':round(time.monotonic()-ts,3)}))
    print('PASS: independent sorted-interval seven-block checks; external score caps remain assumptions.')
if __name__=='__main__':main()
