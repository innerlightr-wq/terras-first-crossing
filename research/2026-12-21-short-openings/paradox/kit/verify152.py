#!/usr/bin/env python3
"""Conditional closing check for the 152-rise case.
An input hypothesis is that six small starts are linked by p forward and
5-p backward singleton rises, with extreme missing excursion between them.
No arithmetic beyond exact integers. Use python3 without optimization.
"""
from collections import Counter
if not __debug__: raise RuntimeError
N=28*10**18
M=2**80-1
R=2**67-1
TOP=2**65
BASE=10**6
TARGET=5050000
L=4050000  # 4.24722 - .0036 - .190 - .001 > 4.05
POW=[3**i for i in range(70)]
B=1<<61
STEPS=20000
tested=Counter()
seen=set()
bad=[]
def ceil(a,b): return (a+b-1)//b

def process(r,mod,score):
    # If the six normalized contributions are at most score/BASE,
    # a necessary condition is n/N < (score/BASE - 1)/4.05.
    x=N+1+((r-N-1)%mod)
    end=min(TOP,N*(score-BASE)//L+1)
    tested['progressions']+=1
    if x>=end:return
    tested['nonempty']+=1
    tested['max_per_prog']=max(tested['max_per_prog'],1+(end-1-x)//mod)
    for n in range(x,end,mod):
        if n in seen:continue
        seen.add(n)
        assert n&1 and n>N
        v=n
        for k in range(1,STEPS+1):
            v=((3*v+1) if v&1 else v)//2
            if v<n:break
        else:
            bad.append(n); print('unresolved',n,flush=True)
        tested['max_steps']=max(k,tested['max_steps'])
def pre(Remain,Suffix,Done,P,H,C):
    # x=(Pn+C)/H with P a power of 3 and H a power of 2.
    assert P>=H
    top=Done+ceil(BASE*H,P)+(Remain+Suffix)*BASE
    if top<=TARGET:return
    if 2*H>=B or Remain==0:
        m=2*H
        r=((H-C)*pow(P,-1,m))%m
        if m>=B or Suffix==0:
            process(r,m,top)
        else:
            back(Suffix,Done+ceil(BASE*H,P),1,1,0,m,r)
        return
    for a in range(1,69):
        A=POW[a]
        t=A-(1<<a)
        plus=Done+ceil(BASE*H*t,P*A)
        PP=P*A
        CC=A*C+t*H
        HH=H<<a
        b=(PP//HH).bit_length()-1
        while b>=1:
            h=HH<<b
            if plus+ceil(BASE*h,PP)+(Remain-1+Suffix)*BASE<=TARGET:break
            pre(Remain-1,Suffix,plus,PP,h,CC)
            b-=1
def back(Remain,Done,P,H,C,m,r):
    # x=(H(n+1)-C)/P. Require integrality by n+1=C/H mod P.
    top=Done+Remain*BASE
    if top<=TARGET:return
    if m*P>=B or Remain==0:
        z=((C*pow(H,-1,P)-1-r)*pow(m,-1,P))%P
        process(r+m*z,m*P,top)
        return
    for a in range(1,69):
        A=POW[a]
        t=A-(1<<a)
        PP=P*A
        hh=H<<a
        b=max(1,(PP//hh).bit_length())
        h=hh<<b
        assert h>PP
        while True:
            plus=Done+ceil(BASE*t*P,h)
            if plus+(Remain-1)*BASE<=TARGET:break
            back(Remain-1,plus,PP,h,(C<<(a+b))+t*P,m,r)
            h*=2;b+=1
if __name__=='__main__':
    # In the six-start case the second longest piece may have 74 rises.
    D4 = 4587292
    W = 323573663652278408
    assert (152-6+2)//2==74 and (152-7+2)//2==73
    assert D4+80-73+ceil(117*D4,200)==7270865
    assert W+10**9+6*7270865<397560349370386783
    assert 20*N<2**69 and 5*N*100<405*TOP
    assert 152*N*10**4<36*M
    assert 1000*N<190*R
    assert 5*5001<N
    assert 424722-360-19000-100>405000
    for p in range(6):
        tested.clear()
        pre(p,5-p,0,1,1,0)
        print('forward',p,'backward',5-p,'seeds cumulative',len(seen),'stats',dict(tested),flush=True)
    print('undecided',len(bad))
    assert len(seen)==126373
    assert {28054437549924383103,28126495143962311039,28270610332038166911} <= seen
    assert not bad
