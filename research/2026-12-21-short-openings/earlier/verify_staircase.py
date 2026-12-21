#!/usr/bin/env python3
"""Verify the record-jump and conditional count comparisons.
Run with Python 3.9+ without -O. No packages needed.
The reported 152-branch hypotheses are inputs, not outputs.
"""
from fractions import Fraction as F
from math import gcd
if not __debug__:
    raise RuntimeError('Enable assertions.')

N = 28*10**18
M = 2**80-1
def ln(v):
    # atanh expansion for log((v+1)/(v-1))
    x=F(1,v)
    s=2*sum(x**j/j for j in range(1,400,2))
    return s,s+2*x**401/(401*(1-x*x))

a,b=ln(3)
c,e=ln(2)
def pair(D):
    P,Q,p,q=1,0,0,1
    while Q+q<=D:
        r,s=P+p,Q+q
        if r*b<s*c:
            p,q=r,s
        else:
            assert r*a>s*e
            P,Q=r,s
    assert P*q-p*Q==1 and max(q,Q)<=D<q+Q
    assert P*a>Q*e and p*b<q*c
    return P,Q,p,q

def scaled(P,Q): return N*(P*a-Q*e), N*(P*b-Q*c)
def check_record(lo,hi,steps,lower):
    assert pair(lo)[:2]==pair(hi)[:2]==(steps,lo)
    assert pair(lo-1)[:2]!=(steps,lo)
    assert pair(hi+1)[:2]!=(steps,lo)
    l,h=scaled(steps,lo)
    assert F(lower)<l<h<F(lower)+F(1,10**6)
    print('D from',lo,'through',hi, 'k =',steps,'N L rounded down =',lower)
    return l,h

old=check_record(130441933147714940,397560349370386782,206745572560704147,'50.211590')
new=check_record(397560349370386783,4640282259296926455,630118245525664765,'4.247225')
# For 0<t<1, t < exp(t)-1 < t/(1-t)
assert old[0]/new[1]*(1-new[1]/N)>F('11.8222')
assert old[1]/new[0]/(1-old[1]/N)<F('11.8223')
print('Jump multiplier strictly between 11.8222 and 11.8223')

P,Q,p,q=pair(513000000000000000)
assert (P,Q,p,q)==(630118245525664765,397560349370386783,
                     423372672964960618,267118416222671843)
# Assume d<Q+q. If d<q the unimodular proof still applies.
lower_p=N*(q*c-p*b)
assert lower_p>F('45.96436')
# At most seven low rise starts including the seed, with endpoint >= n+1,
# gives six low contributions in the sum after cancellation.
upper=6+F(152*N,M)
assert upper<F('6.004')<min(2*new[0],new[0]+lower_p)
assert 2*Q>P and P-Q==232557896155277982
print('Conditional unique pair: k =',P,'d =',Q,'for d <',Q+q)
print('Upper mechanical word rise count =',P-Q)
# Small exact independent tests of the record characterization.
top=F(0)
for d in range(1,401):
    k=(3**d).bit_length()
    top=max(top,F(3**d,6*(2**k-3**d)))
    t,r,_,_=pair(d)
    assert top==F(3**r,6*(2**t-3**r))
# Test ordered carries on real first crossings, including unreduced slopes.
tested=0
for n in range(3,20000,2):
    x=n
    z=pw=1
    d=s=prev=0
    corr=F(0)
    for k in range(1,201):
        u=x&1
        if u:
            corr+=F(z,3*pw)
            d+=1
            s+=1-prev
            pw*=3
        prev=u
        x=((3*x+1) if u else x)//2
        z*=2
        if pw<z:
            g=gcd(k,d)
            j=F(3**(d//g),6*(2**(k//g)-3**(d//g)))
            h=x-n
            assert corr == h + x*((1+1/(6*j))**g-1)
            if n in (15,59):
                print('seed',n,'k',k,'d',d,'rises',s,'endpoint',x)
            tested+=1
            break
print('PASS: 400 record checks and',tested,'finite crossing identities.')
