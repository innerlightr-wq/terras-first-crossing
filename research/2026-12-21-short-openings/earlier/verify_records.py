#!/usr/bin/env python3
"""Conditional 160–162 rise arithmetic. No external packages.
Checks all cap-to-gap comparisons, not the block searches, record status,
external theorems or cycle exclusion. Python 3.9+, assertions enabled.
"""
from fractions import Fraction as F
from math import ceil
if not __debug__:
    raise RuntimeError('Enable assertions.')
N = 28*10**18
R = 2358909599867980429759
peak97 = 494114680693632162318569565806744468898092
V, M, U = [2**j-1 for j in (76,80,90)]
J = 10**9
D1,D2 = 127332079089113630849,812889847168844958
A=F(317,200)
s=162

def logunit(v):
    t=F(1,v)
    a=2*sum(t**j/j for j in range(1,400,2))
    return a,a+2*t**401/(401*(1-t*t))

l2,h2=logunit(3)
l3,h3=logunit(2)

def gap(label,D,Z,minimum):
    # p/q < log_2 3 < P/Q. Q and q are at most D.
    p,q,P,Q=0,1,1,0
    while q+Q<=D:
        r,t=p+P,q+Q
        if r*h2<t*l3:
            p,q=r,t
        else:
            assert r*l2>t*h3
            P,Q=r,t
    assert 1<=q<=D and 1<=Q<=D and D<q+Q and P*q-p*Q==1
    assert p*h2<q*l3 and P*l2>Q*h3
    lo,hi=Z*(P*l2-Q*h3), Z*(P*h2-Q*l3)
    assert lo>F(minimum),(label,D)
    scale=10**6
    floor=int(scale*lo)
    assert hi<F(floor+1,scale)
    print(label,'cap',D,'Farey',p,q,P,Q,'scaled gap',f'{floor//scale}.{floor%scale:06d}','(down)')
    return lo

def grow(D,r,H,to):
    assert to>=r
    for j in range(r,to):
        inc=H-j+ceil((A-1)*D)
        assert inc>0
        D+=inc
    return D

def G(m): return (A**m-1)/(A-1)
def E1(m): return grow(D1,146,191,m)
def E2(m): return grow(D2,146,80,m)
def EU(m): return grow(D2,139,90,m)
def EV(m): return grow(D2+9,148,76,m)
def C(h,m):return ceil(h*G(m))

# Recompute one record orbit. That R is actually a record is an external result.
x=peak=R
for i in range(1,10001):
    x=(3*x+1)//2 if x%2 else x//2
    peak=max(peak,x)
    if x==1:break
assert x==1 and peak==peak97
assert N<R<2**71<V<M<U and 3**87<=peak+1<2**139<3**88
print('R reaches 1 at',i,'peak',peak)
assert (397560349370386783+151)//152==2615528614278861
assert F(152*N,1)/F('4.247225')<R
gap('peak only',87*s,N,s)
gap('small-start extension',87*10**8,N,10**8)
assert 3**200*(N+1)**200<2**317*N**200
assert s+1<=2**8 and F(s,N)<l2
assert (8+F(133,10)*152)*G(s)<2**150
assert (8+F(133,10)*153)<2*(8+F(133,10)*152)
gap('initial height',2**150,2**191-1,s)
g=gap('initial D1',E1(s),M,'0.48248')
assert s*M<g*U
# Shifted-list tests. Requires an ordered list as specified in the note.
def H(h,r,d):return h-r+(A-1)*d
assert H(80,7,109)<138
assert H(90,4,156)<H(80,11,265)
assert H(76,7,109)<136 and H(76,13,274)<H(80,11,265)
assert 146-7==139 and 146-11+13==148 and 274-265==9
# 21 U starts lead to an immediate contradiction.
assert s-20==142 and (s-19)//2==71
gap('21 U',EU(142)+20*C(90,71),R,s)
# High branch: 160 and 161 need no terminal estimate here.
g0=gap('H90 straight',EU(161),M,'54.04')
g1=gap('H90 trimmed',EU(161)+J,M,'54.04')
assert 20+F(s*M,U)<min(g0,g1)
assert 2**151+91<2**152 and 2**152+1<2**153
assert h2<1<l3 and 153+1+F(4,10)<160 and 10*h3<160
assert 72*160**2*2*91<J
assert s-7==155 and (s-6)//2==78
g=gap('8 M',E2(155)+7*C(80,78),R,'23.88')
assert g>20+F(s*R,U)
assert s-5==157 and (s-4)//2==79
g=gap('6 M',E2(157)+5*C(80,79),R,'8.03')
assert g>7+F(s*R,M)
# Mass without V (after cancellation at 162 only).
g=gap('H80',E2(s),R,'0.20996')
assert 5*F(R,V)+20*F(R,M)+F(s*R,U)<g
assert s-1==161 and s//2==81 and s-147<=16
a0=gap('1 V straight',EV(160),R,'8.03')
a1=gap('1 V trimmed',EV(160)+J,R,'8.03')
a2=gap('2 V short',D2+C(80,81),R,'8.03')
a3=gap('2 V long',EV(160)+J+C(80,16),R,'8.03')
assert 5+F(s*R,M)<min(a0,a1,a2,a3)
print('PASS: arithmetic only. At 162 rises strict descent needs the separate equality premise.')
