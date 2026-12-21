#!/usr/bin/env python3
"""Independent exact checks for endpoint transfers; does not certify imported censuses."""
if not __debug__:
    raise RuntimeError("Assertions must be enabled")
from fractions import Fraction as Q
from pathlib import Path
import json, math, re
R=2358909599867980429759
L=33102651144609395465722
A=Q(317,200)
def logs(t):
    s=2*sum((t**(2*j+1)/Q(2*j+1) for j in range(210)),Q(0))
    return s,s+2*t**421/(421*(1-t*t))
l2,u2=logs(Q(1,3));l3,u3=logs(Q(1,2))
# A universal bound, valid even for tiny intermediate values. Worst falls b=1;
# inverse products are <=(4/3)^j. This fills the <=109 score complement
# of the imported case-A census without using a cycle floor.
c9=2*((Q(4,3))**9-1)
upper=Q(3**109,2**118)*(L+1+c9)
assert upper<2**130
assert L<2**75
# Complete blocks: if x9<2^130 is odd then x9+1<=2^130, equality included.
assert 130-6+Q(117,200)*165<Q(44805,200)
assert Q(1263,10)-7+Q(117,200)*179==Q(44803,200)
assert Q(44805,200)-Q(44803,200)==Q(1,100)
# Purely algebraic Euclidean basis certificate for unique possible return pair.
P,D=325919355854421968365,205632218873398596256
q=pow(P,-1,D);p=(P*q-1)//D
assert P*q-p*D==1
assert p*u2<q*l3 and P*l2>D*u3
# Return caps independently evaluated from rational opening and extension.
def crude(h,j):return math.ceil(h*(A**j-1)/(A-1))
def extend(h,j,c,t):
    for k in range(j,t):c+=math.ceil(h-k+(A-1)*c)
    return c
base=812889847168844958
capA=extend(75,150,base+crude(75,9)+165-265,163)+10**9
capB=extend(80,146,base,164)
M=2**80-1;U=2**136-1;W=3*2**75-1
upperA=5+164*Q(R,M)
upperB=3*Q(R,L)+2*Q(R,W)+7*Q(R,M)+152*Q(R,U)
lo=R*(P*l2-D*u3);hi=R*(P*u2-D*l3)
for cap,up in [(capA,upperA),(capB,upperB)]:
    # Shift lower neighbour by upper vector until it is the Farey predecessor
    # at this denominator cap. Exact determinant remains one.
    j=(cap-q)//D;pp,qq=p+j*P,q+j*D
    assert pp*u2<qq*l3
    assert max(qq,D)<=cap<qq+D
    assert R*(qq*l3-pp*u2)>up
    assert cap<2*D or up<2*lo
# Independent higher-route arithmetic under the named nested-count inputs.
ninecost=base+crude(75,9)+165-265
cap163=extend(75,150,ninecost,162)+10**9
cap164strict=max(ninecost+crude(75,82),cap163+crude(75,13))
mass=2*Q(R,L)+2*Q(R,W)+7*Q(R,M)+152*Q(R,U)
assert mass<Q(198,1000)<lo
PP,DD=P-p,D-q
assert PP*q-p*DD==1
assert p*u2<q*l3 and PP*l2>DD*u3
for cap in [cap163,cap164strict]:
    assert max(q,DD)<=cap<q+DD
    assert R*(PP*l2-DD*u3)>Q(803,100)
assert cap163==204353884729299067485
assert cap164strict==204353884729299118441
# Independent literal controls for inverse residue and integer height bound.
checked=0
for n in range(1,32768,2):
    x=n;S=0;acc=Q(0);E=0;odds=[];falls=[];mins=[]
    for j in range(7):
        a=0
        while x%2: x=(3*x+1)//2;a+=1
        b=0
        while not x%2:x//=2;b+=1
        S+=a;E+=b;mins.append(x);odds.append(S);falls.append(b)
        # Universal window inequality, independent of an orbit floor.
        bound=Q(3**S,2**(S+j+1))*(n+1+2*(Q(4,3)**(j+1)-1))
        assert x+1<=bound
    m=S+sum(falls[:6]);mod=2**m
    acc=0;e=0
    for a,b in zip(odds[:6],falls[:6]):
        for v in range(b):acc+=(2**(a+e+v))*pow(3**a,-1,mod)
        e+=b
    assert (n+1+acc)%mod==0
    checked+=1
result={'universal_109_endpoint_upper_over_2pow130':str(upper/2**130),'return_pair':[P,D],'lower_neighbour':[p,q],'return_caps':[capA,capB],'cap163':cap163,'cap164_strict':cap164strict,'gap_scaled_interval':[str(lo),str(hi)],'inverse_and_height_controls':checked,'return_transfer_margin':'1/100','scope':'Does not certify imported source206 censuses or universal block tables.'}
print(json.dumps(result,indent=2))
