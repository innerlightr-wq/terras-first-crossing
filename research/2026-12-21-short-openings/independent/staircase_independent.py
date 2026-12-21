#!/usr/bin/env python3
"""Independent rational staircase checks; standard library only; no external data."""
from fractions import Fraction as F
from math import gcd
import json

def require(test, message):
    if not test:
        raise ValueError(message)

def log_bounds(x, terms=160):
    t=F(x-1,x+1)
    lo=2*sum((t**(2*j+1)/F(2*j+1) for j in range(terms)),F(0))
    return lo,lo+2*t**(2*terms+1)/((2*terms+1)*(1-t*t))
L2,U2=log_bounds(2)
L3,U3=log_bounds(3)
def gap(k,d): return k*L2-d*U3,k*U2-d*L3

def bracket(D):
    # Farey neighbors a/b < log_2(3) < c/d. Denominator cap is odd inputs.
    a,b,c,d=1,1,2,1
    while b+d<=D:
        h,t=a+c,b+d
        lo,hi=gap(h,t)
        if hi<0: a,b=h,t
        else:
            require(lo>0,'log certificate cannot decide mediant')
            c,d=h,t
    require(c*b-a*d==1,'not adjacent')
    require(gap(a,b)[1]<0<gap(c,d)[0],'bad gap certificate')
    return c,d,a,b

def validate_record(pair,D,claimed_gap=None):
    c,d,a,b=pair
    require(c*b-a*d==1 and max(b,d)<=D<b+d,'bad Farey geometry')
    require(gap(c,d)[0]>0 and gap(a,b)[1]<0,'corrupted gap certificate')
    if claimed_gap is not None:
        lo,hi=gap(c,d)
        require(0<claimed_gap[0]<=lo and hi<=claimed_gap[1], 'corrupted claimed gap interval')

def jump(p,q):
    require(gcd(p,q)==1 and 0<3**p<2**q,'invalid slope')
    r=F(3**p,2**q)
    value=sum((F(3**(j-1),2**((j*q+p-1)//p)) for j in range(1,p+1)),F(0))/(1-r)
    left=sum((F(3**(j-1),2**((j*q+p-1)//p+(j==p))) for j in range(1,p+1)),F(0))/(1-r)
    result=F(3**p,6*(2**q-3**p))
    require(value-left==result,'jump normalization')
    return result

def crossing(n):
    x=n; odd=0; runs=0; previous=0; word=[]
    for k in range(1,1000):
        bit=x%2;word.append(str(bit));odd+=bit;runs+=bool(bit and not previous);previous=bit
        x=(3*x+1)//2 if bit else x//2
        if 3**odd<2**k:return dict(seed=n,k=k,d=odd,s=runs,y=x,word=''.join(word))
    raise ValueError('no finite crossing in test')

def main():
    records=[]
    for D in range(1,151):
        best=min(((F(2**((3**d).bit_length()),3**d),(3**d).bit_length(),d) for d in range(1,D+1)))
        k,d,a,b=bracket(D)
        require((k,d)==best[1:],'record disagrees with exhaustive rational comparison')
        require(gcd(k,d)==1,'nonreduced record')
        require(jump(d,k)==max(jump(p,(3**p).bit_length()) for p in range(1,D+1) if gcd(p,(3**p).bit_length())==1),'maximum jump')
    N=28*10**18;Q=397560349370386783
    for D in (Q-1,Q,4640282259296926455):
        pair=bracket(D);validate_record(pair,D);k,d,*_=pair;lo,hi=gap(k,d)
        records.append(dict(D=D,k=k,d=d,scaled_gap_lower=str(N*lo),scaled_gap_upper=str(N*hi)))
    old=gap(*bracket(Q-1)[:2]);new=gap(*bracket(Q)[:2])
    require(F('50.211590')<N*old[0]<N*old[1]<F('50.211591'),'old gap')
    require(F('4.247225')<N*new[0]<N*new[1]<F('4.247226'),'new gap')
    require(old[0]/new[1]*(1-new[1])>F('11.8222'),'jump ratio lower')
    require(old[1]/new[0]/(1-old[1])<F('11.8223'),'jump ratio upper')
    require(bracket(4640282259296926456)[:2]!=bracket(Q)[:2],'plateau end')
    corrupted=list(bracket(Q));corrupted[0]+=1
    try:validate_record(corrupted,Q)
    except ValueError:pass
    else:raise ValueError('negative control accepted')
    try:validate_record(bracket(Q),Q,(-1,0))
    except ValueError:pass
    else:raise ValueError('corrupted interval accepted')
    examples=[crossing(15),crossing(59)]
    require([(r['k'],r['d'],r['s']) for r in examples]==[(7,4,1),(7,4,2)],'small examples')
    print(json.dumps(dict(status='PASS',exhaustive_caps=150,negative_control='rejected',examples=examples,records=records),indent=2))
if __name__=='__main__':main()
