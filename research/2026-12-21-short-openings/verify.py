"""Conditional arithmetic for finite first coefficient crossings.
Python 3.9+, standard library, run without -O. Imported block rows and the
nine-rise input are NOT certified by this script. See the note for scope.
"""
from fractions import Fraction as F
from math import ceil
if not __debug__:
    raise RuntimeError('Enable assertions.')
N = 28*10**18
R = 2358909599867980429759
peak97 = 494114680693632162318569565806744468898092
V, M, U = [2**j-1 for j in (76,80,136)]
J = 10**9
D1,D2 = 127332079089113630849,812889847168844958
A=F(317,200)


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
    print(label, D, 'scaled gap >', f'{floor//scale}.{floor%scale:06d}')
    return lo

def grow(D,r,H,to):
    assert to>=r
    for j in range(r,to):
        inc=H-j+ceil((A-1)*D)
        assert inc>0
        D+=inc
    return D

def G(m): return (A**m-1)/(A-1)
W=3*2**75-1
L=33102651144609395465722
def C(h,m):return ceil(h*G(m))
def H(h,r,d):return h-r+(A-1)*d
def E(row,m):
    h,r,d=row
    return grow(d,r,h,max(m,r))
def split(row,m,s):
    # m designated starts give m positive lengths. If the longest is
    # > r, trim its last rise, and the others have length <= s-r-1.
    h,r,d=row
    assert 1<=m<=s
    if m==1:return E(row,s-1)+J
    short=d+(m-1)*C(h,(s-m+2)//2)
    if s-m+1<=r:return short
    long=E(row,s-m)+J+(m-1)*C(h,s-r-1)
    return max(short,long)
def fmt(fr):return f'{float(fr):.12f}' # display only
base=(191,146,D1)
mid=(80,146,D2)
wide=(136,139,D2)
near=(77,148,D2+9)
T=H(80,11,265)
assert H(80,7,109)<138
assert H(136,4,156)<T
assert 3**5<2**8 and H(F(383,5),7,109)<136 and H(F(383,5),13,274)<T
assert 130-6+F(117,200)*165<T
assert 2**74<L<2**75<W<M<U
def opening(h,j):
    return (h,146-11+j+6,D2-265+C(h,j)+165)
nine=opening(75,9)
eight=opening(74,8)
assert nine[1]==150 and eight[1]==149 and C(75,9)==7966
print('Nominal H11, adjusted H15',T,H(130,6,165))
print('Rows',base,mid,wide,near,eight,nine)
x=peak=R
for t in range(1,10001):
    x=(3*x+1)//2 if x%2 else x//2
    peak=max(peak,x)
    if x==1:break
assert x==1 and t==1027 and peak==peak97 and N<R
assert 3**87<=peak+1<3**88
gap('small roots',87*164,N,164)
assert 3**200*(N+1)**200<2**317*N**200
assert F(164,N)<l2 and 164<2**8
assert (8+F(133,10)*152)*G(164)<2**150
assert 8+F(133,10)*153<2*(8+F(133,10)*152)
gap('initial',2**150,2**191-1,164)
gap('at most two rises',C(191,2),R,164)
assert 2**151+137<2**152 and 153*h2+2<160 and 10*h3<160
assert 72*160**2*2*137<J and 1<l3<2
# Two-rise certificate. If score >=88 let c=88-a.
assert 3**83<=2**166
for a in range(1,84):
    for b in range(1,167):
        c=88-a
        z=((1-2**b)*pow(3,-a,2**(b+c)))%(2**(b+c))
        assert z%2==1 and z>2**(83-a)
assert H(83,1,83)<136 and H(83,2,87)<136
print('B2(83) <= 87 checked',83*166,'pairs')
g0=gap('D1',E(base,164),M,'0.48248')
assert 164*M<g0*U
assert 2*F(M,2**83-1)+164*F(M,U)<g0
assert 2*F(M,2**83-1)+164*F(M,U)<F('0.26')
assert E(mid,164)<2**73
gap('at least 22 U',split(wide,22,164),R,'357')
g1=gap('at least 3 U',split(wide,3,164),M,54)
assert 21+164*F(M,U)<g1
g2=gap('at least 9 M',split(mid,9,164),R,'23.88')
assert 21+164*F(R,U)<g2
g3=gap('M initial',E(mid,164),R,'0.20996')
assert 8+13*F(R,M)+143*F(R,U)<F('8.03')
for s in (162,163,164):
    print('s <=',s)
    for row,m,label in [(mid,s-158,'M'),(wide,s-151,'U'),(near,s-160,'W')]:
        gap('at least '+str(m)+' '+label,split(row,m,s),R,'8.03')
    if s>=163:
        mass=2*F(R,L)+2*F(R,W)+7*F(R,M)+152*F(R,U)
        assert mass<F('0.198')<g3
        print('A threshold envelope',fmt(mass))
        gap('nine-rise shift, '+str(s-162)+' piece(s)',split(nine,s-162,s),R,'8.03')
    else:
        gap('2 V',split(near,2,162),R,'8.03')
        m=F(R,2**74-1)+2*F(R,V)+7*F(R,M)+152*F(R,U)
        assert m<F('0.202')<g3
        print('local root envelope',fmt(m))
        def piece(row,k):return min(C(row[0],k),E(row,k-1)+J)
        cap,j=max((piece(near,j)+piece(mid,162-j),j) for j in range(3,162))
        gap('forbid M at j >= 3, worst j='+str(j),cap,R,'8.03')
        assert H(84,1,84)<F(267,2)
        assert H(F(267,2),6,165)==T
        assert 74+F(117,200)*101<F(267,2)
        assert H(74,8,115)<F(267,2)
        gap('local eight-rise shift',split(eight,1,162),R,'8.03')
# Optional shape statement for y=n, s=164.
P,Q=325919355854421968365,205632218873398596256
assert F('0.20996')<R*(P*l2-Q*h3)<R*(P*h2-Q*l3)<F('0.20997')
for cap,upper in [(split(nine,1,164),5+164*F(R,M)),
                  (E(mid,164),3*F(R,L)+2*F(R,W)+7*F(R,M)+152*F(R,U))]:
    p,q,Z,Y=0,1,1,0
    while q+Y<=cap:
        r,t=p+Z,q+Y
        if r*h2<t*l3:p,q=r,t
        else:
            assert r*l2>t*h3
            Z,Y=r,t
    assert (Z,Y)==(P,Q) and P*q-p*Q==1 and Q<=cap<q+Q
    assert R*(q*l3-p*h2)>upper
    assert cap<2*Q or upper<2*F('0.20996')
    print('return cap',cap,'lower neighbour',p,q,'scaled upper',fmt(upper))
print('only possible return (k,d)',P,Q)
print('PASS: arithmetic, subject to all stated inputs.')
# Return only. Both additional seven-run searches are required, as is the
# separate cycle-only score bound at 131. Omit this section for strict cases.
W2=2**77-1
assert H(77,7,109)<136
assert F('126.300')<131 and H(F('126.300'),7,179)<T
W2row=(77,149,D2-265+109+179)
gap('three W2 for return',split(W2row,3,164),R,'8.03')
mass2=2*F(R,L)+3*F(R,W2)+7*F(R,M)+152*F(R,U)
assert mass2<F('.204')<g3
print('return A threshold envelope',fmt(mass2))
for h,score,goal,npat in [(77,109,126300,1716),(130,179,224025,84)]:
    from math import comb
    excess=(1000*(h-7)+585*score-goal)//1000
    assert comb(excess+6,6)==npat
    for B in range(6,7+excess):
        amin=(goal-1000*h+1000*(B+1)+584)//585
        assert h<amin+B<192 and amin<=score
        assert H(h,B+1,amin-1)<F(goal,1000)
    print('seven-rise input',h,score,goal,'excess',excess,'patterns',npat)
row164=(75,151,D2-265+C(75,9)+179)
gap('return: nine plus seven',split(row164,1,164),R,'8.03')
print('PASS: arithmetic only, including conditional return tests.')
