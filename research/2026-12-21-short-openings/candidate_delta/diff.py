"""Compare exact score and termwise rounded-up score for 152 audit.
Python 3.9+, no dependencies, no imports from supplied enumerator.
A forward branch represents x=(P n+C)/H; score already spent C/P.
A backwards branch represents x=(H(n+1)-C)/P; score already spent C/H.
The one cut start has additional score at most H_forward/P_forward.
Exact score > 1+81 n/(20N). The older score rounds each term upward to
the nearest multiple of 10^-6. Enumerate the latter and compare exact subsets.
"""
from collections import Counter
from fractions import Fraction as F
N=28*10**18
S=10**6
stop=1<<61
pow3=[3**i for i in range(69)]
counts=[Counter(),Counter()]
seeds=[set(),set()]
deltas={}
examples={}
def add(num,den): return (S*num+den-1)//den
def leaf(p_F,h_F,c_F,p_B,h_B,c_B,unused,sround,path):
    A=(c_F+h_F)*h_B+c_B*p_F+unused*p_F*h_B
    D=p_F*h_B
    # Exact score A/D for the exposed end conditions.
    assert A*S<=D*sround and D*sround-A*S<6*D
    if sround*20<=101*S:return
    unrounded=A*20>101*D
    counts[0]["leaves"]+=1
    counts[1]["leaves"]+=unrounded
    if not unrounded:
        deltas[path]=(A,D,sround)
    # CRT, solved independently using the modulus 3^... first.
    m2=2*h_F
    m=m2*p_B
    r2=(h_F-c_F)*pow(p_F,-1,m2)%m2
    r3=(c_B*pow(h_B,-1,p_B)-1)%p_B
    r=r3+p_B*((r2-r3)*pow(p_B,-1,m2)%m2)
    y=N+1+(r-(N+1))%m
    e_rounded=20*N*(sround-S)//(81*S)
    e_exact=(20*N*(A-D)-1)//(81*D)
    if y>e_rounded:return
    assert e_rounded<2**65
    counts[0]['nonempty']+=1
    if y<=e_exact:counts[1]['nonempty']+=1
    for n in range(y,e_rounded+1,m):
        seeds[0].add(n)
        if n<=e_exact:
            seeds[1].add(n)
        else:
            examples.setdefault(n,[]).append((path,A,D,sround,y,m))

def dfs(f,b,fp,fh,fc,bp,bh,bc,score,path):
    bound=score+add(fh,fp)+(f+b)*S
    if 20*bound<=101*S:return
    if 2*fh*bp>=stop or f+b==0:
        leaf(fp,fh,fc,bp,bh,bc,f+b,bound,path)
        return
    if f>0:
        for a in range(1,69):
            t=pow3[a]; q=t-(1<<a); P=fp*t
            fixed=score+add(q*fh,P)
            left=(f+b-1)*S
            if 20*(fixed+left+S)<=101*S:continue
            j=P.bit_length()-fh.bit_length()-a
            while j>=1:
                H=fh<<(a+j)
                if 20*(fixed+left+add(H,P))<=101*S:break
                dfs(f-1,b,P,H,fc*t+q*fh,bp,bh,bc,fixed,path+((a,j),))
                j-=1
    else:
        for a in range(1,69):
            t=pow3[a]; q=t-(1<<a); P=bp*t
            j=max(1,P.bit_length()-bh.bit_length()-a+1)
            while True:
                H=bh<<(a+j)
                fixed=score+add(q*bp,H)
                if 20*(fixed+add(fh,fp)+(b-1)*S)<=101*S:break
                dfs(f,b-1,fp,fh,fc,P,H,(bc<<(a+j))+q*bp,fixed,path+((a,j),))
                j+=1

def drop(n):
    x=n
    for t in range(1,231):
        x=(3*x+1)//2 if x&1 else x//2
        if x<n:return t
    raise ArithmeticError(n)
for p in range(6):
    dfs(p,5-p,1,1,0,1,1,0,0,(p,))
    print('p',p,[(len(s),dict(c)) for s,c in zip(seeds,counts)],flush=True)
for idx,s in enumerate(seeds):
    print(idx,'max first drop',max(map(drop,s)))
print('extra leaves under outward rounding',len(deltas))
for path,(A,D,score) in deltas.items():
    print(path, 'score exact',float(F(A,D)),'rounded',score/S)
print('extra seeds under outward rounding',len(seeds[0]-seeds[1]))
for n in sorted(seeds[0]-seeds[1]):
    path,A,D,score,y,m=examples[n][0]
    print(n,'drop',drop(n),'path',path,'score exact',float(F(A,D)),'target',float(1+F(81*n,20*N)),'rounded',score/S)
