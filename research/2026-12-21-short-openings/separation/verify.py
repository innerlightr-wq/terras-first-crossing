from fractions import Fraction as F
from pathlib import Path
import json
N=28*10**18; M=2**80-1; J=10**9
p,q=423372672964960618,267118416222671843
u,v=206745572560704147,130441933147714940
P,Q=p+u,q+v
cut=q+Q

def atanh_log(z):
 x=(z-1)/(z+1); t=180
 s=2*sum((x**(2*i+1)/(2*i+1) for i in range(t)),F())
 return s,s+2*x**(2*t+1)/((2*t+1)*(1-x*x))
l2=atanh_log(F(2));lh=atanh_log(F(3,2));l3=(l2[0]+lh[0],l2[1]+lh[1])
def lf(a,b):return a*l2[0]-b*l3[1],a*l2[1]-b*l3[0]
eU=lf(u,v); eP=lf(P,Q); t=lf(p,q);eL=(-t[1],-t[0])
assert u*q-p*v==1 and P*q-p*Q==1
assert eU[0]>0 and eL[0]>0 and eP[0]>0
assert N*eU[0]>F('50.211590')
assert N*eL[0]>F('45.96436')
assert N*eP[1]<F('4.247226')
Ehi=eP[1]+F(1,N)
z=eU[0]-Ehi
assert N*z/(1+z)>44
assert N*eL[0]>45
assert N*l2[0]>50
assert eP[1]<l2[0]
assert F(6)+F(145*N,M)<N*eL[0]
assert cut<2*Q
# Fresh replay of original lists, with shifted 145-rise path.
source=(Path(__file__).resolve().parent/'blocks421.json')
lists=json.loads(source.read_text())
def replay(H,rows):
 D=r=0; trace=[]
 for row in rows:
  h=H-r+(117*D+199)//200
  if len(row)==1:a,c=1,h
  else:
   a,hmax,c=row
   assert h<=hmax
  D+=c;r+=a;trace.append([r,D,h,row])
 return r,D,trace
assert len({tuple(row) for ls in lists for row in ls if len(row)>1})==49
C=replay(67,[lists[1][0],[5,125,146]]+lists[1][2:-2]);assert C[:2]==(145,323573663112143649)
C146=C[1]+67-145+(117*C[1]+199)//200
C14580=replay(80,lists[1][:-1]);assert C14580[0]==145
r,D4,_=replay(80,lists[3]);assert (r,D4)==(73,4587292)
D74=D4+80-73+(117*D4+199)//200
assert D74==7270865
cap6=C146+J+5*D74
cap7=C14580[1]+J+6*D4
assert max(cap6,cap7)<cut
report=dict(P=P,Q=Q,denominator_cut=cut,cap6=cap6,cap7=cap7,C146=C146,D74=D74,NLambda=[float(N*x) for x in eP],Ncontraction=[float(N*x) for x in eU],Nexpansion=[float(N*x) for x in eL],NE_upper=float(N*Ehi),integer_contraction_lower=float(N*z/(1+z)),integer_expansion_lower=float(N*eL[0]),shifted_path=C[2],all_passed=True)
(Path(__file__).resolve().parent/'results.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k!='shifted_path'},indent=2))
# Additional chronological coverage: at most two low starts vs at least three.
def extend(D,H,r,t):
 for _ in range(t):D+=H-r+(117*D+199)//200;r+=1
 return D
D2=replay(80,lists[1])[1]
D75=extend(D4,80,73,2)
initial=extend(D2,80,146,5)+J
middle=extend(D2,80,146,3)+J+2*D75
c66=replay(66,[lists[1][0],[5,125,146]]+lists[1][2:-2])[1]
two=extend(c66,66,145,5)+J+66
# Independently construct exact adjacent rational bracket by CF of enclosed log ratio.
def farey_gap(D):
 theta=(l3[0]/l2[1]+l3[1]/l2[0])/2
 a,b,c,d=0,1,1,0;num,den=theta.numerator,theta.denominator
 while b+(num//den)*d<=D:
  z=num//den;a,b,c,d=c,d,a+z*c,b+z*d;num,den=den,num-z*den
 t=(D-b)//d
 lo,hi=sorted((F(a+t*c,b+t*d),F(c,d)))
 assert lo<l3[0]/l2[1]<l3[1]/l2[0]<hi
 assert hi.numerator*lo.denominator-lo.numerator*hi.denominator==1
 assert lo.denominator+hi.denominator>D
 return lf(hi.numerator,hi.denominator)[0]
assert N*farey_gap(initial)>F('.755')
assert N*farey_gap(middle)>F('4.2472')
assert N*farey_gap(two)>F('4.2472')
assert 2*N/(F('.755')-F(152*N,M))<2**71
assert 152*N/F('4.2472')<2**71
assert N/(F('.755')-F(152*N,M))<2**66-1
assert F('4.2472')-4-F(152*N,M)>F(N,2**67-1)
print('PASS: initial, two-low H66, three-low, convergence localization comparisons')
