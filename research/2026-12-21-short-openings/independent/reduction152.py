from fractions import Fraction as F
N=28*10**18;M=2**80-1;V=2**67-1
Q=397560349370386783;W=323573663652278408;J=10**9;D74=7270865
assert W+J+5*D74<Q
assert W+J+6*D74<Q
assert F(6*N,V)+F(152*N,M)<F('4.24722')
margin=F('4.24722')-F(152*N,M)-F(N,V)-F('4.05')
assert margin>F('.003964')
assert margin>F(1,2*N)+F(50,N)
assert F(5*N,F('4.05'))<2**65
assert 20*N+1<2**69
assert 3**68*(20*N+1)<2**113*N
# exp(t)<=1/(1-t), proving the claimed suffix score loss.
t=F(5,N)
assert 5*t/(1-t)<F(50,N)
# A final fall need not exhaust valuation:3 ->5 ->8 ->4.
a,b,x,y=2,1,3,4
assert 3**a*x+3**a-2**a==2**(a+b)*y
assert (2**(a+b)*y-(3**a-2**a))%3**a==0
assert y%2==0
print('PASS: structural caps, score margin, finite loop bounds, truncated-final-fall control')
# Exhaustive small-state affine/inversion controls, including every partial final fall.
controls=0
for x in range(3,20000,2):
 t=x;a=0
 while t%2:t=(3*t+1)//2;a+=1
 b=0
 while t%2==0:
  t//=2;b+=1
  pa=3**a;h=2**(a+b);c=pa-2**a
  assert pa*x+c==h*t
  assert (h*t-c)%pa==0 and (h*t-c)//pa==x
  if t%2:assert (pa*x+c-h)%(2*h)==0
  controls+=1
print('PASS:',controls,'exact affine and inverse controls')
