#!/usr/bin/env python3
"""Independent exact endpoint arithmetic for the conditional 162-rise route."""
from fractions import Fraction as F
from math import ceil
from staircase_independent import bracket,gap,require
A=F(317,200);R=2358909599867980429759;M=2**80-1;U=2**136-1;V=2**76-1;J=10**9
D2=812889847168844958
C=lambda h,t:ceil(h*(A**t-1)/(A-1))
require(C(74,8)==4913,'opening crude cost')
require(F('133.5')-6+F(117,200)*165==F('224.025'),'six-block height')
cost=D2+C(74,8)-100
for t in range(149,161):cost+=74-t+ceil(F(117,200)*cost)
require(cost+J==204353884729298299958,'terminal-trimmed cap')
k,d,*_=bracket(cost+J)
require(R*gap(k,d)[0]>F('8.030764'),'final gap')
require(8+13*F(R,M)+143*F(R,U)<F('8.03'),'uncancelled envelope')
require(F(R,2**74-1)+2*F(R,V)+7*F(R,M)+152*F(R,U)<F('.202'),'small-root envelope')
k,d,*_=bracket(C(74,8))
require(R*gap(k,d)[0]>F('8.03'),'short trajectories handled without eighth endpoint')
require(72*160**2*2*137<10**9,'terminal137 bound even replacing log3 denominator by1')
print('PASS: uncancelled mass, <=8 rises, local root, six-block transfer, 149-to-161 recurrence, terminal137, final162 gap')
