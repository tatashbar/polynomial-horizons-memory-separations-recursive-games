#!/usr/bin/env python3
"""Exact arithmetic on reusable lemmas, not a solver or proof checker."""
from fractions import Fraction as Q
from itertools import product
from math import prod, ceil

def centered_slots(weights, size):
    elapsed_mass, survive, hits = Q(0), Q(1), []
    for w in weights:
        u = size*w
        hit=u/survive
        assert 0<=hit<1
        hits.append(survive*hit)
        elapsed_mass+=u
        survive*=1-hit
    assert survive==1-size and sum(hits)==size
    assert hits==[size*w for w in weights]

def renewal(chi_k, chi_b, chi_a, alpha):
    q = chi_k*alpha + (1-chi_k)*(chi_b+(1-chi_b)*chi_a)
    # K-hit then receiver miss restarts K; it never runs B/A in this cycle.
    nonterminal = chi_k*(1-alpha)+(1-chi_k)*(1-chi_b)*(1-chi_a)
    assert q+nonterminal==1
    return q

for v in range(2,8):
    centered_slots([Q(1,v), Q(v-2,v), Q(1,v)],Q(1,9))
    for xy in product([Q(0),Q(1,v),Q(1,2),Q(1)], repeat=4):
        renewal(*xy)
q=renewal(Q(9,10),Q(1),Q(1),Q(1,100))
assert q==Q(109,1000) and q<1

# True two-state continuation value, with independent terminal/transition
# probability numerators. Verify the two fixed-point equations and the range [0,1].
for es,cs,et,ct in product([Q(0),Q(1,5),Q(2,5)],repeat=4):
    z=es*et+es*ct+cs*et
    if z==0:
        continue
    gs,gt=es*Q(2,5),et*Q(3,5)
    s=(gs*(et+ct)+cs*gt)/z
    t=(gt*(es+cs)+ct*gs)/z
    assert s==gs+(1-es-cs)*s+cs*t
    assert t==gt+(1-et-ct)*t+ct*s
    assert 0<=s<=1 and 0<=t<=1

# A quantized child's allowance is at least one mesh below that of an
# unclipped parent. Clipped parents cover by the cash box regardless.
M,delta,H=Q(2),Q(1,20),5
def clip(x,l):
    return min(M,(ceil(x/delta)+2*(H-l))*delta)
pts=[Q(i,29) for i in range(59)]
for l in range(H):
    for x,y in product(pts,pts):
        if max(x,y)>M or clip(x,l)==M:
            continue
        assert clip(x,l)-x >= 2*(H-l)*delta
        assert clip(y,l+1)-y <= (2*(H-l)-1)*delta
        assert (clip(x,l)-x)-(clip(y,l+1)-y)>=delta
for h1,h2,n in product(range(10),range(10),range(1,12)):
    assert min(h1+h2,n)<=min(h1,n)+min(h2,n)

# Chung-style elapsed cap: honest tail via Markov. Testing an exact
# finite law also exercises the real off-by-one in ceil(M/zeta)+1.
for zeta in [Q(1,20),Q(1,10),Q(1,3)]:
    law=[(Q(1,4),2),(Q(1,4),13),(Q(1,2),61)]
    m=sum(p*t for p,t in law)
    T=ceil(m/zeta)+1
    assert T<=2+m/zeta
    assert sum(p for p,t in law if t>=T)<=zeta

print("PASS: centered mass, actual renewal, native recursion, price grid, weighted delay, real cap")
