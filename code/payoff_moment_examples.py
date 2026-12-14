#!/usr/bin/env python3
"""Exact rational checks of the two examples of the payoff-tracking section."""
from fractions import Fraction as F
from math import ceil


def average(law, i, n):
    return sum(p*x[i]*max(F(0),1-F(t,n)) for p,t,x in law)


for eps in (F(1,10),F(1,100),F(1,1000)):
    forced = [(F(1),2,(0,F(1,2),0))]
    v = (0,F(1,2),0)
    slow = (F(1,10),F(1,2),0)
    fast = (0,1,0)
    mixed = [(2*eps,1,fast),(1-2*eps,2,slow)]
    assert ceil(1/eps) >= 2
    for n in (ceil(1/eps)-1,ceil(1/eps),ceil(1/eps)+1):
        assert (v[1]-average(forced,1,n) <= eps) == (n>=ceil(1/eps))
    for n in (ceil(1/(2*eps)),ceil(1/(2*eps))+1,ceil(1/eps),5*ceil(1/eps)):
        assert n>=2
        assert average(mixed,1,n)==F(1,2)+eps-F(1,n)
        assert average(mixed,0,n)==F(1,10)*(1-2*eps)*(1-F(2,n))
        assert all(abs(average(mixed,i,n)-slow[i]) <= eps for i in range(3))
        assert F(1,10)*(1-F(2,n))-average(mixed,0,n) <= eps/5
        for law in (forced,mixed):
            for i in range(3):
                eventual=sum(p*x[i] for p,t,x in law)
                assert n*(eventual-average(law,i,n))==sum(p*x[i]*min(t,n) for p,t,x in law)
print("PASS: moment identity and both sharp payoff-tracking examples")
