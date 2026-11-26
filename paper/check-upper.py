"""Check scalar estimates in the upper-bound proof using rational arithmetic."""
from fractions import Fraction as F
from math import isqrt


def sqrt_bounds(x):
    scale = 10**30
    n = isqrt(x.numerator * scale**2 // x.denominator)
    return F(n, scale), F(n + 1, scale)


rt, rt_hi = sqrt_bounds(F(2))
delta = F(353, 10000)
s0 = F(".208")
kappa, _ = sqrt_bounds(1-s0*s0)
assert 1-1/kappa+s0/(3*(1-s0*s0)) > F(".050")  # chord deficit at s0
assert 1-rt_hi+rt/3 > F(".050") > rt_hi*delta  # at 1/sqrt(2)
assert 3*kappa > 2*s0*(3+s0*s0)  # convexity of A on [0,s0]
assert s0/(rt*kappa) < F(".151")
assert F(".151")*(1+rt_hi) < F(".365")
k0, k1 = F(".9781"), F("1.0224")
assert k0 < kappa and 1/kappa < k1 and 1/k0 < k1
b, height = F(".2127"), F("1.446")
assert s0/kappa < b and rt_hi/kappa < height
eps = F(".06693")
assert delta+rt_hi*(1/kappa-1) < eps
assert (1-F(".63"))**2/(2*k1) > eps
assert F(".63")+rt-b/2 > F("1.937")
L = F("1.1751")
assert rt-b > F("1.2015") and (rt-b)/k1 > L

C, c = F("1.654"), F(".1148")
Dmax = 1+height
assert 1+b < C < F("1.937")
assert (c*(1+rt-b/2-C)-c*c/2)/k1 > eps
r, m, spin = F(".2697"), F(".2043"), F(".18")
xy = F(".19")
assert spin+r*r/4-spin**2/(4-r*r) < xy
assert 2*spin < 4-r*r  # monotonicity of the preceding bound
A = 1-r*r/2
assert A/k1 > xy and k0*A > xy
assert A-xy*max(k1,1/k0) > F(".7693")
assert (C-1)/k1 > F(".6396") and (C-1)/k0+F(".5") < F("1.169")
assert (C+Dmax+k1)/2-1 < F("1.562")
assert (C+Dmax-1)/(2*k0) < F("1.585")
side_lo, side_hi = sqrt_bounds(r*r-xy*xy)
assert 2*F("1.562")*side_lo > xy  # monotonicity of each wall-displacement bound
assert m+F("1.169")*r*r/2+F("1.562")*xy+side_hi/2 < F(".6396")
assert m+F("1.154")*r*r/2+F("1.585")*xy+side_hi/2 < F(".654")
assert A+min(k0,1/k1)*(2*spin-xy) > F("1.1299")
assert 1-1/F("1.1299") > c
assert m+(r*(1+k1)+(Dmax-C)*r/k0)/2 < F(".60")
assert F(".60")-F(".7693")/2 < F(".5")
assert (m+(F(".7693")-1)/2)/F(".7693") > c

z = F(".1975")
assert r*r*(1-r*r/4)-spin**2 > z*z
assert A > F(".9636")
ratio = F(".455")
den = sqrt_bounds(1+ratio**2)[1]
coeff = F("1.556")
assert min(L*(1+ratio), L+1-k1*ratio)/den > coeff
assert max((1+k1)*r, height*r/k0) < F(".55")
assert coeff/4-2*r/F("1.9636") > 0
assert L*(coeff*z/4-z*z/F("1.9636")) > eps
print("All scalar upper-bound checks passed.")
