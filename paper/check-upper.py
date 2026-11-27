"""Check scalar estimates in the upper-bound proof using rational arithmetic."""
from fractions import Fraction as F
from math import isqrt


def sqrt_bounds(x):
    scale = 10**30
    n = isqrt(x.numerator * scale**2 // x.denominator)
    return F(n, scale), F(n + 1, scale)


rt, rt_hi = sqrt_bounds(F(2))
delta = F(1, 20)
s0 = F(".32")


def chord_deficit_lower(sigma):
    kappa, _ = sqrt_bounds(1-sigma*sigma)
    return 1-1/kappa+sigma/(3*(1-sigma*sigma))


assert chord_deficit_lower(F(".23")) > F(".053")
assert chord_deficit_lower(s0) > F(".05719")
assert 1-rt_hi+rt/3 > F(".05719")
assert rt_hi*delta-F(".05719") < F(".01353")
assert 2*F(".053") > rt_hi*delta
assert rt_hi*delta-delta**2/2 < F(".264")**2
assert F(".264")**2/(1-F(".264")**2) < F(".274")**2
assert F(".264")**2 < F(1,3)  # |w_x|>|w_z|
v = F(".045")
kv, _ = sqrt_bounds(1-v*v)
assert chord_deficit_lower(v) > F(".01353")
assert rt_hi/kv < F("1.5") and 2*v/rt+F("1.5") < 2
assert (1/rt+F(".09"))**2+F(".23")**2 < 1
kappa0, _ = sqrt_bounds(1-s0*s0)
assert 3*kappa0 > 2*s0*(3+s0*s0)
u = F(".18")
ku, _ = sqrt_bounds(1-u*u)
assert rt_hi*delta*s0/chord_deficit_lower(s0) < 2*u
assert (s0/rt+u)/ku < F(".5")
assert rt_hi/ku < F("1.5") and 2*s0*u+F("1.5") < 2
for cap, next_u in ((".183", ".142"), (".144", ".134"), (".136", ".132"), (".134", ".131")):
    cap, next_u = F(cap), F(next_u)
    ku, _ = sqrt_bounds(1-u*u)
    assert u/ku < cap
    assert rt_hi*delta*cap/chord_deficit_lower(cap) < 2*next_u
    u = next_u
kappa, _ = sqrt_bounds(1-u*u)
k0, k1 = F(".9913"), F("1.011")
assert k0 < kappa and 1/sqrt_bounds(1-5*u*u/4)[0] < k1 and 1/kappa < k1
b, height = F(".1869"), F("1.4266")
assert rt_hi*u/kappa < b and rt_hi/kappa < height
eps = F(".07459")
assert delta+2*rt_hi*(1/kappa-1) < eps
assert (1-F(".61"))**2/(2*k1) > eps
assert F(".61")+rt-b/2 > F("1.9307")
L = F("1.2139")
assert rt-b > F("1.2273") and (rt-b)/k1 > L

C, c = F("1.62"), F(".1177")
Dmax = 1+height
assert 1+b < C < F("1.9307")
assert (c*(1+rt-b/2-C)-c*c/2)/k1 > eps
r, m, spin = F(".2574"), F(".2023"), F(".1772")
xy = F(".1859")
assert spin+r*r/4-spin**2/(4-r*r) < xy
assert 2*spin < 4-r*r  # monotonicity of the preceding bound
A = 1-r*r/2
assert A/k1 > xy and k0*A > xy
assert A-xy*max(k1,1/k0) > F(".7789")
assert (C-1)/k1 > F(".613") and (C-1)/k0+F(".5") < F("1.126")
assert (C+Dmax+k1)/2-1 < F("1.529")
assert (C+Dmax-1)/(2*k0) < F("1.537")
side_lo, side_hi = sqrt_bounds(r*r-xy*xy)
assert 2*F("1.529")*side_lo > xy  # monotonicity of each wall-displacement bound
assert m+F("1.126")*r*r/2+F("1.529")*xy+side_hi/2 < F(".613")
assert m+F("1.12")*r*r/2+F("1.537")*xy+side_hi/2 < F(".62")
assert A+min(k0,1/k1)*(2*spin-xy) > F("1.1335")
assert 1-1/F("1.1335") > c
assert m+(r*(1+k1)+(Dmax-C)*r/k0)/2 < F(".60")
assert F(".60")-F(".7789")/2 < F(".5")
assert (m+(F(".7789")-1)/2)/F(".7789") > c

z = F(".1837")
assert r*r*(1-r*r/4)-spin**2 > z*z
assert A > F(".9668")
assert max(height/k0, height)*r+(1+k1)*r < 1
assert min(k0,1/k1) > F(".9891")


def mean_abs(a, b):
    wide, narrow = max(a, b), min(a, b)
    return wide/4+narrow*narrow/(12*wide) if wide else F(0)


coeff = F(".4288")
for i in range(1000):
    left, right = F(i,1000), F(i+1,1000)
    _, den = sqrt_bounds(1+right*right)
    bounds = mean_abs(L,max(0,F(".9891")-right))
    bounds += mean_abs(L*left,max(0,1-k1*right))
    assert bounds > coeff*den, i
for value in (z,r):
    assert L*(coeff*value-value**2/F("1.9668")) > eps
print("All scalar upper-bound checks passed.")
