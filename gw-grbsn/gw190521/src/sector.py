"""Uniform binary moment in Appendix A. No fitting or simulated lens maps.

F = |S|^(3/2)/|S'|. Near any critical direction only one pole is needed
to bound F above its regular part. See certify() for outward rounding and
the positive upper sum used instead of an estimated quadrature error.
"""
from fractions import Fraction as Q
from math import fsum, isqrt, pi, sqrt


H = 1 / 5
N = 256


def scaled_area(t):
    """Increasing upper bound on area(|D| < t)/sqrt(t), including its limit."""
    if not 0 <= t < 1:
        raise ValueError('Require 0 <= t < 1')
    p = sqrt(1 - t*t)
    # Stable at zero. b = sqrt(2 I(t) / t).
    b = 4 * sqrt(pi / (p * sqrt((1+p)/2)))
    v = sqrt(pi / 24 / sqrt(1-t))
    k = .3 * b * t**.25
    return (k + sqrt(k*k + b*v))**2


def moment_bound(h=H, n=N):
    """Use t=h*u**6 and a right-endpoint sum of the increasing majorant."""
    if not (0 < h < 1 and isinstance(n, int) and n > 0):
        raise ValueError('Require 0 < h < 1 and a positive integer n')
    avg = fsum(scaled_area(h*(i/n)**6) for i in range(1, n+1)) / n
    return 5**(1/3) * (2*pi/h**(1/3) + 2*h**(1/6)*avg)


def certify():
    """Verify all outward rounding by integer and rational inequalities.

    Each square root is enclosed with 14 decimal places using integer
    square roots. The interval calculations take place on rational values.
    No approximate floating-point input controls the certified bound.
    """
    x, y, small = Q('.3'), Q('.233'), Q('.142')
    # The left sides are increasing in x>=0 and in 0<=y<=1.
    assert 5*x*(3+x)**2 > 16 and 9*y*(3-y)**2 > 16
    assert 9*(3-y)**2 > 45 and Q(16,45) < Q('.6')**2
    assert small*(45 + 9*(3-y)**2) > 16

    scale = 10**14
    def down(a):
        return Q(isqrt((scale**2*a.numerator)//a.denominator), scale)
    def up(a):
        return down(a) + Q(1, scale)

    c = Q('.385')
    assert 27*c*c > 4
    def square(x):
        return 4 * up(1 + x*(3+x)**2/2) * (c*up(1+x/4) + Q('.3'))
    assert square(x) < Q('2.14')**2 and Q('2.14') < Q(3,4)*3
    assert square(small) < Q('1.91')**2
    assert Q('1.91') + up(y)/3 < Q(3,4)*(3-y)
    assert H == 1/5 and N == 256

    # pi < 355/113. For an independent check, enclose Machin's identity
    # with alternating partial sums at 1/5 and 1/239.
    def partial(d, count):
        return sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(count))
    pi_hi = Q(355,113)
    assert 16*partial(5,9) - 4*partial(239,4) < pi_hi
    a, b = Q('1.709976'), Q('.764725')
    assert a**3 > 5 and 5*b**6 > 1
    total = Q(0)
    for i in range(1, N+1):
        t = Q(i, N)**6 / 5
        p = down(1 - t*t)
        B = 4*up(pi_hi / (p * down((1+p)/2)))
        v = up(pi_hi / (24*down(1-t)))
        k = Q('.3') * B * up(up(t))
        total += (k + up(k*k + B*v))**2
    hi = a*(2*pi_hi*a + 2*b*total/N)
    assert hi < Q('33.45')
    return hi


if __name__ == '__main__':
    print('Upper sum', moment_bound())
    print('Outward enclosure', float(certify()))
