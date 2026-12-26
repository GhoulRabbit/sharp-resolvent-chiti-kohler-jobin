"""Independent checks for Sharp stability for Chiti, Kohler-Jobin and resolvent inequalities.

Run with Python 3.10 or newer. Only the standard library is used.
Exact arithmetic is used except in the radial and asymptotic diagnostic.
"""
from fractions import Fraction as F
from math import pi, sin, cos, log


def exponents():
    """Test the powers used in the collar, residual and bilinear estimates."""
    count = 0
    for N in [F(2) + F(i, 11) for i in range(1, 68)] + list(map(F, range(3, 81))):
        K = 2*N/(N-2)
        m = 2*(N-1)/(N-2)
        a = N/(N-1)
        b1 = (2+a)/(2-a)
        assert 2*(m-1) == m*a == K
        assert 1/a - 1/K == F(1, 2) and 1/K + 1/N == F(1, 2)
        assert 1-m + N*m/2 == N
        assert b1-m == N/(N-2)
        assert (b1-m + N*m/2)*(2-a)/2 == N*a/2
        power = lambda p: 1 + N/2 - N/p
        assert power(2) == 1 and power(N) == N/2
        assert 2/K + 2/N == 1
        if N >= 4:
            theta = 2/(N-2)
            assert 0 < theta <= 1
            assert theta/a + (1-theta)/2 == 1-1/K
            assert theta*(N/2-1) == (N/2-1)*K/N == 1
            assert power(N/2) + power(2) == N/2
        else:
            theta = (N-2)/2
            assert theta/K + (1-theta)/2 == 1/N
            assert N/2-theta == 1
            assert (1-theta)/K + theta/2 == (N-2)/N
            for n in range(2, int(N)+1):
                assert -n*(2/N-F(1, 2)) >= N/2-2
            assert theta+1 == N/2
        count += 1
    return count


# Polynomials in t = |x|^2 represented in ascending order.
def add(*args):
    y = [F()] * max(map(len, args))
    for a in args:
        for i, c in enumerate(a):
            y[i] += c
    return y


def scale(c, a):
    return [c*x for x in a]


def mul(a, b, *args):
    y = [F()] * (len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, z in enumerate(b):
            y[i+j] += x*z
    return mul(y, *args) if args else y


def grad(a, b):
    da = [i*x for i, x in enumerate(a) if i] or [F()]
    db = [i*x for i, x in enumerate(b) if i] or [F()]
    return scale(4, mul([0, 1], da, db))


def integrate(n, a, lo, hi):
    # Radial volume integral per unit surface area of the unit sphere.
    return sum(x*(hi**(n+2*i)-lo**(n+2*i))/(n+2*i) for i, x in enumerate(a))


def forcing(i):
    return [F()]*i + [F(1)]


def solution(n, i, R):
    return scale(F(1, (2*i+2)*(n+2*i)), [R**(2*i+2)] + [0]*i + [-1])


def quotient(n, i):
    # Extend the polynomial outside the unit ball. A cutoff beyond both
    # domains is immaterial to the algebra being tested.
    return [F(2*n, (2*i+2)*(n+2*i))]*(i+1)


def identities():
    """Integrate the weak residual and the polarized identity exactly."""
    count = 0
    for n in (2, 3, 4, 5, 7, 11, 21):
        for R in (F(2, 5), F(5, 6), F(1), F(8, 7), F(7, 5)):
            for i, j in ((0, 1), (1, 0), (1, 2), (2, 2), (3, 5), (5, 1)):
                f, h = forcing(i), forcing(j)
                bf, bh = quotient(n, i), quotient(n, j)
                err = weak = F()
                cut = sorted(set([F(), R, F(1)]))
                for lo, hi in zip(cut, cut[1:]):
                    inside_O = hi <= R
                    inside_B = hi <= 1
                    b = solution(n, 0, F(1)) if inside_B else [F()]
                    tau = solution(n, 0, R) if inside_O else [F()]
                    e = add(tau, scale(-1, b))
                    vf = solution(n, i, F(1)) if inside_B else [F()]
                    uf = solution(n, i, R) if inside_O else [F()]
                    uh = solution(n, j, R) if inside_O else [F()]
                    wf = add(uf, scale(-1, mul(bf, tau)))
                    wh = add(uh, scale(-1, mul(bh, tau)))
                    psi = mul(tau, h)
                    potential = mul(e, add(mul(f, bh), mul(h, bf), scale(-1, mul(bh, bf))))
                    weight = mul(e, add(scale(2, b), e))
                    error_integrand = add(
                        mul(h, add(uf, scale(-1, vf))),
                        scale(-1, potential), mul(weight, grad(bf, bh)), scale(-1, grad(wf, wh)))
                    weak_integrand = add(
                        grad(wf, psi), mul(e, grad(bf, psi)),
                        scale(-1, mul(psi, grad(bf, e))),
                        [F()] if inside_B else mul(psi, add(bf, scale(-1, f))))
                    err += integrate(n, error_integrand, lo, hi)
                    weak += integrate(n, weak_integrand, lo, hi)
                assert err == weak == 0, (n, R, i, j)
                count += 1
    return count


def radial():
    """Check signs in the 3D eigenfunction substitution and the shell inequality."""
    def formula(r):
        x = pi*r
        z = sin(x)/x
        average = 3*(sin(x)-x*cos(x))/x**3
        gp = 1/(pi*pi*average)
        dz = (cos(x)-z)/r
        db = -r/3
        assert abs(gp*dz-db) < 5e-12
        assert 0 < pi*pi*z*gp <= 1
        return gp

    table = [formula(i/1000) for i in range(1, 1000)]
    assert all(s < t for s, t in zip(table, table[1:]))
    # Ignore the constant surface area factor in L. The volume mean
    # of L(r)=log r (n=2) or -r^(2-n)/(n-2) is explicit.
    tested = 0
    for n in (2, 3, 4, 6, 10):
        L = (lambda r: log(r)) if n == 2 else (lambda r: -r**(2-n)/(n-2))
        mean_L = -0.5 if n == 2 else -n/(2*(n-2))
        assert mean_L > L(0.25)
        for j in range(1, 100):
            s = j/100
            # Average of (L(r)-L(s))_+ in the ball, by Fubini.
            value = L(1)-L(s)-(1-s*s)/2
            loss = value-max(L(0.25)-L(s), 0)
            assert loss >= 0.25*(1-s)**2 and value >= 0
            tested += 1
    return len(table), tested


def endpoints():
    # Quadratic ellipsoid deficit in units of the torsion of the unit ball.
    for n in (2, 3, 4, 5, 11):
        t = 1e-4
        loss = 1 - n/(n+4*sin_h(t)**2)
        assert abs(loss/t**2-4/n) < 1e-6
        for m in (1, 2, 4, 8):
            p = F(n, 2) - F(1, 2*m)
            assert n+4-2*n/p < n
        assert n+4-2*n/F(n, 2) == n
    return 5


def sin_h(t):
    from math import sinh
    return sinh(t)


def mixed_exponents():
    """Critical mixed norms and the two independent translation exponents."""
    count = 0
    half = F(1, 2)
    for N in [F(2) + F(j, 13) for j in range(1, 40)] + list(map(F, range(3, 86))):
        for s in [F(j, 36) for j in range(18)] + [half-F(1, 10**5)]:
            K = 2*N/(N-2)
            P, Q, R = N/(2-s), N/(1-s), 2*N/(N-2+2*s)
            L, d = 2*N/(N-2*s), 2*(N-1)/(N-2*s)
            assert 1 < d < 2 <= L and 1 < P < N
            assert 1/P + 1/K + 1/R == 1 and 1/K + 1/Q == 1/L
            assert (d-1)/K + d/Q + half == d/K + (d-1)/Q + 1/P == 1
            assert L*(1-2*s) + d*(2*s) == 2
            # The input and test residuals have complementary powers.
            assert (1 + N/2 - N/P) + (1-s) == N/2
            if P < 2:
                weight = N/2+s-1
                assert 0 < weight < 1
                assert weight/2 + (1-weight)/K == 1-1/P
                for n in range(2, int(N)+1):
                    assert 1 - n*(1/P-half) >= weight
            assert 2 + N/2 - s - N/P == N/2
            count += 1
    # In dimension two the source on a missing ball gives order t.
    for j in range(100):
        s = F(j, 200)
        p = 2/(2-s)
        assert 3 - 2/p - s == 1
    # Divide area and torsion by pi.  These are the leading coefficients
    # of the changes after restoring area for both deficits.
    assert 2*F(1, 8) - F(1, 4) == 0
    return count


def fixed_torsion():
    """Energy, interpolation and concentration powers on fixed-torsion domains."""
    count = 0
    half = F(1, 2)
    for n in map(F, range(2, 38)):
        d = 1 + n/2  # delta = r^d
        assert 2*d - n == 2  # exterior mass / energy split
        for s in [F(j, 28) for j in range(14)] + [half-F(1, 10**6)]:
            P = n/(1-s)
            alpha = 2-s-n/2
            assert half <= 1-1/P and n/P+s == 1
            assert d*(1-2/P) + 2/P == n/2+s
            assert d-half >= n/2+s and d == (n/2+s)+(1-s)
            assert (2*n-1)/(4*n) + 1/(4*n) == half
            if P > 2:
                R = 2*n/(n-2+2*s)
                assert 1/R + 1/P == half
            else:
                assert n == 2 and s == 0
                assert F(3, 8) + half + F(1, 8) == 1
                assert d-half-half == 1
            if n > 2:
                K = 2*n/(n-2)
                assert 1/K + 1/n == half
                assert (d-1)*2/n == 1
                assert 2/n + (1-2/n)/2 == 1-1/K
                assert alpha+n/K == 1-s
                if n >= 5:
                    K2 = 2*n/(n-4)
                    assert 2/n + 1/K2 == half and 1/n + 1/K2 == 1/K
                elif n == 4:
                    assert F(1, 6)+F(1, 12) == 1/K
                    assert (d-F(3, 2))*F(2, 3) == 1
                else:
                    assert d-F(3, 2) == 1
            if alpha < 0:
                q_star = -n/alpha
                assert q_star > K and alpha+n/q_star == 0
            inv_q_values = {F(0), F(1, 300), F(1, 6), half, 1-1/P, F(1)}
            if n == 3:
                p_star = 24/(23+2*s)
                q_inv = 1-1/p_star
                assert (alpha+3*q_inv)/5 == 3*q_inv
                inv_q_values.add(q_inv)
            for iq in sorted(inv_q_values):
                ip = 1-iq
                beta = 2+n/2-s-n*ip
                assert beta == alpha+n*iq
                assert (beta >= d) == (n*ip+s <= 1)
                if ip <= 1/P:
                    assert d*(1-2*ip)+2*ip >= n/2+s
                elif ip <= half+1/n and ip < 1:
                    assert d - n*(ip-1/P) == beta
                    assert 1+n/2-n*ip + 1-s == beta
                    if n == 2 and iq < F(2, 5):
                        theta = 4*iq/(2-iq)
                        assert theta*F(2, 5)+(1-theta)*iq/5 == iq
                        assert theta > 2*iq
                elif n >= 3 and beta > 0:
                    a = n*(half-iq)/2
                    assert half < a < 1-s/2
                    assert 2*(1-a-s/2) == 1-s + 2*(half-a) == beta
                if n == 3:
                    # l^{alpha*q-9}, with a strict margin at the transition.
                    assert (beta/5 < 3*iq) == (ip < (23+2*s)/24)
                    if iq:
                        assert min(15*iq, 15*iq+alpha-9*iq) >= min(beta,15*iq)
                elif n == 4 and s == 0:
                    assert 4*d-6 >= 4
                count += 1
    return count


def interior_holes():
    """Solve the 3D annulus exactly and restore torsion by a dilation.

    Common factor 4*pi is suppressed. The radial ground state on [l,1]
    is proportional to sin(pi*(r-l)/(1-l))/r. Ratios of fifth powers of
    the eigenvalues after the dilation are rational.
    """
    count = 0
    for j in range(5, 35):
        l = F(1, 2**j)
        A, B = 1+l+l*l, l*(1+l)
        def value(t):
            return (A-t*t-B/t)/6
        assert value(l) == value(F(1)) == 0 and value(F(1, 2)) > 0
        mass = (A*(1-l**3)/3 - (1-l**5)/5 - B*(1-l*l)/2)/6
        energy = (4*(1-l**5)/5 - 2*B*(1-l*l) + B*B*(1/l-1))/36
        assert mass == energy
        ratio = 45*mass
        assert 0 < ratio < 1
        assert abs((1-ratio)/l-F(5, 4)) < 4*l
        fifth = ratio**2/(1-l)**10
        assert abs((fifth-1)/l-F(15, 2)) < 60*l
        count += 1
    return count

 
if __name__ == "__main__":
    print("Fixed torsion power checks:", fixed_torsion())
    print("Exact three-dimensional annuli:", interior_holes())
    print("Joint data and target exponents verified:", mixed_exponents())
    print("Rational choices of N verified:", exponents())
    print("Exact integrated polynomial pairs, both identities:", identities())
    values, measures = radial()
    print("3D ball quotient tests:", values)
    print("Positive shell kernels tested:", measures)
    print("Endpoint dimension tests:", endpoints())
    print("Finite checks completed. The analytic arguments are in the paper.")
