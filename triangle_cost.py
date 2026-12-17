"""Certify the two minimum costs for a three-state binary readout.

Use exact normalized correlations r >= 0 and s < r^2, and the probability
of the observed level produced by the single microscopic state. If this
assignment is unknown, test both p and 1-p. Each cost is per sampling lag
(entropy in k_B, affinity dimensionless). See Sections 29-33 of binary_clock.
"""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import floor, isqrt

from mpmath import iv


def _iv(q):
    return iv.mpf(q.numerator)/q.denominator


def _atanh(z):
    return iv.log((1+z)/(1-z))/2


def _decimal(n, digits):
    scale = 10**digits
    return ("-" if n < 0 else "")+f"{abs(n)//scale}.{abs(n)%scale:0{digits}d}"


def _enclose(lo, hi, digits):
    """Outward decimal display, with every endpoint checked by interval comparison."""
    scale = 10**digits
    left, right = -scale, scale
    for _ in range(1000):
        if _iv(F(left, scale)) < lo and hi < _iv(F(right, scale)):
            break
        left *= 2
        right *= 2
    else:
        raise ArithmeticError("Decimal endpoints could not be bracketed.")
    while right-left > 1:
        mid = (left+right)//2
        if _iv(F(mid, scale)) < lo:
            left = mid
        else:
            right = mid
    right = left+1
    while not hi < _iv(F(right, scale)):
        right += 1
        if right-left > 3:
            raise ArithmeticError("Cost enclosure too wide for the requested digits.")
    return _decimal(left, digits), _decimal(right, digits)


class _Triangle:
    def __init__(self, r, s, p):
        self.r, self.p, self.d = r, p, r*r-s
        if not (0 <= r < 1 and 0 < self.d < 1-r*r and 0 < p < 1):
            raise ValueError("Require r in [0,1), 0 < r^2-s < 1-r^2, and 0 < p < 1.")
        self.root = iv.sqrt(_iv(p))
        self.y, self.rho = iv.sqrt(_iv(self.d)), _iv(r)
        self.loss = -iv.log(_iv(r*r+self.d))/2
        self.sin2 = 2*self.rho*self.y/_iv(r*r+self.d)
        b0 = _iv(3*p-1)/(2*self.root)
        # b0 = -1 for p = 1/9. The positive endpoint +1 requires p = 1.
        i, _, h, _ = self.integrals(b0, p == F(1, 9))
        gap = self.loss-i/self.root-h
        if gap < 0:
            raise ValueError("No three-state fit for this singleton assignment.")
        if not gap > 0:
            raise ArithmeticError("Directed boundary unresolved at working precision.")
        # Interior rational anchor near b0. Its feasibility is checked independently.
        scale = 10**(iv.dps//2)
        sq = isqrt(floor((3*p-1)**2*scale**2/(4*p)))
        self.anchor = F(sq if p >= F(1, 3) else -sq, scale)
        if self.point(self.anchor) is None:
            raise ArithmeticError("Could not certify an interior anchor.")

    def integrals(self, b, unit=False):
        """I, I', D, D' from integrating in tan(angle)."""
        r, y = self.rho, self.y
        h = r-b*y
        if unit:
            i = y/h
            di = i**2+2*b*i**3/3
        else:
            if b*b < 1:
                w = iv.sqrt(1-b*b)
                i = iv.atan2(w*y, h)/w
            elif b*b > 1:
                w = iv.sqrt(b*b-1)
                if not h-w*y > 0:
                    raise ArithmeticError("Angular denominator unresolved at working precision.")
                i = _atanh(w*y/h)/w
            else:
                raise ArithmeticError("Integral formula unresolved near |b| = 1.")
            di = (1-r*h/(r*r+y*y-2*b*r*y)+b*i)/(1-b*b)
        d = b*i+iv.log(1-b*self.sin2)/2
        dd = i+b*di-self.sin2/(2*(1-b*self.sin2))
        return i, di, d, dd

    def point(self, arg):
        """Return (cost, derivative) for both objectives, or None outside the open domain."""
        if arg >= 1 and (self.d >= self.r**2 or
                         4*arg**2*self.r**2*self.d >= (self.r**2+self.d)**2):
            return None
        b = _iv(arg)
        i, di, d, dd = self.integrals(b, abs(arg) == 1)
        p, sp = _iv(self.p), self.root
        x = (self.loss-d)/i
        alt = (1-p)*x+2*b
        if sp*x < 1 or alt < 2*sp:
            return None
        if not (sp*x > 1 and alt > 2*sp):
            raise ArithmeticError("Scalar feasibility unresolved at working precision.")
        dx = -(dd+x*di)/i
        aff = 4*_atanh(1/(sp*x))+2*_atanh(2*sp/alt)
        slope = -4*sp*dx/(p*x**2-1)-4*sp*((1-p)*dx+2)/(alt**2-4*p)
        coeff = sp*(1-p)
        return (aff, slope), (coeff*i*aff, coeff*(di*aff+i*slope))

    def minimum(self, objective, digits):
        def sign(b):
            result = self.point(b)
            if result is None:
                return -1 if b < self.anchor else 1
            derivative = result[objective][1]
            return -1 if derivative < 0 else (1 if derivative > 0 else 0)

        lo, hi = self.anchor-1, self.anchor+1
        for _ in range(250):
            if sign(lo) < 0 and sign(hi) > 0:
                break
            width = hi-lo
            lo -= width
            hi += width
        else:
            raise ArithmeticError("Unable to bracket this optimum.")
        for _ in range(5*digits+50):
            mid = (lo+hi)/2
            direction = sign(mid)
            if direction < 0:
                lo = mid
            elif direction > 0:
                hi = mid
            else:
                # A derivative interval containing zero is not a sign test.
                a, b = (lo+mid)/2, (mid+hi)/2
                if not sign(a) < 0 or not sign(b) > 0:
                    raise ArithmeticError("Derivative unresolved at working precision.")
                lo, hi = a, b
        left, right = self.point(lo), self.point(hi)
        if left is None or right is None:
            raise ArithmeticError("Root too close to a feasibility boundary.")
        value, slope = left[objective]
        if not slope < 0 or not right[objective][1] > 0:
            raise ArithmeticError("Root bracket lost.")
        # The tangent line at the left endpoint is a global lower bound.
        return {"minimum": _enclose(value+slope*_iv(hi-lo), value, digits),
                "b": _enclose(_iv(lo), _iv(hi), digits)}


def triangle_costs(r, s, *, singleton="1/2", digits=10):
    if not isinstance(digits, int) or not 1 <= digits <= 24:
        raise ValueError("Use 1 to 24 decimal places.")
    previous = iv.dps
    try:
        iv.dps = 100+2*digits
        tri = _Triangle(*(F(str(x)) for x in (r, s, singleton)))
        return {key: tri.minimum(i, digits) for i, key in enumerate(("affinity", "entropy"))}
    finally:
        iv.dps = previous


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("r")
    parser.add_argument("s")
    parser.add_argument("--singleton", default="1/2")
    parser.add_argument("--digits", type=int, default=10)
    try:
        results = triangle_costs(**vars(parser.parse_args()))
    except (ArithmeticError, ValueError) as error:
        parser.error(str(error))
    print("Three states, stationary continuous time, even states, exact data.")
    for key, row in results.items():
        print(f"{key}: {row['minimum'][0]} < minimum < {row['minimum'][1]}"
              f" at {row['b'][0]} < b < {row['b'][1]}")
