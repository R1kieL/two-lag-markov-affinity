"""Two clock speeds per cell for the mean-one inverse-square band.

The integer index is zero based. No array of all settings is needed.
Use Decimal for speeds. The mass per speed is an exact Fraction.
"""
from argparse import ArgumentParser
from decimal import Decimal, localcontext
from fractions import Fraction
from secrets import randbelow


def pair(cells: int, j: int, digits: int = 50):
    """Return two speeds and their common mass at cell j of cells."""
    if type(cells) is not int or type(j) is not int or not (0 <= j < cells):
        raise ValueError("Use integers with 0 <= j < cells")
    if type(digits) is not int or digits < 2*len(str(cells))+5:
        raise ValueError("Use at least 2*len(str(cells))+5 significant digits")
    t = 3*cells+j
    numerator = 2*((j*j) % (2*cells))+1
    with localcontext() as ctx:
        ctx.prec = digits+len(str(cells))+12
        a = 1/(4*(Decimal(4)/3).ln())
        width = a/(3*cells)
        left = width*t
        center = width*t*(t+1)*(1+Decimal(1)/t).ln()
        shift = (center-left)*abs(numerator-2*cells)/(2*cells)
        lo, hi = center-shift, center+shift
        ctx.prec = digits
        return +lo, +hi, Fraction(6*cells, t*(t+1))


def _choose(cells, rand):
    """Choose a setting by exact integer rejection sampling.

    rand(N) should return an independent uniform integer in [0,N).
    The number of trials has mean 4/3.
    """
    if type(cells) is not int or cells < 1:
        raise ValueError("cells must be a positive integer")
    while True:
        j = rand(cells)
        t = 3*cells+j
        if rand(t*(t+1)) < 9*cells*cells:
            return j, rand(2)


def sample(cells: int, digits: int = 50, rand=randbelow):
    """Choose a speed with exact mass, then compute its decimal approximation."""
    j, side = _choose(cells, rand)
    return pair(cells, j, digits)[side]


def tick_intervals(cells, j, side, ticks):
    """Yield enclosing rational intervals for the unrounded tick coordinate."""
    if not (0 <= j < cells and side in (0, 1) and ticks > 0):
        raise ValueError("Invalid cell, side or tick count")
    t = 3*cells+j
    phase = 2*((j*j) % (2*cells))+1
    center = 2*cells
    factor = Fraction(center+(2*side-1)*abs(phase-center), center)
    base, scale = Fraction(j*ticks, cells), Fraction(ticks, cells)*factor
    partial = Fraction(0)
    power = 1
    k = 0
    while True:
        # Two consecutive sums enclose the alternating logarithm expansion.
        upper = partial+Fraction(1, power*(k+1)*(k+2))
        partial = upper-Fraction(1, power*t*(k+2)*(k+3))
        yield base+scale*partial, base+scale*upper
        k += 2
        power *= t*t


def sample_tick(cells: int, ticks: int, rand=randbelow):
    """Exact tick index, 0 to ticks inclusive. No floating-point calculation."""
    if type(ticks) is not int or ticks < 1:
        raise ValueError("ticks must be a positive integer")
    j, side = _choose(cells, rand)
    bits, size = 0, 1
    for low, high in tick_intervals(cells, j, side, ticks):
        bits = (bits << 16)+rand(1 << 16)
        size <<= 16
        low += Fraction(bits, size)
        high += Fraction(bits+1, size)
        same = low//1
        if high//1 == same:
            return same


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cells", type=int)
    parser.add_argument("--index", type=int, help="Show the pair in this cell")
    parser.add_argument("--digits", type=int)
    parser.add_argument("--ticks", type=int, help="Sample an index on this many grid cells")
    args = parser.parse_args()
    if args.ticks is not None and args.index is not None:
        parser.error("Use either --ticks or --index")
    prec = args.digits if args.digits is not None else max(50, 2*len(str(args.cells))+5)
    if args.ticks is not None:
        print(sample_tick(args.cells, args.ticks))
    elif args.index is None:
        print(sample(args.cells, prec))
    else:
        x1, x2, p = pair(args.cells, args.index, prec)
        print("First speed", x1)
        print("Second speed", x2)
        print("Probability of each speed", p)
