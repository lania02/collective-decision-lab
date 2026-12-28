"""Enclose the asymptotic constants in the paper, using python-flint 0.9.0.

The series tail bounds and the angular integral are proved in the paper.
No angular quadrature, fitted coefficients, or sample grid data are used.
"""
from flint import arb, ctx


def require(test, reason):
    if not test:
        raise ArithmeticError(reason)


def signed_radius(r):
    """The symmetric interval of radius at least r."""
    return arb(0, r.upper())


def constants(last=1024, steps=524288):
    pi = arb.pi()
    c = pi*pi/96
    kappa = pi*pi/(9*arb(3).sqrt())
    pole = 1-2*arb(2).sqrt()/pi
    residual = kappa*(arb.const_euler()-1)
    squares = 8*pole**2
    for r in range(2, last+1):
        a = pi/(4*r)
        factor = a.sin()/(2*a)
        b = arb(0)
        for j in range((r+1)//2):
            u = (2*j-r+1)*a
            ell = factor*((r+1)*(u/(r+1)).cos()-(r-1)*(u/(r-1)).cos())-1
            mult = 8 if 2*j == r-1 else 16
            b += mult*abs(ell)
            squares += mult*ell**2
        residual += b-kappa/r
    residual += signed_radius(4*(1+7*c)/last**2)
    squares += arb(0).union(16*c*c/last**2)
    rms = (squares/12).sqrt()

    # x = s^2. Each ball contains a full subinterval, including both ends.
    # A(x) is the exact integral in v of the difference of absolute values.
    integral = arb(0)
    root3 = arb(3).sqrt()
    for i in range(steps):
        x = arb(2*i+1, 1)/(2*steps)
        p = 1/(12*(1-x/6)**2) + c*(1-x/6)
        q = -c*x/6
        delta = 1-x*p/c
        if i == 0 or delta.contains(0):
            value = arb(0, arb(1)/4)  # |H| <= 1/4, even across either switch
        else:
            z = delta*delta.sqrt()/(3+x*q/c).sqrt() if delta > 0 else arb(0)
            value = p+q/3+4*c/(3*x)*(z-1/root3)
        require(value.is_finite(), ("integrand", i))
        integral += value
    integral *= arb(4)/steps
    constant = 8*pole + arb(18)/5 + residual + integral
    return residual, integral, constant, rms


if __name__ == "__main__":
    ctx.prec = 128
    series, integral, value, rms = constants()
    require(arb(-606396)/10**6 < series < arb(-606382)/10**6, "series")
    require(arb(167846)/10**6 < integral < arb(167896)/10**6, "integral")
    require(arb(39589)/10000 < value < arb(39590)/10000, "C")
    require(arb(833386)/10000000 < rms < arb(833388)/10000000, "RMS")
    for label, x in (("Lambert residual", series), ("polar correction", integral),
                     ("constant C", value), ("RMS coefficient", rms)):
        print(label, x.lower().str(13), "to", x.upper().str(13))
