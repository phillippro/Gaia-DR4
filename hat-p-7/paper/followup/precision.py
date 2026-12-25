"""Two design calculations for a NEW campaign. No cluster interaction."""
from argparse import ArgumentParser
from math import ceil, log, log1p
from statistics import NormalDist


def zero_target(upper=.01, confidence=.95):
    """Minimum independent opportunities to give P(Y=1) <= upper if none is seen."""
    if not 0 < upper < 1 or not 0 < confidence < 1:
        raise ValueError("Upper probability and confidence must lie strictly between 0 and 1.")
    n = ceil(log1p(-confidence)/log1p(-upper))
    assert n*log1p(-upper) <= log1p(-confidence) + 1e-12
    return n


def paired_precision(only1, only0, half_pp, confidence=.95):
    """Planning approximation. D=Y1-Y0 is +1, -1 or 0. Var(D)=E(D^2)-E(D)^2."""
    if not (only1 >= 0 and only0 >= 0 and only1+only0 <= 1 and
            0 < half_pp <= 100 and 0 < confidence < 1):
        raise ValueError("Check discordance probabilities, interval half-width and confidence.")
    variance = only1+only0-(only1-only0)**2
    if variance <= 0:
        raise ValueError("Degenerate pilot. Use a positive variance design scenario.")
    z = NormalDist().inv_cdf((1+confidence)/2)
    return ceil(variance*(100*z/half_pp)**2)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--upper", type=float, default=.01, help="zero-event upper fraction")
    p.add_argument("--only-with", type=float, default=33/96)
    p.add_argument("--only-without", type=float, default=3/96)
    p.add_argument("--half-pp", type=float, default=5., help="desired half-width in percentage points")
    args = p.parse_args()
    try:
        n = zero_target(args.upper)
        m = paired_precision(args.only_with,args.only_without,args.half_pp)
    except ValueError as e:
        p.error(str(e))
    print("Independent draws with one phase each. No allowance for missing outcomes.")
    print(f"Zero events and a one-sided 95% upper bound of {100*args.upper:g}% need {n} draws.")
    print(f"Planning probabilities of discordance are {args.only_with:.4f} and {args.only_without:.4f}.")
    print(f"A two-sided normal 95% half-width of {args.half_pp:g} points suggests {m} pairs.")
    print("Use design-specific simulations for final planning, especially with rare events or multiple phases.")
