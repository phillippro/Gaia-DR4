"""Band-count sensitivities and idealised planning power. No fitted selection function."""
from math import log10, erfc, sqrt, pi, fsum, exp, lgamma, log, log1p
from collections import Counter
from functools import lru_cache
from reduce import MASS

MASS_GROUPS = (*MASS, (0.3, 20))

REGIONS = ("inside", "line", "outside")


def bin_number(x, width):
    if -3 * width <= x < -width:
        return -1
    if -width <= x < width:
        return 0
    if width <= x < 3 * width:
        return 1
    return None


def offsets(star, orbit):
    m = float(star["mass_c"])
    a = float(orbit["axis_med"])
    return {
        "nominal": log10(a / (2.7 * m)),
        "fixed_au": log10(a / 2.7),
        "fixed_period": (2 / 3) * log10(float(orbit["per_med"]) / 1400),
        "nearby_observed": log10(a / (2.43388576364 * m ** 0.274522726078)),
    }


def counts(hosts, signals):
    data = [v for v in signals if v["status"] in ("K", "C") and v["hostname"] in hosts]
    stats = []
    for lo, hi in MASS_GROUPS:
        for width in (0.05, 0.075, 0.10):
            for family in ("nominal", "fixed_au", "fixed_period", "nearby_observed"):
                numbers = Counter()
                names = set()
                for v in data:
                    if not lo <= float(v["mass_med"]) < hi:
                        continue
                    name = v["hostname"]
                    k = bin_number(offsets(hosts[name], v)[family], width)
                    if k is not None:
                        names.add(name)
                        numbers[k] += 1
                stats.append(
                    dict(
                        lower=lo,
                        upper=hi,
                        half_width_dex=width,
                        centre=family,
                        inside=numbers[-1],
                        central=numbers[0],
                        outside=numbers[1],
                        companions=sum(numbers.values()),
                        unique_hosts=len(names),
                    )
                )
    return stats


def average_peak(x0, x1):
    # Gaussian in log radius, integrated in units of its own width.
    return (sqrt(pi / 2) * (erfc(x0 / sqrt(2)) - erfc(x1 / sqrt(2)))) / (x1 - x0)


def central_probability(factor, efficiency):
    amp = factor - 1
    centre = (1 + amp * average_peak(-1, 1)) * efficiency[1]
    sides = (1 + amp * average_peak(1, 3)) * (efficiency[0] + efficiency[2])
    return centre / (centre + sides)


@lru_cache(maxsize=None)
def rejection(n, null, alpha):
    # One-sided binomial test for an excess. Do not randomize the decision at a boundary.
    survival = 0.0
    for k in range(n, -1, -1):
        add = exp(
            lgamma(n + 1)
            - lgamma(k + 1)
            - lgamma(n - k + 1)
            + k * log(null)
            + (n - k) * log1p(-null)
        )
        if survival + add > alpha:
            return k + 1, survival
        survival += add
    raise ValueError("Check probability")


def power(n, null, alternative, alpha=0.05):
    critical, size = rejection(n, null, alpha)
    tail = fsum(
        exp(
            lgamma(n + 1)
            - lgamma(k + 1)
            - lgamma(n - k + 1)
            + k * log(alternative)
            + (n - k) * log1p(-alternative)
        )
        for k in range(critical, n + 1)
    )
    return critical, size, tail


def planning(count, recovery):
    output = []
    for lo, hi in MASS_GROUPS:
        obs = next(
            c
            for c in count
            if (c["lower"], c["upper"]) == (lo, hi)
            and c["half_width_dex"] == 0.075
            and c["centre"] == "nominal"
        )
        by_bin = {
            r["zone"]: r["selected"] / r["trials"]
            for r in recovery
            if (r["lo"], r["hi"]) == (lo, hi) and r["group"] == "all"
        }
        for kind, efficiency in (
            ("equal", [1.0, 1.0, 1.0]),
            ("rv_reference", [by_bin[tag] for tag in REGIONS]),
        ):
            p0 = central_probability(1.0, efficiency)
            p1 = central_probability(2.0, efficiency)
            n = obs["companions"]
            cutoff, size, at_n = power(n, p0, p1)
            sizes = [power(i, p0, p1)[2] for i in range(1, 301)]
            if min(sizes[-30:]) <= 0.80:
                raise ValueError("Upper limit too small")
            output.append(
                dict(
                    lower=lo,
                    upper=hi,
                    response=kind,
                    p_smooth=round(p0, 6),
                    p_doubled=round(p1, 6),
                    local_n=n,
                    critical_central=cutoff,
                    null_size=round(size, 6),
                    power_current=round(at_n, 6),
                    first_80=next(i for i, v in enumerate(sizes, 1) if v >= 0.8),
                    last_below_80_to_300=max(i for i, v in enumerate(sizes, 1) if v < 0.8),
                    power_at_200=round(sizes[199], 6),
                )
            )
    return output
