"""Optimistic timing precision after fitting a linear ephemeris.

Input is a tab-delimited observing schedule, with bjd_tdb and sigma_s. These
are epoch centers and independent, positive timing errors in seconds. There
are no measured transit residuals in the calculation. No data are sent out.
Run without arguments to see the assumptions and a synthetic demonstration.
"""
import argparse
import csv
import math
from pathlib import Path

C = 299792458.0           # m/s
YEAR_S = 365.25 * 86400.


def rates():
    data = Path(__file__).resolve().parents[1] / "generated/forecast.tsv"
    with data.open(encoding="utf-8", newline="") as f:
        rows = {float(r["lag_fraction"]): r for r in csv.DictReader(f, delimiter="\t")
                if float(r["psi_deg"]) == 90.}
    assert set(rows) == {1., .1}
    p, = {float(r["period_d"]) for r in rows.values()}
    return p, [float(rows[lag]["pdot_ms_yr"]) for lag in (1., .1)]


def information(dates, errors):
    """Norm of (year_s/2)t^2 projected off 1 and t, with t in years."""
    if len(dates) != len(errors) or len(set(dates)) < 3:
        raise ValueError("Use at least three distinct timing epochs with matched errors.")
    if not all(map(math.isfinite, dates)) or not all(math.isfinite(x) and x > 0 for x in errors):
        raise ValueError("Every date must be finite and every timing uncertainty finite and positive.")
    weights = [s**-2 for s in errors]
    def mean(y):
        return math.fsum(w*v for w,v in zip(weights,y))/math.fsum(weights)
    offsets = [(d-dates[0])/365.25 for d in dates]
    center = mean(offsets)
    x = [t-center for t in offsets]
    t2 = mean([t*t for t in x])
    slope = mean([t**3 for t in x])/t2
    residual = [.5*YEAR_S*(t*t - t2 - slope*t) for t in x]
    norm = math.sqrt(math.fsum(w*r*r for w,r in zip(weights,residual)))
    if not math.isfinite(norm) or norm <= 0:
        raise ValueError("The quadratic timing term is numerically unconstrained.")
    return norm, residual


def estimate(dates, errors, accel_error=None):
    """Two constant intrinsic rates, one common, locally constant acceleration."""
    n, residual = information(dates, errors)
    p, (fast, slow) = rates()
    sec = p * 86400
    delta = abs(fast-slow)/1000/sec   # yr^-1
    result = dict(N=len(dates), baseline_yr=(max(dates)-min(dates))/365.25,
                  rate_1=fast, rate_2=slow, accel_difference=delta*C,
                  peak_difference_s=max(map(abs, residual))*delta,
                  sigma_observed_ms_yr=1000*sec/n,
                  known_accel_separation=delta*n)
    if accel_error is not None:
        if not math.isfinite(accel_error) or accel_error < 0:
            raise ValueError("Supply a finite, non-negative error on the independent acceleration.")
        sigma = math.hypot(1/n, accel_error/C)
        result.update(sigma_intrinsic_ms_yr=1000*sec*sigma, separation=delta/sigma)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("schedule", nargs="?", type=Path)
    p.add_argument("--accel-error", type=float, metavar="SIGMA",
                   help="independent 1 sigma acceleration error in (m/s)/yr")
    args = p.parse_args()
    if args.schedule:
        with args.schedule.open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        try:
            dates = [float(r["bjd_tdb"]) for r in rows]
            errors = [float(r["sigma_s"]) for r in rows]
        except (ValueError, KeyError, TypeError):
            p.error("Supply tab-separated bjd_tdb and sigma_s numeric columns.")
        print("User-supplied epochs and errors. Forecast only.")
    else:
        dates = [2450000. + 365.25*i for i in range(11)]
        errors = [5.]*11
        print("SYNTHETIC EXAMPLE. Eleven annual epochs with independent 5 s errors.")
    try:
        v = estimate(dates, errors, args.accel_error)
    except ValueError as e:
        p.error(str(e))
    print(f"{v['N']} timings spanning {v['baseline_yr']:.3f} yr. Linear ephemeris removed.")
    print("Circular polar model rates (ms/yr)   %.3f   %.3f" % (v["rate_1"], v["rate_2"]))
    print("Equivalent acceleration difference (m/s/yr)    %.3f" % v["accel_difference"])
    print("Peak absolute projected difference (s)        %.3f" % v["peak_difference_s"])
    print("Error on apparent period drift (ms/yr)        %.3f" % v["sigma_observed_ms_yr"])
    print("Ideal separation with exact acceleration      %.3f sigma" % v["known_accel_separation"])
    if args.accel_error is None:
        print("Free constant acceleration. Timing alone cannot identify the intrinsic drift.")
    else:
        print("Independent acceleration error (m/s/yr)       %.3f" % args.accel_error)
        print("Error on intrinsic period drift (ms/yr)       %.3f" % v["sigma_intrinsic_ms_yr"])
        print("Conditional separation                        %.3f sigma" % v["separation"])
    print("Optimistic local approximation. Fit the full orbit, timing systematics and RVs jointly.")


if __name__ == "__main__":
    main()
