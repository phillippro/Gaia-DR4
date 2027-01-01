"""Read a published comparison and recompute the reference using Python only."""
import argparse
import csv
from math import atan2, cos, degrees, expm1, hypot, radians, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def read(name, folder="tables"):
    with (ROOT / folder / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def rows(data, **match):
    return [r for r in data if all(r[k] == str(v) for k, v in match.items())]


def one(data, **match):
    result = rows(data, **match)
    if len(result) != 1:
        raise ValueError(f"Expected one row for {match}, got {len(result)}")
    return result[0]


def pole(i, node):
    """Directed angular momentum in a common reference frame, angles in degrees."""
    i, node = radians(i), radians(node)
    return (sin(i)*sin(node), -sin(i)*cos(node), cos(i))


def separation(p, q):
    """Mutual inclination in degrees, well-conditioned near either pole."""
    x, y, z = p
    a, b, c = q
    return degrees(atan2(hypot(y*c - z*b, z*a - x*c, x*b - y*a), x*a + y*b + z*c))


def reference():
    tab = read("solar_elements", "inputs")
    pair = [one(tab, planet=name) for name in ("Jupiter", "Saturn")]
    tilt = separation(*(pole(float(r["i"]), float(r["node"])) for r in pair))
    e1, e2 = (float(r["e"]) for r in pair)
    L1, L2 = (float(r["GM"]) * sqrt(float(r["a"])) for r in pair)
    g1, g2 = sqrt(1-e1**2), sqrt(1-e2**2)
    h1, h2 = L1*g1, L2*g2
    t = radians(tilt)
    orbital = hypot(h1+h2*cos(t), h2*sin(t))
    ecc = (L1*e1**2/(1+g1) + L2*e2**2/(1+g2))/(L1+L2)
    inc = 4*h1*h2*sin(t/2)**2/((h1+h2+orbital)*(L1+L2))
    a, b = e1**2/(g1*(1+g1)), e2**2/(g2*(1+g2))
    bound = 2*sin(t/2)**2/(a+b+2*sqrt(a*b)*cos(t/2))
    return dict(tilt=tilt, x=max(e1, e2), weight=L1/(L1+L2), total=ecc+inc,
                eccentricity=ecc, inclination=inc, ratio=inc/ecc, maximum=bound)


def power_limit(information, size=.05):
    """Cauchy-Schwarz upper bound at a specified size. Information is log(1+chi²)."""
    if information < 0 or not 0 < size < 1:
        raise ValueError("Expected nonnegative information and size in (0, 1)")
    return min(1., size + sqrt(size * (1.-size) * expm1(min(information, 700.))))


def interval(row, key):
    values = [100*float(row[key+s]) for s in ("", "_lo", "_hi")]
    return f"{values[0]:.2f} [{values[1]:.2f}, {values[2]:.2f}]"


def show(case, host=None):
    solar = reference()
    print("Jupiter–Saturn at J2000")
    print(f"  max e = {solar['x']:.8f}, tilt = {solar['tilt']:.8f} deg")
    print(f"  normalized deficit = {solar['total']:.8f}, tilt/eccentricity = {solar['ratio']:.3%}")
    settings = one(read("cases"), case=case)
    print(f"{case} with {settings['n']} detected pairs, {settings['n_rv']} RV "
          f"instrument-nights and {settings['n_gaia']} Gaia transits")
    for r in rows(read("results"), case=case):
        print(f"  {r['model']}")
        print(f"    Solar-scale alignment at Solar x (%)      {interval(r, 'Fjs_solar')}")
        print(f"    Change inside 15 deg from x=.1 to .4 (pp) {interval(r, 'delta15')}")
        print(f"    Held-out score gain {float(r['delta_elpd']):+.3f}, paired SE {float(r['elpd_se']):.3f}")
    print("Brackets give 95% credible intervals. The sample is subject to selection.")
    if host:
        data = rows(read("orbit_posteriors"), case=case, host=host)
        if not data:
            raise ValueError("No published host intervals for this case and host")
        for r in data:
            print(f"{r['host']} {r['pair']} with {r['model']} (median and 95% interval)")
            for field in ("inner", "outer", "psi"):
                x = [float(r[field+"_"+s]) for s in ("median", "lo", "hi")]
                label = {"psi": "tilt, deg", "inner": "inner e", "outer": "outer e"}[field]
                print(f"  {label}: {x[0]:.4f} [{x[1]:.4f}, {x[2]:.4f}]")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=[r["case"] for r in read("cases")], default="checked")
    parser.add_argument("--host", help="Exact host label in orbit_posteriors.csv, e.g. HD145675")
    args = parser.parse_args()
    try:
        show(args.case, args.host)
    except ValueError as exc:
        parser.error(str(exc))
