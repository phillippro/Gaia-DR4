import rebound, numpy as np, pandas as pd, multiprocessing as mp, time

Pgrid = np.array([1.0, 1.3, 1.7, 2.2, 2.8, 3.5, 4.5, 5.6, 6.8, 8.5, 10.0, 12.0])
M = 0.93
B = 9.3
Po = 185.387
eout = 0.4323
R = 0.99 / 215.032


def run(q):
    P, e, I, m, years, steps, seed = q
    rng = np.random.default_rng(seed)
    s = rebound.Simulation()
    s.units = ("day", "AU", "Msun")
    s.add(m=M)
    s.add(
        m=m / 332946,
        P=P,
        e=e,
        inc=np.deg2rad(I),
        omega=rng.uniform(0, 2 * np.pi),
        Omega=rng.uniform(0, 2 * np.pi),
        M=rng.uniform(0, 2 * np.pi),
    )
    s.add(m=B, P=Po, e=eout, M=rng.uniform(0, 2 * np.pi))
    s.move_to_com()
    s.integrator = "whfast"
    s.dt = P / steps
    a = s.particles[1].orbit(primary=s.particles[0]).a
    s.exit_max_distance = 6
    s.exit_min_distance = R
    E = s.energy()
    mx = 0
    amin = 1
    amax = 1
    state = "survive"
    t = 0
    try:
        for t in np.arange(0, years * 365.25 + 1, 365.25):
            s.integrate(t, exact_finish_time=0)
            p = s.particles[1].orbit(primary=s.particles[0])
            mx = max(mx, p.e)
            amin = min(amin, p.a / a)
            amax = max(amax, p.a / a)
            if p.e >= 1 or p.a / a < 0.5 or p.a / a > 2:
                state = "axis"
                break
            if p.a * (1 - p.e) < R:
                state = "contact"
                break
    except rebound.Encounter:
        state = "contact"
    except rebound.Escape:
        state = "escape"
    return [*q, state, s.t / 365.25, mx, amin, amax, abs(s.energy() / E - 1)]


if __name__ == "__main__":
    tasks = [
        (P, e, I, 30, 1000, 32, j + 700)
        for j, (P, e, I) in enumerate(
            (p, e, i)
            for p in Pgrid
            for e in [0, 0.25]
            for i in [0, 30, 60, 90, 120, 150, 180]
        )
    ]
    tasks += [
        (P, 0.1, 10, m, 10000, 32, 900 + j)
        for j, (P, m) in enumerate([(3.5, 1), (5.6, 30), (6.8, 300), (8.5, 30)])
    ]
    with mp.Pool(5) as pool:
        with open("dyn.csv", "w") as file:
            print(
                "P,e,I,m,years,steps,seed,state,duration,emax,amin,amax,energy",
                file=file,
            )
            for r in pool.imap_unordered(run, tasks):
                print(*r, sep=",", file=file, flush=True)
