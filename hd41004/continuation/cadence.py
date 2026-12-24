"""Evaluate short and long RV schedules with two or four period bands."""
import argparse
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from scipy.special import logsumexp

import binary as b
import rv_design as rv


def log_density(centers, x):
    # Constant normalisation is the same in both classes. Limit memory per block.
    def block(q):
        d = cdist(q, centers, metric="sqeuclidean")
        d *= -0.5
        return logsumexp(d, axis=1) - np.log(len(centers))

    return np.concatenate([block(x[k : k + 512]) for k in range(0, len(x), 512)])


def project(jd, degree):
    """Orthonormal residual coordinates after profiled polynomial drift."""
    if len(jd) <= degree + 1:
        raise ValueError("No contrast after nuisance fit")
    x = (jd - jd.mean()) / b.YEAR
    X = np.vander(x, N=degree + 1, increasing=True)
    return np.linalg.qr(X, mode="complete")[0][:, degree + 1 :]


def simulate(train, test, jd, noise, sigma=10.0, degree=1):
    W = project(jd, degree)
    short, long = [v @ W / sigma for v in train]
    count = noise.shape[1]
    groups = []
    for k, signals in enumerate(test):
        # Stratified draws from the second scramble, plus fresh error vectors.
        pos = np.floor((np.arange(count) + 0.5) * len(signals) / count).astype(int)
        groups.append((signals[pos] / sigma + noise[k]) @ W)
    q = np.concatenate(groups)
    score = log_density(short, q) - log_density(long, q)
    return np.mean(score[:count] > 0), np.mean(score[count:] <= 0)


def select(draws):
    p = draws[:, 0]
    # Descriptive period bands fixed before the cadence comparison.
    return draws[np.abs(p - 963) <= 38], draws[p >= 1300]


def schedules():
    # Illustrative dates on the visibility grid. The short programme retains
    # the 3-visit design with staggered additions across the observing seasons.
    anchors = ["2027-01-01", "2028-02-15", "2029-03-15"]
    yield "three", anchors
    for name, extra in (
        ("compact", ["2027-02-15", "2028-10-01", "2027-12-01"]),
        ("extended", ["2030-01-01", "2031-02-15", "2032-03-15"]),
    ):
        for n in (1, 2, 3):
            yield name + str(n + 3), sorted(anchors + extra[:n])
    yield "annual6", ["%d-02-15" % year for year in range(2027, 2033)]


def four_groups(draws, jd):
    # Disjoint intervals cover the entire fitted range, including 1001-1300 d.
    p = draws[:, 0]
    index = np.select([p < 925, p <= 1001, p < 1300], [0, 1, 2], default=3)
    return [rv.forecast_rv(draws[index == i], jd) for i in range(4)]


def confusion(work, out, names, jd, programs, scenario="reference"):
    with np.load(work / "draws.npz") as draws:
        first, second = draws["free15"], draws["free42"]
    if scenario == "lowK":
        # Keep the original classifier. Test it on lower-amplitude signals only.
        second = second[second[:, 4] < 100.0]
    elif scenario == "phase":
        # Discard the old phase for both samples. Within each proposed programme
        # the signal is still one phase-coherent Keplerian.
        rng = np.random.default_rng(187)
        for group in (first, second):
            group[:, 2] = rng.uniform(-0.5, 0.5, len(group))
    elif scenario == "reverse":
        first, second = second, first
    elif scenario != "reference":
        raise ValueError("Unknown cadence scenario")
    train, check = [four_groups(a, jd) for a in (first, second)]
    if not all(len(group) for group in train + check):
        raise ValueError("Need samples in all period groups")
    cases = []
    count = 2048
    noise = np.random.default_rng(1937).standard_normal((4, count, len(names)))
    for program, obs in programs:
        idx = [names.index(d) for d in obs]
        for degree, sigma in [(1, 10.0)] if len(obs) == 3 else [(1, 10.0), (2, 20.0)]:
            W = project(jd[idx], degree)
            centroids = [v[:, idx] @ W / sigma for v in train]
            confusion_rows = []
            for k, signals in enumerate(check):
                pos = np.floor((np.arange(count) + 0.5) * len(signals) / count).astype(int)
                q = (signals[pos][:, idx] / sigma + noise[k][:, idx]) @ W
                scores = np.column_stack([log_density(c, q) for c in centroids])
                freq = np.bincount(np.argmax(scores, axis=1), minlength=4) / count
                confusion_rows.append(freq)
            accuracy = np.mean(np.diag(confusion_rows))
            for k, row in enumerate(confusion_rows):
                cases.append(
                    dict(
                        program=program,
                        degree=degree,
                        sigma_mps=sigma,
                        true_band=k + 1,
                        mc_per_band=count,
                        assigned_1=row[0],
                        assigned_2=row[1],
                        assigned_3=row[2],
                        assigned_4=row[3],
                        balanced=accuracy,
                    )
                )
            print(program, degree, scenario, "four-band accuracy", round(accuracy, 4), flush=True)
    if scenario == "reference":
        b.write_table(out / "period_confusion.tsv", cases)
    return [
        dict(
            scenario=scenario,
            n_train=len(train[r["true_band"] - 1]),
            n_test=len(check[r["true_band"] - 1]),
            **r
        )
        for r in cases
    ]


def run(work, out):
    dates = rv.candidates(2032)
    grid = {r["date_utc"]: r for r in dates}
    programs = list(schedules())
    names = sorted({d for _, series in programs for d in series})
    b.write_table(out / "cadence_visibility.tsv", [grid[d] for d in names])
    jd = np.array([grid[d]["jd_utc"] for d in names])
    with np.load(work / "draws.npz") as draws:
        models = [select(draws[name]) for name in ("free15", "free42")]
    banks = [[rv.forecast_rv(group, jd) for group in model] for model in models]
    noise = np.random.default_rng(817).standard_normal((2, 4096, len(names)))
    rows = []
    for name, obs in programs:
        idx = [names.index(d) for d in obs]
        train, test = [[v[:, idx] for v in model] for model in banks]
        checks = [("linear10", 10.0, 1), ("linear20", 20.0, 1)]
        if len(obs) >= 4:
            checks.extend([("quadratic10", 10.0, 2), ("quadratic20", 20.0, 2)])
        if len(obs) == 6:
            checks.extend([("lowK", 10.0, 1), ("reverse", 10.0, 1)])
        for case, sigma, degree in checks:
            training, validation = train, test
            if case == "lowK":
                validation = [v[group[:, 4] < 100] for v, group in zip(test, models[1])]
            if case == "reverse":
                training, validation = test, train
            f, a = simulate(
                training, validation, jd[idx], noise[:, :, idx], sigma=sigma, degree=degree
            )
            rows.append(
                dict(
                    program=name,
                    n=len(idx),
                    scenario=case,
                    span_d=jd[idx[-1]] - jd[idx[0]],
                    dates_utc=" ".join(obs),
                    sigma_mps=sigma,
                    drift_degree=degree,
                    n_train_near=len(training[0]),
                    n_train_long=len(training[1]),
                    n_test_near=len(validation[0]),
                    n_test_long=len(validation[1]),
                    mc_per_band=noise.shape[1],
                    near_correct=f,
                    long_correct=a,
                    balanced=(f + a) / 2,
                )
            )
        print(
            name,
            [(q["scenario"], round(q["balanced"], 3)) for q in rows if q["program"] == name],
            flush=True,
        )
    b.write_table(out / "cadence.tsv", rows)
    confusion(work, out, names, jd, programs)
    contrast = [(k, v) for k, v in programs if k in ("compact6", "extended6")]
    stress = []
    for scenario in ("lowK", "phase", "reverse"):
        stress.extend(confusion(work, out, names, jd, contrast, scenario))
    b.write_table(out / "cadence_stress.tsv", stress)


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--work", type=Path, default=Path("work/rv"))
    cli.add_argument("--out", type=Path, default=Path("followup"))
    args = cli.parse_args()
    run(args.work, args.out)
