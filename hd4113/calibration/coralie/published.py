"""Check or sample HD 4113 with public velocities and selectable imaging.

Run from hd4113/calibration. No network access unless --fetch is supplied.
The default (L) uses published positions. H and S read reduced H2 astrometry
from the student paper. W withholds SPHERE. All four retain both GRAVITY nights.
"""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import zipfile

from archive_headers import ROOT, WORK, OUT

NAME = "published"
RV = {"CORALIE98": 119, "CORALIE07": 93, "CORALIE14": 230, "KECK_pre": 4, "KECK_post": 13}
POSITIONS = ["literature2015", "literature2016", "GRAVITY1", "GRAVITY2"]
H2_POSITIONS = ["2016-07-20 H2", "2018-07-30 H2", "2018-07-31 H2", "2019-10-18 H2",
                "GRAVITY1", "GRAVITY2"]
# The sampler derives its seed from the output directory name.
FITSPEC = {
    "H": ("public_esa", "joint_h2", H2_POSITIONS),
    "L": (NAME, "joint_old", POSITIONS),
    "W": ("blind_esa", "joint_nosp", POSITIONS[-2:]),
    "S": ("swap_esa", "joint_swap", H2_POSITIONS),
}
MEMBER = "ResRec_JavaTool_2014/H003/H003391.d"
HIP_SHA = "bae9f03c2d8074e96bfedba5d79b56a842796d568f0e61f8bcd5262e1d76aee1"


def cache(url, path, check, fetch):
    if path.is_file():
        check(path)
        return
    if not fetch:
        raise FileNotFoundError(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    subprocess.run(["curl", "-fsSL", "--retry", "2", "--connect-timeout", "30",
                    "--max-time", "1800", "-o", str(tmp), url], check=True)
    check(tmp)
    tmp.replace(path)


def check_hip(path):
    with zipfile.ZipFile(path) as archive:
        data = archive.read(MEMBER)
    if hashlib.sha256(data).hexdigest() != HIP_SHA:
        raise ValueError("Check the HIP 3391 archive version before using changed observations")


def check_gaia(path):
    expected = json.loads((ROOT / "results/summary.json").read_text())["metadata"]["sha256"]
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("Check the Gaia release and epoch file against results/summary.json")


def prepare_inputs(fetch):
    import sources
    import prepare
    import global_frame
    import hip_check
    import orbit

    cache(orbit.URL, WORK / "epoch.xml", check_gaia, fetch)
    cache(hip_check.URL, WORK / "hip2/hip2_java.zip", check_hip, fetch)
    prepare.main(offline=not fetch)
    global_frame.main(offline=not fetch)
    hip_check.archive(compare_project=False)
    sources.run(offline=not fetch)
    with (OUT / "archive.csv").open() as stream:
        by_name = [r["dp_id"] for r in csv.DictReader(stream)]
    with (OUT / "box.csv").open() as stream:
        by_position = [r["dp_id"] for r in csv.DictReader(stream)
                       if r["target_name"] == "HD4113" and r["obs_collection"] == "CORALIE"]
    if len(by_name) != 446 or sorted(by_name) != sorted(by_position):
        raise ValueError("The two CORALIE selections disagree")


def check_model(model, positions=POSITIONS):
    import numpy as np
    from sampling import initialize
    from check_fit import predict
    from model import REFERENCE

    meta = model.meta
    assert meta["n_rv"] == RV and list(meta["n_rv"]) == list(RV)
    assert meta["rv_source"] == "public_esa" and meta["hip_source"] == "ESA Java 2014"
    assert meta["frame"] == "global" and meta["labels"] == positions
    assert (meta["n_hip"], meta["n_hip_orbits"], meta["n_gaia"], meta["n_groups"]) == (97, 30, 679, 77)
    frame = meta["tie"]
    assert (frame["input_rows"], frame["n"], frame["held_out_n"]) == (51427, 49478, 1874)
    # Reconstruct from the original ESA rows so a sign error or duplicate
    # correction in the intermediate Hipparcos table fails this check.
    cycle, dt, pf, e, n, residual, sigma = np.loadtxt(WORK / "hip2/H003391.d").T
    scan = model.rows[model.rows[:, 1] == 2]
    x = np.column_stack([e, n, dt*e, dt*n, pf])
    np.testing.assert_array_equal(scan[:, 3], sigma)
    np.testing.assert_array_equal(scan[:, 4], cycle)
    np.testing.assert_array_equal(scan[:, 11:], x)
    np.testing.assert_allclose(scan[:, 0], 2451545. + (dt - 8.75)*365.25, atol=1e-8, rtol=0)
    shift = x @ frame["hip_minus_dr4"]
    np.testing.assert_allclose(scan[:, 2] + scan[:, 5:9] @ REFERENCE[:4],
                               residual + x @ meta["raw_hip_reference"] - shift,
                               atol=2e-10, rtol=0)
    # A dense covariance and numerical integration check on independent test states.
    states = initialize(model, np.random.default_rng(3391), 6, 1)
    score, aux = model(states, True)
    assert np.isfinite(score).all()
    for p, row in zip(states[:2], aux[:2]):
        terms, offsets, beta, cov = predict(model, p)
        lower = row[35:156].reshape(11, 11)
        np.testing.assert_allclose(terms, row[6:9], atol=2e-5, rtol=1e-8)
        np.testing.assert_allclose(offsets, row[159:159+model.nr], atol=1e-5, rtol=1e-8)
        np.testing.assert_allclose(beta, np.linalg.solve(lower.T, row[24:35]), atol=1e-5, rtol=1e-8)
        np.testing.assert_allclose(cov, np.linalg.inv(lower @ lower.T), atol=1e-7, rtol=1e-7)
    print(f"Verified 459 RVs, 97 Hipparcos scans, 679 Gaia CCDs and {len(positions)} relative positions.")
    print(f"Hipparcos correction rms {np.sqrt(np.mean(shift**2)):.4f} mas", flush=True)


def verify_samples(folder, matrix, name=NAME, case="joint_old", positions=POSITIONS, options=None):
    """Check full and compact posterior exports, including a resumed run."""
    import numpy as np

    raw = (folder / "summary.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != (folder / "complete").read_text().strip():
        raise ValueError("Sampler summary has changed")
    report = json.loads(raw)
    config = report["sampling"]
    saved = json.loads((folder / "config.json").read_text())
    assert all(config[key] == value for key, value in saved.items())
    assert report["input"] == json.loads((folder / "inputs.json").read_text())
    assert config["seed"] == int(hashlib.sha256(name.encode()).hexdigest()[:6], 16) + 33804
    assert config["chunks"] == 5 and config["proposal"] == "own pilots"
    assert config["rv_keys"] == ["C98", "C07", "C14", "Keck1", "Keck2"]
    assert config["name"] == name and config["full"]
    assert config["source"] == "public_esa" and config["options"] == (options or {})
    assert (config["n"], config["burn"], config["keep"]) == (24, 3000, 16000)
    # The original H run used identical rows and covariance from the local reduction.
    original_h = name == "public_esa" and case == "joint_h2" and config["case"] == "joint"
    assert config["case"] == case or original_h
    assert report["input"]["matrix_sha256"] == config["matrix"] == matrix
    assert report["input"]["labels"] == positions
    diagnostics = report["diagnostics"]
    failed = [key for key, d in diagnostics.items()
              if not (d["rhat"] < 1.01 and min(d["bulk"], d["tail"]) > 400)]
    if failed:
        raise RuntimeError(f"Inspect mixing before interpretation for {failed}")
    shape = (config["n"], config["keep"])
    with np.load(folder / "full_posterior.npz") as full, np.load(folder / "joint_draws.npz") as thin:
        assert set(full.files) == set(diagnostics) | {"chain", "step", "node_b_360"}
        assert set(thin.files) == set(full.files) - {"chain", "step", "logposterior"}
        np.testing.assert_array_equal(full["chain"], np.broadcast_to(np.arange(shape[0])[:, None], shape))
        np.testing.assert_array_equal(full["step"], np.broadcast_to(np.arange(shape[1]) + config["burn"], shape))
        for key, record in diagnostics.items():
            values = full[key]
            assert values.shape == shape and np.isfinite(values).all(), key
            q = np.quantile(values, [.025, .16, .5, .84, .975])
            np.testing.assert_allclose(q, record["q"], atol=1e-10, rtol=0, err_msg=key)
            if key in thin:
                np.testing.assert_array_equal(values[:, ::20].ravel(), thin[key])
        np.testing.assert_array_equal(full["node_b_360"], full["node_b"] % 360.)
        np.testing.assert_array_equal(full["node_b_360"][:, ::20].ravel(), thin["node_b_360"])
    print("Verified", shape[0] * shape[1], "posterior states and", len(diagnostics), "marginal summaries.")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--fetch", action="store_true", help="download missing public archive products")
    cli.add_argument("--sample", action="store_true", help="fit 24 chains and restore all linear draws")
    cli.add_argument("--workers", type=int, default=4, choices=range(1, 5))
    cli.add_argument("--imaging", choices=[*FITSPEC, "all"], default="L",
                     help="H reduced H2, L literature (default), W withhold SPHERE, S angle test")
    cli.add_argument("--transit-uas", type=int, choices=(30, 60),
                     help="fix the H Gaia transit noise in microarcseconds for a sensitivity test")
    args = cli.parse_args()
    if args.transit_uas and args.imaging != "H":
        cli.error("Use --imaging H with --transit-uas")
    if not __debug__:
        cli.error("Run without -O so all data and likelihood checks are active")
    if not (WORK / "inference/likelihood.so").is_file():
        cli.error("Run sh inference/build.sh first")
    # Keep both this process and spawned workers independent of any team input configuration.
    os.environ["HD4113_DATA"] = str(WORK / "hip2/public")
    from dataset import assemble
    from sampling import start, finish, FITS

    try:
        prepare_inputs(args.fetch)
    except FileNotFoundError as exc:
        cli.error(f"Missing input or executable {exc}. Use --fetch to populate the public cache.")
    selections = FITSPEC if args.imaging == "all" else [args.imaging]
    for key in selections:
        name, case, positions = FITSPEC[key]
        options = {}
        if args.transit_uas:
            name += f"_fixed{args.transit_uas}"
            options["fixed"] = args.transit_uas / 1000.
        model = assemble("public_esa", case, **options)
        digest = model.meta["matrix_sha256"]
        print(key, name, digest, flush=True)
        check_model(model, positions)
        if args.sample:
            folder = FITS / name
            if not (folder / "complete").exists():
                start(name, source="public_esa", case=case, workers=args.workers,
                      keep=16000, full=True, **options)
                finish(name, workers=args.workers)
            verify_samples(folder, digest, name, case, positions, options)


if __name__ == "__main__":
    main()
