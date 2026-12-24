"""Verify the stored global posterior, all three likelihoods and catalogue identifiers."""
import csv
import hashlib
import json
import numpy as np
from gravity import BASE, make
from global_frame import read_catalog
from report import LEVELS, chains


def main():
    path = BASE / "controls_allsky.csv"
    info = json.loads((BASE / "frame.json").read_text())
    assert hashlib.sha256(path.read_bytes()).hexdigest() == info["sha256"]
    with path.open() as stream:
        original = np.array([int(r["source_id"]) for r in csv.DictReader(stream)], dtype=np.int64)
    catalog = read_catalog(path)
    np.testing.assert_array_equal(catalog["source_id"], original)
    assert 3391 not in catalog["hip"]
    for case in ["local", "nohip", "global"]:
        directory = BASE / case
        model = make(case)
        matrix_hash = hashlib.sha256(model.rows.tobytes()).hexdigest()
        for i in range(4):
            manifest = json.loads((directory / f"input{i}.json").read_text())
            assert manifest["matrix_sha256"] == matrix_hash
            assert manifest["meta"] == model.meta
            np.testing.assert_array_equal(manifest["sd"], model.sd)
        p, score, _ = chains("gravity/" + case)
        np.testing.assert_allclose(
            model(p[:, ::64].reshape(-1, 24)), score[:, ::64].ravel(), rtol=0, atol=1e-7
        )
        print(case, "replayed scores and verified the four input manifests", flush=True)
    stats = json.loads((directory / "posterior.json").read_text())["stats"]
    archive = directory / "full_posterior.npz"
    with np.load(archive) as v, np.load(directory / "joint_draws.npz") as subset:
        assert set(v.files) == set(subset.files) | {"log_marginal_posterior"}
        for k in v.files:
            a = v[k]
            assert a.shape == score.shape and np.isfinite(a).all()
            if k in subset:
                np.testing.assert_allclose(a[:, ::20].ravel(), subset[k], rtol=1e-11)
            if k in stats:
                np.testing.assert_allclose(np.quantile(a, LEVELS), stats[k]["q"], rtol=1e-11)
        np.testing.assert_array_equal(v["log_marginal_posterior"], score)
        print("Verified", len(v.files), "fields in", score.shape, "draws and all quantiles")
    print("SHA-256", hashlib.sha256(archive.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
