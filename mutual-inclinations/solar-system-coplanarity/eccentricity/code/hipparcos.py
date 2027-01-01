"""Verify the 59 HipTyc scan projections from original ESA Hipparcos 2 files.

Use the 2014 Java-tool export specified in inputs/esa_source.json. Pass a ZIP
or a directory of selected Hxxxxxx.d files. The script checks the hash of
each target file before parsing. It never downloads or extracts an archive.
"""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from compare import ROOT, read


def parse(data, hip):
    lines = data.decode("ascii").splitlines()
    if len(lines) < 14 or not all(line.startswith("#") for line in lines[:13]):
        raise ValueError("Unexpected Hipparcos file header")
    first, second = (lines[j][1:].split() for j in (6, 8))
    if int(first[0]) != hip or int(first[4]) % 10 != 5:
        raise ValueError(f"Wrong HIP or solution type for {hip}")
    if lines[12][1:].split() != "IORB EPOCH PARF CPSI SPSI RES SRES".split():
        raise ValueError("Unexpected layout")
    a = np.asarray([row.split() for row in lines[13:]], dtype=float)
    if not np.isfinite(a).all() or a.shape != (int(first[2]), 7) or int(second[-2]) != len(a):
        raise ValueError(f"Invalid observations for HIP {hip}")
    accepted = a[a[:, -1] > 0]
    if len(a)-len(accepted) != int(second[-1]):
        raise ValueError(f"Inconsistent rejection count for HIP {hip}")
    return accepted, len(a)-len(accepted)


def reconstruct(accepted):
    """Return epoch offset (years from 1991.25) and projected residual diagnostics."""
    _, t, f, c, s, residual, sigma = accepted.T
    X = np.column_stack((c, s, f, t*c, t*s))
    A = X/sigma[:, None]
    r = residual/sigma
    # Thin QR yields the position operator and the five-parameter covariance
    # without inverting the normal matrix. The residual is an orthogonal contrast.
    Q, R = np.linalg.qr(A, mode="reduced")
    W = np.linalg.solve(R, np.eye(5))
    V = W @ W.T
    epoch = -(V[0,3] + V[1,4])/(V[3,3] + V[4,4])
    selector = np.array([[1,0,0,epoch,0], [0,1,0,0,epoch]])
    B = (selector @ W @ Q.T)/sigma
    np.testing.assert_allclose(B @ X, selector, rtol=0, atol=2.e-11)
    orthogonal = r - Q @ (Q.T @ r)
    np.testing.assert_allclose(B @ (orthogonal*sigma), 0, rtol=0, atol=2.e-11)
    return dict(t_java=epoch, partials=np.linalg.norm(2.*(A.T @ r)*np.sqrt(np.diag(V))),
                rss=orthogonal @ orthogonal, df=len(t)-5)


def audit(reader):
    sources = json.loads((ROOT/"inputs/esa_source.json").read_text())["files"]
    frozen = read("hip_java_audit")
    if len(frozen) != len(sources) or len(frozen) != 59:
        raise ValueError("Incomplete list of targets")
    total = rejected = 0
    epoch_error = max_gradient = 0.
    for row in frozen:
        hip = int(row["hip"])
        name = f"H{hip:06d}.d"
        meta = sources[name]
        raw = reader(name, meta["path"])
        if meta["host"] != row["host"] or hashlib.sha256(raw).hexdigest() != meta["sha256"]:
            raise ValueError(f"Unexpected file or provenance for {name}")
        use, discard = parse(raw, hip)
        if (len(use), discard) != (int(row["n"]), int(row["rejected"])):
            raise ValueError(f"Count mismatch for {name}")
        result = reconstruct(use)
        for key, value in result.items():
            np.testing.assert_allclose(value, float(row[key]), rtol=1.e-10, atol=2.e-11,
                                       err_msg=f"{name} {key}")
        epoch_error = max(epoch_error, abs(result["t_java"]-float(row["t_star"])))
        max_gradient = max(max_gradient, result["partials"])
        total += len(use)
        rejected += discard
    if epoch_error >= 1.e-9 or max_gradient > .1 or (total, rejected) != (6072, 21):
        raise ValueError("Scan audit did not pass")
    print(f"{len(sources)} hosts, {total} accepted, {rejected} rejected")
    print(f"Maximum epoch offset error {epoch_error:.3g} yr, gradient norm {max_gradient:.5f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    source = parser.parse_args().source
    if source.is_dir():
        def read_file(name, path):
            file = source / name
            return (file if file.exists() else source / path).read_bytes()
        audit(read_file)
    else:
        with ZipFile(source) as archive:
            audit(lambda name, path: archive.read(path))
