"""Load and independently reconstruct saved weighted draws."""
import numpy as np, json
from pathlib import Path
from measurements import P, O, save
from model import Model, PN, OUT
from priors import Posterior, BAD
from sample import weights, quant, resample


def paths(name):
    a = sorted((O / name).glob("posterior_*.npz"))
    if not a:
        raise FileNotFoundError(name)
    return a


def getfile(name, seed):
    return O / name / f"posterior_{seed}.npz"


class Draws:
    def __init__(self, f, threads=2):
        self.file = f
        with np.load(f) as h:
            self.info = d = json.loads(str(h["info"]))
            self.n = d["n"]
            self.r = d["reps"]
            self.u = h["u"]
            self.pilot = h["logpilot"]
            self.l = h["logexact"]
            self.w = h["weights"]
            self.z = (
                h["z"]
                if "z" in h
                else np.random.default_rng(int(h["zseed"])).normal(size=(self.n * self.r, 11))
            )
            self.seed = d["seed"]
            self.name = d["name"]
            self.threads = threads
        self.logref = np.repeat(self.pilot, self.r)
        self.opt = self.info["options"].copy()
        self.opt["threads"] = threads
        self.indices = np.arange(len(self.w))
        self.post = Posterior(**self.opt)

    def calc(self, j=None, **kw):
        if j is None:
            j = self.indices
        post = Posterior(**dict(self.opt, **kw)) if kw else self.post
        le, p, r = post.exact(self.u[j // self.r], self.z[j])
        if not kw:
            np.testing.assert_allclose(le, self.l[j], rtol=1.0e-9, atol=2.0e-6)
        return le, p, r, post

    def get(self, j=None):
        if j is None:
            j = self.indices[self.w > 0.0]
        le, p, r, post = self.calc(j)
        return post.mod, p, r, self.w[j]

    @property
    def directfile(self):
        return self.file.with_name(f"gravity_{self.seed}.npz")

    @property
    def controlfile(self):
        return self.file.with_name(f"control_{self.seed}.npz")

    def direct(self, control=False):
        with np.load(self.controlfile if control else self.directfile) as a:
            return a["idx"], a["stat"], a["pred"], a["error"]

    def weight(self, j, stat):
        d = stat[:, 0]
        assert np.array_equal(j, self.indices[self.w > 0.0])
        z, w, e = weights(np.log(self.w[j]) + d)
        return z + np.log(len(w)), w, e


def table(p, r):
    v = dict(zip(PN + OUT, list(p.T) + list(r.T)))
    for j in "AB":
        v["inc" + j] = np.degrees(np.arccos(v["cos" + j]))
        v["node" + j] = np.degrees(v["Om" + j]) % 360.0
        v["omega" + j] = np.degrees(v["w" + j]) % 360.0
        v["Mdeg" + j] = np.degrees(v["M" + j]) % 360.0
        v["msini" + j] = v["m2" + j] * np.sqrt(1.0 - v["cos" + j] ** 2)
        v["q" + j] = v["f" + j] / (1.0 - v["f" + j])
    v["vratio"] = v["vwide"] / v["vescape"]
    v["dist"] = 1000.0 / v["plxA"]
    v["Mb_tot"] = v["MtB"] * 1047.35
    return v
