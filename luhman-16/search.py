"""Conditional two-host scan, simultaneous-visit wild bootstrap and injections."""
import numpy as np
import pandas as pd
from scipy.stats import binomtest

from observations import YEAR
from orbit import TARGET, describe

HOSTS = ("A", "B")


def grid(span):
    # Frequency spacing <= 1/(5T). The diagnostic extension is excluded from discovery.
    count = int(np.ceil(5*span*(1/10 - 1/400))) + 1
    alias = 1/(1/TARGET + np.array([-1, 1])/YEAR)
    return np.unique(np.r_[1/np.linspace(1/400, 1/10, count),
                           np.arange(402., 602., 2), alias, TARGET, 214., YEAR, YEAR/2])


def basis(matrix):
    q, r = np.linalg.qr(matrix)
    if np.any(np.linalg.matrix_rank(r) < r.shape[-1]):
        raise ValueError("Singular weighted design")
    return q


class Scan:
    """Project out the tangent space of the binary at the fitted null."""
    def __init__(self, model, null):
        self.model, self.null = model, null
        self.span = np.ptp(model.t) * YEAR
        self.period = grid(self.span)
        self.blind = self.period <= 400.
        self.root = np.sqrt(null.weight)
        self.binary = basis(model.jacobian(null.p)*self.root[:, None])
        templates = []
        for h in HOSTS:
            waves = np.array([model.wave(h, p) for p in self.period]) * self.root[None, :, None]
            waves -= self.binary @ (self.binary.T @ waves)
            templates.append(basis(waves))
        self.bank = np.array(templates).transpose(0, 1, 3, 2)
        self.score = self.power(null.residual[:, None], False)[:, :, 0]

    def power(self, residuals, blind=True):
        bank = self.bank[:, self.blind] if blind else self.bank
        z = bank.reshape(-1, len(self.root)) @ (self.root[:, None] * residuals)
        return (z*z).reshape(2, bank.shape[1], 4, -1).sum(axis=2)

    def table(self):
        p = self.period
        out = pd.DataFrame({"period_d": p, "blind": self.blind})
        for i, h in enumerate(HOSTS):
            out["gain_" + h] = self.score[i]
            idx = self.model.groups[h]
            time = self.model.t[idx] * YEAR
            out["window_" + h] = abs(np.exp(2j*np.pi*time[None, :]/p[:, None]).mean(axis=1))**2
        return out

    def peaks(self, y):
        # Limit peak memory for large Monte Carlo runs.
        periods = self.period[self.blind]
        chunks = []
        for lo in range(0, y.shape[1], 128):
            scores = self.power(y[:, lo:lo+128])
            hosts, idx = np.unravel_index(scores.reshape(2*len(periods), -1).argmax(axis=0),
                                          (2, len(periods)))
            chunks.append(pd.DataFrame(dict(host=np.array(HOSTS)[hosts], period_d=periods[idx],
                                            gain=scores.max(axis=(0, 1)))))
        return pd.concat(chunks, ignore_index=True)

    def noise(self, rng, n, gaussian=False):
        if gaussian:
            # Independent Gaussian noise with the same effective precisions.
            # This is a stress test, not a draw from a refitted mixture.
            return rng.normal(size=(len(self.root), n)) / self.root[:, None]
        # HC2 adjustment for leverage. Same multiplier on A and B in one
        # transit and on both coordinates in one HST visit.
        _, blocks = np.unique(self.model.rows.block.to_numpy(), return_inverse=True)
        signs = rng.choice([-1., 1.], size=(blocks.max()+1, n))
        leverage = (self.binary**2).sum(axis=1)
        return signs[blocks] * (self.null.residual/np.sqrt(1-leverage))[:, None]

    def calibrate(self, rng, n, gaussian=False):
        trials = self.peaks(self.noise(rng, n, gaussian))
        best = self.peaks(self.null.residual[:, None]).iloc[0].to_dict()
        best["threshold_99"] = float(np.quantile(trials.gain, .99, method="higher"))
        best["global_tail"] = float((1 + (trials.gain >= best["gain"]).sum()) / (n+1))
        return best, trials

    def inject(self, seeds, n, threshold, gaussian=False):
        binary = describe(self.null.p)
        summaries, trials = [], []
        for period, seed in zip((100., TARGET, 300.), seeds):
            rng = np.random.default_rng(seed)
            # Share geometry and noise within period, including across masses.
            phase, node = rng.uniform(0, 2*np.pi, (2, n))
            ci = rng.uniform(-1, 1, n)
            noise = self.noise(rng, n, gaussian)
            for h in HOSTS:
                shape = circular(phase, node, ci)
                unit = self.model.wave(h, period) @ shape
                for mass in (.054, .179275, .30, .50, 1.):
                    alpha = reflex(period, mass, binary["mass_"+h+"_mj"], binary["plx_mas"])
                    recovered = self.peaks(noise + alpha*unit)
                    detect = recovered.gain > threshold
                    right = recovered.host == h
                    match = abs(1/recovered.period_d - 1/period) < .5/self.span
                    success = detect & right & match
                    interval = binomtest(int(success.sum()), n).proportion_ci(method="wilson")
                    summaries.append(dict(host=h, period_d=period, mass_mj=mass, alpha_mas=alpha,
                                          trials=n, recovered=int(success.sum()), fraction=success.mean(),
                                          low95=interval.low, high95=interval.high,
                                          wrong_host=int((detect & ~right).sum()),
                                          alias=int((detect & right & ~match).sum())))
                    trials.append(recovered.assign(injected_host=h, injected_period=period,
                                                   mass_mj=mass, phase=phase, node=node, cos_i=ci,
                                                   recovered=success, draw=np.arange(n)))
        return pd.DataFrame(summaries), pd.concat(trials, ignore_index=True)


def circular(phase, node, ci):
    """Unit semimajor axis. Node measured from east toward north."""
    c, s, a, b = np.cos(phase), np.sin(phase), np.cos(node), np.sin(node)
    return np.array([a*c - b*s*ci, -a*s - b*c*ci, b*c + a*s*ci, -b*s + a*c*ci])


def reflex(period, mass, host_mass, parallax):
    system = host_mass + mass
    return parallax * ((period/YEAR)**2 * system/1047.35)**(1/3) * mass/system
