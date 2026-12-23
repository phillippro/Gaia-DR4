"""Check how much a shape-aware predictive filter can gain over fixed pulse contrast."""

import numpy as np
import pandas as pd
from scipy.linalg import block_diag, null_space


def validate(news, models, calc, save):
    rows = []
    for schedule, events in [("seven", news), ("late", news[3:])]:
        # Project individual baselines onto an orthonormal complement before filtering.
        Q = block_diag(*(null_space(ev.B.T) for ev in events))
        K = Q.T @ block_diag(*(ev.K for ev in events)) @ Q
        shared = np.concatenate([e.h for e in events]) @ Q
        common = np.outer(shared, shared)
        noise = np.concatenate([e.white for e in events])
        diagonal = Q.T @ (noise[:, None] ** 2 * Q)
        for tag in ["fixedR", "posterior"]:
            samples = [np.hstack([ev.v[tag, k] for ev in events]) @ Q for k in (0, 1)]
            for rep in (0, 1):
                train = [s[(d.rep == rep).values] for s, d in zip(samples, models)]
                test = [s[(d.rep != rep).values] for s, d in zip(samples, models)]
                mean = [s.mean(axis=0) for s in train]
                m = mean[0] - mean[1]
                intrinsic = 0.5 * sum(np.cov(s.T) for s in train)
                for red, common_sigma in [(0, 0), (100, 50), (100, 0)]:
                    for white in [None, 100, 150, 200, 250, 300, 350, 400]:
                        obs = K * red**2 + common * common_sigma**2
                        if white is None:
                            obs += diagonal
                        else:
                            obs += np.eye(len(m)) * white**2
                        u = np.linalg.solve(obs + intrinsic, m)
                        u *= 350.0 / (m @ u)
                        sigma = np.sqrt(u @ obs @ u)
                        threshold = u @ ((mean[0] + mean[1]) * 0.5)
                        a, b = [s @ u for s in test]
                        data = calc(a, b, sigma, True)
                        from scipy.special import ndtr

                        acc1 = ndtr((a - threshold) / sigma).mean()
                        acc2 = ndtr((threshold - b) / sigma).mean()
                        rows.append(
                            dict(
                                schedule=schedule,
                                case=tag,
                                trained_rep=rep,
                                white=white or "airmass",
                                red=red,
                                common=common_sigma,
                                holdout_acc_min=min(acc1, acc2),
                                **data,
                            )
                        )
    save(pd.DataFrame(rows), "shape")
