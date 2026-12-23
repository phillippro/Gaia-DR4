"""Compare the proposed Tianyu-I survey's 0.3 s frames with 3 s pointed exposures."""

import numpy as np
import pandas as pd
from simulate import Event, HERE, TAGS, calc, experiment, load, noise, save


def compare(events):
    rows = []
    for eta in [0.2, 0.3, 0.4]:
        for duration in [0.3, 3.0]:
            for event in events:
                event.white = noise(event.air, event.sky, eta, duration)["total"]
            for sched, group in [("seven", events), ("late", events[3:])]:
                med = [np.median(e.white) for e in group]
                stats = experiment(group, None, 100.0, 50.0)
                for tag in TAGS:
                    rows.append(
                        dict(
                            eta=eta,
                            frame_sec=duration,
                            schedule=sched,
                            case=tag,
                            low_med=min(med),
                            high_med=max(med),
                            **calc(*stats[tag], True),
                        )
                    )
    save(pd.DataFrame(rows), "frames")


if __name__ == "__main__":
    tab = pd.read_csv(HERE.parent / "results/front.csv")
    sel = tab[tab.priority.isin(["full", "pulse_only"])]
    models = [load("native"), load("inflated")]
    compare([Event(r, models) for r in sel.itertuples()])
