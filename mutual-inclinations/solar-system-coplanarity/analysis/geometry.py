"""Recompute J2000 pole angles from the parent project's eight mean elements."""
import numpy as np
import pandas as pd

from inputs import HERE, ROOT


def poles(elements):
    inc, node = np.deg2rad(elements[["i", "node"]].to_numpy().T)
    normal = np.column_stack(
        (np.sin(inc) * np.sin(node), -np.sin(inc) * np.cos(node), np.cos(inc))
    )
    weights = elements.GM * np.sqrt(elements.a * (1 - elements.e ** 2))
    vectors = dict(zip(elements.index, normal))
    for plane, names in [
        ("InvariablePlane", elements.index),
        ("Inner4", ["Mercury", "Venus", "EMB", "Mars"]),
        ("Outer4", ["Jupiter", "Saturn", "Uranus", "Neptune"]),
    ]:
        h = sum(weights[p] * vectors[p] for p in names)
        vectors[plane] = h / np.linalg.norm(h)
    return vectors


def angle(a, b):
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(a, b)), np.dot(a, b)))


def benchmark():
    table = pd.read_csv(HERE.parent / "solar_system_levels.csv")
    vectors = poles(pd.read_csv(ROOT / "solar_elements.csv", index_col="planet"))
    ref = table.set_index("pair_or_body").angle_deg.to_dict()
    names = list(ref) + ["EMB-Jupiter", "Inner4-Outer4", "EMB-Outer4"]
    rows = []
    for pair in names:
        left, right = pair.split("-")
        value = angle(vectors[left], vectors[right])
        if pair in ref and abs(value - ref[pair]) > 5.1e-7:
            raise ValueError(f"Solar reference mismatch: {pair}")
        rows.append(dict(pair=pair, angle_deg=value, archived_deg=ref.get(pair)))
    return pd.DataFrame(rows)
