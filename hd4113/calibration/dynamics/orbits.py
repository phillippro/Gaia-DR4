"""Convert fitted Keplerian draws to physical Jacobi states and project them."""
import sys
import numpy as np
from secular import GM, MJ, SPEED, JD, axes, HERE

sys.path.insert(0, str(HERE.parent / "posterior"))
from predictive import orbit


def masses(d):
    return np.stack((d["star"], d["m_b"] / MJ, d["m_C"] / MJ), axis=-1)


def kepler(d, name, jd):
    """Relative position and velocity, [draw, date, north/east/away], AU and AU/yr."""
    P, Q, _ = axes(d, name)
    a = d["a_" + name][:, None]
    e = d["e_" + name][:, None]
    n = 2 * np.pi / (d["P_" + name][:, None] * (365.25 if name == "C" else 1.0))
    M = n * (np.atleast_1d(jd) - d["Tp_" + name][:, None])
    M = (M + np.pi) % (2 * np.pi) - np.pi
    E = M + np.copysign(0.85 * e, M)
    for _ in range(16):
        change = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E -= change
        if np.max(abs(change)) < 3.0e-14:
            break
    else:
        raise ArithmeticError("Kepler convergence failure")
    s, c = np.sin(E), np.cos(E)
    A = P[:, None, :] * a[:, :, None]
    B = Q[:, None, :] * (a * np.sqrt(1 - e * e))[:, :, None]
    r = A * (c - e)[:, :, None] + B * s[:, :, None]
    v = (B * c[:, :, None] - A * s[:, :, None]) * (n * 365.25 / (1 - e * c))[:, :, None]
    return np.concatenate((r, v), axis=-1)


def barycentric(d, jd):
    """N x T x 3 x 6, system barycentre and velocity are the origin."""
    b, c = kepler(d, "b", jd), kepler(d, "C", jd)
    m = masses(d)
    G1 = -c * (m[:, 2] / m.sum(axis=1))[:, None, None]
    A = G1 - b * (m[:, 1] / (m[:, 0] + m[:, 1]))[:, None, None]
    return np.stack((A, A + b, G1 + c), axis=2)


def simulate(d, jd=JD, integrator="ias15", dt=None):
    import rebound

    if len(d["star"]) != 1:
        raise ValueError("One system per integration")
    sim = rebound.Simulation()
    sim.G = GM
    for m, (x, y, z, u, v, w) in zip(masses(d)[0], barycentric(d, jd)[0, 0]):
        sim.add(m=m, x=x, y=y, z=z, vx=u, vy=v, vz=w)
    sim.integrator = integrator
    if integrator == "ias15":
        sim.ri_ias15.epsilon = 1.0e-10
    elif integrator == "whfast":
        sim.ri_whfast.coordinates = "jacobi"
        sim.ri_whfast.safe_mode = 0
        sim.ri_whfast.corrector = 11
    if dt is not None:
        sim.dt = dt
    return sim


def check_conversion(d):
    """Cross-check the sign of b, outer state, centre of mass, projected RV and sky."""
    dates = np.array([2448349.0625, 2451145.0, 2457303.5, JD, JD + 4.865])
    x = barycentric(d, dates)
    m = masses(d)
    com = np.einsum("ntij,ni->ntj", x, m)
    np.testing.assert_allclose(com, 0.0, atol=5.0e-13)
    inner, vb = orbit(d, "b", dates)
    outer, vc = orbit(d, "C", dates)
    inner *= (m[:, 1] / (m[:, 0] + m[:, 1]))[:, None]
    expected = inner - outer * (m[:, 2] / m.sum(axis=1))[:, None]
    actual = x[:, :, 0, 0] + 1j * x[:, :, 0, 1]
    im = x[:, :, 2, 0] + 1j * x[:, :, 2, 1] - actual
    rv_error = x[:, :, 0, 5] * SPEED - (vb + vc)
    sky_error = np.abs((actual - expected) * d["parallax"][:, None])
    image_error = np.abs((im - outer + inner) * d["parallax"][:, None])
    c, s = np.cos(d["PA"]), np.sin(d["PA"])
    r, u, v = d["rho_AU"], d["v_sky_r"], d["v_sky_t"]
    sampled = np.stack(
        (c * r, s * r, d["depth_AU"], c * u - s * v, s * u + c * v, d["v_z"]), axis=1
    )
    state_error = np.abs(kepler(d, "C", JD)[:, 0] - sampled)
    for err, bound in [
        (abs(rv_error), 1.0e-6),
        (sky_error, 1.0e-8),
        (image_error, 1.0e-8),
        (state_error, 1.0e-8),
    ]:
        assert np.max(err) < bound, np.max(err)
    return dict(
        max_rv_mps=float(abs(rv_error).max()),
        max_sky_mas=float(sky_error.max()),
        max_image_mas=float(image_error.max()),
        max_C_state=float(state_error.max()),
    )


def add_pn(sim):
    import ctypes as ct
    from secular import OUT
    import rebound

    lib = ct.CDLL(str(OUT / "inner_pn.so"))
    lib.installpn.argtypes = [ct.POINTER(rebound.Simulation)]
    lib.installpn.restype = None
    lib.installpn(ct.byref(sim))
    sim._inner_pn_library = lib
