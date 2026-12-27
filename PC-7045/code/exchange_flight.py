"""Independent Thomas--Fermi flights for the order-Z exchange term in finite.tex.
Periodic anomaly quadrature with a finite part at the direct ray.
These are resolution checks, not rigorous numerical enclosures.

Exact CLI invocations reproducing results/flight_off1.csv .. flight_off3.csv:
  python code/exchange_flight.py off1 180 160 10 0.5 0.22359765618941155
  python code/exchange_flight.py off2 420 320 18 0.5 0.22359765618941155
  python code/exchange_flight.py off3 900 640 36 0.5 0.22359765618941155
(or simply `python code/exchange_flight.py off1`, etc.; for two-grid runs off4..off6 see code/flight_batch.py).
"""
from hartree import np, pi, tf, time, math, Path, csv, sys
from scipy.optimize import brentq, minimize_scalar
from scipy.interpolate import make_interp_spline
from scipy.special import roots_legendre, zeta, digamma

try:
    from numba import njit
except ImportError:
    def njit(*args, **kwargs):
        def _wrap(fn):
            return fn
        return _wrap

res = Path(__file__).resolve().parents[1] / "results"
kappa = 7 / 24
DEFAULT_SHIFT = 0.22359765618941155

PRESETS = {
    "off1": (180, 160, 10, 0.5, DEFAULT_SHIFT),
    "off2": (420, 320, 18, 0.5, DEFAULT_SHIFT),
    "off3": (900, 640, 36, 0.5, DEFAULT_SHIFT),
}


def scott():
    """Use only the midpoints of the independent Coulomb enclosures in core_cert.py."""
    import json
    cert = json.loads((res / "core_bounds.json").read_text(encoding="utf-8"))
    def val(x):
        return float(x.removeprefix("[").split()[0])
    C = val(cert["constants"]["C_S"])
    H = val(cert["offsets"]["H_star"])
    nD = val(cert["panels"][-1]["nD"])
    assert abs(H + (np.log(4 * np.sqrt(2)) + np.euler_gamma - 1.5) / 6 + nD - C) < 3e-15
    return C, H, nD


def field():
    s = np.linspace(-37.0, 14.0, 22001)
    # U=log(r^2 p^2)
    U = make_interp_spline(s, np.log(-2 * tf(np.exp(s))) + 2 * s, k=5)
    peak = brentq(lambda x: U(x, 1), -5, 5)
    return U, peak, np.exp(0.5 * U(peak))


def interval(j, U, peak):
    c = 2 * np.log(j)
    a = brentq(lambda x: U(x) - c, -37, peak, xtol=1.0e-14)
    b = brentq(lambda x: U(x) - c, peak, 14, xtol=1.0e-14)
    return a, b


def orbit(j, U, peak, n, shift=DEFAULT_SHIFT):
    # At multiples of du=2pi/n: sources, at half intervals: targets.
    # The whole mesh is translated off the turning points.
    a, b = interval(j, U, peak)
    w = (b - a) / 2
    h = pi / n

    def curve(u):
        t = u % (2 * pi)
        da = 2 * w * np.sin(t / 2) ** 2
        db = 2 * w * np.cos(t / 2) ** 2
        s = np.where(da < db, a + da, b - db)
        y = U(s) - 2 * np.log(j)
        # Compute divided differences near the endpoints without loss of precision.
        for base, q in [(a, da), (b, -db)]:
            idx = abs(q) < np.minimum(0.010, w)
            if np.any(idx):
                z = q[idx]
                x = base + z * 0.5
                y[idx] = z * (U(x, 1) + U(x, 3) * z ** 2 / 24 + U(x, 5) * z ** 4 / 1920)
        assert y.min() > 0, (j, y.min(), a, b)
        gap = np.expm1(y)
        dt = np.exp(2 * s) * np.sqrt(da * db / gap) / j
        return s, dt, y

    u = (np.arange(2 * n) + shift) * h
    s, dt, y = curve(u)
    x0, t0 = roots_legendre(8)
    sg, dg, yg = curve(u[:, None] + 0.5 * h * (1 + x0[None, :]))
    da = j * 0.5 * h * ((dg * np.exp(-2 * sg)) @ t0)
    ds = 0.5 * h * (dg @ t0)
    # coefficients in t(u+v)-t(u)=C v (1+c v+e v^2+...)
    a1 = U(s, 1)
    a2 = U(s, 2)
    t1 = w * np.sin(u)
    t2 = w * np.cos(u)
    y1 = a1 * t1
    y2 = a2 * t1 ** 2 + a1 * t2
    z = -np.expm1(-y)
    l = 2 * t1 + np.cos(u) / np.sin(u) - 0.5 * y1 / z
    lp = 2 * t2 - 1 / np.sin(u) ** 2 - 0.5 * (y2 / z - y1 * y1 * np.exp(-y) / z ** 2)
    c = 0.5 * l
    e = (lp + l * l) / 6
    p = j * np.exp(y * 0.5 - s)
    u_r = t1 * np.exp(s) / dt / p
    V = -0.5 * p * p
    Vr = V * (a1 - 2) * np.exp(-s)
    d = -4 / (3 * pi) * p ** 3
    Hess = Vr * np.exp(-s) + (d - 3 * Vr * np.exp(-s)) * u_r ** 2
    aa = Vr * u_r / (2 * p)
    dd = (3 * u_r ** 2 - 1) * Vr ** 2 / (8 * p ** 2) + Hess / 6
    # Recover time finite part from anomaly with the midpoint quadrature offset 1/2.
    du = 2 * h
    C0 = 1 / (p * dt ** 2)
    C1 = (aa / dt - c / dt ** 2) / p
    C2 = dd / p
    adj = -C0 * zeta(3, 0.5) / du ** 2 - C1 * zeta(2, 0.5) / du + C2 * (np.log(du) + digamma(0.5))
    adj += (e - 1.5 * c * c) * C0 + aa * c / (p * dt) + C2 * np.log(dt)
    # extra Laplacian term, average angularly before replacing 2D by d/(9p)
    adj += d / (18 * p) * (np.log(2 * p * p) + np.euler_gamma - 3)
    return np.exp(s), dt, ds, da, adj


@njit(cache=False)
def paths(r, dt, ds, da, adj, m):
    # Linearity of each column: direct part and further radial periods.
    # Include both signs of initial radial velocity by averaging the two staggered grids.
    n = len(r)
    h = 4 * pi / n
    T = ds.sum()
    Q = da.sum()
    cos_q = np.cos(np.arange(m + 1) * Q)
    sin_q = np.sin(np.arange(m + 1) * Q)
    out = np.zeros((n, m + 1))
    for i in range(n):
        t = 0.0
        az = 0.0
        for delta in range(1, n, 2):
            a = (i + delta - 1) % n
            b = (a + 1) % n
            t += ds[a]
            az += da[a]
            # chord^2 = dr^2 + 4rr' sin^2(phi/2)
            ss = math.sin(az * 0.5)
            d = (r[i] - r[b]) ** 2
            R = 4 * r[i] * r[b]
            factor = h * dt[b]
            out[i, 0] += factor / (math.sqrt(d + R * ss * ss) * t * t)
            ss = math.sin(az)
            cc = math.cos(az)
            for k in range(1, m + 1):
                gap = max(0.0, 1.0 - cc * cos_q[k] + ss * sin_q[k])
                out[i, k] += factor / (math.sqrt(d + R * 0.5 * gap) * (t + k * T) ** 2)
            t += ds[b]
            az += da[b]
        out[i, 0] += adj[i]
    for i in range(n):
        for k in range(m + 1):
            out[i, k] *= dt[i] * h * 0.5
    return out


def format_flight_rows(data, Rs, r0s):
    cs = scott()[0]
    a = data.sum(0)
    m = a.shape[-1] - 1
    err = np.genfromtxt(res / "windows.csv", names=True, delimiter=",", dtype=None, encoding="utf8")
    err = err[err["k"] == max(err["k"])]
    assert np.allclose(Rs, err["radius"])
    ref = err["D"] - err["prediction"] * np.log(err["k"].astype(float))
    rows = []
    for j, R0 in enumerate(r0s):
        v = a[: len(Rs)] - a[j + len(Rs)]
        sc = cs + kappa * (np.log(R0) - np.euler_gamma * 0.5)
        b = v[:, m // 2 + 1 :].sum(axis=-1) / (zeta(2, m // 2 + 1.5) - zeta(2, m + 1.5)) * zeta(2, m + 1.5)
        result = sc + v.sum(axis=-1) + b
        for i, R in enumerate(Rs):
            rows.append([float(R0), float(R), float(ref[i]), float(sc), float(v[i, 0]), float(v[i, 1:].sum()), float(b[i]), float(result[i])])
    return rows


def compute_flight_rows(nj, n, m, r0s=(0.0001, 0.0003, 0.001, 0.003, 0.01), offset=0.5, shift=DEFAULT_SHIFT):
    """Pure in-memory evaluation returning the 40x8 table without mutating disk files."""
    U, peak, jc = field()
    Rs = np.array([0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 8.0, 1.0e9])
    r0s = np.asarray(r0s, dtype=float)
    base = np.r_[Rs, r0s]
    data = []
    for i in range(nj):
        j = jc * (i + offset) / nj
        r, dt, ds, da, adj = orbit(j, U, peak, n, shift)
        M = paths(r, dt, ds, da, adj, m)
        data.append(np.exp(-(r[None, :] / base[:, None]) ** 2) @ M * j * jc / nj)
    return format_flight_rows(np.array(data), Rs, r0s)


def sample(name, nj, n, m, r0s, offset=0.5, shift=DEFAULT_SHIFT):
    U, peak, jc = field()
    cs, scott_shift, nn = scott()
    print("Cs,H_star,n_D", cs, scott_shift, nn, flush=True)
    print("Jmax", jc, "ngrid", n, "nj", nj, "m", m, "offset", offset, "shift", shift, flush=True)
    Rs = np.array([0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 8.0, 1.0e9])
    r0s = np.asarray(r0s, dtype=float)
    base = np.r_[Rs, r0s]
    t = time.monotonic()
    data = []
    for i in range(nj):
        j = jc * (i + offset) / nj
        r, dt, ds, da, adj = orbit(j, U, peak, n, shift)
        M = paths(r, dt, ds, da, adj, m)
        row = np.exp(-(r[None, :] / base[:, None]) ** 2) @ M * j * jc / nj
        data.append(row)
        if (i + 1) % max(1, nj // 8) == 0:
            print(i + 1, "of", nj, "elapsed", time.monotonic() - t, flush=True)
    data = np.array(data)
    assert np.isfinite(data).all()
    np.savez(res / ("flights_" + name + ".npz"), data=data, Rs=Rs, r0s=r0s, scott=cs, n=n, m=m, nj=nj, offset=offset, shift=shift)
    evaluate(name)


def evaluate(name):
    z = np.load(res / ("flights_" + name + ".npz"))
    rows = format_flight_rows(z["data"], z["Rs"], z["r0s"])
    with (res / ("flight_" + name + ".csv")).open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(("R0", "R", "quantum96", "scott", "principal", "returns", "est_tail", "classical"))
        w.writerows(rows)


if __name__ == "__main__":
    name = sys.argv[1]
    if len(sys.argv) == 2 and name in PRESETS:
        nj, n, m, off, sh = PRESETS[name]
        sample(name, nj, n, m, [0.0001, 0.0003, 0.001, 0.003, 0.01], off, sh)
    else:
        nj, n, m = map(int, sys.argv[2:5])
        extra = list(map(float, sys.argv[5:]))
        if not extra and name in PRESETS:
            _, _, _, off, sh = PRESETS[name]
            extra = [off, sh]
        sample(name, nj, n, m, [0.0001, 0.0003, 0.001, 0.003, 0.01], *extra)
