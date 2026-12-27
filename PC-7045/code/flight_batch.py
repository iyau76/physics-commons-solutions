"""Two-grid classical Fermi-surface anomaly quadrature for near returns and image tail.

Exact CLI commands that generated results/flight_off4.csv .. flight_off6.csv:
  python code/flight_batch.py off4 1600 1080 8  412 48 0.32    0.5 4
  python code/flight_batch.py off5 2750 2024 10 680 75 0.28621 0.5 4
  python code/flight_batch.py off6 3517 2452 10 812 90 0.22512 0.5 4
(and single-grid exchange_flight.py commands for off1..off3:
  python code/exchange_flight.py off1 180 160 10 0.5 0.22359765618941155
  python code/exchange_flight.py off2 420 320 18 0.5 0.22359765618941155
  python code/exchange_flight.py off3 900 640 36 0.5 0.22359765618941155)
"""
from exchange_flight import *
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache


@lru_cache(maxsize=1)
def local_field():
    return field()


def batch(a):
    lo, hi, nj, n, m, nc, mc, shift, offset, base = a
    U, peak, jc = local_field()
    data = []
    for i in range(lo, hi):
        j = jc * (i + offset) / nj

        def expand(N, M):
            r, dt, ds, da, adj = orbit(j, U, peak, N, shift)
            tab = paths(r, dt, ds, da, adj, M)
            return np.exp(-(r[None, :] / base[:, None]) ** 2) @ tab * j * jc / nj

        u = expand(n, m)
        if mc > m:
            u = np.column_stack((u, expand(nc, mc)[:, m + 1 :]))
        data.append(u)
    return data


def run(name, nj, n, m, nc, mc, shift=0.32, offset=0.5, jobs=5):
    r0s = np.array([0.0001, 0.0003, 0.001, 0.003, 0.01])
    Rs = np.array([0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 8.0, 1.0e9])
    t = time.monotonic()
    cs = scott()[0]
    U, peak, jc = local_field()
    paths(*orbit(0.51 * jc, U, peak, 24), 1)
    args = [
        (i, min(nj, i + 10), nj, n, m, nc, mc, shift, offset, np.r_[Rs, r0s])
        for i in range(0, nj, 10)
    ]
    data = []
    if jobs <= 1:
        for a in args:
            data.extend(batch(a))
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for b in pool.map(batch, args):
                data.extend(b)
                if len(data) % 100 == 0:
                    print(len(data), "elapsed", time.monotonic() - t, flush=True)
    assert np.isfinite(data).all()
    np.savez_compressed(
        res / ("flights_" + name + ".npz"),
        data=data,
        Rs=Rs,
        r0s=r0s,
        scott=cs,
        n=n,
        m=m,
        nj=nj,
        offset=offset,
        shift=shift,
        nc=nc,
        mc=mc,
    )
    evaluate(name)


BATCH_PRESETS = {
    "off4": (1600, 1080, 8, 412, 48, 0.32, 0.5, 4),
    "off5": (2750, 2024, 10, 680, 75, 0.28621, 0.5, 4),
    "off6": (3517, 2452, 10, 812, 90, 0.22512, 0.5, 4),
}


if __name__ == "__main__":
    name = sys.argv[1]
    if len(sys.argv) == 2 and name in BATCH_PRESETS:
        run(name, *BATCH_PRESETS[name])
    else:
        run(name, *map(int, sys.argv[2:7]), *map(float, sys.argv[7:9]), *map(int, sys.argv[9:]))
