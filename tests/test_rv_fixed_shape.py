import numpy as np

from gaiadc import rv_fixed_shape as f


def test_recovers_injected_k():
    rng = np.random.default_rng(3)
    t = np.sort(rng.uniform(0, 2000, 40))
    nu = f.true_anomaly(t, 300.0, 0.3, 57.0)
    v = 5 + 20 * (np.cos(1.1 + nu) + 0.3 * np.cos(1.1)) + rng.normal(0, 2, 40)
    r = f.fit_k(t, v, np.full(40, 2.0), 300.0, 0.3)
    assert abs(r["K"] - 20) < 3 * r["K_err"] and r["K_err"] < 1.5


def test_k_dark_bh1_like():
    # a1 = a0/plx [AU]; for a0 = 1 mas, plx = 1 mas (1 AU), P = 365.25 d, e = 0, i = 90: K = 2 pi AU / yr = 29.8 km/s
    assert abs(f.k_dark(1.0, 1.0, 365.25, 0.0, 90.0) - 29.78) < 0.05
