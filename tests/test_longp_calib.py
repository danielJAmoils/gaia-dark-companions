import numpy as np
import pandas as pd

from gaiadc import longp_calib as lc
from gaiadc.a0a1 import ORDER, a0_from_ti


def _row(rho_ap: float):
    """Orbital row with only A..G and P correlated; corr_vec in the DR3 column-major upper-triangle layout."""
    order = ORDER["Orbital"]
    n = len(order)
    R = np.eye(n)
    iA, iP = order.index("A"), order.index("P")
    R[iA, iP] = R[iP, iA] = rho_ap
    vec = [R[i, j] for j in range(1, n) for i in range(j)]
    return pd.Series({"nss_solution_type": "Orbital", "corr_vec": np.array(vec),
                      "a_thiele_innes": 1.0, "b_thiele_innes": 0.2, "f_thiele_innes": -0.1, "g_thiele_innes": 0.9,
                      "a_thiele_innes_error": 0.05, "b_thiele_innes_error": 0.05, "f_thiele_innes_error": 0.05,
                      "g_thiele_innes_error": 0.05, "period": 800.0, "period_error": 40.0})


def test_sigma_lnfm_matches_monte_carlo():
    for rho in (0.0, 0.8):
        row = _row(rho)
        s, _ = lc.sigma_lnfm_corr(row)
        rng = np.random.default_rng(1)
        mean = np.array([1.0, 0.2, -0.1, 0.9, 800.0])
        sig = np.array([0.05, 0.05, 0.05, 0.05, 40.0])
        C = np.diag(sig ** 2)
        C[0, 4] = C[4, 0] = rho * sig[0] * sig[4]
        q = rng.multivariate_normal(mean, C, 200_000)
        lnf = 3 * np.log(a0_from_ti(*q[:, :4].T)) - 2 * np.log(q[:, 4])
        assert abs(s / np.std(lnf) - 1) < 0.06      # linear propagation; ~3-4% non-linearity at 5% errors


def test_differences_signs():
    t = pd.DataFrame({"period": [1100.0], "period_error": [10.0], "period_4": [1000.0], "period_error_4": [1.0],
                      "a0_mas": [1.1], "significance": [20.0], "a4": [1.0], "sa4": [0.01], "t3": ["Orbital"]})
    d = lc.differences(t)
    assert np.isclose(d.dlnP[0], np.log(1.1)) and np.isclose(d.dlnF[0], 3 * np.log(1.1) - 2 * np.log(1.1))
    assert np.isclose(d.x3[0], 1100 / lc.T3_DAYS)
