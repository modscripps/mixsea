import gsw
import numpy as np

from mixsea import nsq


def test_nsqfcn_matches_gsw():
    p = np.arange(0, 5000, 1.0)
    t = 4 - 0.0006 * p
    SP = 34.5 + 0.0001 * p
    lon, lat = -150.0, 30.0
    dp = 10

    n2, pout = nsq.nsqfcn(SP, t, p, 0, dp, lon, lat)

    # Evaluate gsw.Nsquared over the same pressure windows as nsqfcn.
    pwin = np.append(pout - dp / 2, pout[-1] + dp / 2)
    SPwin = np.interp(pwin, p, SP)
    twin = np.interp(pwin, p, t)
    SA = gsw.SA_from_SP(SPwin, pwin, lon, lat)
    CT = gsw.CT_from_t(SA, twin, pwin)
    n2_gsw, p_mid = gsw.Nsquared(SA, CT, pwin, lat)

    assert np.allclose(pout, p_mid)
    assert np.allclose(n2, n2_gsw, rtol=1e-3, atol=0)
