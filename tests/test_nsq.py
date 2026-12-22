import gsw
import numpy as np

from mixsea import nsq


def test_nsqfcn_matches_gsw():
    p = np.arange(0, 5000, 1.0)
    t = 4 - 0.0006 * p
    SP = 34.5 + 0.0001 * p
    lon, lat = -150.0, 30.0

    n2, pout = nsq.nsqfcn(SP, t, p, 0, 10, lon, lat)

    SA = gsw.SA_from_SP(SP, p, lon, lat)
    CT = gsw.CT_from_t(SA, t, p)
    n2_gsw, p_mid = gsw.Nsquared(SA, CT, p, lat)
    n2_ref = np.interp(pout, p_mid, n2_gsw)

    assert np.allclose(n2, n2_ref, rtol=0.04)
