"""Earth atmosphere for entry: U.S. Standard Atmosphere 1976 (density only).

Below 86 km geometric altitude the model is the 1976 standard's seven
layers in geopotential altitude, each with a constant temperature lapse
rate, in hydrostatic equilibrium (ideal gas, constant molecular weight):

    H = r0 h / (r0 + h)                       geopotential altitude, r0 = 6,356,766 m
    T(H) = Tb + Lb (H - Hb)
    p(H) = pb (Tb / T)^(g0 M0 / (R* Lb))      Lb != 0
    p(H) = pb exp(-g0 M0 (H - Hb) / (R* Tb))  Lb == 0
    rho = p M0 / (R* T)

Above 86 km the 1976 standard is not hydrostatic with constant M; this
module interpolates log-density linearly in a short table of the standard's
tabulated densities (86 to 150 km) and returns zero above 150 km (the
density there, about 2e-9 kg/m^3, gives an aerodynamic acceleration below
1e-6 m/s^2 for the Apollo CM).

All layer constants and the table are [UNVERIFIED: from model knowledge]
(U.S. Standard Atmosphere, 1976, NOAA/NASA/USAF). The Apollo 11 entry
reconstruction (70-FM-30 section 4) used a different model, the 1963
30 deg N January atmosphere (Cole and Kantor), which was not available;
docs/ASSUMPTIONS.md E3.

Altitude input is geodetic height above the WGS-84 ellipsoid (m).
"""

import numpy as np

R_STAR = 8.31432        # J/(mol K), universal gas constant as used by the 1976 standard
M0 = 0.0289644          # kg/mol, sea-level mean molecular weight
G0_ATM = 9.80665        # m/s^2
R0_ATM = 6356766.0      # m, effective Earth radius for geopotential altitude

# Layer bases: geopotential altitude (m), lapse rate (K/m).
_HB = np.array([0.0, 11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0, 84852.0])
_LB = np.array([-0.0065, 0.0, 0.0010, 0.0028, 0.0, -0.0028, -0.0020])
_T0, _P0 = 288.15, 101325.0


def _layer_bases():
    """Base temperature (K) and pressure (Pa) of each layer, built upward from sea level."""
    tb, pb = [_T0], [_P0]
    for i, lapse in enumerate(_LB):
        dh = _HB[i + 1] - _HB[i]
        t_top = tb[i] + lapse * dh
        if lapse == 0.0:
            p_top = pb[i] * np.exp(-G0_ATM * M0 * dh / (R_STAR * tb[i]))
        else:
            p_top = pb[i] * (tb[i] / t_top) ** (G0_ATM * M0 / (R_STAR * lapse))
        tb.append(t_top)
        pb.append(p_top)
    return np.array(tb), np.array(pb)


_TB, _PB = _layer_bases()

# 1976 standard tabulated densities above 86 km geometric: (km, kg/m^3).
_UPPER = np.array([
    [86.0, 6.958e-6], [90.0, 3.416e-6], [95.0, 1.393e-6], [100.0, 5.604e-7],
    [105.0, 2.325e-7], [110.0, 9.708e-8], [115.0, 4.289e-8], [120.0, 2.222e-8],
    [130.0, 8.152e-9], [140.0, 3.831e-9], [150.0, 2.076e-9]])
TOP_M = 150000.0


def temperature_pressure(h_m):
    """(T K, p Pa) at geometric altitude h_m (m), valid for -1 km <= h < 86 km."""
    H = R0_ATM * h_m / (R0_ATM + h_m)
    i = int(np.clip(np.searchsorted(_HB, H, side="right") - 1, 0, len(_LB) - 1))
    lapse, dh = _LB[i], H - _HB[i]
    t = _TB[i] + lapse * dh
    if lapse == 0.0:
        p = _PB[i] * np.exp(-G0_ATM * M0 * dh / (R_STAR * _TB[i]))
    else:
        p = _PB[i] * (_TB[i] / t) ** (G0_ATM * M0 / (R_STAR * lapse))
    return t, p


def density(h_m):
    """Air density (kg/m^3) at geodetic altitude h_m (m). Zero above 150 km."""
    if h_m >= TOP_M:
        return 0.0
    if h_m >= 86000.0:
        km = h_m / 1000.0
        return float(np.exp(np.interp(km, _UPPER[:, 0], np.log(_UPPER[:, 1]))))
    t, p = temperature_pressure(max(h_m, -1000.0))
    return float(p * M0 / (R_STAR * t))
