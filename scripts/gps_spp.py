"""
Multi-GNSS (GPS, QZSS, Galileo, BeiDou, GLONASS; L1 band) single point positioning (SPP) from raw
pseudoranges, vectorized with numpy.

    corrected pseudorange  rho = P + c*dt_sv - iono - tropo - isb  ~=  |p - sat| + b   (+ noise, multipath)

Satellite orbit/clock: broadcast ephemerides (Keplerian for GPS/QZSS/Galileo/BeiDou incl. relativistic
term and the single-frequency group delay, BeiDou GEO transformation; GLONASS by RK4 integration of the
PZ-90 equations), Sagnac rotation. Ionosphere: GPS Klobuchar scaled to each carrier frequency.
Troposphere: Saastamoinen (standard atmosphere). Inter-system biases (isb): one constant per system
(GLONASS: per frequency channel) relative to GPS, estimated over the whole file (estimate_isb), so every
system shares one receiver clock b. Formulas follow RTKLIB (ephemeris.c, rtkcmn.c).
"""
import numpy as np

from ubx_raw import BDS, EPH_KEYS, FREQ_L1, GAL, GEPH_KEYS, GLO, GPS, QZS, Nav, bds_geo

C = 299792458.0
OMGE = 7.2921151467e-5                     # GPS / Galileo / QZSS
# per system: gravitational constant, earth rotation, time offset to GPS time (s), max |t - toe| (s)
MU = {GPS: 3.9860050e14, QZS: 3.9860050e14, GAL: 3.986004418e14, BDS: 3.986004418e14}
OMGE_SYS = {GPS: OMGE, QZS: OMGE, GAL: OMGE, BDS: 7.292115e-5}
T_OFF = {GPS: 0.0, QZS: 0.0, GAL: 0.0, BDS: -14.0}       # BDT = GPST - 14 s
MAX_DTOE = {GPS: 7200.0, QZS: 7200.0, GAL: 14400.0, BDS: 21600.0, GLO: 1800.0}
SIN_5, COS_5 = -0.0871557427476582, 0.9961946980917456   # BeiDou GEO: -5 deg rotation
MU_GLO, J2_GLO, RE_GLO, OMGE_GLO = 3.9860044e14, 1.0826257e-3, 6378136.0, 7.292115e-5
WGS_A, WGS_F = 6378137.0, 1.0 / 298.257223563
WGS_E2 = WGS_F * (2 - WGS_F)


# ----------------------------------------------------------------------------- geodesy
def ecef2llh(x):
    x = np.atleast_2d(x)
    lon = np.arctan2(x[:, 1], x[:, 0])
    r = np.hypot(x[:, 0], x[:, 1])
    lat = np.arctan2(x[:, 2], r * (1 - WGS_E2))
    for _ in range(6):
        N = WGS_A / np.sqrt(1 - WGS_E2 * np.sin(lat) ** 2)
        h = r / np.cos(lat) - N
        lat = np.arctan2(x[:, 2], r * (1 - WGS_E2 * N / (N + h)))
    return np.column_stack([lat, lon, h])


def llh2ecef(llh):
    llh = np.atleast_2d(llh)
    lat, lon, h = llh.T
    N = WGS_A / np.sqrt(1 - WGS_E2 * np.sin(lat) ** 2)
    return np.column_stack([(N + h) * np.cos(lat) * np.cos(lon), (N + h) * np.cos(lat) * np.sin(lon),
                            (N * (1 - WGS_E2) + h) * np.sin(lat)])


def enu_rot(lat, lon):
    """Rows = east, north, up unit vectors in ECEF."""
    sl, cl, so, co = np.sin(lat), np.cos(lat), np.sin(lon), np.cos(lon)
    return np.array([[-so, co, 0.0], [-sl * co, -sl * so, cl], [cl * co, cl * so, sl]])


class LocalFrame:
    """Local ENU tangent frame at a fixed origin."""

    def __init__(self, x0):
        self.x0 = np.asarray(x0, float)
        self.llh0 = ecef2llh(self.x0)[0]
        self.R = enu_rot(*self.llh0[:2])

    def to_enu(self, x):
        return (np.atleast_2d(x) - self.x0) @ self.R.T

    def to_ecef(self, e):
        return np.atleast_2d(e) @ self.R + self.x0

    def to_latlon(self, e):
        llh = ecef2llh(self.to_ecef(e))
        return np.degrees(llh[:, 0]), np.degrees(llh[:, 1]), llh[:, 2]


# ----------------------------------------------------------------------------- ephemeris
def dtow(a, b):
    """a - b for times of week, wrapped to +-half a week."""
    d = a - b
    return d - np.round(d / 604800.0) * 604800.0


def select_eph(nav, prn, t):
    """For each (prn, t): (kind, row) with kind 0 = nav.kep, 1 = nav.glo; healthy, nearest toe within the
    system's validity; row -1 if none."""
    kind = (np.asarray(prn) // 100 == GLO).astype(int)
    out = np.full(len(prn), -1)
    for kd, tab, keys in ((0, nav.kep, EPH_KEYS), (1, nav.glo, GEPH_KEYS)):
        if not len(tab):
            continue
        E = dict(zip(keys, tab.T))
        svh = E["svh"].astype(int)
        svh = np.where(E["prn"] // 100 == QZS, svh & 0xFE, svh)      # QZSS: bit 0 is not L1 C/A (RTKLIB)
        for p in np.unique(prn[kind == kd]):
            rows = np.where((E["prn"] == p) & (svh == 0))[0]
            if not len(rows):
                continue
            m = prn == p
            d = np.abs(dtow(t[m][:, None], E["toe"][rows][None, :]))
            best = d.argmin(1)
            out[np.where(m)[0]] = np.where(d[np.arange(len(best)), best] <= MAX_DTOE[int(p) // 100], rows[best], -1)
    return kind, out


def sat_pos_clk(eph, idx, t):
    """Keplerian ephemerides (GPS, QZSS, Galileo, BeiDou): ECEF position and clock offset (s, incl.
    relativistic term and single-frequency group delay) at GPS time t."""
    E = {k: eph[idx, j] for j, k in enumerate(EPH_KEYS)}
    sys_ = E["sys"].astype(int)
    mu = np.vectorize(MU.get)(sys_) if len(sys_) else np.zeros(0)
    omge = np.vectorize(OMGE_SYS.get)(sys_) if len(sys_) else np.zeros(0)
    t = t + (np.vectorize(T_OFF.get)(sys_) if len(sys_) else 0.0)      # into the system's time
    A = E["sqrtA"] ** 2
    tk = dtow(t, E["toe"])
    M = E["M0"] + (np.sqrt(mu / A ** 3) + E["deln"]) * tk
    Ek = M.copy()
    for _ in range(10):
        Ek = Ek - (Ek - E["e"] * np.sin(Ek) - M) / (1 - E["e"] * np.cos(Ek))
    sE, cE = np.sin(Ek), np.cos(Ek)
    u = np.arctan2(np.sqrt(1 - E["e"] ** 2) * sE, cE - E["e"]) + E["omg"]
    r = A * (1 - E["e"] * cE)
    i = E["i0"] + E["idot"] * tk
    s2u, c2u = np.sin(2 * u), np.cos(2 * u)
    u = u + E["cus"] * s2u + E["cuc"] * c2u
    r = r + E["crs"] * s2u + E["crc"] * c2u
    i = i + E["cis"] * s2u + E["cic"] * c2u
    x, y = r * np.cos(u), r * np.sin(u)
    ci, si = np.cos(i), np.sin(i)
    geo = bds_geo(E["prn"])
    O = np.where(geo, E["OMG0"] + E["OMGd"] * tk - omge * E["toe"],
                 E["OMG0"] + (E["OMGd"] - omge) * tk - omge * E["toe"])
    sO, cO = np.sin(O), np.cos(O)
    pos = np.column_stack([x * cO - y * ci * sO, x * sO + y * ci * cO, y * si])
    if geo.any():                          # BeiDou GEO: inertial-like frame rotated -5 deg, then by earth rotation
        g = geo
        xg, yg, zg = pos[g, 0], pos[g, 1], pos[g, 2]
        so, co = np.sin(omge[g] * tk[g]), np.cos(omge[g] * tk[g])
        pos[g] = np.column_stack([xg * co + yg * so * COS_5 + zg * so * SIN_5,
                                  -xg * so + yg * co * COS_5 + zg * co * SIN_5,
                                  -yg * SIN_5 + zg * COS_5])
    tc = dtow(t, E["toc"])
    f_rel = -2.0 * np.sqrt(mu) / C ** 2
    dts = E["f0"] + E["f1"] * tc + E["f2"] * tc ** 2 + f_rel * E["e"] * E["sqrtA"] * sE - E["tgd"]
    return pos, dts


def _glo_deq(x, acc):
    r2 = np.einsum("ij,ij->i", x[:, :3], x[:, :3])
    r3 = r2 * np.sqrt(r2)
    a = 1.5 * J2_GLO * MU_GLO * RE_GLO ** 2 / r2 / r3
    b = 5.0 * x[:, 2] ** 2 / r2
    c = -MU_GLO / r3 - a * (1.0 - b)
    w2 = OMGE_GLO ** 2
    return np.column_stack([x[:, 3], x[:, 4], x[:, 5],
                            (c + w2) * x[:, 0] + 2 * OMGE_GLO * x[:, 4] + acc[:, 0],
                            (c + w2) * x[:, 1] - 2 * OMGE_GLO * x[:, 3] + acc[:, 1],
                            (c - 2 * a) * x[:, 2] + acc[:, 2]])


def glo_pos_clk(geph, idx, t, step=60.0):
    """GLONASS ephemerides: ECEF (PZ-90 ~ WGS84) position by RK4 integration from toe, and clock
    offset -taun + gamn * (t - toe) (s), at GPS time t."""
    E = {k: geph[idx, j] for j, k in enumerate(GEPH_KEYS)}
    tt = dtow(t, E["toe"])
    dts = -E["taun"] + E["gamn"] * tt
    x = np.column_stack([E["x"], E["y"], E["z"], E["vx"], E["vy"], E["vz"]])
    acc = np.column_stack([E["ax"], E["ay"], E["az"]])
    rem = tt.copy()
    while len(rem) and np.abs(rem).max() > 1e-9:
        h = (np.sign(rem) * np.minimum(np.abs(rem), step))[:, None]
        k1 = _glo_deq(x, acc)
        k2 = _glo_deq(x + k1 * h / 2, acc)
        k3 = _glo_deq(x + k2 * h / 2, acc)
        k4 = _glo_deq(x + k3 * h, acc)
        x = x + (k1 + 2 * k2 + 2 * k3 + k4) * h / 6
        rem = rem - h[:, 0]
    return x[:, :3], dts


def pos_clk(nav, kind, idx, t):
    """Position and clock of every (kind, row) at GPS time t, both ephemeris kinds."""
    pos = np.full((len(idx), 3), np.nan)
    dts = np.full(len(idx), np.nan)
    for kd, fn, tab in ((0, sat_pos_clk, nav.kep), (1, glo_pos_clk, nav.glo)):
        m = kind == kd
        if m.any():
            pos[m], dts[m] = fn(tab, idx[m], t[m])
    return pos, dts


# ----------------------------------------------------------------------------- atmosphere
def klobuchar(t, llh, az, el, ion):
    if np.isnan(ion).any():
        return np.zeros_like(el)
    lat, lon = llh[:, 0] / np.pi, llh[:, 1] / np.pi
    psi = 0.0137 / (el / np.pi + 0.11) - 0.022
    phi = np.clip(lat + psi * np.cos(az), -0.416, 0.416)
    lam = lon + psi * np.sin(az) / np.cos(phi * np.pi)
    phi = phi + 0.064 * np.cos((lam - 1.617) * np.pi)
    tt = np.mod(43200.0 * lam + t, 86400.0)
    f = 1.0 + 16.0 * (0.53 - el / np.pi) ** 3
    amp = np.maximum(ion[0] + phi * (ion[1] + phi * (ion[2] + phi * ion[3])), 0.0)
    per = np.maximum(ion[4] + phi * (ion[5] + phi * (ion[6] + phi * ion[7])), 72000.0)
    x = 2 * np.pi * (tt - 50400.0) / per
    return C * f * np.where(np.abs(x) < 1.57, 5e-9 + amp * (1 + x * x * (-0.5 + x * x / 24.0)), 5e-9)


def saastamoinen(llh, el, humi=0.7):
    h = np.clip(llh[:, 2], 0.0, 1e4)
    pres = 1013.25 * (1 - 2.2557e-5 * h) ** 5.2568
    temp = 15.0 - 6.5e-3 * h + 273.16
    e = 6.108 * humi * np.exp((17.15 * temp - 4684.0) / (temp - 38.45))
    cz = np.cos(np.pi / 2 - el)
    trph = 0.0022768 * pres / (1 - 0.00266 * np.cos(2 * llh[:, 0]) - 0.00028 * h / 1e3) / cz
    trpw = 0.002277 * (1255.0 / temp + 0.05) * e / cz
    return trph + trpw


# ----------------------------------------------------------------------------- measurement model
LAMBDA_L1 = C / 1575.42e6


def corrected_ranges(obs, nav, ion, rx_ecef, isb=None):
    """Per measurement, at receiver positions rx_ecef[ep] (Sagnac / elevation / atmosphere):

    sat   satellite ECEF at transmission (Sagnac applied)     vsat  its ECEF velocity
    rho   corrected pseudorange   P + c*dts - iono - tropo     ~ |p - sat| + b
    rr    corrected range rate    -lambda*D + c*dts_dot - earth-rotation term
                                                               ~ e.(vsat - v) + b_dot   (e: unit LOS rx->sat)
    el, az (rad). Rows without ephemeris are NaN. isb: per-measurement inter-system bias (m), subtracted.
    """
    ep, prn, P = obs["ep"], obs["prn"], obs["pr"]
    t_rx = obs["t"][ep]
    kind, idx = select_eph(nav, prn, t_rx)
    ok = idx >= 0
    n = len(P)
    out = {k: np.full((n, 3), np.nan) for k in ("sat", "vsat")}
    out.update({k: np.full(n, np.nan) for k in ("rho", "rr", "el", "az")})
    if not ok.any():
        return out

    k, kd, Pk, rx = idx[ok], kind[ok], P[ok], rx_ecef[ep[ok]]
    f = lambda tt: pos_clk(nav, kd, k, tt)  # noqa: E731
    t_sv = t_rx[ok] - Pk / C                       # satellite clock time of transmission (exact)
    _, dts = f(t_sv)
    _, dts = f(t_sv - dts)
    t_tx = t_sv - dts
    pos, dts = f(t_tx)
    h = 0.05                                       # velocity and clock drift by central difference
    p1, c1 = f(t_tx + h)
    p0, c0 = f(t_tx - h)
    vel, dts_dot = (p1 - p0) / (2 * h), (c1 - c0) / (2 * h)

    tau = np.linalg.norm(pos - rx, axis=1) / C     # Sagnac: rotate by earth rotation during flight
    a = OMGE * tau
    ca, sa = np.cos(a), np.sin(a)
    rot = lambda v: np.column_stack([v[:, 0] * ca + v[:, 1] * sa, -v[:, 0] * sa + v[:, 1] * ca, v[:, 2]])  # noqa: E731
    pos, vel = rot(pos), rot(vel)

    llh = ecef2llh(rx)
    los = pos - rx
    sl, cl, so, co = np.sin(llh[:, 0]), np.cos(llh[:, 0]), np.sin(llh[:, 1]), np.cos(llh[:, 1])
    e_ = -so * los[:, 0] + co * los[:, 1]
    n_ = -sl * co * los[:, 0] - sl * so * los[:, 1] + cl * los[:, 2]
    u_ = cl * co * los[:, 0] + cl * so * los[:, 1] + sl * los[:, 2]
    elk = np.arctan2(u_, np.hypot(e_, n_))
    azk = np.mod(np.arctan2(e_, n_), 2 * np.pi)
    elc = np.maximum(elk, np.radians(1.0))

    out["sat"][ok], out["vsat"][ok], out["el"][ok], out["az"][ok] = pos, vel, elk, azk
    iono = klobuchar(t_rx[ok], llh, azk, elc, ion) * (FREQ_L1 / obs["freq"][ok]) ** 2
    if "iono_l1" in obs:                           # measured L1/L2C delay (iono_dual.py), GPS only
        meas = obs["iono_l1"][ok]
        use = np.isfinite(meas) & (kd == 0)
        if use.any():
            from iono_dual import local_model, remove_common
            tgd = nav.kep[k[use], EPH_KEYS.index("tgd")]
            # dts already holds -TGD (single-frequency clock); the receiver's L1/L2 bias is removed per epoch
            if obs.get("iono_mode", "dual") == "model":           # local thin-shell model fitted to the measurements
                mc = np.full(len(meas), np.nan)
                mc[use] = meas[use] - C * tgd
                gps_ok = kd == 0
                mod = local_model(mc[gps_ok], iono[gps_ok], ep[ok][gps_ok], obs["t"], elc[gps_ok], azk[gps_ok],
                                  llh[gps_ok, 0], llh[gps_ok, 1])
                fin = np.isfinite(mod)
                tmp = iono[gps_ok]
                tmp[fin] = mod[fin]
                iono[gps_ok] = tmp
            else:
                iono[use] = remove_common(meas[use] - C * tgd, iono[use], ep[ok][use], obs["t"])
    out["rho"][ok] = Pk + C * dts - iono - saastamoinen(llh, elc) - (0.0 if isb is None else isb[ok])
    # range rate; earth-rotation term of RTKLIB (receiver-velocity part is < 1 mm/s, dropped)
    out["rr"][ok] = (-obs["lam"][ok] * obs["dop"][ok] + C * dts_dot
                     - OMGE / C * (vel[:, 1] * rx[:, 0] - vel[:, 0] * rx[:, 1]))
    return out


def dop_sigma(el, dopstd, floor=0.05, lam=LAMBDA_L1):
    """Range-rate noise, m/s: receiver's Doppler std (Hz -> m/s) with a floor, inflated at low elevation."""
    se = np.sin(np.maximum(el, np.radians(5.0)))
    return np.maximum(dopstd * lam, floor) / np.sqrt(se)


def pr_sigma(el, cno, a=0.5):
    """Pseudorange noise model, m: elevation term (RTKLIB-like) inflated for weak C/N0."""
    se = np.sin(np.maximum(el, np.radians(5.0)))
    return a * np.sqrt(1 + 1 / se ** 2) * 10 ** (np.maximum(0.0, 40.0 - cno) / 20.0)


def cauchy_w(z, c):
    return 1.0 / (1.0 + (z / c) ** 2)


def huber_w(z, c):
    return np.minimum(1.0, c / np.maximum(np.abs(z), 1e-12))


# ----------------------------------------------------------------------------- per-epoch SPP
def spp_epochs(ep, sat, rho, sig, n_ep, x0, cauchy_c=3.0, iters=10, min_sat=5):
    """Robust (Cauchy IRLS) single-epoch least squares for every epoch.

    Unknowns per epoch: position (3, in the frame of sat/x0) and clock b (m).
    Returns pos (n_ep,3) NaN where unsolved, clock (n_ep,), robust weight per measurement,
    number of satellites per epoch.
    """
    pos = np.full((n_ep, 3), np.nan)
    clk = np.full(n_ep, np.nan)
    w_out = np.zeros(len(ep))
    order = np.argsort(ep, kind="stable")
    bounds = np.searchsorted(ep[order], np.arange(n_ep + 1))
    nsat = np.diff(bounds)
    x_last = np.array(x0, float)
    for k in range(n_ep):
        m = order[bounds[k]:bounds[k + 1]]
        if len(m) < min_sat:
            continue
        S, r, s = sat[m], rho[m], sig[m]
        x, b = x_last.copy(), 0.0
        w = np.ones(len(m))
        for it in range(iters):
            d = np.linalg.norm(S - x, axis=1)
            res = r - d - b
            if it == 0:
                b = np.median(res)
                res = res - np.median(res)
            if it >= 2:
                w = cauchy_w(res / s, cauchy_c)
            H = np.column_stack([(x - S) / d[:, None], np.ones(len(m))])
            W = w / s ** 2
            dx = np.linalg.solve(H.T @ (W[:, None] * H) + 1e-9 * np.eye(4), H.T @ (W * res))
            x, b = x + dx[:3], b + dx[3]
            if it >= 3 and np.abs(dx).max() < 1e-3:
                break
        if (w > 0.3).sum() >= 4:
            pos[k], clk[k], w_out[m] = x, b, w
            x_last = x
    return pos, clk, w_out, nsat


def velocity_epochs(ep, los_unit, vsat, rr, sig, n_ep, cauchy_c=3.0, iters=6, min_sat=5):
    """Robust single-epoch velocity from Doppler: rr_j = e_j.(vsat_j - v) + d, unknowns v (3), d (m/s).
    los_unit: unit vectors receiver -> satellite. Returns v (n_ep,3), d (n_ep,), weights."""
    v_out = np.full((n_ep, 3), np.nan)
    d_out = np.full(n_ep, np.nan)
    w_out = np.zeros(len(ep))
    order = np.argsort(ep, kind="stable")
    bounds = np.searchsorted(ep[order], np.arange(n_ep + 1))
    for k in range(n_ep):
        m = order[bounds[k]:bounds[k + 1]]
        if len(m) < min_sat:
            continue
        y = rr[m] - np.einsum("ij,ij->i", los_unit[m], vsat[m])        # = -e.v + d
        H = np.column_stack([-los_unit[m], np.ones(len(m))])
        w = np.ones(len(m))
        for it in range(iters):
            W = w / sig[m] ** 2
            x = np.linalg.solve(H.T @ (W[:, None] * H) + 1e-9 * np.eye(4), H.T @ (W * y))
            w = cauchy_w((y - H @ x) / sig[m], cauchy_c)
        if (w > 0.3).sum() >= 4:
            v_out[k], d_out[k], w_out[m] = x[:3], x[3], w
    return v_out, d_out, w_out


def code_minus_doppler(obs, sig, ref_span=30.0, max_gap=1.5, k_sigma=2.5, min_dev=3.0, young=5.0):
    """Per-satellite NLOS / multipath check from past data only (causal).

    For each satellite arc (continuous tracking, gaps <= max_gap s):
        O_k = P_k - P_0 + lambda * integral(Doppler dt)        ("code minus Doppler", trapezoid)
    Doppler is barely affected by reflections while the pseudorange is, so for a direct signal O stays
    flat; an NLOS / multipath episode shifts it. dev_k = O_k - median(O over the past ref_span s of the
    arc). Receiver clock resets (common ms jumps) are removed per epoch.

    Returns per measurement: flag (|dev| > max(min_dev, k_sigma*sig)), dev (m), arc age (s);
    young = arcs younger than `young` s (no baseline yet to judge them).
    """
    ep, prn, P, D = obs["ep"], obs["prn"], obs["pr"], obs["dop"]
    t = obs["t"][ep]
    n = len(P)
    order = np.lexsort((t, prn))
    same = np.zeros(n, bool)
    same[1:] = (prn[order][1:] == prn[order][:-1]) & (np.diff(t[order]) <= max_gap)
    step = np.zeros(n)                                       # P change minus Doppler-predicted change
    o = order
    dt = np.diff(t[o])
    lam = obs["lam"][o] if "lam" in obs else np.full(n, LAMBDA_L1)
    step[1:] = np.where(same[1:], (P[o][1:] - P[o][:-1]) + lam[1:] * 0.5 * (D[o][1:] + D[o][:-1]) * dt, 0.0)
    # receiver clock resets show up as the same huge step on every satellite of an epoch
    step_m = np.zeros(n)
    step_m[o] = step
    ok = np.zeros(n, bool)
    ok[o] = same
    w = np.where(ok)[0]
    w = w[np.argsort(ep[w], kind="stable")]
    for g in np.split(w, np.where(np.diff(ep[w]))[0] + 1):
        if len(g):
            med = np.median(step_m[g])
            if abs(med) > 50.0:
                step_m[g] -= med
    step = step_m[o]

    flag = np.zeros(n, bool)
    dev = np.zeros(n)
    age = np.zeros(n)
    arc_start = np.where(~same)[0]
    bounds = np.append(arc_start, n)
    for a, b in zip(bounds[:-1], bounds[1:]):
        idx = o[a:b]
        tt = t[idx]
        O = np.cumsum(step[a:b])
        lo = np.searchsorted(tt, tt - ref_span)
        ref = np.array([np.median(O[lo[i]:i + 1]) for i in range(b - a)])
        dev[idx] = O - ref
        age[idx] = tt - tt[0]
    flag = np.abs(dev) > np.maximum(min_dev, k_sigma * sig)
    return flag, dev, age, age < young


def cno_template(obs, el, use, pct=90.0, min_n=30):
    """The receiver's own C/N0-vs-elevation template: the pct percentile of C/N0 per system and 5 deg
    elevation bin over the measurements in `use` (no reference needed). NaN where a bin has < min_n."""
    eb = np.clip((np.degrees(np.nan_to_num(el)) // 5).astype(int), 0, 17)
    out = np.full(len(el), np.nan)
    for s_ in np.unique(obs["sys"]):
        for b in range(18):
            cell = (obs["sys"] == s_) & (eb == b)
            if (cell & use).sum() >= min_n:
                out[cell] = np.percentile(obs["cno"][cell & use], pct)
    return out


def cno_template_causal(obs, el, use, pct=90.0, min_n=30, step=10.0):
    """Causal version of cno_template: the template applied to a measurement at time t is learned only from the
    measurements in `use` up to the start of t's step-long block (recomputed every `step` s). NaN (no penalty)
    while a bin has < min_n past measurements, so the first minutes of a drive are not penalised."""
    eb = np.clip((np.degrees(np.nan_to_num(el)) // 5).astype(int), 0, 17)
    tm = obs["t"][obs["ep"]]
    blk = np.floor((tm - tm.min()) / step).astype(int)
    out = np.full(len(el), np.nan)
    for s_ in np.unique(obs["sys"]):
        for b in range(18):
            cell = (obs["sys"] == s_) & (eb == b)
            if not cell.any():
                continue
            ci = np.where(cell)[0]
            src = ci[use[ci]]
            src = src[np.argsort(tm[src], kind="stable")]
            ts, vs = tm[src], obs["cno"][src]
            for k in np.unique(blk[ci]):
                n_past = np.searchsorted(ts, tm.min() + k * step, side="left")   # strictly before the block
                if n_past >= min_n:
                    out[ci[blk[ci] == k]] = np.percentile(vs[:n_past], pct)
    return out


# ----------------------------------------------------------------------------- multi-GNSS SPP driver
def bias_group(obs):
    """Inter-system bias group per measurement: 1000 * system, GLONASS + frequency channel + 7."""
    return obs["sys"] * 1000 + np.where(obs["sys"] == GLO, obs["frq"] + 7, 0)


def _group_medians(grp, res, ok, min_n=30):
    out = {}
    for g in np.unique(grp[ok]):
        r = res[ok & (grp == g)]
        if len(r) >= min_n:
            out[int(g)] = float(np.median(r))
    return out


def solve_spp(obs, nav, ion, x0, elev_mask=10.0, cno_mask=20.0, sig_pr=0.5, cauchy_c=3.0, verbose=True):
    """Per-epoch robust SPP with every system in obs, sharing one receiver clock.

    Inter-system biases (one per system, GLONASS one per frequency channel) relative to GPS are taken
    as constant over the file: first a GPS-only SPP gives position + clock at every epoch, the median
    residual of each other group over epochs with >= 6 GPS satellites is its bias; then an all-system
    SPP refines them once. Returns a dict: Cr (corrected_ranges at the final positions), use (mask),
    m (= where(use)), sig (pseudorange sigma), spp (n_ep, 3 ECEF, NaN unsolved), clk, w (robust weights
    of m), good, rx (positions interpolated over unsolved epochs), isb (per measurement, m),
    isb_table {group: m}.
    """
    n = len(obs["t"])
    ep, grp = obs["ep"], bias_group(obs)
    ii = np.arange(n)
    isb = np.zeros(len(obs["pr"]))
    ref_g = 0 if (grp == 0).any() else int(np.bincount(grp // 1000).argmax() * 1000)

    def run(sel, rx, n_iter=2):
        for _ in range(n_iter):            # corrections depend (weakly) on receiver position
            Cr = corrected_ranges(obs, nav, ion, rx, isb)
            el = Cr["el"]
            use = sel & np.isfinite(Cr["rho"]) & (el > np.radians(elev_mask)) & (obs["cno"] >= cno_mask)
            m = np.where(use)[0]
            sig = pr_sigma(np.nan_to_num(el, nan=0.5), obs["cno"], sig_pr)
            spp, clk, w, _ = spp_epochs(ep[m], Cr["sat"][m], Cr["rho"][m], sig[m], n, x0, cauchy_c)
            good = np.isfinite(spp[:, 0])
            if good.any():
                rx = np.column_stack([np.interp(ii, ii[good], spp[good, j]) for j in range(3)])
        return dict(Cr=Cr, use=use, m=m, sig=sig, spp=spp, clk=clk, w=w, good=good, rx=rx)

    rx0 = np.tile(x0, (n, 1))
    multi = len(np.unique(grp)) > 1
    if multi:
        R = run(grp == ref_g, rx0)
        n_ref = np.bincount(ep[R["m"]], minlength=n)
        res = R["Cr"]["rho"] - np.linalg.norm(R["rx"][ep] - R["Cr"]["sat"], axis=1) - R["clk"][ep]
        ok = np.isfinite(res) & R["good"][ep] & (n_ref[ep] >= 6) & (R["Cr"]["el"] > np.radians(elev_mask)) \
            & (obs["cno"] >= cno_mask)
        med = _group_medians(grp, res, ok)
        med[ref_g] = 0.0
        # groups with too little data: their system's median (GLONASS channels), else 0
        sysmed = _group_medians(grp // 1000 * 1000, res, ok)
        isb = np.array([med.get(int(g), sysmed.get(int(g // 1000 * 1000), 0.0)) for g in grp])
        R = run(np.ones(len(grp), bool), R["rx"], n_iter=1)
        res = R["Cr"]["rho"] - np.linalg.norm(R["rx"][ep] - R["Cr"]["sat"], axis=1) - R["clk"][ep]
        ok = np.zeros(len(grp), bool)
        ok[R["m"]] = (R["w"] > 0.3) & R["good"][ep[R["m"]]]
        d = _group_medians(grp, res, ok)
        d0 = d.get(ref_g, 0.0)
        isb = isb + np.array([d.get(int(g), d0) - d0 for g in grp])
    R = run(np.ones(len(grp), bool), R["rx"] if multi else rx0, n_iter=1 if multi else 2)
    R["isb"] = isb
    R["isb_table"] = {int(g): float(isb[grp == g][0]) for g in np.unique(grp)}
    if verbose:
        from ubx_raw import SYS_LETTER
        names = {g: SYS_LETTER.get(g // 1000, "?") + (f"{g % 1000 - 7:+d}" if g // 1000 == GLO else "")
                 for g in R["isb_table"]}
        nsat = np.bincount(ep[R["m"]], minlength=n)
        print("Inter-system biases vs GPS, m: " + ", ".join(f"{names[g]} {v:+.1f}" for g, v in R["isb_table"].items()))
        print(f"SPP solved at {R['good'].mean() * 100:.1f}% of epochs, median {np.median(nsat):.0f} satellites used")
    return R
