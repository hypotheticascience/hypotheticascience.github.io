# Variant of cooling.py: soil starts warmer at depth (annual mean below ~1.5 m). Used for the simulator's underground option and as a robustness check.
"""Hypothetica Episode 1: what Earth's surface does in the 100 days after the Sun vanishes (light AND gravity).
Our own model, written for this episode. All results are MODELLED. Physics, per column:
  * atmosphere: one slab, heat capacity c_p*p_s/g; grey emissivity that falls as water vapour freezes out
    (0.85 at 288 K -> 0.55 below 230 K: CO2 + residual), emits up and down
  * land: 12-layer soil/snow conduction column (stored heat comes back up), sensible heat to the air
  * ocean: convective mixed layer that deepens into the initial temperature profile as the surface cools
    (cold water sinks, warmer water below is mixed up); sea ice grows by conduction once the mixed layer
    reaches freezing (Stefan); ice surface temperature from its own energy balance
  * geothermal heat flow 0.09 W/m^2 (Iceland ~0.2) at the bottom of land columns
  * horizontal air exchange: each column's air relaxes toward the air it draws from (timescale tau)
Inputs: NOAA 20th-century means (land 8.5 C, ocean 16.1 C); city December means; Stefan-Boltzmann.
Our own choices are the constants below, the column setup in run(), and tau_scale (heat transport)."""
import json, math, sys
import numpy as np

SIG = 5.670374e-8
CA = 1004 * 1.0e5 / 9.81          # J/m2/K, whole air column at 1000 hPa
RHO_W, C_W = 1025.0, 3990.0       # sea water
TF = 271.35                       # sea-water freezing point (K), -1.8 C
K_ICE, RHO_I, L_F = 2.2, 917.0, 3.34e5
DT = 900.0                        # s
DAYS = 100

def eps_atm(Ta):
    return 0.55 + 0.30 * min(1.0, max(0.0, (Ta - 230.0) / 58.0))

class Land:
    def __init__(s, T0, kind="soil", geo=0.09, Tdeep=None):
        s.z = np.array([0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.5, 4.0, 6.0])
        s.dz = np.diff(np.r_[0, s.z])
        s.k, s.rc = (0.25, 0.7e6) if kind == "snow" else (1.2, 2.0e6)
        Td = T0 if Tdeep is None else Tdeep
        s.T = Td + (T0 - Td) * np.exp(-s.z / 1.5); s.geo = geo
    @property
    def Ts(s): return s.T[0]
    def step(s, Ta, eps, h):
        # explicit conduction is unstable for the thin top layer at DT, so substep (60 s, well inside dz^2/2D)
        dz = s.dz; sub = 15; dt = DT / sub; up = sens = 0.0
        for _ in range(sub):
            Ts = s.T[0]
            Fsurf = -SIG * Ts**4 + eps * SIG * Ta**4 - h(Ts, Ta) * (Ts - Ta)
            flux = np.zeros(len(s.T) + 1)
            flux[0] = Fsurf
            flux[1:-1] = -s.k * (s.T[1:] - s.T[:-1]) / (0.5 * (dz[1:] + dz[:-1]))
            flux[-1] = -s.geo
            s.T += dt * (flux[:-1] - flux[1:]) / (s.rc * dz)
            up += SIG * Ts**4 / sub; sens += h(Ts, Ta) * (Ts - Ta) / sub
        return up, sens

class Ocean:
    def __init__(s, sst, deep=275.15, scale=350.0, D0=60.0, polar=False):
        s.zs = np.linspace(0, 1500, 3001); s.prof = deep + (sst - deep) * np.exp(-s.zs / scale)
        if polar:   # fresh halocline: mixing stops at the mixed-layer base, so ice forms instead
            s.prof = np.where(s.zs <= D0, sst, deep)
        s.polar = polar; s.D0 = D0
        s.T = sst; s.D = D0; s.h = 0.0; s.Ti = TF
        s.cum = np.concatenate([[0], np.cumsum(s.prof[1:] * np.diff(s.zs))])
    def _deepen(s):
        if s.polar: return
        # mixed layer temperature T over depth D must equal the mean of the original profile over D
        # once that mean exceeds T, the layer has to entrain deeper (convection)
        while s.D < s.zs[-1] - 1:
            i = int(s.D / 0.5)
            if s.prof[i] > s.T + 1e-4:
                Dn = s.D + 0.5; j = int(Dn / 0.5)
                s.T = (s.T * s.D + s.prof[j] * 0.5) / Dn; s.D = Dn
            else:
                break
    @property
    def Ts(s): return s.Ti if s.h > 0.005 else s.T
    def step(s, Ta, eps, hfun):
        if s.h <= 0.005:
            Ts = s.T
            Fs = -SIG * Ts**4 + eps * SIG * Ta**4 - hfun(Ts, Ta) * (Ts - Ta)
            s.T += DT * Fs / (RHO_W * C_W * s.D)
            s._deepen()
            if s.T < TF:
                excess = (TF - s.T) * RHO_W * C_W * s.D
                s.T = TF; s.h += excess / (RHO_I * L_F)
            return SIG * Ts**4, hfun(Ts, Ta) * (Ts - Ta)
        # ice: solve surface temperature where conduction through the ice = net surface loss
        lo, hi = 150.0, TF
        for _ in range(40):
            Ti = 0.5 * (lo + hi)
            cond = K_ICE * (TF - Ti) / s.h
            net = -SIG * Ti**4 + eps * SIG * Ta**4 - hfun(Ti, Ta) * (Ti - Ta) + cond
            if net > 0: lo = Ti
            else: hi = Ti
        s.Ti = Ti
        s.h += DT * K_ICE * (TF - Ti) / s.h / (RHO_I * L_F)
        return SIG * Ti**4, hfun(Ti, Ta) * (Ti - Ta)

import os
H_OCEAN = float(os.environ.get('H_OCEAN', '25'))   # sensible + latent (sea smoke condenses in the air column)
def h_ocean(Ts, Ta): return H_OCEAN if Ts > Ta else 4.0
def h_land(Ts, Ta): return 8.0 if Ts > Ta else 2.5    # stable inversion over cold ground

class Column:
    def __init__(s, name, surf, Ta0, tau_days, source=None):
        s.name, s.surf, s.Ta, s.tau, s.src = name, surf, Ta0, tau_days * 86400.0, source
    def step(s, Ta_src):
        e = eps_atm(s.Ta)
        up, sens = s.surf.step(s.Ta, e, h_ocean if isinstance(s.surf, Ocean) else h_land)
        dTa = (e * up + sens - 2 * e * SIG * s.Ta**4) / CA
        if Ta_src is not None:
            dTa += (Ta_src - s.Ta) / s.tau
        s.Ta += DT * dTa

def C(x): return x - 273.15

def run(tau_scale=1.0):
    K = 273.15
    T = lambda d: d * tau_scale
    cols = {
      "ocean":       Column("global ocean", Ocean(16.1 + K), 14.5 + K, 1e9),
      "land":        Column("global land", Land(8.5 + K), 8.5 + K, T(12.0), "ocean"),
      "polar_sea":   Column("polar ocean (ice lid)", Ocean(-1.5 + K, polar=True, D0=50.0), -8 + K, T(8.0), "ocean"),
      "n_atlantic":  Column("N Atlantic off Iceland", Ocean(6.5 + K, deep=276.5, scale=800.0), 3 + K, T(4.0), "ocean"),
      "tropic_sea":  Column("tropical sea", Ocean(29.0 + K, deep=277.0, scale=250.0), 27.5 + K, T(4.0), "ocean"),
      "reykjavik":   Column("Reykjavik", Land(1.0 + K, geo=0.2, Tdeep=5.0 + K), 0.5 + K, T(1.5), "n_atlantic"),
      "singapore":   Column("Singapore", Land(27.0 + K, Tdeep=27.5 + K), 27.0 + K, T(1.5), "tropic_sea"),
      "chicago":     Column("Chicago", Land(-2.0 + K, Tdeep=10.5 + K), -2.5 + K, T(6.0), "land"),
      "antarctica":  Column("Antarctic plateau base", Land(-30.0 + K, kind="snow", geo=0.06, Tdeep=-50.0 + K), -31.0 + K, T(40.0), "land"),
    }
    n = int(DAYS * 86400 / DT); per_day = int(86400 / DT)
    out = {k: [] for k in cols}
    for i in range(n + 1):
        if i % per_day == 0:
            for k, c in cols.items():
                o = c.surf
                out[k].append({"day": i // per_day, "surface_C": round(C(o.Ts), 2), "air_C": round(C(c.Ta), 2),
                               **({"ice_m": round(o.h, 3), "mixed_m": round(o.D, 1)} if isinstance(o, Ocean) else
                                  {"ground_1m_C": round(C(o.T[7]), 2), "ground_4m_C": round(C(o.T[10]), 2)})})
        if i == n: break
        snap = {k: c.Ta for k, c in cols.items()}
        for k, c in cols.items():
            c.step(snap[c.src] if c.src else None)
    return out

if __name__ == "__main__":
    ts = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
    out = run(ts)
    json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else "cooling.json", "w"), indent=0)
    for d in (0, 1, 7, 30, 60, 100):
        l, o = out["land"][d], out["ocean"][d]
        g = 0.29 * l["surface_C"] + 0.71 * o["surface_C"]
        print(f"day {d:3d}  global {g:6.1f}  land {l['surface_C']:6.1f} (air {l['air_C']:6.1f})  ocean {o['surface_C']:6.1f} mix {o['mixed_m']:6.0f} m | "
              + "  ".join(f"{k[:5]} {out[k][d]['air_C']:6.1f}" for k in ("reykjavik", "singapore", "chicago", "antarctica"))
              + f" | ice {out['polar_sea'][d]['ice_m']:.2f} m (ice surf {out['polar_sea'][d]['surface_C']:.0f})")
