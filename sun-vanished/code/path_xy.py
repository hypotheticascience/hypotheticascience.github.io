"""Ep1 drawing data: daily ecliptic x/y (km) of each planet after the Sun is removed (same REBOUND run as path.py),
plus the orbits they WOULD follow with the Sun (one sample per day for a full year), for the orbit-view animation.
Frame: old solar-system barycentre, ecliptic of J2000 (equatorial rotated by 23.439 deg). MODELLED."""
import json, sys, numpy as np, rebound
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel, solar_system_ephemeris
import astropy.units as u
solar_system_ephemeris.set('builtin')
t0 = Time('2026-12-22T16:00:00', scale='utc')
GM = {'sun': 1.32712440018e20, 'mercury':2.2032e13,'venus':3.24859e14,'earth':3.986004e14,'moon':4.9049e12,'mars':4.2828e13,
      'jupiter':1.26686534e17,'saturn':3.7931187e16,'uranus':5.793939e15,'neptune':6.836529e15}
G = 6.674e-11; eps = np.radians(23.439)
R = np.array([[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]])
def build(with_sun):
    sim = rebound.Simulation(); sim.units = ('s', 'm', 'kg'); sim.integrator = 'ias15'
    names = [n for n in GM if with_sun or n != 'sun']
    for n in names:
        p, v = get_body_barycentric_posvel(n, t0)
        sim.add(m=GM[n]/G, x=p.x.to(u.m).value, y=p.y.to(u.m).value, z=p.z.to(u.m).value,
                vx=v.x.to(u.m/u.s).value, vy=v.y.to(u.m/u.s).value, vz=v.z.to(u.m/u.s).value)
    return sim, names
out = {}
for key, ws, days in (('no_sun', False, 101), ('with_sun', True, 366)):
    sim, names = build(ws); rows = []
    for d in range(days):
        sim.integrate(d * 86400.0)
        rows.append({n: (R @ (np.array(sim.particles[i].xyz) / 1e3))[:2].round(0).tolist() for i, n in enumerate(names)})
    out[key] = rows
json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else 'path_xy.json', 'w'))
print('ok', out['no_sun'][0]['earth'], out['no_sun'][100]['earth'])
