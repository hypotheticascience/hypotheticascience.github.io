"""Hypothetica Ep1: where the planets go once the Sun (and its gravity) is gone. REBOUND N-body, Sun removed at t0.
Start state: astropy builtin ephemeris (VSOP-based), barycentric, 2026-12-22 16:00 UTC. MODELLED."""
import json, sys, numpy as np, rebound
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel, solar_system_ephemeris, SkyCoord, ICRS
import astropy.units as u
solar_system_ephemeris.set('builtin')
t0 = Time('2026-12-22T16:00:00', scale='utc')
GM = {'mercury':2.2032e13,'venus':3.24859e14,'earth':3.986004e14,'moon':4.9049e12,'mars':4.2828e13,
      'jupiter':1.26686534e17,'saturn':3.7931187e16,'uranus':5.793939e15,'neptune':6.836529e15}
G = 6.674e-11
sim = rebound.Simulation(); sim.units = ('s', 'm', 'kg'); sim.integrator = 'ias15'
names = list(GM)
for n in names:
    p, v = get_body_barycentric_posvel(n if n != 'earth' else 'earth', t0)
    if n == 'earth':
        pe, ve = p, v
    sim.add(m=GM[n]/G, x=p.x.to(u.m).value, y=p.y.to(u.m).value, z=p.z.to(u.m).value,
            vx=v.x.to(u.m/u.s).value, vy=v.y.to(u.m/u.s).value, vz=v.z.to(u.m/u.s).value)
# no move_to_com: keep the old solar-system barycentre frame (where the Sun was)
ps = sim.particles; ie, im = names.index('earth'), names.index('moon')
out = []; closest = {n: (1e99, 0) for n in names if n not in ('earth', 'moon')}
for d in range(0, 101):
    sim.integrate(d * 86400.0)
    E = np.array(ps[ie].xyz); M = np.array(ps[im].xyz)
    row = {'day': d, 'earth_km': (E/1e3).round(0).tolist(), 'moon_dist_km': round(float(np.linalg.norm(M - E))/1e3)}
    for n in closest:
        r = float(np.linalg.norm(np.array(ps[names.index(n)].xyz) - E)) / 1e3
        row[n + '_km'] = round(r)
        if r < closest[n][0]: closest[n] = (r, d)
    out.append(row)
E0 = np.array(out[0]['earth_km']); E100 = np.array(out[100]['earth_km'])
travel = float(np.linalg.norm(E100 - E0))
vel = (np.array(out[100]['earth_km']) - np.array(out[99]['earth_km'])) / 86400.0
c = SkyCoord(x=vel[0], y=vel[1], z=vel[2], representation_type='cartesian', frame=ICRS())
c = SkyCoord(ra=c.spherical.lon, dec=c.spherical.lat, frame='icrs')
res = {'start': str(t0), 'travel_100d_km': round(travel), 'speed_kms_day100': round(float(np.linalg.norm(vel)), 3),
       'heading_ra_deg': round(c.ra.deg, 2), 'heading_dec_deg': round(c.dec.deg, 2), 'heading_constellation': c.get_constellation(),
       'closest': {n: {'km': round(v[0]), 'day': v[1]} for n, v in closest.items()},
       'moon_dist_day0_100': [out[0]['moon_dist_km'], out[100]['moon_dist_km']],
       'moon_min_max_km': [min(r['moon_dist_km'] for r in out), max(r['moon_dist_km'] for r in out)]}
json.dump({'summary': res, 'daily': out}, open(sys.argv[1] if len(sys.argv) > 1 else 'path.json', 'w'))
print(json.dumps(res, indent=1))
