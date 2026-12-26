import numpy as np,urllib.request as u,sys
from concurrent.futures import ThreadPoolExecutor
from numcodecs import Blosc
B="https://storage.googleapis.com/gcp-public-data-arco-era5/ar/1959-2022-6h-240x121_equiangular_with_poles_conservative.zarr/"
def raw(p):
    for i in range(4):
        try: return Blosc().decode(u.urlopen(B+p,timeout=60).read())
        except Exception as e: err=e
    raise err
lat=np.frombuffer(raw("latitude/0"),'<f8');lon=np.frombuffer(raw("longitude/0"),'<f8')
i=np.where((lon>=220)&(lon<=300))[0];j=np.where((lat>=20)&(lat<=65))[0]
k0,k1=11505-548,11505
out=np.lib.format.open_memmap('w.npy','w+',np.float16,((k1-k0)*8,2,13,len(i),len(j)))
def one(a):
    k,v=a;n=("u_component_of_wind","v_component_of_wind")[v]
    d=np.frombuffer(raw(f"{n}/{k}.0.0.0"),'<f4').reshape(8,13,240,121)
    out[(k-k0)*8:(k-k0+1)*8,v]=d[:,:,i[0]:i[-1]+1,j[0]:j[-1]+1]
with ThreadPoolExecutor(24) as e: list(e.map(one,[(k,v) for k in range(k0,k1) for v in(0,1)]))
np.savez('ax.npz',lat=lat[j],lon=lon[i],t0=k0*8);print(out.shape,lat[j][:2],lon[i][:2],np.isnan(out[::100]).sum())
