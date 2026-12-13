import ctypes as ct
import numpy as np
from scipy.optimize import brentq
from pathlib import Path

flow=ct.CDLL(str(Path(__file__).resolve().with_name('map.so'))).iterate
flow.argtypes=[ct.c_double]*3+[ct.c_int,ct.c_void_p]
flow.restype=None

def point(energy,state,count=2):
    data=np.empty(7)
    flow(energy,*state,count,data.ctypes.data)
    return data[:2],data[2:6].reshape(2,2),data[6]

def roots(energy,count):
    func=lambda pos: point(energy,[pos,0],count)[0][1]
    grid=np.linspace(*sorted(val.real for val in np.roots([2/3,-1,0,2*energy]))[:2],202)[1:-1]
    for left,right in zip(grid,grid[1:]):
        if func(left)*func(right)<0:
            yield brentq(func,left,right,xtol=1e-16)

if __name__=='__main__':
    for energy in [.055,.05,.045,.04,.038]:
        for count in [1,2,3]:
            for pos in roots(energy,count):
                state,jac,time=point(energy,[pos,0],2*count)
                print(energy,count,pos,np.trace(jac),jac[0,1],jac[1,0],time)
