from search import ct,Path,point,roots,np
from scipy.optimize import root
from mpmath import mp
import sys

mp.dps=42
refine=ct.CDLL(str(Path(__file__).resolve().with_name('dd.so'))).refine
refine.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p]
refine.restype=None

def flow(energy,state,steps=1):
    data=np.array([[float(val),float(val-float(val))] for val in [energy,*state]])
    output=np.empty((7,2))
    refine(data.ctypes.data,2*steps,output.ctypes.data)
    vals=[mp.mpf(float(high))+float(low) for high,low in output]
    return mp.matrix(vals[:2]),mp.matrix([vals[2:4],vals[4:6]])

def saddle(energy,upper):
    approx=float(energy)
    if upper:
        guess=root(lambda state:point(approx,state)[0]-state,[2.6*approx,np.sqrt(approx)*(1.25-4*approx)],tol=1e-13).x
    else:
        guess=[list(roots(approx,1))[1],0]
    center=mp.matrix(guess)
    for rep in range(4):
        image,jac=flow(energy,center)
        center-=mp.lu_solve(jac-mp.eye(2),image-center)
    trace=jac[0,0]+jac[1,1]
    mult=(trace+mp.sqrt(trace**2-4))/2
    unstable=mp.matrix([jac[0,1],mult-jac[0,0]])
    stable=mp.matrix([mult**-1-jac[1,1],jac[1,0]])
    return center,unstable/mp.norm(unstable),stable/mp.norm(stable),mult

def crossing(energy,upper,scale):
    center,unstable,stable,mult=upper
    steps=int(mp.nint(mp.log(3*energy/scale)/mp.log(mult)))
    scale=3*energy/mult**steps
    for rep in range(10):
        state,jac=flow(energy,center+scale*unstable,steps)
        tangent=jac*unstable
        if abs(state[1])<mp.mpf('1e-22'):break
        scale-=state[1]/tangent[1]
    if not abs(state[1])<mp.mpf('1e-18') or state[0]>-mp.sqrt(energy):
        raise ArithmeticError('crossing did not converge')
    return state[0],tangent[0]/tangent[1],scale*mult**steps

def probe(energy,lower,upper,phase,scale):
    center,unstable,stable,mult=lower
    target,exitvec,entryvec,_=upper
    frame=mp.inverse(mp.matrix([[exitvec[row],entryvec[row]] for row in range(2)]))
    offset=scale*mult**phase
    steps=int(mp.log(mp.mpf('.02')/offset)/mp.log(mult))+int(mp.log(mp.mpf('3e7'))/mp.log(mult))
    state,jac=flow(energy,center+offset*unstable,steps)
    coords=frame*(state-target)
    return coords[0]*coords[1],coords[0]*mult**(-steps),steps,coords

def homoclinic(energy,lower,upper,asymptote,scale):
    center,unstable,_,mult=lower
    samples=[]
    for idx in range(4):
        phase=mp.mpf(idx)/4
        product,launch,steps,coords=probe(energy,lower,upper,phase,scale)
        samples.append(launch/mult**phase)
    angle=mp.atan2(samples[0]-samples[2],samples[1]-samples[3])
    amplitude=mp.hypot(samples[0]-samples[2],samples[1]-samples[3])/2
    phase=-angle/(2*mp.pi)
    steps=int(mp.ceil(mp.log(asymptote/amplitude)/mp.log(mult)-phase))+2
    for rep in range(6):
        target=asymptote/mult**(steps+phase)/amplitude
        phase=(mp.asin(target)-angle)/(2*mp.pi)
    offset=scale*mult**phase
    for rep in range(8):
        state,jac=flow(energy,center+offset*unstable,steps)
        tangent=jac*unstable
        if abs(state[1])<mp.mpf('1e-10'):break
        offset-=state[1]/tangent[1]
    if not abs(state[1])<mp.mpf('1e-7') or state[0]>-mp.sqrt(energy):
        raise ArithmeticError('homoclinic seed did not converge')
    path=[center+offset*unstable]
    for idx in range(steps):path.append(flow(energy,path[-1])[0])
    for rep in range(4):
        tangent=unstable
        error=mp.matrix([0,0])
        corrections=[(tangent,error)]
        for idx in range(steps):
            image,jac=flow(energy,path[idx])
            error=jac*error+(image-path[idx+1])
            tangent=jac*tangent
            corrections.append((tangent,error))
        shift=-(path[-1][1]+error[1])/tangent[1]
        path=[state+err+vec*shift for state,(vec,err) in zip(path,corrections)]
    residual=max(mp.norm(flow(energy,path[idx])[0]-path[idx+1]) for idx in range(steps))
    if not residual<mp.mpf('1e-24'):raise ArithmeticError('matching residual too large')
    return path,tangent[0]/tangent[1],residual

def analyze(text):
    energy=mp.mpf(text)
    lower=saddle(energy,False)
    upper=saddle(energy,True)
    print(text,'A',mp.nstr(lower[0].T,16),'B',mp.nstr(upper[0].T,16),'lambda',mp.nstr(upper[3],12),flush=True)
    for size in ['1e-9','1e-11']:
        result=crossing(energy,upper,mp.mpf(size))
        print('B to R(B)',size,*[mp.nstr(val,22) for val in result],flush=True)
    path,slope,residual=homoclinic(energy,lower,upper,result[2],mp.mpf('1e-10'))
    print('A to A',len(path)-1,mp.nstr(path[0].T,24),mp.nstr(path[-1].T,26),mp.nstr(slope,10),mp.nstr(residual,4),flush=True)

if __name__=='__main__':
    for arg in sys.argv[1:]:analyze(arg)
