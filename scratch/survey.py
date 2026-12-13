"""Numerical search diagnostics. No interval statements are made here."""

from finder import flow, mp, np, point, root, saddle
from loop import frame


def periodic(energy):
    left, right = sorted(val.real for val in np.roots([2/3,-1,0,2*energy]))[:2]
    seeds = []
    for pos in np.linspace(left,right,15)[1:-1]:
        limit = np.sqrt(2*energy-pos**2+2*pos**3/3)
        seeds.extend((pos,limit*frac) for frac in np.linspace(-.98,.98,13))
    found = []
    for period in range(1,6):
        def residual(state):
            image, jac, _ = point(energy,state,2*period)
            return image-state,jac-np.eye(2)
        for seed in seeds:
            result = root(residual,seed,jac=True,options={'maxfev':30,'xtol':1e-11})
            state = result.x
            if not (left < state[0] < right and np.linalg.norm(result.fun)<1e-10):continue
            if any(np.linalg.norm(state-known)<1e-7 for known in found):continue
            found.append(state)
            trace = point(energy,state,2*period)[1].trace()
            print('root',energy,period,state,trace,np.exp(np.arccosh(max(1,abs(trace)/2))/period))
        print('cumulative',energy,period,len(found),flush=True)


def estimate(text):
    energy = mp.mpf(text)
    origin, direction, _, rate = saddle(energy,False)
    target, unstable, stable, _ = saddle(energy,True)
    change = mp.inverse(frame(unstable,stable))
    steps = int(mp.ceil(mp.log(mp.mpf('1e9'),rate)))
    approach = int(mp.nint((12+700*(mp.mpf('.05132')-energy))/mp.log(rate)))
    samples = []
    for quarter in range(4):
        offset = 4*energy*rate**(mp.mpf(quarter)/4-steps)
        image,_ = flow(energy,origin+offset*direction,steps+approach)
        coords = change*(image-target)
        samples.append(coords[0]*coords[1])
    amplitude = mp.hypot(samples[0]-samples[2],samples[1]-samples[3])/2
    print('split',text,mp.nstr(rate,8),mp.nstr(amplitude,7),flush=True)
    return mp.log(rate),mp.log(amplitude)


if __name__=='__main__':
    for energy in [.04,.045,.05]:periodic(energy)
    baseline,reference = estimate('.05132')
    for text in ['.05','.045','.042','.04','.038']:
        exponent,signal = estimate(text)
        print('three logarithm length model',text,float((198*baseline+3*(reference-signal))/exponent+2))
