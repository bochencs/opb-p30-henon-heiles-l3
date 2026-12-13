from chains import mp, flow, saddle, reverse, sys, export
import numpy as np
from pathlib import Path


def frame(first, second):
    return mp.matrix([[first[row], second[row]] for row in range(2)])


def screen(energy,sets,edges):
    margins = []
    for src,dst in edges:
        origin,along,across = sets[src]
        target,exitvec,entryvec = sets[dst]
        inverse = mp.inverse(frame(exitvec,entryvec))
        for axis in (0,1):
            for sign in (-1,1):
                def coord(param):
                    point = origin+sign*(along,across)[axis]+param*(across,along)[axis]
                    return (inverse*(flow(energy,point)[0]-target))[axis]
                left,mid,right = map(coord,(-1,0,1))
                values = [left,mid,right]
                if left+right!=2*mid:
                    extremum = (left-right)/(2*(left+right-2*mid))
                    if abs(extremum)<1:values.append(coord(extremum))
                margin = 1-max(map(abs,values)) if axis else min(val*mp.sign(mid) for val in values)-1
                margins.append((float(margin),src,dst,axis))
    print('sampled margins',sorted(margins)[:4],flush=True)
    return min(margins)[0]


def shoot(energy, length, first, second, phase, other):
    interior = first<0
    first = abs(first)
    center, unstable, stable, rate = saddle(energy, not interior)
    directions = [unstable, -reverse*stable]
    origins = [center, reverse*center]
    counts = [length//2, length-length//2]
    launches = []
    for origin, direction, steps, guess, shift in zip(origins, directions, [first,second], [3,6], [phase,other]):
        offset = (4 if interior else guess)*energy/rate**steps
        for rep in range(0 if interior else 7):
            image, jac = flow(energy,origin+offset*direction,steps)
            offset -= image[1]/(jac*direction)[1]
        launches.append(offset*rate**shift)
    initial = launches.copy()
    for rep in range(12):
        ends = [flow(energy,origin+offset*direction,count) for origin,offset,direction,count in zip(origins,launches,directions,counts)]
        gap = ends[0][0]-reverse*ends[1][0]
        deriv = frame(ends[0][1]*directions[0], -reverse*ends[1][1]*directions[1])
        delta = mp.lu_solve(deriv,-gap)
        if max(abs(delta[idx]/launches[idx]) for idx in range(2))>.4:raise ValueError('bad seed')
        launches = [offset+change for offset,change in zip(launches,delta)]
        if mp.norm(gap)<mp.mpf('1e-19'):break
    if mp.norm(gap)>mp.mpf('1e-15'):raise ValueError('shooting residual')
    paths = []
    for origin,offset,direction,count in zip(origins,launches,directions,counts):
        path = [origin+offset*direction]
        for idx in range(count):path.append(flow(energy,path[-1])[0])
        paths.append(path)
    path = paths[0]+[reverse*val for val in paths[1][-2::-1]]
    for rep in range(3):
        along = [unstable]
        errors = [mp.matrix([0,0])]
        jacobians = []
        for idx, val in enumerate(path[:-1]):
            image,jac = flow(energy,val)
            jacobians.append(jac)
            along.append(jac*along[-1])
            errors.append(jac*errors[-1]+image-path[idx+1])
        delta = mp.lu_solve(frame(along[-1],stable),-errors[-1])
        path = [val+err+delta[0]*vec for val,err,vec in zip(path,errors,along)]
        launches = [offset+change for offset,change in zip(launches,delta)]
    across = [stable]
    for jac in reversed(jacobians):across.append(mp.inverse(jac)*across[-1])
    across.reverse()
    print('phase',*[round(float(mp.log(offset/base,rate)+shift),5) for offset,base,shift in zip(launches,initial,[phase,other])], 'stretch',mp.nstr(mp.norm(along[-1]),5),flush=True)
    return center,rate,launches,path,along,across


def fit(costs, boundary, safety, tight):
    count = len(costs)
    hessian = np.zeros((count,2,2,2))
    terms = np.array(costs,dtype=float).reshape(count,3,2)
    hessian[:,:,0,0] = terms[:,0]
    hessian[:,:,1,1] = terms[:,1]
    hessian[:,:,1,0] = hessian[:,:,0,1] = terms[:,2]/2
    centers = np.zeros((count+1,2))
    widths = np.ones_like(centers)
    for rep in range(250 if tight else 100):
        jac = np.eye(2)+2*np.einsum('nijk,nk->nij',hessian,centers[:-1])
        axes = np.tile(np.eye(2),(count+1,1,1))
        for idx in range(count):axes[idx+1,:,0] = jac[idx]@axes[idx,:,0]
        for idx in reversed(range(count)):axes[idx,:,1] = np.linalg.solve(jac[idx],axes[idx+1,:,1])
        axes[:,:,0] /= axes[-1,0,0]
        axes[:,:,1] /= axes[0,1,1]
        inverse = np.linalg.inv(axes[1:])
        scaled = axes*widths[:,None,:]
        quad = np.einsum('nai,nijk,njb,nkc->nabc',inverse,hessian,scaled[:-1],scaled[:-1])
        diag = np.diagonal(quad,axis1=2,axis2=3)
        fixed = np.diagonal(diag,axis1=1,axis2=2)
        variable = diag.sum(axis=2)-fixed
        cross = 2*abs(quad[:,:,0,1])
        maximum = abs(variable)+cross
        vertex = np.minimum(1,cross/np.maximum(2*abs(variable),1e-100))
        minimum = vertex*(abs(variable)*vertex-cross)
        drift = fixed+np.sign(variable)*(maximum+minimum)/2
        penalty = (maximum-minimum)/2*safety+(.000025 if tight else .00018)
        residual = centers[:-1]-centers[1:]+np.einsum('nijk,nj,nk->ni',hessian,centers[:-1],centers[:-1])
        delta = np.einsum('nij,nj->ni',inverse,residual)+drift
        changes = np.zeros_like(centers)
        changes[:-1,0] = -np.cumsum(delta[::-1,0])[::-1]
        changes[1:,1] = np.cumsum(delta[:,1])
        update = centers+np.einsum('nij,nj->ni',axes,changes)
        adjust = np.linalg.solve(np.array([axes[-1,0],axes[0,1]]),boundary-[update[-1,0],update[0,1]])
        update += axes@adjust
        desired = np.ones_like(widths)
        desired[:-1,0] += np.cumsum(penalty[::-1,0])[::-1]
        desired[1:,1] += np.cumsum(penalty[:,1])
        if np.max(desired)>1e8:raise ValueError('curvature exceeded')
        if max(np.max(abs(update-centers)),np.max(abs(widths-desired)))<1e-9:break
        centers += .4*(update-centers)
        widths += .4*(desired-widths)
    print('iteration',rep,'limits',widths[0,0],widths[-1,1],flush=True)
    return centers,scaled


def design(energy, data, safety):
    center,rate,launches,path,along,across = data
    tight = safety < 1.012
    fraction = mp.mpf('.999' if tight else '.98')
    padding = mp.mpf('1.00025' if tight else '1.005')
    widths = [offset/(1+(rate-1)*mp.mpf('.999' if tight else '.96'))/(1+fraction) for offset in launches]
    center += fraction*(widths[0]*along[0]-widths[1]*across[-1])
    minimum = padding/rate
    exit_size = widths[0]*minimum/mp.norm(along[-1])
    entry_size = widths[1]*minimum/mp.norm(across[0])
    exits = [vec*exit_size for vec in along]
    entries = [vec*entry_size for vec in across]
    transforms = [mp.inverse(frame(exitvec,entryvec)) for exitvec,entryvec in zip(exits,entries)]
    costs = []
    for idx,val in enumerate(path[:-1]):
        image,jac = flow(energy,val)
        terms = []
        for vec in [exits[idx],entries[idx],exits[idx]+entries[idx]]:
            scale = mp.mpf('1e-8')/mp.norm(vec)
            terms.append(transforms[idx+1]*((flow(energy,val+vec*scale)[0]+flow(energy,val-vec*scale)[0])/2-image)/scale**2)
        costs.append([terms[0],terms[1],terms[2]-terms[0]-terms[1]])
    boundary = np.sign([float(mp.fdot(exits[-1],along[0])),float(-mp.fdot(entries[0],across[-1]))])*float(fraction)/float(padding)
    shifts,axes = fit(costs,boundary,safety,tight)
    sets = [(center,widths[0]*along[0],widths[1]*across[-1])]
    for val,exitvec,entryvec,shift,axis in zip(path,exits,entries,shifts,axes):
        basis = frame(exitvec,entryvec)
        sets.append((val+basis*mp.matrix(shift),basis*mp.matrix(axis[:,0]),basis*mp.matrix(axis[:,1])))
    edges = [(idx,(idx+1)%len(sets)) for idx in range(len(sets))]+[(0,0)]
    return sets,edges


if __name__=='__main__':
    text,first,second,phase,other,safety,*settings=sys.argv[1:]
    energy=mp.mpf(text)
    data=shoot(energy,198,int(first),int(second),float(phase),float(other))
    sets,edges=design(energy,data,float(safety))
    if screen(energy,sets,edges)>0 and settings:
        order,step,bits,degree,*destination=settings
        export(text,sets,edges,int(order),step,int(bits),int(degree),Path(destination[0] if destination else 'submission'))
