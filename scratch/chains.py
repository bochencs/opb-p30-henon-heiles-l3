from finder import mp,sys,saddle,flow
import json
from pathlib import Path
from polish import polish,exact_center

reverse=mp.diag([1,-1])

def arc(energy,center,direction,mult,steps,guess):
    offset=guess/mult**steps
    for rep in range(10):
        state,jac=flow(energy,center+offset*direction,steps)
        offset-=state[1]/(jac*direction)[1]
        if abs(state[1])<mp.mpf('1e-23'):break
    if abs(state[1])>mp.mpf('1e-10'):raise ArithmeticError('arc shooting failed')
    path=[center+offset*direction]
    for idx in range(steps):path.append(flow(energy,path[-1])[0])
    for rep in range(3):
        deriv=direction
        error=mp.matrix([0,0])
        corrections=[(deriv,error)]
        for idx in range(steps):
            image,jac=flow(energy,path[idx])
            deriv=jac*deriv
            error=jac*error+image-path[idx+1]
            corrections.append((deriv,error))
        delta=-(path[-1][1]+error[1])/deriv[1]
        path=[val+err+vec*delta for val,(vec,err) in zip(path,corrections)]
        offset+=delta
    if energy<mp.mpf('.045') and steps>100:
        path=polish(energy,path,direction)
    path+= [reverse*val for val in path[-2::-1]]
    vectors=[direction]
    for val in path[:-1]:vectors.append(flow(energy,val)[1]*vectors[-1])
    print('arc',steps,'start',mp.nstr(offset,6),'mid slope',mp.nstr(vectors[steps][0]/vectors[steps][1],8),'stretch',mp.nstr(mp.norm(vectors[-1]),5),flush=True)
    return path,vectors,offset

def boxes(data,mult,opposite):
    path,vectors,offset=data
    steps=len(path)//2
    width=offset/(1+(mult-1)*mp.mpf('.55'))
    start=width*(mult-1)*mp.mpf('.27')
    end=opposite/(1+(mult-1)*mp.mpf('.55'))*(1+1/mult)/2/mp.norm(vectors[-1])
    middle=end*mp.mpf('1.02')**steps
    if middle>=start:raise ArithmeticError('insufficient linear expansion')
    exits=[vec*(start*(middle/start)**(mp.mpf(idx)/steps) if idx<steps else end*mp.mpf('1.02')**(2*steps-idx)) for idx,vec in enumerate(vectors)]
    return width,[(val,vec,reverse*back) for val,vec,back in zip(path,exits,reversed(exits))]

def build(energy,first,second):
    center,unstable,stable,mult=saddle(energy,True)
    forward=arc(energy,center,unstable,mult,first,energy*3)
    backward=arc(energy,reverse*center,-reverse*stable,mult,second,energy*6)
    left,going=boxes(forward,mult,backward[2])
    right,coming=boxes(backward,mult,forward[2])
    sets=[(center,left*unstable,right*stable),*going,(reverse*center,reverse*stable*right,reverse*unstable*left),*coming]
    edges=[(idx,(idx+1)%len(sets)) for idx in range(len(sets))]+[(0,0)]
    return sets,edges

def screen(energy,sets,edges):
    worst=[]
    for src,dst in edges:
        center,exitvec,entryvec=sets[src]
        target,along,across=sets[dst]
        inverse=mp.inverse(mp.matrix([[along[row],across[row]] for row in range(2)]))
        margins=[]
        for sign in [-1,1]:
            for side in [-1,0,1]:
                coords=inverse*(flow(energy,center+sign*exitvec+side*entryvec)[0]-target)
                margins.extend([abs(coords[0])-1,1-abs(coords[1])])
        worst.append((float(min(margins)),src,dst))
    print('sets',len(sets),'worst sampled margins',sorted(worst)[:6],flush=True)
    return min(worst)[0]

def decimal(val):
    return mp.nstr(val,48,min_fixed=-70,max_fixed=70)

def export(text,sets,edges,order,step,bits,degree,folder=None):
    if len(sets)>200:raise ValueError('too many sets')
    hsets=[]
    for idx,box in enumerate(sets):
        item={'name':str(idx),'segments':1}
        for name,vec in zip(['center','u','s'],box):item[name]=list(map(decimal,vec))
        hsets.append(item)
    doc=dict(E=decimal(mp.mpf(text)),integrator=dict(order=order,step=step,bits=bits,tm_degree=degree),hsets=hsets,coverings=[[str(src),str(dst)] for src,dst in edges])
    if folder is None:folder=Path(__file__).parent/'trial'
    folder.mkdir(exist_ok=True)
    (folder/'certificate.json').write_text(json.dumps(doc,indent=2)+'\n')

if __name__=='__main__':
    text,first,second,*settings=sys.argv[1:]
    energy=mp.mpf(text)
    sets,edges=build(energy,int(first),int(second))
    if screen(energy,sets,edges)>0 and settings:
        order,step,bits,degree=settings
        export(text,sets,edges,int(order),step,int(bits),int(degree))
