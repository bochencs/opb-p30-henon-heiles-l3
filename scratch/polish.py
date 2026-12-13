from finder import ct,refine,np,mp,flow

mp.dps=66
bits=212
unit=1<<bits

def evaluate(coeffs,step):
    val=0
    for term in reversed(coeffs):val=term+((val*step)>>bits)
    return val

def exact_center(energy,state):
    inputs=np.array([[float(val),float(val-float(val))] for val in [energy,*state]])
    output=np.empty((7,2))
    refine(inputs.ctypes.data,2,output.ctypes.data)
    total=int((mp.mpf(float(output[-1,0]))+float(output[-1,1]))*unit)
    pos,mom=state
    speed=mp.sqrt(2*energy-pos**2*(1-2*pos/3)-mom**2)
    xpos,ypos,xmom,ymom=[int(val*unit) for val in [0,pos,speed,mom]]
    while total>0:
        step=min(total,unit//6)
        total-=step
        xs=[xpos,xmom]
        ys=[ypos,ymom]
        for deg in range(46):
            cross=square=0
            for idx in range(deg+1):
                rev=deg-idx
                cross+=xs[idx]*ys[rev]
                square+=ys[idx]*ys[rev]-xs[idx]*xs[rev]
            divisor=(deg+1)*(deg+2)
            xs.append((-xs[deg]-(cross>>(bits-1)))//divisor)
            ys.append((-ys[deg]+(square>>bits))//divisor)
        xpos=evaluate(xs,step)
        ypos=evaluate(ys,step)
        xmom=evaluate([idx*val for idx,val in enumerate(xs)][1:],step)
        ymom=evaluate([idx*val for idx,val in enumerate(ys)][1:],step)
    dt=-mp.mpf(xpos)/xmom
    pos=mp.mpf(ypos)/unit
    mom=mp.mpf(ymom)/unit
    return mp.matrix([pos+dt*mom,mom+dt*pos*(pos-1)])

def polish(energy,path,direction):
    deriv=direction
    error=mp.matrix([0,0])
    corrections=[(deriv,error)]
    for idx,state in enumerate(path[:-1]):
        image=exact_center(energy,state)
        jac=flow(energy,state)[1]
        deriv=jac*deriv
        error=jac*error+image-path[idx+1]
        corrections.append((deriv,error))
    delta=-(path[-1][1]+error[1])/deriv[1]
    return [val+err+vec*delta for val,(vec,err) in zip(path,corrections)]
