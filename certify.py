from flint import arb,acb,arb_poly,arb_series,ctx
import sys,time
fine='--fine' in sys.argv
ctx.prec=240 if fine else 210
pi=arb.pi()
half=arb(1)/2
root=arb(2).sqrt()
den=2200 if fine else 2000
stride=4
count=den*33//10
pad=20
weights=[12057,0,11049,4669,9857,7303,9850,8809,10246,9900,10764,10859,11350,11836,12009,12958,12753,14353,13611,16173,14584,18658,15619,22165,16589,27245,17228,34749,17041,46032,15104,63285,9828,89698,0,124958,0,128525,103597,0,20442,4246]

def switch(pos):
    def gaussian(diff):
        return (-200*diff*diff).exp()
    return (pos/2-1/(1000*pos)-1/(1000*(8-pos))).exp()*sum(weight*gaussian(pos-arb(11+index)/20) for index,weight in enumerate(weights))/10**6

def corrections():
    nodes=[arb(2*index+1)/2 for index in range(-pad,pad)]
    product=arb_poly.from_roots(nodes)
    pure=[]; logs=[]
    for degree in range(2*pad):
        var=arb_series([-degree,1],2)
        hur=((var*arb(2).log()).exp()-1)*var.zeta()
        pure.append(-hur[0]); logs.append(hur[1])
    result=[]
    for node in nodes:
        basis=arb_poly.from_roots([other for other in nodes if other!=node])*(1/product.derivative()(node))
        plain=sum(basis[index]*val for index,val in enumerate(pure))
        log=sum(basis[index]*val for index,val in enumerate(logs))
        result.append((plain,log-plain*abs(node).log()))
    return result

def table(pos):
    arg=pos.exp().acosh()
    return arg,arg.sinh(),(-2*arg).exp(),(-arg/2).exp()

def prepare():
    global corr,xtab,ytab,dtab,xchi,ychi
    corr=corrections()
    base=den*3//50
    xs=[arb(base+index)/den for index in range(stride//2,count,stride)]
    ys=[arb(base+index+half)/den for index in range(-pad,count)]
    xtab=list(map(table,xs)); ytab=list(map(table,ys))
    xchi=[switch(pos)*pos.exp() for pos in xs]
    ychi=list(map(switch,ys))
    assert all(val.is_finite() for val in xchi+ychi)
    ds=[(index+half)/den for index in range(count)]
    dtab=[(pos,(-pos).exp(),(-2*pos).exp(),(-pos/2).exp()) for pos in ds]

def certify(order):
    par=acb(half,-order)
    factor=root/pi*par.gamma()*pi.sqrt()/(par+half).gamma()
    thermal=(order*pi).tanh()
    coeff=[acb(1)]
    for index in range(1,520):
        coeff.append(coeff[-1]*(index-half)*(par+index-1)/(index*(par+index-half)))
    error=arb(0,'1e-30')
    def wave(arg,small,decay,deriv):
        phase=factor*decay*acb(0,order*arg).exp()
        if small<arb('0.12'):
            val=acb(small).hypgeom_2f1(half,par,par+half)
            if deriv:
                slope=acb(small).hypgeom_2f1(half+1,par+1,par+half+1)*half*par/(par+half)
            if val.is_finite() and (not deriv or slope.is_finite()):
                return phase*val,phase*(-par*val-2*small*slope) if deriv else None
        length=int(44/float(arg))+2
        assert length<len(coeff) and small**length*(length+2)/(1-small)**2<arb('1e-30')
        val=coeff[length-1]; slope=val*(length-1)
        for index in range(length-2,-1,-1):
            val=val*small+coeff[index]
            if deriv: slope=slope*small+coeff[index]*index
        val+=acb(error,error); slope+=acb(error,error)
        return phase*val,phase*(-par*val-2*slope) if deriv else None
    def radial(entry):
        arg,sinh,small,decay=entry
        val,slope=wave(arg,small,decay,True)
        if order:
            return val.imag/thermal,sinh*slope.imag/thermal,val.real,sinh*slope.real
        point=(1-arg.cosh())/2
        return point.hypgeom_2f1(half,half,1)/root,-sinh**2*point.hypgeom_2f1(half+1,half+1,2)/(8*root),val.real,sinh*slope.real
    def left(which):
        row=[arb(0)]*count
        for index,entry in enumerate(xdata): row[index*stride+stride//2]=xchi[index]*(entry[which] if which<2 else 1)
        return arb_poly(row[::-1])
    xdata=list(map(radial,xtab)); ydata=list(map(radial,ytab))
    assert all(val.is_finite() for row in xdata+ydata for val in row)
    first,prime,unit=map(left,range(3))
    def right(which):
        return arb_poly([mass*entry[which] for mass,entry in zip(ychi,ydata)])
    products=[prime*right(0),first*right(1),prime*right(2),first*right(3),unit*arb_poly(ychi)]
    assert all(all(val.is_finite() for val in poly) for poly in products)
    def time_modes(pos,small,decay):
        if pos<arb('.15'):
            point=-(pos/2).sinh()**2
            term=arb(1); regular=arb(1)
            dig=-(pos/2).sinh().log()-arb.const_euler()-par.digamma().real
            singular=dig
            for index in range(1,80):
                fac=(index-half)**2+order**2
                term*=point*fac/index**2
                dig+=arb(1)/index-(index-half)/fac
                regular+=term; singular+=term*dig
            assert abs(term)*(1+abs(dig))<arb('1e-30')
            return (regular+error)/root,(singular+error)*root/pi
        val,_=wave(pos,small,decay,False)
        green=val.imag/thermal if order else (-(pos/2).sinh()**2).hypgeom_2f1(half,half,1)/root
        return green,val.real
    total=arb(0)
    for index,(pos,ratio,small,decay) in enumerate(dtab):
        green,had=time_modes(pos,small,decay)
        assert green.is_finite() and had.is_finite()
        if order:
            topk=decay*(order*pos).sin()/(pi*thermal)
            tops=decay*(order*pos).cos()/pi
        else:
            topk=decay*pos/pi**2; tops=decay/pi
        for sign in ((1,-1) if index<pad else (1,)):
            offset=index if sign>0 else -index-1
            slot=count-1+pad+offset
            mult=ratio if sign>0 else 1/ratio
            common=2/(1-mult**2)
            kval=common*(products[0][slot]-mult*products[1][slot]-products[4][slot]*(topk if sign>0 else -topk/ratio))
            sval=common*(products[2][slot]-mult*products[3][slot]-products[4][slot]*(tops if sign>0 else tops/ratio))
            value=had*kval+green*sval
            if sign>0: total+=value
            if index<pad:
                plain,log=corr[pad+offset]
                total+=plain*value-log*2/pi*green*kval
    return total*stride/den**2

if __name__=='__main__':
    prepare()
    total=arb(0)
    for order in range(161):
        start=time.time(); result=certify(order)
        assert result.is_finite()
        total+=result*(2 if order else 1)
        print(order,result,time.time()-start,flush=True)
    print('total',total)
    assert total>arb('-0.00003129') and total<arb('-0.00003128')
