# Writes the TikZ code of the figure "orthoscheme" (orthographic projection of the unit sphere).
import numpy as np
d=np.array([1.0,.62,.52]);d/=np.linalg.norm(d)
u=np.cross([0,0,1],d);u/=np.linalg.norm(u);v=np.cross(d,u);R=2.35
P=lambda p:(R*float(np.dot(p,u)),R*float(np.dot(p,v)))
def arc(a,b,n=25):
    a=np.array(a,float);a/=np.linalg.norm(a);b=np.array(b,float);b/=np.linalg.norm(b);w=np.arccos(np.clip(a@b,-1,1))
    return [(np.sin((1-t)*w)*a+np.sin(t*w)*b)/np.sin(w) for t in np.linspace(0,1,n)]
f=lambda pts:' -- '.join('(%.3f,%.3f)'%P(p) for p in pts)
def circ(n):
    n=np.array(n,float);n/=np.linalg.norm(n);e=np.cross(n,d);e/=np.linalg.norm(e);g=np.cross(n,e)
    if g@d<0:g=-g
    return [np.cos(t)*e+np.sin(t)*g for t in np.linspace(0,np.pi,49)]
A,B,C=(1,0,0),(1,1,0),(1,1,1)
o=[r'\begin{tikzpicture}[font=\small]',r'\draw[black!55] (0,0) circle (%.2f);'%R]
for n in [(1,-1,0),(0,1,-1),(0,0,1)]: o.append(r'\draw[black!40, line width=.5pt] '+f(circ(n))+';')
o.append(r'\filldraw[fill=seriesone!25, draw=seriesone, line width=1.3pt, line join=round] '+f(arc(A,B)+arc(B,C)[1:]+arc(C,A)[1:-1])+' -- cycle;')
# right angle mark at B
b=np.array(B)/2**.5; t1=np.array([1,-1,0])/2**.5; t2=np.array([0,0,1.]); s=.1
q=[b+s*t1,b+s*t1+s*t2,b+s*t2]; q=[x/np.linalg.norm(x) for x in q]
o.append(r'\draw[line width=.6pt] '+f(q)+';')
nm=lambda p:np.array(p)/np.linalg.norm(p)
for p,l,pos in [(A,r'$\mathbf e_1$','below left'),(B,r'$\frac{\mathbf e_1+\mathbf e_2}{\sqrt2}$','below right'),(C,r'$\frac{\mathbf e_1+\mathbf e_2+\mathbf e_3}{\sqrt3}$','above')]:
    o.append(r'\fill (%.3f,%.3f) circle (1.6pt);'%P(nm(p)))
    o.append(r'\node[%s=1pt] at (%.3f,%.3f) {%s};'%(pos,*P(nm(p)),l))
for n,l,k,pos in [((1,-1,0),'$y_1=y_2$',None,None),((0,1,-1),'$y_2=y_3$',None,None),((0,0,1),'$y_3=0$',None,None)]:
    c=circ(n); e=c[0] if P(c[0])[0]>0 else c[-1]
    if l=='$y_1=y_2$': e=c[0] if P(c[0])[1]>0 else c[-1]
    x,y=P(e); a='above' if l=='$y_1=y_2$' else 'right'
    o.append(r'\node[%s=2pt, black!70] at (%.3f,%.3f) {%s};'%(a,x,y,l))
o.append(r'\end{tikzpicture}')
print('\n'.join(o))
