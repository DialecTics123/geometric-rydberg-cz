#!/usr/bin/env python3
"""Draw the four manuscript figures in PDF vector format (NumPy + pycairo)."""
import argparse
from pathlib import Path
from math import cos, sin, pi, sqrt, atan2
import cairo
import numpy as np
from model import B, H, KAPPA, Q, T, parking, five_lobes, pulse_parameters

INK=(.09,.16,.20); GRAY=(.30,.38,.41); RULE=(.80,.84,.85); GRID=(.90,.92,.93)
BLUE=(.025,.34,.55); RED=(.66,.21,.13); GOLD=(.63,.39,.025); SHADE=(.98,.94,.83)
WHITE=(1.,1.,1.); GREEN=(.03,.40,.32)


def txt(c,x,y,s,size=9,col=INK,bold=False,align='left'):
    c.set_source_rgb(*col); c.select_font_face('DejaVu Sans',0,int(bold)); c.set_font_size(size)
    extent=c.text_extents(s); shift={'left':0,'center':.5,'right':1}[align]*extent.x_advance
    c.move_to(x-shift,y);c.show_text(s)


def line(c,points,col=INK,lw=1.,dash=()):
    c.set_source_rgb(*col); c.set_line_width(lw); c.set_dash(dash)
    c.move_to(*points[0]);
    for pt in points[1:]: c.line_to(*pt)
    c.stroke();c.set_dash([])


def dot(c,x,y,r,col,outline=False):
    c.set_source_rgb(*col); c.arc(x,y,r,0,2*pi)
    if outline:
        c.set_line_width(1.3);c.stroke()
    else: c.fill()


def arrow(c,x,y,X,Y,col,lw=1.5):
    line(c,[(x,y),(X,Y)],col,lw); ang=atan2(Y-y,X-x)
    for a in (ang-.45,ang+.45):line(c,[(X,Y),(X-6*cos(a),Y-6*sin(a))],col,lw)


def key(c,x,y,label,col=BLUE,dash=()):
    line(c,[(x,y-2.5),(x+17,y-2.5)],col,1.8,dash);txt(c,x+21,y,label,8,GRAY)


def panel(c,x,y,letter,title):
    txt(c,x,y,letter,11,INK,True);txt(c,x+21,y,title,10.4,INK,True)


class Plot:
    def __init__(self,c,box,xlim,ylim):
        self.c=c;self.x,self.y,self.w,self.h=box; self.x0,self.x1=xlim;self.y0,self.y1=ylim
    def xy(self,x,y):
        return (self.x+(x-self.x0)*self.w/(self.x1-self.x0),self.y+self.h-(y-self.y0)*self.h/(self.y1-self.y0))
    def shade(self,x0,x1,col):
        x,y=self.xy(x0,self.y1);X,Y=self.xy(x1,self.y0)
        self.c.set_source_rgb(*col);self.c.rectangle(x,y,X-x,Y-y);self.c.fill()
    def axes(self,xt,yt,xlabels=True):
        c=self.c
        for k,lab in yt:
            x,y=self.xy(self.x0,k);line(c,[(x-3,y),(x+self.w,y)],GRID,.7);txt(c,x-6,y+2.8,lab,7.5,GRAY,align='right')
        line(c,[(self.x,self.y),(self.x,self.y+self.h),(self.x+self.w,self.y+self.h)],GRAY,.7)
        for k,lab in xt:
            x,y=self.xy(k,self.y0);line(c,[(x,y),(x,y+3)],GRAY,.7)
            if xlabels:txt(c,x,y+13,lab,7.5,GRAY,align='center')
    def curve(self,x,y,col=BLUE,lw=1.6,dash=()):
        self.c.save();self.c.rectangle(self.x-.6,self.y-.6,self.w+1.2,self.h+1.2);self.c.clip()
        line(self.c,np.column_stack(self.xy(np.asarray(x),np.asarray(y))),col,lw,dash);self.c.restore()


def fig1(c):
    panel(c,8,15,'a','Blockade subspaces');panel(c,234,15,'b','Same illuminated field, different ray speeds')
    line(c,[(219,24),(219,182)],RULE,.7)
    txt(c,11,40,'Sector',8,GRAY,True);txt(c,71,40,'Resonant pair',8,GRAY,True);line(c,[(10,46),(207,46)],RULE,.8)
    for i,(lab,state,desc) in enumerate([('Dark','|00⟩','No coupled excitation'),('q = 1','|01⟩ ↔ |0r⟩','Also |10⟩ ↔ |r0⟩'),('q = √2','|11⟩ ↔ |W⟩','|W⟩ = (|r1⟩ + |1r⟩)/√2')]):
        y=65+i*44;txt(c,11,y,lab,10,(GRAY,BLUE,RED)[i],True);txt(c,71,y,state,10);txt(c,71,y+15,desc,8,GRAY)
    for i,(cx,title) in enumerate([(305,'Orthogonal'),(458,'Collinear')]):
        cy=95;r=42;txt(c,cx,38,title,9.3,INK,True,'center');sphere_grid(c,cx,cy,r)
        end=project(np.array([[1.,0,0]]),cx,cy,r)[0];arrow(c,cx,cy,*end,RED,2)
        if i==0:
            north=project(np.array([[0,0,1.]]),cx,cy,r)[0];arrow(c,cx,cy,*north,BLUE,2);txt(c,*tuple(north+[-9,-3]),'r',9,BLUE,True)
            txt(c,cx,155,'b · r = 0',10,INK,True,'center');txt(c,cx,172,'|dr/da| = q',8.7,GRAY,align='center');txt(c,*tuple(end+[-8,-5]),'b',9,RED,True)
        else:
            ray=project(np.array([[.7,0,0]]),cx,cy,r)[0];arrow(c,cx,cy,*ray,BLUE,1.8);txt(c,*tuple(ray+[-3,-8]),'r',9,BLUE,True);txt(c,*tuple(end+[2,11]),'b',9,RED,True)
            txt(c,cx,155,'b ∥ r',10,INK,True,'center');txt(c,cx,172,'|dr/da| = 0',8.7,GRAY,align='center')


def fig2(c):
    panel(c,6,14,'a','Optical area near coincident couplings');panel(c,277,14,'b','Explicit palindrome parameters')
    kmax=2*pi/3-1; x=np.linspace(1,1.1,361); k=np.linspace(1,kmax,221); pars=np.array([pulse_parameters(v) for v in k])
    p=Plot(c,(31,44,218,126),(1,1.10),(5.8,13.12));q=Plot(c,(301,44,214,126),(1,kmax),(.65,2.4))
    txt(c,28,33,'Area (rad)',8,GRAY);txt(c,297,33,'Angle or area (rad)',8,GRAY)
    p.axes([(1,'1'),(1.05,'1.05'),(1.10,'1.10')],[(2*pi,'2π'),(8,'8'),(10,'10'),(12,'12')]);q.axes([(1,'1'),(1.04,'1.04'),(1.08,'1.08')],[(.75,'0.75'),(1,'1'),(1.5,'1.5'),(2,'2'),(2.25,'2.25')]);
    # The strip is the comparison of two explicit controls only, not a
    # finite-coupling bound between both unknown optimum functions.
    area=2*pi*(1+1/k);c.set_source_rgb(*SHADE);pts=np.column_stack(p.xy(k,area));c.move_to(*pts[0]);
    for pt in pts[1:]:c.line_to(*pt)
    c.line_to(*p.xy(kmax,12));c.line_to(*p.xy(1,12));c.close_path();c.fill()
    p.curve(x,2*pi*(1+1/x),BLUE);p.curve([1,kmax],[12,12],RED)
    dot(c,*p.xy(1,2*pi),3.2,INK);dot(c,*p.xy(1,4*pi),2.9,BLUE,True);dot(c,*p.xy(1,12),2.3,RED,True)
    px,py=p.xy(1,2*pi*sqrt(3));line(c,[(px,py),(px+16,py)],GRAY,1,(2,2));txt(c,px+20,py+2.7,'2π√3  (one-sided threshold)',7.5,GRAY)
    txt(c,36,51,'4π',7.5,BLUE);txt(c,79,120,'Limiting gap ≥ 0.56637 rad',7.8,GOLD);tx,ty=p.xy(1.004,2*pi);txt(c,tx,ty+2,'A*(1)',8,INK)
    for i,col in enumerate((GREEN,BLUE,RED)):q.curve(k,pars[:,i],col,1.8,[(0,()),(1,(4,2)),(2,(1.2,2))][i][1])
    for pp in (p,q):txt(c,pp.x+pp.w/2,197,'Coupling ratio κ',8.5,GRAY,align='center')
    key(c,14,216,'Five-lobe witness',BLUE);key(c,142,216,'A = 12 family',RED)
    key(c,298,216,'θ',GREEN);key(c,368,216,'w',BLUE,(4,2));key(c,435,216,'h',RED,(1.2,2))


AZ,EL=np.deg2rad([40,21]); RIGHT=np.array([-sin(AZ),cos(AZ),0]);UP=np.array([-cos(AZ)*sin(EL),-sin(AZ)*sin(EL),cos(EL)]);EYE=np.cross(RIGHT,UP)

def project(r,x,y,radius):return np.column_stack((x+radius*(r@RIGHT),y-radius*(r@UP)))

def sphere_grid(c,x,y,r):
    theta=np.linspace(0,2*pi,121);ones=theta*0+1
    for lat in [-45,0,45]:
        a=np.deg2rad(lat);v=np.column_stack((cos(a)*np.cos(theta),cos(a)*np.sin(theta),ones*sin(a)));line(c,project(v,x,y,r),RULE if not lat else GRID,.55)
    for lon in [0,45,90,135]:
        a=np.deg2rad(lon);v=np.column_stack((cos(a)*np.sin(theta),sin(a)*np.sin(theta),np.cos(theta)));line(c,project(v,x,y,r),GRID,.55)
    dot(c,x,y,r,RULE,True)


def trace(c,r,x,y,rad,color):
    pts=project(r,x,y,rad);front=r@EYE >= 0
    cuts=np.r_[0,np.flatnonzero(front[1:]!=front[:-1])+1,len(r)]
    for visible in (False,True):
        for start,end in zip(cuts[:-1],cuts[1:]):
            if front[start]!=visible: continue
            line(c,pts[max(0,start-1):end],color,1.8 if visible else 1.15,() if visible else (3,2.3))


def star(c,xy):
    c.set_source_rgb(*GOLD)
    for j in range(10):
        a=-pi/2+j*pi/5;rho=4.8 if j%2==0 else 2.3;u=xy+[rho*cos(a),rho*sin(a)]
        if j==0:c.move_to(*u)
        else:c.line_to(*u)
    c.close_path();c.fill_preserve();c.set_source_rgb(*WHITE);c.set_line_width(.5);c.stroke()


def fig3(c):
    a,park,phi,sp,dyn,holds,lam,h=parking();five=five_lobes()
    panel(c,6,15,'a','Five lobes with one great circle');panel(c,273,15,'b','Singular parking extremal')
    txt(c,27,35,'J = 13.515902… rad',9,GRAY);txt(c,294,35,'J ≈ 13.282635 rad',9,GRAY)
    for i,(x,r) in enumerate([(68,five[:,0]),(191,five[:,1]),(338,park[:,0]),(462,park[:,1])]):
        y=110;rad=49;col=BLUE if i%2==0 else RED;sphere_grid(c,x,y,rad);trace(c,r,x,y,rad,col)
        if i>=2:
            for lo,hi in holds:
                ids=(a>=lo-1e-10)&(a<=hi+1e-10)
                if i==2:trace(c,r[ids],x,y,rad,GOLD)
                else:star(c,project(r[ids][0:1],x,y,rad)[0]);
        dot(c,*project(np.array([[0.,0,1]]),x,y,rad)[0],2.2,INK);txt(c,x,179,'Weak  q = 1' if i%2==0 else 'Strong  q = √2',9,col,True,'center')
    txt(c,68,191,'L₁ = 7.2327 rad',8,GRAY,align='center');txt(c,191,191,'L = 2π rad',8,GRAY,align='center');txt(c,397,191,'Weak rotation about the field ≈ 132° per hold',8,GRAY,align='center');line(c,[(263,43),(263,185)],RULE,.7)
    key(c,30,206,'Front',GRAY);key(c,122,206,'Rear',GRAY,(3,2.3));key(c,209,206,'Weak ray during hold',GOLD);star(c,np.array([390.,203.]));txt(c,399,206,'Strong ray parked',8,GRAY)


def fig4(c):
    a,rays,phi,s,dyn,holds,lam,h=parking();xx=a/a[-1];xt=[(0,'0'),(.25,'0.25'),(.5,'0.5'),(.75,'0.75'),(1,'1')]
    for i,(lab,ylim,yt) in enumerate([('Optical azimuth φ (rad)',(-.08,1.85),[(0,'0'),(1,'1'),(1.7,'1.7')]),('Normalized speed  |e × r|',(-.055,1.08),[(0,'0'),(.5,'0.5'),(1,'1')]),('Dynamical integral  Dq (rad)',(-4.92,.22),[(-4,'−4'),(-2,'−2'),(0,'0')]),('Support coordinate  λ',(-1.10,.10),[(-1,'−1'),(-.5,'−0.5'),(0,'0')])]):
        y=12+65*i;txt(c,5,y+6,'abcd'[i],11,INK,True);txt(c,25,y+6,lab,9.3,INK,True)
        p=Plot(c,(35,y+12,476,41),(0,1),ylim)
        for lo,hi in holds:p.shade(lo/a[-1],hi/a[-1],SHADE)
        p.axes(xt,yt,i==3)
        if i==0:p.curve(xx,phi,INK)
        if i in (1,2):
            val=s if i==1 else dyn
            p.curve(xx,val[:,0],BLUE);p.curve(xx,val[:,1],RED,1.45,(5,2.6));key(c,321,y+5,'q = 1',BLUE);key(c,405,y+5,'q = √2',RED,(5,2.6))
        if i==3:
            for lo,hi in holds:p.curve((lo+h)/a[-1],lam,GOLD,1.8)
    txt(c,272,291,'Normalized cumulative optical area  a/A',9,GRAY,align='center')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,default=Path.cwd());args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    for fn,stem,height in [(fig1,'fig1_model_and_decoupling',182),(fig2,'fig2_coalescence_separation',222),(fig3,'fig3_dual_bloch_comparison',213),(fig4,'fig4_parking_mechanism',295)]:
        path=args.out/(stem+'.pdf');surf=cairo.PDFSurface(str(path),528,height);surf.set_metadata(cairo.PDF_METADATA_CREATE_DATE,'2020-01-01T00:00:00Z');ctx=cairo.Context(surf);ctx.paint_with_alpha(0);fn(ctx);surf.finish();print(path.name)
