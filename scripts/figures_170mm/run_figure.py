import sys,runpy,os
import numpy as np
import matplotlib as mpl; mpl.use("Agg")
import matplotlib.pyplot as plt, matplotlib.figure as mf
SY=float(sys.argv[2]); mod=sys.argv[1]; ASIS=len(sys.argv)>3 and sys.argv[3]=='asis'
_f=plt.figure
def fig(*a,figsize=None,**k):
    return _f(*a,figsize=(figsize[0]*170/180,figsize[1]*SY) if figsize else None,**k)
if not ASIS: plt.figure=fig
_s=mf.Figure.savefig
def sv(self,p,*aa,**k):
    for t in self.findobj(mpl.text.Text):
        if t.get_fontsize()<7: t.set_fontsize(7)
    for a in self.findobj():
        if isinstance(a,(mpl.lines.Line2D,mpl.patches.Patch)) and a.get_linewidth()>0:
            a.set_linewidth(min(1.0,max(0.25,a.get_linewidth())))
            if isinstance(a,mpl.lines.Line2D): a.set_markeredgewidth(min(1.0,max(0.25,a.get_markeredgewidth())))
        elif isinstance(a,mpl.collections.Collection):
            a.set_linewidth([0 if w==0 else min(1.0,max(0.25,w)) for w in np.atleast_1d(a.get_linewidth())])
    if str(p).endswith('.pdf'):
        self.canvas.draw(); r=self.canvas.get_renderer(); hid=set()
        for ax in self.axes:
            for axis in (ax.xaxis,ax.yaxis):
                dr=set() if (not ax.axison or not axis.get_visible()) else {id(q) for tk in axis._update_ticks() for q in (tk.label1,tk.label2) if q.get_visible()}
                for tk in axis.get_major_ticks()+axis.get_minor_ticks():
                    for q in (tk.label1,tk.label2):
                        if id(q) not in dr: hid.add(id(q))
        T=[(q,q.get_window_extent(r)) for q in self.findobj(mpl.text.Text) if q.get_visible() and q.get_text().strip() and id(q) not in hid]
        W=self.bbox
        print('SIZE',os.path.basename(str(p)),np.round(self.get_size_inches()*25.4,1),'minpt',min(q.get_fontsize() for q,_ in T))
        print('OUT',[q.get_text() for q,b in T if b.x0<W.x0 or b.x1>W.x1 or b.y0<W.y0 or b.y1>W.y1])
        k_=1.0
        print('COLL',[(a.get_text(),b.get_text()) for i,(a,x) in enumerate(T) for b,y in T[i+1:] if min(x.x1,y.x1)-max(x.x0,y.x0)>k_ and min(x.y1,y.y1)-max(x.y0,y.y0)>k_ and not (a.get_rotation()%90 or b.get_rotation()%90)])
    return _s(self,p,*aa,**k)
if not ASIS: mf.Figure.savefig=sv
runpy.run_path(os.path.join(os.path.dirname(os.path.realpath(__file__)),mod+".py"),run_name="__main__")
