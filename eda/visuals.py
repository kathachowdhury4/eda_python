"""Python-rendered scientific figures and mesh export. No browser-side solver or script."""
from typing import Any as _EDAAny
import io,math,struct,threading
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import PolyCollection
from matplotlib.colors import Normalize
from matplotlib import colormaps
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from .spec import require
LOCK=threading.RLock()
def render(out: '_EDAAny',elevation: 'int'=24,azimuth: 'int'=-53) -> '_EDAAny':
    require(-90<=elevation<=90 and -180<=azimuth<=180,"Camera bounds")
    with LOCK:
        fig=Figure(figsize=(8,5.4),dpi=130,facecolor="#101c2c");fig.set_layout_engine("constrained")
        if out.get("geometry"):
            g=out["geometry"];v=np.array(g["vertices_m"])*1000;faces=np.array(g["surface_triangles"],dtype=int)
            ax=fig.add_subplot(111,projection="3d",facecolor="#101c2c")
            f=out.get("field")
            if f:
                z=np.asarray(f["nodal_values"]);norm=Normalize(vmin=float(z.min()),vmax=float(z.max()) if z.max()>z.min() else float(z.min()+1));cmap=colormaps["turbo"];colors=cmap(norm(z[faces].mean(axis=1)))
                from matplotlib.cm import ScalarMappable
                cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),ax=ax,shrink=.65,pad=.1,label=f"{f['name']} ({f['unit']})");cb.ax.tick_params(colors="#b7c6d6");cb.ax.yaxis.label.set_color("#b7c6d6")
            else:colors="#4dc5bb"
            poly=Poly3DCollection(v[faces],facecolors=colors,edgecolors="#102d3b",linewidths=.22,alpha=.94);ax.add_collection3d(poly)
            lo=v.min(axis=0);hi=v.max(axis=0);size=np.maximum(hi-lo,.000001);ax.set_xlim(lo[0],hi[0]);ax.set_ylim(lo[1],hi[1]);ax.set_zlim(lo[2],hi[2]);ax.set_box_aspect(size)
            ax.set_xlabel("X (mm)",color="#b7c6d6");ax.set_ylabel("Y (mm)",color="#b7c6d6");ax.set_zticks(np.linspace(lo[2],hi[2],3));ax.set_zlabel("Z (mm)",color="#b7c6d6",labelpad=4);ax.tick_params(colors="#b7c6d6",labelsize=8)
            for axis in (ax.xaxis,ax.yaxis,ax.zaxis):axis.set_pane_color((.08,.13,.19,1))
            ax.view_init(elev=elevation,azim=azimuth);ax.set_title("3D field surface" if f else "3D geometry",color="#e4edf6",loc="left",fontsize=13)
        elif "path" in out and "grid" in out:
            ax=fig.add_subplot(111,facecolor="#101c2c");rows,cols=out["grid"];g=np.zeros((rows,cols))
            for r,c in out["blocked"]:g[r,c]=1
            from matplotlib.colors import ListedColormap
            ax.imshow(g,cmap=ListedColormap(["#1b2d42","#738195"]),origin="lower",vmin=0,vmax=1)
            p=np.asarray(out["path"]);ax.plot(p[:,1],p[:,0],color="#4fd1c5",lw=3);ax.scatter([p[0,1],p[-1,1]],[p[0,0],p[-1,0]],c=["#51e2ad","#ffc870"],s=65,zorder=5)
            ax.set_xlabel("Column",color="#b7c6d6");ax.set_ylabel("Row",color="#b7c6d6");ax.set_title("Computed route",color="#e4edf6",loc="left")
        elif out.get("waveforms"):
            ax=fig.add_subplot(111,facecolor="#101c2c"); traces=out["waveforms"]
            last=max((t for trace in traces.values() for t,_ in trace),default=0)+1
            for i,(name,trace) in enumerate(traces.items()):
                times=[0]+[p[0] for p in trace]+[last];states=["X"]+[p[1] for p in trace]+[trace[-1][1] if trace else "X"]
                ys=[2*i+{"0":0.,"1":1.,"X":.5,"Z":.5}[v] for v in states];ax.step(times,ys,where="post",label=name)
                for t,y,state in zip(times[:-1],ys[:-1],states[:-1]):
                    if state in ("X","Z"):ax.text(t,y,state,color="#ffc870",fontsize=8)
            ax.set_yticks([2*i+.5 for i in range(len(traces))],list(traces));ax.set_xlabel("Time ticks");ax.set_title("Digital transport-delay waveforms",loc="left",color="#e4edf6");ax.grid(color="#2b3c50",alpha=.65)
        elif out.get("series"):
            ax=fig.add_subplot(111,facecolor="#101c2c");series=out["series"];names=list(series)
            if names==["actual","predicted"]:x=np.asarray(series["actual"]);ax.scatter(x,series["predicted"],color="#4fd1c5");ax.set_xlabel("Reference");ax.set_ylabel("Prediction")
            elif len(names)>=2:
                x=np.asarray(series[names[0]])
                for k in names[1:]:
                    y=np.asarray(series[k])
                    if y.ndim==x.ndim==1 and len(x)==len(y):ax.plot(x,y,label=k)
                if ax.lines:ax.legend(facecolor="#203347",labelcolor="#d5e2ef",edgecolor="#335068")
                ax.set_xlabel(names[0])
            ax.set_title("Simulation response",loc="left",color="#e4edf6");ax.grid(color="#2b3c50",alpha=.65)
        else:
            ax=fig.add_subplot(111,facecolor="#101c2c");ax.axis("off")
            values=list(out["metrics"].items())[:10]
            ax.text(.03,.95,"Computed metrics",transform=ax.transAxes,color="#e4edf6",fontsize=16,va="top",weight="bold")
            for i,(k,v) in enumerate(values):
                s=f"{v:.6g}" if type(v) in (int,float) else str(v)
                ax.text(.04,.84-i*.07,k,color="#a9bacb",transform=ax.transAxes,fontsize=10);ax.text(.55,.84-i*.07,s[:45],color="#4fd1c5",transform=ax.transAxes,fontsize=10)
        if not out.get("geometry"):
            ax.tick_params(colors="#b7c6d6")
            for s in ax.spines.values():s.set_color("#33485e")
            ax.xaxis.label.set_color("#b7c6d6");ax.yaxis.label.set_color("#b7c6d6")
        buf=io.BytesIO();FigureCanvasAgg(fig).print_png(buf);return buf.getvalue()
def stl(out: '_EDAAny') -> '_EDAAny':
    require(out.get("geometry"),"No surface geometry")
    g=out["geometry"];v=np.asarray(g["vertices_m"])*1000;faces=np.asarray(g["surface_triangles"],int)
    b=io.BytesIO();b.write(b"EDA Studio surface mesh; millimetre units".ljust(80,b" "));b.write(struct.pack("<I",len(faces)))
    for face in faces:
        a,c,d=v[face];n=np.cross(c-a,d-a);length=np.linalg.norm(n);require(length>0,"Degenerate surface triangle");n/=length;b.write(struct.pack("<12fH",*n,*a,*c,*d,0))
    return b.getvalue()
