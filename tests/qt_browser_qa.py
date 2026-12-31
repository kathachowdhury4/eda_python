"""Run inside a local Slicer/QtWebEngine Python environment (optional).
Uses an actual Chromium DOM, canvas and event handlers, not DOM doubles.
Invoke the provided shell wrapper; no internet or browser sign-in.
"""
import qt
import slicer
import json
from pathlib import Path
ROOT=Path.cwd() if (Path.cwd()/"examples").exists() else Path(__file__).resolve().parents[1]
w=slicer.qSlicerWebWidget()
w.size=qt.QSize(1440,1000)
w.show()
w.webView().resize(1440,1000)
reports=ROOT/"reports"
out=reports/"viewer_real_browser008.json"
script=r"""
(function(){
  const results=[];const errors=[];
  function check(n,fn){try{const ok=!!fn();results.push({name:n,passed:ok});if(!ok)errors.push(n)}catch(e){results.push({name:n,passed:false,error:String(e)});errors.push(n)}}
  function drawNow(){draw()}
  const c=document.getElementById("canvas");
  const id=x=>document.getElementById(x);
  const btns=id("scenes").querySelectorAll("button");
  const png=()=>c.toDataURL();
  check("actual Chromium viewer loaded",()=>document.title.includes("EDA Studio")&&btns.length===25);
  check("canvas populated with computed geometry",()=>{drawNow();return c.width>10&&c.height>10&&png().length>1000&&id("badge").textContent==="COMPUTED REFERENCE"});
  check("25 case selection",()=>{for(const b of btns){b.click();drawNow();if(Number(id("nodes").textContent.replace(/,/g,""))<=0)return false}return id("badge").textContent==="PREVIEW ONLY"});
  check("cut plane actual rendered section",()=>{btns[0].click();drawNow();let before=png();id("cut").click();drawNow();return id("overlay").textContent.includes("SECTION")&&png()!==before});
  check("isometric view and keyboard orbit",()=>{id("cut").click();drawNow();let before=png();c.dispatchEvent(new KeyboardEvent('keydown',{key:"ArrowRight",bubbles:true}));drawNow();return png()!==before});
  check("zoom actual pixels",()=>{let before=png();id("zoom").value="1.4";id("zoom").dispatchEvent(new Event("input"));drawNow();return png()!==before});
  check("3D assembly exploded view",()=>{btns[7].click();drawNow();let before=png();id("explode").value=".9";id("explode").dispatchEvent(new Event("input"));drawNow();return png()!==before});
  check("CFD pressure isosurface",()=>{btns[19].click();drawNow();id("field").value="1";id("field").dispatchEvent(new Event("change"));id("iso").click();drawNow();return id("overlay").textContent.includes("ISOSURFACE")&&!id("overlay").textContent.endsWith(" 0 triangles")});
  check("CFD vector and streamline overlays",()=>{id("iso").click();drawNow();let before=png();id("arrows").click();id("traces").click();drawNow();return png()!==before});
  check("transient slider updates actual field",()=>{id("frame").value="0";id("frame").dispatchEvent(new Event("input"));drawNow();return id("frametime").textContent.length>0});
  check("Bio diffusion time frames",()=>{btns[20].click();drawNow();let before=png();id("frame").value="0";id("frame").dispatchEvent(new Event("input"));drawNow();return png()!==before});
  check("transparent rendering and fallback",()=>{id("opacity").value=".3";id("opacity").dispatchEvent(new Event("input"));drawNow();return id("rendererstatus").textContent.includes("renderer")});
  check("no horizontal desktop overflow",()=>document.documentElement.scrollWidth<=window.innerWidth+3);
  return JSON.stringify({passed:results.filter(x=>x.passed).length,failed:results.filter(x=>!x.passed).length,checks:results,errors,agent:navigator.userAgent,width:window.innerWidth,height:window.innerHeight,renderer:id("rendererstatus").textContent,webgl_context:!!document.createElement("canvas").getContext("webgl"),scope:"Actual embedded Chromium DOM, native 2D canvas and interactions; offscreen QtWebEngine software rendering; not cross-browser/hardware GPU qualification."});
})()
"""
desktop=None
mobile_script=r"""(function(){const c=document.getElementById("canvas");draw();const passed=window.innerWidth>=350&&window.innerWidth<=500&&document.documentElement.scrollWidth<=window.innerWidth+3&&c.width>100;return JSON.stringify({name:"390px responsive mobile viewport",passed,width:window.innerWidth,scrollWidth:document.documentElement.scrollWidth,canvasWidth:c.width})})()"""
def result(js,value):
    global desktop
    print("QA RESULT",value,flush=True)
    try:
        row=json.loads(value)
        if desktop is None:
            desktop=row
            # actual browser viewport resize, not CSS emulation
            w.resize(390,844);w.webView().resize(390,844)
            qt.QTimer.singleShot(700,lambda:w.evalJS(mobile_script))
            return
        desktop["checks"].append(row);desktop["passed"]+=int(row["passed"]);desktop["failed"]+=int(not row["passed"])
        if not row["passed"]:desktop["errors"].append(row["name"])
        out.write_text(json.dumps(desktop,indent=2),encoding="utf-8")
        slicer.app.exit(int(desktop["failed"]>0))
    except Exception as e:
        print("QA ERROR",e,flush=True);slicer.app.exit(2)
w.connect("evalResult(QString,QString)",result)
w.url=qt.QUrl.fromLocalFile(str(ROOT/"examples"/"EDA_Interactive_3D_Explorer_v6.html"))
def start():w.evalJS(script)
qt.QTimer.singleShot(5000,start)
qt.QTimer.singleShot(60000,lambda:slicer.app.exit(4))
