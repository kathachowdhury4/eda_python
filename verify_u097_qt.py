"""Optional Slicer QtWebEngine rendering acceptance for the actual U097 viewer."""
from __future__ import annotations
import json
from pathlib import Path
import qt
import slicer
root=Path.cwd()
output=root/"reports/upgrade097/qt_browser.json"
view=slicer.qSlicerWebWidget()
view.size=qt.QSize(1440,1000);view.show();view.webView().resize(1440,1000)
script=r"""
(function(){
 const rows=[],check=(name,fn)=>{try{rows.push({name,passed:!!fn()});}catch(e){rows.push({name,passed:false,error:String(e)})}};
 const id=x=>document.getElementById(x),c=id("canvas"),btns=id("scenes").querySelectorAll("button");
 const png=()=>c.toDataURL();
 check("three computed scenes",()=>btns.length===3&&id("badge").textContent==="COMPUTED REFERENCE");
 check("electrical field rendered",()=>{draw();return c.width>10&&c.height>10&&png().length>1000&&id("title").textContent==="Electrical potential"});
 check("temperature field selection",()=>{btns[1].click();draw();return id("title").textContent==="Transient temperature"&&id("legendname").textContent==="K"&&id("field").selectedOptions[0].textContent.includes("Temperature")});
 check("mechanical field selection",()=>{btns[2].click();draw();return id("title").textContent==="Mechanical displacement"&&id("legendname").textContent==="m"&&id("field").selectedOptions[0].textContent.includes("Displacement")});
 check("cut plane changes rendered pixels",()=>{let a=png();id("cut").click();draw();return id("overlay").textContent.includes("SECTION")&&png()!==a});
 check("mesh toggle changes rendered pixels",()=>{id("cut").click();draw();let a=png();id("wire").click();draw();return png()!==a});
 check("keyboard camera rotation",()=>{let a=png();c.dispatchEvent(new KeyboardEvent("keydown",{key:"ArrowRight",bubbles:true}));draw();return png()!==a});
 check("computed mesh",()=>Number(id("nodes").textContent.replace(/,/g,""))===64&&Number(id("tets").textContent.replace(/,/g,""))===162);
 return JSON.stringify({passed:rows.filter(x=>x.passed).length,failed:rows.filter(x=>!x.passed).length,checks:rows,renderer:id("rendererstatus").textContent,user_agent:navigator.userAgent,scope:"Native QtWebEngine embedded Chromium actual canvas pixels; software rendering not GPU qualification"});
})()
"""
def result(js: str,value: str) -> None:
    try:
        data=json.loads(value);output.write_text(json.dumps(data,indent=2));slicer.app.exit(int(data["failed"]>0))
    except Exception as exc:
        print("U097 Qt validation result error",str(exc),flush=True);slicer.app.exit(2)
view.connect("evalResult(QString,QString)",result)
view.url=qt.QUrl.fromLocalFile(str(root/"reports/upgrade097/qt_viewer.html"))
qt.QTimer.singleShot(5000,lambda:view.evalJS(script))
qt.QTimer.singleShot(60000,lambda:slicer.app.exit(4))
