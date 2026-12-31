"""End-to-end CLI, authorized HTTP form and headless-browser field rendering."""
from __future__ import annotations
import json
from html.parser import HTMLParser
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from typing import Any
from fastapi.testclient import TestClient
from playwright.sync_api import sync_playwright, Error as BrowserError
from eda.web import create_app
from eda.artifacts import atomic_json
from eda.upgrade097.qualification import multiphysics_fixture,timing_fixture

def cli(root: Path) -> dict[str,Any]:
    f=timing_fixture();f["synchronous"]=[["a","b"]];f["exceptions"]=[{"launch":"s","endpoint":"t","kind":"multicycle","cycles":3}]
    request={"domain":"digital","parameters":f,"references":[{"path":["paths",1,"setup_slack"],
             "expected":1.7,"abs_tolerance":1e-12,"rel_tolerance":0.,"source":"Analytical slow-corner slack"}]}
    path=root/"input.json";path.write_text(json.dumps(request));output=root/"result.json"
    result=subprocess.run([sys.executable,"-m","eda.upgrade097","project",str(path),str(output)],capture_output=True,text=True,timeout=60,env=dict(os.environ,OPENBLAS_NUM_THREADS="1"))
    data=json.loads(output.read_text()) if output.is_file() else {}
    return {"passed":result.returncode==0 and data.get("status")=="REFERENCE_MATCH","returncode":result.returncode,"status":data.get("status"),"request_sha256":data.get("request_sha256")}

def browser(root: Path) -> dict[str,Any]:
    app=create_app(root/"catalog.sqlite",configure_logs=False)
    payload={"domain":"multiphysics","parameters":multiphysics_fixture()}
    with TestClient(app) as client:
        response=client.post("/u097",data={"token":app.state.local_token,"project":json.dumps(payload)})
        assert response.status_code==200,response.text[:1000]
        assert "Computed multiphysics fields" in response.text
    class SceneHTML(HTMLParser):
        def __init__(self: SceneHTML) -> None:
            super().__init__();self.source=""
        def handle_starttag(self: SceneHTML,tag: str,attrs: list[tuple[str,str|None]]) -> None:
            if tag=="iframe" and dict(attrs).get("title")=="Computed multiphysics fields":
                self.source=dict(attrs).get("srcdoc") or ""
    parsed=SceneHTML();parsed.feed(response.text)
    marker='<script id="scene-data" type="application/json">'
    scenes=json.loads(parsed.source.split(marker,1)[1].split("</script>",1)[0])
    assert len(scenes)==3 and all(s["fields"] and s["geometry"]["tetrahedra"] for s in scenes)
    http={"http_status":response.status_code,"scene_count":len(scenes),"scene_names":[s["name"] for s in scenes],
          "computed_nodes":len(scenes[0]["geometry"]["vertices_m"]),"computed_tetrahedra":len(scenes[0]["geometry"]["tetrahedra"])}
    errors=[]
    if not Path("/usr/lib/chromium/chromium").is_file():
        return {"passed":True,**http,"render_status":"SKIPPED","render_reason":"Chromium runtime binary is absent; iframe payload validated, no pixels inspected"}
    with sync_playwright() as p:
        with p.chromium.launch(executable_path="/usr/bin/chromium",headless=True,
                               args=["--no-sandbox","--enable-unsafe-swiftshader","--use-gl=angle","--use-angle=swiftshader"]) as b:
            page=b.new_page(viewport={"width":1440,"height":1000})
            page.on("pageerror",lambda error:errors.append(str(error)))
            page.set_content(response.text,wait_until="load")
            frame=page.frame_locator('iframe[title="Computed multiphysics fields"]')
            frame.locator("#title").wait_for(timeout=15000)
            frame.locator(".scene").nth(1).click()
            assert frame.locator("#title").inner_text()=="Transient temperature"
            frame.locator(".scene").nth(2).click()
            assert frame.locator("#title").inner_text()=="Mechanical displacement"
            frame.locator("#wire").click()
            frame.locator("#section").check()
            frame.locator("#top").click()
            frame.locator("#canvas").press("ArrowRight")
            page.wait_for_timeout(300)
            renderer=frame.locator("#rendererstatus").inner_text()
            data={"scenes":frame.locator(".scene").count(),"nodes":frame.locator("#nodes").inner_text(),
                  "tetrahedra":frame.locator("#tets").inner_text(),"active_title":frame.locator("#title").inner_text(),
                  "section_checked":frame.locator("#section").is_checked(),"renderer":renderer,"page_errors":errors}
            page.screenshot(path=str(root/"render.png"))
    return {"passed":data["scenes"]==3 and data["section_checked"] and not errors,
            "render_status":"PASS",**http,**data}

def main() -> int:
    with tempfile.TemporaryDirectory() as d:
        root=Path(d)
        report={"cli":cli(root),"browser":browser(root)}
        report["passed"]=all(r["passed"] for r in report.values())
        atomic_json(Path("reports/upgrade097/clients.json"),report,indent=2)
    return int(not report["passed"])

if __name__=="__main__":
    raise SystemExit(main())
