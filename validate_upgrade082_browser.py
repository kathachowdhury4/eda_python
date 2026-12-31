"""Actual Chromium validation of websocket-free live HTTP runtime UI."""
from pathlib import Path
import os,sys,time,tempfile,subprocess,json,copy,urllib.request,socket
from playwright.sync_api import sync_playwright
from eda.upgrade081.electrothermal import DEFAULT
root=Path(sys.argv[1]);root.mkdir(exist_ok=True)
with tempfile.TemporaryDirectory() as d:
    env={**os.environ,"EDA_API_TOKEN":"local-browser-validation-token","EDA_RUNTIME_ROOT":d+"/runs","OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"}
    with socket.socket() as s:s.bind(("127.0.0.1",0));port=s.getsockname()[1]
    server=subprocess.Popen([sys.executable,"-c",f'from eda.web import create_app; import uvicorn; uvicorn.run(create_app({(d+"/db.sqlite")!r}),host="127.0.0.1",port={port},log_level="error")'],env=env,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
    try:
        url=f"http://127.0.0.1:{port}"
        for attempt in range(100):
            try:
                with urllib.request.urlopen(url+"/runtime-3d",timeout=.5) as r:assert r.status==200
                break
            except Exception:time.sleep(.1)
        else:raise RuntimeError("Server startup timeout")
        with sync_playwright() as p:
            browser=p.chromium.launch(executable_path=os.environ.get("EDA_CHROMIUM","/usr/bin/chromium"),args=["--no-sandbox","--use-gl=angle","--use-angle=swiftshader","--enable-unsafe-swiftshader"])
            page=browser.new_page(viewport={"width":1280,"height":880});errors=[];page.on("pageerror",lambda e:errors.append(str(e)))
            page.goto(url+"/runtime-3d");assert page.locator("h2").count()==5
            conf=copy.deepcopy(DEFAULT);conf.update(shape=[24,24,20],frame_count=24,duration_s=.3)
            req=page.request.post(url+"/api/runtime-3d",data={"engine":"electrothermal","parameters":conf},headers={"X-EDA-Token":env["EDA_API_TOKEN"]})
            assert req.status==201;ident=req.json()["id"];base=url+"/api/runtime-3d/"+ident
            paused=page.request.post(base+"/control",data={"action":"pause"},headers={"X-EDA-Token":env["EDA_API_TOKEN"]});assert paused.status==200
            page.goto(url+"/runtime-3d/"+ident);page.wait_for_function("document.querySelector('#state').textContent.includes('paused')");page.locator("#resume").click()
            page.wait_for_function("document.querySelector('#field').options.length>0",timeout=30000)
            page.wait_for_function("document.querySelector('#state').textContent.includes('completed')",timeout=60000)
            page.locator("#follow").uncheck();page.locator("#frame").fill("1");page.wait_for_timeout(500)
            before=page.locator("#canvas").evaluate("(c)=>c.toDataURL()")
            page.locator("#field").select_option("potential_V");page.wait_for_timeout(100)
            assert page.locator("#canvas").evaluate("(c)=>c.toDataURL()")!=before
            page.locator("#axis").select_option("2");page.locator("#slice").fill("30");page.wait_for_timeout(100)
            a=page.locator("#canvas").evaluate("(c)=>c.toDataURL()");box=page.locator("#canvas").bounding_box()
            page.mouse.move(box["x"]+box["width"]*.5,box["y"]+box["height"]*.5);page.mouse.down();page.mouse.move(box["x"]+box["width"]*.5+120,box["y"]+box["height"]*.5+50,steps=8);page.mouse.up()
            assert page.locator("#canvas").evaluate("(c)=>c.toDataURL()")!=a
            page.screenshot(path=str(root/"runtime_browser.png"))
            status=page.request.get(base).json();assert status["frames"]==25
            assert page.request.get(base+"/full/1").status==200
            page.goto(url+"/volume-3d/"+ident)
            page.wait_for_function("document.querySelector('#info').textContent.includes('Range')",timeout=30000)
            assert page.locator("#canvas").evaluate("(c)=>Boolean(c.getContext('webgl2'))")
            page.locator("#mode").select_option("iso")
            page.wait_for_function("document.querySelector('#info').textContent.includes('triangles')",timeout=30000)
            assert int(page.locator("#info").inner_text().split("|")[1].split()[0])>0
            page.screenshot(path=str(root/"isosurface_browser.png"))
            page.locator("#mode").select_option("volume");page.wait_for_timeout(300)
            page.screenshot(path=str(root/"volume_browser.png"))
            assert not errors,errors
            browser.close()
            result={"checks":["five solver templates","live start","pause and UI resume","25 streamed frames","field selection","slice","camera orbit","full resolution export","WebGL2 volume raycast","nonempty isosurface","no page errors"],"status":"pass","page_errors":errors}
            (root/"browser_qa.json").write_text(json.dumps(result,indent=2));print(json.dumps(result))
    finally:server.terminate();server.wait(timeout=10)
