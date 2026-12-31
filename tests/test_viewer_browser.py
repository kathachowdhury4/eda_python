"""Optional Chromium acceptance check for the offline 3D viewer.
Run directly (not in portable unittest suite; Chromium/Playwright are optional).
"""
from pathlib import Path
import json
from playwright.sync_api import sync_playwright
def main():
    root=Path(__file__).resolve().parents[1]
    src=root/"examples"/"EDA_Interactive_3D_Explorer_v5.html"
    errors=[];checks=[]
    with sync_playwright() as p:
        browser=p.chromium.launch(executable_path="/usr/bin/chromium",args=["--no-sandbox"])
        page=browser.new_page(viewport={"width":1440,"height":960},device_scale_factor=1)
        page.on("pageerror",lambda e:errors.append(str(e)))
        page.goto(src.as_uri());page.wait_for_function("document.querySelector('#overlay').textContent.includes('SURFACE')")
        checks.append("computed thermal scene displayed")
        a=page.locator("#canvas").evaluate("(c)=>c.toDataURL()")
        box=page.locator("#canvas").bounding_box();page.mouse.move(box["x"]+box["width"]*.5,box["y"]+box["height"]*.5);page.mouse.down();page.mouse.move(box["x"]+box["width"]*.5+90,box["y"]+box["height"]*.5+35,steps=12);page.mouse.up();page.wait_for_timeout(100)
        assert page.locator("#canvas").evaluate("(c)=>c.toDataURL()")!=a;checks.append("orbit drag changes actual rendering")
        page.locator("#cut").click();page.wait_for_function("document.querySelector('#overlay').textContent.includes('SECTION')");assert "0 triangles" not in page.locator("#overlay").inner_text();checks.append("tetrahedral cross-section rendered")
        page.locator("#axis").select_option("2");page.wait_for_timeout(100);assert "Z =" in page.locator("#overlay").inner_text();checks.append("section plane control")
        page.locator("#cut").click();page.locator("#orbit").click();page.wait_for_timeout(100)
        # Check each solved scene, including geometry-only and blocked preview case.
        scenes=page.locator("#scenes button")
        assert scenes.count()==25
        for i in range(25):
            scenes.nth(i).click();page.wait_for_timeout(75);assert page.locator("#nodes").inner_text()!="0"
            if i==24:assert page.locator("#badge").inner_text()=="PREVIEW ONLY" and page.locator("#legend").evaluate("(n)=>getComputedStyle(n).display")=="none"
        checks.append("all twenty-five scenes selectable; stub has no field or solver claim")
        scenes.nth(0).click();page.locator("#exaggeration").fill("1.75");page.wait_for_timeout(150)
        # Keep screenshot private in scratch for visual inspection; no fabricated content.
        page.screenshot(path=str(root/"examples"/"viewer_desktop_qa.png"))
        page.set_viewport_size({"width":390,"height":844});page.wait_for_timeout(150)
        assert page.evaluate("document.documentElement.scrollWidth <= window.innerWidth + 2");checks.append("mobile layout fits viewport")
        page.locator("#zoom").fill("1.5");page.wait_for_timeout(100);assert not errors;checks.append("no uncaught browser errors")
        browser.close()
    result={"passed":len(checks),"failed":0,"checks":checks,"page_errors":errors,"scope":"local offline browser UI checks; not foundry signoff"}
    (root/"reports"/"viewer_browser_test.json").write_text(json.dumps(result,indent=2));print(json.dumps(result))
if __name__=="__main__":main()
