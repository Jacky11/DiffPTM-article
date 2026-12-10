import time, sys
from playwright.sync_api import sync_playwright
O = sys.argv[1] if len(sys.argv) > 1 else "."

def idle(p, t=900):
    p.wait_for_function("() => !document.documentElement.classList.contains('shiny-busy')", timeout=t * 1000)
    time.sleep(1.5)

with sync_playwright() as pw:
    b = pw.chromium.launch()
    p = b.new_page(viewport={"width": 1440, "height": 960}, device_scale_factor=2, accept_downloads=True)
    errs = []; p.on("pageerror", lambda e: errs.append(str(e)))
    for _ in range(90):
        try:
            p.goto("http://127.0.0.1:3941"); break
        except Exception:
            time.sleep(2)
    time.sleep(4)
    p.click("#import-example"); p.wait_for_selector(".alert-success", timeout=300000); idle(p)
    p.screenshot(path=f"{O}/S1_import.png", full_page=True)
    p.click("text=2. Design"); time.sleep(3); idle(p)
    p.screenshot(path=f"{O}/S2_design_before.png", full_page=True)
    p.click("#design-apply"); time.sleep(2); idle(p)
    print("design:", p.inner_text("#design-status")[:300])
    p.screenshot(path=f"{O}/S2_design.png", full_page=True)
    p.click("text=3. Processing"); time.sleep(2)
    p.click("#process-run"); p.wait_for_selector("#process-pearson img", timeout=600000); idle(p); time.sleep(6)
    p.screenshot(path=f"{O}/S3_processing.png", full_page=True)
    p.click("text=4. Statistics"); time.sleep(2); idle(p)
    for m in ["limma", "msqrob2ptm", "msstatsptm"]:
        c = p.query_selector(f'#stats-methods input[value="{m}"]')
        if c and not c.is_checked():
            c.check()
    time.sleep(1)
    p.click("#stats-run"); time.sleep(5); idle(p, 1800); time.sleep(3)
    print("status:", p.inner_text("#stats-status")[:400])
    p.screenshot(path=f"{O}/S4_statistics.png", full_page=True)
    p.click("text=5. Results"); time.sleep(4); idle(p)
    try:
        p.evaluate("() => { const s = document.querySelector('#results-analysis'); if (s && s.selectize) s.selectize.setValue('ptm_DPU'); }")
    except Exception as e:
        print("analysis select:", e)
    time.sleep(6); idle(p); time.sleep(4)
    p.screenshot(path=f"{O}/S5_results.png", full_page=True)
    p.click("text=6. Download"); time.sleep(3); idle(p)
    p.screenshot(path=f"{O}/S6_download.png", full_page=True)
    with p.expect_download(timeout=300000) as d:
        p.click("#download-xlsx")
    d.value.save_as(f"{O}/app_results.xlsx")
    print("JS errors:", errs or "none")
    b.close()
