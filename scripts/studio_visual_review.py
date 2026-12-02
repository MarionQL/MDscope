#!/usr/bin/env python3
"""Capture actual Studio desktop/narrow layouts using a transient review browser."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import time
import urllib.request


def main():
    from playwright.sync_api import sync_playwright
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    app = Path(__file__).resolve().parents[1] / "src/mdscope/studio/app.py"
    with (args.output / "server.log").open("w") as log:
        process = subprocess.Popen([sys.executable, "-m", "streamlit", "run", str(app),
                                    "--server.headless=true", "--server.port=8524",
                                    "--browser.gatherUsageStats=false"], stdout=log, stderr=subprocess.STDOUT)
        try:
            for _ in range(100):
                try:
                    urllib.request.urlopen("http://127.0.0.1:8524/_stcore/health", timeout=1).close()
                    break
                except OSError:
                    if process.poll() is not None:
                        raise RuntimeError("Studio server exited before visual review")
                    time.sleep(.2)
            with sync_playwright() as playwright:
                browser = playwright.chromium.launch(headless=True)
                page = browser.new_page(viewport={"width": 1440, "height": 1000})
                page.goto("http://127.0.0.1:8524")
                page.get_by_role("tab", name="4 · Figures").wait_for(timeout=30000)
                page.get_by_role("tab", name="4 · Figures").click()
                page.get_by_text("Scientific compositions use saved numerical products.", exact=False).wait_for()
                page.screenshot(path=str(args.output / "desktop.png"), full_page=True)
                subject = page.get_by_text("Rmsd", exact=True)
                subject.click()
                choice = page.get_by_role("checkbox", name="rmsd · temporal", exact=True)
                choice.press("Space")
                page.get_by_text("Selected 1 compositions and 0 statistical tables.", exact=False).wait_for()
                if not choice.is_checked():
                    raise ValueError("Studio composition selection did not persist")
                subject.scroll_into_view_if_needed()
                page.screenshot(path=str(args.output / "desktop-compositions.png"))
                page.get_by_text("Statistical tables", exact=True).scroll_into_view_if_needed()
                page.screenshot(path=str(args.output / "desktop-publication.png"))
                page.set_viewport_size({"width": 390, "height": 844})
                subject.scroll_into_view_if_needed()
                page.screenshot(path=str(args.output / "narrow.png"))
                page.get_by_text("Statistical tables", exact=True).scroll_into_view_if_needed()
                page.screenshot(path=str(args.output / "narrow-publication.png"))
                geometry = page.evaluate("({viewport:innerWidth,width:document.documentElement.scrollWidth})")
                if geometry["width"] > geometry["viewport"]:
                    raise ValueError(f"Studio document overflows narrow viewport: {geometry}")
                (args.output / "layout.json").write_text(json.dumps(geometry, indent=2))
                browser.close()
        finally:
            process.terminate()
            process.wait(timeout=10)


if __name__ == "__main__":
    main()
