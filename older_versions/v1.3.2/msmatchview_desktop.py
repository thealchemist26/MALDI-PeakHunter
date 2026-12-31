"""What the downloadable app needs: file locations, the update message and a self-test."""
import os
import re
import sys
import threading
import tkinter as tk
import traceback
import webbrowser
from pathlib import Path
from tkinter import messagebox, ttk

REPOSITORY = "thealchemist26/MSMatchView"
LATEST_URL = f"https://api.github.com/repos/{REPOSITORY}/releases/latest"
DOWNLOAD_PAGE = f"https://github.com/{REPOSITORY}/releases/latest"
HELP_PAGE = f"https://github.com/{REPOSITORY}#readme"
PACKAGED = getattr(sys, "frozen", False)  # True in the downloaded app, False when run with Python
FOLDER = Path(__file__).resolve().parent


def library_path():
    """The downloaded app keeps the library in the user's own folder, so that an update or uninstall never removes it.

    Run with Python, the library stays in the folder that the software is started from.
    """
    if not PACKAGED:
        return Path("my_ms_library.db")
    base = os.environ.get("APPDATA") if sys.platform == "win32" else None
    folder = Path(base) / "MSMatchView" if base else Path.home() / ".msmatchview"
    folder.mkdir(parents=True, exist_ok=True)
    return folder / "my_ms_library.db"


def version_number(text):
    """'v1.10.2' gives (1, 10, 2), so that 1.10 counts as newer than 1.9."""
    match = re.fullmatch(r"v?(\d+(?:\.\d+)*)", text.strip())
    if not match:
        raise ValueError(f"not a version: {text!r}")
    numbers = [int(part) for part in match[1].split(".")]
    while numbers and not numbers[-1]:
        numbers.pop()
    return tuple(numbers)


def newer_version(session, current):
    """Return the latest released version if it is newer than this one. Without a connection, return None."""
    try:
        response = session.get(LATEST_URL, timeout=10)
        response.raise_for_status()
        latest = response.json()["tag_name"]
        return latest if version_number(latest) > version_number(current) else None
    except Exception:
        return None  # An update message is never worth an error


def check_for_update(app, current):
    """Look for a newer version in the background, and show a link to it at the top of the window."""
    def show(latest):
        bar = tk.Frame(app.root, bg="#fff4ce")
        tk.Label(bar, text=f"MSMatchView {latest} is available. You have v{current}.", bg="#fff4ce", fg="black").pack(
            side="left", padx=8, pady=4)
        ttk.Button(bar, text="Download", command=lambda: webbrowser.open(DOWNLOAD_PAGE)).pack(side="left")
        ttk.Button(bar, text="Later", command=bar.destroy).pack(side="left", padx=4)
        bar.pack(side="top", fill="x", before=app.pan_left)
        app.update_bar = bar

    def look():
        latest = newer_version(app.session, current)
        if latest:
            app.safe_gui_call(show, latest)

    threading.Thread(target=look, daemon=True).start()


def show_errors(root):
    """The downloaded app has no terminal, so show unexpected errors in a window that can be copied from."""
    def report(kind, error, trace):
        details = "".join(traceback.format_exception(kind, error, trace))
        print(details)
        messagebox.showerror("Unexpected error", (
            f"Something went wrong. To report it, press Ctrl+C now and paste the text into an issue at "
            f"https://github.com/{REPOSITORY}/issues\n\n{details[-1500:]}"))
    root.report_callback_exception = report


def self_test(start, folder):
    """Work through the README's example in the real window. Used to check each download before it is published.

    Writes result.txt, and screenshot.png if the screen can be read. Returns 0 if all went well.
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "library.db").unlink(missing_ok=True)
    log, failed = [], [True]
    root = tk.Tk()

    def fail(*args):
        log.append("FAILED\n" + "".join(traceback.format_exception(*args)))
        root.quit()

    root.report_callback_exception = fail
    messagebox.showerror = lambda title, text="", **options: log.append(f"error window: {title}: {text}")
    messagebox.showinfo = lambda title, text="", **options: log.append(f"message: {title}: {text}")
    messagebox.askyesno = lambda *args, **options: True
    app = start(root, folder / "library.db")

    def annotate():
        log.append(f"window: {root.winfo_width()} x {root.winfo_height()} on a screen of "
                   f"{root.winfo_screenwidth()} x {root.winfo_screenheight()}")
        app.load_example()
        app.calibration_window("Skin and fingermark ions (+)").apply()
        app.annotate_example()
        root.after(200, wait, 100)

    def wait(tries):
        if not app.result_rows and tries:
            root.after(200, wait, tries - 1)
            return
        names = {row["name"] for row in app.result_rows}
        log.append(f"{len(names)} compounds matched, 11 expected")
        failed[0] = len(names) != 11 or any(line.startswith("error window") for line in log)
        root.after(500, finish)

    def finish():
        try:
            from PIL import ImageGrab
            ImageGrab.grab().save(folder / "screenshot.png")
        except Exception as error:
            log.append(f"no screenshot: {error}")
        try:
            found = app.session.get("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2519/property/Title/JSON",
                                    timeout=20).json()["PropertyTable"]["Properties"][0]["Title"]
            log.append(f"PubChem answered: {found}")
        except Exception as error:
            log.append(f"PubChem did not answer: {error}")  # Reported only, because it may be PubChem's fault
        root.quit()

    root.after(500, annotate)
    root.after(120_000, root.quit)
    root.mainloop()
    app.library.close()
    (folder / "result.txt").write_text("\n".join(log + ["FAILED" if failed[0] else "PASSED"]), encoding="utf-8")
    return int(failed[0])
