# Runs the real window's PubChem search on the example, recalibrated, at 5 ppm
import csv, threading, tkinter as tk
import msmatchview as m
from msmatchview_calibration import *
from msmatchview_core import *
root = tk.Tk(); app = m.MassSpecApp(root, "probe.db"); m.messagebox.showerror = lambda *a, **k: print("ERROR", a)
app.load_example(); peaks = app.raw_peaks()
app.set_calibration(calibrate(peaks, read_ions(REFERENCE_SETS["Skin and fingermark ions (+)"][1])[0]), peaks); app.plot_spectrum()
def wait():
    n = [0]
    def check():
        n[0] += 1
        if app.result_rows or n[0] > 900: root.quit()
        else: root.after(100, check)
    root.after(100, check); root.mainloop()
for row in csv.DictReader(open("examples/example_compounds.csv")):
    if row["in_example"] != "yes": continue
    a = ADDUCTS[row["adduct"]]; true = a.mz(monoisotopic_mass(row["formula"]))
    mz = min(app.mzs_array.tolist(), key=lambda x: abs(x - true))
    app.adduct_var.set(row["adduct"]); app.show_rows([]); app.search_peak(mz); wait()
    print(row["name"], row["formula"], "|", app.status_var.get(), "|", [(r["name"], r["formula"], r["papers"], r["ppm"]) for r in app.result_rows[:4]], flush=True)
