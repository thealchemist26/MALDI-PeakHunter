"""Run with `python -m pytest tests`. PubChem is replaced by a stand-in, so no network is needed.

Needs a display (on a headless Linux machine, use `xvfb-run`).
"""
import gc
import sys
import time
import tkinter as tk
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import msmatchview as mp
from msmatchview_calibration import IONISATION, REFERENCE_SETS, read_ions
from msmatchview_core import ADDUCTS, Tolerance, isotope_pattern, monoisotopic_mass

NEUTRAL_MASS = 400.0


class FakeResponse:
    def __init__(self, data, status_code=200):
        self.data = data
        self.status_code = status_code

    def json(self):
        return self.data

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")


class FakePubChem:
    """Holds `count` compounds. The best match is the last one."""

    def __init__(self, count):
        self.count = count
        self.batches = []

    def get(self, url, timeout):
        if "/range/" in url:
            return FakeResponse({"IdentifierList": {"CID": list(range(1, self.count + 1))}})
        cids = [int(cid) for cid in url.split("/cid/")[1].split("/")[0].split(",")]
        self.batches.append(len(cids))
        return FakeResponse({"PropertyTable": {"Properties": [
            {"CID": cid, "Title": f"compound {cid}", "MolecularFormula": "C",
             "MonoisotopicMass": str(NEUTRAL_MASS + (self.count - cid) * 1e-6)} for cid in cids]}})


@pytest.fixture
def app(tmp_path, monkeypatch):
    # Clear away the last test's window here. If a background thread of this test did it, Tk would make it wait
    # a second for each widget variable, and the test would time out.
    gc.collect()
    monkeypatch.chdir(tmp_path)
    errors = []
    monkeypatch.setattr(mp.messagebox, "showerror", lambda *args, **kwargs: errors.append(args))
    monkeypatch.setattr(mp.messagebox, "showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr(mp.time, "sleep", lambda seconds: None)
    try:
        root = tk.Tk()
    except tk.TclError as error:
        pytest.skip(f"no display: {error}")
    window = mp.MassSpecApp(root)
    window.errors = errors
    yield window
    root.update()
    window.library.close()
    root.destroy()
    assert not errors


def rows(app):
    app.root.update()
    return [app.tree.item(child)["values"] for child in app.tree.get_children()]


def set_spectrum(app, text):
    app.txt_input.delete("1.0", tk.END)
    app.txt_input.insert("1.0", text)


def search(app, adduct="[M+H]+", classes=(), ppm_limit=None):
    app.latest_search_id = 1
    adduct = ADDUCTS[adduct]
    app.search_pubchem(adduct.mz(NEUTRAL_MASS), adduct, Tolerance(0.005), list(classes), ppm_limit, 1)
    app.root.update()


def test_best_match_is_found_beyond_the_first_40(app):
    app.session = FakePubChem(450)
    search(app)
    assert rows(app)[0][2] == "compound 450"
    assert app.session.batches == [200, 200, 50]


def test_negative_mode_pubchem_search(app):
    app.session = FakePubChem(3)
    search(app, "[M-H]-")
    assert rows(app)[0][2:5] == ["compound 3", "C", "[M-H]-"]
    assert abs(app.result_rows[0]["error"]) < 0.001


def test_status_says_when_not_all_compounds_were_checked(app):
    app.session = FakePubChem(mp.MAX_CANDIDATES + 1)
    search(app)
    assert "first 1000 of 1001" in app.status_var.get()


@pytest.mark.parametrize("status, message", [(404, None), (503, "HTTP 503")])
def test_failed_pubchem_search_is_not_reported_as_no_match(app, status, message):
    app.session = type("Session", (), {"get": lambda self, url, timeout: FakeResponse({}, status)})()
    search(app)
    if message:
        assert app.errors.pop() == ("Error", message)
        assert "No PubChem matches" not in app.status_var.get()
    else:
        assert "No PubChem matches" in app.status_var.get()


def test_add_to_and_search_local_library(app):
    set_spectrum(app, "327.1371, 5000\n100.5, 10")
    form = app.add_to_db_window()
    assert form.entries["precursor_mz"].get() == "327.1371"
    form.entries["name"].insert(0, "Clozapine")
    form.entries["formula"].insert(0, "C18H19ClN4")
    form.submit()

    app.search_local_db()
    (row,) = rows(app)
    assert row[:5] == [1, "Local", "Clozapine", "C18H19ClN4", "[M+H]+"]
    assert "1 local matches" in app.status_var.get()


def test_invalid_formula_is_refused(app):
    form = app.compound_form("Add", {"name": "x", "formula": "glucose"}, app.library.add)
    form.submit()
    assert app.library.count() == 0 and form.winfo_exists()
    assert "glucose" in app.errors.pop()[1]


def wait_for(app, condition):
    """Run the window until a background thread has delivered its result."""
    deadline = time.monotonic() + 20
    def check():
        if condition() or time.monotonic() > deadline:
            app.root.quit()
        else:
            app.root.after(20, check)
    check()
    app.root.mainloop()
    assert condition()


def test_annotate_all_and_export(app, tmp_path, monkeypatch):
    app.library.add({"name": "PC 34:1", "formula": "C42H82NO8P", "compound_class": "PC"})
    lines = []
    for name, height in (("[M+H]+", 9000), ("[M+Na]+", 3000)):
        ion = ADDUCTS[name]
        for offset, relative in enumerate(isotope_pattern(ion.composition("C42H82NO8P"))):
            lines.append(f"{ion.mz(monoisotopic_mass('C42H82NO8P')) + offset * 1.00336:.5f}, {height * relative}")
    set_spectrum(app, "\n".join(lines))
    assert app.start_annotation([ADDUCTS[name] for name in IONISATION["MALDI"].adducts["Positive"]])
    wait_for(app, lambda: app.result_rows)
    assert [row["adduct"] for row in app.result_rows] == ["[M+H]+", "[M+Na]+"]
    assert app.result_rows[0]["support"] == "[M+Na]+"
    assert "2 of 8 peaks" in app.status_var.get()

    path = tmp_path / "results.csv"
    monkeypatch.setattr(mp.filedialog, "asksaveasfilename", lambda **kwargs: str(path))
    app.export_csv()
    exported = path.read_text(encoding="utf-8-sig").splitlines()
    assert len(exported) == 3 and "PC 34:1" in exported[1]


def test_library_manager_import_edit_delete(app, tmp_path, monkeypatch):
    path = tmp_path / "list.csv"
    path.write_text("name,formula\nGlucose,C6H12O6\nCaffeine,C8H10N4O2\n")
    monkeypatch.setattr(mp.filedialog, "askopenfilename", lambda **kwargs: str(path))
    monkeypatch.setattr(mp.messagebox, "askyesno", lambda *args, **kwargs: True)
    app.manage_library()
    app.import_library()
    assert app.library_busy()
    wait_for(app, lambda: not app.importing)
    table = app.manager_table
    assert len(table.get_children()) == 2

    table.selection_set(table.get_children()[0])
    form = app.edit_compound()
    form.entries["compound_class"].insert(0, "Alkaloid")
    form.submit()
    assert app.library.find("Alkaloid")[0]["name"] == "Caffeine"

    table.selection_set(table.get_children()[0])
    app.delete_compounds()
    assert [row["name"] for row in app.library.find()] == ["Glucose"]


def shifted_skin_spectrum():
    """Known skin ions and stearic acid, all read 40 ppm too low."""
    ions = read_ions(REFERENCE_SETS["Skin and fingermark ions (+)"][1])[0]
    stearic = ADDUCTS["[M+H]+"].mz(monoisotopic_mass("C18H36O2"))
    return "\n".join(f"{mz * (1 - 40e-6):.5f}, 1000" for mz in [ion.mz for ion in ions] + [stearic])


def test_shared_shift_leads_to_recalibration_and_annotation(app, monkeypatch):
    questions = []
    monkeypatch.setattr(mp.messagebox, "askyesno", lambda title, text, **kwargs: questions.append(text) or True)
    windows = []
    open_window = app.calibration_window
    monkeypatch.setattr(app, "calibration_window", lambda name=None: windows.append(open_window(name)))
    app.library.add({"name": "Stearic acid", "formula": "C18H36O2"})
    app.ionisation_var.set("Thermal desorption")
    app.tolerance_var.set(5)
    app.tol_unit.set("ppm")
    set_spectrum(app, shifted_skin_spectrum())
    adducts = [ADDUCTS[name] for name in IONISATION["Thermal desorption"].adducts["Positive"]]

    app.start_annotation(adducts)
    assert "40 ppm too low" in questions[0] and not app.result_rows
    windows[0].apply()
    assert "Recalibrated on 39 ions" == app.calibration_status.get()
    app.start_annotation(adducts)
    wait_for(app, lambda: app.result_rows)
    (row,) = app.result_rows
    assert row["mz"] == "285.2788" and row["raw"] == "285.2674" and abs(float(row["ppm"])) < 0.2
    assert len(questions) == 1

    assert "39 ions" in app.add_to_db_window().entries["notes"].get()
    set_spectrum(app, "500.1, 10")   # Another spectrum must not inherit the correction
    assert app.parse_input_spectrum() == [(500.1, 10.0)]
    assert app.calibration is None and app.calibration_status.get() == "Not recalibrated"


def test_declined_recalibration_is_not_asked_again(app, monkeypatch):
    questions = []
    monkeypatch.setattr(mp.messagebox, "askyesno", lambda *args, **kwargs: questions.append(args) and False)
    app.library.add({"name": "Stearic acid", "formula": "C18H36O2"})
    set_spectrum(app, shifted_skin_spectrum())
    for _ in range(2):
        app.status_var.set("")
        app.start_annotation([ADDUCTS["[M+H]+"]])
        wait_for(app, lambda: "peaks have library matches" in app.status_var.get())
    assert len(questions) == 1


def test_recalibration_can_be_edited_saved_and_removed(app, tmp_path, monkeypatch):
    set_spectrum(app, "556.3, 100\n300.1, 50")
    window = app.calibration_window("Common contaminants (+)")
    window.text.delete("1.0", tk.END)
    window.text.insert("1.0", "Lock mass, 556.2766")
    window.apply()       # Uses the edited list, without pressing Fit first
    assert app.calibration.used == 1
    path = tmp_path / "peaks.csv"
    monkeypatch.setattr(mp.filedialog, "asksaveasfilename", lambda **kwargs: str(path))
    app.save_peaks()
    assert path.read_text().splitlines()[2].startswith("556.27660,")
    app.calibration_window().remove()
    assert app.parse_input_spectrum()[0][0] == 556.3


def test_mass_error_window(app, tmp_path, monkeypatch):
    window = app.mass_error_window()
    first = window.table.item(window.table.get_children()[0], "values")
    assert "electron mass" in first[-1]
    assert "n = 2" in window.summary.get()
    path = tmp_path / "errors.csv"
    monkeypatch.setattr(mp.filedialog, "asksaveasfilename", lambda **kwargs: str(path))
    window.save()
    assert len(path.read_text(encoding="utf-8-sig").splitlines()) == 3


def test_pubchem_puts_well_known_compounds_first_and_skips_salts_and_ions(app):
    mass = monoisotopic_mass("C8H10N4O2")

    class Session:
        def get(self, url, timeout):
            if "/range/" in url:
                return FakeResponse({"IdentifierList": {"CID": [1, 2, 3, 4, 5]}})
            entry = {"MolecularFormula": "C8H10N4O2", "MonoisotopicMass": str(mass + 0.0003), "LiteratureCount": 9000}
            return FakeResponse({"PropertyTable": {"Properties": [
                {**entry, "CID": 1, "Title": "Rare", "LiteratureCount": 0, "MonoisotopicMass": str(mass)},
                {**entry, "CID": 2, "Title": "Salt", "CovalentUnitCount": 2},
                {**entry, "CID": 3, "Title": "Labelled", "IsotopeAtomCount": 3},
                {**entry, "CID": 4, "Title": "Ion", "Charge": 1},
                {**entry, "CID": 5, "Title": "Caffeine", "LiteratureCount": 8000}]}})

    app.session = Session()
    names = {}
    for adduct in ("[M+H]+", "[M]+"):
        app.search_pubchem(ADDUCTS[adduct].mz(mass), ADDUCTS[adduct], Tolerance(5, "ppm"), [], None, app.latest_search_id)
        app.root.update()
        names[adduct] = [row[2] for row in rows(app)]
    assert names == {"[M+H]+": ["Caffeine", "Rare"], "[M]+": ["Ion", "Caffeine", "Rare"]}
    assert app.result_rows[1]["papers"] == "8,000"


def test_click_search_offers_recalibration_then_uses_the_chosen_place(app, monkeypatch):
    app.load_example()
    asked, searched = [], []
    monkeypatch.setattr(mp.messagebox, "askyesno", lambda *args, **kwargs: asked.append(args) or False)
    monkeypatch.setattr(app, "start_search_thread", searched.append)
    monkeypatch.setattr(app, "start_lipid_search", lambda mz, tolerance: searched.append((mz, tolerance.value)))
    app.search_peak(195.0804)
    app.click_var.set(mp.LIPID_MAPS)
    app.search_peak(195.0804)
    assert len(asked) == 1 and "too low" in asked[0][1]
    assert searched == [195.0804, (195.0804, 5)]
    app.click_var.set(mp.MY_LIBRARY)
    app.search_peak(max(zip(app.ints_array, app.mzs_array))[1])
    app.root.update()
    assert "0 local matches" in app.status_var.get()


def test_databases_window(app, monkeypatch):
    first = mp.DATABASES[0]
    top = app.database_window()
    def add(source):
        app.root.after(0, top.add_buttons[source].invoke)
        top.status.set("")
        wait_for(app, lambda: top.status.get().endswith(".") and not app.importing)
    add(first.source)
    assert "350 compounds" in top.states[first.source].get()
    assert top.add_buttons[first.source]["text"] == "Update"
    add(first.source)
    assert "0 compounds added, 350 already there" in top.status.get()

    # A failed or cancelled download adds nothing
    app.session = type("Session", (), {"get": lambda self, *args, **kwargs: FakeResponse({}, 503)})()
    add("ChEBI")
    app.root.update()
    assert "HTTP 503" in app.errors.pop()[1]

    monkeypatch.setattr(mp.messagebox, "askyesno", lambda *args, **kwargs: True)
    top.remove_buttons[first.source].invoke()
    assert app.library.count() == 0 and not app.library.versions()


def test_annotate_only_the_chosen_sources_with_a_chance_estimate(app):
    app.library.add_records([{"name": "Caffeine", "formula": "C8H10N4O2"}], "A")
    app.library.add_records([{"name": "Nicotine", "formula": "C10H14N2"}], "B")
    set_spectrum(app, "195.0877, 100\n163.1230, 90")
    app.tolerance_var.set(5)
    app.tol_unit.set("ppm")
    app.start_annotation([ADDUCTS["[M+H]+"]], use_isotopes=False, sources=["B"])
    wait_for(app, lambda: rows(app))
    assert [row[2] for row in rows(app)] == ["Nicotine"]
    assert app.chance_var.get() == "1 of 2 peaks match. About 0 would match by chance."
