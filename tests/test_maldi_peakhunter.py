"""Run with `python -m pytest tests`. PubChem is replaced by a stand-in, so no network is needed.

Needs a display (on a headless Linux machine, use `xvfb-run`).
"""
import sys
import time
import tkinter as tk
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import maldi_peakhunter as mp
from peakhunter_core import ADDUCTS, DEFAULT_ADDUCTS, Tolerance, isotope_pattern, monoisotopic_mass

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
    assert app.start_annotation([ADDUCTS[name] for name in DEFAULT_ADDUCTS["Positive"]])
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
