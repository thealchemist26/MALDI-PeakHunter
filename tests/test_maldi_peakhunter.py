"""Run with `python -m pytest tests`. PubChem is replaced by a stand-in, so no network is needed.

Needs a display (on a headless Linux machine, use `xvfb-run`).
"""
import sys
import tkinter as tk
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import maldi_peakhunter as mp

NEUTRAL_MASS = 400.0


class FakeResponse:
    status_code = 200

    def __init__(self, data):
        self.data = data

    def json(self):
        return self.data

    def raise_for_status(self):
        pass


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
    monkeypatch.setattr(mp.messagebox, "showerror", lambda *args: errors.append(args))
    monkeypatch.setattr(mp.messagebox, "showinfo", lambda *args: None)
    monkeypatch.setattr(mp.time, "sleep", lambda seconds: None)
    try:
        root = tk.Tk()
    except tk.TclError as error:
        pytest.skip(f"no display: {error}")
    window = mp.MassSpecApp(root)
    yield window
    root.update()
    window.conn.close()
    root.destroy()
    assert not errors


def rows(app):
    app.root.update()
    return [app.tree.item(child)["values"] for child in app.tree.get_children()]


def set_spectrum(app, text):
    app.txt_input.delete("1.0", tk.END)
    app.txt_input.insert("1.0", text)


def test_adduct_masses_exclude_the_lost_electron():
    electron = 0.000548580
    atoms = {"[M+H]+": 1.00782503, "[M+Na]+": 22.98976928, "[M+K]+": 38.96370649,
             "[M+NH4]+": 14.00307400 + 4 * 1.00782503}
    for adduct, mass in atoms.items():
        assert mp.ADDUCTS[adduct] == pytest.approx(mass - electron, abs=1e-6)


def test_best_match_is_found_beyond_the_first_40(app):
    app.session = FakePubChem(450)
    app.latest_search_id = 1
    app.search_pubchem(NEUTRAL_MASS + mp.ADDUCTS["[M+H]+"], 1)
    assert rows(app)[0][2] == "compound 450"
    assert app.session.batches == [200, 200, 50]


def test_status_says_when_not_all_compounds_were_checked(app):
    app.session = FakePubChem(mp.MAX_CANDIDATES + 1)
    app.latest_search_id = 1
    app.search_pubchem(NEUTRAL_MASS + mp.ADDUCTS["[M+H]+"], 1)
    app.root.update()
    assert "first 1000 of 1001" in app.status_var.get()


def children(widget):
    for child in widget.winfo_children():
        yield child
        yield from children(child)


def test_add_to_and_search_local_library(app):
    set_spectrum(app, "327.1371, 5000\n100.5, 10")
    button = next(w for w in children(app.root) if w.winfo_class() == "TButton" and w.cget("text") == "Add to Local DB")
    button.invoke()
    form = next(w for w in children(app.root) if isinstance(w, tk.Toplevel))
    name, formula, _ = [w for w in form.winfo_children() if isinstance(w, tk.Entry)]
    name.insert(0, "Clozapine")
    formula.insert(0, "C18H19ClN4")
    next(w for w in form.winfo_children() if isinstance(w, tk.Button)).invoke()

    app.search_local_db()
    (row,) = rows(app)
    assert row[:4] == [1, "Local", "Clozapine", "C18H19ClN4"]
    assert "1 local matches" in app.status_var.get()
