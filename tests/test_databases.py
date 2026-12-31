"""Databases, charged compounds, chance matches and the LIPID MAPS search. No network is needed."""
import gzip
import sqlite3
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import msmatchview_databases as databases
from msmatchview_core import ADDUCTS, Tolerance, annotate, chance_matches, monoisotopic_mass
from msmatchview_library import Library

CHOLINE_MZ = 104.10699  # C5H14NO+ without its electron


@pytest.fixture
def library(tmp_path):
    library = Library(tmp_path / "library.db")
    yield library
    library.close()


def test_fingermark_list(library):
    records = list(databases.fingermark_records())
    assert len(records) == 350 == len({(r["name"], r["formula"]) for r in records})
    formulas = {record["name"]: record["formula"] for record in records}
    assert formulas["FA 16:0"] == "C16H32O2" and formulas["FA 18:1"] == "C18H34O2"
    assert formulas["WE 32:0"] == "C32H64O2"                # Palmityl palmitate
    assert formulas["MG 16:0"] == "C19H38O4"
    assert formulas["DG 34:1"] == "C37H70O5"
    assert formulas["TG 48:0"] == "C51H98O6"                # Tripalmitin
    assert formulas["CE 18:1"] == "C45H78O2"                # Cholesteryl oleate


def table(folder, name, *rows):
    with gzip.open(folder / name, "wt", encoding="utf-8") as file:
        file.write("\n".join("\t".join(row) for row in rows) + "\n")
    return folder / name


def test_chebi(tmp_path):
    paths = {
        "compounds": table(tmp_path, "c", ("id", "name", "parent_id", "chebi_accession", "ascii_name", "stars"),
                           ("1", "<i>N</i>-methyl \"x\"", "", "CHEBI:1", "", "3"), ("2", "choline", "", "CHEBI:2", "choline", "3"),
                           ("3", "acetate", "", "CHEBI:3", "acetate", "3"), ("4", "unchecked", "", "CHEBI:4", "", "2"),
                           ("5", "polymer", "", "CHEBI:5", "", "3"), ("6", "merged", "1", "CHEBI:6", "", "3")),
        "chemical_data": table(tmp_path, "d", ("compound_id", "formula", "charge"), ("1", "C8H10N4O2", "0"), ("2", "C5H14NO", "1"),
                               ("3", "C2H3O2", "-1"), ("4", "CH4", "0"), ("5", "(C2H4)n", "0"), ("6", "CH4", "0")),
        "relation_type": table(tmp_path, "t", ("id", "code"), ("6", "is_conjugate_acid_of"), ("9", "is_a")),
        "relation": table(tmp_path, "r", ("relation_type_id", "init_id", "final_id"), ("6", "9", "3"), ("9", "2", "1"))}
    assert [(r["name"], r["formula"], r["charge"]) for r in databases.chebi_records(paths)] == [
        ('N-methyl "x"', "C8H10N4O2", "0"), ("choline", "C5H14NO", "1")]


def test_chembl_leaves_out_salts():
    def molecule(number, parent, formula, phase="4.0", name="CAFFEINE"):
        return {"molecule_chembl_id": number, "pref_name": name, "max_phase": phase,
                "molecule_properties": formula and {"full_molformula": formula},
                "molecule_hierarchy": {"parent_chembl_id": parent}}
    records = list(databases.chembl_records([
        molecule("C1", "C1", "C8H10N4O2"), molecule("C2", "C1", "C8H11ClN4O2"), molecule("C3", "C3", None),
        molecule("C4", "C4", "C8H20N+", "2.0", None)]))
    assert [(r["name"], r["compound_class"]) for r in records] == [
        ("Caffeine", "Approved drug"), ("C4", "Drug in clinical trials")]


def test_ions_match_only_at_their_own_mz(library):
    library.add_records([{"name": "Choline", "formula": "C5H14NO+"}, {"name": "Hexamethonium", "formula": "C12H30N2+2"},
                         {"name": "Choline by column", "formula": "C5H14NO", "charge": "1"}], "test")
    tolerance = Tolerance(5, "ppm")
    peaks = [(CHOLINE_MZ, 100.0), (101.11990, 50.0), (105.11481, 20.0)]  # The last one would be "[M+H]+"
    results = annotate(peaks, library, [ADDUCTS["[M+H]+"]], tolerance, use_isotopes=False)
    hexamethonium, choline = sorted((match for found in results.values() for match in found), key=lambda m: m.observed_mz)
    assert (choline.formula, choline.adduct, len(choline.isomers)) == ("C5H14NO+", "[M]+", 1)
    assert (hexamethonium.formula, hexamethonium.adduct) == ("C12H30N2+2", "[M]2+")
    assert abs(choline.ppm) < 1 and abs(hexamethonium.ppm) < 1
    assert not annotate(peaks, library, [ADDUCTS["[M-H]-"]], tolerance)


def test_editing_the_formula_of_an_ion(library):
    library.add_records([{"name": "Choline", "formula": "C5H14NO+"}], "test")
    (row,) = library.find("Choline")
    library.update(row["id"], {"name": "Choline ion", "formula": "C5H14NO+"})
    assert library.find("Choline")[0]["charge"] == 1
    library.update(row["id"], {"name": "Choline", "formula": "C5H14NO", "adduct": "", "precursor_mz": ""})
    assert library.find("Choline")[0]["charge"] is None


def test_library_from_v1_3_is_upgraded_and_keeps_its_compounds(tmp_path):
    path = tmp_path / "old.db"
    old = Library(path)
    old.add_records([{"name": "Caffeine", "formula": "C8H10N4O2"}], "mine")
    old.close()
    with sqlite3.connect(path) as conn:  # As v1.3 wrote it
        conn.execute("ALTER TABLE compounds DROP COLUMN charge")
        conn.execute("DROP TABLE sources")
        conn.execute("PRAGMA user_version = 2")
    conn.close()
    library = Library(path)
    assert library.sources() == {"mine": 1} and library.versions() == {}
    assert annotate([(195.0877, 1.0)], library, [ADDUCTS["[M+H]+"]], Tolerance(5, "ppm"))
    library.close()


def test_a_cancelled_import_changes_nothing(library):
    library.add_records([{"name": "Mine", "formula": "CH4"}], "mine")

    def cancel(number):
        raise databases.Cancelled
    with pytest.raises(databases.Cancelled):
        library.add_records(({"name": str(i), "formula": "CH4"} for i in range(2000)), "big", cancel)
    assert library.sources() == {"mine": 1}


def test_chance_matches(library):
    adduct = ADDUCTS["[M+H]+"]
    formulas = [f"C{c}H{h}O2" for c in range(8, 30) for h in range(c, 2 * c + 1, 2)]
    library.add_records([{"name": f, "formula": f} for f in formulas], "test")
    peaks = [adduct.mz(monoisotopic_mass(f)) for f in formulas]
    total, by_chance = chance_matches(peaks, library, [adduct], Tolerance(2, "ppm"))[None]
    assert total == len(formulas) and by_chance < 0.05 * total  # All are real
    # Unrelated masses match about as often as estimated
    unrelated = [150.02 + i * 0.4137 for i in range(700)]
    matched, by_chance = chance_matches(unrelated, library, [adduct], Tolerance(20, "ppm"))[None]
    assert abs(matched - by_chance) < 4 * max(by_chance, 1) ** 0.5
    assert chance_matches(peaks, library, [adduct], Tolerance(50, "ppm")) is None


def test_lipid_maps_search():
    pages = {
        "COMP_DB": "<pre>\nInput m/z\tMatched\tDelta\tName\tFormula\tIon\n"
                   "759.5778\t759.5778\t.0000\tPC 34:1\tC42H82NO8P\tNeutral\n"
                   "759.5778\t759.5830\t.0052\tFar away\tC40H84N2O8S\tNeutral\n</pre>",
        "LMSD": "<pre>\nInput m/z\tMatched\tDelta\tName\tFormula\tIon\tCategory\tMain class\tSub class\tLM_ID\n"
                "759.5778\t759.5778\t.0000\tPC 16:0/18:1\tC42H82NO8P\tNeutral\tGP\tGlycerophosphocholines [GP01]\tx\t\n</pre>"}

    class Session:
        def get(self, url, timeout):
            text = next(page for name, page in pages.items() if f"/{name}/759.577" in url)
            return type("Response", (), {"text": text, "raise_for_status": lambda self: None})()

    (match,) = databases.search_lipid_maps(Session(), 760.5851, ADDUCTS["[M+H]+"], Tolerance(5, "ppm"))
    assert (match.name, match.compound_class, match.isomers) == ("PC 34:1", "Glycerophosphocholines", ("PC 16:0/18:1",))
    with pytest.raises(ValueError):
        databases.read_lipids("<html>Down for maintenance</html>")
