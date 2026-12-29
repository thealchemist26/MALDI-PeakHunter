"""Tests for the calculations and the compound library. They need no display and no network."""
import sqlite3
import sys
import zipfile
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from msmatchview_core import (ADDUCTS, Tolerance, adducts_for, annotate, isotope_pattern, monoisotopic_mass,
                             parse_formula, parse_peaks)
from msmatchview_library import Library

TOLERANCE = Tolerance(5, "ppm")
POSITIVE = [ADDUCTS[name] for name in ("[M+H]+", "[M+Na]+", "[M+K]+")]
PC_34_1 = "C42H82NO8P"
CLOZAPINE = "C18H19ClN4"


@pytest.fixture
def library(tmp_path):
    library = Library(tmp_path / "library.db")
    yield library
    library.close()


def spectrum(formula, adduct, intensity=10000.0):
    """Monoisotopic and isotope peaks of an ion."""
    adduct = ADDUCTS[adduct]
    mz = adduct.mz(monoisotopic_mass(formula))
    pattern = isotope_pattern(adduct.composition(formula))
    return [(mz + offset * 1.00336 / abs(adduct.charge), intensity * r) for offset, r in enumerate(pattern)]


def test_masses_match_published_values():
    assert monoisotopic_mass("C6H12O6") == pytest.approx(180.063388, abs=1e-6)
    assert monoisotopic_mass(PC_34_1) == pytest.approx(759.577806, abs=1e-6)


@pytest.mark.parametrize("name, mz", [
    ("[M+H]+", 760.585082), ("[M+Na]+", 782.567027), ("[M+K]+", 798.540964), ("[M-H]-", 758.570529)])
def test_adduct_mz_of_pc_34_1(name, mz):
    assert ADDUCTS[name].mz(monoisotopic_mass(PC_34_1)) == pytest.approx(mz, abs=2e-5)


def test_every_adduct_converts_back_to_the_neutral_mass():
    for adduct in ADDUCTS.values():
        assert adduct.neutral_mass(adduct.mz(500.25)) == pytest.approx(500.25)
    assert not {a.name for a in adducts_for("Positive")} & {a.name for a in adducts_for("Negative")}


def test_formulas():
    assert parse_formula("Ca(OH)2") == {"Ca": 1, "O": 2, "H": 2}
    assert monoisotopic_mass("[13C]6H12O6") == pytest.approx(186.083517, abs=1e-6)
    for bad in ("", "C6H12O6+", "Xx2", "C6(H2", "glucose", "C0"):
        with pytest.raises(ValueError):
            parse_formula(bad)


def test_isotope_pattern_shows_chlorine():
    pattern = isotope_pattern(parse_formula(CLOZAPINE))
    assert pattern == pytest.approx([1.0, 0.2115, 0.3412, 0.069], abs=2e-4)


def test_annotation_finds_the_compound_and_its_adducts(library):
    library.add({"name": "PC 34:1", "formula": PC_34_1})
    peaks = spectrum(PC_34_1, "[M+H]+") + spectrum(PC_34_1, "[M+K]+", 4000)
    results = annotate(peaks, library, POSITIVE, TOLERANCE)
    assert len(results) == 2
    (first,), (second,) = results.values()
    assert (first.adduct, first.support) == ("[M+H]+", ("[M+K]+",))
    assert (second.adduct, second.support) == ("[M+K]+", ("[M+H]+",))
    assert first.isotopes == pytest.approx(1.0, abs=0.01)
    assert first.score > 99


def test_isotopes_rank_the_right_formula_first(library):
    """Two formulas 2.6 ppm apart. The measured m/z lies exactly on the wrong one."""
    right, wrong = CLOZAPINE, "C23H18O2"
    library.add({"name": "right", "formula": right})
    library.add({"name": "wrong", "formula": wrong})
    shift = monoisotopic_mass(wrong) - monoisotopic_mass(right)
    peaks = [(mz + shift, i) for mz, i in spectrum(right, "[M+H]+")]
    mz = peaks[0][0]
    by_mass = annotate(peaks, library, POSITIVE[:1], TOLERANCE, use_isotopes=False)[mz]
    by_both = annotate(peaks, library, POSITIVE[:1], TOLERANCE)[mz]
    assert by_mass[0].name == "wrong"
    assert by_both[0].name == "right"


def test_overlap_costs_less_than_a_missing_isotope(library):
    library.add({"name": "PC 34:1", "formula": PC_34_1})
    peaks = spectrum(PC_34_1, "[M+H]+")
    mz = peaks[0][0]
    missing = [peaks[0], (900.0, 1.0)]
    overlapped = peaks[:2] + [(peaks[2][0], 20000.0), peaks[3]]
    scores = [annotate(p, library, POSITIVE, TOLERANCE)[mz][0].isotopes for p in (peaks, overlapped, missing)]
    assert scores[0] > scores[1] > 0.5 > scores[2] == 0


def test_isotopes_are_not_judged_when_too_weak_or_without_intensity(library):
    library.add({"name": "PC 34:1", "formula": PC_34_1})
    mz = ADDUCTS["[M+H]+"].mz(monoisotopic_mass(PC_34_1))
    for peaks in ([(mz, 100.0)], [(mz, 0.0), (mz + 1.00336, 0.0)]):
        assert annotate(peaks, library, POSITIVE, TOLERANCE)[mz][0].isotopes is None


def test_isotope_peak_is_flagged(library):
    peaks = spectrum(PC_34_1, "[M+H]+")
    library.add({"name": "lookalike", "mono_mass": ADDUCTS["[M+H]+"].neutral_mass(peaks[1][0])})
    (match,) = annotate(peaks, library, POSITIVE[:1], TOLERANCE)[peaks[1][0]]
    assert match.note == f"May be the 13C isotope of {peaks[0][0]:.4f}"


def test_isomers_share_one_result(library):
    for name in ("PC(16:0/18:1)", "PC(18:1/16:0)", "PC(14:0/20:1)"):
        library.add({"name": name, "abbreviation": "PC 34:1", "formula": PC_34_1})
    peaks = spectrum(PC_34_1, "[M+H]+")
    (match,) = annotate(peaks, library, POSITIVE, TOLERANCE)[peaks[0][0]]
    assert match.name == "PC 34:1"
    assert len(match.isomers) == 3


def test_adduct_that_removes_missing_atoms_is_not_offered(library):
    library.add({"name": "carbon tetrachloride", "formula": "CCl4"})
    mz = ADDUCTS["[M-H]-"].mz(monoisotopic_mass("CCl4"))
    assert not annotate([(mz, 1.0)], library, adducts_for("Negative"), TOLERANCE)


def test_saved_precursor_respects_its_adduct(library):
    library.add({"name": "standard", "precursor_mz": 500.1, "adduct": "[M-H]-"})
    assert not annotate([(500.1, 1.0)], library, POSITIVE, TOLERANCE)
    assert annotate([(500.1, 1.0)], library, [ADDUCTS["[M-H]-"]], TOLERANCE)[500.1][0].name == "standard"


def test_reading_peaks():
    assert parse_peaks("m/z;intensity\n100.5;20\n200.25\t30\n300 40\n400.1\nnan, 5\n-3, 4\n") == [
        (100.5, 20.0), (200.25, 30.0), (300.0, 40.0), (400.1, 0.0)]


def test_v1_1_library_is_upgraded_and_backed_up(tmp_path):
    path = tmp_path / "my_ms_library.db"
    old = sqlite3.connect(path)
    old.execute("CREATE TABLE compounds (id INTEGER PRIMARY KEY, name TEXT, formula TEXT, precursor_mz REAL, "
                "collision_energy TEXT, peaks_json TEXT)")
    old.executemany("INSERT INTO compounds (name, formula, precursor_mz, collision_energy, peaks_json) "
                    "VALUES (?, ?, ?, ?, ?)",
                    [("Clozapine", CLOZAPINE, 327.1371, "20", "[[327.1371, 5000]]"), ("Odd", "??", 100.0, "", "[]")])
    old.commit()
    old.close()
    for _ in range(2):  # Opening it again changes nothing
        library = Library(path)
        clozapine, odd = library.get(1), library.get(2)
        library.close()
        assert clozapine["mono_mass"] == pytest.approx(326.129824, abs=1e-6)
        assert (clozapine["precursor_mz"], clozapine["peaks_json"]) == (327.1371, "[[327.1371, 5000]]")
        assert odd["precursor_mz"] == 100.0 and "??" in odd["notes"]
    backup = sqlite3.connect(tmp_path / "my_ms_library_backup_before_v1.2.db")
    assert backup.execute("SELECT formula FROM compounds").fetchall() == [(CLOZAPINE,), ("??",)]
    backup.close()


def test_edit_and_delete(library):
    compound = library.add({"name": "Clozapin", "formula": CLOZAPINE, "source": "User"})
    library.update(compound, {"name": "Clozapine"})
    row = library.get(compound)
    assert (row["name"], row["formula"], row["source"]) == ("Clozapine", CLOZAPINE, "User")
    with pytest.raises(ValueError):
        library.update(compound, {"formula": "nonsense"})
    library.delete([compound])
    assert library.count() == 0


def test_csv_import_skips_bad_rows_and_duplicates(library, tmp_path):
    path = tmp_path / "compounds.csv"
    path.write_text("Name;Molecular Formula;Exact Mass\nGlucose;C6H12O6;180.06\nBad;Zz9;\n;C2H6O;\n"
                    "Mass only;;250.5\nGlucose;C6H12O6;180.06\n", encoding="utf-8")
    result = library.import_file(path)
    assert (result.added, result.duplicates, result.skipped) == (2, 1, 2)
    assert library.import_file(path).added == 0
    assert library.find("glucose")[0]["mono_mass"] == pytest.approx(180.063388, abs=1e-6)


def test_failed_import_adds_nothing(library, tmp_path):
    path = tmp_path / "notes.csv"
    path.write_text("some text\nmore text\n")
    with pytest.raises(ValueError):
        library.import_file(path)
    assert library.count() == 0


SDF = """structure
  drawing

M  END
> <LM_ID>
LMGP01010005

> <NAME>
PC(16:0/18:1(9Z))

> <ABBREVIATION>
PC 34:1

> <EXACT_MASS>
759.577805

> <FORMULA>
C42H82NO8P

> <MAIN_CLASS>
Glycerophosphocholines [GP01]

$$$$
"""


def test_lipid_maps_sdf_import_from_zip(library, tmp_path):
    path = tmp_path / "LMSD.sdf.zip"
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("structures.sdf", SDF)
    assert library.import_file(path).added == 1
    row = library.find("PC 34:1")[0]
    assert (row["external_id"], row["source"]) == ("LMGP01010005", "LIPID MAPS")
    assert row["compound_class"] == "Glycerophosphocholines [GP01]"
    assert library.import_file(path).duplicates == 1


def test_sdf_dash_means_no_value(library, tmp_path):
    path = tmp_path / "lipids.sdf"
    path.write_text(SDF.replace("PC 34:1", "-") + SDF.replace("C42H82NO8P", "-").replace("759.577805", "-"))
    result = library.import_file(path)
    assert (result.added, result.skipped) == (1, 1)
    assert "no formula" in result.reasons[0]
    assert library.get(1)["abbreviation"] == ""


def test_export_can_be_imported_again(library, tmp_path):
    library.add({"name": "PC, with comma", "formula": PC_34_1, "adduct": "[M+H]+", "precursor_mz": 760.585})
    library.export_csv(tmp_path / "out.csv")
    other = Library(tmp_path / "other.db")
    assert other.import_file(tmp_path / "out.csv").added == 1
    first, second = dict(library.get(1)), dict(other.get(1))
    first.pop("source"), second.pop("source")
    other.close()
    assert first == second
