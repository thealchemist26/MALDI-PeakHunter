"""Tests for the mass error calculator and the recalibration, on simulated peaks. No display or network needed."""
import random
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from msmatchview_calibration import (REFERENCE_SETS, calibrate, detect_shift, find_shift, flag_matrix, mass_error,
                                    read_ion, read_ions, reference_sets_for, summarise)
from msmatchview_core import (ADDUCTS, ELECTRON_MASS, Match, PeakList, Tolerance, annotate, isotope_score,
                             parse_peaks)
from msmatchview_library import Library

SKIN = "Skin and fingermark ions (+)"


def ions_of(name):
    return read_ions(REFERENCE_SETS[name][1])[0]


def noise(count, seed=1, low=50, high=1000):
    rng = random.Random(seed)
    return [(rng.uniform(low, high), rng.uniform(1, 50)) for _ in range(count)]


def drift(mz):
    """A smooth error in ppm: -22 at m/z 70, -45 at 460 and -43 at 577."""
    return -45 + 1.5e-4 * (mz - 460) ** 2


def drifted(ions, seed=2, spread=1.0):
    rng = random.Random(seed)
    return [(ion.mz * (1 + (drift(ion.mz) + rng.gauss(0, spread)) * 1e-6), rng.uniform(500, 5000)) for ion in ions]


# --- Reading ions ---
@pytest.mark.parametrize("line, mz", [
    ("Caffeine, C8H10N4O2, [M+H]+", 195.08765), ("C8H10N4O2, [M+H]+", 195.08765), ("C8H11N4O2+", 195.08765),
    ("fragment, C6H8N3O+", 138.06619), ("Lock mass, 556.2766", 556.2766), ("556.2766", 556.2766),
    ("C6H5O2-", 109.02950), ("C20H28^2+", 134.10900)])
def test_ion_lines(line, mz):
    assert read_ion(line).mz == pytest.approx(mz, abs=2e-5)


@pytest.mark.parametrize("line", ["glucose", "C6H12O6", "x, C6H12O6, [M+Foo]+", "C6H6, [M+H-H2O]+", "a, -5"])
def test_unreadable_ion_lines_are_reported(line):
    ions, problems = read_ions(f"# comment\n\n{line}")
    assert not ions and problems[0].startswith("Line 3: ")


@pytest.mark.parametrize("name, ion, mz", [
    ("CHCA matrix (+)", "CHCA [M+H]+", 190.0499), ("CHCA matrix (+)", "CHCA [2M+H]+", 379.0925),
    ("CHCA matrix (+)", "CHCA [M+H-H2O]+", 172.0393), ("DHB matrix (+)", "DHB [2M+H-2H2O]+", 273.0394),
    ("Common contaminants (+)", "Polysiloxane 5", 371.1012), ("Common contaminants (+)", "Polysiloxane 6", 445.1200),
    (SKIN, "Squalene", 411.3985), ("Fatty acids (-)", "FA 18:1", 281.2486)])
def test_known_ions_match_published_values(name, ion, mz):
    assert {i.name: i.mz for i in ions_of(name)}[ion] == pytest.approx(mz, abs=1e-4)


def test_every_reference_list_can_be_read():
    for name, (_, text) in REFERENCE_SETS.items():
        ions, problems = read_ions(text)
        assert ions and not problems, name


# --- Mass error calculator ---
def test_mass_error_uses_the_electron_mass():
    error = mass_error(read_ion("Caffeine, C8H10N4O2, [M+H]+, 195.0880", measured=True))
    assert error.ppm == pytest.approx(1.8, abs=0.1)
    assert error.mda == pytest.approx(0.35, abs=0.01)


@pytest.mark.parametrize("adduct, sign", [("[M+H]+", 1), ("[M-H]-", -1)])
def test_reference_mass_without_the_electron_is_noticed(adduct, sign):
    exact = read_ion(f"C8H10N4O2, {adduct}").mz
    def note(reference):
        return mass_error(read_ion(f"C8H10N4O2, {adduct}, 195.0, {reference:.4f}", measured=True)).note
    assert "correct" in note(exact)
    assert "leaves out" in note(exact + sign * ELECTRON_MASS)
    assert "wrong direction" in note(exact - sign * ELECTRON_MASS)
    assert "differs" in note(exact + 0.01)


def test_typed_reference_and_summary():
    assert mass_error(read_ion("Lock, 500.001, 500.000", measured=True)).ppm == pytest.approx(2)
    mean, spread, rms = summarise([1.0, 3.0])
    assert (mean, spread, rms) == pytest.approx((2, 2 ** 0.5, 5 ** 0.5))
    assert summarise([1.0])[1] is None


# --- Recalibration ---
def test_curved_error_is_corrected():
    ions = ions_of(SKIN)
    peaks = drifted(ions) + noise(5000)
    name, shift = detect_shift(peaks, reference_sets_for("Thermal desorption", "None", "Positive"))
    assert name == SKIN and shift.convincing and shift.ppm == pytest.approx(-37, abs=8)
    fit = calibrate(peaks, ions)
    assert fit.used >= 35 and fit.expected_error < 2
    for mz in (100, 200, 411.4, 550):
        measured = mz * (1 + drift(mz) * 1e-6)
        assert abs(fit.correct(measured) - mz) / mz * 1e6 < 2


def test_the_curve_is_not_extended_beyond_the_known_ions():
    fit = calibrate(drifted(ions_of(SKIN)), ions_of(SKIN))
    assert fit.error(2000) == pytest.approx(fit.error(fit.high))
    assert fit.error(20) == pytest.approx(fit.error(fit.low))


def test_wrong_peaks_are_left_out():
    ions = ions_of(SKIN)
    peaks = drifted(ions, spread=0.3)
    peaks[30] = (peaks[30][0] * (1 + 10e-6), 9000)
    fit = calibrate(peaks, ions)
    assert [p.measured for p in fit.points if not p.used] == [peaks[30][0]]


def test_unrelated_peaks_do_not_look_like_a_shift():
    shifts = [find_shift(peaks, ions_of(name)) for count in (3000, 20000) for seed in range(50)
              for peaks in [noise(count, seed)] for name in (SKIN, "Common contaminants (+)")]
    assert sum(shift is not None and shift.convincing for shift in shifts) <= 1


def test_a_single_lock_mass_gives_a_constant_correction_but_is_not_convincing():
    fit = calibrate([(556.3, 100.0), (700.0, 5.0)], [read_ion("Lock mass, 556.2766")])
    assert fit.correct(556.3) == pytest.approx(556.2766, abs=1e-5)
    assert fit.degree == 0 and fit.expected_error is None and not fit.shift.convincing


def test_no_known_ion_in_the_spectrum():
    assert calibrate([(300.0, 1.0)], [read_ion("Lock mass, 556.2766")]) is None


# --- Settings and matrix ---
def test_lists_offered_for_each_ionisation_method():
    assert "CHCA matrix (+)" in reference_sets_for("MALDI", "CHCA", "Positive")
    assert not any("matrix" in name for name in reference_sets_for("Thermal desorption", "CHCA", "Positive"))
    assert reference_sets_for("MALDI", "9-AA", "Negative") == ["Fatty acids (-)", "9-AA matrix (-)"]


def test_matrix_ions_are_flagged():
    def match(mz):
        return Match("x", "", "[M+H]+", mz, mz)
    results = {379.0926: [match(379.0926)], 400.0: [match(400.0)]}
    flag_matrix(results, "CHCA", "Positive", Tolerance(5, "ppm"))
    assert results[379.0926][0].note == "May be the matrix ion CHCA [2M+H]+"
    assert not results[400.0][0].note


def test_isotope_below_the_local_noise_is_not_held_against_a_formula():
    adduct, formula = ADDUCTS["[M+H]+"], "C16H30O2"
    mz = read_ion(f"{formula}, [M+H]+").mz
    main = [(mz, 1000.0), (mz + 1.00336, 175.0)]            # M+2 is expected at about 19
    background = [(240 + 0.1 * i, 60.0) for i in range(300) if abs((240 + 0.1 * i - mz) % 1) > 0.05] + [(300.0, 0.01)]
    def score(peaks):
        return isotope_score(PeakList(peaks), mz, 1000.0, adduct.composition(formula), 1, Tolerance(5, "ppm"))
    assert score(main + background) > 0.98 > score(main + [(300.0, 0.01)])


def test_worked_example_in_the_readme(tmp_path):
    examples = Path(__file__).resolve().parent.parent / "examples"
    library = Library(tmp_path / "library.db")
    library.import_file(examples / "example_compounds.csv")
    peaks = parse_peaks((examples / "simulated_fingermark.csv").read_text())
    adducts, tolerance = [ADDUCTS["[M+H]+"], ADDUCTS["[M+H-H2O]+"]], Tolerance(5, "ppm")
    assert not annotate(peaks, library, adducts, tolerance)
    fit = calibrate(peaks, ions_of(SKIN))
    results = annotate([(float(fit.correct(mz)), i) for mz, i in peaks], library, adducts, tolerance)
    library.close()
    names = {match.name for matches in results.values() for match in matches}
    assert fit.used == 39 and len(names) == 11 and "Ibuprofen" not in names
