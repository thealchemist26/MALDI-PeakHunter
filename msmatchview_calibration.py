"""Mass errors, known background ions and recalibration. No user interface code."""
import math
import re
from bisect import bisect_left, bisect_right
from dataclasses import dataclass

import numpy as np

from msmatchview_core import ADDUCTS, ELECTRON_MASS, monoisotopic_mass

SEARCH_WINDOW = 100.0   # ppm, how far off the known ions are looked for
CLUSTER = 20.0          # ppm, spread within which errors count as one shared shift
FIT_WINDOW = 15.0       # ppm, distance from the curve at which a peak is still taken
CONVINCING = 0.001      # Highest probability of a chance agreement that is still trusted
# Known ions needed for a constant, straight, quadratic and cubic error curve
IONS_FOR_DEGREE = (1, 6, 10, 15)


# --- IONS WRITTEN AS TEXT ---
@dataclass(frozen=True)
class Ion:
    name: str
    mz: float
    charge: int = 1          # 0 if unknown, because only an m/z was given
    numbers: tuple = ()      # Further numbers on the line
    electron_checked: bool = True   # False if the m/z was typed in, not calculated


def ion_mz(formula, adduct=None):
    """(m/z, charge) of a neutral formula with an adduct, or of an ion formula such as C15H13ClN3+.

    Several charges are written with a caret, as in C20H26^2+, because C20H262+ would be ambiguous.
    """
    if adduct:
        if adduct.composition(formula) is None:
            raise ValueError(f"{formula} cannot form {adduct.name}")
        return adduct.mz(monoisotopic_mass(formula)), adduct.charge
    ion = re.fullmatch(r"(.+?)(?:\^(\d+))?([+-])", formula.replace(" ", ""))
    if not ion:
        raise ValueError(f"{formula} needs an adduct, or a charge such as {formula}+")
    charge = int(ion[2] or 1) * (1 if ion[3] == "+" else -1)
    if not charge:
        raise ValueError(f"{formula} has no charge")
    return (monoisotopic_mass(ion[1]) - charge * ELECTRON_MASS) / abs(charge), charge


def read_ion(line, measured=False):
    """Read `name, formula, adduct, numbers`. The name is optional.

    With `measured`, the first number is the measured m/z and is kept in `numbers`. Without a formula,
    the next number is taken as the exact m/z of the ion.
    """
    texts, numbers, adduct = [], [], None
    for part in (part.strip() for part in re.split(r"[,;\t]", line)):
        if not part:
            continue
        if part in ADDUCTS:
            adduct = ADDUCTS[part]
            continue
        try:
            number = float(part)
        except ValueError:
            texts.append(part)
            continue
        if not (math.isfinite(number) and number > 0):
            raise ValueError(f"{part} is not a valid m/z")
        numbers.append(number)
    if measured and not numbers:
        raise ValueError("The measured m/z is missing")
    if len(texts) > 2:
        raise ValueError("Too many text columns")

    own = 1 if measured else 0  # Position of a typed exact m/z
    if texts and (len(texts) == 2 or adduct or len(numbers) <= own):
        mz, charge = ion_mz(texts[-1], adduct)
        return Ion(texts[0], mz, charge, tuple(numbers))
    if len(numbers) <= own:
        raise ValueError("A formula or an exact m/z is missing")
    if texts:
        try:  # `formula+, measured, reference` has no name
            mz, charge = ion_mz(texts[0])
            return Ion(texts[0], mz, charge, tuple(numbers))
        except ValueError:
            pass
    return Ion(texts[0] if texts else f"m/z {numbers[own]:g}", numbers[own], 0,
               tuple(numbers[:own]), electron_checked=False)


def read_ions(text, measured=False):
    """(ions, problems) of a list with one ion a line. Empty lines and lines that start with # are skipped."""
    ions, problems = [], []
    for number, line in enumerate(text.splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        try:
            ions.append(read_ion(line, measured))
        except ValueError as error:
            problems.append(f"Line {number}: {error}")
    return ions, problems


# --- MASS ERROR CALCULATOR ---
@dataclass(frozen=True)
class MassError:
    ion: Ion
    measured: float
    note: str = ""

    @property
    def mda(self):
        return (self.measured - self.ion.mz) * 1e3

    @property
    def ppm(self):
        return (self.measured - self.ion.mz) / self.ion.mz * 1e6


def mass_error(ion):
    """Error of an ion read with `measured=True`. A reference m/z on the line is checked for the electron mass."""
    measured, *reference = ion.numbers
    note = "" if ion.electron_checked else "Exact m/z taken as typed"
    if reference and ion.charge:
        missed = ion.charge * ELECTRON_MASS / abs(ion.charge)
        difference = reference[0] - ion.mz
        if abs(difference) <= 1.5e-4:
            note = "Reference m/z is correct"
        elif abs(difference - missed) <= 1.5e-4:
            note = "Reference m/z leaves out the electron mass"
        elif abs(difference + missed) <= 1.5e-4:
            note = "Reference m/z has the electron correction in the wrong direction"
        else:
            note = f"Reference m/z differs by {difference * 1e3:+.2f} mDa"
    return MassError(ion, measured, note)


def summarise(errors):
    """Mean, standard deviation (None for one value) and RMS of a list of numbers."""
    mean = sum(errors) / len(errors)
    spread = math.sqrt(sum((e - mean) ** 2 for e in errors) / (len(errors) - 1)) if len(errors) > 1 else None
    return mean, spread, math.sqrt(sum(e * e for e in errors) / len(errors))


# --- KNOWN BACKGROUND IONS ---
MATRICES = {
    "CHCA": "C10H7NO3", "DHB": "C7H6O4", "Sinapinic acid": "C11H12O5", "DHAP": "C8H8O3",
    "9-AA": "C13H10N2", "DAN": "C10H10N2", "Norharmane": "C11H8N2",
}


def _matrix(name, polarity):
    """Ions of a matrix. The dimers are the ones seen most often."""
    formula = MATRICES[name]
    if polarity == "Positive":
        adducts = ["[M+H]+", "[M+Na]+", "[M+K]+", "[M+2Na-H]+", "[M+Na+K-H]+", "[M+2K-H]+", "[M]+", "[2M+H]+"]
        if "O" in formula:
            adducts.append("[M+H-H2O]+")
    else:
        adducts = ["[M-H]-", "[M+Na-2H]-", "[M+K-2H]-", "[2M-H]-"]
    lines = [f"{name} {adduct}, {formula}, {adduct}" for adduct in adducts]
    if name == "CHCA":
        lines += ["CHCA [M+H-CO2]+, C9H8NO+", "CHCA [2M+Na]+, C20H14N2O6Na+", "CHCA [2M+K]+, C20H14N2O6K+"] \
            if polarity == "Positive" else ["CHCA [M-H-CO2]-, C9H6NO-"]
    if name == "DHB":
        lines += ["DHB [2M+H-2H2O]+, C14H9O6+"] if polarity == "Positive" else ["DHB [M-H-CO2]-, C6H5O2-"]
    return "\n".join(lines)


def _skin():
    lines = [f"C{c}H{h}+, C{c}H{h}+" for c, h in (
        (5, 9), (6, 9), (6, 11), (7, 11), (7, 13), (8, 11), (8, 13), (9, 13), (9, 15), (10, 15), (10, 17), (11, 17),
        (12, 19), (13, 21), (14, 23), (15, 25), (16, 25))]
    lines += [f"{name}, {formula}, [M+H]+" for name, formula in (
        ("Phthalate fragment", "C8H4O3"), ("Tridecylamine", "C13H29N"), ("Tetradecylamine", "C14H31N"),
        ("Hexadecylamine", "C16H35N"), ("FA 16:1", "C16H30O2"), ("DEHP", "C24H38O4"),
        ("Dehydrosqualene", "C30H48"), ("Squalene", "C30H50"), ("Squalene +O -2H", "C30H48O"),
        ("Squalene +O", "C30H50O"), ("Squalene +2O", "C30H50O2"))]
    lines.append("Cholesterol, C27H46O, [M+H-H2O]+")
    lines += [f"Wax ester {c}:1, C{c}H{2 * c - 2}O2, [M+H]+" for c in range(30, 40)]
    return "\n".join(lines)


def _contaminants():
    lines = [f"Polysiloxane {n}, C{2 * n}H{6 * n}O{n}Si{n}, [M+H]+" for n in range(4, 11)]
    lines += [f"PEG {n}, C{2 * n}H{4 * n + 2}O{n + 1}, [M+H]+" for n in range(4, 15)]
    lines += ["Phthalate fragment, C8H4O3, [M+H]+", "Dibutyl phthalate, C16H22O4, [M+H]+",
              "DEHP, C24H38O4, [M+H]+", "DEHP, C24H38O4, [M+Na]+", "Oleamide, C18H35NO, [M+H]+",
              "Erucamide, C22H43NO, [M+H]+", "Tributyl phosphate, C12H27O4P, [M+H]+"]
    return "\n".join(lines)


def _fatty_acids():
    chains = [(c, 0) for c in range(12, 25)] + [(16, 1), (18, 1), (18, 2), (20, 4), (20, 3), (22, 6), (22, 5), (22, 4)]
    return "\n".join(f"FA {c}:{u}, C{c}H{2 * (c - u)}O2, [M-H]-" for c, u in chains)


# Name: (polarity, list as text)
REFERENCE_SETS = {
    "Skin and fingermark ions (+)": ("Positive", _skin()),
    "Common contaminants (+)": ("Positive", _contaminants()),
    "Fatty acids (-)": ("Negative", _fatty_acids()),
    **{f"{name} matrix ({sign})": (polarity, _matrix(name, polarity))
       for name in MATRICES for sign, polarity in (("+", "Positive"), ("-", "Negative"))},
}


# --- SETTINGS BY IONISATION METHOD ---
@dataclass(frozen=True)
class Ionisation:
    adducts: dict            # Adducts selected at the start, by polarity
    uses_matrix: bool = False


NEGATIVE = ("[M-H]-", "[M+Cl]-")
IONISATION = {
    "MALDI": Ionisation({"Positive": ("[M+H]+", "[M+Na]+", "[M+K]+"), "Negative": NEGATIVE}, uses_matrix=True),
    "DESI or ESI": Ionisation({"Positive": ("[M+H]+", "[M+Na]+", "[M+K]+"), "Negative": NEGATIVE}),
    "Thermal desorption": Ionisation({"Positive": ("[M+H]+", "[M+H-H2O]+"), "Negative": ("[M-H]-",)}),
}


def reference_sets_for(ionisation, matrix, polarity):
    """Names of the lists that fit the experiment: its own matrix, and the general ones."""
    own = f"{matrix} matrix ({'+' if polarity == 'Positive' else '-'})"
    return [name for name, (sign, _) in REFERENCE_SETS.items() if sign == polarity and
            ("matrix" not in name or (IONISATION[ionisation].uses_matrix and name == own))]


def flag_matrix(results, matrix, polarity, tolerance):
    """Add a note to matches whose peak could also be an ion of the matrix."""
    sign = "+" if polarity == "Positive" else "-"
    ions = sorted(read_ions(REFERENCE_SETS[f"{matrix} matrix ({sign})"][1])[0], key=lambda ion: ion.mz)
    for mz, matches in results.items():
        near = [ion for ion in ions if abs(ion.mz - mz) <= tolerance.at(mz)]
        if near:
            note = f"May be the matrix ion {min(near, key=lambda ion: abs(ion.mz - mz)).name}"
            for match in matches:
                match.note = f"{match.note}. {note}" if match.note else note


# --- RECALIBRATION ---
@dataclass(frozen=True)
class Shift:
    """Mass error that the known ions share."""
    ppm: float
    agreeing: int
    found: int               # Known ions that have any peak in the search window
    chance: float            # Probability that unrelated peaks would agree this well

    @property
    def convincing(self):
        return self.chance <= CONVINCING


class _Peaks:
    def __init__(self, peaks):
        self.peaks = sorted(peaks)
        self.mzs = [mz for mz, _ in self.peaks]

    def strongest(self, mz, centre, window):
        """m/z of the strongest peak whose error against `mz` is within `centre` ± `window` ppm, or None."""
        low = bisect_left(self.mzs, mz * (1 + (centre - window) * 1e-6))
        high = bisect_right(self.mzs, mz * (1 + (centre + window) * 1e-6))
        target = mz * (1 + centre * 1e-6)
        return max(self.peaks[low:high], key=lambda p: (p[1], -abs(p[0] - target)), default=(None,))[0]


def _ppm(measured, exact):
    return (measured - exact) / exact * 1e6


def find_shift(peaks, ions, window=SEARCH_WINDOW):
    """The mass error shared by most known ions, or None if none of them has a peak.

    Each ion contributes its strongest peak within the search window. Unrelated peaks would have errors
    spread evenly over that window, which gives the probability of a chance agreement.
    """
    peaks = peaks if isinstance(peaks, _Peaks) else _Peaks(peaks)
    found = {}  # One vote for each peak, even if two ions claim it
    for ion in ions:
        mz = peaks.strongest(ion.mz, 0, window)
        if mz is not None:
            error = _ppm(mz, ion.mz)
            if mz not in found or abs(error) < abs(found[mz]):
                found[mz] = error
    errors = sorted(found.values())
    if not errors:
        return None
    clusters = [errors[i:bisect_right(errors, start + CLUSTER)] for i, start in enumerate(errors)]
    best = max(clusters, key=lambda c: (len(c), c[0] - c[-1]))
    n, k, p = len(errors), len(best), min(CLUSTER / (2 * window), 1.0)
    tail = sum(math.comb(n - 1, j) * p ** j * (1 - p) ** (n - 1 - j) for j in range(k - 1, n))
    return Shift(float(np.median(best)), k, n, min(n * tail, 1.0))


@dataclass(frozen=True)
class CalibrationPoint:
    ion: Ion
    measured: float
    ppm: float               # Error before the correction
    residual: float          # Error after it
    used: bool


@dataclass(frozen=True)
class Calibration:
    coefficients: tuple      # Of the error in ppm against scaled m/z, highest power first
    low: float               # The curve is held constant outside the known ions
    high: float
    points: tuple
    shift: Shift
    expected_error: object   # RMS error of known ions left out of the fit, in ppm. None if it cannot be tested
    name: str = ""

    def error(self, mz):
        """Mass error in ppm at a measured m/z."""
        return np.polyval(self.coefficients, _scaled(np.clip(mz, self.low, self.high), self.low, self.high))

    def correct(self, mz):
        return mz / (1 + self.error(mz) * 1e-6)

    @property
    def used(self):
        return sum(point.used for point in self.points)

    @property
    def degree(self):
        return len(self.coefficients) - 1


def _scaled(mz, low, high):
    return (np.asarray(mz, float) - (low + high) / 2) / max((high - low) / 2, 1e-9)


def _left_out_rms(x, y, degree):
    """RMS error for each point, predicted by the curve through the others."""
    design = np.vander(x, degree + 1)
    hat = np.einsum("ij,ji->i", design, np.linalg.pinv(design))
    residual = y - np.polyval(np.polyfit(x, y, degree), x)
    return float(np.sqrt(np.mean((residual / np.maximum(1 - hat, 1e-6)) ** 2)))


def _best_curve(x, y):
    """Coefficients and left-out error. A higher degree has to predict clearly better."""
    if len(x) < 3:
        return np.array([np.mean(y)]), None
    best = None
    for degree, needed in enumerate(IONS_FOR_DEGREE):
        if len(x) < needed:
            break
        rms = _left_out_rms(x, y, degree)
        if best is None or rms < 0.95 * best[1]:
            best = (degree, rms)
    return np.polyfit(x, y, best[0]), best[1]


def calibrate(peaks, ions, window=SEARCH_WINDOW, name=""):
    """Fit the mass error against m/z on known ions. Returns None if none of them has a peak.

    The shared shift is found first. Peaks near it are then fitted, and the curve is used to look for
    ions that were missed because the error changes with m/z. Outliers are left out.
    """
    peaks = _Peaks(peaks)
    shift = find_shift(peaks, ions, window)
    if shift is None:
        return None
    curve, low, high, previous = np.array([shift.ppm]), 0.0, 1.0, None

    def at(mz):
        return float(np.polyval(curve, _scaled(min(max(mz, low), high), low, high)))

    for _ in range(20):
        taken = {}
        for ion in ions:
            mz = peaks.strongest(ion.mz, at(ion.mz), FIT_WINDOW)
            if mz is not None:
                off = abs(_ppm(mz, ion.mz) - at(ion.mz))
                if mz not in taken or off < taken[mz][0]:
                    taken[mz] = (off, ion)
        mzs = np.array(sorted(taken))
        errors = np.array([_ppm(mz, taken[mz][1].mz) for mz in mzs])
        if not len(mzs):
            return None
        keep = np.ones(len(mzs), bool)
        for _ in range(10):
            low, high = mzs[keep].min(), mzs[keep].max()
            curve, expected = _best_curve(_scaled(mzs[keep], low, high), errors[keep])
            residuals = errors - np.array([at(mz) for mz in mzs])
            spread = 1.4826 * np.median(np.abs(residuals[keep]))
            fresh = np.abs(residuals) <= max(3.5 * spread, 3.0)
            if not fresh.any() or (fresh == keep).all():
                break
            keep = fresh
        state = (tuple(mzs), tuple(keep))
        if state == previous:
            break
        previous = state

    points = tuple(CalibrationPoint(taken[mz][1], float(mz), float(e), float(r), bool(k))
                   for mz, e, r, k in zip(mzs, errors, residuals, keep))
    return Calibration(tuple(float(c) for c in curve), float(low), float(high), points, shift, expected, name)


def detect_shift(peaks, set_names, window=SEARCH_WINDOW):
    """(name of the list, Shift) with the clearest agreement among several lists, or None."""
    peaks = _Peaks(peaks)
    shifts = [(name, find_shift(peaks, read_ions(REFERENCE_SETS[name][1])[0], window)) for name in set_names]
    shifts = [(name, shift) for name, shift in shifts if shift]
    return min(shifts, key=lambda item: (item[1].chance, -item[1].agreeing)) if shifts else None
