"""Formula masses, adducts, isotope patterns and peak annotation. No user interface code."""
import math
import re
from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from msmatchview_isotopes import ISOTOPES

ELECTRON_MASS = 0.000548579909

# Labelled atoms, written as in C15[13C]3H34O5
ISOTOPES = {**ISOTOPES, **{f"[{round(mass)}{element}]": [(mass, 1.0)]
                           for element, isotopes in ISOTOPES.items() if element != "D" for mass, _ in isotopes}}
MONOISOTOPIC = {element: max(isotopes, key=lambda i: i[1])[0] for element, isotopes in ISOTOPES.items()}

_TOKEN = re.compile(r"([A-Z][a-z]?|\[\d+[A-Z][a-z]?\])(\d*)|(\()|(\))(\d*)")


@lru_cache(maxsize=100_000)
def _parse(formula):
    text = formula.replace(" ", "")
    stack, position = [{}], 0
    while position < len(text):
        token = _TOKEN.match(text, position)
        if not token:
            raise ValueError(f"Cannot read the formula {formula!r}")
        element, count, opened, closed, repeat = token.groups()
        if element:
            if element not in ISOTOPES:
                raise ValueError(f"Unknown element {element} in {formula!r}")
            stack[-1][element] = stack[-1].get(element, 0) + int(count or 1)
        elif opened:
            stack.append({})
        else:
            if len(stack) == 1:
                raise ValueError(f"Unmatched bracket in {formula!r}")
            for name, number in stack.pop().items():
                stack[-1][name] = stack[-1].get(name, 0) + number * int(repeat or 1)
        position = token.end()
    if len(stack) != 1 or not any(stack[0].values()):
        raise ValueError(f"Cannot read the formula {formula!r}")
    return tuple(sorted(stack[0].items()))


def parse_formula(formula):
    """Element counts of a neutral formula such as C6H12O6 or Ca(OH)2. Raises ValueError if it is not one."""
    return dict(_parse(formula or ""))


def monoisotopic_mass(formula):
    return sum(MONOISOTOPIC[element] * count for element, count in parse_formula(formula).items())


@dataclass(frozen=True)
class Adduct:
    name: str
    gain: str = ""
    loss: str = ""
    charge: int = 1       # 0 for a neutral mass
    molecules: int = 1

    @property
    def shift(self):
        """Mass added to the molecules, without the electrons that the charge removes or adds."""
        gained = monoisotopic_mass(self.gain) if self.gain else 0.0
        lost = monoisotopic_mass(self.loss) if self.loss else 0.0
        return gained - lost - self.charge * ELECTRON_MASS

    def mz(self, neutral_mass):
        return (self.molecules * neutral_mass + self.shift) / max(abs(self.charge), 1)

    def neutral_mass(self, mz):
        return (mz * max(abs(self.charge), 1) - self.shift) / self.molecules

    def composition(self, formula):
        """Element counts of the ion, or None if the molecule lacks the atoms that the adduct removes."""
        ion = {element: count * self.molecules for element, count in parse_formula(formula).items()}
        for element, count in (parse_formula(self.gain) if self.gain else {}).items():
            ion[element] = ion.get(element, 0) + count
        for element, count in (parse_formula(self.loss) if self.loss else {}).items():
            ion[element] = ion.get(element, 0) - count
        return None if min(ion.values()) < 0 else ion


ADDUCTS = {adduct.name: adduct for adduct in (
    Adduct("[M+H]+", "H"),
    Adduct("[M+Na]+", "Na"),
    Adduct("[M+K]+", "K"),
    Adduct("[M+NH4]+", "NH4"),
    Adduct("[M+H-H2O]+", "H", "H2O"),
    Adduct("[M+2Na-H]+", "Na2", "H"),
    Adduct("[M+Na+K-H]+", "NaK", "H"),
    Adduct("[M+2K-H]+", "K2", "H"),
    Adduct("[M]+", ""),
    Adduct("[M-H]+", "", "H"),
    Adduct("[2M+H]+", "H", molecules=2),
    Adduct("[M-H]-", "", "H", charge=-1),
    Adduct("[M+Cl]-", "Cl", charge=-1),
    Adduct("[M-H-H2O]-", "", "H3O", charge=-1),
    Adduct("[M+Na-2H]-", "Na", "H2", charge=-1),
    Adduct("[M+K-2H]-", "K", "H2", charge=-1),
    Adduct("[M]-", "", charge=-1),
    Adduct("[2M-H]-", "", "H", charge=-1, molecules=2),
    Adduct("Neutral (M)", charge=0),
)}


def ion_name(charge):
    """[M]+, [M]2+ or [M]- for an ion with a fixed charge."""
    return f"[M]{abs(charge) if abs(charge) > 1 else ''}{'+' if charge > 0 else '-'}"


def ion_formula(formula, charge):
    """C5H14NO+ for choline. Without a charge, the formula as it is."""
    if not charge:
        return formula or ""
    return f"{formula}{'+' if charge > 0 else '-'}{abs(charge) if abs(charge) > 1 else ''}"


def adducts_for(polarity):
    sign = 1 if polarity == "Positive" else -1
    return [adduct for adduct in ADDUCTS.values() if adduct.charge * sign > 0]


@lru_cache(maxsize=100_000)
def _pattern(composition, size):
    total = {0: 1.0}
    for element, count in composition:
        main = round(MONOISOTOPIC[element])
        unit = {round(mass) - main: abundance for mass, abundance in ISOTOPES[element]}
        while count:  # Exponentiation by squaring
            if count & 1:
                total = _combine(total, unit)
            unit = _combine(unit, unit)
            count >>= 1
    return tuple(total.get(offset, 0.0) / total[0] for offset in range(size))


def _combine(first, second):
    result = {}
    for a, p in first.items():
        for b, q in second.items():
            if p * q > 1e-12:
                result[a + b] = result.get(a + b, 0.0) + p * q
    return result


def isotope_pattern(composition, size=4):
    """Expected intensity of M, M+1, M+2... relative to the monoisotopic peak M."""
    return _pattern(tuple(sorted(composition.items())), size)


@dataclass(frozen=True)
class Tolerance:
    value: float
    unit: str = "Da"

    def at(self, mz):
        return mz * self.value / 1e6 if self.unit == "ppm" else self.value


DENSE = 100  # Peaks within 30 m/z that mark a list as unfiltered


class PeakList:
    """Peaks as (m/z, intensity) pairs, sorted by m/z."""

    def __init__(self, peaks):
        self.peaks = sorted(peaks)
        self.mzs = [mz for mz, _ in self.peaks]
        self.weakest = min((intensity for _, intensity in self.peaks if intensity > 0), default=0.0)
        self._floors = {}

    def floor(self, mz):
        """Intensity below which a peak may be missing from the list.

        This is the weakest peak, or the local noise level in a dense, unfiltered list.
        """
        region = round(mz / 10)
        if region not in self._floors:
            low, high = bisect_left(self.mzs, region * 10 - 15), bisect_right(self.mzs, region * 10 + 15)
            near = sorted(i for _, i in self.peaks[low:high] if i > 0)
            self._floors[region] = near[len(near) // 4] if len(near) >= DENSE else self.weakest
        return self._floors[region]

    def intensity_between(self, low, high):
        return sum(i for _, i in self.peaks[bisect_left(self.mzs, low):bisect_right(self.mzs, high)])


# Isotopes one nucleon apart differ by 0.997 (15N) to 1.0034 (13C); 34S, 37Cl, 41K and 81Br fall between.
ISOTOPE_STEP = (0.997, 1.0034)


def isotope_score(peaks, mz, intensity, composition, charge, tolerance):
    """Agreement of the M+1 to M+3 peaks with the formula: 1 is perfect, 0 is none.

    A missing isotope peak counts fully against the formula. A peak that is too strong counts half,
    because another compound may overlap it. A missing peak is ignored if it was expected to be weaker
    than the weakest peak or the local noise. Returns None if that leaves nothing to compare.
    """
    if intensity <= 0 or not charge:
        return None
    difference = largest = 0.0
    window, floor = tolerance.at(mz), peaks.floor(mz)
    for offset, relative in enumerate(isotope_pattern(composition)[1:], 1):
        expected = intensity * relative
        low, high = (offset * step / abs(charge) for step in ISOTOPE_STEP)
        observed = peaks.intensity_between(mz + low - window, mz + high + window)
        if expected < floor and not observed:
            continue
        difference += expected - observed if observed < expected else (observed - expected) / 2
        largest += max(observed, expected)
    return 1 - difference / largest if largest else None


def isotope_parent(peaks, mz, intensity, tolerance):
    """m/z of a peak that this one could be the 13C isotope of, or None."""
    if intensity <= 0:
        return None
    window = tolerance.at(mz)
    target = mz - 1.00335483507
    low, high = bisect_left(peaks.mzs, target - window), bisect_right(peaks.mzs, target + window)
    # A CH2 chain is about the most carbon that a molecule of this mass can hold.
    most = 1.2 * (mz / 14.01565) * 0.0107 / 0.9893
    parents = [(abs(p - target), p) for p, i in peaks.peaks[low:high] if i > 0 and intensity <= i * most]
    return min(parents)[1] if parents else None


@dataclass
class Match:
    name: str
    formula: str
    adduct: str
    observed_mz: float
    calculated_mz: float
    source: str = "Local"
    compound_class: str = ""
    identifier: str = ""
    isomers: tuple = ()        # Names of the other compounds with this formula
    isotopes: object = None    # 0 to 1, or None if not judged
    score: float = 0.0
    support: tuple = ()        # Other adducts of the same formula in the spectrum
    note: str = ""

    @property
    def ppm(self):
        return (self.observed_mz - self.calculated_mz) / self.calculated_mz * 1e6


def match_score(match, tolerance):
    """0 to 100, for ordering candidates. It is not a probability.

    The mass part falls from 1 for no error to 0.5 at the edge of the tolerance. When isotopes were
    judged, the score is the average of the two parts.
    """
    window = tolerance.at(match.observed_mz)
    error = abs(match.observed_mz - match.calculated_mz) / window if window else 0.0
    mass = 1 - 0.5 * min(error, 1.0)
    return 100 * (mass if match.isotopes is None else (mass + match.isotopes) / 2)


def annotate(peaks, library, adducts, tolerance, use_isotopes=True, min_relative_intensity=0.0, per_peak=5, only=None):
    """Search every peak against the library. Returns {peak m/z: [Match, ...]}, best match first.

    Compounds with the same formula cannot be told apart by mass, so they share one Match. With `only`, just the
    peak at that m/z is searched.
    """
    peaks = PeakList(peaks)
    strongest = max((i for _, i in peaks.peaks), default=0.0)
    names = {adduct.name for adduct in adducts}
    results, adducts_seen = {}, {}
    for mz, intensity in peaks.peaks:
        if intensity < strongest * min_relative_intensity / 100 or only not in (None, mz):
            continue
        window = tolerance.at(mz)
        groups = {}  # (formula or compound, adduct): (calculated m/z, ion composition, charge, rows)
        for adduct in adducts:
            for row in library.by_mass(adduct.neutral_mass(mz - window), adduct.neutral_mass(mz + window)):
                key = (row["formula"] or row["id"], adduct.name)
                if key not in groups:
                    composition = adduct.composition(row["formula"]) if row["formula"] else {}
                    if composition is None:
                        continue
                    groups[key] = (adduct.mz(row["mono_mass"]), composition, adduct.charge, [])
                groups[key][3].append(row)
        for row in library.by_precursor(mz - window, mz + window):
            saved = row["adduct"] or ""
            if row["charge"]:  # Such as choline: only at its own m/z, whichever adducts were chosen
                if any(adduct.charge * row["charge"] > 0 for adduct in adducts):
                    key = (ion_formula(row["formula"], row["charge"]), saved)
                    groups.setdefault(key, (row["precursor_mz"], parse_formula(row["formula"]), row["charge"], []))[3].append(row)
                continue
            if saved and saved not in names:
                continue
            formula = row["formula"] or row["id"]
            if any(key[0] == formula and saved in ("", key[1]) for key in groups):
                continue
            groups[formula, saved or "saved m/z"] = (row["precursor_mz"], {}, 0, [row])
        if not groups:
            continue

        parent = isotope_parent(peaks, mz, intensity, tolerance)
        for (formula, adduct_name), (calculated, composition, charge, rows) in groups.items():
            match = _group_match(rows, adduct_name, mz, calculated)
            if use_isotopes and composition:
                match.isotopes = isotope_score(peaks, mz, intensity, composition, charge, tolerance)
            match.score = match_score(match, tolerance)
            if parent:
                match.note = f"May be the 13C isotope of {parent:.4f}"
            adducts_seen.setdefault(formula, set()).add(adduct_name)
            results.setdefault(mz, []).append((formula, match))

    for mz, found in results.items():
        for formula, match in found:
            match.support = tuple(sorted(adducts_seen[formula] - {match.adduct}))
        found.sort(key=lambda item: (-item[1].score, -len(item[1].support), item[1].name))
        results[mz] = [match for _, match in found[:per_peak]]
    return results


# Shifts in Da for the chance estimate. They avoid the differences between common formulas,
# such as CH4 for O (0.0364) and NH2 for O (0.0238), and those of 13C, 15N and 34S isotopes.
CHANCE_SHIFTS = (-0.047, -0.043, -0.031, -0.029, -0.0175, 0.0175, 0.029, 0.031, 0.043, 0.047)


def chance_matches(mzs, library, adducts, tolerance):
    """How many of these peaks match the library, and how many would by chance.

    All peaks are moved by a small mass that no longer fits their true formulas, and matched again. This is
    repeated with ten shifts. Returns {None: (matching, by chance), adduct: (matching, by chance)...}, where None
    stands for all adducts together, or returns None if the tolerance is so
    wide that a moved peak could still reach its true formula.
    """
    mzs = np.sort(np.asarray(mzs, float))
    if not len(mzs) or 2 * max(tolerance.at(float(np.median(mzs))), 0) > min(map(abs, CHANCE_SHIFTS)):
        return None
    neutral, ions = library.masses()
    everything = np.sort([mass for mass, _ in neutral])
    with_oxygen = np.sort([mass for mass, oxygen in neutral if oxygen])
    names = {adduct.name for adduct in adducts}
    signs = {adduct.charge > 0 for adduct in adducts}
    own = np.sort([mz for mz, name in ions if name in names or not name or
                   (name.startswith("[M]") and name.endswith(("+", "-")) and name.endswith("+") in signs)])
    window = mzs * tolerance.value / 1e6 if tolerance.unit == "ppm" else np.full(len(mzs), tolerance.value)
    counts = {name: [] for name in (None, *(adduct.name for adduct in adducts))}  # One number for each shift

    def hits(masses, low, high):
        return np.searchsorted(masses, high, "right") > np.searchsorted(masses, low, "left")

    for shift in (0.0, *CHANCE_SHIFTS):
        moved = mzs + shift
        matched = hits(own, moved - window, moved + window)
        for adduct in adducts:
            masses = with_oxygen if "O" in adduct.loss else everything
            found = hits(masses, adduct.neutral_mass(moved - window), adduct.neutral_mass(moved + window))
            counts[adduct.name].append(int(found.sum()))
            matched |= found
        counts[None].append(int(matched.sum()))
    return {name: (found[0], sum(found[1:]) / len(CHANCE_SHIFTS)) for name, found in counts.items()}


def _group_match(rows, adduct, observed, calculated):
    """One Match for compounds of the same formula, named by their shared short name if they have one."""
    first = min(rows, key=lambda row: (len(row["name"]), row["name"].lower()))  # Common names are short
    short = {row["abbreviation"] for row in rows}
    name = short.pop() if len(rows) > 1 and len(short) == 1 and rows[0]["abbreviation"] else first["name"]
    others = sorted({row["name"] for row in rows} - {name})
    return Match(name, ion_formula(first["formula"], first["charge"]), adduct, observed, calculated, isomers=tuple(others),
                 compound_class=first["compound_class"] or "", identifier=first["external_id"] or "")


def parse_peaks(text):
    """Read `m/z, intensity` lines. Lines that do not start with a number, such as headers, are skipped."""
    peaks = []
    for line in text.splitlines():
        parts = [part for part in re.split(r"[\s,;]+", line.strip()) if part]
        try:
            mz = float(parts[0])
            intensity = float(parts[1]) if len(parts) > 1 else 0.0
        except (IndexError, ValueError):
            continue
        if math.isfinite(mz) and math.isfinite(intensity) and mz > 0:
            peaks.append((mz, intensity))
    return peaks
