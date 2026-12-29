"""Writes simulated_fingermark.csv, a made-up peak list with a known mass error. Not measured data."""
import csv
import random
import sys
from pathlib import Path

FOLDER = Path(__file__).resolve().parent
sys.path.insert(0, str(FOLDER.parent))
from msmatchview_calibration import REFERENCE_SETS, read_ions
from msmatchview_core import ADDUCTS, isotope_pattern, monoisotopic_mass


def mass_error(mz):
    """ppm, from about -22 at low m/z to -45 at m/z 460."""
    return -45 + 1.5e-4 * (mz - 460) ** 2


def main():
    rng = random.Random(3)
    peaks = [(ion.mz, rng.uniform(3000, 20000)) for ion in read_ions(REFERENCE_SETS["Skin and fingermark ions (+)"][1])[0]]
    with open(FOLDER / "example_compounds.csv", encoding="utf-8") as file:
        compounds = [row for row in csv.DictReader(file) if row["in_example"] == "yes"]
    for compound in compounds:
        adduct = ADDUCTS[compound["adduct"]]
        mz, height = adduct.mz(monoisotopic_mass(compound["formula"])), rng.uniform(8000, 60000)
        for offset, relative in enumerate(isotope_pattern(adduct.composition(compound["formula"]), 3)):
            peaks.append((mz + offset * 1.00336, height * relative * rng.uniform(0.95, 1.05)))
    peaks += [(rng.uniform(60, 640), rng.uniform(30, 400)) for _ in range(500)]
    with open(FOLDER / "simulated_fingermark.csv", "w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["m/z", "intensity"])
        for mz, intensity in sorted(peaks):
            if intensity >= 30:
                writer.writerow([f"{mz * (1 + (mass_error(mz) + rng.gauss(0, 1)) * 1e-6):.5f}", f"{intensity:.0f}"])


if __name__ == "__main__":
    main()
