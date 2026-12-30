"""Compound databases that can be added with one click, and the LIPID MAPS online search. No user interface code."""
import csv
import gzip
import html
import re
import tempfile
from dataclasses import dataclass
from pathlib import Path

from msmatchview_core import (Match, PeakList, isotope_score, match_score, monoisotopic_mass,
                              parse_formula)

LMSD_URL = "https://lipidmaps.org/download/files/LMSD_sdf.zip"
CHEBI_URL = "https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/"
CHEMBL_URL = "https://www.ebi.ac.uk/chembl/api/data/"
LIPIDS_URL = "https://lipidmaps.org/rest/moverz/{}/{:.4f}/Neutral/{:.4f}"
CHEMBL_PAGE = 1000


class Cancelled(Exception):
    """The user stopped the download."""


# --- DOWNLOADS ---
def _download(session, url, path, progress, label):
    with session.get(url, stream=True, timeout=60) as response:
        response.raise_for_status()
        total, done = int(response.headers.get("Content-Length") or 0), 0
        with open(path, "wb") as file:
            for block in response.iter_content(1 << 18):
                file.write(block)
                done += len(block)
                size = f"{done / 1e6:.0f} of {total / 1e6:.0f} MB" if total else f"{done / 1e6:.0f} MB"
                progress(f"Downloading {label}: {size}")
    if total and done < total:
        raise OSError(f"The download of {label} stopped early. Please try again.")
    return path


def _plain_text(name):
    return html.unescape(re.sub(r"<[^>]+>", "", name)).strip()


def _rows(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as file:
        yield from csv.DictReader(file, delimiter="\t", quoting=csv.QUOTE_NONE)


def _add_lipid_maps(library, session, folder, progress):
    path = _download(session, LMSD_URL, folder / "LMSD_sdf.zip", progress, "LIPID MAPS")
    return library.import_file(path, lambda n: progress(f"Adding lipids: {n} read")), ""


def _add_chebi(library, session, folder, progress):
    answer = session.get(CHEBI_URL + "README", timeout=30)
    answer.raise_for_status()
    release = re.search(r"ChEBI Release:\s*(\d+)", answer.text)
    paths = {name: _download(session, f"{CHEBI_URL}{name}.tsv.gz", folder / f"{name}.tsv.gz", progress, "ChEBI")
             for name in ("compounds", "chemical_data", "relation", "relation_type")}
    progress("Reading ChEBI...")
    return (library.add_records(chebi_records(paths), "ChEBI", lambda n: progress(f"Adding compounds: {n} read")),
            f"release {release[1]}" if release else "")


def chebi_records(paths):
    """Entries that ChEBI's curators have checked (three stars) and that have an exact formula.

    An ion is left out if ChEBI also has its acid or base, because that is already found as [M+H]+ or [M-H]-.
    What remains are ions such as choline, which have no neutral form.
    """
    checked = {row["id"]: row for row in _rows(paths["compounds"]) if row["stars"] == "3" and not row["parent_id"]}
    acid_base = {row["id"] for row in _rows(paths["relation_type"])
                 if row["code"] in ("is_conjugate_acid_of", "is_conjugate_base_of")}
    has_partner = {i for row in _rows(paths["relation"]) if row["relation_type_id"] in acid_base
                   for i in (row["init_id"], row["final_id"])}
    for row in _rows(paths["chemical_data"]):
        compound, charge = checked.get(row["compound_id"]), row["charge"] or "0"
        if not compound or not _exact(row["formula"]):
            continue
        if charge != "0" and (charge not in ("1", "-1") or row["compound_id"] in has_partner):
            continue
        yield {"name": _plain_text(compound["ascii_name"] or compound["name"]), "formula": row["formula"],
               "charge": charge, "external_id": compound["chebi_accession"], "source": "ChEBI"}


def _exact(formula):
    """False for polymers, mixtures, salts written as parts, and structures with an open R group."""
    try:
        return bool(parse_formula(formula))
    except ValueError:
        return False


def _add_chembl(library, session, folder, progress):
    status = session.get(CHEMBL_URL + "status.json", timeout=30)
    status.raise_for_status()
    molecules, total = [], None
    while total is None or len(molecules) < total:
        progress(f"Downloading drugs: {len(molecules)} of {total or '...'}")
        answer = session.get(CHEMBL_URL + "molecule.json", timeout=120, params={
            "max_phase__gte": 1, "limit": CHEMBL_PAGE, "offset": len(molecules), "order_by": "molecule_chembl_id",
            "only": "molecule_chembl_id,pref_name,molecule_properties,max_phase,molecule_hierarchy"})
        answer.raise_for_status()
        data = answer.json()
        total = data["page_meta"]["total_count"]
        if not data["molecules"]:
            break
        molecules += data["molecules"]
    if len(molecules) < total:
        raise OSError("The download of ChEMBL stopped early. Please try again.")
    return (library.add_records(chembl_records(molecules), "ChEMBL"),
            status.json()["chembl_db_version"].replace("ChEMBL_", "release "))


def chembl_records(molecules):
    """Drugs with a formula. Salts are left out, because ChEMBL lists their active part as well."""
    for molecule in molecules:
        formula = (molecule["molecule_properties"] or {}).get("full_molformula")
        parent = (molecule["molecule_hierarchy"] or {}).get("parent_chembl_id")
        if not formula or parent not in (None, molecule["molecule_chembl_id"]):
            continue
        approved = float(molecule["max_phase"] or 0) >= 4
        name = molecule["pref_name"] or molecule["molecule_chembl_id"]
        yield {"name": name.capitalize() if name.isupper() and len(name) > 4 else name, "formula": formula,
               "compound_class": "Approved drug" if approved else "Drug in clinical trials",
               "external_id": molecule["molecule_chembl_id"], "source": "ChEMBL"}


# --- FINGERMARK LIST ---
def fingermark_records():
    """Compounds of the kinds reported in fingermarks, with the chain lengths that are likely for skin lipids."""
    def entry(name, formula, kind):
        return {"name": name, "formula": formula, "compound_class": kind, "source": "Fingermark list"}

    def lipids(kind, carbons, double_bonds, formula):
        for c in carbons:
            for u in double_bonds:
                yield entry(f"{kind[0]} {c}:{u}", formula(c, 2 * u), kind[1])

    yield from lipids(("FA", "Fatty acid"), range(8, 27), range(3), lambda c, h: f"C{c}H{2 * c - h}O2")
    yield from lipids(("WE", "Wax ester"), range(26, 45), range(3), lambda c, h: f"C{c}H{2 * c - h}O2")
    yield from lipids(("MG", "Monoacylglycerol"), range(12, 21), range(2), lambda c, h: f"C{c + 3}H{2 * c + 6 - h}O4")
    yield from lipids(("DG", "Diacylglycerol"), range(26, 41), range(4), lambda c, h: f"C{c + 3}H{2 * c + 4 - h}O5")
    yield from lipids(("TG", "Triacylglycerol"), range(36, 57), range(4), lambda c, h: f"C{c + 3}H{2 * c + 2 - h}O6")
    yield from lipids(("CE", "Cholesteryl ester"), range(14, 27), range(2),
                      lambda c, h: f"C{c + 27}H{2 * c + 44 - h}O2")
    for kind, compounds in {
        "Squalene and its oxidation products": {
            "Squalene": "C30H50", "Squalene +O": "C30H50O", "Squalene +2O": "C30H50O2", "Squalene +3O": "C30H50O3",
            "Squalene +4O": "C30H50O4"},
        "Sterol or vitamin": {
            "Cholesterol": "C27H46O", "7-Dehydrocholesterol": "C27H44O", "7-Ketocholesterol": "C27H44O2",
            "Vitamin E": "C29H50O2", "Riboflavin": "C17H20N4O6"},
        "Amino acid": {
            "Glycine": "C2H5NO2", "Alanine": "C3H7NO2", "Serine": "C3H7NO3", "Proline": "C5H9NO2", "Valine": "C5H11NO2",
            "Threonine": "C4H9NO3", "Leucine or isoleucine": "C6H13NO2", "Asparagine": "C4H8N2O3",
            "Ornithine": "C5H12N2O2", "Aspartic acid": "C4H7NO4", "Lysine": "C6H14N2O2", "Glutamine": "C5H10N2O3",
            "Glutamic acid": "C5H9NO4", "Methionine": "C5H11NO2S", "Histidine": "C6H9N3O2",
            "Phenylalanine": "C9H11NO2", "Arginine": "C6H14N4O2", "Citrulline": "C6H13N3O3", "Tyrosine": "C9H11NO3",
            "Tryptophan": "C11H12N2O2"},
        "Sweat": {
            "Lactic acid": "C3H6O3", "Urea": "CH4N2O", "Uric acid": "C5H4N4O3", "Creatinine": "C4H7N3O",
            "Urocanic acid": "C6H6N2O2"},
        "From contact or use": {
            "Nicotine": "C10H14N2", "Cotinine": "C10H12N2O", "Caffeine": "C8H10N4O2", "Palmitamide": "C16H33NO",
            "Oleamide": "C18H35NO", "Stearamide": "C18H37NO", "Erucamide": "C22H43NO", "Octocrylene": "C24H27NO2",
            "Avobenzone": "C20H22O3", "Octinoxate": "C18H26O3", "Octisalate": "C15H22O3",
            "Dibutyl phthalate": "C16H22O4", "DEHP": "C24H38O4"},
    }.items():
        for name, formula in compounds.items():
            yield entry(name, formula, kind)


def _add_fingermarks(library, session, folder, progress):
    return library.add_records(fingermark_records(), "Fingermark list"), ""


@dataclass(frozen=True)
class Database:
    source: str      # As saved with each compound
    title: str
    holds: str
    terms: str
    page: str
    add: object      # (library, session, folder, progress) -> (ImportResult, version)


DATABASES = (
    Database("Fingermark list", "Fingermark list",
             "350 lipids, amino acids and other compounds of the kinds reported in fingermarks. Built in.",
             "Part of MSMatchView", "https://serval.unil.ch/resource/serval:BIB_23499A5D2E12.P001/REF", _add_fingermarks),
    Database("LIPID MAPS", "LIPID MAPS", "About 50,000 lipids. 22 MB.", "CC BY 4.0",
             "https://www.lipidmaps.org/databases/lmsd", _add_lipid_maps),
    Database("ChEMBL", "Drugs from ChEMBL",
             "About 11,000 approved drugs and drugs in clinical trials. Takes a minute or two.", "CC BY-SA 3.0",
             "https://www.ebi.ac.uk/chembl/", _add_chembl),
    Database("ChEBI", "ChEBI", "About 40,000 checked small molecules, metabolites and drugs. 17 MB.", "CC BY 4.0",
             "https://www.ebi.ac.uk/chebi/", _add_chebi),
)


def add_database(database, library, session, progress):
    """Download a database and add its new compounds. If anything fails, the library stays as it was."""
    with tempfile.TemporaryDirectory() as folder:
        result, version = database.add(library, session, Path(folder), progress)
    if not result.added and not result.duplicates:
        raise ValueError(f"{database.title} sent no usable compounds")
    library.set_version(database.source, version)
    return result


# --- LIPID MAPS ONLINE ---
def read_lipids(text):
    """Rows of a LIPID MAPS mass search, as dictionaries by column."""
    lines = [line for line in text.splitlines() if "\t" in line]
    if not lines or not lines[0].startswith("Input m/z"):
        raise ValueError("LIPID MAPS sent an answer that could not be read")
    columns = [name.strip() for name in lines[0].split("\t")]
    return [dict(zip(columns, (html.unescape(value.strip()) for value in line.split("\t")))) for line in lines[1:]]


def search_lipid_maps(session, mz, adduct, tolerance, peaks=()):
    """Lipids that fit one peak, best first. Lipids of the same formula share one Match.

    Searches the known lipids (LMSD) and the lipid species that LIPID MAPS generates by calculation (COMP_DB).
    """
    window = tolerance.at(mz)
    neutral = adduct.neutral_mass(mz)
    width = window * max(abs(adduct.charge), 1) / adduct.molecules
    found = {}
    for database in ("COMP_DB", "LMSD"):
        # The service rounds to four decimals, so ask for slightly more and check the exact mass here
        response = session.get(LIPIDS_URL.format(database, neutral, width + 2e-4), timeout=60)
        response.raise_for_status()
        for row in read_lipids(response.text):
            formula = row.get("Formula", "")
            if _exact(formula) and abs(adduct.mz(monoisotopic_mass(formula)) - mz) <= window:
                entry = found.setdefault(formula, {"COMP_DB": [], "LMSD": [], "class": []})
                entry[database].append(row["Name"])
                if row.get("Main class"):
                    entry["class"].append(re.sub(r"\s*\[\w+\]$", "", row["Main class"]))
    observed = PeakList(peaks)
    intensity = dict(observed.peaks).get(mz, 0)
    matches = []
    for formula, entry in found.items():
        composition = adduct.composition(formula)
        if composition is None:
            continue
        names = entry["COMP_DB"] or entry["LMSD"]
        name = min(names, key=lambda n: (len(n), n))
        others = sorted({*entry["COMP_DB"], *entry["LMSD"]} - {name})
        classes = entry["class"]
        match = Match(name, formula, adduct.name, mz, adduct.mz(monoisotopic_mass(formula)), source="LIPID MAPS online",
                      compound_class=max(sorted(set(classes)), key=classes.count) if classes else "",
                      isomers=tuple(others))
        if not entry["LMSD"]:
            match.note = "Calculated species, not in the list of known lipids"
        match.isotopes = isotope_score(observed, mz, intensity, composition, adduct.charge, tolerance)
        match.score = match_score(match, tolerance)
        matches.append(match)
    return sorted(matches, key=lambda match: (-match.score, match.name))
