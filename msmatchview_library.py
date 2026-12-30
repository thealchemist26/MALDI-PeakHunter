"""The local compound library: an SQLite file with import, export, editing and mass search."""
import csv
import io
import math
import shutil
import sqlite3
import tempfile
import threading
import zipfile
from pathlib import Path

from msmatchview_core import monoisotopic_mass

FIELDS = ("name", "abbreviation", "formula", "mono_mass", "compound_class", "adduct", "precursor_mz",
          "collision_energy", "external_id", "source", "smiles", "inchikey", "notes")
ADDED_IN_V1_2 = {"mono_mass": "REAL", "abbreviation": "TEXT", "compound_class": "TEXT", "adduct": "TEXT",
                 "external_id": "TEXT", "source": "TEXT", "smiles": "TEXT", "inchikey": "TEXT", "notes": "TEXT"}
SCHEMA_VERSION = 2

# Column and SDF field names, in order of preference, compared without case, spaces or punctuation.
ALIASES = {
    "name": ("name", "commonname", "genericname", "chebiname", "compoundname", "compound", "title",
             "systematicname", "abbreviation"),
    "abbreviation": ("abbreviation", "abbrev", "shortname"),
    "formula": ("formula", "molecularformula", "chemicalformula", "jchemformula", "formulae"),
    "mono_mass": ("monomass", "monoisotopicmass", "exactmass", "monisotopicmolecularweight", "neutralmass", "mass"),
    "compound_class": ("compoundclass", "class", "mainclass", "category", "superclass"),
    "adduct": ("adduct", "precursortype", "iontype"),
    "precursor_mz": ("precursormz", "mz"),
    "collision_energy": ("collisionenergy", "ce"),
    "external_id": ("externalid", "lmid", "hmdbid", "databaseid", "chebiid", "accession", "id", "cid"),
    "source": ("source", "databasename", "database"),
    "smiles": ("smiles",),
    "inchikey": ("inchikey",),
    "notes": ("notes", "comment"),
}


# The database that a file's identifier field belongs to
DATABASES = {"lmid": "LIPID MAPS", "hmdbid": "HMDB", "chebiid": "ChEBI"}


class ImportResult:
    def __init__(self):
        self.added = self.duplicates = self.skipped = 0
        self.reasons = []  # The first few, to show the user

    def skip(self, record, reason):
        self.skipped += 1
        if len(self.reasons) < 10:
            self.reasons.append(f"Record {record}: {reason}")


def clean_record(record):
    """Check one compound and fill in its mass. Raises ValueError with a reason if it cannot be used."""
    clean = {field: str(record.get(field) or "").strip() for field in FIELDS}
    if not clean["name"]:
        raise ValueError("no name")
    for field in ("mono_mass", "precursor_mz"):
        try:
            clean[field] = float(clean[field]) if clean[field] else None
        except ValueError:
            raise ValueError(f"{clean[field]!r} is not a number") from None
        if clean[field] is not None and not (math.isfinite(clean[field]) and clean[field] > 0):
            raise ValueError("masses must be above 0")
    if clean["formula"]:
        clean["mono_mass"] = monoisotopic_mass(clean["formula"])
    if clean["mono_mass"] is None and clean["precursor_mz"] is None:
        raise ValueError("no formula, mass or precursor m/z")
    return clean


def read_library(path):
    """Read the compounds and saved spectra of another library. The file itself is not changed."""
    with open(path, "rb") as file:
        if file.read(16) != b"SQLite format 3\0":
            raise ValueError("This .db file is not a compound library")
    with tempfile.TemporaryDirectory() as folder:
        copy = Library(shutil.copy2(path, folder))  # Opening the copy upgrades libraries from v1.0 and v1.1
        try:
            return [dict(row) for row in copy._all("SELECT * FROM compounds")]
        finally:
            copy.close()


class Library:
    def __init__(self, path="my_ms_library.db"):
        self.path = Path(path)
        self.lock = threading.RLock()
        self.conn = sqlite3.connect(self.path, check_same_thread=False)
        self.conn.row_factory = sqlite3.Row
        self._prepare()

    def close(self):
        self.conn.close()

    def _prepare(self):
        version = self.conn.execute("PRAGMA user_version").fetchone()[0]
        columns = {row["name"] for row in self.conn.execute("PRAGMA table_info(compounds)")}
        if columns and version < SCHEMA_VERSION:
            backup = self.path.with_name(self.path.stem + "_backup_before_v1.2" + self.path.suffix)
            if not backup.exists():
                shutil.copy2(self.path, backup)
        with self.conn:
            self.conn.execute(
                "CREATE TABLE IF NOT EXISTS compounds (id INTEGER PRIMARY KEY, name TEXT, formula TEXT, "
                "precursor_mz REAL, collision_energy TEXT, peaks_json TEXT)")
            for column, kind in ADDED_IN_V1_2.items():
                if column not in columns:
                    self.conn.execute(f"ALTER TABLE compounds ADD COLUMN {column} {kind}")
            self.conn.execute("CREATE INDEX IF NOT EXISTS by_mass ON compounds (mono_mass)")
            self.conn.execute("CREATE INDEX IF NOT EXISTS by_precursor ON compounds (precursor_mz)")
            # Entries saved by v1.1 have a formula but no mass.
            for row in self.conn.execute(
                    "SELECT id, formula FROM compounds WHERE mono_mass IS NULL AND formula != ''").fetchall():
                try:
                    mass = monoisotopic_mass(row["formula"])
                except ValueError:
                    self.conn.execute("UPDATE compounds SET formula = '', notes = ? WHERE id = ?",
                                      (f"Formula could not be read: {row['formula']}", row["id"]))
                else:
                    self.conn.execute("UPDATE compounds SET mono_mass = ? WHERE id = ?", (mass, row["id"]))
            self.conn.execute(f"PRAGMA user_version = {SCHEMA_VERSION}")

    # --- Search ---
    def by_mass(self, low, high):
        return self._all("SELECT * FROM compounds WHERE mono_mass BETWEEN ? AND ?", (low, high))

    def by_precursor(self, low, high):
        return self._all("SELECT * FROM compounds WHERE precursor_mz BETWEEN ? AND ?", (low, high))

    def find(self, text="", limit=500):
        pattern = "%" + text.replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_") + "%"
        return self._all(
            "SELECT * FROM compounds WHERE name LIKE ? ESCAPE '\\' OR abbreviation LIKE ? ESCAPE '\\' "
            "OR formula LIKE ? ESCAPE '\\' OR compound_class LIKE ? ESCAPE '\\' OR external_id LIKE ? ESCAPE '\\' "
            "ORDER BY name COLLATE NOCASE LIMIT ?", (pattern,) * 5 + (limit,))

    def get(self, compound_id):
        rows = self._all("SELECT * FROM compounds WHERE id = ?", (compound_id,))
        return rows[0] if rows else None

    def count(self):
        return self._all("SELECT COUNT(*) AS total FROM compounds")[0]["total"]

    def _all(self, sql, values=()):
        with self.lock:
            return self.conn.execute(sql, values).fetchall()

    # --- Editing ---
    def add(self, record, peaks_json=None):
        clean = clean_record(record)
        with self.lock, self.conn:
            return self._insert(clean, peaks_json)

    def _insert(self, clean, peaks_json=None):
        columns = FIELDS + ("peaks_json",)
        return self.conn.execute(
            f"INSERT INTO compounds ({', '.join(columns)}) VALUES ({', '.join('?' * len(columns))})",
            [clean[field] for field in FIELDS] + [peaks_json]).lastrowid

    def update(self, compound_id, record):
        """Change the given fields and keep the others."""
        current = self.get(compound_id)
        merged = {field: current[field] for field in FIELDS}
        merged.update(record)
        if "formula" in record and not record["formula"] and current["formula"] and "mono_mass" not in record:
            merged["mono_mass"] = None  # It came from the formula that was removed
        clean = clean_record(merged)
        with self.lock, self.conn:
            self.conn.execute(f"UPDATE compounds SET {', '.join(f'{field} = ?' for field in FIELDS)} WHERE id = ?",
                              [clean[field] for field in FIELDS] + [compound_id])

    def delete(self, compound_ids):
        with self.lock, self.conn:
            self.conn.executemany("DELETE FROM compounds WHERE id = ?", [(i,) for i in compound_ids])

    # --- Import and export ---
    def import_file(self, path, progress=None):
        """Add the compounds in a CSV, TSV, TXT or SDF file, in a zip that holds one of them, or in another library (.db).

        Records that cannot be used are skipped and counted. If the file cannot be read to its end,
        nothing is added.
        """
        path = Path(path)
        if path.suffix.lower() == ".db":
            return self._add_all(read_library(path), "User", progress)
        if path.suffix.lower() == ".zip":
            with zipfile.ZipFile(path) as archive:
                names = [n for n in archive.namelist()
                         if Path(n).suffix.lower() in (".sdf", ".csv", ".tsv", ".txt") and not n.startswith("__MACOSX")]
                if len(names) != 1:
                    raise ValueError("The zip must hold exactly one .sdf, .csv, .tsv or .txt file")
                with archive.open(names[0]) as file:
                    return self._import(file, names[0], progress)
        with open(path, "rb") as file:
            return self._import(file, path.name, progress)

    def _import(self, binary, filename, progress):
        text = io.TextIOWrapper(binary, encoding="utf-8-sig", errors="replace", newline="")
        records = read_sdf(text) if filename.lower().endswith(".sdf") else read_table(text)
        return self._add_all(records, Path(filename).stem, progress)

    def _add_all(self, records, default_source, progress):
        result = ImportResult()
        with self.lock, self.conn:  # One transaction: an error undoes the whole import
            seen_ids, seen_names = set(), set()
            for row in self.conn.execute("SELECT source, external_id, name, formula, mono_mass, precursor_mz, adduct "
                                         "FROM compounds"):
                self._remember(row, seen_ids, seen_names)
            for number, record in enumerate(records, 1):
                try:
                    record["source"] = record.get("source") or default_source
                    clean = clean_record(record)
                except ValueError as error:
                    result.skip(number, error)
                    continue
                if self._remember(clean, seen_ids, seen_names):
                    self._insert(clean, record.get("peaks_json"))
                    result.added += 1
                else:
                    result.duplicates += 1
                if progress and number % 1000 == 0:
                    progress(number)
        return result

    @staticmethod
    def _remember(row, seen_ids, seen_names):
        """Record a compound as seen. Returns False if it already was."""
        ion = (row["adduct"] or "", round(row["precursor_mz"] or 0, 4))
        if row["external_id"]:
            key, seen = (row["source"], row["external_id"]) + ion, seen_ids
        else:
            key = ((row["name"] or "").lower(), row["formula"] or "", round(row["mono_mass"] or 0, 4)) + ion
            seen = seen_names
        if key in seen:
            return False
        seen.add(key)
        return True

    def export_csv(self, path):
        rows = self._all("SELECT * FROM compounds ORDER BY id")
        with open(path, "w", newline="", encoding="utf-8-sig") as file:
            writer = csv.writer(file)
            writer.writerow(FIELDS)
            writer.writerows([row[field] for field in FIELDS] for row in rows)
        return len(rows)


def _plain(name):
    return "".join(c for c in name.lower() if c.isalnum())


def _to_record(values):
    """Map a file's own field names to library fields."""
    plain = {}
    for name, value in values.items():
        if name and value and str(value).strip() not in ("", "-"):  # LIPID MAPS writes - for no value
            plain.setdefault(_plain(name), str(value).strip())
    record = {field: next((plain[a] for a in aliases if a in plain), "") for field, aliases in ALIASES.items()}
    if not record["source"]:
        record["source"] = next((name for field, name in DATABASES.items() if field in plain), "")
    return record


def read_table(file):
    """Compounds in a CSV or TSV file with a header row."""
    header = file.readline()
    if not header.strip():
        raise ValueError("The file is empty")
    delimiter = max("\t;,", key=header.count)
    names = next(csv.reader([header], delimiter=delimiter))
    known = {alias for aliases in ALIASES.values() for alias in aliases}
    if not any(_plain(name) in ALIASES["name"] for name in names):
        raise ValueError("The first row must name the columns, including one called name")
    if not {_plain(name) for name in names} & (known - set(ALIASES["name"])):
        raise ValueError("The file needs a formula, mass or m/z column")
    for row in csv.DictReader(file, fieldnames=names, delimiter=delimiter):
        row.pop(None, None)  # Values beyond the last named column
        yield _to_record(row)


def read_sdf(file):
    """Compounds in an SDF file, one record at a time."""
    values, field, started = {}, None, False
    for line in file:
        line = line.rstrip("\r\n")
        if line.startswith("$$$$"):
            yield _to_record(values)
            values, field, started = {}, None, False
        elif line.startswith(">") and "<" in line:
            field = line[line.index("<") + 1:line.rindex(">")] if line.rindex(">") > line.index("<") else None
            started = True
        elif field and line.strip():
            values.setdefault(field, line.strip())
        elif not line.strip():
            field = None
    if started:
        yield _to_record(values)
