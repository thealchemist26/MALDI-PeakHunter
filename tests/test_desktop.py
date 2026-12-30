"""Checks for the downloadable app: where files are kept, the update message, and the text for the release page."""
import sqlite3
import sys
import tkinter as tk
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT), str(ROOT / "packaging")]
import msmatchview as mp
import msmatchview_desktop as desktop
import release_notes
from msmatchview_library import Library


class FakeGitHub:
    def __init__(self, tag=None):
        self.tag = tag

    def get(self, url, timeout):
        if self.tag is None:
            raise OSError("no connection")
        return self

    def raise_for_status(self): pass

    def json(self): return {"tag_name": self.tag}


@pytest.mark.parametrize("tag, expected", [
    ("v1.3.2", None), ("v1.3.1", None), ("v1.3.10", "v1.3.10"), ("v1.4", "v1.4"), ("v2.0.0", "v2.0.0"),
    ("nightly", None), (None, None)])
def test_newer_version(tag, expected):
    assert desktop.newer_version(FakeGitHub(tag), "1.3.2") == expected


def test_equal_versions_written_differently():
    assert desktop.version_number("v2.0") == desktop.version_number("2.0.0")


def test_library_stays_in_the_working_folder_with_python():
    assert desktop.library_path() == Path("my_ms_library.db")


def test_downloaded_app_keeps_the_library_in_the_user_folder(tmp_path, monkeypatch):
    monkeypatch.setattr(desktop, "PACKAGED", True)
    monkeypatch.setattr(desktop.sys, "platform", "win32")
    monkeypatch.setenv("APPDATA", str(tmp_path))
    assert desktop.library_path() == tmp_path / "MSMatchView" / "my_ms_library.db"
    assert (tmp_path / "MSMatchView").is_dir()


def test_import_another_library(tmp_path):
    path = tmp_path / "old" / "my_ms_library.db"
    path.parent.mkdir()
    old = sqlite3.connect(path)  # As made by v1.0
    old.execute("CREATE TABLE compounds (id INTEGER PRIMARY KEY, name TEXT, formula TEXT, precursor_mz REAL, "
                "collision_energy TEXT, peaks_json TEXT)")
    old.executemany("INSERT INTO compounds (name, formula, precursor_mz, collision_energy, peaks_json) "
                    "VALUES (?, ?, ?, ?, ?)", [("Caffeine", "C8H10N4O2", 195.0877, "20", "[[195.0877, 5000]]"),
                                               ("Odd", "??", 100.0, "", "[]")])
    old.commit()
    old.close()
    before = path.read_bytes()
    library = Library(tmp_path / "new.db")
    first, second = library.import_file(path), library.import_file(path)
    caffeine = library.find("caffeine")[0]
    count = library.count()
    library.close()
    assert (first.added, first.skipped, second.added, second.duplicates, count) == (2, 0, 0, 2, 2)
    assert caffeine["peaks_json"] == "[[195.0877, 5000]]" and caffeine["mono_mass"] == pytest.approx(194.0804, abs=1e-4)
    assert path.read_bytes() == before and list(path.parent.iterdir()) == [path]


def test_other_db_files_are_refused(tmp_path):
    (tmp_path / "other.db").write_bytes(b"not a library at all")
    library = Library(tmp_path / "new.db")
    with pytest.raises(ValueError, match="not a compound library"):
        library.import_file(tmp_path / "other.db")
    library.close()


def test_update_bar_and_small_screen(tmp_path):
    try:
        root = tk.Tk()
    except tk.TclError as error:
        pytest.skip(f"no display: {error}")
    app = mp.MassSpecApp(root, tmp_path / "library.db")
    app.session = FakeGitHub("v99.0")
    root.after(100, desktop.check_for_update, app, mp.__version__)
    root.after(1500, root.quit)
    root.mainloop()
    root.update()
    assert app.update_bar.winfo_ismapped()
    assert root.winfo_width() <= root.winfo_screenwidth() and root.winfo_height() <= root.winfo_screenheight()
    app.library.close()
    root.destroy()


def test_readme_describes_this_version():
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert f"v{mp.__version__}" in readme.splitlines()[0]
    assert len(release_notes.changes(readme, mp.__version__)) > 50
