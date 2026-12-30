# Packs MSMatchView with Python into one folder. Run from the repository folder:
#   pyinstaller packaging/msmatchview.spec
from pathlib import Path

root = Path(SPECPATH).parent

a = Analysis(
    [str(root / "msmatchview.py")],
    pathex=[str(root)],
    datas=[(str(root / "examples" / "*.csv"), "examples"), (str(root / "packaging" / "icon.png"), "packaging"),
           (str(root / "LICENSE"), ".")],
    hiddenimports=["PIL._tkinter_finder"],
    excludes=["pytest", "IPython", "PyQt5", "PyQt6", "PySide6", "scipy", "pandas"],
)
exe = EXE(PYZ(a.pure), a.scripts, exclude_binaries=True, name="MSMatchView", console=False, upx=False,
          icon=str(root / "packaging" / "icon.ico"))
COLLECT(exe, a.binaries, a.datas, name="MSMatchView", upx=False)
