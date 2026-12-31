# 🧪 MSMatchView v1.4 (beta)

*Formerly MALDI PeakHunter.*

![Python](https://img.shields.io/badge/Python-3.8%2B-blue?style=for-the-badge&logo=python&logoColor=white)
![Platform](https://img.shields.io/badge/Platform-Windows%20%7C%20Linux%20%7C%20macOS-lightgrey?style=for-the-badge)
![License](https://img.shields.io/badge/License-MIT-green?style=for-the-badge)

**MSMatchView** is a specialized, Python-based desktop application designed for mass spectrometry analysis, with settings for MALDI, DESI, ESI and thermal desorption data. It streamlines the workflow of visualizing mass spectra, searching PubChem, LIPID MAPS, ChEBI and ChEMBL for compounds that fit, and managing a local spectral library.

## Download for Windows

### [Download MSMatchView (beta)](https://github.com/thealchemist26/MSMatchView/releases/latest/download/MSMatchView-Setup.exe)

1. Open the downloaded file and follow the steps. You don't need Python or an administrator password.
2. Open **MSMatchView** from the Start menu.
3. No data to hand? Choose **Help > Try the Example** for a simulated fingermark spectrum.

It needs 64-bit Windows 10 or 11. If you can't install software on your computer, download the [portable version](https://github.com/thealchemist26/MSMatchView/releases/latest/download/MSMatchView-portable.zip), unzip it and open `MSMatchView.exe`. On Mac or Linux, [run it with Python](#-getting-started).

#### Windows warning

Windows may say **"Windows protected your PC"**, because this app is new and is not signed yet. Click **More info**, then **Run anyway**. If there is no **Run anyway** button, your organisation or the Smart App Control setting in Windows 11 blocks unsigned apps. Ask your IT team, or [run it with Python](#-getting-started). Download MSMatchView only from this page.

#### Good to know

* **This is a beta.** Check important results, and please [report problems](https://github.com/thealchemist26/MSMatchView/issues).
* **Your library** is kept in your own user folder (**Help > Where Is My Library?**), so updating or uninstalling does not remove it. To bring in a library from an earlier version, click **Manage Library**, then **Import**, and choose your old `my_ms_library.db`.
* **Internet use:** when it opens, MSMatchView asks GitHub whether there is a newer version. Online searches send the mass you search for to PubChem or LIPID MAPS. **Get Databases** downloads from LIPID MAPS and EMBL-EBI. Your spectra and library stay on your computer.

---

It bridges the gap between raw `m/z` data and chemical identification, offering real-time structure fetching, adduct calculations, and instrument-specific tolerance settings.

---

## 🎬 Demo

![Demo of MSMatchView](docs/msmatchview-demo.gif)

*Recorded with a simulated spectrum. Try it yourself with the [worked example](#worked-example).*

## 🆕 What's new in v1.4

**New**

* **Get Databases.** Add LIPID MAPS (about 50,000 lipids), ChEBI (40,000 checked small molecules), drugs from ChEMBL (11,000) or a built-in fingermark list (350) with one click. Searching them needs no internet.
* **Choose which lists to search** in **Annotate All Peaks**. A list that fits your sample gives fewer false matches.
* **Chance matches.** After annotating, the software tells you how many peaks would match by chance, in total and for each adduct.
* **LIPID MAPS online search.** Choose above the plot whether a click on a peak searches PubChem, LIPID MAPS or your own library.
* **Ions with a fixed charge**, such as choline, are found at their own m/z. Write the formula as `C5H14NO+`.

**Fixed**

* **PubChem results are in a more useful order.** They were sorted by mass error, which cannot separate compounds of the same formula, so caffeine came 84th for its own peak. They are now sorted by number of papers, and 20 are shown instead of 5.
* PubChem results no longer include salts, labelled compounds, or ions that cannot form the chosen adduct.
* **A click on a peak now warns about a shared mass shift**, as Annotate All Peaks already did. Without recalibration, the example spectrum gives wrong compounds.

## What was new in v1.3.2

**New**

* **Windows download.** Install MSMatchView and open it from the Start menu, without Python.
* **Update message.** When a newer version is out, a bar at the top of the window links to it.
* **Try the Example**, in the new **Help** menu, opens a simulated spectrum and its compound list.
* **Import another library.** **Manage Library > Import** now accepts a `my_ms_library.db` file, with its saved spectra.

**Fixed**

* The window and its left panel now fit a laptop screen.

Matching and calculations have not changed.

## What was new in v1.3.1

* **New name.** MALDI PeakHunter is now MSMatchView, because it handles more than MALDI data. Start it with `python msmatchview.py`. Nothing else has changed.
* **Your library is kept.** The software still uses `my_ms_library.db` in the folder you start it from. If you download MSMatchView into a new folder, copy that file there first.

## What was new in v1.3

**New**

* **Recalibrate.** Known background ions, or your own lock masses, are used to correct the mass scale. A plot shows the error before you apply it.
* **Warning for a shared mass shift.** Before annotating, the software checks whether known ions share an error that is larger than half your tolerance, and offers to recalibrate.
* **Mass Error Calculator.** Exact m/z with the electron mass, and errors in ppm and mDa for a list of ions, with mean, standard deviation and RMS. It notices a reference m/z that leaves out the electron mass.
* **Settings by ionisation method.** MALDI, DESI or ESI, and thermal desorption select suitable adducts and known ions.
* **Matrix ions are flagged** for seven common MALDI matrices, when you choose yours.
* `[M-H]+` is a new adduct.

**Fixed**

* Plotting a second spectrum, or the same one again, failed with an error.
* In unfiltered peak lists, an isotope peak hidden in the noise counted against the correct formula. The local noise level is now used.

## 🗂 Version history

| Version | File | Changes |
| --- | --- | --- |
| v1.4 | `msmatchview.py` | Database downloads, choice of lists, chance matches, LIPID MAPS online search, ions with a fixed charge, and better PubChem ranking |
| v1.3.2 | [`older_versions/v1.3.2`](older_versions/v1.3.2) | Windows download, update message, example in the Help menu, and import of another library |
| v1.3.1 | [`older_versions/v1.3.1`](older_versions/v1.3.1) | Renamed from MALDI PeakHunter to MSMatchView |
| v1.3 | [`older_versions/v1.3`](older_versions/v1.3) | Recalibration, Mass Error Calculator, settings by ionisation method, matrix ion flags, and the fixes listed above |
| v1.2 | [`older_versions/v1.2`](older_versions/v1.2) | Annotate All Peaks, negative mode, isotope check, library manager with CSV, TSV and SDF import. PubChem errors are no longer shown as "No matches found" |
| v1.1 | [`older_versions/maldi_peakhunter_v1.1.py`](older_versions/maldi_peakhunter_v1.1.py) | Corrected the `[M+Na]+`, `[M+K]+` and `[M+NH4]+` masses (about 1.4 ppm at m/z 400), ranked up to 1,000 PubChem compounds instead of 40, added **Add to Local DB** |
| v1.0 | [`older_versions/maldi_peakhunter_v1.0.py`](older_versions/maldi_peakhunter_v1.0.py) | First version (was `Code v1`) |

## 🚀 Getting started

On Windows, use the [download](#download-for-windows). To run MSMatchView with Python instead, on any system:

```bash
pip install -r requirements.txt
python msmatchview.py
```

Keep the `msmatchview_*.py` files in the same folder. On Linux you may also need `python3-tk`.

**Annotate a peak list**

1. Choose **File > Get Databases** and add the lists that fit your samples, or import your own in **Manage Library**.
2. Paste a peak list as `m/z, intensity`, or click **Load Peak List**.
3. Choose the ionisation method, and the matrix for MALDI.
4. Set the tolerance, click **Annotate All Peaks**, and choose the ion mode, adducts and lists.

Your library from v1.2 works as it is. From v1.0 or v1.1 it is upgraded when first opened, and a copy is kept as `my_ms_library_backup_before_v1.2.db`.

**Search one peak:** click **Generate Plot**, choose PubChem, LIPID MAPS online or My library above the plot, then click a peak. The search uses the adduct chosen on the left.

### Databases

**File > Get Databases** adds these to your library. You can update or remove each one, and your own compounds stay.

| List | Suits | Licence |
| --- | --- | --- |
| Fingermark list | Fingermarks and skin: fatty acids, wax esters, glycerides, squalene, amino acids and common contaminants. Built in, from the classes in [this review](https://serval.unil.ch/resource/serval:BIB_23499A5D2E12.P001/REF) | Part of MSMatchView |
| [LIPID MAPS](https://www.lipidmaps.org/databases/lmsd) | Lipids | CC BY 4.0 |
| [ChEMBL](https://www.ebi.ac.uk/chembl/) | Approved drugs and drugs in clinical trials. Drugs of abuse and metabolites may be missing | CC BY-SA 3.0 |
| [ChEBI](https://www.ebi.ac.uk/chebi/) | Metabolites, drugs and other small molecules, checked by its curators | CC BY 4.0 |

Please cite the databases you use. Their release or date is shown in the window.

### Recalibrating a spectrum

1. Click **Recalibrate** and choose the list of known ions that fits your sample. You can edit it, or type your own lock masses as `name, exact m/z` or `name, formula, adduct`.
2. Check the plot. The points should follow one smooth curve.
3. Click **Apply to Spectrum**. Plots, searches and exports then use the corrected m/z. The peaks in the text box stay as measured, and the results show both values.

![Recalibration](docs/recalibrate.png)

*Simulated data.*

* The correction is a constant, or a straight, quadratic or cubic curve, depending on how many ions are found and how well each curve predicts an ion left out of the fit.
* Outside the range of the known ions, the correction at the nearest end is used. Masses there are less certain.
* The software warns you when unrelated peaks could agree as well by chance. Ions that are not in your sample give a wrong correction, so choose the list with care.
* The correction belongs to one spectrum. It ends when you load or paste another.

### Worked example

The `examples` folder holds a simulated fingermark peak list, made to read 22 to 45 ppm too low, and a list of 20 compounds. It is not measured data.

1. In **Manage Library**, import `examples/example_compounds.csv`.
2. Click **Load Peak List** and open `examples/simulated_fingermark.csv`.
3. Set the ionisation to **Thermal desorption** and the tolerance to 5 ppm.
4. Click **Annotate All Peaks**, then **Annotate**. The software warns that known ions read about 41 ppm too low. Choose **Yes**.
5. Click **Apply to Spectrum**, then annotate again.

You should now get 11 matches, which are the 11 compounds put into the spectrum. Without the recalibration there are none at 5 ppm. If your library holds other lists, choose only `example_compounds`, or you get further matches.

### Mass Error Calculator

Write one ion a line as `name, formula, adduct, measured m/z, reference m/z`. The name and the reference are optional. Ion formulas such as `C6H8N3O+` need no adduct. The electron mass (0.55 mDa) is 2.8 ppm at m/z 195, so it matters for high-resolution data.

### Compound lists you can import

* **LIPID MAPS without internet on your computer:** bring the SDF zip from [LIPID MAPS](https://www.lipidmaps.org/databases/lmsd/download) and import it as it is.
* **Your own CSV or TSV:** the first row names the columns. `name` is required, with a `formula`, `mass` or `precursor_mz`. `class`, `adduct`, `id` and `short name` are optional.

The full LIPID MAPS file of November 2026 gives 50,046 compounds. Its 605 entries without a formula or mass are skipped. Labelled atoms can be written as `[13C]`.

Records that cannot be read are skipped and counted, and compounds already in the library are not added twice.

### Reading the results

* **Chance matches** are counted by moving all peaks by ten small masses, where they no longer fit their true formulas, and matching again. In the worked example, 29 peaks match the fingermark list and about 2 would by chance, so most matches are likely to have the right formula. If the two numbers are close, use a smaller list, fewer adducts or a tighter tolerance.
* **Papers** is the number of publications that PubChem links to a compound. A well-known compound is more likely, but your sample may hold a rare one.
* **Isotopes (%)** is the agreement with the expected pattern. A missing isotope peak counts fully against a formula, and one that is too strong counts half, because another compound may overlap it. It is empty when the peaks are too weak to judge. Turn it off for deisotoped lists.
* **Score** runs from 0 to 100 and orders the candidates by mass error and isotopes. It is not a probability.
* **Other adducts** lists further adducts of the same formula found in the spectrum, which supports the match.

Mass and isotopes suggest a formula. They do not identify a compound, so confirm important results with MS/MS or a standard.

---

## 📸 Screenshots

**Annotate All Peaks with the fingermark list and the chance estimate, on simulated data (v1.4)**

![Matches and chance matches](docs/chance_matches.png)

**Get Databases (v1.4)**

![Get Databases](docs/get_databases.png)

**Annotate All Peaks, on simulated data (v1.2)**

![Annotated peak list](docs/annotate_all_peaks.png)

The pictures below show v1.0.

| **Main Interface** | **Structure View** |
|:---:|:---:|
| <img alt="Main Interface" src="https://github.com/user-attachments/assets/616cae72-c82a-4551-a87b-ccad8d9d2e9b" width="100%"> | <img alt="Structure View" src="https://github.com/user-attachments/assets/edf75d29-37bb-494d-a3c9-91c175ae1ad4" width="100%"> |
| *Interactive plotting and PubChem search* | *Chemical structure preview and local DB* |

### Interface & Plotting

| **Main Spectrum View** | **Peak Selection & Zoom** |
|:---:|:---:|
| <img alt="Main Spectrum View" src="https://github.com/user-attachments/assets/0645aad6-4120-408b-8e61-a67edd3768b1" width="100%"> | <img alt="Peak Selection" src="https://github.com/user-attachments/assets/6a54b06c-24a5-49fa-beb2-355977d05ffd" width="100%"> |
| *Overview of the main window with a plotted spectrum.* | *Zooming in and selecting a specific peak for analysis.* |

### Database & Results

| **PubChem Search Results** | **Local Database Manager** |
|:---:|:---:|
| <img alt="PubChem Results" src="https://github.com/user-attachments/assets/106aa636-f6ba-473f-b28e-f2517e5cc520" width="100%"> | <img alt="Database Manager" src="https://github.com/user-attachments/assets/a41cf317-8bbf-448c-b56c-a1a9a95d1219" width="100%"> |
| *Viewing search results and corresponding chemical structure.* | *Managing the local SQLite compound library.* |

---

## 🌟 Key Features

### 📊 Interactive Visualization
* **Stem Plotting:** visualizes mass spectra using `Matplotlib`.
* **Zoom & Pick:** Interactive zooming and peak picking. Click any peak to instantly trigger a database search.
* **Dynamic Labeling:** Automatically labels the most intense peaks within the current zoom view.

### 🔍 Dual-Engine Search
1.  **PubChem API Integration:** Real-time searching of the NCBI PubChem database.
    * Fetches Monoisotopic Mass, Name, Formula, and 2D Structure.
    * **Smart Filtering:** Filter results by class (Lipids, Peptides, Metabolites, Drugs, etc.).
    * **Adduct Handling:** Automatically calculates neutral mass for 18 adducts in positive and negative mode.
2.  **Local Library (SQLite):**
    * Build your own proprietary database, or import one.
    * Annotate every peak at once, with an isotope check.
    * Add, edit, delete, import and export compounds in the library manager.
    * Save the current spectrum with a compound.

### 🛠 Laboratory Workflow Tools
* **Recalibration** on known ions or lock masses.
* **Mass Error Calculator** with electron mass correction.
* **Instrument Presets:** One-click tolerance settings for common instruments:
    * MALDI MRT (High Res)
    * Cyclic IMS
    * Synapt G2/G2-Si
    * Standard TOF
* **Data Export:** Export analyzed results to `.csv` for further processing in Excel or R.
* **Structure Viewer:** Fetches and displays the 2D chemical structure of selected compounds.

---

## 🧩 Logic Flow



```mermaid
graph TD
    A[Input Spectrum List] --> R[Optional Recalibration]
    R --> B{Select Action}
    B -->|Generate Plot| C[Interactive Matplotlib Graph]
    B -->|Search or Annotate All| D[Adduct Calculation]
    D --> E{Source?}
    
    E -->|PubChem| F[REST API Call]
    F --> G[Filter by Class/PPM]
    G --> H[Display Results]
    
    E -->|Local DB| I[SQLite Query]
    I --> L[Isotope Check and Score]
    L --> H
    
    H --> J[Select Result]
    J --> K[Fetch 2D Structure]
```

---

## 📦 Making a new download

GitHub builds the Windows download, so there is nothing to do by hand:

1. Change `__version__` in `msmatchview.py`, the title of this README, and add a "What's new" section for that version.
2. Merge into `main`. GitHub runs the tests, packs the app, installs it and works through the example in the real window.
3. If all of that passes, the new version appears under [Releases](https://github.com/thealchemist26/MSMatchView/releases), and the download link above gives the new one.

The files are in [`packaging`](packaging) and [`.github/workflows`](.github/workflows).
