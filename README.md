# 🧪 MALDI PeakHunter v1.2

![Python](https://img.shields.io/badge/Python-3.8%2B-blue?style=for-the-badge&logo=python&logoColor=white)
![Platform](https://img.shields.io/badge/Platform-Windows%20%7C%20Linux%20%7C%20macOS-lightgrey?style=for-the-badge)
![License](https://img.shields.io/badge/License-MIT-green?style=for-the-badge)

**MALDI PeakHunter** is a specialized, Python-based desktop application designed for mass spectrometry analysis. It streamlines the workflow of visualizing mass spectra, searching for compound identifications via PubChem, and managing a local spectral library.

It bridges the gap between raw `m/z` data and chemical identification, offering real-time structure fetching, adduct calculations, and instrument-specific tolerance settings.

---

## 🆕 What's new in v1.2

**New**

* **Annotate All Peaks.** Search the whole peak list against your library in one step, with several adducts.
* **Negative mode.** `[M-H]-`, `[M+Cl]-` and five more adducts, for the library and for PubChem. Positive mode gains five more.
* **Isotope check.** The M+1 to M+3 peaks are compared with the pattern expected from the formula.
* **Library manager.** Browse, search, add, edit, delete, import and export compounds.
* **Import** from CSV, TSV and SDF files, including the LIPID MAPS download.
* **Load Peak List** opens a CSV or text file.
* Compounds with the same formula share one row, because mass cannot tell them apart.

**Fixed**

* A PubChem error, such as a busy server, was shown as "No matches found". It is now reported as an error.
* PubChem is asked only for compound IDs in the first step, not for complete records.
* The ppm error now has a sign and is calculated on the m/z.
* The status bar was hidden behind the main panels.
* A formula that cannot be read is refused when you save a compound.

Your existing library is upgraded when you first open it. A copy is kept as `my_ms_library_backup_before_v1.2.db`.

## 🗂 Version history

| Version | File | Changes |
| --- | --- | --- |
| v1.2 | `maldi_peakhunter.py` | Listed above |
| v1.1 | [`older_versions/maldi_peakhunter_v1.1.py`](older_versions/maldi_peakhunter_v1.1.py) | Corrected the `[M+Na]+`, `[M+K]+` and `[M+NH4]+` masses (about 1.4 ppm at m/z 400), ranked up to 1,000 PubChem compounds instead of 40, added **Add to Local DB** |
| v1.0 | [`older_versions/maldi_peakhunter_v1.0.py`](older_versions/maldi_peakhunter_v1.0.py) | First version (was `Code v1`) |

## 🚀 Getting started

```bash
pip install -r requirements.txt
python maldi_peakhunter.py
```

Keep the `peakhunter_*.py` files in the same folder. On Linux you may also need `python3-tk`.

**Annotate a peak list**

1. Click **Manage Library**, then **Import**, and choose a compound list.
2. Paste a peak list as `m/z, intensity`, or click **Load Peak List**.
3. Set the tolerance, click **Annotate All Peaks**, and choose the ion mode and adducts.

**Search PubChem:** click **Generate Plot**, then click a peak.

### Compound lists you can import

* **LIPID MAPS:** download the SDF from [LIPID MAPS](https://www.lipidmaps.org/databases/lmsd/download) (CC BY 4.0) and import the zip as it is.
* **Your own CSV or TSV:** the first row names the columns. `name` is required, with a `formula`, `mass` or `precursor_mz`. `class`, `adduct`, `id` and `short name` are optional.

The full LIPID MAPS file of November 2026 gives 50,046 compounds. Its 605 entries without a formula or mass are skipped. Labelled atoms can be written as `[13C]`.

Records that cannot be read are skipped and counted, and compounds already in the library are not added twice.

### Reading the results

* **Isotopes (%)** is the agreement with the expected pattern. A missing isotope peak counts fully against a formula, and one that is too strong counts half, because another compound may overlap it. It is empty when the peaks are too weak to judge. Turn it off for deisotoped lists.
* **Score** runs from 0 to 100 and orders the candidates by mass error and isotopes. It is not a probability.
* **Other adducts** lists further adducts of the same formula found in the spectrum, which supports the match.

Mass and isotopes suggest a formula. They do not identify a compound, so confirm important results with MS/MS or a standard.

---

## 📸 Screenshots

**Annotate All Peaks in v1.2, on simulated data**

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
    * **Adduct Handling:** Automatically calculates neutral mass for 17 adducts in positive and negative mode.
2.  **Local Library (SQLite):**
    * Build your own proprietary database, or import one.
    * Annotate every peak at once, with an isotope check.
    * Add, edit, delete, import and export compounds in the library manager.
    * Save the current spectrum with a compound.

### 🛠 Laboratory Workflow Tools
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
    A[Input Spectrum List] --> B{Select Action}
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
