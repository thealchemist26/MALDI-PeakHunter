"""MSMatchView v1.4: plot a mass spectrum and search its peaks online or in a local library."""
import tkinter as tk
from tkinter import ttk, messagebox, filedialog
import json
import csv
import io
import time
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import threading
import sys
import webbrowser
import numpy as np

from msmatchview_calibration import (IONISATION, MATRICES, REFERENCE_SETS, SEARCH_WINDOW, calibrate, detect_shift,
                                    flag_matrix, mass_error, read_ions, reference_sets_for, summarise)
from msmatchview_core import ADDUCTS, Tolerance, adducts_for, annotate, chance_matches, ion_formula, parse_peaks
from msmatchview_databases import DATABASES, Cancelled, add_database, search_lipid_maps
from msmatchview_desktop import (DOWNLOAD_PAGE, FOLDER, HELP_PAGE, PACKAGED, check_for_update, library_path, self_test,
                                 show_errors)
from msmatchview_library import Library

# --- IMAGE HANDLING (Pillow) ---
from PIL import Image, ImageTk

# --- MATPLOTLIB IMPORTS ---
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

# --- CONFIGURATION ---
__version__ = "1.4"
MAX_CANDIDATES = 1000  # PubChem compounds ranked per search
BATCH_SIZE = 200       # compounds requested at a time
PUBCHEM_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/monoisotopic_mass"
STRUCTURE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{}/PNG?record_type=2d&image_size=300x300"

HEADERS = {
    'User-Agent': f'MSMatchView/{__version__}',
    'Accept': 'application/json'
}

INSTRUMENTS = {
    "MALDI MRT (High Res)": 0.005,
    "MALDI-Cyclic IMS": 0.01,
    "MALDI-Synapt G2/G2-Si": 0.02,
    "Standard TOF (Low Res)": 0.1,
    "Custom Value": None
}

CLASS_KEYWORDS = {
    "Lipids (Gen)": ["lipid", "glycer", "sphingo", "ceramide", "ganglioside"],
    "Phospholipids": ["phosphatidyl", "phospho", "pe(", "pc(", "pi(", "ps(", "pg(", "pa("],
    "Diglycerides (DG)": ["diglyceride", "diacylglycerol", "diacyl"],
    "Triglycerides (TG)": ["triglyceride", "triacylglycerol", "triacyl"],
    "Fatty Acids": ["acid", "oate", "noic", "decenoic"],
    "Sterols": ["sterol", "cholest", "stane", "sone"],
    "Peptides": ["peptide", "bovine", "human", "protein", "insulin", "albumin"],
    "Carbohydrates": ["ose", "glycan", "saccharide", "gluc"],
    "Metabolites": ["amine", "ate", "ine", "one", "ol"],
    "Drugs": ["fen", "vir", "ine", "ol", "mab", "ib", "tin"]
}

# What a click on a peak searches
PUBCHEM, LIPID_MAPS, MY_LIBRARY = "PubChem", "LIPID MAPS online", "My library"

PUBCHEM_PROPERTIES = "MolecularFormula,Title,MonoisotopicMass,LiteratureCount,Charge,IsotopeAtomCount,CovalentUnitCount"
PUBCHEM_ROWS = 20  # Shown without a ppm limit

# Result table: column, heading, width. The last one is not shown.
RESULT_COLUMNS = (
    ("rank", "Rank", 45), ("source", "Source", 65), ("name", "Name", 260), ("formula", "Formula", 105),
    ("adduct", "Adduct", 85), ("mz", "Observed m/z", 95), ("raw", "Before recal.", 95),
    ("ppm", "Error (ppm)", 80),
    ("isotopes", "Isotopes (%)", 80), ("score", "Score", 50), ("support", "Other adducts", 120),
    ("papers", "Papers", 65), ("cls", "Class", 120), ("note", "Note", 200), ("identifier", "ID", 0),
)

NO_MATRIX = "None or other"

MASS_ERROR_HELP = """# One ion a line: name, formula, adduct, measured m/z, reference m/z
# The name and the reference m/z are optional. Ion formulas need no adduct, as in the last line.
Caffeine, C8H10N4O2, [M+H]+, 195.0880, 195.0882
Caffeine fragment, C6H8N3O+, 138.0664"""

LIBRARY_FORM = (
    ("name", "Name"), ("abbreviation", "Short name"), ("formula", "Formula"),
    ("mono_mass", "Neutral mass (if no formula)"), ("compound_class", "Class"), ("adduct", "Adduct"),
    ("precursor_mz", "Precursor m/z"), ("collision_energy", "Collision energy"), ("external_id", "Database ID"),
    ("notes", "Notes"),
)


class MassSpecApp:
    def __init__(self, root, library=None):
        self.root = root
        self.root.title(f"MSMatchView v{__version__}")
        # Leave room for the taskbar on small screens
        width, height = min(1500, root.winfo_screenwidth() - 20), min(950, root.winfo_screenheight() - 100)
        self.root.geometry(f"{width}x{height}+5+5")
        self.icon = tk.PhotoImage(master=root, file=FOLDER / "packaging" / "icon.png")
        self.root.iconphoto(True, self.icon)
        
        self.root.protocol("WM_DELETE_WINDOW", self.on_close)
        self.is_running = True

        self.library = Library(library or library_path())
        self.manager = self.databases = None
        self.cancel_import = None     # True stops a download, None means there is none
        self.importing = False
        self.setup_network_session()
        
        # State Management
        self.mzs_array = np.array([])
        self.ints_array = np.array([])
        self.active_labels = []
        self.zoom_callback_id = None
        self.latest_search_id = 0 # To prevent old slow searches from overwriting new ones
        self.current_structure_image = None # Prevent garbage collection
        self.result_rows = []
        self.calibration = None       # Applies only to the peaks in calibrated_peaks
        self.calibrated_peaks = None
        self.unused_sources = set()   # Lists of compounds left out of the last annotation
        self.shift_checked = None     # Peaks and settings whose shared mass shift was already reported

        # --- GUI LAYOUT ---
        self.make_menu()
        
        # Status bar, placed first so that the panels leave room for it
        self.status_var = tk.StringVar(value="Ready.")
        tk.Label(root, textvariable=self.status_var, bd=1, relief=tk.SUNKEN, anchor=tk.W).pack(side=tk.BOTTOM, fill=tk.X)

        # LEFT PANEL
        self.pan_left = ttk.Frame(root)
        self.pan_left.pack(side="left", fill="y", padx=5, pady=5)
        
        # RIGHT PANEL
        self.pan_right = ttk.Frame(root)
        self.pan_right.pack(side="right", fill="both", expand=True, padx=5, pady=5)

        # 1. SETTINGS
        self.frame_top = ttk.LabelFrame(self.pan_left, text="Settings")
        self.frame_top.pack(fill="x", pady=5)
        
        ttk.Label(self.frame_top, text="Instrument:").pack(anchor="w", padx=5)
        self.inst_var = tk.StringVar(value="MALDI MRT (High Res)")
        self.cb_inst = ttk.Combobox(self.frame_top, textvariable=self.inst_var, values=list(INSTRUMENTS.keys()), state="readonly")
        self.cb_inst.pack(fill="x", padx=5, pady=2)
        self.cb_inst.bind("<<ComboboxSelected>>", self.apply_instrument_preset)

        row = ttk.Frame(self.frame_top)
        row.pack(fill="x", padx=5, pady=2)
        row.columnconfigure((0, 1), weight=1, uniform="half")
        self.ionisation_var = tk.StringVar(value="MALDI")
        self.matrix_var = tk.StringVar(value=NO_MATRIX)
        ttk.Label(row, text="Ionisation:").grid(row=0, column=0, sticky="w")
        ttk.Label(row, text="Matrix:").grid(row=0, column=1, sticky="w")
        ionisation = ttk.Combobox(row, textvariable=self.ionisation_var, values=list(IONISATION), state="readonly", width=16)
        ionisation.grid(row=1, column=0, sticky="ew")
        ionisation.bind("<<ComboboxSelected>>", self.apply_ionisation)
        self.cb_matrix = ttk.Combobox(row, textvariable=self.matrix_var, values=[NO_MATRIX, *MATRICES], state="readonly", width=14)
        self.cb_matrix.grid(row=1, column=1, sticky="ew")

        ttk.Label(self.frame_top, text="Tolerance:").pack(anchor="w", padx=5)
        self.tolerance_var = tk.DoubleVar(value=0.005) 
        self.entry_tol = ttk.Entry(self.frame_top, textvariable=self.tolerance_var)
        self.entry_tol.pack(fill="x", padx=5, pady=2)
        
        self.tol_unit = tk.StringVar(value="Da")
        ttk.Combobox(self.frame_top, textvariable=self.tol_unit, values=["Da", "ppm"], width=5, state="readonly").pack(fill="x", padx=5, pady=2)

        ttk.Label(self.frame_top, text="Adduct:").pack(anchor="w", padx=5)
        self.adduct_var = tk.StringVar(value="[M+H]+")
        ttk.Combobox(self.frame_top, textvariable=self.adduct_var, values=list(ADDUCTS.keys()), state="readonly").pack(fill="x", padx=5, pady=2)

        # 2. FILTERS
        self.frame_filters = ttk.LabelFrame(self.pan_left, text="Result Filters")
        self.frame_filters.pack(fill="x", pady=5)
        
        # PPM Limit
        self.frame_ppm_limit = ttk.Frame(self.frame_filters)
        self.frame_ppm_limit.pack(fill="x", padx=5, pady=5)
        self.use_ppm_limit = tk.BooleanVar(value=False)
        self.ppm_limit_val = tk.DoubleVar(value=5.0)
        
        ttk.Checkbutton(self.frame_ppm_limit, text="Max PPM Error:", variable=self.use_ppm_limit).pack(side="left")
        ttk.Entry(self.frame_ppm_limit, textvariable=self.ppm_limit_val, width=5).pack(side="left", padx=5)
        
        ttk.Separator(self.frame_filters, orient='horizontal').pack(fill='x', pady=5)
        
        # Classes
        self.class_vars = {}
        classes = ttk.Frame(self.frame_filters)  # Two columns, so that the panel fits a laptop screen
        classes.pack(fill="x", padx=5)
        for index, cls_name in enumerate(CLASS_KEYWORDS):
            var = tk.BooleanVar(value=False)
            self.class_vars[cls_name] = var
            ttk.Checkbutton(classes, text=cls_name, variable=var).grid(
                row=index // 2, column=index % 2, sticky="w", padx=(0, 8))

        # 3. INPUT
        self.frame_input = ttk.LabelFrame(self.pan_left, text="Input Spectrum (as measured)")
        self.txt_input = tk.Text(self.frame_input, width=30, height=10)
        self.txt_input.pack(fill="both", expand=True, padx=5, pady=5)
        self.txt_input.insert("1.0", "Example:\n411.22046, 10000\n611.09, 50000\n760.585, 25000")
        
        # Buttons, placed before the text box so that they stay visible in a short window
        self.frame_buttons = ttk.Frame(self.pan_left)
        self.frame_buttons.pack(side="bottom", fill="x")
        self.frame_buttons.columnconfigure((0, 1), weight=1, uniform="half")
        self.calibration_status = tk.StringVar()
        ttk.Label(self.frame_buttons, textvariable=self.calibration_status).grid(row=0, column=0, columnspan=2, sticky="w")
        for index, (text, command) in enumerate((
                ("Load Peak List...", self.load_peak_list), ("Generate Plot", self.plot_spectrum),
                ("Recalibrate...", self.calibration_window), ("Annotate All Peaks...", self.annotate_window),
                ("Search Local DB", self.search_local_db), ("Add to Local DB", self.add_to_db_window),
                ("Manage Library...", self.manage_library), ("Mass Error Calculator...", self.mass_error_window))):
            ttk.Button(self.frame_buttons, text=text, command=command).grid(
                row=1 + index // 2, column=index % 2, sticky="ew", padx=1, pady=1)
        ttk.Button(self.frame_buttons, text="Export Results (.csv)", command=self.export_csv).grid(
            row=5, column=0, columnspan=2, sticky="ew", padx=1, pady=1)
        self.set_calibration(None)
        self.frame_input.pack(fill="both", expand=True, pady=5)

        # 4. PLOT AREA (Top Right)
        self.frame_plot = ttk.LabelFrame(self.pan_right, text="Interactive Mass Spectrum")
        self.frame_plot.pack(side="top", fill="both", expand=True)
        
        self.click_var = tk.StringVar(value=PUBCHEM)
        row = ttk.Frame(self.frame_plot)
        row.pack(side="top", anchor="w", padx=5)
        ttk.Label(row, text="Click a peak to search:").pack(side="left")
        for choice in (PUBCHEM, LIPID_MAPS, MY_LIBRARY):
            ttk.Radiobutton(row, text=choice, value=choice, variable=self.click_var).pack(side="left", padx=5)

        self.fig = Figure(figsize=(5, 3), dpi=100)
        self.ax = self.fig.add_subplot(111)
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.frame_plot)
        self.canvas.draw()
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        self.toolbar = NavigationToolbar2Tk(self.canvas, self.frame_plot)
        self.toolbar.update()
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        self.canvas.mpl_connect('pick_event', self.on_peak_click)

        # 5. BOTTOM AREA (Split: Table Left, Image Right)
        self.frame_bottom = ttk.Frame(self.pan_right)
        self.frame_bottom.pack(side="bottom", fill="both", expand=True, pady=5)
        
        # 5a. Results Table
        self.chance_var = tk.StringVar()
        self.lbl_chance = ttk.Label(self.frame_bottom, textvariable=self.chance_var, justify="left")
        self.frame_table = ttk.Frame(self.frame_bottom)
        
        self.tree = ttk.Treeview(self.frame_table, columns=[c[0] for c in RESULT_COLUMNS], show='headings', height=8)
        self.tree["displaycolumns"] = [c[0] for c in RESULT_COLUMNS[:-1]]
        for key, heading, width in RESULT_COLUMNS[:-1]:
            self.tree.heading(key, text=heading)
            self.tree.column(key, width=width, stretch=key == "name",
                             anchor="w" if key in ("name", "cls", "note") else "center")

        # Add Scrollbar
        self.tree_scroll = ttk.Scrollbar(self.frame_table, orient="vertical", command=self.tree.yview)
        self.tree.configure(yscrollcommand=self.tree_scroll.set)
        self.tree_scroll.pack(side="right", fill="y")
        self.tree_scroll_x = ttk.Scrollbar(self.frame_table, orient="horizontal", command=self.tree.xview)
        self.tree.configure(xscrollcommand=self.tree_scroll_x.set)
        self.tree_scroll_x.pack(side="bottom", fill="x")
        self.tree.pack(side="left", fill="both", expand=True)
        
        # Bind Selection Event for Image
        self.tree.bind("<<TreeviewSelect>>", self.on_tree_select)

        # 5b. Structure Viewer
        self.frame_struct = ttk.LabelFrame(self.frame_bottom, text="Structure Preview", width=300)
        self.frame_struct.pack(side="right", fill="y", padx=5)
        self.frame_struct.pack_propagate(False) # Force width
        # The table comes last, so that its wide columns scroll instead of hiding the preview
        self.frame_table.pack(side="left", fill="both", expand=True)
        
        self.lbl_struct = tk.Label(self.frame_struct, text="Select a compound\nto view structure")
        self.lbl_struct.pack(expand=True)

    # --- MENU AND EXAMPLE ---
    def make_menu(self):
        bar = tk.Menu(self.root)
        file_menu, help_menu = tk.Menu(bar, tearoff=0), tk.Menu(bar, tearoff=0)
        file_menu.add_command(label="Load Peak List...", command=self.load_peak_list)
        file_menu.add_command(label="Manage Library...", command=self.manage_library)
        file_menu.add_command(label="Get Databases...", command=self.database_window)
        file_menu.add_command(label="Export Results (.csv)...", command=self.export_csv)
        file_menu.add_separator()
        file_menu.add_command(label="Exit", command=self.on_close)
        help_menu.add_command(label="Try the Example", command=self.try_example)
        help_menu.add_command(label="Instructions", command=lambda: webbrowser.open(HELP_PAGE))
        help_menu.add_command(label="Download Page", command=lambda: webbrowser.open(DOWNLOAD_PAGE))
        help_menu.add_command(label="Where Is My Library?", command=lambda: messagebox.showinfo(
            "Library", f"Your compounds are saved in:\n\n{self.library.path.resolve()}"))
        help_menu.add_command(label="About", command=lambda: messagebox.showinfo(
            "About", f"MSMatchView v{__version__} (beta)\n\nFree and open source, MIT licence."))
        bar.add_cascade(label="File", menu=file_menu)
        bar.add_cascade(label="Help", menu=help_menu)
        self.root.config(menu=bar)

    def try_example(self):
        """The worked example from the README."""
        if self.library_busy(): return
        if messagebox.askokcancel("Try the example", (
                "This opens a simulated fingermark spectrum in place of the current one, and adds 20 example "
                "compounds to your library.\n\nWhen asked, choose Yes to recalibrate, then Apply to Spectrum. "
                "Then click Annotate All Peaks.")):
            self.load_example()
            self.annotate_example()

    def load_example(self):
        self.library.import_file(FOLDER / "examples" / "example_compounds.csv")
        self.refresh_manager()
        self.ionisation_var.set("Thermal desorption")
        self.apply_ionisation()
        self.tolerance_var.set(5)
        self.tol_unit.set("ppm")
        self.open_peak_list(FOLDER / "examples" / "simulated_fingermark.csv")

    def annotate_example(self):
        self.start_annotation([ADDUCTS["[M+H]+"], ADDUCTS["[M+H-H2O]+"]])

    # --- IMAGE PREVIEW LOGIC ---
    def on_tree_select(self, event):
        """Called when user clicks a row in the table."""
        selected_items = self.tree.selection()
        if not selected_items: return
        
        row = self.result_rows[self.tree.index(selected_items[0])]
        if row["source"] == "PubChem":
            self.lbl_struct.config(text="Loading...", image="")
            threading.Thread(target=self.fetch_structure_image, args=(row["identifier"],), daemon=True).start()
        else:
            lines = [row["name"], row["formula"], row["identifier"]]
            isomers = row.get("isomers", ())
            if isomers:
                lines += ["", f"{len(isomers)} other compounds with this formula:", *isomers[:12]]
                if len(isomers) > 12:
                    lines.append(f"and {len(isomers) - 12} more")
            self.lbl_struct.config(text="\n".join(lines), image="", wraplength=280)

    def fetch_structure_image(self, cid):
        """Downloads PNG from PubChem in background."""
        url = STRUCTURE_URL.format(cid)
        try:
            resp = self.session.get(url, timeout=10)
            if resp.status_code == 200:
                image_data = resp.content
                image = Image.open(io.BytesIO(image_data))
                photo = ImageTk.PhotoImage(image)
                
                def update_img():
                    self.current_structure_image = photo # Keep reference
                    self.lbl_struct.config(image=photo, text="")
                
                self.safe_gui_call(update_img)
            else:
                self.safe_gui_call(lambda: self.lbl_struct.config(text="Image not found", image=""))
        except:
            self.safe_gui_call(lambda: self.lbl_struct.config(text="Network Error", image=""))

    # --- CSV EXPORT ---
    def export_csv(self):
        filename = filedialog.asksaveasfilename(defaultextension=".csv", filetypes=[("CSV Files", "*.csv")])
        if not filename: return
        
        try:
            with open(filename, mode='w', newline='', encoding='utf-8-sig') as f:
                writer = csv.writer(f)
                writer.writerow([heading for _, heading, _ in RESULT_COLUMNS] + ["Isomers"])
                for row in self.result_rows:
                    writer.writerow([row.get(key, "") for key, _, _ in RESULT_COLUMNS] + ["; ".join(row.get("isomers", ()))])
            messagebox.showinfo("Success", f"Data exported to {filename}")
        except Exception as e:
            messagebox.showerror("Export Error", str(e))

    # --- PLOTTING LOGIC ---
    def plot_spectrum(self):
        peaks = self.parse_input_spectrum()
        if not peaks:
            self.safe_msg("Error", "No valid data to plot.", "error")
            return

        mzs = np.array([p[0] for p in peaks])
        ints = np.array([p[1] for p in peaks])
        self.mzs_array = mzs
        self.ints_array = ints

        self.ax.clear()
        self.active_labels.clear()  # Removed with the old plot
        self.ax.set_xlabel("m/z")
        self.ax.set_ylabel("Intensity")
        
        markerline, stemlines, baseline = self.ax.stem(mzs, ints)
        try:
            stemlines.set_picker(5)
            markerline.set_picker(5)
        except: pass
        
        if self.zoom_callback_id:
            self.ax.callbacks.disconnect(self.zoom_callback_id)
        self.zoom_callback_id = self.ax.callbacks.connect('xlim_changed', self.update_visible_labels)
        
        self.ax.set_ylim(0, max(ints) * 1.25)
        self.ax.grid(True, linestyle='--', alpha=0.6)
        self.update_visible_labels(self.ax)
        self.canvas.draw_idle()

    def update_visible_labels(self, ax):
        x_min, x_max = ax.get_xlim()
        visible_indices = np.where((self.mzs_array >= x_min) & (self.mzs_array <= x_max))[0]
        if len(visible_indices) == 0: return

        visible_ints = self.ints_array[visible_indices]
        visible_mzs = self.mzs_array[visible_indices]
        
        top_n = 20
        if len(visible_ints) > top_n:
            sorted_args = np.argsort(visible_ints)[-top_n:]
        else:
            sorted_args = range(len(visible_ints))
            
        for label in self.active_labels: label.remove()
        self.active_labels.clear()
        
        current_max_int = np.max(visible_ints) if len(visible_ints) > 0 else 100
        
        for idx in sorted_args:
            mz = visible_mzs[idx]
            intensity = visible_ints[idx]
            t = self.ax.text(mz, intensity + (current_max_int * 0.02), f"{mz:.4f}", 
                             rotation=90, ha='center', va='bottom', fontsize=9, clip_on=True)
            self.active_labels.append(t)

    def on_peak_click(self, event):
        if event.ind is not None and len(event.ind) > 0:
            ind = event.ind[0]
            if ind < len(self.mzs_array):
                selected_mz = self.mzs_array[ind]
                # Reset Search
                self.update_status(f"Selected m/z: {selected_mz:.4f}. Searching...")
                self.search_peak(float(selected_mz))

    # --- SEARCH LOGIC (UNFROZEN) ---
    def search_peak(self, mz):
        """Search one peak in the place chosen above the plot."""
        try:
            tolerance = self.get_tolerance()
        except (tk.TclError, ValueError):
            messagebox.showerror("Error", "The tolerance must be a number above 0.")
            return
        polarity = "Positive" if ADDUCTS[self.adduct_var.get()].charge > 0 else "Negative"
        if self.recalibrate_first(self.raw_peaks(), tolerance, polarity, self.root):
            return
        choice = self.click_var.get()
        if choice == PUBCHEM:
            self.start_search_thread(mz)
        elif choice == MY_LIBRARY:
            self.search_library_for(mz, list(zip(self.mzs_array.tolist(), self.ints_array.tolist())))
        else:
            self.start_lipid_search(mz, tolerance)

    def start_lipid_search(self, mz, tolerance):
        self.latest_search_id = time.time()
        self.update_status(f"Searching LIPID MAPS for {mz:.4f}...")
        peaks = list(zip(self.mzs_array.tolist(), self.ints_array.tolist()))
        threading.Thread(target=self.run_lipid_search, daemon=True, args=(
            mz, ADDUCTS[self.adduct_var.get()], tolerance, peaks, self.raw_mzs(), self.latest_search_id)).start()

    def run_lipid_search(self, mz, adduct, tolerance, peaks, raw, search_id):
        try:
            matches = search_lipid_maps(self.session, mz, adduct, tolerance, peaks)
        except Exception as e:
            if search_id == self.latest_search_id:
                self.safe_msg("LIPID MAPS", f"The search did not work.\n\n{e}", "error")
                self.update_status("The LIPID MAPS search did not work.")
            return
        if search_id != self.latest_search_id: return
        self.safe_gui_call(self.show_rows, [self.match_row(rank, match, raw) for rank, match in enumerate(matches, 1)])
        self.update_status(f"{len(matches)} lipid formula{"" if len(matches) == 1 else "s"} for {mz:.4f} as {adduct.name} in LIPID MAPS")

    def start_search_thread(self, target_mz):
        """Read the settings here, because only the main thread may use the widgets."""
        try:
            tolerance = self.get_tolerance()
            ppm_limit = self.ppm_limit_val.get() if self.use_ppm_limit.get() else None
        except (tk.TclError, ValueError):
            messagebox.showerror("Error", "The tolerance and ppm limit must be numbers above 0.")
            return
        classes = [name for name, chosen in self.class_vars.items() if chosen.get()]
        # A new ID for each search, so that an older one cannot overwrite its results
        self.latest_search_id = time.time()
        threading.Thread(target=self.search_pubchem, daemon=True, args=(
            float(target_mz), ADDUCTS[self.adduct_var.get()], tolerance, classes, ppm_limit,
            self.latest_search_id, self.raw_mzs())).start()

    def search_pubchem(self, target_mz, adduct, tolerance, classes, ppm_limit, search_id, raw=None):
        window = tolerance.at(target_mz)
        low, high = adduct.neutral_mass(target_mz - window), adduct.neutral_mass(target_mz + window)
        if low <= 0:
            self.update_status(f"m/z {target_mz:.4f} is too low for {adduct.name}.")
            return
        url = f"{PUBCHEM_URL}/range/{low:.6f}/{high:.6f}/cids/JSON"
        if search_id != self.latest_search_id: return
        self.update_status(f"Searching m/z {target_mz:.4f} as {adduct.name}...")

        try:
            resp = self.session.get(url, timeout=30)
            
            # Check ID again before processing heavy data
            if search_id != self.latest_search_id: return

            # PubChem answers 404 when nothing matches. Any other error is a failed search.
            if resp.status_code != 404:
                resp.raise_for_status()
            cids = resp.json().get("IdentifierList", {}).get("CID", []) if resp.status_code == 200 else []

            if not cids:
                self.safe_gui_call(self.show_rows, [])
                self.update_status(f"No PubChem matches for {target_mz:.4f} as {adduct.name}.")
                return

            self.fetch_filter_rank(cids, target_mz, adduct, classes, ppm_limit, search_id, raw)

        except Exception as e:
            self.safe_msg("Error", str(e), "error")

    def fetch_filter_rank(self, cids, target_mz, adduct, classes, ppm_limit, search_id, raw=None):
        candidates = cids[:MAX_CANDIDATES]
        
        try:
            props = []
            for start in range(0, len(candidates), BATCH_SIZE):
                if start: time.sleep(0.25)  # Stay under PubChem's limit of 5 requests a second
                self.update_status(f"Checking compounds {start + 1}-{min(start + BATCH_SIZE, len(candidates))} of {len(candidates)}...")
                cid_str = ",".join(map(str, candidates[start:start + BATCH_SIZE]))
                url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid_str}/property/{PUBCHEM_PROPERTIES}/JSON"
                resp = self.session.get(url, timeout=30)
                if search_id != self.latest_search_id: return
                resp.raise_for_status()
                props.extend(resp.json().get('PropertyTable', {}).get('Properties', []))

            ranked = []
            # A salt, a labelled compound or an ion does not form these adducts. [M]+ can also be an ion such as choline.
            charges = (0, 1) if adduct.name == "[M]+" else (0,)
            for prop in props:
                if (prop.get("Charge", 0) not in charges or prop.get("IsotopeAtomCount", 0)
                        or prop.get("CovalentUnitCount", 1) != 1):
                    continue
                try:
                    calculated = adduct.mz(float(prop["MonoisotopicMass"]))
                except (KeyError, ValueError):
                    continue
                name = str(prop.get("Title", "Unknown"))
                matched = next((c for c in classes if any(k in name.lower() for k in CLASS_KEYWORDS[c])), None)
                if classes and not matched:
                    continue
                ranked.append({
                    "source": "PubChem", "name": name, "formula": prop.get("MolecularFormula", "?"),
                    "adduct": adduct.name, "mz": f"{target_mz:.4f}", "raw": (raw or {}).get(target_mz, ""),
                    "error": (target_mz - calculated) / calculated * 1e6,
                    "papers": prop.get("LiteratureCount") or 0, "cls": matched or "", "identifier": prop.get("CID", "")})
            # Every candidate is within the tolerance and most share a formula, so the error cannot order them well.
            # The compounds with the most papers are the likelier ones to be in a sample.
            ranked.sort(key=lambda row: (-row["papers"], abs(row["error"])))
            if ppm_limit is None:
                shown = ranked[:PUBCHEM_ROWS]
            else:
                shown = [row for row in ranked if abs(row["error"]) <= ppm_limit]
            for rank, row in enumerate(shown, 1):
                row["rank"] = rank
                row["papers"] = f"{row['papers']:,}"
                row["ppm"] = f"{row['error']:+.2f}"

            if search_id == self.latest_search_id:
                self.safe_gui_call(self.show_rows, shown)
                status = f"Showing {len(shown)} of {len(ranked)} matches for {target_mz:.4f} as {adduct.name}, the most published first"
                if len(cids) > len(candidates):
                    status += f" (first {len(candidates)} of {len(cids)} PubChem compounds checked; use a smaller tolerance to check them all)"
                self.update_status(status)

        except Exception as e:
            self.safe_msg("Error", str(e), "error")

    def show_rows(self, rows, chance=""):
        """Fill the result table, with a line about chance matches above it. Call on the main thread."""
        self.chance_var.set(chance)
        if chance:
            self.lbl_chance.pack(side="top", anchor="w", before=self.frame_struct)
        else:
            self.lbl_chance.pack_forget()
        self.tree.delete(*self.tree.get_children())
        self.result_rows = rows
        for row in rows:
            self.tree.insert("", "end", values=[row.get(key, "") for key, _, _ in RESULT_COLUMNS])
        self.lbl_struct.config(text="Select a compound", image="")

    # --- LIBRARY ANNOTATION ---
    @staticmethod
    def match_row(rank, match, raw):
        """`raw` holds the m/z before recalibration, by corrected m/z."""
        name = f"{match.name} (+{len(match.isomers)} isomers)" if match.isomers else match.name
        return {"rank": rank, "source": match.source, "name": name, "formula": match.formula,
                "adduct": match.adduct, "mz": f"{match.observed_mz:.4f}", "raw": raw.get(match.observed_mz, ""), "ppm": f"{round(match.ppm, 2) + 0.0:+.2f}",
                "isotopes": "" if match.isotopes is None else f"{100 * match.isotopes:.0f}",
                "score": f"{match.score:.0f}", "support": ", ".join(match.support), "cls": match.compound_class,
                "note": match.note, "identifier": match.identifier, "isomers": match.isomers}

    def annotate_window(self):
        """Choose the adducts and options, then annotate the whole peak list."""
        top = tk.Toplevel(self.root)
        top.title("Annotate All Peaks")
        frame = ttk.Frame(top, padding=10)
        frame.pack(fill="both", expand=True)

        polarity = tk.StringVar(value="Positive")
        row = ttk.Frame(frame)
        row.pack(anchor="w")
        ttk.Label(row, text="Ion mode:").pack(side="left")
        adduct_frame = ttk.LabelFrame(frame, text="Adducts")
        chosen = {}
        defaults = IONISATION[self.ionisation_var.get()].adducts

        def list_adducts():
            for widget in adduct_frame.winfo_children():
                widget.destroy()
            chosen.clear()
            for index, adduct in enumerate(adducts_for(polarity.get())):
                chosen[adduct.name] = tk.BooleanVar(value=adduct.name in defaults[polarity.get()])
                ttk.Checkbutton(adduct_frame, text=adduct.name, variable=chosen[adduct.name]).grid(
                    row=index // 2, column=index % 2, sticky="w", padx=5)

        for mode in defaults:
            ttk.Radiobutton(row, text=mode, value=mode, variable=polarity, command=list_adducts).pack(side="left", padx=5)
        adduct_frame.pack(fill="x", pady=8)
        list_adducts()

        sources = self.library.sources()
        chosen_sources = {name: tk.BooleanVar(value=name not in self.unused_sources) for name in sources}
        if len(sources) > 1:
            source_frame = ttk.LabelFrame(frame, text="Compounds to search (fewer give fewer chance matches)")
            source_frame.pack(fill="x", pady=(0, 8))
            for name, total in list(sources.items())[:12]:
                ttk.Checkbutton(source_frame, text=f"{name or 'No source given'} ({total:,})",
                                variable=chosen_sources[name]).pack(anchor="w", padx=5)
            if len(sources) > 12:
                ttk.Label(source_frame, text=f"and {len(sources) - 12} smaller lists").pack(anchor="w", padx=5)

        use_isotopes = tk.BooleanVar(value=True)
        ttk.Checkbutton(frame, text="Compare isotope peaks (turn off for a deisotoped list)",
                        variable=use_isotopes).pack(anchor="w")
        minimum, per_peak = tk.DoubleVar(value=0.0), tk.IntVar(value=5)
        for label, variable in (("Skip peaks below (% of strongest):", minimum), ("Formulas to list per peak:", per_peak)):
            row = ttk.Frame(frame)
            row.pack(anchor="w", pady=2)
            ttk.Label(row, text=label).pack(side="left")
            ttk.Entry(row, textvariable=variable, width=6).pack(side="left", padx=5)
        ttk.Label(frame, text="Uses the tolerance in the main window.").pack(anchor="w")

        def start():
            adducts = [ADDUCTS[name] for name, on in chosen.items() if on.get()]
            try:
                options = (use_isotopes.get(), minimum.get(), max(per_peak.get(), 1))
            except tk.TclError:
                messagebox.showerror("Error", "The options must be numbers.", parent=top)
                return
            searched = [name for name, on in chosen_sources.items() if on.get()]
            if not adducts:
                messagebox.showerror("Error", "Choose at least one adduct.", parent=top)
                return
            if sources and not searched:
                messagebox.showerror("Error", "Choose at least one list of compounds.", parent=top)
                return
            self.unused_sources = set(sources) - set(searched)
            if self.start_annotation(adducts, *options, sources=searched, parent=top):
                top.destroy()

        ttk.Button(frame, text="Annotate", command=start).pack(fill="x", pady=(8, 0))

    def start_annotation(self, adducts, use_isotopes=True, minimum=0.0, per_peak=5, sources=None, parent=None):
        """`sources` limits the compounds that are searched. Messages appear in front of `parent`."""
        parent = parent or self.root
        if self.library_busy(): return False
        peaks = self.parse_input_spectrum()
        if not peaks:
            messagebox.showerror("Error", "No peaks to annotate.", parent=parent)
            return False
        if not self.library.count():
            messagebox.showinfo("Library is empty", (
                "Choose File > Get Databases to add compounds, or import your own list in Manage Library."), parent=parent)
            return False
        try:
            tolerance = self.get_tolerance()
        except (tk.TclError, ValueError):
            messagebox.showerror("Error", "The tolerance must be a number above 0.", parent=parent)
            return False
        polarity = "Positive" if adducts[0].charge > 0 else "Negative"
        if self.recalibrate_first(peaks, tolerance, polarity, parent):
            return True
        matrix = self.matrix_var.get() if IONISATION[self.ionisation_var.get()].uses_matrix else NO_MATRIX
        matrix = None if matrix == NO_MATRIX else (matrix, polarity)
        self.latest_search_id = time.time()
        self.update_status(f"Annotating {len(peaks)} peaks...")
        threading.Thread(target=self.run_annotation, daemon=True, args=(
            peaks, adducts, tolerance, use_isotopes, minimum, per_peak, matrix, sources, self.raw_mzs(),
            self.latest_search_id)).start()
        return True

    def run_annotation(self, peaks, adducts, tolerance, use_isotopes, minimum, per_peak, matrix, sources, raw, search_id):
        try:
            library = self.library.only(self.library.sources() if sources is None else sources)
            results = annotate(peaks, library, adducts, tolerance, use_isotopes, minimum, per_peak)
            strongest = max(intensity for _, intensity in peaks)
            searched = [mz for mz, intensity in peaks if intensity >= strongest * minimum / 100]
            chance = self.chance_text(chance_matches(searched, library, adducts, tolerance), len(results), len(searched))
            if matrix:
                flag_matrix(results, *matrix, tolerance)
        except Exception as e:
            self.safe_msg("Error", str(e), "error")
            return
        if search_id != self.latest_search_id: return
        rows = [self.match_row(rank, match, raw) for mz in sorted(results) for rank, match in enumerate(results[mz], 1)]
        self.safe_gui_call(self.show_rows, rows, chance)
        self.update_status(f"{len(results)} of {len(searched)} peaks have library matches.")

    @staticmethod
    def chance_text(estimate, matched, searched):
        """`estimate` comes from chance_matches."""
        if not matched:
            return ""
        if estimate is None:
            return ("The tolerance is too wide to estimate chance matches, so expect many. "
                    "Recalibrate, then use 5 ppm or less if your instrument allows it.")
        def number(value):
            return f"{value:.0f}" if value >= 1 or not value else "under 1"
        lines = [f"{matched} of {searched} peaks match. About {number(estimate[None][1])} would match by chance."]
        adducts = [f"{name} {found} ({number(expected)})" for name, (found, expected) in estimate.items() if name and found]
        if len(adducts) > 1:
            lines.append("Matches by adduct, with the number expected by chance: " + ",  ".join(adducts))
        return "\n".join(lines)

    # --- BOILERPLATE HELPERS ---
    def setup_network_session(self):
        self.session = requests.Session()
        retries = Retry(total=3, backoff_factor=1, status_forcelist=[500, 502, 503, 504])
        adapter = HTTPAdapter(max_retries=retries)
        self.session.mount('https://', adapter)
        self.session.headers.update(HEADERS)

    def on_close(self):
        self.is_running = False
        self.library.close()
        self.root.destroy()
        sys.exit()

    def safe_gui_call(self, callback, *args):
        if not self.is_running: return
        try: self.root.after(0, lambda: callback(*args))
        except: pass

    def safe_msg(self, title, msg, icon="info"):
        def show():
            if icon=="error": messagebox.showerror(title, msg)
            elif icon=="warning": messagebox.showwarning(title, msg)
            else: messagebox.showinfo(title, msg)
        self.safe_gui_call(show)

    def update_status(self, msg): self.safe_gui_call(self.status_var.set, msg)

    def get_tolerance(self):
        value = self.tolerance_var.get()
        if not value > 0:
            raise ValueError("The tolerance must be above 0")
        return Tolerance(value, self.tol_unit.get())

    def raw_peaks(self):
        """Peaks in the text box as measured, the most intense first."""
        return sorted(parse_peaks(self.txt_input.get("1.0", tk.END)), key=lambda p: p[1], reverse=True)

    def parse_input_spectrum(self):
        """Peaks in the text box, the most intense first, with the recalibration applied.

        The recalibration belongs to one spectrum, so it ends when the peaks change.
        """
        peaks = self.raw_peaks()
        if self.calibration and peaks != self.calibrated_peaks:
            self.set_calibration(None)
            self.update_status("The peaks changed, so the recalibration was removed.")
        if not self.calibration:
            return peaks
        return list(zip(self.calibration.correct(np.array([mz for mz, _ in peaks])).tolist(), [i for _, i in peaks]))

    def raw_mzs(self):
        """{corrected m/z: measured m/z as text}, empty without a recalibration."""
        if not self.calibration: return {}
        measured = [mz for mz, _ in self.calibrated_peaks]
        return dict(zip(self.calibration.correct(np.array(measured)).tolist(), [f"{mz:.4f}" for mz in measured]))

    def load_peak_list(self):
        path = filedialog.askopenfilename(filetypes=[("Peak lists", "*.csv *.txt *.tsv *.xy"), ("All files", "*.*")])
        if path: self.open_peak_list(path)

    def open_peak_list(self, path):
        try:
            with open(path, encoding="utf-8-sig", errors="replace") as file:
                peaks = parse_peaks(file.read())
        except OSError as e:
            messagebox.showerror("Error", str(e))
            return
        if not peaks:
            messagebox.showerror("Error", "No peaks found. Each line should hold an m/z and an intensity.")
            return
        self.txt_input.delete("1.0", tk.END)
        self.txt_input.insert("1.0", "\n".join(f"{mz}, {intensity}" for mz, intensity in peaks))
        self.set_calibration(None)
        self.plot_spectrum()
        self.update_status(f"Loaded {len(peaks)} peaks.")

    def apply_instrument_preset(self, event=None):
        val = INSTRUMENTS.get(self.inst_var.get())
        if val: self.tolerance_var.set(val); self.tol_unit.set("Da")

    def apply_ionisation(self, event=None):
        uses_matrix = IONISATION[self.ionisation_var.get()].uses_matrix
        self.cb_matrix.config(state="readonly" if uses_matrix else "disabled")

    # --- RECALIBRATION ---
    def set_calibration(self, calibration, peaks=None):
        self.calibration, self.calibrated_peaks = calibration, peaks
        self.calibration_status.set(f"Recalibrated on {calibration.used} ions" if calibration else "Not recalibrated")

    def fitting_sets(self, polarity):
        return reference_sets_for(self.ionisation_var.get(), self.matrix_var.get(), polarity)

    def recalibrate_first(self, peaks, tolerance, polarity, parent):
        """Offer a recalibration if known ions share an error of more than half the tolerance."""
        key = (peaks, tolerance, polarity, self.ionisation_var.get(), self.matrix_var.get())
        if self.calibration or key == self.shift_checked:
            return False
        self.shift_checked = key
        name, shift = detect_shift(peaks, self.fitting_sets(polarity)) or (None, None)
        if not shift or not shift.convincing:
            return False
        middle = float(np.median([mz for mz, _ in peaks]))
        if abs(shift.ppm) * middle * 1e-6 <= tolerance.at(middle) / 2:
            return False
        if not messagebox.askyesno("Shared mass shift", (
                f"{shift.agreeing} of {shift.found} known background ions agree that this spectrum reads about "
                f"{abs(shift.ppm):.0f} ppm too {'high' if shift.ppm > 0 else 'low'}. Matches may be missed or wrong."
                "\n\nRecalibrate first?"), parent=parent):
            return False
        self.calibration_window(name)
        return True

    def calibration_window(self, set_name=None):
        """Fit the mass error on known ions, show it, and apply it to the spectrum."""
        peaks = self.raw_peaks()
        if not peaks:
            messagebox.showerror("Error", "No peaks to recalibrate.")
            return
        if not set_name:
            choices = self.fitting_sets("Positive") + self.fitting_sets("Negative")
            set_name = (detect_shift(peaks, choices) or (choices[0],))[0]
        top = tk.Toplevel(self.root)
        top.title("Recalibrate")
        top.geometry("1150x700")
        left = ttk.Frame(top, padding=8)
        left.pack(side="left", fill="y")
        right = ttk.Frame(top, padding=8)
        right.pack(side="right", fill="both", expand=True)

        ttk.Label(left, text="Known ions:").pack(anchor="w")
        chosen = tk.StringVar(value=set_name)
        box = ttk.Combobox(left, textvariable=chosen, values=list(REFERENCE_SETS), state="readonly", width=42)
        box.pack(fill="x")
        ttk.Label(left, text="Edit the list, or type your own lock masses:\nname, formula, adduct   or   name, exact m/z").pack(
            anchor="w", pady=(6, 0))
        buttons = ttk.Frame(left)
        buttons.pack(side="bottom", fill="x")
        row = ttk.Frame(left)
        row.pack(side="bottom", anchor="w", pady=5)
        ttk.Label(row, text="Look within ± ppm:").pack(side="left")
        window = tk.DoubleVar(value=SEARCH_WINDOW)
        ttk.Entry(row, textvariable=window, width=8).pack(side="left", padx=5)
        text = tk.Text(left, width=46, height=10)
        text.pack(fill="both", expand=True)

        summary = tk.StringVar()
        ttk.Label(right, textvariable=summary, wraplength=700, justify="left").pack(anchor="w")
        figure = Figure(figsize=(6, 3), dpi=100)
        axes = figure.add_subplot(111)
        canvas = FigureCanvasTkAgg(figure, master=right)
        canvas.get_tk_widget().pack(fill="both", expand=True)
        table = self.make_table(right, (("name", "Known ion", 200), ("exact", "Exact m/z", 90), ("measured", "Measured", 90),
                                        ("before", "Error (ppm)", 85), ("after", "After (ppm)", 85), ("used", "Used", 50)))

        def find():
            top.result, top.result_text = None, text.get("1.0", tk.END)
            table.delete(*table.get_children())
            axes.clear()
            ions, problems = read_ions(top.result_text)
            try:
                width = window.get()
            except tk.TclError:
                width = 0
            if problems or not ions or not 0 < width <= 1000:
                messagebox.showerror("Error", "\n".join(problems[:5]) or "Give at least one known ion, and a window up to 1000 ppm.",
                                     parent=top)
                return
            fit = top.result = calibrate(peaks, ions, width, chosen.get())
            if fit is None:
                summary.set("None of these ions has a peak in the search window.")
                canvas.draw_idle()
                return
            shift = fit.shift
            curve = ("constant", "straight", "quadratic", "cubic")[fit.degree]
            lines = [f"{shift.agreeing} of {shift.found} known ions with a peak agree on an error of about {shift.ppm:+.0f} ppm."]
            if not shift.convincing:
                lines.append("⚠ Unrelated peaks could agree this well by chance. Check the list, or do not apply this.")
            lines.append(f"The {curve} curve uses {fit.used} ions from m/z {fit.low:.1f} to {fit.high:.1f}. "
                         "Outside that range the correction at its nearest end is used.")
            if fit.expected_error is not None:
                lines.append(f"Typical error left (RMS, each ion tested without itself): {fit.expected_error:.1f} ppm.")
            summary.set("\n".join(lines))
            for point in fit.points:
                table.insert("", "end", values=(point.ion.name, f"{point.ion.mz:.4f}", f"{point.measured:.4f}",
                                                f"{point.ppm:+.1f}", f"{point.residual:+.1f}", "Yes" if point.used else "No"))
            for used, colour, label in ((True, "tab:blue", "Used"), (False, "tab:red", "Left out")):
                points = [p for p in fit.points if p.used == used]
                if points:
                    axes.plot([p.measured for p in points], [p.ppm for p in points], "o", color=colour, label=label)
            grid = np.linspace(min(p[0] for p in peaks), max(p[0] for p in peaks), 300)
            axes.plot(grid, fit.error(grid), color="black", linewidth=1, label="Correction")
            axes.set_xlabel("m/z")
            axes.set_ylabel("Error (ppm)")
            axes.legend()
            figure.tight_layout()
            canvas.draw_idle()

        def use_set(event=None):
            text.delete("1.0", tk.END)
            text.insert("1.0", REFERENCE_SETS[chosen.get()][1])
            find()

        def apply():
            if self.raw_peaks() != peaks:
                messagebox.showerror("Error", "The spectrum changed. Open this window again.", parent=top)
                return
            if text.get("1.0", tk.END) != top.result_text:
                find()  # The list was edited after the last fit
            if not top.result:
                return
            self.set_calibration(top.result, peaks)
            top.destroy()
            self.plot_spectrum()
            self.show_rows([])
            self.update_status(f"Recalibrated on {self.calibration.used} known ions. The peaks in the text box stay as measured.")

        def remove():
            self.set_calibration(None)
            top.destroy()
            self.plot_spectrum()
            self.show_rows([])
            self.update_status("Recalibration removed.")

        box.bind("<<ComboboxSelected>>", use_set)
        ttk.Button(buttons, text="Fit", command=find).pack(fill="x", pady=1)
        ttk.Button(buttons, text="Apply to Spectrum", command=apply).pack(fill="x", pady=1)
        if self.calibration:
            ttk.Button(buttons, text="Remove Recalibration", command=remove).pack(fill="x", pady=1)
            ttk.Button(buttons, text="Save Recalibrated Peaks...", command=self.save_peaks).pack(fill="x", pady=1)
        top.text, top.find, top.apply, top.remove, top.summary, top.table = text, find, apply, remove, summary, table
        use_set()
        return top

    def save_peaks(self):
        path = filedialog.asksaveasfilename(defaultextension=".csv", filetypes=[("CSV Files", "*.csv")])
        if not path: return
        try:
            with open(path, "w", newline="", encoding="utf-8") as file:
                writer = csv.writer(file)
                writer.writerow(["m/z", "intensity"])
                writer.writerows((f"{mz:.5f}", intensity) for mz, intensity in sorted(self.parse_input_spectrum()))
        except OSError as e:
            messagebox.showerror("Export Error", str(e))

    # --- MASS ERROR CALCULATOR ---
    def mass_error_window(self):
        """Exact m/z and mass error for a list of ions, with the electron mass included."""
        top = tk.Toplevel(self.root)
        top.title("Mass Error Calculator")
        top.geometry("950x650")
        frame = ttk.Frame(top, padding=8)
        frame.pack(fill="both", expand=True)
        text = tk.Text(frame, height=12)
        text.pack(fill="x")
        text.insert("1.0", MASS_ERROR_HELP)
        bar = ttk.Frame(frame)
        bar.pack(fill="x", pady=5)
        summary = tk.StringVar()
        ttk.Label(frame, textvariable=summary, justify="left").pack(anchor="w", pady=5)
        columns = (("name", "Name", 200), ("exact", "Exact m/z", 100), ("measured", "Measured m/z", 100),
                   ("ppm", "Error (ppm)", 90), ("mda", "Error (mDa)", 90), ("note", "Note", 330))
        table = self.make_table(frame, columns)

        def calculate():
            table.delete(*table.get_children())
            ions, problems = read_ions(text.get("1.0", tk.END), measured=True)
            errors = [mass_error(ion) for ion in ions]
            for error in errors:
                table.insert("", "end", values=(error.ion.name, f"{error.ion.mz:.5f}", f"{error.measured:.5f}",
                                                f"{error.ppm:+.2f}", f"{error.mda:+.2f}", error.note))
            lines = []
            if errors:
                for unit, values in (("ppm", [e.ppm for e in errors]), ("mDa", [e.mda for e in errors])):
                    mean, spread, rms = summarise(values)
                    lines.append(f"{unit}: mean {mean:+.2f}, RMS {rms:.2f}" +
                                 (f", standard deviation {spread:.2f}" if spread is not None else "") + f" (n = {len(values)})")
            summary.set("\n".join(lines + problems[:5]))

        def save():
            path = filedialog.asksaveasfilename(parent=top, defaultextension=".csv", filetypes=[("CSV Files", "*.csv")])
            if not path: return
            calculate()
            try:
                with open(path, "w", newline="", encoding="utf-8-sig") as file:
                    writer = csv.writer(file)
                    writer.writerow([heading for _, heading, _ in columns])
                    writer.writerows(table.item(item, "values") for item in table.get_children())
            except OSError as e:
                messagebox.showerror("Export Error", str(e), parent=top)

        ttk.Button(bar, text="Calculate", command=calculate).pack(side="left")
        ttk.Button(bar, text="Export (.csv)", command=save).pack(side="left", padx=5)
        calculate()
        top.text, top.calculate, top.save, top.summary, top.table = text, calculate, save, summary, table
        return top

    @staticmethod
    def make_table(parent, columns):
        frame = ttk.Frame(parent)
        frame.pack(fill="both", expand=True)
        table = ttk.Treeview(frame, columns=[c[0] for c in columns], show="headings", height=8)
        for key, heading, width in columns:
            table.heading(key, text=heading)
            table.column(key, width=width, stretch=key in ("name", "note"))
        scroll = ttk.Scrollbar(frame, orient="vertical", command=table.yview)
        table.configure(yscrollcommand=scroll.set)
        scroll.pack(side="right", fill="y")
        table.pack(side="left", fill="both", expand=True)
        return table

    # --- LOCAL LIBRARY ---
    def compound_form(self, title, values, save):
        """A window to add or edit a compound. `save` gets the values and may raise ValueError."""
        top = tk.Toplevel(self.root)
        top.title(title)
        entries = {}
        for index, (field, label) in enumerate(LIBRARY_FORM):
            ttk.Label(top, text=label + ":").grid(row=index, column=0, sticky="w", padx=8, pady=2)
            if field == "adduct":
                entry = ttk.Combobox(top, values=[""] + [a.name for a in ADDUCTS.values() if a.charge], width=37)
            else:
                entry = ttk.Entry(top, width=40)
            value = values[field] if field in values.keys() else None
            if field == "formula" and "charge" in values.keys():
                value = ion_formula(value, values["charge"])
            entry.insert(0, "" if value is None else str(value))
            entry.grid(row=index, column=1, padx=8, pady=2)
            entries[field] = entry

        def submit():
            if self.library_busy(): return
            record = {field: entry.get().strip() for field, entry in entries.items()}
            try:
                save(record)
            except ValueError as e:
                messagebox.showerror("Cannot save", str(e), parent=top)
                return
            top.destroy()
            self.refresh_manager()

        ttk.Button(top, text="Save", command=submit).grid(row=len(LIBRARY_FORM), column=0, columnspan=2, pady=8)
        top.entries, top.submit = entries, submit
        return top

    def add_to_db_window(self):
        """Save the current spectrum. The most intense peak is suggested as the precursor."""
        if self.library_busy(): return
        peaks = self.parse_input_spectrum()
        if not peaks:
            messagebox.showerror("Error", "No peaks to save.")
            return
        adduct = self.adduct_var.get() if ADDUCTS[self.adduct_var.get()].charge else ""

        def save(record):
            self.library.add({**record, "source": "User"}, json.dumps(peaks))
            self.update_status(f"Saved {record['name']} to the library.")

        values = {"precursor_mz": round(peaks[0][0], 5), "adduct": adduct}
        if self.calibration:
            values["notes"] = f"Peaks recalibrated on {self.calibration.used} ions: {self.calibration.name}"
        return self.compound_form("Add to Library", values, save)

    def search_local_db(self):
        """Search the most intense peak, with the selected adduct, in the library."""
        peaks = self.parse_input_spectrum()
        if peaks: self.search_library_for(peaks[0][0], peaks)

    def search_library_for(self, target_mz, peaks):
        if self.library_busy(): return
        try:
            tolerance = self.get_tolerance()
        except (tk.TclError, ValueError):
            messagebox.showerror("Error", "The tolerance must be a number above 0.")
            return
        self.latest_search_id = time.time()
        # The other peaks stay in the list so that the isotopes can be compared.
        results = annotate(peaks, self.library, [ADDUCTS[self.adduct_var.get()]], tolerance, per_peak=50,
                           only=target_mz)
        matches = results.get(target_mz, [])
        self.show_rows([self.match_row(rank, match, self.raw_mzs()) for rank, match in enumerate(matches, 1)])
        self.update_status(f"{len(matches)} local matches for {target_mz:.4f}")

    def manage_library(self):
        """Browse, import, export, add, edit and delete compounds."""
        if self.manager and self.manager.winfo_exists():
            self.manager.lift()
            return
        top = self.manager = tk.Toplevel(self.root)
        top.title("Compound Library")
        top.geometry("1000x600")
        bar = ttk.Frame(top)
        bar.pack(fill="x", padx=5, pady=5)
        ttk.Label(bar, text="Find:").pack(side="left")
        self.manager_filter = tk.StringVar()
        find = ttk.Entry(bar, textvariable=self.manager_filter, width=30)
        find.pack(side="left", padx=5)
        find.bind("<Return>", lambda event: self.refresh_manager())
        ttk.Button(bar, text="Search", command=self.refresh_manager).pack(side="left")
        self.manager_buttons = {}
        for text, command in (("Export...", self.export_library), ("Import...", self.import_library),
                              ("Delete", self.delete_compounds), ("Edit", self.edit_compound),
                              ("Add", self.add_compound), ("Get Databases...", self.database_window)):
            button = self.manager_buttons[text] = ttk.Button(bar, text=text, command=command)
            button.pack(side="right", padx=2)
        self.manager_status = tk.StringVar()
        ttk.Label(top, textvariable=self.manager_status).pack(side="bottom", anchor="w", padx=5, pady=5)

        columns = (("name", "Name", 300), ("formula", "Formula", 120), ("mono_mass", "Neutral mass", 100),
                   ("precursor_mz", "Precursor m/z", 100), ("adduct", "Adduct", 80),
                   ("compound_class", "Class", 150), ("external_id", "Database ID", 110))
        table = self.manager_table = ttk.Treeview(top, columns=[c[0] for c in columns], show="headings")
        for key, heading, width in columns:
            table.heading(key, text=heading)
            table.column(key, width=width, stretch=key == "name")
        scroll = ttk.Scrollbar(top, orient="vertical", command=table.yview)
        table.configure(yscrollcommand=scroll.set)
        scroll.pack(side="right", fill="y")
        table.pack(fill="both", expand=True, padx=(5, 0))
        table.bind("<Double-1>", lambda event: self.edit_compound())
        self.refresh_manager()

    def refresh_manager(self):
        if not (self.manager and self.manager.winfo_exists()): return
        if self.library_busy(): return
        table = self.manager_table
        table.delete(*table.get_children())
        rows = self.library.find(self.manager_filter.get().strip())
        for row in rows:
            values = [row[key] if row[key] is not None else "" for key in table["columns"]]
            for index in (2, 3):
                if values[index] != "": values[index] = f"{values[index]:.5f}"
            values[1] = ion_formula(row["formula"], row["charge"])
            table.insert("", "end", iid=str(row["id"]), values=values)
        self.manager_status.set(f"Showing {len(rows)} of {self.library.count()} compounds.")

    def add_compound(self):
        if self.library_busy(): return
        return self.compound_form("Add Compound", {}, lambda record: self.library.add({**record, "source": "User"}))

    def edit_compound(self):
        if self.library_busy(): return
        chosen = self.manager_table.selection()
        if len(chosen) != 1:
            messagebox.showinfo("Edit", "Select one compound to edit.", parent=self.manager)
            return
        compound_id = int(chosen[0])
        return self.compound_form("Edit Compound", self.library.get(compound_id),
                                  lambda record: self.library.update(compound_id, record))

    def delete_compounds(self):
        if self.library_busy(): return
        chosen = self.manager_table.selection()
        if chosen and messagebox.askyesno("Delete", f"Delete {len(chosen)} compounds? This cannot be undone.",
                                          parent=self.manager):
            self.library.delete([int(item) for item in chosen])
            self.refresh_manager()

    def import_library(self):
        if self.library_busy(): return
        path = filedialog.askopenfilename(parent=self.manager, filetypes=[
            ("Compound lists and libraries", "*.csv *.tsv *.txt *.sdf *.zip *.db"), ("All files", "*.*")])
        if not path: return
        self.importing = True
        self.manager_status.set("Importing...")
        threading.Thread(target=self.run_import, args=(path,), daemon=True).start()

    def run_import(self, path):
        try:
            result = self.library.import_file(
                path, lambda n: self.safe_gui_call(self.manager_status.set, f"Importing... {n} records read"))
        except Exception as e:
            self.safe_gui_call(self.finish_import, None)
            self.safe_msg("Import failed", f"Nothing was added.\n\n{e}", "error")
            return
        self.safe_gui_call(self.finish_import, result)

    def finish_import(self, result):
        self.importing = False
        self.refresh_manager()
        self.refresh_databases()
        if result:
            text = f"{result.added} added, {result.duplicates} already in the library, {result.skipped} skipped."
            if result.reasons:
                text += "\n\nFirst skipped records:\n" + "\n".join(result.reasons)
            messagebox.showinfo("Import finished", text)

    # --- DATABASES ---
    def database_window(self):
        """Download compound databases into the library, or remove them."""
        if self.databases and self.databases.winfo_exists():
            self.databases.lift()
            return self.databases
        top = self.databases = tk.Toplevel(self.root)
        top.title("Get Databases")
        frame = ttk.Frame(top, padding=10)
        frame.pack(fill="both", expand=True)
        frame.columnconfigure(0, weight=1)
        ttk.Label(frame, wraplength=640, justify="left", text=(
            "Add the lists that fit your samples. A large list also gives more matches by chance. "
            "They are saved in your library, so searching them needs no internet.")).grid(
            row=0, column=0, columnspan=3, sticky="w", pady=(0, 8))
        top.states, top.add_buttons, top.remove_buttons = {}, {}, {}
        for index, database in enumerate(DATABASES, 1):
            box = ttk.Frame(frame)
            box.grid(row=index, column=0, sticky="w", pady=6)
            ttk.Label(box, text=database.title, font=("TkDefaultFont", 10, "bold")).pack(anchor="w")
            ttk.Label(box, text=database.holds, wraplength=480, justify="left").pack(anchor="w")
            link = ttk.Label(box, text=f"Licence: {database.terms}. More about it", foreground="#1a5fb4", cursor="hand2")
            link.pack(anchor="w")
            link.bind("<Button-1>", lambda event, page=database.page: webbrowser.open(page))
            top.states[database.source] = tk.StringVar()
            ttk.Label(box, textvariable=top.states[database.source]).pack(anchor="w")
            add = top.add_buttons[database.source] = ttk.Button(
                frame, command=lambda d=database: self.start_database(d))
            add.grid(row=index, column=1, padx=4)
            remove = top.remove_buttons[database.source] = ttk.Button(
                frame, text="Remove", command=lambda d=database: self.remove_database(d))
            remove.grid(row=index, column=2)
        top.status = tk.StringVar()
        row = ttk.Frame(frame)
        row.grid(row=len(DATABASES) + 1, column=0, columnspan=3, sticky="ew", pady=(8, 0))
        ttk.Label(row, textvariable=top.status).pack(side="left")
        top.cancel = ttk.Button(row, text="Cancel", command=lambda: setattr(self, "cancel_import", True))
        self.refresh_databases()
        return top

    def refresh_databases(self):
        top = self.databases
        if not (top and top.winfo_exists()): return
        if self.importing:
            for button in (*top.add_buttons.values(), *top.remove_buttons.values()):
                button.config(state="disabled")
            if self.cancel_import is not None: top.cancel.pack(side="right")
            return
        top.cancel.pack_forget()
        totals, versions = self.library.sources(), self.library.versions()
        for source, state in top.states.items():
            total = totals.get(source, 0)
            version, added = versions.get(source, ("", ""))
            details = ", ".join(part for part in (version, f"added {added}" if added else "") if part)
            state.set(f"✓ In your library: {total:,} compounds" + (f" ({details})" if details else "") if total else "")
            top.add_buttons[source].config(text="Update" if total else "Add", state="normal")
            top.remove_buttons[source].config(state="normal" if total else "disabled")

    def start_database(self, database):
        if self.library_busy(): return
        self.importing, self.cancel_import = True, False
        self.refresh_databases()
        self.show_progress(f"Starting {database.title}...")
        threading.Thread(target=self.run_database, args=(database,), daemon=True).start()

    def show_progress(self, text):
        if self.databases and self.databases.winfo_exists(): self.databases.status.set(text)
        self.status_var.set(text)

    def run_database(self, database):
        def progress(text):
            if self.cancel_import:
                raise Cancelled
            self.safe_gui_call(self.show_progress, text)
        try:
            result = add_database(database, self.library, self.session, progress)
        except Cancelled:
            self.safe_gui_call(self.finish_database, "Cancelled. Nothing was added.")
        except Exception as e:
            self.safe_gui_call(self.finish_database, f"{database.title} was not added.")
            self.safe_msg(database.title, f"Nothing was added. Check your internet connection and try again.\n\n{e}", "error")
        else:
            text = f"{database.title}: {result.added:,} compounds added"
            if result.duplicates: text += f", {result.duplicates:,} already there"
            if result.skipped: text += f", {result.skipped:,} without a usable formula skipped"
            self.safe_gui_call(self.finish_database, text + ".")

    def finish_database(self, text):
        self.importing, self.cancel_import = False, None
        self.show_progress(text)
        self.refresh_databases()
        self.refresh_manager()

    def remove_database(self, database):
        if self.library_busy(): return
        total = self.library.sources().get(database.source, 0)
        if not messagebox.askyesno("Remove", (
                f"Remove all {total:,} {database.source} compounds from your library? "
                "Changes you made to them are lost. Your other compounds stay."), parent=self.databases):
            return
        self.library.delete_source(database.source)
        self.show_progress(f"{database.title} removed.")
        self.refresh_databases()
        self.refresh_manager()

    def library_busy(self):
        """An import locks the library. Using it then would freeze the window, so say so instead."""
        if self.importing:
            messagebox.showinfo("Import running", "Please wait until the compounds have been added.")
        return self.importing

    def export_library(self):
        if self.library_busy(): return
        path = filedialog.asksaveasfilename(parent=self.manager, defaultextension=".csv",
                                            filetypes=[("CSV Files", "*.csv")])
        if not path: return
        try:
            total = self.library.export_csv(path)
        except OSError as e:
            messagebox.showerror("Export Error", str(e), parent=self.manager)
            return
        messagebox.showinfo("Success", f"{total} compounds exported to {path}", parent=self.manager)


def main():
    if sys.argv[1:2] == ["--self-test"]:
        sys.exit(self_test(MassSpecApp, sys.argv[2]))
    root = tk.Tk()
    if PACKAGED: show_errors(root)
    check_for_update(MassSpecApp(root), __version__)
    root.mainloop()


if __name__ == "__main__":
    main()
