"""MALDI PeakHunter v1.2: plot a mass spectrum and search its peaks in PubChem or a local library."""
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
import numpy as np

from peakhunter_core import ADDUCTS, DEFAULT_ADDUCTS, Tolerance, adducts_for, annotate, parse_peaks
from peakhunter_library import Library

# --- IMAGE HANDLING (Pillow) ---
from PIL import Image, ImageTk

# --- MATPLOTLIB IMPORTS ---
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

# --- CONFIGURATION ---
__version__ = "1.2"
MAX_CANDIDATES = 1000  # PubChem compounds ranked per search
BATCH_SIZE = 200       # compounds requested at a time
PUBCHEM_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/monoisotopic_mass"
STRUCTURE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{}/PNG?record_type=2d&image_size=300x300"

HEADERS = {
    'User-Agent': f'MALDI-PeakHunter/{__version__}',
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

# Result table: column, heading, width. The last one is not shown.
RESULT_COLUMNS = (
    ("rank", "Rank", 45), ("source", "Source", 65), ("name", "Name", 260), ("formula", "Formula", 105),
    ("adduct", "Adduct", 85), ("mz", "Observed m/z", 95), ("ppm", "Error (ppm)", 80),
    ("isotopes", "Isotopes (%)", 80), ("score", "Score", 50), ("support", "Other adducts", 120),
    ("cls", "Class", 120), ("note", "Note", 200), ("identifier", "ID", 0),
)

LIBRARY_FORM = (
    ("name", "Name"), ("abbreviation", "Short name"), ("formula", "Formula"),
    ("mono_mass", "Neutral mass (if no formula)"), ("compound_class", "Class"), ("adduct", "Adduct"),
    ("precursor_mz", "Precursor m/z"), ("collision_energy", "Collision energy"), ("external_id", "Database ID"),
    ("notes", "Notes"),
)


class MassSpecApp:
    def __init__(self, root):
        self.root = root
        self.root.title(f"MALDI PeakHunter v{__version__}")
        self.root.geometry("1500x950")
        
        self.root.protocol("WM_DELETE_WINDOW", self.on_close)
        self.is_running = True

        self.library = Library()
        self.manager = None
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

        # --- GUI LAYOUT ---
        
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
        for cls_name in CLASS_KEYWORDS:
            var = tk.BooleanVar(value=False)
            self.class_vars[cls_name] = var
            ttk.Checkbutton(self.frame_filters, text=cls_name, variable=var).pack(anchor="w", padx=5)

        # 3. INPUT
        self.frame_input = ttk.LabelFrame(self.pan_left, text="Input Spectrum")
        self.txt_input = tk.Text(self.frame_input, width=30, height=10)
        self.txt_input.pack(fill="both", expand=True, padx=5, pady=5)
        self.txt_input.insert("1.0", "Example:\n411.22046, 10000\n611.09, 50000\n760.585, 25000")
        
        # Buttons, placed before the text box so that they stay visible in a short window
        self.frame_buttons = ttk.Frame(self.pan_left)
        self.frame_buttons.pack(side="bottom", fill="x")
        ttk.Button(self.frame_buttons, text="Load Peak List...", command=self.load_peak_list).pack(fill="x", pady=2)
        ttk.Button(self.frame_buttons, text="Generate Plot", command=self.plot_spectrum).pack(fill="x", pady=2)
        ttk.Button(self.frame_buttons, text="Annotate All Peaks...", command=self.annotate_window).pack(fill="x", pady=2)
        ttk.Button(self.frame_buttons, text="Search Local DB", command=self.search_local_db).pack(fill="x", pady=2)
        ttk.Button(self.frame_buttons, text="Add to Local DB", command=self.add_to_db_window).pack(fill="x", pady=2)
        ttk.Button(self.frame_buttons, text="Manage Library...", command=self.manage_library).pack(fill="x", pady=2)
        ttk.Button(self.frame_buttons, text="Export Results (.csv)", command=self.export_csv).pack(fill="x", pady=2)
        self.frame_input.pack(fill="both", expand=True, pady=5)

        # 4. PLOT AREA (Top Right)
        self.frame_plot = ttk.LabelFrame(self.pan_right, text="Interactive Mass Spectrum")
        self.frame_plot.pack(side="top", fill="both", expand=True)
        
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
                self.start_search_thread(selected_mz)

    # --- SEARCH LOGIC (UNFROZEN) ---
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
            self.latest_search_id)).start()

    def search_pubchem(self, target_mz, adduct, tolerance, classes, ppm_limit, search_id):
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

            self.fetch_filter_rank(cids, target_mz, adduct, classes, ppm_limit, search_id)

        except Exception as e:
            self.safe_msg("Error", str(e), "error")

    def fetch_filter_rank(self, cids, target_mz, adduct, classes, ppm_limit, search_id):
        candidates = cids[:MAX_CANDIDATES]
        
        try:
            props = []
            for start in range(0, len(candidates), BATCH_SIZE):
                if start: time.sleep(0.25)  # Stay under PubChem's limit of 5 requests a second
                self.update_status(f"Checking compounds {start + 1}-{min(start + BATCH_SIZE, len(candidates))} of {len(candidates)}...")
                cid_str = ",".join(map(str, candidates[start:start + BATCH_SIZE]))
                url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid_str}/property/MolecularFormula,Title,MonoisotopicMass/JSON"
                resp = self.session.get(url, timeout=30)
                if search_id != self.latest_search_id: return
                resp.raise_for_status()
                props.extend(resp.json().get('PropertyTable', {}).get('Properties', []))

            ranked = []
            for prop in props:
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
                    "adduct": adduct.name, "mz": f"{target_mz:.4f}",
                    "error": (target_mz - calculated) / calculated * 1e6,
                    "cls": matched or "", "identifier": prop.get("CID", "")})
            ranked.sort(key=lambda row: abs(row["error"]))
            if ppm_limit is None:
                shown = ranked[:5]
            else:
                shown = [row for row in ranked if abs(row["error"]) <= ppm_limit]
            for rank, row in enumerate(shown, 1):
                row["rank"] = rank
                row["ppm"] = f"{row['error']:+.2f}"

            if search_id == self.latest_search_id:
                self.safe_gui_call(self.show_rows, shown)
                status = f"Showing {len(shown)} of {len(ranked)} matches for {target_mz:.4f} as {adduct.name}"
                if len(cids) > len(candidates):
                    status += f" (first {len(candidates)} of {len(cids)} PubChem compounds checked; use a smaller tolerance to check them all)"
                self.update_status(status)

        except Exception as e:
            self.safe_msg("Error", str(e), "error")

    def show_rows(self, rows):
        """Fill the result table. Call on the main thread."""
        self.tree.delete(*self.tree.get_children())
        self.result_rows = rows
        for row in rows:
            self.tree.insert("", "end", values=[row.get(key, "") for key, _, _ in RESULT_COLUMNS])
        self.lbl_struct.config(text="Select a compound", image="")

    # --- LIBRARY ANNOTATION ---
    @staticmethod
    def match_row(rank, match):
        name = f"{match.name} (+{len(match.isomers)} isomers)" if match.isomers else match.name
        return {"rank": rank, "source": match.source, "name": name, "formula": match.formula,
                "adduct": match.adduct, "mz": f"{match.observed_mz:.4f}", "ppm": f"{round(match.ppm, 2) + 0.0:+.2f}",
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

        def list_adducts():
            for widget in adduct_frame.winfo_children():
                widget.destroy()
            chosen.clear()
            for index, adduct in enumerate(adducts_for(polarity.get())):
                chosen[adduct.name] = tk.BooleanVar(value=adduct.name in DEFAULT_ADDUCTS[polarity.get()])
                ttk.Checkbutton(adduct_frame, text=adduct.name, variable=chosen[adduct.name]).grid(
                    row=index // 2, column=index % 2, sticky="w", padx=5)

        for mode in DEFAULT_ADDUCTS:
            ttk.Radiobutton(row, text=mode, value=mode, variable=polarity, command=list_adducts).pack(side="left", padx=5)
        adduct_frame.pack(fill="x", pady=8)
        list_adducts()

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
            if not adducts:
                messagebox.showerror("Error", "Choose at least one adduct.", parent=top)
            elif self.start_annotation(adducts, *options):
                top.destroy()

        ttk.Button(frame, text="Annotate", command=start).pack(fill="x", pady=(8, 0))

    def start_annotation(self, adducts, use_isotopes=True, minimum=0.0, per_peak=5):
        if self.library_busy(): return False
        peaks = self.parse_input_spectrum()
        if not peaks:
            messagebox.showerror("Error", "No peaks to annotate.")
            return False
        if not self.library.count():
            messagebox.showinfo("Library is empty", "Import or add compounds with Manage Library first.")
            return False
        try:
            tolerance = self.get_tolerance()
        except (tk.TclError, ValueError):
            messagebox.showerror("Error", "The tolerance must be a number above 0.")
            return False
        self.latest_search_id = time.time()
        self.update_status(f"Annotating {len(peaks)} peaks...")
        threading.Thread(target=self.run_annotation, daemon=True, args=(
            peaks, adducts, tolerance, use_isotopes, minimum, per_peak, self.latest_search_id)).start()
        return True

    def run_annotation(self, peaks, adducts, tolerance, use_isotopes, minimum, per_peak, search_id):
        try:
            results = annotate(peaks, self.library, adducts, tolerance, use_isotopes, minimum, per_peak)
        except Exception as e:
            self.safe_msg("Error", str(e), "error")
            return
        if search_id != self.latest_search_id: return
        rows = [self.match_row(rank, match) for mz in sorted(results) for rank, match in enumerate(results[mz], 1)]
        self.safe_gui_call(self.show_rows, rows)
        self.update_status(f"{len(results)} of {len(peaks)} peaks have library matches.")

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

    def parse_input_spectrum(self):
        """Peaks in the text box, the most intense first."""
        return sorted(parse_peaks(self.txt_input.get("1.0", tk.END)), key=lambda p: p[1], reverse=True)

    def load_peak_list(self):
        path = filedialog.askopenfilename(filetypes=[("Peak lists", "*.csv *.txt *.tsv *.xy"), ("All files", "*.*")])
        if not path: return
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
        self.plot_spectrum()
        self.update_status(f"Loaded {len(peaks)} peaks.")

    def apply_instrument_preset(self, event=None):
        val = INSTRUMENTS.get(self.inst_var.get())
        if val: self.tolerance_var.set(val); self.tol_unit.set("Da")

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

        return self.compound_form("Add to Library", {"precursor_mz": peaks[0][0], "adduct": adduct}, save)

    def search_local_db(self):
        """Search the most intense peak, with the selected adduct, in the library."""
        if self.library_busy(): return
        peaks = self.parse_input_spectrum()
        if not peaks: return
        try:
            tolerance = self.get_tolerance()
        except (tk.TclError, ValueError):
            messagebox.showerror("Error", "The tolerance must be a number above 0.")
            return
        self.latest_search_id = time.time()
        target_mz = peaks[0][0]
        # The other peaks stay in the list so that the isotopes can be compared.
        results = annotate(peaks, self.library, [ADDUCTS[self.adduct_var.get()]], tolerance,
                           min_relative_intensity=100, per_peak=50)
        matches = results.get(target_mz, [])
        self.show_rows([self.match_row(rank, match) for rank, match in enumerate(matches, 1)])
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
                              ("Add", self.add_compound)):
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
            ("Compound lists", "*.csv *.tsv *.txt *.sdf *.zip"), ("All files", "*.*")])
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
        if result:
            text = f"{result.added} added, {result.duplicates} already in the library, {result.skipped} skipped."
            if result.reasons:
                text += "\n\nFirst skipped records:\n" + "\n".join(result.reasons)
            messagebox.showinfo("Import finished", text)

    def library_busy(self):
        """An import locks the library. Using it then would freeze the window, so say so instead."""
        if self.importing:
            messagebox.showinfo("Import running", "Please wait for the library import to finish.")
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


if __name__ == "__main__":
    root = tk.Tk()
    app = MassSpecApp(root)
    root.mainloop()
