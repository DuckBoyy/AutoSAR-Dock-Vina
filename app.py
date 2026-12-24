import os
import tempfile
import json
import webbrowser
from pathlib import Path

import tkinter as tk
from tkinter import (
    ttk,
    filedialog,
    messagebox,
    simpledialog,
)

import pandas as pd

from PIL import Image, ImageTk
from rdkit import Chem

from .chemistry import (
    load_molecule,
    load_chemdraw_molecules,
    molecule_image,
    atom_information,
    bond_information,
    molecule_to_smiles,
    write_cdxml,
)

from .sar import (
    LINKER_LIBRARIES,
    REPLACEMENT_LIBRARIES,
    SUBSTITUENT_LIBRARIES,
    linker_library,
    bond_linker_library,
    replacement_library,
    delete_atom,
    delete_functional_group,
    substituent_library,
)

from .project import (
    Project,
    GlobalDockingConfigLibrary,
)

from .docking import (
    DockingEngine,
    pose_file_stems,
    safe_filename,
)

try:
    from .pose_viewer import launch_pymol, launch_pymol_ensemble, is_wsl
except ImportError:
    launch_pymol = None
    launch_pymol_ensemble = None
    is_wsl = lambda: False

try:
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
except ImportError:
    FigureCanvasTkAgg = None


class AutoSARDockApp:
    """
    AutoSAR Dock v3.4

    This class preserves the v3.3 project/compound architecture and
    incorporates:

        - SAR generation
        - atom/bond/both/none structure labels
        - experimental activity data
        - pActivity calculation
        - multi-target docking
        - docking configuration reuse
        - flexible receptor support
        - PyMOL pose viewing
        - CSV/Excel export
        - basic SAR data analysis
    """

    def __init__(self, root):

        self.root = root

        self.root.title(
            "AutoSAR Dock v3.4"
        )

        self.root.geometry(
            "1750x950"
        )

        self.project = Project()

        self.global_docking_configs = (
            GlobalDockingConfigLibrary()
        )

        self.sar_library_file = Path.home() / ".autosar_dock" / "sar_libraries.json"
        self.sar_library_file.parent.mkdir(parents=True, exist_ok=True)
        self._load_sar_libraries()

        self.current_id = None

        self.sort_column = None

        self.sort_reverse = False

        self.status = tk.StringVar(
            value="Create or open a project."
        )

        self.build_interface()

    # ============================================================
    # COMPATIBILITY HELPERS
    # ============================================================

    def _compound(
        self,
        compound_id,
    ):

        return self.project.compounds[
            compound_id
        ]

    def _compound_name(
        self,
        compound_id,
    ):

        compound = self._compound(
            compound_id
        )

        return compound.get(
            "name",
            compound_id,
        )

    def _activity(
        self,
        compound,
    ):
        """
        Return:

            activity_type
            numerical activity
            unit
            pActivity
        """

        activity_type = compound.get(
            "activity_type",
            "IC50",
        )

        raw_value = compound.get(
            "activity_value",
            "",
        )

        activity_unit = compound.get(
            "activity_unit",
            "nM",
        )

        if (
            raw_value is None
            or str(raw_value).strip() == ""
        ):

            return (
                activity_type,
                None,
                activity_unit,
                None,
            )

        try:

            value = float(
                raw_value
            )

        except (
            TypeError,
            ValueError,
        ):

            return (
                activity_type,
                None,
                activity_unit,
                None,
            )

        if value <= 0:

            return (
                activity_type,
                None,
                activity_unit,
                None,
            )

        factors = {

            "pM": 1e-12,

            "nM": 1e-9,

            "uM": 1e-6,

            "µM": 1e-6,

            "mM": 1e-3,

            "M": 1.0,
        }

        factor = factors.get(
            activity_unit
        )

        if factor is None:

            return (
                activity_type,
                value,
                activity_unit,
                None,
            )

        import math

        pactivity = -math.log10(
            value * factor
        )

        return (
            activity_type,
            value,
            activity_unit,
            pactivity,
        )

    def _save_project(
        self,
    ):

        self.project.save()

    def _default_dialog_directory(self):
        """Return the active project folder for file and directory dialogs."""
        project_directory = getattr(self.project, "project_directory", None)
        if project_directory:
            project_directory = Path(project_directory)
            if project_directory.is_dir():
                return str(project_directory)
        return str(Path.cwd())

    def _selected_ids(
        self,
    ):

        return list(
            self.tree.selection()
        )

    def _load_sar_libraries(self):
        from . import sar
        self.sar_libraries = {
            "linkers": dict(sar.LINKER_LIBRARIES),
            "replacements": dict(sar.REPLACEMENT_LIBRARIES),
            "substituents": dict(sar.SUBSTITUENT_LIBRARIES),
            "reactants": {},
        }
        if self.sar_library_file.exists():
            try:
                saved = json.loads(self.sar_library_file.read_text(encoding="utf-8"))
                for key in ("linkers", "replacements", "substituents", "reactants"):
                    if isinstance(saved.get(key), dict):
                        self.sar_libraries[key] = saved[key]
            except (OSError, ValueError):
                pass
        sar.LINKER_LIBRARIES.clear()
        sar.LINKER_LIBRARIES.update(self.sar_libraries["linkers"])
        sar.REPLACEMENT_LIBRARIES.clear()
        sar.REPLACEMENT_LIBRARIES.update(self.sar_libraries["replacements"])
        sar.SUBSTITUENT_LIBRARIES.clear()
        sar.SUBSTITUENT_LIBRARIES.update(self.sar_libraries["substituents"])

    def manage_sar_libraries(self):
        """Edit reusable SAR fragments, reactants, and replacement libraries."""
        window = tk.Toplevel(self.root)
        window.title("SAR Library Manager")
        window.geometry("720x560")
        window.transient(self.root)
        window.columnconfigure(0, weight=1)
        window.rowconfigure(3, weight=1)
        ttk.Label(window, text="Customize the building blocks used when generating SAR derivatives.", padding=12).grid(row=0, column=0, sticky="w")
        kind = tk.StringVar(value="Linker library")
        category = tk.StringVar()
        ttk.Label(window, text="Library type").grid(row=1, column=0, sticky="w", padx=12)
        top = ttk.Frame(window, padding=(12, 2, 12, 8))
        top.grid(row=2, column=0, sticky="new")
        top.columnconfigure(3, weight=1)
        kind_box = ttk.Combobox(top, textvariable=kind, values=["Linker library", "Substituent library", "Reactant library", "Replacement library"], state="readonly", width=22)
        kind_box.grid(row=0, column=0, padx=(0, 8))
        category_box = ttk.Combobox(top, textvariable=category, state="readonly", width=30)
        category_box.grid(row=0, column=1, padx=(0, 8))
        ttk.Button(top, text="New Library", command=lambda: new_library()).grid(row=0, column=2)
        editor = tk.Text(window, height=18, wrap="none", font=("Consolas", 10), undo=True)
        editor.grid(row=3, column=0, sticky="nsew", padx=12)
        help_text = ttk.Label(window, text="", padding=(12, 8), justify="left")
        help_text.grid(row=4, column=0, sticky="w")
        footer = ttk.Frame(window, padding=12)
        footer.grid(row=5, column=0, sticky="ew")
        ttk.Button(footer, text="Import Drawn Fragment…", command=lambda: import_drawn_fragment()).pack(side="left")
        ttk.Button(footer, text="Delete Library", command=lambda: delete_library()).pack(side="left")
        ttk.Button(footer, text="Save Library", command=lambda: save_library()).pack(side="right")

        def selected_store():
            return {
                "Linker library": "linkers",
                "Substituent library": "substituents",
                "Reactant library": "reactants",
                "Replacement library": "replacements",
            }[kind.get()]

        def refresh_categories(select=None):
            names = list(self.sar_libraries[selected_store()])
            category_box["values"] = names
            if select in names:
                category.set(select)
            elif names:
                category.set(names[0])
            load_editor()

        def load_editor(*_):
            editor.delete("1.0", "end")
            entries = self.sar_libraries[selected_store()].get(category.get(), [])
            if selected_store() in ("linkers", "substituents", "reactants"):
                text = "\n".join(f"{name} | {smiles}" for name, smiles in entries)
            else:
                text = ", ".join(map(str, entries))
            editor.insert("1.0", text)
            if selected_store() == "linkers":
                help_text.configure(text="Draw a linker with two terminal wildcard (*) atoms; each * marks one connection to the selected bond.")
            elif selected_store() == "substituents":
                help_text.configure(text="Draw a substituent with one terminal wildcard (*) atom. AutoSAR Dock replaces the group across a selected bond and attaches this fragment at the wildcard.")
            elif selected_store() == "reactants":
                help_text.configure(text="Enter one building block per line as name | SMILES. These libraries supply reactants for RDKit reaction and combinatorial enumeration.")
            else:
                help_text.configure(text="Enter replacement element symbols separated by commas, for example N, O, S.")

        def save_library():
            name = category.get().strip()
            if not name:
                messagebox.showwarning("SAR Library", "Choose or create a library first.", parent=window)
                return
            try:
                raw = editor.get("1.0", "end").strip()
                if selected_store() in ("linkers", "substituents", "reactants"):
                    entries = []
                    for line in raw.splitlines():
                        if not line.strip():
                            continue
                        label, smiles = line.split("|", 1)
                        if not label.strip() or not smiles.strip():
                            raise ValueError("Each fragment line needs a name and SMILES separated by |.")
                        if selected_store() == "reactants" and Chem.MolFromSmiles(smiles.strip()) is None:
                            raise ValueError(f"Invalid SMILES for reactant '{label.strip()}'.")
                        entries.append((label.strip(), smiles.strip()))
                    if not entries:
                        raise ValueError("Add at least one entry to this library.")
                else:
                    entries = [item.strip() for item in raw.replace("\n", ",").split(",") if item.strip()]
                    if not entries:
                        raise ValueError("Add at least one replacement element.")
                self.sar_libraries[selected_store()][name] = entries
                self.sar_library_file.write_text(json.dumps(self.sar_libraries, indent=2), encoding="utf-8")
                self._load_sar_libraries()
                self.status.set(f"Saved SAR library: {name}")
                messagebox.showinfo("SAR Library", "Library saved and available for future SAR generation.", parent=window)
            except (ValueError, OSError) as exc:
                messagebox.showerror("SAR Library", str(exc), parent=window)

        def import_drawn_fragment():
            store = selected_store()
            if store in ("replacements", "reactants"):
                messagebox.showinfo("Drawn Fragment", "Drawn attachment-point fragments can be added to Linker or Substituent libraries. Reactant libraries use complete molecules entered as SMILES.", parent=window)
                return
            if not category.get():
                messagebox.showwarning("Drawn Fragment", "Choose or create a library first.", parent=window)
                return
            if not webbrowser.open_new_tab("https://lifescience.opensource.epam.com/ketcher/"):
                messagebox.showerror("Draw Structure", "Could not open the Ketcher drawing editor in your browser.", parent=window)
                return
            count = 2 if store == "linkers" else 1
            messagebox.showinfo(
                "Draw SAR Fragment",
                f"In Ketcher, draw the fragment and add {count} terminal wildcard (*) atom(s) as attachment point(s).\n\n"
                "Export the structure as MOL or SDF, return here, and select the exported file.",
                parent=window,
            )
            filename = filedialog.askopenfilename(
                parent=window,
                title="Select exported SAR fragment",
                initialdir=self._default_dialog_directory(),
                filetypes=[("Structure files", "*.mol *.sdf *.sd *.cdxml *.cdx"), ("All files", "*.*")],
            )
            if not filename:
                return
            try:
                if Path(filename).suffix.lower() in (".cdxml", ".cdx"):
                    obabel = (self.project.active_config or {}).get("obabel") or "obabel"
                    fragment = load_chemdraw_molecules(filename, obabel=obabel)[0]
                else:
                    fragment = load_molecule(filename)
                wildcards = [a for a in fragment.GetAtoms() if a.GetAtomicNum() == 0]
                if len(wildcards) != count or any(a.GetDegree() != 1 for a in wildcards):
                    raise ValueError(f"This library requires exactly {count} terminal wildcard (*) attachment atom(s).")
                for idx, atom in enumerate(wildcards, start=1):
                    atom.SetAtomMapNum(idx)
                smiles = molecule_to_smiles(fragment)
                entries = list(self.sar_libraries[store].get(category.get(), []))
                base_label = Path(filename).stem
                label = base_label
                existing = {str(entry[0]).casefold() for entry in entries}
                suffix = 2
                while label.casefold() in existing:
                    label = f"{base_label}_{suffix}"
                    suffix += 1
                entries.append((label, smiles))
                self.sar_libraries[store][category.get()] = entries
                editor.insert("end", f"\n{label} | {smiles}")
                save_library()
            except Exception as exc:
                messagebox.showerror("SAR Fragment Import", str(exc), parent=window)

        def new_library():
            name = simpledialog.askstring("New SAR Library", "Library name:", parent=window)
            if not name or not name.strip():
                return
            self.sar_libraries[selected_store()].setdefault(name.strip(), [])
            category.set(name.strip())
            category_box["values"] = list(self.sar_libraries[selected_store()])
            editor.delete("1.0", "end")

        def delete_library():
            name = category.get()
            if not name:
                return
            if not messagebox.askyesno("Delete SAR Library", f"Delete '{name}'?", parent=window):
                return
            self.sar_libraries[selected_store()].pop(name, None)
            self.sar_library_file.write_text(json.dumps(self.sar_libraries, indent=2), encoding="utf-8")
            self._load_sar_libraries()
            refresh_categories()

        kind_box.bind("<<ComboboxSelected>>", lambda event: refresh_categories())
        category_box.bind("<<ComboboxSelected>>", load_editor)
        refresh_categories()

    def delete_selected_compounds(self):
        compound_ids = self._selected_ids()
        if not compound_ids:
            messagebox.showinfo("Delete Molecules", "Select one or more molecules in the table first.")
            return
        labels = [self._compound_name(cid) for cid in compound_ids if cid in self.project.compounds]
        if not messagebox.askyesno("Delete Molecules", f"Remove {len(labels)} selected molecule(s) from this project? Their docking output files will remain in the project folder."):
            return
        removed = self.project.delete_compounds(compound_ids)
        if self.current_id in removed:
            self.current_id = None
        self.refresh_table()
        self.status.set(f"Removed {len(removed)} molecule(s) from the project.")

    def rename_selected_compound(self):
        """Rename one selected compound and persist the new project name."""
        compound_ids = [
            compound_id
            for compound_id in self._selected_ids()
            if compound_id in self.project.compounds
        ]
        if not compound_ids:
            messagebox.showinfo(
                "Rename Compound",
                "Select one compound in the table first.",
            )
            return
        if len(compound_ids) > 1:
            messagebox.showinfo(
                "Rename Compound",
                "Select only one compound to rename.",
            )
            return

        compound_id = compound_ids[0]
        compound = self.project.compounds[compound_id]
        old_name = str(compound.get("name") or compound_id)
        new_name = simpledialog.askstring(
            "Rename Compound",
            f"Enter a new name for {compound_id}:",
            initialvalue=old_name,
            parent=self.root,
        )
        if new_name is None:
            return
        new_name = new_name.strip()
        if not new_name:
            messagebox.showwarning(
                "Rename Compound",
                "A compound name cannot be blank.",
            )
            return
        if new_name == old_name:
            return

        compound["name"] = new_name
        try:
            self.project.save()
        except Exception as exc:
            compound["name"] = old_name
            messagebox.showerror(
                "Rename Compound",
                f"Could not save the new compound name:\n{exc}",
            )
            return

        self.refresh_table()
        if self.tree.exists(str(compound_id)):
            self.tree.selection_set(str(compound_id))
            self.tree.focus(str(compound_id))
            self.current_id = str(compound_id)
        self.status.set(f"Renamed {compound_id} to {new_name}.")

    # ============================================================
    # MAIN INTERFACE
    # ============================================================

    def build_interface(
        self,
    ):

        style = ttk.Style(self.root)
        try:
            style.theme_use("clam")
        except tk.TclError:
            pass
        self.root.configure(background="#f3f6fa")
        style.configure("TFrame", background="#f3f6fa")
        style.configure("TLabel", background="#f3f6fa", foreground="#243247", font=("Segoe UI", 10))
        style.configure("TButton", font=("Segoe UI", 9), padding=(9, 6))
        style.configure("Treeview", rowheight=28, font=("Segoe UI", 10), background="#ffffff", fieldbackground="#ffffff")
        style.configure("Treeview.Heading", font=("Segoe UI", 10, "bold"), padding=7)
        style.map("Treeview", background=[("selected", "#dbeafe")], foreground=[("selected", "#172554")])

        menu = tk.Menu(
            self.root
        )

        self.root.config(
            menu=menu
        )

        # --------------------------------------------------------
        # Project menu
        # --------------------------------------------------------

        project_menu = tk.Menu(
            menu,
            tearoff=False,
        )

        menu.add_cascade(
            label="Project",
            menu=project_menu,
        )

        project_menu.add_command(
            label="New Project",
            command=self.new_project,
        )

        project_menu.add_command(
            label="Open Project",
            command=self.open_project,
        )

        project_menu.add_command(
            label="Save Project",
            command=self.save_project,
        )

        project_menu.add_separator()

        project_menu.add_command(
            label="Export CSV",
            command=self.export_csv,
        )

        project_menu.add_command(
            label="Export Excel",
            command=self.export_excel,
        )

        # --------------------------------------------------------
        # Molecule menu
        # --------------------------------------------------------

        molecule_menu = tk.Menu(
            menu,
            tearoff=False,
        )

        menu.add_cascade(
            label="Molecule",
            menu=molecule_menu,
        )

        molecule_menu.add_command(
            label="Import Molecules...",
            command=self.import_molecule,
        )

        molecule_menu.add_command(
            label="View Structure",
            command=self.view_structure,
        )

        molecule_menu.add_command(
            label="Rename Selected Compound...",
            command=self.rename_selected_compound,
        )

        molecule_menu.add_command(
            label="Export Selected to ChemDraw (.cdxml)...",
            command=self.export_selected_chemdraw,
        )

        molecule_menu.add_command(
            label="Export Selected to SDF (.sdf)...",
            command=self.export_selected_sdf,
        )

        molecule_menu.add_command(
            label="Generate SAR",
            command=self.open_sar_window,
        )

        molecule_menu.add_command(
            label="RDKit Reaction Enumeration…",
            command=self.open_reaction_enumeration_window,
        )

        molecule_menu.add_command(
            label="Manage SAR Libraries",
            command=self.manage_sar_libraries,
        )

        molecule_menu.add_command(
            label="Experimental Data",
            command=self.edit_experimental_data,
        )

        # --------------------------------------------------------
        # Docking menu
        # --------------------------------------------------------

        docking_menu = tk.Menu(
            menu,
            tearoff=False,
        )

        menu.add_cascade(
            label="Docking",
            menu=docking_menu,
        )

        docking_menu.add_command(
            label="Configure Docking",
            command=self.configure_docking,
        )

        docking_menu.add_command(
            label="Docking Campaign",
            command=self.open_docking_campaign_window,
        )

        docking_menu.add_command(
            label="View Docked Pose",
            command=self.view_selected_pose,
        )

        docking_menu.add_command(
            label="Configure PyMOL",
            command=self.configure_pymol,
        )

        docking_menu.add_command(
            label="Analyze Data",
            command=self.open_analysis_window,
        )

        # --------------------------------------------------------
        # Toolbar
        # --------------------------------------------------------

        toolbar = ttk.Frame(
            self.root,
            padding=5,
        )

        toolbar.pack(
            fill="x"
        )

        buttons = [

            (
                "New Project",
                self.new_project,
            ),

            (
                "Open Project",
                self.open_project,
            ),

            (
                "Save",
                self.save_project,
            ),

            (
                "Import Structures",
                self.import_molecule,
            ),

            (
                "Reaction Enumeration",
                self.open_reaction_enumeration_window,
            ),

            (
                "View Structure",
                self.view_structure,
            ),

            (
                "Generate SAR",
                self.open_sar_window,
            ),

            (
                "SAR Libraries",
                self.manage_sar_libraries,
            ),

            (
                "Delete Selected",
                self.delete_selected_compounds,
            ),

            (
                "Rename Selected",
                self.rename_selected_compound,
            ),

            (
                "Experimental Data",
                self.edit_experimental_data,
            ),

            (
                "Docking Config",
                self.configure_docking,
            ),

            (
                "Run Campaign",
                self.open_docking_campaign_window,
            ),

            (
                "View Docked Pose",
                self.view_selected_pose,
            ),

            (
                "Analyze",
                self.open_analysis_window,
            ),

            (
                "Export CSV",
                self.export_csv,
            ),

            (
                "Export Excel",
                self.export_excel,
            ),
        ]

        for label, command in buttons:

            ttk.Button(
                toolbar,
                text=label,
                command=command,
            ).pack(
                side="left",
                padx=2,
            )

        ttk.Label(
            toolbar,
            text=" | ",
        ).pack(
            side="left"
        )

        ttk.Button(
            toolbar,
            text="Atom Map",
            command=self.show_selected_atom_map,
        ).pack(
            side="left",
            padx=2,
        )

        ttk.Button(
            toolbar,
            text="Bond Map",
            command=self.show_selected_bond_map,
        ).pack(
            side="left",
            padx=2,
        )

        # --------------------------------------------------------
        # Main compound table
        # --------------------------------------------------------

        table_frame = ttk.Frame(
            self.root,
            padding=8,
        )

        table_frame.pack(
            fill="both",
            expand=True,
        )

        self.tree = ttk.Treeview(
            table_frame,
            show="headings",
            selectmode="extended",
        )

        yscroll = ttk.Scrollbar(
            table_frame,
            orient="vertical",
            command=self.tree.yview,
        )

        xscroll = ttk.Scrollbar(
            table_frame,
            orient="horizontal",
            command=self.tree.xview,
        )

        self.tree.configure(
            yscrollcommand=yscroll.set,
            xscrollcommand=xscroll.set,
        )

        self.tree.grid(
            row=0,
            column=0,
            sticky="nsew",
        )

        yscroll.grid(
            row=0,
            column=1,
            sticky="ns",
        )

        xscroll.grid(
            row=1,
            column=0,
            sticky="ew",
        )

        table_frame.rowconfigure(
            0,
            weight=1,
        )

        table_frame.columnconfigure(
            0,
            weight=1,
        )

        self.tree.bind(
            "<<TreeviewSelect>>",
            self.on_table_selection,
        )

        self.tree.bind(
            "<Double-1>",
            lambda event:
                self.view_selected_pose(),
        )

        ttk.Label(
            self.root,
            textvariable=self.status,
            relief="sunken",
            anchor="w",
            padding=5,
        ).pack(
            fill="x"
        )

        self.refresh_table()

    # ============================================================
    # PROJECT OPERATIONS
    # ============================================================

    def new_project(
        self,
    ):

        directory = filedialog.askdirectory(
            title="Create AutoSAR Dock Project",
            initialdir=self._default_dialog_directory(),
        )

        if not directory:
            return

        try:

            self.project.new(
                directory
            )

            self.current_id = None

            self.refresh_table()

            self.status.set(
                f"Project created: {directory}"
            )

        except Exception as exc:

            messagebox.showerror(
                "Project Error",
                str(exc),
            )

    def open_project(
        self,
    ):

        directory = filedialog.askdirectory(
            title="Open AutoSAR Dock Project",
            initialdir=self._default_dialog_directory(),
        )

        if not directory:
            return

        try:

            self.project.open(
                directory
            )

            self.current_id = None

            self.refresh_table()

            self.status.set(
                f"Project opened: {directory}"
            )

        except Exception as exc:

            messagebox.showerror(
                "Project Error",
                str(exc),
            )

    def save_project(
        self,
    ):

        try:

            self.project.save()

            self.status.set(
                "Project saved."
            )

        except Exception as exc:

            messagebox.showerror(
                "Save Error",
                str(exc),
            )

    def require_project(
        self,
    ):

        if (
            getattr(
                self.project,
                "project_directory",
                None,
            )
            is None
        ):

            messagebox.showwarning(
                "Project Required",
                "Create or open a project first.",
            )

            return False

        return True

    # ============================================================
    # MOLECULE IMPORT
    # ============================================================

    def import_molecule(self):
        if not self.require_project():
            return

        filenames = filedialog.askopenfilenames(
            title="Import Molecules",
            initialdir=self._default_dialog_directory(),
            filetypes=[
                ("Structure files", "*.sdf *.sd *.mol *.mol2 *.smi *.cdxml *.cdx"),
                ("ChemDraw files", "*.cdxml *.cdx"),
                ("All files", "*.*"),
            ],
        )
        if not filenames:
            return

        imported_ids = []
        failures = []
        skipped_records = 0
        existing_names = {
            str(compound.get("name", "")).strip().casefold()
            for compound in self.project.compounds.values()
        }

        def unique_name(candidate):
            base_name = candidate.strip() or "Imported_molecule"
            name = base_name
            suffix = 2
            while name.casefold() in existing_names:
                name = f"{base_name}_{suffix}"
                suffix += 1
            existing_names.add(name.casefold())
            return name

        for filename in filenames:
            path = Path(filename)
            try:
                if path.suffix.lower() in (".sdf", ".sd", ".cdxml", ".cdx"):
                    records = []
                    if path.suffix.lower() in (".cdxml", ".cdx"):
                        obabel = (self.project.active_config or {}).get("obabel") or "obabel"
                        supplier = load_chemdraw_molecules(path, obabel=obabel)
                    else:
                        supplier = Chem.SDMolSupplier(str(path), removeHs=False)
                    for record_number, molecule in enumerate(supplier, start=1):
                        if molecule is None:
                            skipped_records += 1
                            continue
                        records.append((record_number, molecule))
                    if not records:
                        failures.append(f"{path.name}: no valid molecules found")
                        continue

                    for record_number, molecule in records:
                        default_name = (
                            path.stem
                            if len(records) == 1
                            else f"{path.stem}_{record_number:03d}"
                        )
                        name = unique_name(default_name)
                        try:
                            compound_id = self.project.add_compound(
                                molecule,
                                name=name,
                                source=str(path),
                                save=False,
                            )
                            imported_ids.append(compound_id)
                        except Exception as exc:
                            failures.append(f"{path.name}, record {record_number}: {exc}")
                    continue

                molecule = load_molecule(str(path))
                name = unique_name(path.stem)
                compound_id = self.project.add_compound(
                    molecule,
                    name=name,
                    source=str(path),
                    save=False,
                )
                imported_ids.append(compound_id)
            except Exception as exc:
                failures.append(f"{path.name}: {exc}")

        if not imported_ids:
            detail = "\n".join(failures[:12]) or "No valid structures were found."
            messagebox.showerror("Import Error", detail, parent=self.root)
            return

        try:
            self.project.save()
        except Exception as exc:
            messagebox.showerror("Import Error", f"Imported structures could not be saved: {exc}", parent=self.root)
            return

        self.refresh_table()
        self.current_id = imported_ids[-1]
        self.tree.selection_set(str(self.current_id))
        self.status.set(f"Imported {len(imported_ids)} molecule(s) from {len(filenames)} file(s).")

        if failures or skipped_records:
            details = failures[:10]
            if skipped_records:
                details.append(f"Skipped {skipped_records} invalid SDF record(s).")
            if len(failures) > 10:
                details.append(f"Plus {len(failures) - 10} additional file/record error(s).")
            messagebox.showwarning(
                "Import completed with skipped entries",
                f"Imported {len(imported_ids)} molecule(s).\n\n" + "\n".join(details),
                parent=self.root,
            )

    def draw_molecule(self):
        """Open Ketcher and import its exported MOL/SDF as a project molecule."""
        if not self.require_project():
            return
        if not webbrowser.open_new_tab("https://lifescience.opensource.epam.com/ketcher/"):
            messagebox.showerror("Draw Molecule", "Could not open the Ketcher drawing editor in your browser.")
            return
        messagebox.showinfo(
            "Draw Molecule",
            "Draw your molecule in Ketcher, export it as MOL or SDF, then return here and choose the exported file.",
            parent=self.root,
        )
        self.import_molecule()

    # ============================================================
    # DOCKING TARGETS
    # ============================================================

    def docking_targets(
        self,
    ):

        try:

            return self.project.docking_targets()

        except AttributeError:

            targets = set()

            for compound in (
                self.project.compounds.values()
            ):

                results = compound.get(
                    "docking_results",
                    [],
                )

                if isinstance(
                    results,
                    dict,
                ):

                    results = [

                        dict(
                            value,
                            target_name=key,
                        )

                        for key, value
                        in results.items()
                    ]

                for result in results:

                    name = result.get(
                        "target_name",
                        result.get(
                            "target",
                            "",
                        ),
                    )

                    if name:
                        targets.add(name)

            return sorted(
                targets
            )

    # ============================================================
    # TABLE
    # ============================================================

    def _preferred_pose_display(self, compound_id, target):
        result = self.project.get_docking_result(compound_id, target)
        if not result:
            return ""
        pose_number = result.get("preferred_pose", 1)
        score = result.get("preferred_score")
        if score is None:
            for item in result.get("pose_scores", []):
                if int(item.get("pose", 1)) == int(pose_number):
                    score = item.get("score")
                    break
        if score is None:
            score = result.get("score")
        try:
            return f"Pose {int(pose_number)}: {float(score):.2f}"
        except (TypeError, ValueError):
            return f"Pose {pose_number}"

    def get_table_columns(
        self,
    ):

        return [

            "ID",

            "Name",

            "Generation",

            "Parent",

            "Operation",

            "MW",

            "LogP",

            "TPSA",

            "HBD",

            "HBA",

            "RotB",

            "Rings",

            "Activity",

            "Units",

            "pActivity",

        ] + [
            column
            for target in self.docking_targets()
            for column in (target, f"{target} Preferred Pose")
        ]

    def refresh_table(
        self,
    ):

        columns = (
            self.get_table_columns()
        )

        for item in (
            self.tree.get_children()
        ):

            self.tree.delete(
                item
            )

        self.tree[
            "columns"
        ] = columns

        for column in columns:

            self.tree.heading(

                column,

                text=column,

                command=lambda c=column:
                    self.sort_table(c),
            )

            self.tree.column(

                column,

                width=110,

                anchor="center",
            )

        self.tree.column(
            "ID",
            width=95,
        )

        self.tree.column(
            "Name",
            width=260,
        )

        self.tree.column(
            "Parent",
            width=230,
        )

        self.tree.column(
            "Operation",
            width=160,
        )

        for target in self.docking_targets():
            self.tree.column(f"{target} Preferred Pose", width=155)

        for compound_id, compound in (
            self.project.compounds.items()
        ):

            properties = compound.get(
                "properties",
                {},
            )

            activity_type, activity_value, activity_unit, pactivity = (
                self._activity(
                    compound
                )
            )

            parent_id = str(compound.get("parent_id", "") or "")
            parent_record = self.project.compounds.get(parent_id, {})
            parent_display = (
                f"{parent_record.get('name', parent_id)} [{parent_id}]"
                if parent_id
                else ""
            )

            row = [

                compound_id,

                compound.get(
                    "name",
                    compound_id,
                ),

                compound.get(
                    "generation",
                    "",
                ),

                parent_display,

                compound.get(
                    "sar_operation",
                    compound.get(
                        "operation",
                        "",
                    ),
                ),

                properties.get(
                    "MW",
                    "",
                ),

                properties.get(
                    "LogP",
                    properties.get(
                        "cLogP",
                        "",
                    ),
                ),

                properties.get(
                    "TPSA",
                    "",
                ),

                properties.get(
                    "HBD",
                    "",
                ),

                properties.get(
                    "HBA",
                    "",
                ),

                properties.get(
                    "RotB",
                    "",
                ),

                properties.get(
                    "Rings",
                    "",
                ),

                (
                    ""
                    if activity_value is None
                    else f"{activity_value:g}"
                ),

                (
                    activity_unit
                    if activity_value is not None
                    else ""
                ),

                (
                    ""
                    if pactivity is None
                    else f"{pactivity:.2f}"
                ),
            ]

            for target in (
                self.docking_targets()
            ):

                score = (
                    self.project
                    .get_docking_score(
                        compound_id,
                        target,
                    )
                )

                if score is None:

                    row.append(
                        ""
                    )

                else:

                    try:

                        row.append(
                            f"{float(score):.2f}"
                        )

                    except (
                        TypeError,
                        ValueError,
                    ):

                        row.append(
                            str(score)
                        )

                row.append(
                    self._preferred_pose_display(compound_id, target)
                )

            self.tree.insert(

                "",

                "end",

                iid=str(
                    compound_id
                ),

                values=row,
            )

        self.apply_score_coloring()

    def sort_table(
        self,
        column,
    ):

        if column == "Generation":
            if self.sort_column == column:
                self.sort_reverse = not self.sort_reverse
            else:
                self.sort_column = column
                self.sort_reverse = False
            self.sort_by_generation_hierarchy()
            return

        children = list(
            self.tree.get_children()
        )

        if not children:
            return

        column_index = list(
            self.tree[
                "columns"
            ]
        ).index(
            column
        )

        values = []

        for item in children:

            raw = self.tree.item(
                item,
                "values",
            )[column_index]

            try:

                sort_value = float(
                    raw
                )

            except (
                TypeError,
                ValueError,
            ):

                sort_value = str(
                    raw
                ).lower()

            values.append(
                (
                    sort_value,
                    item,
                )
            )

        if self.sort_column == column:

            self.sort_reverse = (
                not self.sort_reverse
            )

        else:

            self.sort_column = column

            self.sort_reverse = False

        values.sort(

            key=lambda value:
                value[0],

            reverse=self.sort_reverse,
        )

        for index, (
            _,
            item,
        ) in enumerate(
            values
        ):

            self.tree.move(
                item,
                "",
                index,
            )

    def sort_by_generation_hierarchy(self):
        """Order each root compound before its descendants, recursively."""
        compounds = self.project.compounds
        children_by_parent = {compound_id: [] for compound_id in compounds}
        roots = []

        for compound_id, compound in compounds.items():
            parent_id = str(compound.get("parent_id", "") or "")
            if parent_id in compounds and parent_id != compound_id:
                children_by_parent[parent_id].append(compound_id)
            else:
                roots.append(compound_id)

        def sort_key(compound_id):
            compound = compounds[compound_id]
            try:
                generation = int(compound.get("generation", 0) or 0)
            except (TypeError, ValueError):
                generation = 0
            name = str(compound.get("name", compound_id)).casefold()
            return generation, name, str(compound_id)

        ordered_ids = []
        visited = set()

        def visit(compound_id):
            if compound_id in visited:
                return
            visited.add(compound_id)
            ordered_ids.append(compound_id)
            siblings = sorted(
                children_by_parent.get(compound_id, []),
                key=sort_key,
                reverse=self.sort_reverse,
            )
            for child_id in siblings:
                visit(child_id)

        for root_id in sorted(roots, key=sort_key, reverse=self.sort_reverse):
            visit(root_id)

        for remaining_id in sorted(compounds, key=sort_key, reverse=self.sort_reverse):
            visit(remaining_id)

        for index, compound_id in enumerate(ordered_ids):
            item_id = str(compound_id)
            if self.tree.exists(item_id):
                self.tree.move(item_id, "", index)

    def apply_score_coloring(
        self,
    ):

        targets = (
            self.docking_targets()
        )

        all_scores = []

        for compound_id in (
            self.project.compounds
        ):

            for target in targets:

                score = (
                    self.project
                    .get_docking_score(
                        compound_id,
                        target,
                    )
                )

                if score is not None:

                    try:

                        all_scores.append(
                            float(score)
                        )

                    except (
                        TypeError,
                        ValueError,
                    ):

                        pass

        if not all_scores:

            return

        minimum = min(
            all_scores
        )

        maximum = max(
            all_scores
        )

        self.tree.tag_configure(
            "best",
            background="#B8D8FF",
        )

        self.tree.tag_configure(
            "moderate",
            background="#F4F4F4",
        )

        self.tree.tag_configure(
            "weak",
            background="#FFB8B8",
        )

        for compound_id in (
            self.project.compounds
        ):

            scores = []

            for target in targets:

                score = (
                    self.project
                    .get_docking_score(
                        compound_id,
                        target,
                    )
                )

                if score is not None:

                    try:

                        scores.append(
                            float(score)
                        )

                    except (
                        TypeError,
                        ValueError,
                    ):

                        pass

            if not scores:
                continue

            best = min(
                scores
            )

            if maximum == minimum:

                fraction = 0.5

            else:

                fraction = (

                    best - minimum

                ) / (

                    maximum - minimum
                )

            if fraction < 0.33:

                tag = "best"

            elif fraction < 0.66:

                tag = "moderate"

            else:

                tag = "weak"

            if self.tree.exists(
                str(compound_id)
            ):

                self.tree.item(
                    str(compound_id),
                    tags=(tag,),
                )

    def on_table_selection(
        self,
        event=None,
    ):

        selected = (
            self.tree.selection()
        )

        self.current_id = (
            selected[0]
            if selected
            else None
        )

    # ============================================================
    # STRUCTURE DISPLAY
    # ============================================================

    def require_selection(
        self,
    ):

        if not self.current_id:

            messagebox.showwarning(
                "No Compound Selected",
                "Select a compound first.",
            )

            return False

        if (
            self.current_id
            not in self.project.compounds
        ):

            return False

        return True

    def _render_structure_window(
        self,
        mol,
        title,
        width=950,
        height=700,
    ):

        window = tk.Toplevel(
            self.root
        )

        window.title(
            title
        )

        window.geometry(
            "1050x800"
        )

        display_mode = tk.StringVar(
            value="Atoms"
        )

        image_label = ttk.Label(
            window
        )

        image_label.pack(
            fill="both",
            expand=True,
            padx=10,
            pady=10,
        )

        controls = ttk.Frame(
            window,
            padding=8,
        )

        controls.pack(
            fill="x",
            side="bottom",
        )

        ttk.Label(
            controls,
            text="Labels:",
        ).pack(
            side="left"
        )

        label_box = ttk.Combobox(
            controls,
            textvariable=display_mode,
            values=[
                "Atoms",
                "Bonds",
                "Both",
                "None",
            ],
            state="readonly",
            width=10,
        )

        label_box.pack(
            side="left",
            padx=5,
        )

        def render():

            display = (
                display_mode.get()
            )

            png = molecule_image(

                mol,

                width=width,

                height=height,

                atom_indices=display in (
                    "Atoms",
                    "Both",
                ),

                bond_indices=display in (
                    "Bonds",
                    "Both",
                ),
            )

            temporary = tempfile.NamedTemporaryFile(
                suffix=".png",
                delete=False,
            )

            temporary.write(
                png
            )

            temporary.close()

            pil_image = Image.open(
                temporary.name
            )

            photo = ImageTk.PhotoImage(
                pil_image
            )

            image_label.configure(
                image=photo
            )

            image_label.image = photo

            pil_image.close()

            try:
                os.unlink(
                    temporary.name
                )
            except OSError:
                pass

        label_box.bind(
            "<<ComboboxSelected>>",
            lambda event:
                render(),
        )

        ttk.Button(
            controls,
            text="Atom Map",
            command=lambda:
                self.show_atom_map(
                    mol
                ),
        ).pack(
            side="left",
            padx=5,
        )

        ttk.Button(
            controls,
            text="Bond Map",
            command=lambda:
                self.show_bond_map(
                    mol
                ),
        ).pack(
            side="left",
            padx=5,
        )

        render()

        return window

    def view_structure(
        self,
    ):

        if not self.require_selection():

            return

        try:

            mol = (
                self.project
                .get_molecule(
                    self.current_id
                )
            )

            self._render_structure_window(

                mol,

                (
                    "Structure - "
                    + self._compound_name(
                        self.current_id
                    )
                ),
            )

        except Exception as exc:

            messagebox.showerror(
                "Structure Viewer Error",
                str(exc),
            )

    def export_selected_chemdraw(self):
        """Export selected project molecules as individual ChemDraw CDXML files."""
        compound_ids = self._selected_ids()
        if not compound_ids:
            messagebox.showinfo(
                "ChemDraw Export",
                "Select one or more molecules in the table first.",
            )
            return

        output_dir = filedialog.askdirectory(
            title="Choose a folder for ChemDraw structure files",
            initialdir=self._default_dialog_directory(),
        )
        if not output_dir:
            return

        obabel = (self.project.active_config or {}).get("obabel") or "obabel"
        exported = []
        failures = []
        for compound_id in compound_ids:
            try:
                compound = self.project.compounds[compound_id]
                name = str(compound.get("name") or compound_id)
                stem = f"{safe_filename(name)}_{safe_filename(compound_id)}"
                destination = Path(output_dir) / f"{stem}.cdxml"
                suffix = 2
                while destination.exists():
                    destination = Path(output_dir) / f"{stem}_{suffix}.cdxml"
                    suffix += 1

                write_cdxml(
                    self.project.get_molecule(compound_id),
                    destination,
                    title=name,
                    obabel=obabel,
                )
                exported.append(destination)
            except Exception as exc:
                failures.append(f"{self._compound_name(compound_id)}: {exc}")

        if exported:
            self.status.set(f"Exported {len(exported)} ChemDraw CDXML structure(s).")
        if failures:
            messagebox.showwarning(
                "ChemDraw Export",
                f"Exported {len(exported)} of {len(compound_ids)} selected molecule(s).\n\n"
                + "\n".join(failures[:8]),
            )
        elif exported:
            messagebox.showinfo(
                "ChemDraw Export",
                f"Exported {len(exported)} ChemDraw CDXML file(s) to:\n{output_dir}",
            )

    def export_selected_sdf(self):
        """Export each selected project molecule as an individual SDF file."""
        compound_ids = [
            compound_id
            for compound_id in self._selected_ids()
            if compound_id in self.project.compounds
        ]
        if not compound_ids:
            messagebox.showinfo(
                "SDF Export",
                "Select one or more molecules in the table first.",
            )
            return

        output_dir = filedialog.askdirectory(
            title="Choose a folder for selected SDF structure files",
            initialdir=self._default_dialog_directory(),
        )
        if not output_dir:
            return

        exported = []
        failures = []
        for compound_id in compound_ids:
            writer = None
            destination = None
            try:
                compound = self.project.compounds[compound_id]
                name = str(compound.get("name") or compound_id)
                stem = f"{safe_filename(name)}_{safe_filename(compound_id)}"
                destination = Path(output_dir) / f"{stem}.sdf"
                suffix = 2
                while destination.exists():
                    destination = Path(output_dir) / f"{stem}_{suffix}.sdf"
                    suffix += 1

                mol = Chem.Mol(self.project.get_molecule(compound_id))
                mol.SetProp("_Name", name)
                mol.SetProp("AutoSAR_Compound_ID", str(compound_id))
                mol.SetProp("AutoSAR_Name", name)
                mol.SetProp("AutoSAR_SMILES", molecule_to_smiles(mol))
                parent_id = str(compound.get("parent_id") or "")
                if parent_id:
                    mol.SetProp("AutoSAR_Parent_ID", parent_id)
                mol.SetProp(
                    "AutoSAR_Generation",
                    str(compound.get("generation", 0)),
                )

                writer = Chem.SDWriter(str(destination))
                writer.write(mol)
                writer.close()
                writer = None
                exported.append(destination)
            except Exception as exc:
                if writer is not None:
                    writer.close()
                if destination is not None and destination.exists():
                    destination.unlink()
                failures.append(
                    f"{self._compound_name(compound_id)}: {exc}"
                )

        if exported:
            self.status.set(f"Exported {len(exported)} individual SDF file(s).")
        if failures:
            messagebox.showwarning(
                "SDF Export",
                f"Exported {len(exported)} of {len(compound_ids)} selected molecule(s) to:\n"
                f"{output_dir}\n\n" + "\n".join(failures[:8]),
            )
        elif exported:
            messagebox.showinfo(
                "SDF Export",
                f"Exported {len(exported)} individual SDF file(s) to:\n{output_dir}",
            )

    def show_selected_atom_map(
        self,
    ):

        if self.require_selection():

            self.show_atom_map(
                self.project.get_molecule(
                    self.current_id
                )
            )

    def show_selected_bond_map(
        self,
    ):

        if self.require_selection():

            self.show_bond_map(
                self.project.get_molecule(
                    self.current_id
                )
            )

    def show_atom_map(
        self,
        mol,
    ):

        window = tk.Toplevel(
            self.root
        )

        window.title(
            "Atom Map"
        )

        columns = [

            "Atom",

            "Element",

            "Atomic Number",

            "Aromatic",

            "Degree",

            "Formal Charge",

            "Hydrogens",

            "Neighbors",
        ]

        tree = ttk.Treeview(

            window,

            columns=columns,

            show="headings",
        )

        for column in columns:

            tree.heading(
                column,
                text=column,
            )

            tree.column(
                column,
                width=110,
            )

        tree.pack(
            fill="both",
            expand=True,
        )

        for atom in atom_information(
            mol
        ):

            tree.insert(

                "",

                "end",

                values=(

                    atom.get(
                        "index",
                        "",
                    ),

                    atom.get(
                        "symbol",
                        "",
                    ),

                    atom.get(
                        "atomic_number",
                        "",
                    ),

                    atom.get(
                        "aromatic",
                        "",
                    ),

                    atom.get(
                        "degree",
                        "",
                    ),

                    atom.get(
                        "formal_charge",
                        "",
                    ),

                    atom.get(
                        "hydrogens",
                        "",
                    ),

                    atom.get(
                        "neighbors",
                        "",
                    ),
                ),
            )

    def show_bond_map(
        self,
        mol,
    ):

        window = tk.Toplevel(
            self.root
        )

        window.title(
            "Bond Map"
        )

        columns = [

            "Bond",

            "Atom A",

            "Atom B",

            "Type",

            "Aromatic",
        ]

        tree = ttk.Treeview(

            window,

            columns=columns,

            show="headings",
        )

        for column in columns:

            tree.heading(
                column,
                text=column,
            )

            tree.column(
                column,
                width=120,
            )

        tree.pack(
            fill="both",
            expand=True,
        )

        for bond in bond_information(
            mol
        ):

            tree.insert(

                "",

                "end",

                values=(

                    bond.get(
                        "index",
                        "",
                    ),

                    bond.get(
                        "atom_a",
                        "",
                    ),

                    bond.get(
                        "atom_b",
                        "",
                    ),

                    bond.get(
                        "type",
                        "",
                    ),

                    bond.get(
                        "aromatic",
                        "",
                    ),
                ),
            )

    # ============================================================
    # SAR WINDOW
    # ============================================================

    def open_sar_window(
        self,
    ):

        if not self.require_selection():

            return

        mol = (
            self.project
            .get_molecule(
                self.current_id
            )
        )

        window = tk.Toplevel(
            self.root
        )

        window.title(
            "Generate SAR"
        )

        window.geometry(
            "1500x850"
        )

        image_frame = ttk.Frame(
            window
        )

        image_frame.pack(

            side="left",

            fill="both",

            expand=True,

            padx=10,

            pady=10,
        )

        controls = ttk.Frame(

            window,

            padding=15,

            width=420,
        )

        controls.pack(

            side="right",

            fill="y",
        )

        display_mode = tk.StringVar(
            value="Atoms"
        )

        operation = tk.StringVar(
            value="Link atoms"
        )

        atom_a = tk.StringVar()

        atom_b = tk.StringVar()

        bond_number = tk.StringVar()

        keep_atom = tk.StringVar()

        library = tk.StringVar()

        instruction = tk.StringVar()

        image_label = ttk.Label(
            image_frame
        )

        image_label.pack(
            fill="both",
            expand=True,
        )

        def render():

            display = (
                display_mode.get()
            )

            png = molecule_image(

                mol,

                width=1000,

                height=750,

                atom_indices=display in (
                    "Atoms",
                    "Both",
                ),

                bond_indices=display in (
                    "Bonds",
                    "Both",
                ),
            )

            temporary = tempfile.NamedTemporaryFile(
                suffix=".png",
                delete=False,
            )

            temporary.write(
                png
            )

            temporary.close()

            pil_image = Image.open(
                temporary.name
            )

            photo = ImageTk.PhotoImage(
                pil_image
            )

            image_label.configure(
                image=photo
            )

            image_label.image = photo

            pil_image.close()

            try:
                os.unlink(
                    temporary.name
                )
            except OSError:
                pass

        ttk.Label(
            controls,
            text="Structure Labels",
        ).pack(
            anchor="w"
        )

        label_box = ttk.Combobox(

            controls,

            textvariable=display_mode,

            values=[
                "Atoms",
                "Bonds",
                "Both",
                "None",
            ],

            state="readonly",
        )

        label_box.pack(
            fill="x",
            pady=(0, 10),
        )

        label_box.bind(
            "<<ComboboxSelected>>",
            lambda event:
                render(),
        )

        ttk.Button(
            controls,
            text="Atom Map",
            command=lambda:
                self.show_atom_map(
                    mol
                ),
        ).pack(
            fill="x",
            pady=2,
        )

        ttk.Button(
            controls,
            text="Bond Map",
            command=lambda:
                self.show_bond_map(
                    mol
                ),
        ).pack(
            fill="x",
            pady=2,
        )

        ttk.Separator(
            controls,
            orient="horizontal",
        ).pack(
            fill="x",
            pady=10,
        )

        ttk.Label(
            controls,
            text="SAR Operation",
        ).pack(
            anchor="w"
        )

        operation_box = ttk.Combobox(

            controls,

            textvariable=operation,

            values=[

                "Link atoms",

                "Insert into bond",

                "Replace atom",

                "Replace functional group",

                "Delete atom",

                "Delete functional group",
            ],

            state="readonly",
        )

        operation_box.pack(
            fill="x"
        )

        ttk.Label(
            controls,
            textvariable=instruction,
            wraplength=390,
            justify="left",
        ).pack(
            fill="x",
            pady=10,
        )

        input_frame = ttk.Frame(
            controls
        )

        input_frame.pack(
            fill="x"
        )

        input_frame.columnconfigure(
            1,
            weight=1,
        )

        fields = {}

        def add_field(
            name,
            variable,
            row,
        ):

            label = ttk.Label(
                input_frame,
                text=name,
            )

            entry = ttk.Entry(
                input_frame,
                textvariable=variable,
            )

            fields[
                name
            ] = (
                label,
                entry,
            )

            label.grid(
                row=row,
                column=0,
                sticky="w",
                pady=4,
            )

            entry.grid(
                row=row,
                column=1,
                sticky="ew",
                pady=4,
            )

        def hide_field(
            name,
        ):

            label, entry = fields[
                name
            ]

            label.grid_remove()

            entry.grid_remove()

        def show_field(
            name,
            row,
        ):

            label, entry = fields[
                name
            ]

            label.grid(
                row=row,
                column=0,
                sticky="w",
                pady=4,
            )

            entry.grid(
                row=row,
                column=1,
                sticky="ew",
                pady=4,
            )

        add_field(
            "Atom A",
            atom_a,
            0,
        )

        add_field(
            "Atom B",
            atom_b,
            1,
        )

        add_field(
            "Bond Number",
            bond_number,
            2,
        )

        add_field(
            "Keep Atom",
            keep_atom,
            3,
        )

        library_label = ttk.Label(
            input_frame,
            text="Library",
        )

        library_box = ttk.Combobox(
            input_frame,
            textvariable=library,
            state="readonly",
        )

        def update_operation(
            *args,
        ):

            for name in fields:

                hide_field(
                    name
                )

            library_label.grid_remove()

            library_box.grid_remove()

            op = operation.get()

            if op == "Link atoms":

                instruction.set(

                    "Required: Atom A + Atom B + linker library.\\n\\n"
                    "Select the two attachment atoms. This operation "
                    "can be used for linker-style SAR between positions "
                    "that are directly bonded."
                )

                show_field(
                    "Atom A",
                    0,
                )

                show_field(
                    "Atom B",
                    1,
                )

                library_box[
                    "values"
                ] = list(
                    LINKER_LIBRARIES.keys()
                )

                if library_box[
                    "values"
                ]:

                    library.set(
                        library_box[
                            "values"
                        ][0]
                    )

                library_label.grid(
                    row=4,
                    column=0,
                    sticky="w",
                    pady=4,
                )

                library_box.grid(
                    row=4,
                    column=1,
                    sticky="ew",
                    pady=4,
                )

            elif op == "Insert into bond":

                instruction.set(

                    "Required: Bond Number + linker library.\\n\\n"
                    "The selected bond is removed and a linker is "
                    "inserted between its two atoms. Switch the "
                    "structure labels to Bonds or Both to identify "
                    "the bond number."
                )

                show_field(
                    "Bond Number",
                    0,
                )

                library_box[
                    "values"
                ] = list(
                    LINKER_LIBRARIES.keys()
                )

                if library_box[
                    "values"
                ]:

                    library.set(
                        library_box[
                            "values"
                        ][0]
                    )

                library_label.grid(
                    row=4,
                    column=0,
                    sticky="w",
                    pady=4,
                )

                library_box.grid(
                    row=4,
                    column=1,
                    sticky="ew",
                    pady=4,
                )

            elif op == "Replace atom":

                instruction.set(

                    "Required: Atom Number + replacement library.\\n\\n"
                    "The selected atom is replaced with each member "
                    "of the selected replacement library. Products "
                    "that cannot be sanitized are rejected."
                )

                show_field(
                    "Atom A",
                    0,
                )

                library_box[
                    "values"
                ] = list(
                    REPLACEMENT_LIBRARIES.keys()
                )

                if library_box[
                    "values"
                ]:

                    library.set(
                        library_box[
                            "values"
                        ][0]
                    )

                library_label.grid(
                    row=4,
                    column=0,
                    sticky="w",
                    pady=4,
                )

                library_box.grid(
                    row=4,
                    column=1,
                    sticky="ew",
                    pady=4,
                )

            elif op == "Delete atom":

                instruction.set(

                    "Required: Atom Number.\\n\\n"
                    "The selected atom is removed and RDKit "
                    "attempts to sanitize the resulting structure."
                )

                show_field(
                    "Atom A",
                    0,
                )

            elif op == "Delete functional group":

                instruction.set(

                    "Required: Bond Number + Keep Atom.\\n\\n"
                    "The selected bond is treated as the attachment "
                    "point. The fragment opposite the Keep Atom is removed."
                )

                show_field(
                    "Bond Number",
                    0,
                )

                show_field(
                    "Keep Atom",
                    1,
                )

            elif op == "Replace functional group":

                instruction.set(
                    "Required: Bond Number + Keep Atom + substituent library.\\n\\n"
                    "The fragment across the selected bond is replaced. Each drawn substituent uses one terminal wildcard (*) as its attachment point."
                )

                show_field("Bond Number", 0)
                show_field("Keep Atom", 1)
                library_box["values"] = list(SUBSTITUENT_LIBRARIES.keys())
                if library_box["values"]:
                    library.set(library_box["values"][0])
                library_label.grid(row=4, column=0, sticky="w", pady=4)
                library_box.grid(row=4, column=1, sticky="ew", pady=4)

        operation.trace_add(
            "write",
            update_operation,
        )

        update_operation()

        def generate():

            try:

                op = operation.get()

                if op == "Link atoms":

                    products = linker_library(

                        mol,

                        int(
                            atom_a.get()
                        ),

                        int(
                            atom_b.get()
                        ),

                        library.get(),
                    )

                elif op == "Insert into bond":

                    products = bond_linker_library(

                        mol,

                        int(
                            bond_number.get()
                        ),

                        library.get(),
                    )

                elif op == "Replace atom":

                    products = replacement_library(

                        mol,

                        int(
                            atom_a.get()
                        ),

                        library.get(),
                    )

                elif op == "Delete atom":

                    product = delete_atom(

                        mol,

                        int(
                            atom_a.get()
                        ),
                    )

                    products = []

                    if product is not None:

                        products.append(
                            (
                                "deleted_atom",
                                product,
                            )
                        )

                elif op == "Delete functional group":

                    product = (
                        delete_functional_group(

                            mol,

                            int(
                                bond_number.get()
                            ),

                            int(
                                keep_atom.get()
                            ),
                        )
                    )

                    products = []

                    if product is not None:

                        products.append(
                            (
                                "deleted_group",
                                product,
                            )
                        )

                elif op == "Replace functional group":

                    products = substituent_library(
                        mol,
                        int(bond_number.get()),
                        int(keep_atom.get()),
                        library.get(),
                    )

                else:

                    raise ValueError(
                        "Unknown SAR operation."
                    )

                if not products:

                    raise ValueError(
                        "No valid SAR products were generated."
                    )

                ids = (
                    self.project
                    .add_sar_products(

                        self.current_id,

                        products,

                        op,
                    )
                )

                self.refresh_table()

                self.status.set(

                    f"Generated {len(ids)} "
                    "SAR derivative(s)."
                )

                window.destroy()

            except Exception as exc:

                messagebox.showerror(
                    "SAR Generation Error",
                    str(exc),
                )

        ttk.Button(
            controls,
            text="Generate and Add Derivatives",
            command=generate,
        ).pack(
            fill="x",
            pady=20,
        )

        render()

    def open_reaction_enumeration_window(self):
        from .reaction_sequence_ui import show_reaction_sequence_window

        return show_reaction_sequence_window(self)
    # ============================================================
    # EXPERIMENTAL DATA
    # ============================================================

    def edit_experimental_data(
        self,
    ):

        if not self.require_selection():

            return

        compound_id = self.current_id
        compound = self._compound(
            compound_id
        )

        window = tk.Toplevel(
            self.root
        )

        window.title(
            "Experimental Activity"
        )

        window.geometry(
            "620x500"
        )

        ttk.Label(
            window,
            text=(
                "Compound: "
                + compound.get(
                    "name",
                    self.current_id,
                )
            ),
        ).pack(
            anchor="w",
            padx=15,
            pady=15,
        )

        form = ttk.Frame(
            window,
            padding=15,
        )

        form.pack(
            fill="x"
        )

        form.columnconfigure(
            1,
            weight=1,
        )

        activity_type = tk.StringVar(
            value=compound.get(
                "activity_type",
                "IC50",
            )
        )

        activity_value = tk.StringVar(
            value=str(
                compound.get(
                    "activity_value",
                    "",
                )
            )
        )

        activity_unit = tk.StringVar(
            value=compound.get(
                "activity_unit",
                "nM",
            )
        )

        ttk.Label(
            form,
            text="Measurement",
        ).grid(
            row=0,
            column=0,
            sticky="w",
            pady=5,
        )

        ttk.Combobox(
            form,
            textvariable=activity_type,
            values=[
                "IC50",
                "EC50",
                "Ki",
                "Kd",
                "Other",
            ],
            state="readonly",
        ).grid(
            row=0,
            column=1,
            sticky="ew",
            pady=5,
        )

        ttk.Label(
            form,
            text="Value",
        ).grid(
            row=1,
            column=0,
            sticky="w",
            pady=5,
        )

        ttk.Entry(
            form,
            textvariable=activity_value,
        ).grid(
            row=1,
            column=1,
            sticky="ew",
            pady=5,
        )

        ttk.Label(
            form,
            text="Units",
        ).grid(
            row=2,
            column=0,
            sticky="w",
            pady=5,
        )

        ttk.Combobox(
            form,
            textvariable=activity_unit,
            values=[
                "pM",
                "nM",
                "uM",
                "µM",
                "mM",
                "M",
            ],
            state="readonly",
        ).grid(
            row=2,
            column=1,
            sticky="ew",
            pady=5,
        )

        ttk.Label(
            form,
            text="Calculated pActivity",
        ).grid(
            row=3,
            column=0,
            sticky="w",
            pady=5,
        )

        calculated = tk.StringVar(
            value=""
        )

        ttk.Label(
            form,
            textvariable=calculated,
        ).grid(
            row=3,
            column=1,
            sticky="w",
            pady=5,
        )

        def update_pactivity(
            *args,
        ):

            try:

                value = float(
                    activity_value.get()
                )

                if value <= 0:

                    calculated.set(
                        ""
                    )

                    return

                factors = {

                    "pM": 1e-12,

                    "nM": 1e-9,

                    "uM": 1e-6,

                    "µM": 1e-6,

                    "mM": 1e-3,

                    "M": 1.0,
                }

                factor = factors.get(
                    activity_unit.get()
                )

                if factor is None:

                    calculated.set(
                        ""
                    )

                    return

                import math

                pactivity = -math.log10(
                    value * factor
                )

                calculated.set(
                    f"{pactivity:.3f}"
                )

            except (
                TypeError,
                ValueError,
            ):

                calculated.set(
                    ""
                )

        activity_value.trace_add(
            "write",
            update_pactivity,
        )

        activity_unit.trace_add(
            "write",
            update_pactivity,
        )

        update_pactivity()

        ttk.Label(
            window,
            text=(
                "Notes"
            ),
        ).pack(
            anchor="w",
            padx=15,
            pady=(10, 3),
        )

        notes = tk.Text(
            window,
            height=8,
            width=65,
        )

        notes.pack(
            fill="x",
            padx=15,
        )

        notes.insert(
            "1.0",
            compound.get(
                "notes",
                "",
            )
        )

        def save():

            raw = (
                activity_value
                .get()
                .strip()
            )

            if raw:

                try:

                    numeric = float(
                        raw
                    )

                    if numeric <= 0:

                        raise ValueError

                except ValueError:

                    messagebox.showerror(
                        "Invalid Activity",
                        "Activity value must be a positive number.",
                    )

                    return

            else:

                numeric = ""

            compound[
                "activity_type"
            ] = activity_type.get()

            compound[
                "activity_value"
            ] = numeric

            compound[
                "activity_unit"
            ] = activity_unit.get()

            compound[
                "notes"
            ] = notes.get(
                "1.0",
                "end",
            ).strip()

            self._save_project()

            self.refresh_table()

            window.destroy()

        ttk.Button(
            window,
            text="Save Experimental Data",
            command=save,
        ).pack(
            anchor="e",
            padx=15,
            pady=15,
        )

    # ============================================================
    # DOCKING CONFIGURATION
    # ============================================================

    def _all_project_configs(
        self,
    ):

        configs = []

        if self.project.active_config:

            configs.append(
                dict(
                    self.project.active_config
                )
            )

        if hasattr(
            self.project,
            "docking_configs",
        ):

            configs.extend(
                [
                    dict(
                        config
                    )

                    for config
                    in self.project.docking_configs
                ]
            )

        for name in (
            self.global_docking_configs.names()
        ):

            try:

                configs.append(
                    self.global_docking_configs.get(
                        name
                    )
                )

            except Exception:

                pass

        return configs

    def configure_docking(
        self,
    ):

        window = tk.Toplevel(
            self.root
        )

        window.title(
            "Docking Configuration"
        )

        window.geometry(
            "1000x850"
        )

        global_frame = ttk.LabelFrame(
            window,
            text="Reusable Global Configurations",
            padding=10,
        )

        global_frame.pack(
            fill="x",
            padx=10,
            pady=10,
        )

        selected = tk.StringVar()

        config_box = ttk.Combobox(
            global_frame,
            textvariable=selected,
            values=(
                self.global_docking_configs
                .names()
            ),
            state="readonly",
        )

        config_box.pack(
            side="left",
            fill="x",
            expand=True,
            padx=5,
        )

        fields = [

            "name",

            "receptor",

            "view_session",

            "flex_receptor",

            "center_x",

            "center_y",

            "center_z",

            "size_x",

            "size_y",

            "size_z",

            "exhaustiveness",

            "poses",

            "vina",

            "obabel",
        ]

        defaults = {

            "name":
                "Docking Configuration",

            "receptor":
                "",

            "view_session":
                "",

            "flex_receptor":
                "",

            "center_x":
                "",

            "center_y":
                "",

            "center_z":
                "",

            "size_x":
                "",

            "size_y":
                "",

            "size_z":
                "",

            "exhaustiveness":
                32,

            "poses":
                5,

            "vina":
                "vina",

            "obabel":
                "obabel",
        }

        variables = {}

        flexible = tk.BooleanVar(
            value=bool(
                self.project.active_config.get(
                    "flexible",
                    False,
                )
            )
        )

        form = ttk.Frame(
            window,
            padding=10,
        )

        form.pack(
            fill="both",
            expand=True,
        )

        form.columnconfigure(
            1,
            weight=1,
        )

        ttk.Checkbutton(
            form,
            text="Enable flexible receptor docking",
            variable=flexible,
        ).grid(
            row=0,
            column=0,
            columnspan=3,
            sticky="w",
            pady=6,
        )

        def browse_file(
            variable,
            title,
            filetypes,
        ):

            filename = (
                filedialog.askopenfilename(
                    title=title,
                    initialdir=self._default_dialog_directory(),
                    filetypes=filetypes,
                )
            )

            if filename:

                variable.set(
                    filename
                )

        for row, field in enumerate(
            fields,
            start=1,
        ):

            ttk.Label(
                form,
                text=field.replace(
                    "_",
                    " "
                ).title(),
            ).grid(
                row=row,
                column=0,
                sticky="w",
                pady=4,
            )

            value = (
                self.project.active_config.get(
                    field,
                    defaults[field],
                )
            )

            variable = tk.StringVar(
                value=str(value)
            )

            variables[field] = variable

            ttk.Entry(
                form,
                textvariable=variable,
                width=70,
            ).grid(
                row=row,
                column=1,
                sticky="ew",
                padx=5,
                pady=4,
            )

            if field == "receptor":

                ttk.Button(
                    form,
                    text="Browse",
                    command=lambda v=variable:
                        browse_file(
                            v,
                            "Select rigid receptor PDBQT",
                            [
                                (
                                    "PDBQT files",
                                    "*.pdbqt",
                                ),
                                (
                                    "PDB files",
                                    "*.pdb",
                                ),
                                (
                                    "All files",
                                    "*.*",
                                ),
                            ],
                        ),
                ).grid(
                    row=row,
                    column=2,
                )

            elif field == "flex_receptor":

                ttk.Button(
                    form,
                    text="Browse",
                    command=lambda v=variable:
                        browse_file(
                            v,
                            "Select flexible receptor PDBQT",
                            [
                                (
                                    "PDBQT files",
                                    "*.pdbqt",
                                ),
                                (
                                    "All files",
                                    "*.*",
                                ),
                            ],
                        ),
                ).grid(
                    row=row,
                    column=2,
                )

            elif field == "view_session":

                ttk.Button(
                    form,
                    text="Browse",
                    command=lambda v=variable:
                        browse_file(
                            v,
                            "Select PyMOL viewing session",
                            [
                                ("PyMOL session files", "*.pse"),
                                ("All files", "*.*"),
                            ],
                        ),
                ).grid(
                    row=row,
                    column=2,
                )

        ttk.Label(
            window,
            text=(
                "Docking receptor: AutoDock PDBQT used by Vina.\\n"
                "PyMOL view session (optional): a .pse file used as the structural background when inspecting poses.\\n"
                "Flexible docking: rigid receptor PDBQT plus the "
                "flexible-residue PDBQT file. A raw PDB can be browsed "
                "to locate it, but it must be converted before Vina docking."
            ),
            justify="left",
        ).pack(
            anchor="w",
            padx=20,
            pady=5,
        )

        def collect():

            config = {
                key: variable.get().strip()
                for key, variable in variables.items()
            }

            numeric = [

                "center_x",

                "center_y",

                "center_z",

                "size_x",

                "size_y",

                "size_z",
            ]

            for key in numeric:

                config[key] = float(
                    config[key]
                )

            config[
                "exhaustiveness"
            ] = int(
                config[
                    "exhaustiveness"
                ]
            )

            config[
                "poses"
            ] = int(
                config[
                    "poses"
                ]
            )

            config[
                "flexible"
            ] = flexible.get()

            return config

        def apply(
            config,
        ):

            # Older saved configurations have no viewing-session field.
            # Clear the entry so a previous configuration's PSE is not reused.
            if "view_session" in variables and "view_session" not in config:
                variables["view_session"].set(defaults["view_session"])

            for key, value in (
                config.items()
            ):

                if key == "flexible":

                    flexible.set(
                        bool(value)
                    )

                elif key in variables:

                    variables[
                        key
                    ].set(
                        str(value)
                    )

        def load_global():

            name = selected.get()

            if not name:
                return

            try:

                apply(
                    self.global_docking_configs.get(
                        name
                    )
                )

            except Exception as exc:

                messagebox.showerror(
                    "Configuration Error",
                    str(exc),
                )

        def save_project_config():

            try:

                config = collect()

                self.project.active_config = (
                    config
                )

                self._save_project()

                self.status.set(
                    "Project docking configuration saved."
                )

            except Exception as exc:

                messagebox.showerror(
                    "Configuration Error",
                    str(exc),
                )

        def save_global_config():

            try:

                config = collect()

                name = (
                    config.get(
                        "name",
                        ""
                    ).strip()
                )

                if not name:

                    name = (
                        simpledialog.askstring(
                            "Configuration Name",
                            "Configuration name:",
                            parent=window,
                        )
                    )

                if not name:
                    return

                config[
                    "name"
                ] = name

                self.global_docking_configs.add(
                    name,
                    config,
                )

                config_box[
                    "values"
                ] = (
                    self.global_docking_configs.names()
                )

                selected.set(
                    name
                )

            except Exception as exc:

                messagebox.showerror(
                    "Configuration Error",
                    str(exc),
                )

        def delete_global():

            name = selected.get()

            if not name:

                return

            if not messagebox.askyesno(

                "Delete Configuration",

                f"Delete global configuration '{name}'?",
            ):

                return

            self.global_docking_configs.delete(
                name
            )

            config_box[
                "values"
            ] = (
                self.global_docking_configs.names()
            )

            selected.set("")

        buttons = ttk.Frame(
            window,
            padding=10,
        )

        buttons.pack(
            fill="x"
        )

        ttk.Button(
            buttons,
            text="Load Global",
            command=load_global,
        ).pack(
            side="left",
            padx=3,
        )

        ttk.Button(
            buttons,
            text="Save Project",
            command=save_project_config,
        ).pack(
            side="left",
            padx=3,
        )

        ttk.Button(
            buttons,
            text="Save Global",
            command=save_global_config,
        ).pack(
            side="left",
            padx=3,
        )

        ttk.Button(
            buttons,
            text="Delete Global",
            command=delete_global,
        ).pack(
            side="left",
            padx=3,
        )

    # ============================================================
    # MULTI-TARGET DOCKING
    # ============================================================

    def available_docking_configs(
        self,
    ):

        configurations = {}

        if self.project.active_config:

            config = dict(
                self.project.active_config
            )

            name = (
                config.get(
                    "name"
                )
                or config.get(
                    "target_name"
                )
                or "Project Configuration"
            )

            configurations[
                name
            ] = config

        for name in (
            self.global_docking_configs.names()
        ):

            try:

                configurations[
                    name
                ] = (
                    self.global_docking_configs.get(
                        name
                    )
                )

            except Exception:

                continue

        return configurations

    def open_docking_campaign_window(
        self,
    ):

        configs = (
            self.available_docking_configs()
        )

        if not configs:

            messagebox.showwarning(

                "No Docking Configurations",

                "Create or load at least one docking configuration.",
            )

            return

        window = tk.Toplevel(
            self.root
        )

        window.title(
            "Docking Campaign"
        )

        window.geometry(
            "800x650"
        )

        ttk.Label(
            window,
            text=(
                "Select one or more docking targets. Each compound "
                "is tracked separately for every target."
            ),
            wraplength=740,
            justify="left",
        ).pack(
            anchor="w",
            padx=15,
            pady=15,
        )

        target_frame = ttk.LabelFrame(
            window,
            text="Docking Targets",
            padding=10,
        )

        target_frame.pack(
            fill="both",
            expand=True,
            padx=15,
            pady=10,
        )

        selections = {}

        for name in configs:

            variable = tk.BooleanVar(
                value=False
            )

            selections[
                name
            ] = variable

            ttk.Checkbutton(
                target_frame,
                text=name,
                variable=variable,
            ).pack(
                anchor="w",
                pady=4,
            )

        skip_existing = tk.BooleanVar(
            value=True
        )

        ttk.Checkbutton(
            window,
            text=(
                "Skip compounds already docked to each selected target"
            ),
            variable=skip_existing,
        ).pack(
            anchor="w",
            padx=15,
            pady=5,
        )

        selected_only = tk.BooleanVar(
            value=False
        )

        ttk.Checkbutton(
            window,
            text=(
                "Dock only compounds selected in the main table"
            ),
            variable=selected_only,
        ).pack(
            anchor="w",
            padx=15,
            pady=5,
        )

        def run():

            targets = [

                (
                    name,
                    configs[name],
                )

                for name, variable
                in selections.items()

                if variable.get()
            ]

            if not targets:

                messagebox.showwarning(
                    "No Targets",
                    "Select at least one docking target.",
                )

                return

            if selected_only.get():

                compound_ids = list(
                    self.tree.selection()
                )

            else:

                compound_ids = list(
                    self.project
                    .compounds
                    .keys()
                )

            if not compound_ids:

                messagebox.showwarning(
                    "No Compounds",
                    "No compounds were selected.",
                )

                return

            window.destroy()

            self.run_multi_target_docking_campaign(

                targets,

                compound_ids,

                skip_existing=skip_existing.get(),
            )

        ttk.Button(
            window,
            text="Run Docking Campaign",
            command=run,
        ).pack(
            fill="x",
            padx=15,
            pady=15,
        )

    def run_multi_target_docking_campaign(
        self,
        targets,
        compound_ids,
        skip_existing=True,
    ):

        jobs = []

        for compound_id in compound_ids:

            if (
                compound_id
                not in self.project.compounds
            ):

                continue

            for target_name, config in targets:

                already = (
                    self.project
                    .compound_docked_to_target(
                        compound_id,
                        target_name,
                    )
                )

                if (
                    skip_existing
                    and already
                ):

                    continue

                jobs.append(
                    (
                        compound_id,
                        target_name,
                        config,
                    )
                )

        if not jobs:

            messagebox.showinfo(
                "Docking Campaign",
                "No docking jobs remain.",
            )

            return

        failures = []

        completed = 0

        pose_stems = pose_file_stems(self.project.compounds)

        for job_number, (
            compound_id,
            target_name,
            config,
        ) in enumerate(
            jobs,
            start=1,
        ):

            compound_name = (
                self._compound_name(
                    compound_id
                )
            )

            self.status.set(

                f"Docking {compound_name} "
                f"against {target_name} "
                f"({job_number}/{len(jobs)})"
            )

            self.root.update_idletasks()

            try:

                result = (
                    self.dock_compound_to_target(

                        compound_id,

                        target_name,

                        config,
                        pose_stems[compound_id],
                    )
                )

                self.project.set_docking_result(

                    compound_id,

                    target_name,

                    result[
                        "score"
                    ],

                    result.get(
                        "poses_file"
                    ),

                    result.get(
                        "log_file"
                    ),
                    result.get("pose_scores"),
                )

                completed += 1

            except Exception as exc:

                failures.append(

                    f"{compound_name} -> "
                    f"{target_name}: {exc}"
                )

        self.refresh_table()

        self.status.set(
            "Docking campaign complete."
        )

        message = (
            f"{completed} docking job(s) completed."
        )

        if failures:

            message += (
                f"\\n\\n{len(failures)} "
                "job(s) failed."
            )

            message += (
                "\\n\\n"
                + "\\n".join(
                    failures[:10]
                )
            )

        messagebox.showinfo(
            "Docking Campaign",
            message,
        )

    def dock_compound_to_target(
        self,
        compound_id,
        target_name,
        config,
        pose_name=None,
    ):

        compound = (
            self.project
            .compounds[
                compound_id
            ]
        )

        compound_name = (
            compound.get(
                "name",
                compound_id,
            )
        )

        target_directory = (

            self.project
            .project_directory
            / "docking_results"
            / safe_filename(
                target_name
            )
        )

        target_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        config = dict(
            config
        )

        config[
            "name"
        ] = target_name

        config[
            "target_name"
        ] = target_name

        engine = DockingEngine(
            config
        )

        output_name = f"{compound_name}_{compound_id}"
        ligand_file = (
            engine.prepare_ligand(

                compound[
                    "mol"
                ],

                output_name,

                target_directory,
            )
        )

        return engine.dock(

            ligand_file,

            output_name,

            target_directory,
            self.project.project_directory / "Docking poses" / safe_filename(target_name),
            pose_name or pose_file_stems(self.project.compounds)[compound_id],
        )

    # ============================================================
    # PYMOl
    # ============================================================

    def configure_pymol(
        self,
    ):

        current = ""

        if hasattr(
            self.project,
            "settings",
        ):

            current = self.project.settings.get(
                "pymol_path",
                "",
            )

        if is_wsl():
            filetypes = [
                ("Linux executable", "*"),
                ("All files", "*"),
            ]
            title = "Select Linux PyMOL Executable (optional)"
        else:
            filetypes = [
                ("Windows executable", "*.exe"),
                ("All files", "*.*"),
            ]
            title = "Select PyMOL Executable"

        filename = filedialog.askopenfilename(
            title=title,
            initialdir=self._default_dialog_directory(),
            filetypes=filetypes,
        )

        if not filename:

            return

        if hasattr(
            self.project,
            "set_pymol_path",
        ):

            self.project.set_pymol_path(
                filename
            )

        else:

            if not hasattr(
                self.project,
                "settings",
            ):

                self.project.settings = {}

            self.project.settings[
                "pymol_path"
            ] = filename

            self.project.save()

        self.status.set(
            f"PyMOL configured: {filename}"
        )

    def _get_pymol_path(
        self,
    ):

        if hasattr(
            self.project,
            "settings",
        ):

            return self.project.settings.get(
                "pymol_path",
                "",
            )

        return ""

    def view_selected_pose(
        self,
    ):

        if not self.require_selection():

            return

        compound_id = self.current_id
        compound = self._compound(
            compound_id
        )

        results = compound.get(
            "docking_results",
            [],
        )

        if isinstance(
            results,
            dict,
        ):

            results = [

                dict(
                    value,
                    target_name=key,
                )

                for key, value
                in results.items()
            ]

        results = list(
            results
        )

        if not results:

            messagebox.showwarning(

                "No Docked Poses",

                "This compound has no stored docking results.",
            )

            return

        if len(results) == 1 and len(self._pose_score_entries(results[0])) <= 1:

            self._launch_pose_result(
                compound,
                results[0],
            )

            return

        window = tk.Toplevel(
            self.root
        )

        window.title(
            "Select Docked Pose"
        )

        window.geometry(
            "850x500"
        )

        ttk.Label(
            window,
            text=(
                "Select a score row. Open all poses to screen them together; "
                "the selected pose opens first and each PyMOL object is labeled with its score."
            ),
        ).pack(
            anchor="w",
            padx=10,
            pady=10,
        )

        columns = ["Target", "Pose", "Score (kcal/mol)", "Preferred", "Pose File"]

        tree = ttk.Treeview(

            window,

            columns=columns,

            show="headings",

            selectmode="browse",
        )

        for column in columns:

            tree.heading(
                column,
                text=column,
            )

            tree.column(column, width=250 if column == "Pose File" else (95 if column == "Preferred" else 150))

        tree.pack(
            fill="both",
            expand=True,
            padx=10,
            pady=10,
        )

        result_map = {}

        for index, result in enumerate(results):

            target = result.get(

                "target_name",

                result.get(
                    "target",
                    f"Target {index + 1}",
                ),
            )

            pose = result.get(
                "poses_file",
                "",
            )
            pose_scores = self._pose_score_entries(result)
            preferred_pose = result.get("preferred_pose", 1)
            for pose_item in pose_scores:
                iid = f"{index}:{pose_item.get('pose', 1)}"
                pose_number = pose_item.get("pose", 1)
                marker = "Current" if int(pose_number) == int(preferred_pose) else ""
                tree.insert("", "end", iid=iid, values=(target, pose_number, pose_item.get("score", ""), marker, pose))
                result_map[iid] = dict(
                    result,
                    pose_number=pose_item.get("pose", 1),
                    pose_score=pose_item.get("score", result.get("score")),
                )

        def store_preferred_pose(result, show_confirmation=True):
            pose_number = result.get("pose_number", 1)
            pose_score = result.get("pose_score")
            if pose_score is None:
                messagebox.showerror(
                    "Missing Pose Score",
                    "The selected pose does not have a stored docking score.",
                    parent=window,
                )
                return False
            target = result.get("target_name", result.get("target", ""))
            try:
                self.project.set_preferred_pose(
                    compound_id,
                    target,
                    pose_number,
                    pose_score,
                )
                for row_id, row_result in result_map.items():
                    row_target = row_result.get("target_name", row_result.get("target", ""))
                    row_values = list(tree.item(row_id, "values"))
                    row_values[3] = "Current" if row_target == target and int(row_result.get("pose_number", 1)) == int(pose_number) else ""
                    tree.item(row_id, values=row_values)
                self.refresh_table()
                if self.tree.exists(str(compound_id)):
                    self.tree.selection_set(str(compound_id))
                    self.tree.focus(str(compound_id))
                    self.current_id = str(compound_id)
                self.status.set(
                    f"Preferred pose for {target}: Pose {pose_number} ({float(pose_score):.2f} kcal/mol)."
                )
                if show_confirmation:
                    messagebox.showinfo(
                        "Preferred Pose Updated",
                        f"Pose {pose_number} ({float(pose_score):.2f} kcal/mol) is now shown in the main table for {target}.",
                        parent=window,
                    )
                return True
            except Exception as exc:
                messagebox.showerror("Preferred Pose Error", str(exc), parent=window)
                return False

        def set_preferred_selected():
            selected = tree.selection()
            if not selected:
                messagebox.showwarning(
                    "No Pose Selected",
                    "Select a score row first.",
                    parent=window,
                )
                return
            store_preferred_pose(result_map[selected[0]])

        def open_selected():

            selected = (
                tree.selection()
            )

            if not selected:

                messagebox.showwarning(

                    "No Pose Selected",

                    "Select a docking result first.",
                )

                return

            result = result_map[
                selected[0]
            ]

            if not store_preferred_pose(result, show_confirmation=False):
                return

            window.destroy()

            self._launch_pose_result(
                compound,
                result,
            )

        actions = ttk.Frame(window, padding=10)
        actions.pack(fill="x")
        ttk.Button(
            actions,
            text="Set Selected Score as Preferred",
            command=set_preferred_selected,
        ).pack(side="left", padx=(0, 8))
        ttk.Button(
            actions,
            text="Open Selected Pose",
            command=open_selected,
        ).pack(side="left", padx=(0, 8))
        ttk.Button(
            actions,
            text="Open All Poses for Selected Target",
            command=lambda: open_all_for_target(),
        ).pack(side="left")

        def open_all_for_target():
            selected = tree.selection()
            if not selected:
                messagebox.showwarning(
                    "Choose a Target",
                    "Select any pose row for the target whose full pose set you want to open.",
                    parent=window,
                )
                return
            result = result_map[selected[0]]
            if not store_preferred_pose(result, show_confirmation=False):
                return
            self._launch_pose_result(compound, result, all_poses=True)

    def _pose_score_entries(self, result):
        """Use saved per-pose scores, or recover them from Vina's PDBQT output."""
        saved = result.get("pose_scores") or []
        if len(saved) > 1:
            return saved
        pose_file = result.get("poses_file")
        recovered = []
        if pose_file and Path(pose_file).is_file():
            model_number = 0
            try:
                with open(pose_file, "r", encoding="utf-8", errors="ignore") as handle:
                    for line in handle:
                        if line.startswith("MODEL"):
                            try:
                                model_number = int(line.split()[1])
                            except (IndexError, ValueError):
                                model_number = len(recovered) + 1
                        elif "VINA RESULT:" in line:
                            try:
                                score = float(line.split("VINA RESULT:", 1)[1].split()[0])
                            except (IndexError, ValueError):
                                continue
                            recovered.append({"pose": model_number or len(recovered) + 1, "score": score})
            except OSError:
                pass
        if recovered:
            return recovered
        return saved or [{"pose": 1, "score": result.get("score", "")}]

    def _launch_pose_result(
        self,
        compound,
        result,
        all_poses=False,
    ):

        pose_file = result.get(
            "poses_file"
        )

        pose_number = result.get("pose_number")
        if not all_poses and pose_number and pose_file and Path(pose_file).exists():
            pose_file = self._extract_pose_model(pose_file, pose_number)

        if not pose_file:

            messagebox.showerror(

                "Missing Pose",

                "No pose file is associated with this docking result.",
            )

            return

        target_name = result.get(

            "target_name",

            result.get(
                "target",
                "",
            ),
        )

        config = None

        for candidate in (
            self._all_project_configs()
        ):

            candidate_name = candidate.get(

                "name",

                candidate.get(
                    "target_name",
                    "",
                ),
            )

            if candidate_name == target_name:

                config = candidate

                break

        if config is None:

            messagebox.showerror(

                "Configuration Not Found",

                (
                    f"No docking configuration named "
                    f"'{target_name}' could be found."
                ),
            )

            return

        receptor = config.get(
            "receptor"
        )

        flexible_receptor = None

        if config.get(
            "flexible",
            False,
        ):

            flexible_receptor = config.get(
                "flex_receptor"
            )

        if not receptor:

            messagebox.showerror(

                "Missing Receptor",

                (
                    "The docking configuration does not "
                    "contain a receptor path."
                ),
            )

            return

        if launch_pymol is None:

            messagebox.showerror(

                "PyMOL Integration Missing",

                (
                    "pose_viewer.py could not be imported."
                ),
            )

            return

        if all_poses and launch_pymol_ensemble is None:
            messagebox.showerror(
                "PyMOL Integration Missing",
                "The multi-pose PyMOL launcher could not be imported.",
            )
            return

        try:
            if all_poses:
                pose_items = []
                for pose_item in self._pose_score_entries(result):
                    model_number = pose_item.get("pose", len(pose_items) + 1)
                    single_pose_file = self._extract_pose_model(pose_file, model_number)
                    pose_items.append({
                        "file": single_pose_file,
                        "pose": model_number,
                        "score": pose_item.get("score"),
                    })
                session_file = launch_pymol_ensemble(
                    receptor_file=receptor,
                    poses=pose_items,
                    flexible_receptor=flexible_receptor,
                    pymol_path=self._get_pymol_path() or None,
                    selected_pose=result.get("pose_number"),
                    view_session=config.get("view_session") or None,
                )
                self.status.set(f"All {len(pose_items)} scored poses opened in PyMOL. Session saved: {session_file}")
            else:
                launch_pymol(
                    receptor_file=receptor,
                    pose_file=pose_file,
                    flexible_receptor=flexible_receptor,
                    pymol_path=(self._get_pymol_path() or None),
                    view_session=config.get("view_session") or None,
                )
                self.status.set("Docked pose opened in PyMOL.")

        except Exception as exc:

            messagebox.showerror(
                "PyMOL Error",
                str(exc),
            )

    def _extract_pose_model(self, pose_file, pose_number):
        """Write a selected Vina MODEL to an adjacent single-pose file."""
        source = Path(pose_file)
        target = source.with_name(f"{source.stem}_pose_{int(pose_number)}.pdbqt")
        lines = source.read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)
        blocks, current, current_model = [], [], None
        for line in lines:
            if line.startswith("MODEL"):
                if current:
                    blocks.append((current_model, current))
                current = [line]
                try:
                    current_model = int(line.split()[1])
                except (IndexError, ValueError):
                    current_model = len(blocks) + 1
            elif current:
                current.append(line)
                if line.startswith("ENDMDL"):
                    blocks.append((current_model, current))
                    current, current_model = [], None
        if current:
            blocks.append((current_model, current))
        chosen = next((block for model, block in blocks if model == int(pose_number)), None)
        if chosen is None:
            return str(source)
        target.write_text("".join(chosen), encoding="utf-8")
        return str(target)

    # ============================================================
    # DATA ANALYSIS
    # ============================================================

    def _analysis_rows(
        self,
    ):

        rows = []

        for compound_id, compound in (
            self.project.compounds.items()
        ):

            props = compound.get(
                "properties",
                {},
            )

            (
                _activity_type,
                activity_value,
                _activity_unit,
                pactivity,
            ) = self._activity(
                compound
            )

            results = compound.get(
                "docking_results",
                [],
            )

            if isinstance(
                results,
                dict,
            ):

                results = [

                    dict(
                        value,
                        target_name=key,
                    )

                    for key, value
                    in results.items()
                ]

            scores = []

            for result in results:

                try:

                    scores.append(
                        float(
                            result[
                                "score"
                            ]
                        )
                    )

                except (
                    KeyError,
                    TypeError,
                    ValueError,
                ):

                    pass

            rows.append({

                "name":
                    compound.get(
                        "name",
                        compound_id,
                    ),

                "mw":
                    props.get(
                        "MW",
                        "",
                    ),

                "logp":
                    props.get(
                        "LogP",
                        props.get(
                            "cLogP",
                            "",
                        ),
                    ),

                "tpsa":
                    props.get(
                        "TPSA",
                        "",
                    ),

                "hbd":
                    props.get(
                        "HBD",
                        "",
                    ),

                "hba":
                    props.get(
                        "HBA",
                        "",
                    ),

                "rotatable_bonds":
                    props.get(
                        "RotB",
                        "",
                    ),

                "docking_score":
                    min(scores)
                    if scores
                    else None,

                "activity_value":
                    activity_value,

                "pactivity":
                    pactivity,
            })

        return rows

    def open_analysis_window(
        self,
    ):

        rows = self._analysis_rows()

        if len(rows) < 2:

            messagebox.showwarning(

                "Insufficient Data",

                "At least two compounds are required.",
            )

            return

        if FigureCanvasTkAgg is None:

            messagebox.showerror(

                "Analysis Error",

                (
                    "matplotlib is required for the analysis window. "
                    "Install it with: pip install matplotlib"
                ),
            )

            return

        window = tk.Toplevel(
            self.root
        )

        window.title(
            "AutoSAR Dock Analysis"
        )

        window.geometry(
            "1000x800"
        )

        fields = [

            "mw",

            "logp",

            "tpsa",

            "hbd",

            "hba",

            "rotatable_bonds",

            "docking_score",

            "activity_value",

            "pactivity",
        ]

        x_axis = tk.StringVar(
            value="docking_score"
        )

        y_axis = tk.StringVar(
            value="pactivity"
        )

        controls = ttk.Frame(
            window,
            padding=10,
        )

        controls.pack(
            fill="x"
        )

        ttk.Label(
            controls,
            text="X Axis:",
        ).pack(
            side="left"
        )

        ttk.Combobox(
            controls,
            textvariable=x_axis,
            values=fields,
            state="readonly",
            width=22,
        ).pack(
            side="left",
            padx=5,
        )

        ttk.Label(
            controls,
            text="Y Axis:",
        ).pack(
            side="left",
            padx=(15, 0),
        )

        ttk.Combobox(
            controls,
            textvariable=y_axis,
            values=fields,
            state="readonly",
            width=22,
        ).pack(
            side="left",
            padx=5,
        )

        ttk.Button(
            controls,
            text="Generate Plot",
            command=lambda:
                generate_plot(),
        ).pack(
            side="left",
            padx=15,
        )

        result_label = ttk.Label(
            window,
            text="",
        )

        result_label.pack(
            pady=5
        )

        plot_frame = ttk.Frame(
            window
        )

        plot_frame.pack(
            fill="both",
            expand=True,
        )

        canvas_holder = {
            "canvas": None
        }

        def valid_pairs():

            pairs = []

            for row in rows:

                try:

                    x = float(
                        row[
                            x_axis.get()
                        ]
                    )

                    y = float(
                        row[
                            y_axis.get()
                        ]
                    )

                except (
                    KeyError,
                    TypeError,
                    ValueError,
                ):

                    continue

                pairs.append(
                    (
                        x,
                        y,
                    )
                )

            return pairs

        def generate_plot():

            pairs = valid_pairs()

            if len(pairs) < 2:

                messagebox.showwarning(

                    "Insufficient Data",

                    (
                        "At least two compounds must "
                        "have valid values for both axes."
                    ),
                )

                return

            import matplotlib.pyplot as plt

            xs = [
                pair[0]
                for pair in pairs
            ]

            ys = [
                pair[1]
                for pair in pairs
            ]

            figure = plt.Figure(
                figsize=(8, 5),
                dpi=100,
            )

            axis = figure.add_subplot(
                111
            )

            axis.scatter(
                xs,
                ys,
            )

            axis.set_xlabel(
                x_axis.get()
            )

            axis.set_ylabel(
                y_axis.get()
            )

            axis.set_title(

                f"{y_axis.get()} vs "
                f"{x_axis.get()}"
            )

            old_canvas = (
                canvas_holder[
                    "canvas"
                ]
            )

            if old_canvas:

                old_canvas.get_tk_widget().destroy()

            canvas = FigureCanvasTkAgg(

                figure,

                master=plot_frame,
            )

            canvas.draw()

            canvas.get_tk_widget().pack(

                fill="both",

                expand=True,
            )

            canvas_holder[
                "canvas"
            ] = canvas

            try:

                import numpy as np

                r = float(

                    np.corrcoef(
                        xs,
                        ys,
                    )[0, 1]
                )

                result_label.config(

                    text=(
                        f"Pearson correlation: "
                        f"{r:.3f}    n={len(pairs)}"
                    )
                )

            except Exception:

                result_label.config(

                    text=(
                        f"n={len(pairs)}"
                    )
                )

        generate_plot()

    # ============================================================
    # EXPORT
    # ============================================================

    def _flat_export_rows(
        self,
    ):

        rows = []

        targets = (
            self.docking_targets()
        )

        for compound_id, compound in (
            self.project.compounds.items()
        ):

            props = compound.get(
                "properties",
                {},
            )

            (
                activity_type,
                activity_value,
                activity_unit,
                pactivity,
            ) = self._activity(
                compound
            )

            row = {

                "ID":
                    compound_id,

                "Name":
                    compound.get(
                        "name",
                        compound_id,
                    ),

                "Parent":
                    compound.get(
                        "parent_id",
                        "",
                    ),

                "SAR Operation":
                    compound.get(
                        "sar_operation",
                        "",
                    ),

                "Generation":
                    compound.get(
                        "generation",
                        "",
                    ),

                "SMILES":
                    compound.get(
                        "smiles",
                        "",
                    ),

                "MW":
                    props.get(
                        "MW",
                        "",
                    ),

                "LogP":
                    props.get(
                        "LogP",
                        props.get(
                            "cLogP",
                            "",
                        ),
                    ),

                "TPSA":
                    props.get(
                        "TPSA",
                        "",
                    ),

                "HBD":
                    props.get(
                        "HBD",
                        "",
                    ),

                "HBA":
                    props.get(
                        "HBA",
                        "",
                    ),

                "RotB":
                    props.get(
                        "RotB",
                        "",
                    ),

                "Rings":
                    props.get(
                        "Rings",
                        "",
                    ),

                "Activity Type":
                    activity_type
                    if activity_value is not None
                    else "",

                "Activity Value":
                    activity_value
                    if activity_value is not None
                    else "",

                "Activity Units":
                    activity_unit
                    if activity_value is not None
                    else "",

                "pActivity":
                    pactivity
                    if pactivity is not None
                    else "",

                "Notes":
                    compound.get(
                        "notes",
                        "",
                    ),
            }

            for target in targets:

                row[
                    target
                ] = self.project.get_docking_score(

                    compound_id,

                    target,
                )

            rows.append(
                row
            )

        return rows

    def export_csv(
        self,
    ):

        if not self.project.compounds:

            messagebox.showwarning(

                "Export",

                "There are no compounds to export.",
            )

            return

        filename = filedialog.asksaveasfilename(

            title="Export AutoSAR Dock CSV",

            initialdir=self._default_dialog_directory(),

            defaultextension=".csv",

            filetypes=[

                (
                    "CSV files",
                    "*.csv",
                ),
            ],
        )

        if not filename:

            return

        try:

            frame = pd.DataFrame(
                self._flat_export_rows()
            )

            frame.to_csv(
                filename,
                index=False,
            )

            self.status.set(
                f"CSV exported: {filename}"
            )

        except Exception as exc:

            messagebox.showerror(

                "CSV Export Error",

                str(exc),
            )

    def export_excel(
        self,
    ):

        if not self.project.compounds:

            messagebox.showwarning(

                "Export",

                "There are no compounds to export.",
            )

            return

        filename = filedialog.asksaveasfilename(

            title="Export AutoSAR Dock Excel Workbook",

            initialdir=self._default_dialog_directory(),

            defaultextension=".xlsx",

            filetypes=[

                (
                    "Excel workbook",
                    "*.xlsx",
                ),
            ],
        )

        if not filename:

            return

        try:

            compound_frame = pd.DataFrame(

                self._flat_export_rows()
            )

            docking_rows = []

            for compound_id, compound in (
                self.project.compounds.items()
            ):

                results = compound.get(
                    "docking_results",
                    [],
                )

                if isinstance(
                    results,
                    dict,
                ):

                    results = [

                        dict(
                            value,
                            target_name=key,
                        )

                        for key, value
                        in results.items()
                    ]

                for result in results:

                    docking_rows.append({

                        "Compound ID":
                            compound_id,

                        "Compound Name":
                            compound.get(
                                "name",
                                compound_id,
                            ),

                        "Target":
                            result.get(
                                "target_name",
                                result.get(
                                    "target",
                                    "",
                                ),
                            ),

                        "Score":
                            result.get(
                                "score",
                                "",
                            ),

                        "Pose File":
                            result.get(
                                "poses_file",
                                "",
                            ),

                        "Log File":
                            result.get(
                                "log_file",
                                "",
                            ),
                    })

            docking_frame = pd.DataFrame(
                docking_rows
            )

            with pd.ExcelWriter(

                filename,

                engine="openpyxl",

            ) as writer:

                compound_frame.to_excel(

                    writer,

                    sheet_name="Compounds",

                    index=False,
                )

                docking_frame.to_excel(

                    writer,

                    sheet_name="Docking Results",

                    index=False,
                )

                configs = (
                    self._all_project_configs()
                )

                if configs:

                    pd.DataFrame(
                        configs
                    ).to_excel(

                        writer,

                        sheet_name="Docking Configs",

                        index=False,
                    )

            self.status.set(
                f"Excel exported: {filename}"
            )

        except Exception as exc:

            messagebox.showerror(

                "Excel Export Error",

                str(exc),
            )


def main():

    root = tk.Tk()

    AutoSARDockApp(
        root
    )

    root.mainloop()
