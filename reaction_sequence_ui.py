import tkinter as tk
from tkinter import messagebox, ttk

from rdkit import Chem
from rdkit.Chem import rdChemReactions

from .sar import REACTION_PRESETS, enumerate_reaction_products


def show_reaction_sequence_window(app):
    """Show the ordered reaction and combinatorial enumeration editor."""
    if not app.require_project():
        return

    window = tk.Toplevel(app.root)
    window.title("RDKit Reaction Sequence Enumeration")
    window.geometry("1060x850")
    window.transient(app.root)
    window.columnconfigure(0, weight=1)
    window.rowconfigure(3, weight=1)

    ttk.Label(
        window,
        text=(
            "Select any starting compounds in the project, then define one or more reaction steps. "
            "In each step after the first, Reactant 1 is supplied by the previous step's products."
        ),
        wraplength=1010,
        justify="left",
        padding=12,
    ).grid(row=0, column=0, sticky="ew")

    project_compounds = list(app.project.compounds)
    compound_source_map = {}
    compound_labels = []
    for compound_id in project_compounds:
        label = f"{app._compound_name(compound_id)} [{compound_id}]"
        compound_labels.append(label)
        compound_source_map[f"Project compound: {label}"] = compound_id

    starting_frame = ttk.LabelFrame(
        window,
        text="Starting project compounds (includes imported and SAR-generated molecules)",
        padding=8,
    )
    starting_frame.grid(row=1, column=0, sticky="ew", padx=12, pady=(0, 8))
    starting_frame.columnconfigure(0, weight=1)
    starting_frame.rowconfigure(0, weight=1)
    starting_list = tk.Listbox(
        starting_frame,
        selectmode="extended",
        exportselection=False,
        height=5,
    )
    starting_list.grid(row=0, column=0, sticky="nsew")
    starting_scroll = ttk.Scrollbar(starting_frame, orient="vertical", command=starting_list.yview)
    starting_scroll.grid(row=0, column=1, sticky="ns")
    starting_list.configure(yscrollcommand=starting_scroll.set)
    for label in compound_labels:
        starting_list.insert("end", label)
    if app.current_id in project_compounds:
        starting_list.selection_set(project_compounds.index(app.current_id))

    controls = ttk.Frame(window, padding=(12, 2, 12, 8))
    controls.grid(row=2, column=0, sticky="ew")
    ttk.Button(controls, text="Add Reaction Step", command=lambda: add_step()).pack(side="left")
    ttk.Button(controls, text="Remove Selected Step", command=lambda: remove_step()).pack(side="left", padx=6)
    ttk.Button(controls, text="Manage Reactant Libraries", command=app.manage_sar_libraries).pack(side="left", padx=6)
    ttk.Button(controls, text="Refresh Reactant Choices", command=lambda: refresh_reactant_choices()).pack(side="left", padx=6)
    ttk.Label(controls, text="Maximum products per step").pack(side="left", padx=(18, 5))
    product_limit = tk.IntVar(value=500)
    ttk.Spinbox(controls, from_=1, to=10000, textvariable=product_limit, width=8).pack(side="left")
    ttk.Label(controls, text="Product name prefix").pack(side="left", padx=(10, 4))
    product_prefix = tk.StringVar(value="RDKit_sequence")
    ttk.Entry(controls, textvariable=product_prefix, width=16).pack(side="left")

    notebook = ttk.Notebook(window)
    notebook.grid(row=3, column=0, sticky="nsew", padx=12, pady=6)
    steps = []
    placeholder = "Choose a source…"
    selected_source = "All selected project compounds"
    previous_source = "Products from previous step"

    def available_sources():
        library_sources = []
        library_types = (
            ("Reactant library", "reactants"),
            ("Substituent library", "substituents"),
            ("Linker library", "linkers"),
        )
        for display_type, store in library_types:
            library_sources.extend(
                f"{display_type}: {name}"
                for name in sorted(app.sar_libraries.get(store, {}))
            )
        individual_sources = list(compound_source_map)
        return [placeholder, selected_source, *individual_sources, *library_sources], library_sources

    def refresh_reactant_choices():
        """Refresh open source selectors after a molecule library is saved."""
        values, _ = available_sources()
        for step_index, step in enumerate(steps):
            step_values = values
            if step_index > 0:
                step_values = [placeholder, previous_source, *values[1:]]
            for combo in step.get("source_boxes", []):
                current = combo.get()
                combo.configure(values=step_values)
                if current not in step_values:
                    combo.set(placeholder)
        app.status.set("Reactant choices refreshed. Saved molecule libraries are now available in the selectors.")

    def create_source_rows(step):
        smarts = step["smarts"].get("1.0", "end").strip()
        try:
            reaction = rdChemReactions.ReactionFromSmarts(smarts)
            if reaction is None:
                raise ValueError("RDKit could not parse the reaction SMARTS.")
            _, errors = reaction.Validate(silent=True)
            if errors:
                raise ValueError(f"RDKit found {errors} reaction SMARTS error(s).")
            reactant_count = reaction.GetNumReactantTemplates()
            preset_data = REACTION_PRESETS.get(step["preset"].get(), {})
            role_labels = (
                preset_data.get("reactant_roles", [])
                if smarts == preset_data.get("smarts")
                else []
            )
            if reactant_count < 1:
                raise ValueError("The reaction must contain at least one reactant template.")
            if reaction.GetNumProductTemplates() != 1:
                raise ValueError("AutoSAR Dock stores one ligand per product. Use one product template and exclude byproducts.")
        except Exception as exc:
            messagebox.showerror("Reaction SMARTS", str(exc), parent=window)
            return

        for child in step["sources_frame"].winfo_children():
            child.destroy()
        step["source_vars"] = []
        step["source_boxes"] = []
        values, library_sources = available_sources()
        sequence_index = steps.index(step)

        if sequence_index > 0 and not steps[sequence_index - 1].get("loaded"):
            messagebox.showwarning("Reaction Sequence", "Load the previous step's reactant slots first.", parent=window)
            return

        slot_values = values
        if sequence_index > 0:
            slot_values = [placeholder, previous_source, *values[1:]]

        for reactant_index in range(reactant_count):
            ttk.Label(
                step["sources_frame"],
                text=(
                    f"Reactant {reactant_index + 1}: {role_labels[reactant_index]}"
                    if reactant_index < len(role_labels)
                    else f"Reactant {reactant_index + 1}"
                ),
            ).grid(row=reactant_index, column=0, sticky="w", padx=(0, 12), pady=4)

            variable = tk.StringVar()
            if sequence_index > 0 and reactant_index == 0:
                variable.set(previous_source)
            elif sequence_index == 0 and reactant_index == 0:
                if starting_list.curselection():
                    variable.set(selected_source)
                elif library_sources:
                    variable.set(library_sources[0])
                else:
                    variable.set(placeholder)
            elif library_sources:
                variable.set(library_sources[0])
            else:
                variable.set(placeholder)
            combo = ttk.Combobox(
                step["sources_frame"],
                textvariable=variable,
                values=slot_values,
                state="readonly",
                width=60,
            )
            combo.grid(row=reactant_index, column=1, sticky="ew", pady=4)
            step["source_vars"].append(variable)
            step["source_boxes"].append(combo)

        step["sources_frame"].columnconfigure(1, weight=1)
        step["loaded"] = True
        step["reactant_count"] = reactant_count
        step["help"].configure(
            text=(
                f"Loaded {reactant_count} reactant slot(s). "
                "Choose project compounds or a saved Reactant, Substituent, or Linker library for each slot."
                if sequence_index == 0
                else f"Loaded {reactant_count} reactant slot(s). Choose which slot receives products from Step {sequence_index}; at least one slot must use them."
            )
        )

    def add_step():
        step_number = len(steps) + 1
        page = ttk.Frame(notebook, padding=10)
        page.columnconfigure(1, weight=1)
        page.rowconfigure(3, weight=1)

        ttk.Label(page, text="Reaction preset").grid(row=0, column=0, sticky="w", padx=(0, 8), pady=4)
        preset_choice = tk.StringVar(value="Choose a preset or enter custom SMARTS")
        preset_box = ttk.Combobox(
            page,
            textvariable=preset_choice,
            values=["Choose a preset or enter custom SMARTS", *REACTION_PRESETS.keys()],
            state="readonly",
            width=42,
        )
        preset_box.grid(row=0, column=1, sticky="ew", pady=4)

        ttk.Label(page, text="Reaction SMARTS").grid(row=1, column=0, sticky="nw", padx=(0, 8), pady=4)
        smarts = tk.Text(page, height=4, wrap="word", font=("Consolas", 10), undo=True)
        smarts.grid(row=1, column=1, sticky="ew", pady=4)

        help_label = ttk.Label(
            page,
            text="Presets define connectivity only; they do not predict reaction conditions, yield, or selectivity.",
            wraplength=820,
            justify="left",
        )
        help_label.grid(row=2, column=0, columnspan=2, sticky="ew", pady=5)

        step = {
            "page": page,
            "preset": preset_choice,
            "smarts": smarts,
            "sources_frame": ttk.LabelFrame(page, text="Reactant sources", padding=8),
            "source_vars": [],
            "source_boxes": [],
            "help": help_label,
            "loaded": False,
        }
        step["sources_frame"].grid(row=3, column=0, columnspan=2, sticky="nsew", pady=6)
        step["sources_frame"].columnconfigure(1, weight=1)
        step_button = ttk.Button(
            page,
            text="Load / Refresh Reactant Slots",
            command=lambda item=step: create_source_rows(item),
        )
        step_button.grid(row=4, column=0, columnspan=2, sticky="ew", pady=(6, 0))

        def fill_preset(_event=None, item=step):
            preset = REACTION_PRESETS.get(item["preset"].get())
            if preset is None:
                return
            item["smarts"].delete("1.0", "end")
            item["smarts"].insert("1.0", preset["smarts"])
            item["help"].configure(
                text=(
                    f"{preset['description']} This template describes connectivity only; "
                    "review generated structures and confirm reaction feasibility independently."
                )
            )

        preset_box.bind("<<ComboboxSelected>>", fill_preset)
        steps.append(step)
        notebook.add(page, text=f"Step {step_number}")
        notebook.select(page)

    def remove_step():
        if len(steps) <= 1:
            messagebox.showinfo("Reaction Sequence", "A sequence must contain at least one step.", parent=window)
            return
        index = notebook.index("current")
        if index == 0:
            messagebox.showinfo("Reaction Sequence", "Keep Step 1 as the starting reaction. Select a later step to remove it.", parent=window)
            return
        step = steps.pop(index)
        notebook.forget(step["page"])
        for number, item in enumerate(steps, start=1):
            notebook.tab(item["page"], text=f"Step {number}")
        notebook.select(min(index - 1, len(steps) - 1))

    def selected_compound_ids():
        return [project_compounds[index] for index in starting_list.curselection()]

    def reactant_source_entries(source, selected_ids):
        if source == selected_source:
            if not selected_ids:
                raise ValueError("Select one or more starting project compounds, or choose a molecular SAR library.")
            entries = []
            for compound_id in selected_ids:
                label = f"{app._compound_name(compound_id)} [{compound_id}]"
                entries.append((label, app.project.get_molecule(compound_id)))
            return entries

        compound_id = compound_source_map.get(source)
        if compound_id:
            label = f"{app._compound_name(compound_id)} [{compound_id}]"
            return [(label, app.project.get_molecule(compound_id))]

        library_types = (
            ("Reactant library: ", "reactants"),
            ("Substituent library: ", "substituents"),
            ("Linker library: ", "linkers"),
        )
        for prefix, store in library_types:
            if source.startswith(prefix):
                library_name = source[len(prefix):]
                library = app.sar_libraries.get(store, {}).get(library_name, [])
                entries = []
                for name, smiles in library:
                    molecule = Chem.MolFromSmiles(smiles)
                    if molecule is not None:
                        entries.append((f"{store}/{library_name}: {name}", molecule))
                if not entries:
                    raise ValueError(f"{library_name} ({store}) is empty or has no valid structures.")
                return entries

        raise ValueError("Choose a source for every reactant slot.")

    def generate_sequence():
        selected_ids = selected_compound_ids()
        try:
            cap = int(product_limit.get())
            current_products = None
            prior_products_by_label = {}
            compound_parent_by_label = {}
            reached_cap = False

            for step_index, step in enumerate(steps):
                if not step["loaded"]:
                    raise ValueError(f"Load the reactant slots for Step {step_index + 1} before generating.")
                smarts = step["smarts"].get("1.0", "end").strip()
                if not smarts:
                    raise ValueError(f"Enter or select a reaction for Step {step_index + 1}.")

                reactant_sets = []
                if step_index > 0:
                    if not current_products:
                        raise ValueError(f"Step {step_index + 1} cannot run because Step {step_index} produced no valid products.")
                    previous_entries = [
                        (item["sequence_label"], item["mol"])
                        for item in current_products
                    ]
                    previous_used = False
                    for source_var in step["source_vars"]:
                        source = source_var.get() if source_var is not None else ""
                        if source == previous_source:
                            entries = previous_entries
                            previous_used = True
                        else:
                            entries = reactant_source_entries(source, selected_ids)
                        reactant_sets.append(entries)
                    if not previous_used:
                        raise ValueError(
                            f"Choose {previous_source} for at least one reactant slot in Step {step_index + 1}."
                        )
                else:
                    for source_var in step["source_vars"]:
                        source = source_var.get() if source_var is not None else ""
                        entries = reactant_source_entries(source, selected_ids)
                        for label, _ in entries:
                            compound_parent_by_label[label] = next(
                                (compound_id for compound_id in selected_ids if label.endswith(f"[{compound_id}]")),
                                next((compound_id for compound_id in project_compounds if label.endswith(f"[{compound_id}]")), None),
                            )
                        reactant_sets.append(entries)

                reaction = rdChemReactions.ReactionFromSmarts(smarts)
                templates = reaction.GetReactants()
                preset_data = REACTION_PRESETS.get(step["preset"].get(), {})
                role_labels = (
                    preset_data.get("reactant_roles", [])
                    if smarts == preset_data.get("smarts")
                    else []
                )
                for reactant_index, (template, entries) in enumerate(zip(templates, reactant_sets)):
                    matching = [
                        label for label, molecule in entries
                        if Chem.RemoveHs(Chem.Mol(molecule)).HasSubstructMatch(template)
                    ]
                    if not matching:
                        role = (
                            role_labels[reactant_index]
                            if reactant_index < len(role_labels)
                            else "the reaction SMARTS pattern"
                        )
                        sample = ", ".join(label for label, _ in entries[:4])
                        raise ValueError(
                            f"Step {step_index + 1}, Reactant {reactant_index + 1} expects {role}, "
                            f"but none of the {len(entries)} molecule(s) in the selected source match. "
                            f"Source entries: {sample}. Check the reactant slot order and SMILES."
                        )

                outputs = enumerate_reaction_products(
                    smarts,
                    reactant_sets,
                    max_products=cap,
                )
                if not outputs:
                    role_help = (
                        " For amide coupling, Reactant 1 must be a carboxylic acid/carboxylate and Reactant 2 must be a primary or secondary amine."
                        if step["preset"].get() == "Amide coupling"
                        else " Check that each reactant matches its slot in the reaction SMARTS."
                    )
                    raise ValueError(
                        f"Step {step_index + 1} produced no valid products.{role_help} "
                        "Use complete, valid SMILES entries; wildcard attachment atoms (*) are not complete reagents."
                    )
                reached_cap = reached_cap or len(outputs) >= cap

                preset = step["preset"].get()
                reaction_name = preset if preset in REACTION_PRESETS else "Custom reaction"
                next_products = []
                for product_index, item in enumerate(outputs, start=1):
                    labels = item["reactant_labels"]
                    parent_id = None
                    if step_index > 0:
                        prior = next((prior_products_by_label[label] for label in labels if label in prior_products_by_label), None)
                        if prior:
                            parent_id = prior.get("parent_id")
                            prior_provenance = prior["provenance"]
                        else:
                            prior_provenance = ""
                    else:
                        parent_id = next((compound_parent_by_label[label] for label in labels if compound_parent_by_label.get(label)), None)
                        prior_provenance = ""

                    step_record = (
                        f"Step {step_index + 1}: {reaction_name}\n"
                        f"Reaction SMARTS: {smarts}\n"
                        f"Reactants: {item['reactants']}\n"
                        f"Product SMILES: {item['smiles']}"
                    )
                    provenance = f"{prior_provenance}\n\n{step_record}".strip()
                    next_products.append({
                        "mol": item["mol"],
                        "smiles": item["smiles"],
                        "reactants": item["reactants"],
                        "parent_id": parent_id,
                        "provenance": provenance,
                        "sequence_label": f"Step {step_index + 1} product {product_index:04d}",
                    })

                current_products = next_products
                prior_products_by_label = {
                    item["sequence_label"]: item
                    for item in current_products
                }

            label = product_prefix.get().strip() or "RDKit_sequence"
            ids = []
            for index, item in enumerate(current_products or [], start=1):
                compound_id = app.project.add_compound(
                    item["mol"],
                    name=f"{label}_{index:04d}",
                    source=("RDKit reaction sequence" if item.get("parent_id") else "RDKit combinatorial enumeration"),
                    parent_id=item.get("parent_id") or "",
                    sar_operation="Sequential RDKit reaction enumeration",
                    save=False,
                )
                app.project.compounds[compound_id]["notes"] = item["provenance"]
                ids.append(compound_id)

            app.project.save()
            app.refresh_table()
            app.current_id = ids[0] if ids else None
            if ids:
                app.tree.selection_set(ids[0])
            status = f"Added {len(ids)} unique product(s) from {len(steps)} sequential reaction step(s)."
            if reached_cap:
                status += " A step reached the product cap; increase the cap to explore more products."
            app.status.set(status)
            window.destroy()
        except Exception as exc:
            messagebox.showerror("Reaction Sequence Error", str(exc), parent=window)

    ttk.Button(
        window,
        text="Generate Sequence and Add Products",
        command=generate_sequence,
    ).grid(row=4, column=0, sticky="ew", padx=12, pady=12)

    add_step()
