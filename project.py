import json
from pathlib import Path
from datetime import datetime
from rdkit import Chem

PROJECT_VERSION = "3.4"


class Project:
    """
    AutoSAR Dock project model.

    Stores:
        - compounds
        - SAR metadata
        - experimental activity data
        - multiple docking results per compound
        - project docking configurations
        - PyMOL configuration
    """

    def __init__(self):

        self.project_directory = None

        self.compounds = {}

        self.active_config = {}

        self.docking_configs = []

        self.settings = {
            "pymol_path": "",
        }

        self.counter = 0

    # =========================================================
    # PROJECT CREATION
    # =========================================================

    def new(self, directory):

        self.project_directory = Path(
            directory
        )

        self.project_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        (
            self.project_directory /
            "compounds"
        ).mkdir(
            exist_ok=True
        )

        (
            self.project_directory /
            "docking_results"
        ).mkdir(
            exist_ok=True
        )

        self.compounds = {}

        self.active_config = {}

        self.docking_configs = []

        self.settings = {
            "pymol_path": "",
        }

        self.counter = 0

        self.save()

    # =========================================================
    # PROJECT OPEN
    # =========================================================

    def open(self, directory):

        directory = Path(
            directory
        )

        project_file = (
            directory /
            "project.json"
        )

        if not project_file.exists():

            raise FileNotFoundError(
                "project.json was not found in:\n"
                f"{directory}"
            )

        with open(
            project_file,
            "r",
            encoding="utf-8",
        ) as handle:

            data = json.load(
                handle
            )

        self.project_directory = directory

        self.counter = int(
            data.get(
                "counter",
                0,
            )
        )

        self.active_config = dict(
            data.get(
                "active_config",
                {},
            )
        )

        self.docking_configs = list(
            data.get(
                "docking_configs",
                [],
            )
        )

        self.settings = dict(
            data.get(
                "settings",
                {},
            )
        )

        self.settings.setdefault(
            "pymol_path",
            "",
        )

        self.compounds = {}

        # -----------------------------------------------------
        # Load compounds
        # -----------------------------------------------------

        raw_compounds = data.get(
            "compounds",
            {},
        )

        # Support both dictionary-style and list-style
        # project files for compatibility.

        if isinstance(
            raw_compounds,
            list,
        ):

            converted = {}

            for index, compound in enumerate(
                raw_compounds
            ):

                compound_id = compound.get(
                    "id",
                    f"CMP_{index:05d}",
                )

                converted[
                    compound_id
                ] = compound

            raw_compounds = converted

        for compound_id, metadata in (
            raw_compounds.items()
        ):

            compound = dict(
                metadata
            )

            sdf_path = (
                directory /
                "compounds" /
                f"{compound_id}.sdf"
            )

            # Older projects may store a relative SDF path.

            if not sdf_path.exists():

                relative_sdf = compound.get(
                    "SDF",
                    compound.get(
                        "sdf",
                        "",
                    ),
                )

                if relative_sdf:

                    candidate = (
                        directory /
                        relative_sdf
                    )

                    if candidate.exists():

                        sdf_path = candidate

            if sdf_path.exists():

                try:

                    supplier = Chem.SDMolSupplier(
                        str(sdf_path),
                        removeHs=False,
                    )

                    mol = next(
                        (
                            molecule
                            for molecule in supplier
                            if molecule is not None
                        ),
                        None,
                    )

                except Exception:

                    mol = None

            else:

                mol = None

            compound.setdefault(
                "name",
                compound_id,
            )

            compound.setdefault(
                "parent_id",
                "",
            )

            compound.setdefault(
                "sar_operation",
                "",
            )

            compound.setdefault(
                "generation",
                0,
            )

            compound.setdefault(
                "source",
                "",
            )

            compound.setdefault(
                "properties",
                {},
            )

            compound.setdefault(
                "smiles",
                "",
            )

            compound.setdefault(
                "activity_type",
                "IC50",
            )

            compound.setdefault(
                "activity_value",
                "",
            )

            compound.setdefault(
                "activity_unit",
                "nM",
            )

            compound.setdefault(
                "notes",
                "",
            )

            compound.setdefault(
                "docking_results",
                [],
            )

            if mol is not None:

                compound[
                    "mol"
                ] = mol

            elif (
                not compound.get(
                    "smiles"
                )
            ):

                continue

            self.compounds[
                str(compound_id)
            ] = compound

    # =========================================================
    # SAVE
    # =========================================================

    def save(self):

        if self.project_directory is None:

            raise RuntimeError(
                "No project directory is open."
            )

        data = {

            "version":
                PROJECT_VERSION,

            "counter":
                self.counter,

            "active_config":
                self.active_config,

            "docking_configs":
                self.docking_configs,

            "settings":
                self.settings,

            "compounds":
                {},
        }

        for compound_id, compound in (
            self.compounds.items()
        ):

            metadata = {

                "name":
                    compound.get(
                        "name",
                        compound_id,
                    ),

                "source":
                    compound.get(
                        "source",
                        "",
                    ),

                "parent_id":
                    compound.get(
                        "parent_id",
                        "",
                    ),

                "sar_operation":
                    compound.get(
                        "sar_operation",
                        "",
                    ),

                "generation":
                    compound.get(
                        "generation",
                        0,
                    ),

                "properties":
                    compound.get(
                        "properties",
                        {},
                    ),

                "smiles":
                    compound.get(
                        "smiles",
                        "",
                    ),

                "activity_type":
                    compound.get(
                        "activity_type",
                        "IC50",
                    ),

                "activity_value":
                    compound.get(
                        "activity_value",
                        "",
                    ),

                "activity_unit":
                    compound.get(
                        "activity_unit",
                        "nM",
                    ),

                "notes":
                    compound.get(
                        "notes",
                        "",
                    ),

                "docking_results":
                    compound.get(
                        "docking_results",
                        [],
                    ),
            }

            data[
                "compounds"
            ][
                compound_id
            ] = metadata

        project_file = (
            self.project_directory /
            "project.json"
        )

        with open(
            project_file,
            "w",
            encoding="utf-8",
        ) as handle:

            json.dump(
                data,
                handle,
                indent=2,
            )

        return project_file

    # =========================================================
    # COMPOUNDS
    # =========================================================

    def add_compound(
        self,
        mol,
        name=None,
        source="",
        parent_id="",
        sar_operation="",
        save=True,
    ):

        from .chemistry import (
            molecule_properties,
            molecule_to_smiles,
            write_sdf,
        )

        if self.project_directory is None:

            raise RuntimeError(
                "Create or open a project first."
            )

        compound_id = (
            f"CMP_{self.counter:05d}"
        )

        self.counter += 1

        if not name:

            name = compound_id

        properties = (
            molecule_properties(
                mol
            )
        )

        compound = {

            "mol":
                mol,

            "name":
                name,

            "source":
                source,

            "parent_id":
                parent_id,

            "sar_operation":
                sar_operation,

            "generation":
                (
                    0
                    if not parent_id
                    else
                    int(
                        self.compounds[
                            parent_id
                        ].get(
                            "generation",
                            0,
                        )
                    ) + 1
                ),

            "properties":
                properties,

            "smiles":
                molecule_to_smiles(
                    mol
                ),

            "activity_type":
                "IC50",

            "activity_value":
                "",

            "activity_unit":
                "nM",

            "notes":
                "",

            "docking_results":
                [],
        }

        self.compounds[
            compound_id
        ] = compound

        sdf_path = (
            self.project_directory /
            "compounds" /
            f"{compound_id}.sdf"
        )

        write_sdf(
            mol,
            sdf_path,
        )

        if save:
            self.save()

        return compound_id

    # =========================================================
    # MOLECULE
    # =========================================================

    def get_molecule(
        self,
        compound_id,
    ):

        if compound_id not in self.compounds:

            raise KeyError(
                compound_id
            )

        compound = self.compounds[
            compound_id
        ]

        if "mol" not in compound:

            raise RuntimeError(
                f"No molecule is loaded for "
                f"{compound_id}"
            )

        return Chem.Mol(
            compound["mol"]
        )

    def delete_compounds(self, compound_ids):
        """Remove selected compounds from the project and its compound files."""
        if self.project_directory is None:
            raise RuntimeError("No project directory is open.")
        removed = []
        for compound_id in dict.fromkeys(map(str, compound_ids)):
            if compound_id not in self.compounds:
                continue
            del self.compounds[compound_id]
            sdf_path = self.project_directory / "compounds" / f"{compound_id}.sdf"
            if sdf_path.exists():
                sdf_path.unlink()
            removed.append(compound_id)
        if removed:
            self.save()
        return removed

    # =========================================================
    # SAR
    # =========================================================

    def add_sar_products(
        self,
        parent_id,
        products,
        operation,
    ):

        if parent_id not in self.compounds:

            raise KeyError(
                parent_id
            )

        ids = []

        parent = self.compounds[
            parent_id
        ]

        parent_name = parent.get(
            "name",
            parent_id,
        )

        generation = (
            int(
                parent.get(
                    "generation",
                    0,
                )
            )
            + 1
        )

        for index, (
            variant,
            mol,
        ) in enumerate(
            products,
            start=1,
        ):

            if mol is None:

                continue

            name = (
                f"{parent_name}_"
                f"G{generation}_"
                f"{operation.replace(' ', '_')}_"
                f"{variant}_"
                f"{index}"
            )

            compound_id = self.add_compound(

                mol=mol,

                name=name,

                source="SAR",

                parent_id=parent_id,

                sar_operation=operation,

                save=False,
            )

            self.compounds[
                compound_id
            ][
                "generation"
            ] = generation

            ids.append(
                compound_id
            )

        self.save()

        return ids

    # =========================================================
    # EXPERIMENTAL DATA
    # =========================================================

    def update_activity(
        self,
        compound_id,
        activity_type,
        activity_value,
        activity_unit,
        notes="",
    ):

        compound = self.compounds[
            compound_id
        ]

        compound[
            "activity_type"
        ] = activity_type

        compound[
            "activity_value"
        ] = activity_value

        compound[
            "activity_unit"
        ] = activity_unit

        compound[
            "notes"
        ] = notes

        self.save()

    # =========================================================
    # DOCKING RESULTS
    # =========================================================

    def set_docking_result(
        self,
        compound_id,
        docking_target,
        score,
        poses_file=None,
        log_file=None,
        pose_scores=None,
    ):

        compound = self.compounds[
            compound_id
        ]

        results = compound.setdefault(
            "docking_results",
            [],
        )

        # -----------------------------------------------------
        # Support old dictionary storage
        # -----------------------------------------------------

        if isinstance(
            results,
            dict,
        ):

            converted = []

            for target, value in (
                results.items()
            ):

                item = dict(
                    value
                )

                item.setdefault(
                    "target_name",
                    target,
                )

                converted.append(
                    item
                )

            results = converted

            compound[
                "docking_results"
            ] = results

        pose_scores = list(pose_scores or [])

        # -----------------------------------------------------
        # Replace existing result for same target
        # -----------------------------------------------------

        existing = None

        for result in results:

            target = result.get(
                "target_name",
                result.get(
                    "target",
                    "",
                ),
            )

            if target == docking_target:

                existing = result

                break

        new_result = {

            "target_name":
                docking_target,

            "score":
                (
                    float(score)
                    if score is not None
                    else None
                ),

            "poses_file":
                poses_file,

            "log_file":
                log_file,

            "pose_scores":
                pose_scores,

            "preferred_pose":
                pose_scores[0].get("pose", 1)
                if pose_scores
                else 1,

            "preferred_score":
                pose_scores[0].get("score", score)
                if pose_scores
                else score,
        }

        if existing is not None:

            existing.update(
                new_result
            )

        else:

            results.append(
                new_result
            )

        self.save()

    def get_docking_result(
        self,
        compound_id,
        docking_target,
    ):

        compound = self.compounds[
            compound_id
        ]

        results = compound.get(
            "docking_results",
            [],
        )

        if isinstance(
            results,
            dict,
        ):

            result = results.get(
                docking_target
            )

            if result is None:

                return None

            result = dict(
                result
            )

            result.setdefault(
                "target_name",
                docking_target,
            )

            return result

        for result in results:

            target = result.get(
                "target_name",
                result.get(
                    "target",
                    "",
                ),
            )

            if target == docking_target:

                return result

        return None

    def set_preferred_pose(
        self,
        compound_id,
        docking_target,
        pose_number,
        pose_score,
    ):
        """Persist the pose rank and score chosen for the main results table."""
        compound = self.compounds[compound_id]
        results = compound.setdefault("docking_results", [])
        result = None
        if isinstance(results, dict):
            result = results.get(docking_target)
            if result is None:
                raise KeyError(docking_target)
            if not isinstance(result, dict):
                result = {"score": result}
                results[docking_target] = result
            result.setdefault("target_name", docking_target)
        else:
            for candidate in results:
                target = candidate.get("target_name", candidate.get("target", ""))
                if target == docking_target:
                    result = candidate
                    break
        if result is None:
            raise KeyError(docking_target)
        result["preferred_pose"] = int(pose_number)
        result["preferred_score"] = float(pose_score)
        self.save()
        return result

    def get_docking_score(
        self,
        compound_id,
        docking_target,
    ):

        result = self.get_docking_result(
            compound_id,
            docking_target,
        )

        if result is None:

            return None

        score = result.get(
            "score"
        )

        try:

            return float(
                score
            )

        except (
            TypeError,
            ValueError,
        ):

            return None

    def compound_docked_to_target(
        self,
        compound_id,
        docking_target,
    ):

        return (
            self.get_docking_score(
                compound_id,
                docking_target,
            )
            is not None
        )

    def docking_targets(
        self,
    ):

        targets = set()

        for compound in (
            self.compounds.values()
        ):

            results = compound.get(
                "docking_results",
                [],
            )

            if isinstance(
                results,
                dict,
            ):

                targets.update(
                    results.keys()
                )

            else:

                for result in results:

                    target = result.get(
                        "target_name",
                        result.get(
                            "target",
                            "",
                        ),
                    )

                    if target:

                        targets.add(
                            target
                        )

        return sorted(
            targets,
            key=str.lower,
        )

    # =========================================================
    # DOCKING CONFIGURATION
    # =========================================================

    def add_docking_config(
        self,
        config,
    ):

        config = dict(
            config
        )

        self.docking_configs.append(
            config
        )

        self.save()

    def update_docking_config(
        self,
        index,
        config,
    ):

        self.docking_configs[
            index
        ] = dict(
            config
        )

        self.save()

    def remove_docking_config(
        self,
        index,
    ):

        del self.docking_configs[
            index
        ]

        self.save()

    # =========================================================
    # PYMol
    # =========================================================

    def set_pymol_path(
        self,
        path,
    ):

        self.settings[
            "pymol_path"
        ] = str(
            path
        )

        self.save()


class GlobalDockingConfigLibrary:
    """
    Global docking configuration library shared by projects.

    Stored at:

        ~/.autosar_dock/docking_configurations.json
    """

    def __init__(
        self,
    ):

        self.directory = (
            Path.home()
            /
            ".autosar_dock"
        )

        self.directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.filename = (
            self.directory
            /
            "docking_configurations.json"
        )

        self.configurations = {}

        self.load()

    # =========================================================
    # LOAD
    # =========================================================

    def load(
        self,
    ):

        if not self.filename.exists():

            self.configurations = {}

            return

        try:

            with open(
                self.filename,
                "r",
                encoding="utf-8",
            ) as handle:

                data = json.load(
                    handle
                )

            if isinstance(
                data,
                dict,
            ):

                self.configurations = data

            else:

                self.configurations = {}

        except Exception:

            self.configurations = {}

    # =========================================================
    # SAVE
    # =========================================================

    def save(
        self,
    ):

        with open(
            self.filename,
            "w",
            encoding="utf-8",
        ) as handle:

            json.dump(
                self.configurations,
                handle,
                indent=2,
            )

    # =========================================================
    # LIST
    # =========================================================

    def names(
        self,
    ):

        return sorted(
            self.configurations.keys(),
            key=str.lower,
        )

    # =========================================================
    # GET
    # =========================================================

    def get(
        self,
        name,
    ):

        if name not in self.configurations:

            raise KeyError(
                f"Global docking configuration "
                f"'{name}' was not found."
            )

        return dict(
            self.configurations[
                name
            ]
        )

    # =========================================================
    # ADD
    # =========================================================

    def add(
        self,
        name,
        configuration,
    ):

        name = str(
            name
        ).strip()

        if not name:

            raise ValueError(
                "Configuration name cannot be empty."
            )

        configuration = dict(
            configuration
        )

        configuration[
            "name"
        ] = name

        self.configurations[
            name
        ] = configuration

        self.save()

    # =========================================================
    # DELETE
    # =========================================================

    def delete(
        self,
        name,
    ):

        if name in self.configurations:

            del self.configurations[
                name
            ]

            self.save()
