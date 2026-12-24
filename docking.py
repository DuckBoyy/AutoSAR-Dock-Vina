import re
import subprocess

from pathlib import Path

from rdkit import Chem


def safe_filename(name):
    """
    Convert an arbitrary string into a filename-safe string.

    Keeps:
        A-Z
        a-z
        0-9
        _
        .
        -

    Everything else becomes an underscore.
    """

    name = str(name).strip()

    name = re.sub(
        r"[^A-Za-z0-9_.-]+",
        "_",
        name,
    )

    name = name.strip(
        "._"
    )

    if not name:
        name = "compound"

    return name


def pose_file_stems(compounds):
    """Choose readable, distinct filenames for compound pose files."""
    stems = {}
    used = {}
    reserved_stems = {}
    for compound_id, compound in compounds.items():
        results = compound.get("docking_results") or []
        if isinstance(results, dict):
            results = results.values()
        for result in results:
            if not isinstance(result, dict) or not result.get("poses_file"):
                continue
            path = Path(result["poses_file"])
            if any(part.casefold() == "docking poses" for part in path.parts):
                reserved_stems[path.stem.casefold()] = compound_id
    reserved = {"CON", "PRN", "AUX", "NUL"} | {
        f"{prefix}{number}"
        for prefix in ("COM", "LPT")
        for number in range(1, 10)
    }
    for compound_id in sorted(compounds, key=str):
        name = str(compounds[compound_id].get("name") or compound_id)
        stem = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "_", name).strip().rstrip(". ")
        stem = stem[:180].rstrip(". ") or str(compound_id)
        if stem.split(".", 1)[0].upper() in reserved:
            stem = "_" + stem
        candidate = stem
        def taken(value):
            key = value.casefold()
            return (key in used and used[key] != compound_id) or (
                key in reserved_stems and reserved_stems[key] != compound_id
            )

        if taken(candidate):
            suffix = safe_filename(compound_id)
            candidate = f"{stem}_{suffix}"
            number = 2
            while taken(candidate):
                candidate = f"{stem}_{suffix}_{number}"
                number += 1
        used[candidate.casefold()] = compound_id
        stems[compound_id] = candidate
    return stems


class DockingEngine:
    """
    Handles:

        - Ligand preparation using Open Babel
        - Standard AutoDock Vina docking
        - Flexible receptor docking
        - Unique output naming
        - Vina log generation
        - Extraction of best docking score
    """

    def __init__(self, config):
        """
        Parameters
        ----------
        config : dict

            Expected keys include:

                vina
                obabel
                receptor
                center_x
                center_y
                center_z
                size_x
                size_y
                size_z
                exhaustiveness
                poses

            Optional:

                name
                target_name
                flexible
                flex_receptor
        """

        self.config = dict(config)

    # ==========================================================
    # LIGAND PREPARATION
    # ==========================================================

    def prepare_ligand(
        self,
        mol,
        compound_name,
        output_directory,
    ):
        """
        Write the RDKit molecule to SDF and convert it to PDBQT
        using Open Babel.

        Parameters
        ----------
        mol : RDKit Mol

        compound_name : str

        output_directory : str or pathlib.Path

        Returns
        -------
        pathlib.Path

            Path to the generated ligand PDBQT file.
        """

        output_directory = Path(
            output_directory
        )

        output_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        compound_name = safe_filename(
            compound_name
        )

        sdf_file = (
            output_directory /
            f"{compound_name}.sdf"
        )

        pdbqt_file = (
            output_directory /
            f"{compound_name}.pdbqt"
        )

        # ------------------------------------------------------
        # Write SDF
        # ------------------------------------------------------

        writer = Chem.SDWriter(
            str(sdf_file)
        )

        writer.write(
            mol
        )

        writer.close()

        # ------------------------------------------------------
        # Locate Open Babel executable
        # ------------------------------------------------------

        obabel = self.config.get(
            "obabel",
            "obabel",
        )

        # ------------------------------------------------------
        # Convert SDF -> PDBQT
        # ------------------------------------------------------

        command = [

            str(obabel),

            str(sdf_file),

            "-O",

            str(pdbqt_file),

            "--gen3d",
        ]

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
        )

        # ------------------------------------------------------
        # Check Open Babel result
        # ------------------------------------------------------

        if result.returncode != 0:

            error_message = (
                result.stderr
                or result.stdout
                or "Open Babel ligand conversion failed."
            )

            raise RuntimeError(
                error_message
            )

        if not pdbqt_file.exists():

            raise RuntimeError(
                "Open Babel completed but did not create "
                "the ligand PDBQT file:\n"
                f"{pdbqt_file}"
            )

        return pdbqt_file

    # ==========================================================
    # DETERMINE TARGET NAME
    # ==========================================================

    def get_target_name(self):
        """
        Generate a stable, filename-safe target name.

        Priority:

            1. config['name']
            2. config['target_name']
            3. receptor filename stem
            4. 'target'
        """

        target_name = self.config.get(
            "name"
        )

        if not target_name:

            target_name = self.config.get(
                "target_name"
            )

        if not target_name:

            receptor = self.config.get(
                "receptor"
            )

            if receptor:

                try:

                    target_name = Path(
                        receptor
                    ).stem

                except Exception:

                    target_name = "target"

        if not target_name:

            target_name = "target"

        return safe_filename(
            target_name
        )

    # ==========================================================
    # BUILD VINA COMMAND
    # ==========================================================

    def build_vina_command(
        self,
        ligand_pdbqt,
        poses_file,
    ):
        """
        Build the AutoDock Vina command.

        IMPORTANT:

        This intentionally does NOT use:

            --log

        because some Vina installations do not recognize that
        option.

        Logging is instead handled by Python by capturing stdout
        and stderr.
        """

        vina = self.config.get(
            "vina",
            "vina",
        )

        receptor = self.config.get(
            "receptor"
        )

        if not receptor:

            raise RuntimeError(
                "Docking configuration is missing the receptor file."
            )

        command = [

            str(vina),

            "--receptor",

            str(receptor),

            "--ligand",

            str(ligand_pdbqt),

            "--center_x",

            str(
                self.config[
                    "center_x"
                ]
            ),

            "--center_y",

            str(
                self.config[
                    "center_y"
                ]
            ),

            "--center_z",

            str(
                self.config[
                    "center_z"
                ]
            ),

            "--size_x",

            str(
                self.config[
                    "size_x"
                ]
            ),

            "--size_y",

            str(
                self.config[
                    "size_y"
                ]
            ),

            "--size_z",

            str(
                self.config[
                    "size_z"
                ]
            ),

            "--exhaustiveness",

            str(
                self.config.get(
                    "exhaustiveness",
                    32,
                )
            ),

            "--num_modes",

            str(
                self.config.get(
                    "poses",
                    5,
                )
            ),

            "--out",

            str(
                poses_file
            ),
        ]

        cpu = self.config.get("cpu")
        if cpu is not None:
            command.extend(["--cpu", str(int(cpu))])

        # ------------------------------------------------------
        # Flexible receptor support
        # ------------------------------------------------------

        flexible = self.config.get(
            "flexible",
            False,
        )

        flex_receptor = self.config.get(
            "flex_receptor"
        )

        if flexible and flex_receptor:

            command.extend(
                [

                    "--flex",

                    str(
                        flex_receptor
                    ),
                ]
            )

        return command

    # ==========================================================
    # SAVE VINA LOG
    # ==========================================================

    def save_vina_log(
        self,
        log_file,
        command,
        result,
    ):
        """
        Save the command, stdout, and stderr from Vina.

        This replaces use of the unsupported '--log' command-line
        argument.
        """

        log_file = Path(
            log_file
        )

        with open(
            log_file,
            "w",
            encoding="utf-8",
        ) as handle:

            handle.write(
                "AUTOSAR DOCK - AUTODOCK VINA LOG\n"
            )

            handle.write(
                "=" * 60
            )

            handle.write(
                "\n\nCOMMAND\n\n"
            )

            handle.write(
                " ".join(
                    str(item)
                    for item in command
                )
            )

            handle.write(
                "\n\nRETURN CODE\n\n"
            )

            handle.write(
                str(
                    result.returncode
                )
            )

            handle.write(
                "\n\nSTDOUT\n\n"
            )

            handle.write(
                result.stdout
                or ""
            )

            handle.write(
                "\n\nSTDERR\n\n"
            )

            handle.write(
                result.stderr
                or ""
            )

    # ==========================================================
    # DOCK LIGAND
    # ==========================================================

    def dock(
        self,
        ligand_pdbqt,
        compound_name,
        output_directory,
        pose_directory=None,
        pose_name=None,
    ):
        """
        Dock a prepared ligand using AutoDock Vina.

        The output files are named:

            compound__target_poses.pdbqt

            compound__target_vina.log

        This prevents overwriting results when the same compound
        is docked against multiple receptors/configurations.
        """

        output_directory = Path(
            output_directory
        )

        output_directory.mkdir(
            parents=True,
            exist_ok=True,
        )

        compound_name = safe_filename(
            compound_name
        )

        target_name = self.get_target_name()

        output_prefix = (
            f"{compound_name}__{target_name}"
        )

        if pose_directory is not None:
            pose_directory = Path(pose_directory)
            pose_directory.mkdir(parents=True, exist_ok=True)
            poses_file = pose_directory / f"{pose_name or compound_name}.pdbqt"
        else:
            poses_file = output_directory / f"{output_prefix}_poses.pdbqt"

        log_file = (
            output_directory /
            f"{output_prefix}_vina.log"
        )

        # ------------------------------------------------------
        # Build Vina command
        # ------------------------------------------------------

        command = self.build_vina_command(
            ligand_pdbqt,
            poses_file,
        )

        # ------------------------------------------------------
        # Run Vina
        # ------------------------------------------------------

        try:

            result = subprocess.run(
                command,
                capture_output=True,
                text=True,
            )

        except FileNotFoundError:

            raise RuntimeError(
                "AutoDock Vina executable could not be found.\n\n"
                "Configured Vina executable:\n"
                f"{self.config.get('vina', 'vina')}\n\n"
                "Check the Vina path in your docking configuration."
            )

        # ------------------------------------------------------
        # Save log regardless of success/failure
        # ------------------------------------------------------

        self.save_vina_log(
            log_file,
            command,
            result,
        )

        # ------------------------------------------------------
        # Check Vina return code
        # ------------------------------------------------------

        if result.returncode != 0:

            error_message = (
                result.stderr
                or result.stdout
                or "AutoDock Vina failed."
            )

            raise RuntimeError(
                error_message
            )

        # ------------------------------------------------------
        # Verify pose file exists
        # ------------------------------------------------------

        if not poses_file.exists():

            raise RuntimeError(
                "AutoDock Vina completed without an error code, "
                "but no output pose file was created.\n\n"
                f"Expected:\n{poses_file}\n\n"
                f"Log file:\n{log_file}"
            )

        # ------------------------------------------------------
        # Extract docking score
        # ------------------------------------------------------

        score = self.extract_best_score(
            poses_file
        )

        # ------------------------------------------------------
        # Return docking results
        # ------------------------------------------------------

        return {

            "score": float(
                score
            ),

            "poses_file": str(
                poses_file
            ),

            "log_file": str(
                log_file
            ),

            "target_name": target_name,

            "pose_scores": self.extract_pose_scores(poses_file),
        }

    def extract_pose_scores(self, poses_file):
        """Return the Vina score and rank for every saved MODEL."""
        poses_file = Path(poses_file)
        scores = []
        model_number = 0
        with open(poses_file, "r", encoding="utf-8", errors="ignore") as handle:
            for line in handle:
                if line.startswith("MODEL"):
                    try:
                        model_number = int(line.split()[1])
                    except (IndexError, ValueError):
                        model_number += 1
                elif "VINA RESULT:" in line:
                    try:
                        score = float(line.split("VINA RESULT:", 1)[1].split()[0])
                    except (IndexError, ValueError):
                        continue
                    scores.append({"pose": model_number or len(scores) + 1, "score": score})
        return scores

    # ==========================================================
    # EXTRACT BEST SCORE
    # ==========================================================

    def extract_best_score(
        self,
        poses_file,
    ):
        """
        Extract the best AutoDock Vina score from the generated
        PDBQT pose file.

        Searches for lines of the form:

            REMARK VINA RESULT:  -8.5  0.000  0.000

        Returns
        -------
        float
        """

        poses_file = Path(
            poses_file
        )

        if not poses_file.exists():

            raise RuntimeError(
                "Vina output pose file was not created:\n"
                f"{poses_file}"
            )

        with open(
            poses_file,
            "r",
            encoding="utf-8",
            errors="ignore",
        ) as handle:

            for line in handle:

                if "VINA RESULT:" in line:

                    try:

                        value = (
                            line
                            .split(
                                "VINA RESULT:"
                            )[1]
                            .strip()
                            .split()[0]
                        )

                        return float(
                            value
                        )

                    except (
                        IndexError,
                        ValueError,
                    ):

                        continue

        raise RuntimeError(
            "Could not extract a docking score from:\n"
            f"{poses_file}"
        )
