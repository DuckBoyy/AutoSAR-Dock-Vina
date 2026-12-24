# AutoSAR Dock

AutoSAR Dock is a desktop application for organizing small-molecule projects, generating structure-based SAR derivatives, running AutoDock Vina docking, reviewing docking scores and poses, and exporting project data.

The current application is a Python/Tkinter program. The supported setup described here is Ubuntu Linux, including Ubuntu under WSL 2 with WSLg. It is not currently packaged as a Windows installer.

## Features

- Import molecules from SDF, MOL, MOL2, SMILES, or ChemDraw (CDXML/CDX) files.
- Review molecule structures and common physicochemical properties.
- Generate SAR derivatives using linker insertion, atom replacement, and functional-group operations.
- Enumerate products from RDKit reaction SMARTS and combinatorial reactant libraries.
- Save custom linker, substituent, replacement, and reactant libraries in the user's home configuration directory.
- Configure rigid or flexible receptor docking with AutoDock Vina.
- Review scores for all returned poses and open poses in PyMOL.
- Export project information to CSV and Excel.

The **Draw Molecule** and **Import Drawn Fragment** actions open the hosted Ketcher editor in a browser. The user exports a MOL/SDF file from Ketcher and then selects that file in AutoSAR Dock. This browser workflow requires internet access; the sketcher is not embedded in the Tkinter window.

## Requirements

- Ubuntu 22.04 or newer is recommended. Ubuntu under WSL 2 is supported when WSLg is available for graphical windows.
- Miniforge/Conda to create the application environment.
- AutoDock Vina and Open Babel. The included `environment.yml` installs both from conda-forge.
- A rigid receptor in PDBQT format and docking box coordinates for docking.
- PyMOL is optional and is only needed to view docked structures.

## Install on Ubuntu or Ubuntu in WSL 2

### 1. Install system tools

```bash
sudo apt update
sudo apt install -y git libgomp1
```

`libgomp1` provides the OpenMP runtime required by some scientific packages, including common PyMOL builds.

For WSL, confirm that Ubuntu is running as WSL 2 and that WSLg is installed. See Microsoft's [WSL GUI applications guide](https://learn.microsoft.com/windows/wsl/tutorials/gui-apps) for prerequisites. Windows users can check from PowerShell with:

```powershell
wsl --list --verbose
wsl --version
```

The Ubuntu distribution should show version `2`. WSLg is needed for Linux GUI windows such as AutoSAR Dock and PyMOL.

### 2. Install Miniforge

Download the current Miniforge installer for Linux from the [Miniforge releases page](https://github.com/conda-forge/miniforge/releases/latest). Install it using the instructions on that page, then close and reopen the Ubuntu terminal so the `conda` command is available.

### 3. Get the source

Replace `YOUR-ACCOUNT` with the GitHub account or organization that hosts the repository:

```bash
git clone https://github.com/YOUR-ACCOUNT/AutoSAR_Dock.git
cd AutoSAR_Dock
```

If you downloaded a ZIP archive instead, open a terminal in the extracted `AutoSAR_Dock` directory.

### 4. Create the software environment

```bash
conda env create -f environment.yml
conda activate autosardock
```

The environment file installs Python, RDKit, the desktop GUI dependencies, AutoDock Vina, and Open Babel from conda-forge.

If you already have a Conda environment named `autosardock`, either update that environment using the command in [Updating the environment](#updating-the-environment), or change the `name` at the top of `environment.yml` before creating a second environment.

### 5. Start AutoSAR Dock

From the project root, with the environment activated:

```bash
python run_app.py
```

Keep the terminal open while using the app so startup or docking errors remain visible.

### Launch the WSL copy from Windows

Double-click `Launch AutoSAR Dock (WSL).bat` in the Windows project folder. It calls Conda inside your default WSL distribution and starts the Linux app in the `autosardock` environment, so there is no need to open an Ubuntu terminal or activate the environment manually. The launcher expects the app and Conda paths shown near the top of the batch file. Edit those settings if your WSL username or Linux folder locations differ. WSLg must be available for the app window to appear.

## Optional: Install PyMOL

PyMOL is not required to run AutoSAR Dock or dock molecules. To add open-source PyMOL to the Conda environment:

```bash
sudo apt install -y libgomp1
conda install -c conda-forge pymol-open-source
```

Check that PyMOL starts with:

```bash
pymol
```

The PyMOL package is maintained separately from AutoSAR Dock. Review its licensing and distribution terms before redistributing it.

## First run

1. Create a project folder or open an existing AutoSAR Dock project.
2. Import a ligand structure. The app stores project compounds and docking outputs under that project folder.
3. Configure a docking target. Select the receptor PDBQT file, set the search-box center and dimensions, and choose the Vina search settings.
4. Run a docking campaign and review the scores and poses in the results table.
5. To inspect poses, install PyMOL, select a docked molecule, and use **View Docked Pose**. A PyMOL `.pse` file can optionally be set as the viewing background in the docking configuration.

To rename a compound, select one row and choose **Molecule → Rename Selected Compound** or click **Rename Selected** on the toolbar. The compound's project name is updated and saved; its compound ID and structure remain the same.

**Import Structures** accepts ChemDraw `.cdxml` and `.cdx` files. The filename becomes the default compound name for all imported file types. For files containing multiple structures, the app adds a numbered suffix. Duplicate names receive a suffix as well. CDXML uses RDKit's structure reader when available; CDX and the CDXML fallback require Open Babel. ChemDraw drawing annotations are not imported. Imported SAR fragments also use the filename as their name.

For RDKit reaction enumeration, create a **Reactant library** under **SAR Libraries** and add one `name | SMILES` entry per line. Open **Molecule → RDKit Reaction Enumeration**, select one or more starting project compounds, and add reaction steps in order. Choose a preset or enter custom reaction SMARTS for each step, load its reactant slots, and select project compounds or saved Reactant, Substituent, and Linker libraries as inputs. If you save a library after loading the slots, click **Refresh Reactant Choices** to add it to the open selectors. In steps after the first, choose **Products from previous step** for whichever reactant slot matches that reaction's SMARTS order; at least one slot must use the prior products. The preset list now covers 20 coupling-style transformations: amide coupling; Suzuki–Miyaura aryl–aryl and aryl–alkyl coupling; Buchwald–Hartwig C–N, C–O, and C–S; Sonogashira; Mizoroki–Heck; Stille; Negishi; Kumada; Hiyama; Chan–Lam N-, O-, and S-arylation; Ullmann C–N, C–O, and C–S; direct arylation; and CuAAC click cycloaddition to a neutral 1,4-disubstituted 1,2,3-triazole. The separate Hofmann rearrangement preset is retained. These SMARTS describe connectivity only; catalyst, solvent, temperature, yield, chemoselectivity, and regioselectivity are not modeled. Some presets intentionally cover a limited substrate scope, as stated in their descriptions. Set the product limit before generating; products are stored in the project with sequence provenance in their notes.

To export editable ChemDraw structures, select one or more compounds in the table and choose **Molecule → Export Selected to ChemDraw (.cdxml)**. AutoSAR Dock writes one CDXML file per selected molecule to the folder you choose. This uses the Open Babel CDXML writer, so Open Babel must be installed and its CDXML output plugin available.

To export selected structures as SDF files, select one or more compounds in the table and choose **Molecule → Export Selected to SDF (.sdf)**. AutoSAR Dock asks for a destination folder and writes one SDF file per selected molecule. Each file includes compound ID, name, SMILES, parent ID (when available), and generation as SDF properties.

Docking requires a receptor prepared in AutoDock-compatible PDBQT format. Protein preparation and selection of scientifically appropriate docking-box coordinates are the researcher's responsibility.

## Running docking from a headless cluster

AutoSAR Dock can run an existing project campaign from a terminal without starting Tkinter. First create and save the project, compounds, and docking configuration in the GUI. Copy the complete project folder to the cluster, including `project.json` and the `compounds/` directory. From the AutoSAR Dock source directory and its Conda environment, inspect the saved selections:

```bash
python -m autosar_dock.cli --project /path/to/project --list
```

Preview all jobs before running them:

```bash
python -m autosar_dock.cli --project /path/to/project \
  --config "Androgen Receptor Docking" --all-compounds --dry-run
```

Run the campaign:

```bash
python -m autosar_dock.cli --project /path/to/project \
  --config "Androgen Receptor Docking" --all-compounds \
  --receptor /path/to/receptor.pdbqt --workers 4 --cpu 1
```

Use `--compound CMP_00001` one or more times instead of `--all-compounds` to select specific project IDs. Use `--config NAME` more than once for multiple docking configurations. If exactly one configuration is available, it is selected automatically. Existing results are skipped by default; add `--redo` to dock them again. You can override cluster-specific executable locations with `--vina /path/to/vina` and `--obabel /path/to/obabel`; `--flex-receptor /path/to/flexible_residues.pdbqt` overrides the flexible receptor file when needed. `--workers` runs independent ligand jobs concurrently on the same node; keep `workers × cpu` within the cores allocated to the scheduler job. When `--workers` is greater than one and `--cpu` is omitted, each Vina process uses one CPU.

The CLI checks that Open Babel can see its SDF and PDBQT format plugins before starting a campaign and attempts to locate Conda-installed plugins automatically. If `obabel -L formats` still cannot list `sdf` and `pdbqt`, locate the plugin directory under `$CONDA_PREFIX/lib/openbabel/` and set `BABEL_LIBDIR` to that directory before rerunning.

Each completed docking job adds its score, pose scores, pose file, and Vina log to the project and saves `project.json` immediately. New pose files are written to `Docking poses/<target>/<compound name>.pdbqt`; duplicate filenames receive an ID suffix. Prepared ligands and logs remain under `docking_results/<target>/`. Existing pose files keep their original locations and remain accessible through **View Docked Pose**. Keep the project folder writable on the cluster. Copy the updated project folder back when the campaign finishes. Check the cluster's scheduler, CPU limits, and local requirements before submitting large campaigns.

## Updating the environment

After pulling an update that changes `environment.yml`, update the existing environment with:

```bash
conda env update -n autosardock -f environment.yml --prune
```

If Conda reports a package conflict, remove and recreate the environment:

```bash
conda deactivate
conda env remove -n autosardock
conda env create -f environment.yml
conda activate autosardock
```

## Project and user data

Each AutoSAR Dock project contains a `project.json` file plus compound structures and docking output files. These files may contain local paths, unpublished structures, receptor files, or research results. Keep personal and sensitive project folders out of a public source repository. The root `ARDocking/` folder in the development copy is ignored by Git for this reason.

Custom SAR libraries are saved in `~/.autosar_dock/sar_libraries.json` in the Linux user's home directory. They are local user settings and are not automatically shared with other users.

## Share this project on GitHub

1. Create an empty GitHub repository (do not initialize it with a second README). Decide whether it should be public or private.
2. Place the source files, `README.md`, `environment.yml`, and `.gitignore` in the repository. Do not include the local `ARDocking/` project folder, receptor/ligand files, docking output, or personal Conda environments.
3. From the project root, initialize Git and inspect what it will include:

   ```bash
   git init
   git status --short
   git add .gitignore README.md environment.yml run_app.py autosar_dock
   git status --short
   ```

   The `.gitignore` excludes common molecular structure files by default. If you later add a small, licensed example dataset, review it carefully and explicitly add only the files you intend to publish.

4. Create the initial commit and connect the GitHub repository:

   ```bash
   git commit -m "Prepare AutoSAR Dock for sharing"
   git branch -M main
   git remote add origin https://github.com/YOUR-ACCOUNT/AutoSAR_Dock.git
   git push -u origin main
   ```

   Git may ask you to configure a name and email for the first commit. Use the identity you want associated with your public contributions.

### Choose a license before inviting reuse

This source copy does not include a project license. GitHub users may view and fork public repository contents, but without a license the default copyright rules still apply; publishing the code does not by itself grant general permission to reuse or redistribute it. Choose a license that fits your intentions and add its full text in a root-level `LICENSE` file before describing the project as open source. Review licenses and attribution requirements for third-party software separately.

## Troubleshooting

### `No module named tkinter` or Tk window cannot start

Make sure the `autosardock` Conda environment is active and that WSLg or a Linux desktop session is available. On Ubuntu system Python, the Tk package is named `python3-tk`; the provided Conda environment includes `tk`.

### `vina` or `obabel` is not found

Activate the environment and check that the executables are on its PATH:

```bash
conda activate autosardock
vina --version
obabel -V
```

In the docking configuration, the executable fields can be set to the correct executable path if the commands have custom names or locations.

### PyMOL reports `libgomp.so.1` missing

Install the Ubuntu runtime and retry:

```bash
sudo apt install -y libgomp1
```

## Scientific use

Docking scores are computational predictions, not measured binding affinities. Inspect poses and validate results using appropriate experimental or computational evidence before drawing scientific conclusions.
