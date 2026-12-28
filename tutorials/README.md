# Tutorials: learn the `brillouinzone` package step by step

Six Jupyter notebooks that walk through everything the package does, from a .cif file to a folded Fermi surface. Each one explains the idea, runs the code a few lines at a time, and ends with exercises and their solutions. Together they rebuild every figure of `showcase/SHOWCASE.md`.

| Notebook | What you learn | Showcase figures you rebuild |
| --- | --- | --- |
| `00_python_basics.ipynb` | The Python used everywhere else: arrays and the `@` product, functions, dictionaries, classes, `@property`, plots | none |
| `01_lattice_from_cif.ipynb` | Read a .cif file; primitive and conventional vectors; reciprocal vectors; volumes | none |
| `02_shells_and_tight_binding.ipynb` | Neighbour shells; how a shell value replaces the explicit 2024 formula (checked to machine precision); energies, velocities, maps of ε(k) | none |
| `03_brillouin_zone.ipynb` | The zone as a set of planes; inside or outside; moving points into the zone; cross-sections | 01, 02 |
| `04_dispersion_and_fermi_surface.ipynb` | How the Fermi surface is built, step by step; what the mesh contains; electron count; checks (`normal_alignment`); cuts (`slice`); resolution | 03, 04, 05 |
| `05_transformations.ipynb` | New periodicity and folding; deformation; change of primitive vectors | 06, 07 |

Do them in order: each one uses what the previous ones explained. Tutorial 0 is only needed if Python is new to you.

## Setting up (once)

You need Python 3.10 or newer. Open a terminal in the repository folder (the one that contains `pyproject.toml`).

1. **Make a separate Python environment** for this project, so that its libraries do not mix with others:

   ```bash
   python -m venv .venv
   source .venv/bin/activate        # macOS and Linux
   .venv\Scripts\activate           # Windows
   ```

   With Anaconda instead: `conda create -n bz python=3.12` then `conda activate bz`.

2. **Install the package and Jupyter:**

   ```bash
   pip install -e ".[tutorials]"
   ```

   `-e` means *editable*: Python uses the files in `brillouinzone/` directly, so if you change the package you only need to restart the notebook (Kernel → Restart Kernel), not reinstall. `[tutorials]` adds JupyterLab.

3. **Start Jupyter** from the repository folder and open `tutorials/00_python_basics.ipynb` (or `01_...`) in the file panel on the left:

   ```bash
   jupyter lab
   ```

Next time, only steps 1 (the `activate` line) and 3 are needed.

## How the notebooks work

- Press **Shift + Enter** to run a cell. Run them from top to bottom; the first cell of each notebook loads the package and the .cif files.
- The notebooks are stored **without results**, to keep the repository light. Run them to see the numbers and figures.
- Each exercise has an empty cell under it. Solutions are at the end of the notebook; try first.
- The cells that rebuild showcase figures also save them in `tutorials/my_figures/` (not tracked by git). Compare them with `showcase/figures/`.
- To start again from a clean state: *Kernel → Restart Kernel and Run All Cells*. All six notebooks run in about a minute in total.
- `help(name)` prints the description of any function or class, for example `help(bzp.fermi_surface)`.

The documentation (`docs/DOCUMENTATION.md`) is the reference; each notebook says which of its sections it follows.

## If a notebook does not run

The first cell of every notebook prints a check, for example:

```
brillouinzone 0.3.0 loaded from /Users/you/LSI_M2Intership/brillouinzone/__init__.py
```

The version must be 0.3.0 or newer, and the path must be the `brillouinzone` folder of the repository you are working in. Almost every problem shows up there. All six notebooks run with Python 3.12, 3.13 and 3.14 and the newest numpy, scipy, pymatgen, scikit-image and matplotlib (checked 21 December 2026).

| What you see | Cause | Fix |
| --- | --- | --- |
| `ModuleNotFoundError: No module named 'brillouinzone'` | The notebook runs in a Python where the package is not installed. VS Code picks a Python by itself. | In VS Code, click **Select Kernel** (top right of the notebook) → *Python Environments* → the `.venv` of this repository. In JupyterLab, start `jupyter lab` from the activated `.venv`. |
| `AttributeError: 'Crystal' object has no attribute 'pmg_conventional'`, `TypeError: ... got an unexpected keyword argument 'scale'`, or the check prints a version older than 0.3.0 | Python loaded an old copy of the package: installed without `-e`, or installed from another folder, or the notebook was open before you updated the repository. | Restart the kernel (VS Code: **Restart** in the notebook toolbar). If the check still shows the wrong version or path, run `pip install -e ".[tutorials]"` again from the repository folder with the `.venv` activated, then restart the kernel. |
| `FileNotFoundError` on a `.cif` file, or the list of .cif files is empty | The notebook does not run from the `tutorials` folder, so `..` points elsewhere. | VS Code: Settings → search *Notebook File Root* → set it to `${fileDirname}` (the default), then restart the kernel. |
| VS Code asks to install `ipykernel` | The kernel package is missing from that Python. | Accept, or run `pip install -e ".[tutorials]"` in the `.venv`, which includes it. |
| Anything else | | Copy the last lines of the red error message into the project chat. |

VS Code also needs its **Python** and **Jupyter** extensions (from Microsoft) to run notebooks.
