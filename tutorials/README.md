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
