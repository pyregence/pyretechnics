# Installation

Pyretechnics is a Cython-based Python library designed for simulating wildland fires. Pyretechnics is developed in a way that makes it easy to install on a variety of operating systems. After following this guide, you will have the pyretechnics library installed in the virtual environment of your choice. We provide options for installation via pip or Conda. Before installing, make sure to review the [LICENSE.md](https://github.com/pyregence/pyretechnics/blob/main/LICENSE.md).

## Before you start

### Install Python

Pyretechnics currently supports **Python versions 3.11 and 3.12**. Other versions, such as 3.13, are not supported at this time due to package conflicts.

#### Windows

Install Python 3.12 using WinGet:

```powershell
winget install Python.Python.3.12
```

#### macOS

If needed, we recommend [using Homebrew to install the latest Python 3.12 version](https://formulae.brew.sh/formula/python@3.12). If you don't have Homebrew yet, install it from [brew.sh](https://brew.sh) first.

```bash
brew install python@3.12
```

#### Linux

Depending on your distro, you might install Python 3.12 using either `apt` or `dnf`.

**Fedora/RHEL/Rocky**:

```bash
sudo dnf install python3.12 python3.12-devel gcc
```

**Ubuntu/Mint**:

```bash
sudo apt update
sudo apt install python3.12 python3.12-venv python3.12-dev build-essential
```

The `apt` commands above work out of the box on **Ubuntu 24.04**, which ships Python 3.12. Other Ubuntu releases and Debian don't include Python 3.12 in their standard repositories, so `apt` will report `Unable to locate package python3.12`:

| Ubuntu version | Default Python | Works with the commands above? |
|---|---|---|
| 22.04 | 3.10 | No |
| 24.04 | 3.12 | Yes |
| 26.04 | 3.14 | No |

If you are on Ubuntu 22.04, Ubuntu 26.04, or Debian, consult your distro's documentation for installing Python 3.12.

### Check your Python version

On Windows:

```powershell
py -3.12 --version
```

On macOS/Linux:

```bash
python3.12 --version
```

You should see output similar to `Python 3.12.X`. Python 3.12 is now installed on your system.

If you see an error instead, see the section [`python` or `py` is not recognized](#python-or-py-is-not-recognized).

> [!WARNING]
> **Do you have a C compiler?**
>
> Pyretechnics is powered by Cython, an optimizing compiler for Python. In order to install pyretechnics, you must have a compatible C compiler installed. If not, you will receive a similar error to `Failed building wheel for pyretechnics` when you attempt to install the library. See [installing the build tools (C compiler)](#installing-build-tools-c-compiler) for more information.

## Choose an install method

pip is the recommended default for most users. If you already use a conda environment, or have packages that require one, see [Option B](#option-b-conda).

### Option A: pip (in a virtual environment)

Virtual environments (venvs) allow users to isolate Python project environments from the global Python environment. This keeps pyretechnics dependencies from clashing with any other system-wide packages you may have installed.

#### Windows venv

To create a Python 3.12 virtual environment on your Windows machine, type the following (optionally replacing the environment name) into a PowerShell prompt.

```powershell
py -3.12 -m venv pyretechnics
```

Next, activate the environment.

```powershell
.\pyretechnics\Scripts\Activate.ps1
```

You should see a prefix `(pyretechnics)` appear before your current folder.

> If you get an error saying running scripts is disabled, see [PowerShell won't run the activate script](#powershell-wont-run-the-activate-script).

Next, install pyretechnics while in the virtual environment by using the following command (this command may take several minutes):

```powershell
pip install pyretechnics
```

#### macOS / Linux venv

Open up a new terminal prompt. Run the following command (optionally replacing the environment name) in the folder you wish to create your virtual environment in:

```bash
python3.12 -m venv pyretechnics
```

Activate it with the following command:

```bash
source pyretechnics/bin/activate
```

You should see a prefix `(pyretechnics)` appear before your current folder.

Next, install pyretechnics while in the virtual environment by using the following command:

```bash
pip install pyretechnics
```

Note that the pip installation may take a few minutes, depending on your device. This is expected behavior.

### Option B: conda

This option lets you use the conda environment manager. However, the package itself is still installed with pip (inside of conda), since no conda-native package currently exists for pyretechnics.

As a prerequisite, you must already have conda installed (via [Anaconda, Miniconda](https://www.anaconda.com/download), or [Miniforge](https://github.com/conda-forge/miniforge)).

#### Create and activate an environment

Create a conda environment with Python 3.12 and pip:

```bash
conda create -n pyretechnics python=3.12 pip
```

We recommend this step, as installing pyretechnics into the base environment may cause conflicts with the global conda installation.

Activate that environment:

```bash
conda activate pyretechnics
```

Confirm that the environment is active. Like earlier, with pip, you should see a `(pyretechnics)` prefix before the current folder location.

#### Install pyretechnics

Simply execute the pip installation command in your conda environment (may take a few minutes):

```bash
pip install pyretechnics
```

Make sure you install any other conda packages PRIOR to this step.

## Verify your installation

To confirm that you have installed the library, execute the following command:

```bash
python -c "from pyretechnics import eulerian_level_set; print('pyretechnics successfully imported!')"
```

**In all future terminals, make sure to activate the pyretechnics environment first:**

- venv on Windows: `.\pyretechnics\Scripts\Activate.ps1`
- venv on macOS/Linux: `source pyretechnics/bin/activate`
- conda: `conda activate pyretechnics`

Congratulations! You have successfully installed pyretechnics. If you've run into any issues, see the below section for help.

## Troubleshooting

### Installing build tools (C compiler)

Cython requires a C compiler to compile the pyretechnics package. See the below section for your operating system.

#### Windows

Install the Microsoft C++ Build Tools with the "Desktop development with C++" workload. Note that this is a large download (several GB).

```powershell
winget install Microsoft.VisualStudio.2022.BuildTools --override "--wait --passive --add Microsoft.VisualStudio.Workload.VCTools --includeRecommended"
```

Alternatively, download the installer from Microsoft's [C++ Build Tools page](https://visualstudio.microsoft.com/visual-cpp-build-tools/) and select the "Desktop development with C++" workload.

Once installed, open a new terminal, reactivate your environment, and rerun `pip install pyretechnics`.

#### macOS

Install Apple's Command Line Tools (the full Xcode installation is not required):

```bash
xcode-select --install
```

A popup will ask you to confirm the installation. When it finishes, rerun `pip install pyretechnics`.

#### Linux

If you followed the [Linux Python install steps](#linux) above, you already have a compiler (`build-essential` or `gcc`). If not, rerun those commands, then rerun `pip install pyretechnics`.

### "Python version not supported" or numpy fails to build

This usually means your environment was created with an unsupported Python version (such as 3.13 or newer). pip then tries to build numpy from source, which fails with a long error message.

A common cause is creating the environment with plain `python` instead of `py -3.12` or `python3.12`, since `python` points at whichever version is newest on your system.

To fix it, make sure Python 3.12 is installed (see [Check your Python version](#check-your-python-version)), delete the old `pyretechnics` environment folder, and recreate it following the steps above.

### `python` or `py` is not recognized

On Windows, close and reopen your terminal after installing Python, since new installs are only picked up by new terminals.

On macOS/Linux, this usually means Python 3.12 is not installed yet. Go back to [Install Python](#install-python).

### PowerShell won't run the activate script

If your computer gives you the error: `File .\pyretechnics\Scripts\Activate.ps1 cannot be loaded because running scripts is disabled...`, open up a PowerShell terminal and run:

```powershell
Set-ExecutionPolicy -ExecutionPolicy RemoteSigned -Scope CurrentUser
```

### Installed, but `import pyretechnics` fails

Did you activate your environment? You should see `(pyretechnics)` before your current folder name in the terminal, e.g. `(pyretechnics) C:\Users\`. If not, activate it with the commands in [Verify your installation](#verify-your-installation).